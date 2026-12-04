//! Conversion of the plugin's boundary grid into schema-v2 point banks
//! ([`crate::cache::v2`]), the accuracy assigned to its values, the shipped test subset and
//! the release packaging.
//!
//! # Accuracy
//!
//! The grid's numbers carry precision marks of about 100 digits (500 in the skeleton
//! records), but they are good to far fewer. The only error estimates are those of the
//! plugin's solver in the 48 skeleton files per system (`<k>_<mass>.m`,
//! `BorderLineTP_<mass>.m`, `CornerPointTP_<mass>.m`, at `sqrt(s) = 129` and `30099` GeV);
//! relative to the largest coefficient of the same master they reach 7.4e-24 (one loop,
//! top), 3.1e-25 (one loop, bottom), 4.6e-26 (two loops, top) and 1.8e-21 (two loops,
//! bottom). The converter therefore assigns to every coefficient of master `i` the error
//!
//! ```text
//! e_i = rho * max_k |c_(i,k)|,     rho = safety * max over the skeleton of err_(i,k) / max_k |c_(i,k)|
//! ```
//!
//! per system and mass ([`calibrate`]; `safety` = 10 by default), raised where a
//! coefficient's own precision mark implies a larger uncertainty, rounded up to a power of
//! two `2^E`. Values are rounded to the binary grid `2^(E - guard_bits)` (24 guard bits by
//! default); the stored error is `2^E (1 + 2^-guard_bits)`, which covers the rounding.
//! Exact numbers of the files (the many exact zeros) stay exact with error zero.
//!
//! A value smaller than half a grid step is stored as zero with its non-zero error. In the
//! two-loop banks that happens to about 100 coefficients per record, relative to their
//! master's largest coefficient of about `1e-250` (most of them), `1e-165`, or `1e-50` to
//! `1e-30` (about one in ten), often with precision marks of 90-100 digits. Such a zero
//! states `|value| <= error`, like every other stored value; it does not claim that the
//! value vanishes or is noise. (The one-loop banks have none.)
//!
//! A record's verified digits are the largest `d` (capped) with
//! `error <= 10^-d max(1, |value|)` for all its coefficients, checked exactly. Precision
//! marks are never used as verified digits.
//!
//! Transports between neighbouring grid points (`pp_hj_qcd_systems transport`) measure
//! the local consistency of the grid, which is much better than this bound away from the
//! corner `sqrt(s) = 129 GeV`: 32-60 digits (one loop), 31-57 (two loops, top) and 86-87
//! (two loops, bottom) at 0.6-3 TeV, about 31-33 (one loop) and 61 (two loops, bottom) at
//! the corner, from single neighbour pairs. They cannot see errors that the plugin's
//! filling propagated consistently, so the solver's estimates stay the basis of the claim.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use rayon::prelude::*;
use serde::Serialize;
use symbolica::domains::float::{Complex, Float, RealLike};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;

use super::grid::{self, GridRecord};
use super::singular::SingularSet;
use super::systems::System;
use crate::binary64::nearest_f64;
use crate::cache::grid::{GridReal, Mark};
use crate::cache::v2::{self, Layout, Record};
use crate::cache::{EMBEDDED_QCD_BANK, EMBEDDED_QCD_DIRECTORY, embedded_qcd_file};
use crate::{Error, Result};

/// The loop mass of a grid record.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize)]
pub enum Mass {
    /// The top quark, `MT^2 = 359375/12 GeV^2`, `pp4 = mH^2/MT^2 = 12/23`.
    Top,
    /// The bottom quark, `MB = 21/5 GeV`, `pp4 = mH^2/MB^2 = 390625/441`.
    Bottom,
}

impl Mass {
    /// Both masses.
    pub const ALL: [Mass; 2] = [Mass::Top, Mass::Bottom];

    /// `pp4 = mH^2/m^2` of the grid.
    pub fn pp4(self) -> Rational {
        match self {
            Mass::Top => Rational::from((12, 23)),
            Mass::Bottom => Rational::from((390625, 441)),
        }
    }

    /// The loop mass squared of the grid in GeV^2.
    pub fn mass_squared(self) -> Rational {
        match self {
            Mass::Top => Rational::from((359375, 12)),
            Mass::Bottom => Rational::from((441, 25)),
        }
    }

    /// `top` or `bottom`.
    pub fn name(self) -> &'static str {
        match self {
            Mass::Top => "top",
            Mass::Bottom => "bottom",
        }
    }

    /// The suffix of the skeleton files: `Top` or `Bottom`.
    pub fn grid_suffix(self) -> &'static str {
        match self {
            Mass::Top => "Top",
            Mass::Bottom => "Bottom",
        }
    }

    /// Parse `top` or `bottom`.
    pub fn parse(name: &str) -> Result<Mass> {
        match name.to_ascii_lowercase().as_str() {
            "top" | "t" | "mt" => Ok(Mass::Top),
            "bottom" | "b" | "mb" => Ok(Mass::Bottom),
            _ => Err(Error::InvalidInput(format!("unknown mass '{name}' (top or bottom)"))),
        }
    }

    /// The mass whose `pp4` this is.
    pub fn of_pp4(pp4: &Rational) -> Option<Mass> {
        Mass::ALL.into_iter().find(|m| m.pp4() == *pp4)
    }
}

/// `mH^2 = 15625 GeV^2` of the grid.
pub fn grid_mh2() -> Rational {
    Rational::from(15625)
}

/// The subdirectory of `$PP_HJ_CACHE_DIR` that holds the QCD banks. The electroweak
/// loaders read only the `*.pphj` files of `$PP_HJ_CACHE_DIR` itself, so the QCD banks
/// (schema version 2) live apart from them.
pub const BANK_SUBDIRECTORY: &str = "qcd";

/// The directories searched for QCD banks, in order: the grid's `qcd/` (the grid is
/// `$PP_HJ_CACHE_DIR` if the variable is set and not empty, else the data directory
/// `~/.local/share/pp_hj/grids` if it exists, [`crate::grids::active_dir`]: where
/// `pp_hj grids fetch` installs it), then `data/cache/qcd` of the source tree this crate was
/// built from (the shipped subset of 44 nodes), if it exists, then the same subset embedded
/// in the library when the build has it (cargo feature `embedded-qcd-bank`, selected by the
/// WebAssembly build): the entry [`EMBEDDED_QCD_DIRECTORY`], a label that [`bank_files`]
/// and [`crate::cache::v2::BankFile::open`] understand, not a directory of the file system.
pub fn default_bank_dirs() -> Vec<PathBuf> {
    let mut out = Vec::new();
    if let Some(directory) = crate::grids::active_dir() {
        out.push(directory.join(BANK_SUBDIRECTORY));
    }
    if let Some(crate_directory) = crate::platform::source_tree() {
        let shipped = crate_directory.join("../../data/cache").join(BANK_SUBDIRECTORY);
        if shipped.is_dir() {
            out.push(shipped);
        }
    }
    if EMBEDDED_QCD_BANK {
        out.push(EMBEDDED_QCD_DIRECTORY.into());
    }
    out
}

/// The grown layers searched for QCD records by default: `<grid>/grown` of the grid
/// [`crate::grids::active_dir`], if it exists.
pub fn default_grown_layers() -> Vec<PathBuf> {
    crate::grids::active_dir()
        .map(|grid| crate::grids::grown_layer(&grid))
        .filter(|layer| layer.is_dir())
        .into_iter()
        .collect()
}

/// The bank files of `system` and `mass` in the first of `directories` that has any:
/// `<system>-<mass>.pphj`, or the parts `<system>-<mass>-<a, b, ...>.pphj` of a split bank.
pub fn bank_files(directories: &[PathBuf], system: System, mass: Mass) -> Vec<PathBuf> {
    let stem = format!("{}-{}", system.name(), mass.name());
    for directory in directories {
        let whole = directory.join(format!("{stem}.{}", crate::cache::FILE_EXTENSION));
        if directory == Path::new(EMBEDDED_QCD_DIRECTORY) {
            // the banks inside the library: no file system to ask
            if embedded_qcd_file(&whole).is_some() {
                return vec![whole];
            }
            continue;
        }
        if whole.is_file() {
            return vec![whole];
        }
        let mut parts: Vec<PathBuf> = std::fs::read_dir(directory)
            .into_iter()
            .flatten()
            .filter_map(|e| e.ok().map(|e| e.path()))
            .filter(|p| {
                p.is_file()
                    && p.extension().is_some_and(|x| x == crate::cache::FILE_EXTENSION)
                    && p.file_stem().and_then(|n| n.to_str()).is_some_and(|n| {
                        n.strip_prefix(&stem)
                            .and_then(|rest| rest.strip_prefix('-'))
                            .is_some_and(|part| part.len() == 1 && part.chars().all(|c| c.is_ascii_lowercase()))
                    })
            })
            .collect();
        if !parts.is_empty() {
            parts.sort();
            return parts;
        }
    }
    Vec::new()
}

/// The accuracy assigned to the values of one system and mass.
#[derive(Clone, Debug, Serialize)]
pub struct ErrorModel {
    /// `rho`: the error of every coefficient of a master, relative to the largest
    /// coefficient (over the orders) of that master.
    pub relative: f64,
    /// Binary digits kept below the error.
    pub guard_bits: u32,
    /// Upper limit of the verified digits of a record.
    pub digits_cap: u32,
}

/// The solver's error estimates of one system and mass, from the skeleton files.
#[derive(Clone, Debug, Serialize)]
pub struct Calibration {
    /// System.
    pub system: String,
    /// Mass.
    pub mass: Mass,
    /// Skeleton files read.
    pub records: usize,
    /// `max err_(i,k) / max_k |c_(i,k)|` over the skeleton.
    pub max_relative_to_master: f64,
    /// `max err_(i,k)`.
    pub max_absolute: f64,
    /// The file where the largest relative error occurs.
    pub worst_file: String,
}

fn magnitude(value: &grid::GridRecord, i: usize, k: usize) -> f64 {
    let re = value.values[i][k].re.to_rational().to_f64();
    let im = value.values[i][k].im.to_rational().to_f64();
    re.hypot(im)
}

/// Read the skeleton files of `system` in `grid_root` (the directory holding
/// `1LCombined/`, `2LCombined/`) and measure the solver's error estimates per mass.
pub fn calibrate(system: System, grid_root: &Path) -> Result<Vec<Calibration>> {
    let directory = grid_root.join(system.grid_name());
    let mut out = Vec::new();
    for mass in Mass::ALL {
        let mut calibration = Calibration {
            system: system.name().to_owned(),
            mass,
            records: 0,
            max_relative_to_master: 0.0,
            max_absolute: 0.0,
            worst_file: String::new(),
        };
        let suffix = format!("_{}.m", mass.grid_suffix());
        let mut files: Vec<PathBuf> = std::fs::read_dir(&directory)?
            .filter_map(|e| e.ok().map(|e| e.path()))
            .filter(|p| p.is_file() && p.file_name().is_some_and(|n| n.to_string_lossy().ends_with(&suffix)))
            .collect();
        files.sort();
        for path in files {
            let record = grid::parse_record(&std::fs::read(&path)?)?;
            let Some(errors) = &record.errors else { continue };
            calibration.records += 1;
            for (i, row) in errors.iter().enumerate() {
                let scale = (0..row.len()).map(|k| magnitude(&record, i, k)).fold(0.0, f64::max);
                for error in row {
                    let e = error.to_rational().abs().to_f64();
                    calibration.max_absolute = calibration.max_absolute.max(e);
                    if scale > 0.0 && e / scale > calibration.max_relative_to_master {
                        calibration.max_relative_to_master = e / scale;
                        calibration.worst_file = path.file_name().unwrap().to_string_lossy().into_owned();
                    }
                }
            }
        }
        if calibration.records == 0 {
            return Err(Error::InvalidInput(format!(
                "no skeleton record with error estimates for {} {} in {}",
                system.name(),
                mass.name(),
                directory.display()
            )));
        }
        out.push(calibration);
    }
    Ok(out)
}

/// The error model from a calibration: `rho = safety * max_relative_to_master`.
pub fn error_model(calibration: &Calibration, safety: f64, guard_bits: u32, digits_cap: u32) -> ErrorModel {
    ErrorModel {
        relative: calibration.max_relative_to_master * safety,
        guard_bits,
        digits_cap,
    }
}

/// The provenance text of the records of one system and mass.
pub fn provenance(system: System, mass: Mass, model: &ErrorModel) -> String {
    format!(
        "linlo_pp_hj boundary grid (UCLouvain dataverse, arXiv:2206.10490), {} DataPoints, \
         loop mass {} (pp4 = {}); values rounded {} bits below the error; error of every \
         coefficient of a master = {:.3e} x the master's largest eps coefficient, from the \
         solver's error estimates of the skeleton records (x10); pp_hj::masters::banks",
        system.grid_name(),
        mass.name(),
        mass.pp4(),
        model.guard_bits,
        model.relative,
    )
}

/// A dyadic float `n 2^exponent` of `max(2, bits(n))` bits.
pub(crate) fn dyadic_float(n: &Integer, exponent: i64) -> Float {
    let bits = (n.abs().significant_bits() as u32).max(2);
    let value = if exponent >= 0 {
        Rational::from(n.clone() << exponent as u64)
    } else {
        Rational::from_int_unchecked(n.clone(), Integer::one() << (-exponent) as u64)
    };
    Float::from_rational_round(&value, bits.max(2), symbolica::domains::backend::float::RoundingDirection::Nearest)
}

pub(crate) fn ceil_log2(value: f64) -> i64 {
    let mut e = value.log2().ceil() as i64;
    // Guard against rounding of log2 near powers of two.
    while 2f64.powi(e as i32) < value {
        e += 1;
    }
    e
}

/// Convert one parsed grid record into a bank record.
pub fn convert_record(
    system: System,
    mass: Mass,
    cells: &SingularSet,
    record: &GridRecord,
    model: &ErrorModel,
    provenance: &str,
) -> Result<Record> {
    let point = record.one_mass_point()?;
    if point[0] != mass.pp4() {
        return Err(Error::InvalidInput(format!(
            "record at pp4 = {} is not a {} record",
            point[0],
            mass.name()
        )));
    }
    let masters = system.dimension();
    if record.values.len() != masters || record.values.iter().any(|row| row.len() != super::systems::ORDERS) {
        return Err(Error::InvalidInput(format!(
            "a {} record needs {masters} rows of {} orders",
            system.name(),
            super::systems::ORDERS
        )));
    }
    let root_sheets = cells.physical_sheets(&point)?;
    let cell = cells.signs(&point);
    let guard = i64::from(model.guard_bits);
    let orders = super::systems::ORDERS;
    let mut coefficients = vec![Vec::with_capacity(masters); orders];
    let mut errors = vec![Vec::with_capacity(masters); orders];
    let mut digits = f64::INFINITY;
    for (i, row) in record.values.iter().enumerate() {
        let scale = (0..orders).map(|k| magnitude(record, i, k)).fold(0.0, f64::max);
        let master_error = model.relative * scale;
        for (k, value) in row.iter().enumerate() {
            let parts = [&value.re, &value.im];
            let exact_zero = parts.iter().all(|p| p.is_exact() && p.to_rational().is_zero());
            if exact_zero || master_error == 0.0 {
                if !exact_zero {
                    return Err(Error::InvalidInput(format!(
                        "master {} has a non-zero coefficient but no scale",
                        i + 1
                    )));
                }
                let zero = Float::with_val(2, 0);
                coefficients[k].push(Complex::new(zero.clone(), zero.clone()));
                errors[k].push(zero);
                continue;
            }
            // The uncertainty a precision or accuracy mark implies, as a lower bound.
            let mut error = master_error;
            for part in parts {
                if let GridReal::Inexact(decimal) = part {
                    let implied = match decimal.mark {
                        Some(Mark::Precision(p)) => decimal.to_rational().abs().to_f64() * 10f64.powf(-p),
                        Some(Mark::Accuracy(a)) => 10f64.powf(-a),
                        _ => 0.0,
                    };
                    error = error.max(implied);
                }
            }
            let exponent = ceil_log2(error);
            let grid_exponent = exponent - guard;
            let mut rounded = [Float::with_val(2, 0), Float::with_val(2, 0)];
            let mut all_exact = true;
            for (slot, part) in rounded.iter_mut().zip(parts) {
                let value = part.to_rational();
                // n = round(value * 2^-grid_exponent)
                let (numerator, denominator) = if grid_exponent <= 0 {
                    (value.numerator() << (-grid_exponent) as u64, value.denominator())
                } else {
                    (value.numerator(), value.denominator() << grid_exponent as u64)
                };
                let n = crate::cache::grid::round_quotient(&numerator, &denominator);
                if !(part.is_exact() && &n * &denominator == numerator) {
                    all_exact = false;
                }
                *slot = if n.is_zero() { Float::with_val(2, 0) } else { dyadic_float(&n, grid_exponent) };
            }
            let stored_error = if all_exact {
                Float::with_val(2, 0)
            } else {
                // 2^E (1 + 2^-guard) = (2^guard + 1) 2^(E - guard), exactly.
                dyadic_float(&((Integer::one() << model.guard_bits as u64) + Integer::one()), grid_exponent)
            };
            let [re, im] = rounded;
            let size = nearest_f64(&re).hypot(nearest_f64(&im));
            let e = nearest_f64(&stored_error);
            if e > 0.0 {
                digits = digits.min(-(e / size.max(1.0)).log10());
            }
            coefficients[k].push(Complex::new(re, im));
            errors[k].push(stored_error);
        }
    }
    // One precision for all coefficient parts (the bank stores them so).
    let bits = coefficients
        .iter()
        .flatten()
        .map(|z| z.re.prec().max(z.im.prec()))
        .max()
        .unwrap_or(2);
    for value in coefficients.iter_mut().flatten() {
        value.re.set_prec(bits);
        value.im.set_prec(bits);
    }
    let mut verified = if digits.is_finite() {
        (digits.floor().max(0.0) as u32).min(model.digits_cap)
    } else {
        model.digits_cap
    };
    let mut out = Record {
        point: point.to_vec(),
        root_sheets,
        cell,
        coefficients,
        errors,
        verified_digits: verified,
        provenance: provenance.to_owned(),
    };
    while v2::validate_accuracy(&out).is_err() {
        if verified == 0 {
            return Err(Error::Accuracy("a converted record does not hold even 0 digits".into()));
        }
        verified -= 1;
        out.verified_digits = verified;
    }
    Ok(out)
}

/// A grid file with its point.
#[derive(Clone, Debug)]
pub struct GridFile {
    /// Path of the record file.
    pub path: PathBuf,
    /// `(pp4, s, t)`.
    pub point: [Rational; 3],
}

impl GridFile {
    /// `sqrt(s)` in GeV.
    pub fn sqrt_s(&self, mass: Mass) -> f64 {
        (&self.point[1] * &mass.mass_squared()).to_f64().sqrt()
    }

    /// The angle variable `z = -t/(s - mH^2)` of the grid.
    pub fn z(&self, mass: Mass) -> f64 {
        let m2 = mass.mass_squared();
        let s = &self.point[1] * &m2;
        let t = &self.point[2] * &m2;
        (-(&t / &(&s - &grid_mh2()))).to_f64()
    }
}

/// The `DataPoints` files of one system and mass, sorted by `(s, t)`.
pub fn list_data_points(system: System, mass: Mass, grid_root: &Path, threads: usize) -> Result<Vec<GridFile>> {
    let directory = grid_root.join(system.grid_name()).join("DataPoints");
    let mut paths: Vec<PathBuf> = std::fs::read_dir(&directory)?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|x| x == "m"))
        .collect();
    paths.sort();
    let pp4 = mass.pp4();
    let read = |path: &PathBuf| -> Result<Option<GridFile>> {
        use std::io::Read;
        let mut head = vec![0u8; 4096];
        let mut file = std::fs::File::open(path)?;
        let mut length = 0;
        loop {
            let n = file.read(&mut head[length..])?;
            if n == 0 {
                break;
            }
            length += n;
            if head[..length].windows(2).any(|w| w == b"|>") || length == head.len() {
                break;
            }
        }
        let point = grid::parse_point(&head[..length])?;
        let record = GridRecord { point, values: vec![], errors: None };
        let point = record.one_mass_point()?;
        Ok((point[0] == pp4).then(|| GridFile { path: path.clone(), point }))
    };
    // on a private pool of `threads` workers; on a platform without threads on this thread
    let files: Vec<Option<GridFile>> = crate::cache::on_workers(threads, || {
        if crate::platform::THREADS {
            paths.par_iter().map(read).collect::<Result<Vec<_>>>()
        } else {
            paths.iter().map(read).collect()
        }
    })??;
    let mut files: Vec<GridFile> = files.into_iter().flatten().collect();
    files.sort_by(|a, b| {
        a.point[1]
            .partial_cmp(&b.point[1])
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(a.point[2].partial_cmp(&b.point[2]).unwrap_or(std::cmp::Ordering::Equal))
    });
    Ok(files)
}

/// The result of a conversion.
#[derive(Clone, Debug, Serialize)]
pub struct ConversionReport {
    /// System.
    pub system: String,
    /// Mass.
    pub mass: Mass,
    /// Output file.
    pub output: PathBuf,
    /// Records written.
    pub records: usize,
    /// File size.
    pub bytes: u64,
    /// Records per verified-digit count.
    pub verified_digits: BTreeMap<u32, usize>,
    /// Fraction of coefficients that are exact zeros in the bank.
    pub zero_fraction: f64,
    /// `sqrt(s)` range in GeV.
    pub sqrt_s: (f64, f64),
    /// Seconds.
    pub seconds: f64,
    /// The error model used.
    pub model: ErrorModel,
}

/// Convert `files` (one system and mass, in the order given) into one bank file.
pub fn convert_files(
    system: System,
    mass: Mass,
    files: &[GridFile],
    model: &ErrorModel,
    output: &Path,
    threads: usize,
) -> Result<ConversionReport> {
    let clock = std::time::Instant::now();
    let cells = SingularSet::of(system)?;
    let layout = Layout::qcd(system)?;
    let text = provenance(system, mass, model);
    let mut writer = v2::Writer::create(output, &layout)?;
    // one pool for all chunks; none on a platform without threads, where the records are
    // encoded on this thread
    let pool = crate::cache::worker_pool(threads)?;
    let mut digits: BTreeMap<u32, usize> = BTreeMap::new();
    let (mut zeros, mut total) = (0usize, 0usize);
    for chunk in files.chunks(256) {
        let encode = |file: &GridFile| -> Result<(Vec<u8>, v2::Head, u32, usize)> {
            let record = grid::parse_record(&std::fs::read(&file.path)?)
                .map_err(|e| Error::InvalidInput(format!("{}: {e}", file.path.display())))?;
            let converted = convert_record(system, mass, cells, &record, model, &text)
                .map_err(|e| Error::InvalidInput(format!("{}: {e}", file.path.display())))?;
            let zeros = converted
                .coefficients
                .iter()
                .flatten()
                .filter(|z| z.re.to_f64() == 0.0 && z.im.to_f64() == 0.0)
                .count();
            let (payload, head) = v2::encode(&layout, &converted)?;
            Ok((payload, head, converted.verified_digits, zeros))
        };
        let encoded: Vec<(Vec<u8>, v2::Head, u32, usize)> = match &pool {
            Some(pool) => pool.install(|| chunk.par_iter().map(encode).collect::<Result<Vec<_>>>())?,
            None => chunk.iter().map(encode).collect::<Result<Vec<_>>>()?,
        };
        for (payload, head, verified, zero_count) in encoded {
            writer.add_encoded(&payload, head, &text)?;
            *digits.entry(verified).or_insert(0) += 1;
            zeros += zero_count;
            total += layout.orders * layout.masters;
        }
    }
    let written = writer.finish()?;
    let sqrt_s = files.iter().map(|f| f.sqrt_s(mass)).fold((f64::INFINITY, 0f64), |(a, b), x| (a.min(x), b.max(x)));
    Ok(ConversionReport {
        system: system.name().to_owned(),
        mass,
        output: written.path,
        records: written.records,
        bytes: written.bytes,
        verified_digits: digits,
        zero_fraction: zeros as f64 / total.max(1) as f64,
        sqrt_s,
        seconds: clock.elapsed().as_secs_f64(),
        model: model.clone(),
    })
}

/// How a stored record compares with its source file.
#[derive(Clone, Debug, Serialize)]
pub struct LosslessCheck {
    /// The source file.
    pub file: String,
    /// Coefficients compared.
    pub coefficients: usize,
    /// Largest `|stored - source| / stored error` over the inexact coefficients (at most
    /// `2^-guard_bits / sqrt(2)`-ish when the rounding is as specified).
    pub max_deviation_over_error: f64,
    /// Largest `|stored - source|` relative to the grid step `2^(E - guard)` per part
    /// (at most 1/2 for round-to-nearest).
    pub max_part_deviation_over_step: f64,
    /// Exact zeros of the source that are exact zeros in the bank (all must be).
    pub exact_zeros_kept: usize,
    /// Source values that became zero by rounding (numerical zeros below the grid step).
    pub rounded_to_zero: usize,
    /// Whether every check passed.
    pub ok: bool,
}

/// Compare a stored record with the source record it was converted from: every value
/// must be the source value rounded to the record's binary grid, within half a grid step
/// per part, and within the stored error.
pub fn check_lossless(record: &Record, source: &GridRecord, model: &ErrorModel, file: &str) -> Result<LosslessCheck> {
    let bits = 512;
    let mut check = LosslessCheck {
        file: file.to_owned(),
        coefficients: 0,
        max_deviation_over_error: 0.0,
        max_part_deviation_over_step: 0.0,
        exact_zeros_kept: 0,
        rounded_to_zero: 0,
        ok: true,
    };
    if record.point != source.one_mass_point()?.to_vec() {
        check.ok = false;
        return Ok(check);
    }
    let guard = 2f64.powi(model.guard_bits as i32);
    for (i, row) in source.values.iter().enumerate() {
        for (k, value) in row.iter().enumerate() {
            check.coefficients += 1;
            let stored = &record.coefficients[k][i];
            let error = nearest_f64(&record.errors[k][i]);
            let exact_zero = value.re.is_exact()
                && value.im.is_exact()
                && value.re.to_rational().is_zero()
                && value.im.to_rational().is_zero();
            let stored_zero = stored.re.to_f64() == 0.0 && stored.im.to_f64() == 0.0;
            if exact_zero {
                if stored_zero && error == 0.0 {
                    check.exact_zeros_kept += 1;
                } else {
                    check.ok = false;
                }
                continue;
            }
            if stored_zero {
                check.rounded_to_zero += 1;
            }
            let step = error / (1.0 + 1.0 / guard) / guard;
            let mut deviation_squared = 0.0;
            for (part, source_part) in [(&stored.re, &value.re), (&stored.im, &value.im)] {
                let exact = part
                    .try_to_rational()
                    .ok_or_else(|| Error::InvalidInput("stored value not finite".into()))?;
                let difference = (&exact - &source_part.to_rational()).abs();
                let d = nearest_f64(&Float::from_rational_round(&difference, bits, symbolica::domains::backend::float::RoundingDirection::Up));
                deviation_squared += d * d;
                if step > 0.0 {
                    check.max_part_deviation_over_step = check.max_part_deviation_over_step.max(d / step);
                    if d / step > 0.5 + 1e-9 {
                        check.ok = false;
                    }
                } else if d != 0.0 {
                    check.ok = false;
                }
            }
            if error > 0.0 {
                let ratio = deviation_squared.sqrt() / error;
                check.max_deviation_over_error = check.max_deviation_over_error.max(ratio);
                if ratio > 1.0 {
                    check.ok = false;
                }
            }
        }
    }
    Ok(check)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cache::grid::{Decimal, GridValue};
    use crate::masters::systems::ORDERS;

    /// The embedded node banks stand at the end of the default directories when the build
    /// has them, and are found like the files of a directory; a real directory before them
    /// wins.
    #[test]
    fn the_embedded_banks_are_the_last_of_the_default_directories() {
        let directories = default_bank_dirs();
        let label = PathBuf::from(EMBEDDED_QCD_DIRECTORY);
        assert_eq!(directories.last() == Some(&label), EMBEDDED_QCD_BANK);
        assert_eq!(directories.iter().filter(|d| **d == label).count(), usize::from(EMBEDDED_QCD_BANK));
        for system in System::ALL {
            for mass in Mass::ALL {
                let name = format!("{}-{}.pphj", system.name(), mass.name());
                let found = bank_files(std::slice::from_ref(&label), system, mass);
                if EMBEDDED_QCD_BANK {
                    assert_eq!(found, vec![label.join(&name)]);
                    assert_eq!(v2::BankFile::open(&found[0]).unwrap().len(), 44);
                } else {
                    assert!(found.is_empty());
                }
                // the shipped files of the source tree come first
                let shipped = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/cache/qcd");
                let found = bank_files(&[shipped.clone(), label.clone()], system, mass);
                assert_eq!(found, vec![shipped.join(&name)]);
            }
        }
    }

    fn decimal(digits: &str, exponent: i64, mark: f64) -> GridReal {
        GridReal::Inexact(Decimal {
            mantissa: digits.parse().unwrap(),
            exponent,
            mark: Some(Mark::Precision(mark)),
        })
    }

    fn exact(n: i64) -> GridReal {
        GridReal::Exact(Rational::from(n))
    }

    /// A one-loop record at a physical top-mass point: master 1 is (1, 0, 0.82..., ...),
    /// masters 2.. have exact zeros at eps^0, values of size up to 50 above, and master 14
    /// a value of -3.3e-165 at eps^3 that lies below the rounding grid (stored as zero with its error).
    fn sample() -> GridRecord {
        let mut values = Vec::new();
        for i in 0..14 {
            let mut row = Vec::new();
            for k in 0..ORDERS {
                let value = if i == 0 && k == 0 {
                    GridValue { re: decimal("10", -1, 100.0), im: exact(0) }
                } else if k == 0 && i > 0 {
                    GridValue { re: exact(0), im: exact(0) }
                } else if i == 13 && k == 3 {
                    GridValue { re: decimal("-33", -166, 16.0), im: exact(0) }
                } else {
                    let digits = format!("{}123456789012345678901234567890123456789", (i * 7 + k) % 50 + 1);
                    GridValue {
                        re: decimal(&digits, -40, 100.0),
                        im: decimal(&format!("-{digits}"), -41, 99.5),
                    }
                };
                row.push(value);
            }
            values.push(row);
        }
        GridRecord {
            point: BTreeMap::from([
                ("pp4".to_owned(), Rational::from((12, 23))),
                ("s".to_owned(), Rational::from(40)),
                ("t".to_owned(), Rational::from(-10)),
            ]),
            values,
            errors: None,
        }
    }

    fn setup() -> (&'static SingularSet, ErrorModel) {
        let model = ErrorModel {
            relative: 1e-23,
            guard_bits: 24,
            digits_cap: 30,
        };
        (SingularSet::of(System::OneLoop).unwrap(), model)
    }

    #[test]
    fn conversion_rounds_below_the_error_and_keeps_exact_zeros() {
        let (cells, model) = setup();
        let source = sample();
        let text = provenance(System::OneLoop, Mass::Top, &model);
        let record = convert_record(System::OneLoop, Mass::Top, cells, &source, &model, &text).unwrap();
        crate::cache::v2::validate_accuracy(&record).unwrap();
        // Largest coefficient of size ~50, rho = 1e-23: about 21 digits for the small ones.
        assert!((19..=22).contains(&record.verified_digits), "{}", record.verified_digits);
        assert_eq!(record.root_sheets, vec![false; 11]);
        assert_eq!(record.cell, cells.signs(&record.point));
        assert_eq!(record.cell.len(), cells.len());
        // Exact zeros stay exact with error zero; the numerical zero is rounded to zero but
        // keeps its error.
        assert_eq!(record.coefficients[0][1].re.to_f64(), 0.0);
        assert_eq!(record.errors[0][1].to_f64(), 0.0);
        assert_eq!(record.coefficients[3][13].re.to_f64(), 0.0);
        assert!(record.errors[3][13].to_f64() > 0.0);
        // The stored error is 2^E (1 + 2^-24) with 2^E >= rho * scale.
        let e = record.errors[2][5].to_f64();
        let scale = (0..ORDERS).map(|k| magnitude(&source, 5, k)).fold(0.0, f64::max);
        assert!(e >= 1e-23 * scale && e <= 2.0 * 1e-23 * scale * (1.0 + 1e-7));
        let check = check_lossless(&record, &source, &model, "sample").unwrap();
        assert!(check.ok, "{check:?}");
        assert_eq!(check.exact_zeros_kept, 13);
        assert_eq!(check.rounded_to_zero, 1);
        assert!(check.max_part_deviation_over_step <= 0.5);
        // A changed value is caught.
        let mut changed = record.clone();
        changed.coefficients[2][4].re = Float::with_val(changed.coefficients[2][4].re.prec(), 1);
        assert!(!check_lossless(&changed, &source, &model, "changed").unwrap().ok);
        // It encodes, and a bottom-mass conversion of a top record is refused.
        let layout = Layout::qcd(System::OneLoop).unwrap();
        v2::encode(&layout, &record).unwrap();
        assert!(convert_record(System::OneLoop, Mass::Bottom, cells, &source, &model, &text).is_err());
    }

    #[test]
    fn precision_marks_raise_but_never_set_the_error() {
        let (cells, model) = setup();
        let mut source = sample();
        // A large value with only 20 digits of precision: its error must cover 10^-20 |v|.
        source.values[4][2].re = decimal("4", 1, 20.0);
        let text = provenance(System::OneLoop, Mass::Top, &model);
        let record = convert_record(System::OneLoop, Mass::Top, cells, &source, &model, &text).unwrap();
        assert!(record.errors[2][4].to_f64() >= 40.0 * 1e-20);
        assert!(record.verified_digits <= 19);
    }

    #[test]
    fn grid_masses() {
        assert_eq!(Mass::of_pp4(&Rational::from((12, 23))), Some(Mass::Top));
        assert_eq!(Mass::of_pp4(&Rational::from((390625, 441))), Some(Mass::Bottom));
        assert_eq!(&grid_mh2() / &Mass::Top.mass_squared(), Mass::Top.pp4());
        assert_eq!(&grid_mh2() / &Mass::Bottom.mass_squared(), Mass::Bottom.pp4());
        assert_eq!(Mass::parse("Bottom").unwrap(), Mass::Bottom);
        assert!(Mass::parse("charm").is_err());
    }
}
