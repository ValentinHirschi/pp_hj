//! QCD form factors at the points where the master integrals are known: the exact nodes of
//! the boundary grid (point banks of schema version 2, `pp_hj_cache qcd`) and points whose
//! DiffExp vectors are given. No transport: every other point is refused.
//!
//! [`NodeProvider`] implements [`QcdFormFactorProvider`] for the six two-loop pieces and the
//! one-loop pieces at `eps^0..eps^2` (the orders of `g g > H g` beyond `eps^0` that the
//! closed forms of [`super::one_loop`] do not give). For each point it
//!
//! 1. finds the stored point of every loop mass the piece needs: the same mass ratio
//!    `mH^2/m^2` and the same `(s, t_ch)` or `(s, u_ch)` in units of `m^2` as the request,
//!    within a relative [`NodeProvider::with_snap`] (default `1e-13`); the evaluation then
//!    runs at the stored, exact point;
//! 2. turns the DiffExp vectors into the amplitudes' master integrals
//!    ([`crate::qcd_amplitude::form_factors::masters_from_vectors`], relabelled with `t <-> u`
//!    where the stored point is the crossed one);
//! 3. evaluates the plugin's form factors with the precision ladder of
//!    [`crate::qcd_amplitude::form_factors::QcdFormFactorEvaluator`] (target
//!    [`NodeProvider::with_target`], default `1e-12` of each form factor's scale) for the
//!    amplitude set and invariants of the subprocess (`q~ g > H q~` and `g q~ > H q~` from
//!    `qqhg2` with the two form factors exchanged);
//! 4. converts them to pp_hj's normalisation ([`super::one_loop::from_plugin`]).
//!
//! The renormalisation settings are those of [`TwoLoopInputs`] (`nf`, the schemes). The
//! error bounds are the evaluator's estimates (rounding and master errors), with what is
//! dropped beyond `eps^-2` and `L^2` added. Results are kept (up to
//! [`CACHE_ENTRIES`], keyed by the piece, the subprocess, the binary64 point, the masses
//! and the settings), since the evaluator asks for the same piece in several modes.

use std::collections::HashMap;
use std::path::Path;
use std::sync::{Arc, Mutex};

use symbolica::domains::float::{Complex, Float, RealLike};
use symbolica::domains::rational::Rational;

use super::one_loop;
use super::options::Scheme;
use super::provider::{LaurentFormFactors, QcdFormFactorProvider, TwoLoopInputs};
use super::subprocess::{Channel, Subprocess};
use crate::cache::v2::{BankFile, CODE_QCD_ONE_LOOP, CODE_QCD_TWO_LOOP};
use crate::kinematics::KinematicsBatch;
use crate::qcd_amplitude::coefficients::{AmplitudeSet, CounterTermSettings, QcdPiece, QcdPoint};
use crate::qcd_amplitude::form_factors::{QcdFormFactorEvaluator, QcdFormFactors, QcdRequest, masters_from_vectors};
use crate::qcd_amplitude::labels::MassLabel;
use crate::qcd_amplitude::masters::{DiffExpVector, MasterRules, ORDERS};
use crate::{Contribution, Error, Result};

type C = Complex<f64>;

/// Working precision of the master values (bits).
const MASTER_BITS: u32 = 256;

/// The default relative distance within which a requested point or mass ratio is taken
/// to be a stored one.
pub const DEFAULT_SNAP: f64 = 1e-13;

/// The largest number of results kept by a [`NodeProvider`] (the cache is emptied when
/// it is full).
pub const CACHE_ENTRIES: usize = 4096;

/// What a result depends on: piece, subprocess, the point and masses as binary64 bits,
/// `nf` and the schemes.
type CacheKey = (QcdPiece, Subprocess, [u64; 5], u8, bool, bool);

/// The plugin's piece of a QCD contribution.
pub fn piece(contribution: Contribution) -> Option<QcdPiece> {
    Some(match contribution {
        Contribution::TopLoop => QcdPiece::Top,
        Contribution::BottomLoop => QcdPiece::Bottom,
        Contribution::TopTwoLoopQcd => QcdPiece::TopQcd,
        Contribution::TopTwoLoopTopBubble => QcdPiece::TopTopBubble,
        Contribution::TopTwoLoopBottomBubble => QcdPiece::TopBottomBubble,
        Contribution::BottomTwoLoopQcd => QcdPiece::BottomQcd,
        Contribution::BottomTwoLoopBottomBubble => QcdPiece::BottomBottomBubble,
        Contribution::BottomTwoLoopTopBubble => QcdPiece::BottomTopBubble,
        _ => return None,
    })
}

/// The amplitude set of a subprocess, whether its invariant `t_ch` is pp_hj's `u`, and
/// whether its two form factors are those of the set exchanged (`q~ g > H q~`: `qqhg2`
/// with `FF1 <-> FF2`, never the defective `qqhg3` files).
pub fn amplitude_set(subprocess: Subprocess) -> (AmplitudeSet, bool, bool) {
    let set = match subprocess.channel() {
        Channel::GgHg => AmplitudeSet::Gghg,
        Channel::QQbarHg => AmplitudeSet::Qqhg1,
        Channel::QgHq | Channel::QbargHqbar => AmplitudeSet::Qqhg2,
    };
    (set, subprocess.beams_swapped(), subprocess.channel() == Channel::QbargHqbar)
}

/// A stored DiffExp vector.
struct Stored {
    mass: MassLabel,
    loops: u8,
    vector: DiffExpVector<Float>,
}

/// An opened bank of one system and loop mass.
struct Bank {
    mass: MassLabel,
    loops: u8,
    pp4: Rational,
    /// `(s, t)/m^2` of every record in binary64, for the lookup of binary64 points.
    coordinates: Vec<[f64; 2]>,
    file: BankFile,
    name: String,
}

/// The form factors at stored points (module documentation).
pub struct NodeProvider {
    vectors: Vec<Stored>,
    banks: Vec<Bank>,
    target: f64,
    max_bits: u32,
    snap: f64,
    cache: Mutex<HashMap<CacheKey, LaurentFormFactors>>,
}

impl std::fmt::Debug for NodeProvider {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("NodeProvider")
            .field("vectors", &self.vectors.len())
            .field("banks", &self.banks.iter().map(|b| b.name.as_str()).collect::<Vec<_>>())
            .field("target", &self.target)
            .field("max_bits", &self.max_bits)
            .field("snap", &self.snap)
            .finish()
    }
}

impl Default for NodeProvider {
    fn default() -> Self {
        Self::new()
    }
}

/// The values and error estimates of a bank record as a DiffExp vector at `MASTER_BITS`.
fn vector_of_record(record: &crate::cache::v2::Record, leading: i8) -> Result<DiffExpVector<Float>> {
    if leading != 0 || record.coefficients.len() != ORDERS {
        return Err(Error::InvalidInput(format!(
            "a QCD master record holds eps^0..eps^{} (leading power {leading}, {} orders)",
            ORDERS - 1,
            record.coefficients.len()
        )));
    }
    if record.root_sheets.iter().any(|&sheet| sheet) {
        return Err(Error::Unsupported(
            "a master record on a non-principal root sheet (the grid's records are all principal)".into(),
        ));
    }
    let prototype = Float::new(MASTER_BITS);
    let widen = |x: &Float| {
        let mut y = x.clone();
        y.set_prec(prototype.prec());
        y
    };
    let masters = record.coefficients[0].len();
    let values = (0..masters)
        .map(|i| {
            let series: Vec<Complex<Float>> = (0..ORDERS)
                .map(|k| {
                    let z = &record.coefficients[k][i];
                    Complex::new(widen(&z.re), widen(&z.im))
                })
                .collect();
            series.try_into().map_err(|_| Error::InvalidInput("six orders".into()))
        })
        .collect::<Result<Vec<_>>>()?;
    let errors = (0..masters)
        .map(|i| std::array::from_fn(|k| record.errors[k][i].to_f64()))
        .collect();
    // the bank's coordinates are pp4, s, t; the vector's s, t, pp4
    Ok(DiffExpVector {
        point: [record.point[1].clone(), record.point[2].clone(), record.point[0].clone()],
        values,
        errors,
    })
}

/// Whether `x` and the exact `y` agree to the relative `snap`.
fn near(x: f64, y: &Rational, snap: f64) -> bool {
    let y = y.to_f64();
    (x - y).abs() <= snap * y.abs().max(f64::MIN_POSITIVE)
}

/// A vector found for a request: the vector, and whether it is at the crossed point.
struct Found {
    vector: DiffExpVector<Float>,
    crossed: bool,
}

impl NodeProvider {
    /// An empty provider (add banks or vectors).
    pub fn new() -> Self {
        Self {
            vectors: Vec::new(),
            banks: Vec::new(),
            target: 1e-12,
            max_bits: 848,
            snap: DEFAULT_SNAP,
            cache: Mutex::new(HashMap::new()),
        }
    }

    /// A provider over the QCD banks (`qcd-*.pphj`) of a directory, e.g. the shipped subset
    /// `data/cache/qcd` or the full banks of the release.
    ///
    /// # Errors
    /// An unreadable directory or bank; a directory without QCD banks.
    pub fn from_bank_dir(dir: &Path) -> Result<Self> {
        let mut provider = Self::new();
        provider.add_bank_dir(dir)?;
        Ok(provider)
    }

    /// A provider over the QCD banks where pp_hj looks for them
    /// ([`crate::masters::banks::default_bank_dirs`]: the release assets installed in
    /// `$PP_HJ_CACHE_DIR/qcd`, else the shipped subset), per system and mass the first
    /// directory that has the bank (whole or in parts).
    ///
    /// # Errors
    /// An unreadable bank; no QCD bank at all.
    pub fn from_default_banks() -> Result<Self> {
        use crate::masters::banks::{Mass, bank_files, default_bank_dirs};
        use crate::masters::System;
        let directories = default_bank_dirs();
        let mut provider = Self::new();
        for system in [System::OneLoop, System::TwoLoop] {
            for mass in Mass::ALL {
                for path in bank_files(&directories, system, mass) {
                    provider.add_bank(&path)?;
                }
            }
        }
        if provider.banks.is_empty() {
            return Err(Error::Cache(format!(
                "no QCD banks in {}",
                directories.iter().map(|d| d.display().to_string()).collect::<Vec<_>>().join(", ")
            )));
        }
        Ok(provider)
    }

    /// The relative precision target of the form factors (each against its form factor's
    /// largest coefficient; default `1e-12`).
    pub fn with_target(mut self, target: f64) -> Self {
        self.target = target;
        self
    }

    /// The largest MPFR precision of the ladder in bits (default 848).
    pub fn with_max_bits(mut self, bits: u32) -> Self {
        self.max_bits = bits;
        self
    }

    /// The relative distance within which a requested point or mass ratio is taken to be a
    /// stored one (default [`DEFAULT_SNAP`]).
    pub fn with_snap(mut self, snap: f64) -> Self {
        self.snap = snap;
        self
    }

    /// Add every `qcd-*.pphj` bank of a directory ([`Self::add_bank`]).
    ///
    /// # Errors
    /// As [`Self::add_bank`]; a directory without QCD banks.
    pub fn add_bank_dir(&mut self, dir: &Path) -> Result<()> {
        let mut paths: Vec<_> = std::fs::read_dir(dir)
            .map_err(|e| Error::Cache(format!("{}: {e}", dir.display())))?
            .filter_map(|entry| entry.ok().map(|e| e.path()))
            .filter(|p| {
                p.extension().is_some_and(|x| x == "pphj")
                    && p.file_name().and_then(|n| n.to_str()).is_some_and(|n| n.starts_with("qcd-"))
            })
            .collect();
        paths.sort();
        if paths.is_empty() {
            return Err(Error::Cache(format!("{}: no QCD banks (qcd-*.pphj)", dir.display())));
        }
        for path in paths {
            self.add_bank(&path)?;
        }
        Ok(())
    }

    /// Add a QCD point bank (schema version 2). The loop order is the file's family, the
    /// loop mass that of its mass ratio `pp4 = mH^2/m^2` (the grid's `12/23` for the top,
    /// `390625/441` for the bottom).
    ///
    /// # Errors
    /// An unreadable or empty bank, another family, or an unknown mass ratio.
    pub fn add_bank(&mut self, path: &Path) -> Result<()> {
        let file = BankFile::open(path)?;
        let loops = match file.layout.code {
            CODE_QCD_ONE_LOOP => 1,
            CODE_QCD_TWO_LOOP => 2,
            code => {
                return Err(Error::InvalidInput(format!(
                    "{}: family code {code} is not a QCD master family",
                    path.display()
                )));
            }
        };
        let Some(first) = file.index.first() else {
            return Err(Error::Cache(format!("{}: an empty bank", path.display())));
        };
        let pp4 = first.head.point[0].clone();
        let mass = match crate::masters::banks::Mass::of_pp4(&pp4) {
            Some(crate::masters::banks::Mass::Top) => MassLabel::Top,
            Some(crate::masters::banks::Mass::Bottom) => MassLabel::Bottom,
            None => {
                return Err(Error::InvalidInput(format!(
                    "{}: the mass ratio pp4 = {pp4} is neither the grid's top nor its bottom",
                    path.display()
                )));
            }
        };
        if file.index.iter().any(|entry| entry.head.point[0] != pp4) {
            return Err(Error::InvalidInput(format!(
                "{}: the bank holds more than one mass ratio",
                path.display()
            )));
        }
        let coordinates = file.index.iter().map(|e| [e.head.point[1].to_f64(), e.head.point[2].to_f64()]).collect();
        self.banks.push(Bank {
            mass,
            loops,
            pp4,
            coordinates,
            name: path.display().to_string(),
            file,
        });
        Ok(())
    }

    /// Add a DiffExp vector of the top or bottom loop (`mass` [`MassLabel::Top`] or
    /// [`MassLabel::Bottom`]) at its point `(s, t, mH^2)/m^2`; one loop for 14 masters, two
    /// loops for 447.
    ///
    /// # Errors
    /// Another mass label or number of masters.
    pub fn insert(&mut self, mass: MassLabel, vector: DiffExpVector<Float>) -> Result<()> {
        if !matches!(mass, MassLabel::Top | MassLabel::Bottom) {
            return Err(Error::InvalidInput("a stored vector belongs to the top or the bottom loop".into()));
        }
        let loops = match vector.values.len() {
            14 => 1,
            447 => 2,
            n => return Err(Error::InvalidInput(format!("a QCD DiffExp vector has 14 or 447 masters, got {n}"))),
        };
        let prototype = Float::new(MASTER_BITS);
        let mut vector = vector;
        for series in vector.values.iter_mut() {
            for z in series.iter_mut() {
                z.re.set_prec(prototype.prec());
                z.im.set_prec(prototype.prec());
            }
        }
        self.vectors.push(Stored { mass, loops, vector });
        Ok(())
    }

    /// The number of stored vectors and bank records.
    pub fn len(&self) -> usize {
        self.vectors.len() + self.banks.iter().map(|b| b.file.len()).sum::<usize>()
    }

    /// Whether nothing is stored.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The stored mass ratio `pp4 = mH^2/m^2` of `mass` that matches `ratio`.
    fn mass_ratio(&self, mass: MassLabel, ratio: f64) -> Option<Rational> {
        self.vectors
            .iter()
            .filter(|v| v.mass == mass)
            .map(|v| &v.vector.point[2])
            .chain(self.banks.iter().filter(|b| b.mass == mass).map(|b| &b.pp4))
            .find(|pp4| near(ratio, pp4, self.snap))
            .cloned()
    }

    /// The vector of `mass` and `loops` at `(s, x, pp4)` in units of `m^2` (exactly, or to the
    /// snap when `approximate`), or at `(s, mh2 - s - x)` (crossed).
    fn find(&self, mass: MassLabel, loops: u8, pp4: &Rational, s: &Point, x: &Point, approximate: bool) -> Result<Option<Found>> {
        // exact: rationals in units of m^2; approximate: binary64 in units of m^2
        for crossed in [false, true] {
            let target_t = if crossed { s.crossed(x, pp4) } else { x.clone() };
            for stored in self.vectors.iter().filter(|v| v.mass == mass && v.loops == loops) {
                let p = &stored.vector.point;
                if &p[2] == pp4 && s.matches(&p[0], approximate, self.snap) && target_t.matches(&p[1], approximate, self.snap) {
                    return Ok(Some(Found { vector: stored.vector.clone(), crossed }));
                }
            }
            for bank in self.banks.iter().filter(|b| b.mass == mass && b.loops == loops && &b.pp4 == pp4) {
                let index = match (s, &target_t) {
                    (Point::Exact(a), Point::Exact(b)) => bank.file.find(&[pp4.clone(), a.clone(), b.clone()]),
                    // the stored point within the snap (the bank holds one mass ratio)
                    _ => {
                        let (x, y) = (s.value(), target_t.value());
                        let close = |a: f64, b: f64| (a - b).abs() <= self.snap * b.abs().max(f64::MIN_POSITIVE);
                        bank.coordinates.iter().position(|&[a, b]| close(x, a) && close(y, b))
                    }
                };
                if let Some(i) = index {
                    let record = bank.file.record(i)?;
                    let vector = vector_of_record(&record, bank.file.layout.leading)?;
                    return Ok(Some(Found { vector, crossed }));
                }
            }
        }
        Ok(None)
    }

    /// The form factors of `piece` for `subprocess` at point `index` of the batch, as a
    /// Laurent series in pp_hj's normalisation.
    fn evaluate(
        &self,
        piece: QcdPiece,
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        index: usize,
        inputs: &TwoLoopInputs,
    ) -> Result<LaurentFormFactors> {
        let k = points.get(index);
        let (set, beams_swapped, exchange) = amplitude_set(subprocess);
        let (s_ch, t_ch) = if beams_swapped { (k.s, k.u) } else { (k.s, k.t) };
        let needs = piece.needs();
        let mh2 = Rational::try_from(inputs.mh2)
            .map_err(|_| Error::InvalidInput(format!("MH^2 = {} is not finite", inputs.mh2)))?;
        // the masses: top first, then bottom
        let mut wanted: Vec<(MassLabel, u8)> = Vec::new();
        for (flag, mass, loops) in [
            (needs[0], MassLabel::Top, 1),
            (needs[2], MassLabel::Top, 2),
            (needs[1], MassLabel::Bottom, 1),
            (needs[3], MassLabel::Bottom, 2),
        ] {
            if flag {
                wanted.push((mass, loops));
            }
        }
        let mut ratios: Vec<(MassLabel, Rational)> = Vec::new();
        for mass in [MassLabel::Top, MassLabel::Bottom] {
            if !wanted.iter().any(|(m, _)| *m == mass) {
                continue;
            }
            let m = if mass == MassLabel::Top { inputs.mt } else { inputs.mb };
            let ratio = inputs.mh2 / (m * m);
            let pp4 = self.mass_ratio(mass, ratio).ok_or_else(|| {
                Error::Unsupported(format!(
                    "no stored {} master integrals at mH^2/m^2 = {ratio} (the QCD grid's nodes are at \
                     MH = 125, MT = 125 sqrt(23/12), MB = 4.2): off the stored masses the masters need a \
                     transport, which this provider does not do",
                    mass.label()
                ))
            })?;
            ratios.push((mass, pp4));
        }
        // the first vector fixes the exact point; the others must be at the same one
        let mut exact: Option<(Rational, Rational, bool)> = None;
        let mut found: Vec<(MassLabel, u8, DiffExpVector<Float>)> = Vec::new();
        for &(mass, loops) in &wanted {
            let pp4 = &ratios.iter().find(|(m, _)| *m == mass).expect("a ratio per mass").1;
            let m2 = &mh2 / pp4;
            let hit = match &exact {
                None => self.find(mass, loops, pp4, &Point::Approximate(s_ch / m2.to_f64()), &Point::Approximate(t_ch / m2.to_f64()), true)?,
                Some((s, t, _)) => self.find(mass, loops, pp4, &Point::Exact(s / &m2), &Point::Exact(t / &m2), false)?,
            };
            let Some(hit) = hit else {
                return Err(Error::Unsupported(format!(
                    "point {index} (s = {}, t = {}, u = {}) is not a stored node of the {} {}-loop master \
                     integrals: it needs a transport from the boundary grid, which this provider does not do",
                    k.s,
                    k.t,
                    k.u,
                    mass.label(),
                    loops
                )));
            };
            let v_s = &hit.vector.point[0] * &m2;
            let v_t = &hit.vector.point[1] * &m2;
            match &exact {
                None => {
                    let t = if hit.crossed { &(&mh2 - &v_s) - &v_t } else { v_t };
                    exact = Some((v_s, t, hit.crossed));
                }
                Some((_, _, crossed)) if *crossed != hit.crossed => {
                    return Err(Error::InvalidInput(
                        "the stored master integrals of one point are at crossed points for different masses".into(),
                    ));
                }
                Some(_) => {}
            }
            found.push((mass, loops, hit.vector));
        }
        let (s_exact, t_exact, crossed) = exact.expect("every piece needs masters");
        let get = |mass: MassLabel, loops: u8| found.iter().find(|(m, l, _)| *m == mass && *l == loops).map(|(_, _, v)| v);
        let ratio_of = |mass: MassLabel| ratios.iter().find(|(m, _)| *m == mass).map(|(_, r)| &mh2 / r);
        // a mass the piece does not need: any positive placeholder (never used)
        let mt2 = ratio_of(MassLabel::Top).unwrap_or_else(|| Rational::from(1));
        let mb2 = ratio_of(MassLabel::Bottom).unwrap_or_else(|| Rational::from(1));
        let rules = MasterRules::shared()?;
        let masters = masters_from_vectors(
            &rules,
            (get(MassLabel::Top, 1), get(MassLabel::Top, 2)),
            (get(MassLabel::Bottom, 1), get(MassLabel::Bottom, 2)),
            &mt2,
            &mb2,
        )?;
        let masters = if crossed { masters.swap_tu() } else { masters };
        let point = QcdPoint {
            s: s_exact,
            t: t_exact,
            mh2: mh2.clone(),
            mt2,
            mb2,
        };
        let request = QcdRequest {
            settings: CounterTermSettings {
                nf: u32::from(inputs.nf),
                mass_on_shell: inputs.mass_scheme == Scheme::OnShell,
                yukawa_on_shell: inputs.yukawa_scheme == Scheme::OnShell,
            },
            target: self.target,
            max_bits: self.max_bits,
        };
        let ff = QcdFormFactorEvaluator.evaluate(set, piece, &point, &masters, &request)?;
        Ok(to_laurent(&ff, subprocess, k.s, k.t, k.u, exchange))
    }

    fn provide(
        &self,
        contribution: Contribution,
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        inputs: &TwoLoopInputs,
        loops: u8,
    ) -> Result<Vec<Result<LaurentFormFactors>>> {
        let piece = piece(contribution)
            .filter(|p| p.loops() == loops)
            .ok_or_else(|| Error::Unsupported(format!("{contribution:?} is not a {loops}-loop QCD piece")))?;
        Ok((0..points.len())
            .map(|index| {
                let k = points.get(index);
                let key: CacheKey = (
                    piece,
                    subprocess,
                    [k.s.to_bits(), k.t.to_bits(), inputs.mh2.to_bits(), inputs.mt.to_bits(), inputs.mb.to_bits()],
                    inputs.nf,
                    inputs.mass_scheme == Scheme::OnShell,
                    inputs.yukawa_scheme == Scheme::OnShell,
                );
                if let Some(hit) = self.cache.lock().unwrap_or_else(|e| e.into_inner()).get(&key) {
                    return Ok(hit.clone());
                }
                let result = self.evaluate(piece, subprocess, points, index, inputs)?;
                let mut cache = self.cache.lock().unwrap_or_else(|e| e.into_inner());
                if cache.len() >= CACHE_ENTRIES {
                    cache.clear();
                }
                cache.insert(key, result.clone());
                Ok(result)
            })
            .collect())
    }
}

/// A coordinate of a lookup, in units of the loop mass squared.
#[derive(Clone)]
enum Point {
    Exact(Rational),
    Approximate(f64),
}

impl Point {
    fn matches(&self, y: &Rational, approximate: bool, snap: f64) -> bool {
        match self {
            Point::Exact(x) => !approximate && x == y || approximate && near(x.to_f64(), y, snap),
            Point::Approximate(x) => near(*x, y, snap),
        }
    }

    /// The value in binary64.
    fn value(&self) -> f64 {
        match self {
            Point::Exact(r) => r.to_f64(),
            Point::Approximate(v) => *v,
        }
    }

    /// `pp4 - s - x`: the crossed invariant.
    fn crossed(&self, x: &Point, pp4: &Rational) -> Point {
        match (self, x) {
            (Point::Exact(s), Point::Exact(x)) => Point::Exact(&(pp4 - s) - x),
            _ => {
                let f = |p: &Point| match p {
                    Point::Exact(r) => r.to_f64(),
                    Point::Approximate(v) => *v,
                };
                Point::Approximate(pp4.to_f64() - f(self) - f(x))
            }
        }
    }
}

/// The plugin's form factors (per unit Yukawa coupling, without the fudge factor) of an
/// amplitude set as pp_hj's Laurent form factors of `subprocess` at `(s, t, u)`, with
/// `FF1 <-> FF2` when `exchange`.
fn to_laurent(ff: &QcdFormFactors, subprocess: Subprocess, s: f64, t: f64, u: f64, exchange: bool) -> LaurentFormFactors {
    let (lowest, highest) = if ff.leading_order < 0 { (-2, 0) } else { (0, 2) };
    let fudge = subprocess.channel().plugin_fudge_factor();
    let n_ff = ff.set.form_factors();
    let zero = C::new(0.0, 0.0);
    let order = |raw: &[C]| -> [C; 4] {
        let mut v = [zero; 4];
        for i in 0..n_ff {
            let j = if exchange && n_ff == 2 { 1 - i } else { i };
            v[i] = C::new(raw[j].re * fudge, raw[j].im * fudge);
        }
        v
    };
    // |factor| of each component of the map to pp_hj's normalisation
    let unit = one_loop::from_plugin(subprocess, &[C::new(fudge, 0.0); 4], s, t, u, 1.0);
    let factors: [f64; 4] = std::array::from_fn(|i| if i < n_ff { unit[i].re.hypot(unit[i].im) } else { 0.0 });
    // what is dropped beyond eps^lowest and L^2, on each form factor's scale
    let dropped = ff.dropped(lowest, 2);
    let mut coefficients = Vec::new();
    let mut errors = Vec::new();
    for o in lowest..=highest {
        let k = (o - ff.leading_order) as usize;
        let mut rows = [[zero; 4]; 3];
        let mut bounds = [[0.0; 4]; 3];
        for n in 0..3 {
            let Some(raw) = ff.coefficients.get(k).and_then(|r| r.get(n)) else {
                continue;
            };
            rows[n] = one_loop::from_plugin(subprocess, &order(raw), s, t, u, 1.0);
            let raw_errors = &ff.errors[k][n];
            for i in 0..n_ff {
                let j = if exchange && n_ff == 2 { 1 - i } else { i };
                let scale = ff
                    .coefficients
                    .iter()
                    .flatten()
                    .map(|r| r[j].re.hypot(r[j].im))
                    .fold(0.0, f64::max);
                bounds[n][i] = factors[i] * (raw_errors[j] + dropped * scale);
            }
        }
        coefficients.push(rows);
        errors.push(bounds);
    }
    LaurentFormFactors {
        leading_order: lowest as i8,
        coefficients,
        errors,
    }
}

impl QcdFormFactorProvider for NodeProvider {
    fn two_loop(
        &self,
        contribution: Contribution,
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        inputs: &TwoLoopInputs,
    ) -> Result<Vec<Result<LaurentFormFactors>>> {
        self.provide(contribution, subprocess, points, inputs, 2)
    }

    fn one_loop(
        &self,
        contribution: Contribution,
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        inputs: &TwoLoopInputs,
    ) -> Result<Vec<Result<LaurentFormFactors>>> {
        self.provide(contribution, subprocess, points, inputs, 1)
    }
}

/// A shared provider over the banks of a directory ([`NodeProvider::from_bank_dir`]).
///
/// # Errors
/// As [`NodeProvider::from_bank_dir`].
pub fn shared_from_bank_dir(dir: &Path) -> Result<Arc<NodeProvider>> {
    Ok(Arc::new(NodeProvider::from_bank_dir(dir)?))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pieces_and_sets() {
        assert_eq!(piece(Contribution::BottomTwoLoopTopBubble), Some(QcdPiece::BottomTopBubble));
        assert_eq!(piece(Contribution::Heft), None);
        assert_eq!(amplitude_set(Subprocess::GqbarHqbar), (AmplitudeSet::Qqhg2, true, true));
        assert_eq!(amplitude_set(Subprocess::QbarQHg), (AmplitudeSet::Qqhg1, true, false));
        assert_eq!(amplitude_set(Subprocess::GgHg), (AmplitudeSet::Gghg, false, false));
        let crossed = Point::Exact(Rational::from(3)).crossed(&Point::Exact(Rational::from(-1)), &Rational::from(1));
        assert!(matches!(crossed, Point::Exact(x) if x == Rational::from(-1)));
        assert!(NodeProvider::new().is_empty());
        // the shipped subset (or the installed banks): every system and mass
        let provider = NodeProvider::from_default_banks().unwrap();
        assert_eq!(provider.banks.len(), 4);
        assert!(provider.len() >= 4 * 44);
    }
}
