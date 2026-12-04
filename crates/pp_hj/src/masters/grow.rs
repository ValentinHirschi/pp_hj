//! Growth of the QCD grid during runs: transported master vectors kept as records of the
//! grid's grown layer ([`crate::grids::grown`]), so that later targets nearby start from
//! them.
//!
//! # The rules
//!
//! A two-loop vector that a transport delivered is kept when all of these hold:
//!
//! * **Usefulness.** The transport built at least [`GrowthRule::min_charts`] Taylor charts
//!   ([`DEFAULT_MIN_CHARTS`]): the nearest admissible record of its cell (official or
//!   grown) was far, so a record here shortens the transports of later targets around it.
//!   A transport next to a node or a grown record builds one or two charts, and its
//!   result is not kept, so the grown records stay apart and their number is bounded by
//!   the region a run explores, not by its number of points. One-loop vectors are never
//!   kept (their transports take milliseconds), nor vectors at a mass ratio other than the
//!   grid's (`MT`, `MB` off the grid: the banks hold one mass ratio each).
//! * **Accuracy.** The transport ran at the default target ([`super::engine::DEFAULT_TRANSPORT_TARGET`],
//!   1e-16, or a tighter one, whatever precision the caller asked for) and met it; the
//!   record, its errors rounded up to the binary grid it is stored on, claims at least the
//!   grid's standard of verified digits ([`crate::grids::qcd_standard`]: 17 for the two-loop
//!   top bank, 11 for the bottom one); and no master's largest error exceeds
//!   [`GrowthRule::max_excess`] (1e6) times the official accuracy of that master, `rho` times
//!   its largest coefficient ([`excess`]; official records have at most 2). A transported
//!   vector carries the errors of its official source along the path, amplified where the
//!   masters cancel: 4e3 to 1.4e7 times `rho` in a random scan (median 8e4), and a tighter
//!   transport target does not lower that (it is the source's error, not the transport's),
//!   so no transported record comes near the official accuracy; the test drops the noisiest.
//!   Records read from a grown layer that fall below the standard are ignored, and every
//!   record read is checked against its accuracy claim.
//! * **Away from the singular loci.** No record within [`GrowthRule::locus_margin`] (0.01) in
//!   `z` of `z = 1/2` or `z = (3 -+ sqrt 3)/6` ([`LOCI_Z`]): there the masters cancel, and a
//!   target next to the locus transported from a grown record comes out far less accurate
//!   than from the official grid (13 to 190 times larger errors, enough to miss the default
//!   precision), while its own errors look like any other record's.
//! * **The guarantee.** Whatever a grown layer holds, the `Calculator` re-evaluates from the
//!   official banks alone every point that misses its precision target (or fails) while
//!   grown records are in use, and every term that misses the target takes the official value
//!   when that meets the target or is more accurate (`Calculator::official_fallback`,
//!   [`super::engine::MasterEngine::vector_official`]); its form factors, finite remainders
//!   and pole checks do the same form factor by form factor and pole by pole. A value served
//!   from grown records is therefore kept only when it meets the requested precision, and
//!   grown records never turn a term the official grid serves within the target into a miss.
//! * **Limits.** At most [`GrowthRule::max_records`] records and
//!   [`GrowthRule::max_bytes`] bytes per engine.
//!
//! A vector served through complex kinematics ([`super::singular::complex_path`]: a target in
//! a cell that no record shares) is kept under the same rules but the excess test: the path
//! ends at the real target on its principal sheets, and the record then gives later targets
//! of that cell a real path instead of another bridge (at (346.5 GeV, z = 0.0051), next to
//! the top threshold, 5 charts instead of 28; a bridge costs a transport's worth of charts,
//! 20-40 s of one core for the two-loop kernel). Its errors carry the official source's,
//! amplified across the locus it bridged (there 2.8e7 times `rho`), but so do those of the
//! official banks' own alternative in that cell, a path through complex kinematics too, so a
//! test against the official records' accuracy would refuse every such vector for nothing.
//! Its provenance names the loci the path passed.
//!
//! A kept vector becomes a record of schema version 2 at its own point (the target, or the
//! crossed target when that was transported): its values rounded to the binary grid
//! `2^(E - 24)` of each coefficient's error `E` (rounded up to a power of two), with the
//! error `2^E (1 + 2^-24)`, as the official grid stores its records; its root sheets and
//! cell; and a provenance text naming pp_hj, the transport, the source record and the path.
//!
//! # When records are written
//!
//! Kept records wait in memory until [`Growth::flush`] merges them into the grown layer
//! (under its lock, [`crate::grids::grown::merge_qcd`]); the `Calculator` flushes at the
//! end of every evaluation, also an interrupted one, and on `save_grid`.

use std::path::PathBuf;
use std::sync::Mutex;

use serde::Serialize;
use symbolica::domains::float::{Complex, Float, RealLike};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;

use super::banks::{Mass, ceil_log2, dyadic_float};
use super::engine::TransportOutcome;
use super::singular::SingularSet;
use super::systems::System;
use crate::binary64::nearest_f64;
use crate::cache::v2::{self, Layout, Record};
use crate::grids::grown::{self, QcdMerge, Stored};
use crate::{Error, Result};

/// The default of [`GrowthRule::min_charts`].
pub const DEFAULT_MIN_CHARTS: usize = 4;

/// The default of [`GrowthRule::max_excess`]: a grown record's error of every master may be
/// at most this many times the official bank's accuracy of that master (`rho` times its
/// largest coefficient, [`crate::grids::OfficialFile::rho`]). A transported vector carries
/// the official source's errors along its path: 4e3 to 1.4e7 times `rho` in a random scan
/// (median 8e4), whatever the transport's own target; the default keeps all but the
/// noisiest few per cent.
pub const DEFAULT_MAX_EXCESS: f64 = 1e6;

/// The default of [`GrowthRule::locus_margin`].
pub const DEFAULT_LOCUS_MARGIN: f64 = 0.01;

/// The angles `z` of the singular loci that cross the grid at every energy, for both masses:
/// `t = u` (`z = 1/2`) and `z = (3 -+ sqrt 3)/6` ([`super::singular`]).
pub const LOCI_Z: [f64; 3] = [0.211_324_865_405_187_1, 0.5, 0.788_675_134_594_812_9];

/// The default of [`GrowthRule::max_records`].
pub const DEFAULT_MAX_RECORDS: usize = 10_000;

/// The default of [`GrowthRule::max_bytes`] (512 MiB, about 13,000 two-loop records).
pub const DEFAULT_MAX_BYTES: usize = 512 << 20;

/// Guard bits of a grown record: its values are rounded to `2^(E - GUARD_BITS)` of each
/// coefficient's error `2^E`, as the official grid's.
pub const GUARD_BITS: u32 = 24;

/// Which transported vectors are kept (module documentation).
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct GrowthRule {
    /// Two-loop transports with at least this many Taylor charts are kept.
    pub min_charts: usize,
    /// The largest error of a kept record relative to the official accuracy of each master
    /// ([`DEFAULT_MAX_EXCESS`]; [`excess`]).
    pub max_excess: f64,
    /// No record is kept within this distance in `z` of the singular loci [`LOCI_Z`]
    /// ([`DEFAULT_LOCUS_MARGIN`]): there the masters cancel, and a transport that starts from
    /// a record that is not official comes out far less accurate than from the official grid.
    pub locus_margin: f64,
    /// The most records one engine keeps.
    pub max_records: usize,
    /// The most bytes (encoded records) one engine keeps.
    pub max_bytes: usize,
}

impl Default for GrowthRule {
    fn default() -> Self {
        GrowthRule {
            min_charts: DEFAULT_MIN_CHARTS,
            max_excess: DEFAULT_MAX_EXCESS,
            locus_margin: DEFAULT_LOCUS_MARGIN,
            max_records: DEFAULT_MAX_RECORDS,
            max_bytes: DEFAULT_MAX_BYTES,
        }
    }
}

/// Growth of an engine: the rule, and the grown layer written to.
#[derive(Clone, Debug)]
pub struct GrowthOptions {
    /// The grown layer (`<grid>/grown`); its QCD records go to `qcd/<system>-<mass>.pphj`.
    pub layer: PathBuf,
    /// The rule.
    pub rule: GrowthRule,
}

/// What growth did so far ([`Growth::statistics`]).
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub struct GrowthStatistics {
    /// Transported vectors seen.
    pub offered: usize,
    /// Kept (written, or waiting to be).
    pub kept: usize,
    /// Not kept: fewer charts than the rule's minimum (the target was near a record).
    pub short: usize,
    /// Not kept: one-loop vectors.
    pub one_loop: usize,
    /// Not kept: a mass ratio other than the grid's.
    pub other_mass: usize,
    /// Not kept: within [`GrowthRule::locus_margin`] of a singular locus.
    pub near_locus: usize,
    /// Not kept: the transport missed its target or ran at a looser target than the default,
    /// or the errors of a master exceed [`GrowthRule::max_excess`] times the official
    /// accuracy, or the record falls below the grid's standard of verified digits.
    pub inaccurate: usize,
    /// Not kept: the engine's limits were reached.
    pub limit: usize,
    /// Records new to the grown layer when they were written.
    pub written: usize,
    /// Encoded bytes kept.
    pub bytes: usize,
}

/// The growth of one engine (module documentation).
#[derive(Debug)]
pub struct Growth {
    options: GrowthOptions,
    pending: Mutex<Vec<(System, Mass, Stored)>>,
    /// The counts, and the records being built (reserved against the limits).
    statistics: Mutex<(GrowthStatistics, usize)>,
}

impl std::fmt::Debug for Stored {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Stored").field("bytes", &self.payload.len()).finish_non_exhaustive()
    }
}

/// The largest ratio, over the masters, of a master's largest error to the official
/// accuracy of that master, `rho` times its largest coefficient (over the orders), for the
/// bank of `system` and `mass` ([`crate::grids::qcd_rho`]). A master whose coefficients are
/// all zero counts with its error relative to 1. Official records have at most 2 (their
/// errors are `rho` times the scale rounded up to a power of two); `f64::INFINITY` for an
/// error that is not finite.
pub fn excess(system: System, mass: Mass, values: &[Vec<Complex<Float>>], errors: &[Vec<f64>]) -> f64 {
    let rho = crate::grids::qcd_rho(system, mass);
    let masters = values.first().map_or(0, Vec::len);
    let mut worst = 0f64;
    for i in 0..masters {
        let scale = values.iter().map(|row| row[i].re.to_f64().hypot(row[i].im.to_f64())).fold(0.0, f64::max);
        let error = errors.iter().map(|row| row.get(i).copied().unwrap_or(f64::INFINITY)).fold(0.0, f64::max);
        if !(error.is_finite() && error >= 0.0) {
            return f64::INFINITY;
        }
        let reference = rho * if scale > 0.0 { scale } else { 1.0 };
        if error > 0.0 {
            worst = worst.max(error / reference);
        }
    }
    worst
}

/// The record of a transported vector at `point` (module documentation), or why not.
///
/// # Errors
/// A record that does not validate (a bug).
pub fn grown_record(system: System, point: &[Rational; 3], outcome: &TransportOutcome, provenance: String) -> Result<Record> {
    let set = SingularSet::of(system)?;
    let orders = outcome.values.len();
    let masters = outcome.values.first().map_or(0, Vec::len);
    let guard = i64::from(GUARD_BITS);
    let mut coefficients = vec![Vec::with_capacity(masters); orders];
    let mut errors = vec![Vec::with_capacity(masters); orders];
    let mut digits = f64::INFINITY;
    let zero = || Float::with_val(2, 0);
    for k in 0..orders {
        for i in 0..masters {
            let value = &outcome.values[k][i];
            let parts = [value.re.try_to_rational(), value.im.try_to_rational()];
            let (Some(re), Some(im)) = (&parts[0], &parts[1]) else {
                return Err(Error::InvalidInput("a transported coefficient is not finite".into()));
            };
            let size = re.to_f64().hypot(im.to_f64());
            let mut error = outcome.errors.get(k).and_then(|row| row.get(i)).copied().unwrap_or(f64::INFINITY);
            if !(error.is_finite() && error >= 0.0) {
                return Err(Error::InvalidInput("a transported coefficient has no finite, non-negative error".into()));
            }
            if re.is_zero() && im.is_zero() && error == 0.0 {
                coefficients[k].push(Complex::new(zero(), zero()));
                errors[k].push(zero());
                continue;
            }
            if error == 0.0 {
                // the rounding of the working precision (at least the smallest normal
                // binary64 number, so that the grid below stays finite)
                let bits = i32::try_from(outcome.bits.clamp(2, 1000)).unwrap_or(1000);
                error = (size * 2f64.powi(1 - bits)).max(f64::MIN_POSITIVE);
            }
            let grid_exponent = ceil_log2(error) - guard;
            let mut rounded = [zero(), zero()];
            for (slot, part) in rounded.iter_mut().zip([re, im]) {
                let (numerator, denominator) = if grid_exponent <= 0 {
                    (part.numerator() << (-grid_exponent) as u64, part.denominator())
                } else {
                    (part.numerator(), part.denominator() << grid_exponent as u64)
                };
                let n = crate::cache::grid::round_quotient(&numerator, &denominator);
                *slot = if n.is_zero() { zero() } else { dyadic_float(&n, grid_exponent) };
            }
            let stored = dyadic_float(&((Integer::one() << u64::from(GUARD_BITS)) + Integer::one()), grid_exponent);
            digits = digits.min(-(nearest_f64(&stored) / size.max(1.0)).log10());
            let [re, im] = rounded;
            coefficients[k].push(Complex::new(re, im));
            errors[k].push(stored);
        }
    }
    let bits = coefficients.iter().flatten().map(|z| z.re.prec().max(z.im.prec())).max().unwrap_or(2);
    for value in coefficients.iter_mut().flatten() {
        value.re.set_prec(bits);
        value.im.set_prec(bits);
    }
    let mut verified = if digits.is_finite() {
        (digits.floor().max(0.0) as u32).min(crate::cache::MAX_VERIFIED_DIGITS)
    } else {
        crate::cache::MAX_VERIFIED_DIGITS
    };
    let mut record = Record {
        point: point.to_vec(),
        root_sheets: set.physical_sheets(point)?,
        cell: set.signs(point),
        coefficients,
        errors,
        verified_digits: verified,
        provenance,
    };
    while v2::validate_accuracy(&record).is_err() {
        if verified == 0 {
            return Err(Error::Accuracy("a grown record does not hold even 0 digits".into()));
        }
        verified -= 1;
        record.verified_digits = verified;
    }
    Ok(record)
}

/// The provenance text of a grown record: pp_hj and its commit, then (after the first `:`)
/// the transport, the source record and the path (for a path through complex kinematics its
/// real parts and the loci it passes, [`super::singular::Bridge`]).
pub fn provenance(
    route: &str,
    bank: &str,
    record: usize,
    start: &[Rational; 3],
    path: &[[Rational; 3]],
    bridges: &[super::singular::Bridge],
    outcome: &TransportOutcome,
) -> String {
    let made = crate::grids::MadeWith::this_build();
    let file = std::path::Path::new(bank).file_name().map_or_else(|| bank.to_owned(), |n| n.to_string_lossy().into_owned());
    let point = |p: &[Rational; 3]| format!("({}, {}, {})", p[0], p[1], p[2]);
    // a path through complex kinematics: its real parts, and the loci it passes off the real section
    let complex = if bridges.is_empty() {
        String::new()
    } else {
        format!(
            " (real parts), through complex kinematics around {}",
            bridges.iter().map(ToString::to_string).collect::<Vec<_>>().join(" and ")
        )
    };
    format!(
        "grown by pp_hj {} ({}): {route} transport from record {record} of {file} at (pp4, s, t) = {} via {}{complex}; {} charts, {} bits, own error {:.1e}",
        made.pp_hj,
        made.commit,
        point(start),
        path.iter().map(point).collect::<Vec<_>>().join(" -> "),
        outcome.charts.charts,
        outcome.bits,
        outcome.relative_error
    )
}

impl Growth {
    /// Growth with `options`.
    pub fn new(options: GrowthOptions) -> Growth {
        Growth { options, pending: Mutex::new(Vec::new()), statistics: Mutex::new((GrowthStatistics::default(), 0)) }
    }

    /// The options.
    pub fn options(&self) -> &GrowthOptions {
        &self.options
    }

    /// The counts so far.
    pub fn statistics(&self) -> GrowthStatistics {
        self.statistics.lock().unwrap_or_else(|e| e.into_inner()).0.clone()
    }

    /// Records waiting to be written.
    pub fn pending(&self) -> usize {
        self.pending.lock().unwrap_or_else(|e| e.into_inner()).len()
    }

    /// Offer the vector a transport delivered at `point` (module documentation); kept
    /// records wait for [`Self::flush`]. `target` is the transport's target
    /// ([`super::engine::TransportJob::target`]): records are kept only from transports at
    /// the default target or a tighter one, whatever the precision a caller asked for.
    /// `complex`: the path went through complex kinematics (a cell without a record; the
    /// excess test does not apply). `provenance` is called only for a record that is kept.
    pub fn offer(
        &self,
        system: System,
        point: &[Rational; 3],
        outcome: &TransportOutcome,
        target: f64,
        complex: bool,
        provenance: impl FnOnce() -> String,
    ) {
        let rule = self.options.rule;
        let screened = (|| -> std::result::Result<Mass, &'static str> {
            if system != System::TwoLoop {
                return Err("one_loop");
            }
            let mass = Mass::of_pp4(&point[0]).ok_or("other_mass")?;
            if outcome.charts.charts < rule.min_charts {
                return Err("short");
            }
            // z = -t/(s - mH^2), in units of the loop mass (mH^2/m^2 = pp4)
            let z = -(point[2].to_f64()) / (point[1].to_f64() - point[0].to_f64());
            if !LOCI_Z.iter().all(|locus| (z - locus).abs() >= rule.locus_margin) {
                return Err("near_locus");
            }
            if !outcome.target_met || target > super::engine::DEFAULT_TRANSPORT_TARGET || target.is_nan() {
                return Err("inaccurate");
            }
            // in a cell without a record the official banks' own alternative goes through
            // complex kinematics too, with the same amplified errors: no excess test there
            let largest = if complex { 0.0 } else { excess(system, mass, &outcome.values, &outcome.errors) };
            if largest > rule.max_excess || largest.is_nan() {
                return Err("inaccurate");
            }
            Ok(mass)
        })();
        // reserve a place against the limits before building the record
        let reserved = {
            let mut guard = self.statistics.lock().unwrap_or_else(|e| e.into_inner());
            let (statistics, building) = &mut *guard;
            statistics.offered += 1;
            match screened {
                Ok(_) if statistics.kept + *building >= rule.max_records || statistics.bytes >= rule.max_bytes => {
                    statistics.limit += 1;
                    None
                }
                Ok(mass) => {
                    *building += 1;
                    Some(mass)
                }
                Err(reason) => {
                    match reason {
                        "one_loop" => statistics.one_loop += 1,
                        "other_mass" => statistics.other_mass += 1,
                        "short" => statistics.short += 1,
                        "near_locus" => statistics.near_locus += 1,
                        _ => statistics.inaccurate += 1,
                    }
                    None
                }
            }
        };
        let Some(mass) = reserved else { return };
        let built = (|| -> std::result::Result<Stored, ()> {
            let record = grown_record(system, point, outcome, provenance()).map_err(|_| ())?;
            if record.verified_digits < crate::grids::qcd_standard(system, mass) {
                return Err(());
            }
            let layout = Layout::qcd(system).map_err(|_| ())?;
            let (payload, head) = v2::encode(&layout, &record).map_err(|_| ())?;
            Ok(Stored { payload, head, provenance: record.provenance })
        })();
        let mut guard = self.statistics.lock().unwrap_or_else(|e| e.into_inner());
        let (statistics, building) = &mut *guard;
        *building -= 1;
        match built {
            Err(()) => statistics.inaccurate += 1,
            Ok(stored) if statistics.kept >= rule.max_records || statistics.bytes + stored.payload.len() > rule.max_bytes => {
                statistics.limit += 1;
            }
            Ok(stored) => {
                statistics.kept += 1;
                statistics.bytes += stored.payload.len();
                drop(guard);
                self.pending.lock().unwrap_or_else(|e| e.into_inner()).push((system, mass, stored));
            }
        }
    }

    /// Merge the waiting records into the grown layer (under its lock). Returns what was
    /// merged per file; on an error the records stay waiting.
    ///
    /// # Errors
    /// An I/O error, a file system without locks, an unreadable grown file.
    pub fn flush(&self) -> Result<Vec<(System, Mass, QcdMerge)>> {
        let pending = std::mem::take(&mut *self.pending.lock().unwrap_or_else(|e| e.into_inner()));
        if pending.is_empty() {
            return Ok(Vec::new());
        }
        let mut groups: Vec<((System, Mass), Vec<Stored>)> = Vec::new();
        for (system, mass, stored) in pending {
            match groups.iter_mut().find(|(key, _)| *key == (system, mass)) {
                Some((_, list)) => list.push(stored),
                None => groups.push(((system, mass), vec![stored])),
            }
        }
        let mut out = Vec::new();
        let mut failed: Option<Error> = None;
        for ((system, mass), records) in groups {
            if failed.is_some() {
                let mut pending = self.pending.lock().unwrap_or_else(|e| e.into_inner());
                pending.extend(records.into_iter().map(|r| (system, mass, r)));
                continue;
            }
            match grown::merge_qcd_stored(&self.options.layer, system, mass, records.clone()) {
                Ok(merged) => {
                    self.statistics.lock().unwrap_or_else(|e| e.into_inner()).0.written += merged.added;
                    out.push((system, mass, merged));
                }
                Err(error) => {
                    let mut pending = self.pending.lock().unwrap_or_else(|e| e.into_inner());
                    pending.extend(records.into_iter().map(|r| (system, mass, r)));
                    failed = Some(error);
                }
            }
        }
        match failed {
            Some(error) => Err(error),
            None => Ok(out),
        }
    }
}
