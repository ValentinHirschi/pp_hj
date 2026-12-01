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
//! * **Accuracy.** The transport met its own target, and the record, its errors rounded
//!   up to the binary grid it is stored on, claims at least the grid's standard of
//!   verified digits for its system and mass ([`crate::grids::qcd_standard`]: the fewest
//!   that a record of the official bank claims, 17 for the two-loop top bank and 11 for the
//!   two-loop bottom bank). A grown record is therefore as accurate as the official records
//!   the engine already transports from, and source selection, which takes the nearest
//!   admissible record, never trades a shorter path for a less accurate start than the
//!   grid's own. Records read from a grown layer that fall below the standard (an overlay
//!   made with other rules) are ignored.
//! * **Limits.** At most [`GrowthRule::max_records`] records and
//!   [`GrowthRule::max_bytes`] bytes per engine.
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
use crate::cache::v2::{self, Layout, Record};
use crate::grids::grown::{self, QcdMerge, Stored};
use crate::{Error, Result};

/// The default of [`GrowthRule::min_charts`].
pub const DEFAULT_MIN_CHARTS: usize = 4;

/// The default of [`GrowthRule::max_records`].
pub const DEFAULT_MAX_RECORDS: usize = 10_000;

/// The default of [`GrowthRule::max_bytes`] (512 MiB, about 13,000 two-loop records).
pub const DEFAULT_MAX_BYTES: usize = 512 << 20;

/// Guard bits of a grown record: its values are rounded to `2^(E - GUARD_BITS)` of each
/// coefficient's error `2^E`, as the official grid's.
pub const GUARD_BITS: u32 = 24;

/// Which transported vectors are kept (module documentation).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub struct GrowthRule {
    /// Two-loop transports with at least this many Taylor charts are kept.
    pub min_charts: usize,
    /// The most records one engine keeps.
    pub max_records: usize,
    /// The most bytes (encoded records) one engine keeps.
    pub max_bytes: usize,
}

impl Default for GrowthRule {
    fn default() -> Self {
        GrowthRule { min_charts: DEFAULT_MIN_CHARTS, max_records: DEFAULT_MAX_RECORDS, max_bytes: DEFAULT_MAX_BYTES }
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
    /// Not kept: the transport missed its target, or the record falls below the grid's
    /// standard of verified digits.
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
    statistics: Mutex<GrowthStatistics>,
}

impl std::fmt::Debug for Stored {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Stored").field("bytes", &self.payload.len()).finish_non_exhaustive()
    }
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
            if !error.is_finite() {
                return Err(Error::InvalidInput("a transported coefficient has no finite error".into()));
            }
            if re.is_zero() && im.is_zero() && error == 0.0 {
                coefficients[k].push(Complex::new(zero(), zero()));
                errors[k].push(zero());
                continue;
            }
            if error == 0.0 {
                // the rounding of the working precision
                error = size * 2f64.powi(-(outcome.bits.max(2) as i32 - 1));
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
            digits = digits.min(-(stored.to_f64() / size.max(1.0)).log10());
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
/// the transport, the source record and the path.
pub fn provenance(
    route: &str,
    bank: &str,
    record: usize,
    start: &[Rational; 3],
    path: &[[Rational; 3]],
    outcome: &TransportOutcome,
) -> String {
    let made = crate::grids::MadeWith::this_build();
    let file = std::path::Path::new(bank).file_name().map_or_else(|| bank.to_owned(), |n| n.to_string_lossy().into_owned());
    let point = |p: &[Rational; 3]| format!("({}, {}, {})", p[0], p[1], p[2]);
    format!(
        "grown by pp_hj {} ({}): {route} transport from record {record} of {file} at (pp4, s, t) = {} via {}; {} charts, {} bits, own error {:.1e}",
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
        Growth { options, pending: Mutex::new(Vec::new()), statistics: Mutex::new(GrowthStatistics::default()) }
    }

    /// The options.
    pub fn options(&self) -> &GrowthOptions {
        &self.options
    }

    /// The counts so far.
    pub fn statistics(&self) -> GrowthStatistics {
        self.statistics.lock().unwrap_or_else(|e| e.into_inner()).clone()
    }

    /// Records waiting to be written.
    pub fn pending(&self) -> usize {
        self.pending.lock().unwrap_or_else(|e| e.into_inner()).len()
    }

    /// Offer the vector a transport delivered at `point` (module documentation); kept
    /// records wait for [`Self::flush`]. `provenance` is called only for a record that is
    /// kept.
    pub fn offer(&self, system: System, point: &[Rational; 3], outcome: &TransportOutcome, provenance: impl FnOnce() -> String) {
        let verdict = (|| -> std::result::Result<(Mass, Stored), &'static str> {
            if system != System::TwoLoop {
                return Err("one_loop");
            }
            let Some(mass) = Mass::of_pp4(&point[0]) else {
                return Err("other_mass");
            };
            if outcome.charts.charts < self.options.rule.min_charts {
                return Err("short");
            }
            if !outcome.target_met {
                return Err("inaccurate");
            }
            {
                let statistics = self.statistics.lock().unwrap_or_else(|e| e.into_inner());
                if statistics.kept >= self.options.rule.max_records || statistics.bytes >= self.options.rule.max_bytes {
                    return Err("limit");
                }
            }
            let record = grown_record(system, point, outcome, provenance()).map_err(|_| "inaccurate")?;
            if record.verified_digits < crate::grids::qcd_standard(system, mass) {
                return Err("inaccurate");
            }
            let layout = Layout::qcd(system).map_err(|_| "inaccurate")?;
            let (payload, head) = v2::encode(&layout, &record).map_err(|_| "inaccurate")?;
            Ok((mass, Stored { payload, head, provenance: record.provenance }))
        })();
        let mut statistics = self.statistics.lock().unwrap_or_else(|e| e.into_inner());
        statistics.offered += 1;
        match verdict {
            Ok((mass, stored)) => {
                statistics.kept += 1;
                statistics.bytes += stored.payload.len();
                drop(statistics);
                self.pending.lock().unwrap_or_else(|e| e.into_inner()).push((system, mass, stored));
            }
            Err("one_loop") => statistics.one_loop += 1,
            Err("other_mass") => statistics.other_mass += 1,
            Err("short") => statistics.short += 1,
            Err("limit") => statistics.limit += 1,
            Err(_) => statistics.inaccurate += 1,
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
                    self.statistics.lock().unwrap_or_else(|e| e.into_inner()).written += merged.added;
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
