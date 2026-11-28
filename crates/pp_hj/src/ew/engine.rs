//! Production electroweak form factors: RustFlow's canonical kernel over a point bank,
//! a compiled projection, and precision control by escalation.
//!
//! # Pipeline
//!
//! For each requested point (an [`EwPoint`]: one boson, one phase-space point) the seven
//! needed master vectors ([`NEEDED`]) are obtained and projected:
//!
//! 0. **Region check.** A point outside [`EngineOptions::supported_region`] (soft or
//!    collinear beyond the coverage of the banks) fails at once with
//!    [`Error::Kinematics`].
//! 1. **Source selection.** The engine keeps its own index of the [`PointBank`]: for
//!    every record its [`Cell`] (signs of all singular polynomials of the family, see
//!    [`super::cell`]) and its cost coordinates `ln |P_k|`. A target is served only by
//!    records of its cell on its physical root sheets. Records at the target's mass
//!    ratio (within [`EngineOptions::mass_ratio_tolerance`]) are preferred
//!    ([`EngineOptions::prefer_same_mass_ratio`]), then the smallest [`transport_cost`]:
//!    up to [`EngineOptions::candidates`] of each kind, so at most twice that many per
//!    rung. Records beyond [`EngineOptions::max_cost`] are never tried, so a target the
//!    bank cannot serve fails at once with [`Error::Cache`].
//! 2. **Conversion.** A selected record becomes a RustFlow `CachedBoundary` (accuracy
//!    claim checked; the exact domain test is left to the kernel, which tests both ends
//!    of every segment) and is memoised in a bounded, thread-safe map keyed by the
//!    record's content hash ([`EngineOptions::memo_capacity`]).
//! 3. **Transport.** `RustFlow::transport_from` with the double-double kernel at digits
//!    that follow the tolerance ([`EngineOptions::kernel`],
//!    [`EngineOptions::kernel_margin`]), in all three coordinates `(s, t, b)` when the
//!    source's mass ratio differs from the target's. On a rejected path or a missed
//!    accuracy the next candidate is tried; after an exhausted step budget only nearer
//!    candidates are.
//! 4. **Projection** in double-double with the compiled [`Projection`], which bounds the
//!    amplitude's relative error in the helicity-summed Gram norm.
//! 5. **Escalation** while that estimate exceeds the requested tolerance: an MPFR
//!    projection when the projection's own rounding dominates; for the master vectors
//!    whose errors dominate, the kernel at more digits (double-double while they fit,
//!    MPFR beyond) from sources with enough digits ([`EngineOptions::escalation`]),
//!    then RustFlow's checked transport ([`EngineOptions::checked_fallback`], the
//!    round-1 [`EwEvaluator`]) when it can do better: some source lies within reach,
//!    the kernel's failures were not all step-budget exhaustions and a source holds the
//!    digits it needs. A tolerance tighter than the sources allow falls back to the
//!    kernel at its base digits. When the ladder ends the best value is returned with
//!    its honest estimate and [`EwEstimate::met`] `= false`.
//!
//! Every point has a wall-time budget ([`EngineOptions::escalation_budget`]): its
//! transports run with a deadline that RustFlow checks between charts (a watchdog
//! thread cancels them), and the budget is checked between candidates and rungs, so a
//! point returns within its budget plus one chart.
//!
//! A point whose evaluated invariants differ from those the input describes reports the
//! difference in [`EwEstimate::displacement`]:
//!
//! * an `s + t + u` closure off by more than rounding is an input defect: its effect is
//!   part of the estimate ([`EwEstimate::relative_error`]), as a bound
//!   [`DISPLACEMENT_SENSITIVITY`] times the [`transport_cost`] between the two points when
//!   that is below a tenth of the tolerance, otherwise as the evaluated difference;
//! * a mass ratio snapped on purpose ([`SnapConvention::KeepTU`],
//!   [`SnapConvention::KeepST`], or an [`EwPoint`] built with a non-zero mass-ratio
//!   tolerance) makes the snapped point the target: the estimate and
//!   [`EwEstimate::met`] refer to it, and the displacement to the requested masses is
//!   reported for information only (the cost bound, [`Displacement::counted`] false).
//!
//! Optionally ([`EngineOptions::write_back`]) transported vectors are inserted into the
//! bank, so that later points start nearer; see [`WriteBack`].
//!
//! Points of a batch are independent tasks and the seven vectors of a point nested
//! tasks of one rayon pool ([`EwEngine::evaluate`]).
//!
//! # Threads and the Symbolica licence
//!
//! Without `SYMBOLICA_LICENSE`, Symbolica's symbolic kernel may be used by one thread
//! per user; the first use by a second thread aborts the process. Every RustFlow kernel
//! transport uses it (about 66 restricted calls per transport, all inside RustFlow:
//! normalising the coordinates it reads, comparing source and destination, creating
//! symbols; see `examples/ew_unlicensed_probe.rs`). Without a licence the engine
//! therefore clamps to one thread (with a warning, [`EwEngine::warnings`]) and follows
//! the process-wide rule of [`crate::symbolic_guard`]: [`EwEngine::new`],
//! [`EwEngine::evaluate`], [`EwEngine::evaluate_fixed`] and [`EwEngine::cost_study`]
//! work on the owner thread of the restricted state (the first thread that derived
//! parameters or built or ran an engine; [`EwEngine::owner_thread`]) and return
//! [`Error::Unsupported`] on any other thread without touching Symbolica. When the owner
//! thread exits, the next thread that calls becomes the owner, also of the engines built
//! before. Callers that run providers on a thread pool must keep this one on the calling
//! thread ([`EwEngine::claim_calling_thread`]). With a licence, more threads use a
//! private rayon pool and nothing is restricted. The source selection, the conversion of
//! stored records and of results for write-back, the target preparation and the
//! projection use no restricted Symbolica state.

use std::collections::{BTreeMap, HashMap};
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, OnceLock, RwLock, Weak};
use std::thread::ThreadId;
use std::time::Instant;

use rayon::prelude::*;
use symbolica::atom::{Atom, Symbol};
use symbolica::domains::float::{Complex, RealLike};
use symbolica::domains::rational::Rational;
use symbolica_amflow::gg_hg::HiggsJetIntegralSystem;
use symbolica_amflow::transport_cache::{CachedBoundary, EpsilonRange, RootGerm};
use symbolica_amflow::{CancellationToken, FlowOptions, RunContext};

use super::cell::{Cell, SingularSet, transport_cost_bounded};
use super::germ::{physical_root_sheets, plugin_kind, root_germ};
use super::projection::{Arithmetic, MasterValues, Projected, Projection, SLOTS};
use super::seeds::EPSILON_ORDERS;
use super::timing::{StageTime, Stopwatch};
use super::transport::{
    EwEvaluator, EwOptions, EwPoint, NAMESPACE, NEEDED, boundary_record, cached_boundary,
    cached_boundary_unchecked, coordinates,
};
use super::{BoundarySource, Family};
use crate::cache::{PointBank, RecordInfo};
use crate::kinematics::Mandelstam;
use crate::tensor::helicity_weights;
use crate::types::FormFactors;
use crate::{Error, Result};

pub use super::cell::transport_cost;

/// Decimal digits plus guard digits that select RustFlow's double-double kernel.
const DOUBLE_DOUBLE_DIGITS: u32 = 27;

/// Decimal digits by which [`EngineOptions::trust_stored_errors`] may lift a stored
/// record above its own claim. The converted legacy records claim 24 digits while their
/// stored errors (the old code's estimates) support 25 to 28; the native seeds claim 40
/// and their errors support about 50. The lift is capped at the claim plus this margin.
pub const STORED_ERROR_LIFT_MARGIN: u32 = 4;

/// Bound on the relative change of the amplitude per unit of [`transport_cost`] between
/// the evaluated point and the point the input describes, used for small displacements
/// (mass-ratio snapping, an `s + t + u` closure absorbed into `s`). On 1,600 snapped
/// evaluations of the old table (200 rows, W and Z, KeepTU and KeepST, legacy and
/// default cards; `displacement_bound_calibration` in `tests/ew_calibration.rs`) the
/// evaluated change over the cost has median 0.33, 99th percentile 1.02 and maximum
/// 1.45; the factor keeps a margin of 4 above the maximum. Displacements whose bound
/// exceeds a tenth of the tolerance are evaluated instead of bounded.
pub const DISPLACEMENT_SENSITIVITY: f64 = 6.0;

/// A displacement whose bound exceeds this share of the tolerance is evaluated (the
/// point the input describes is computed as well and the actual difference reported)
/// instead of bounded.
const DISPLACEMENT_BOUND_SHARE: f64 = 0.1;

/// Relative `s + t + u - mH^2` inconsistency, in units of
/// `|s| + |t| + |u| + mH^2`, that is taken as the rounding of binary64 input and absorbed
/// silently (64 units of roundoff). Larger inconsistencies, up to `1e-6 s`, are absorbed
/// into `s` as well but their effect is added to the estimate.
pub const CLOSURE_ROUNDING: f64 = 64.0 * f64::EPSILON / 2.0;

/// The region of phase space the engine accepts, in `x = (s - mH^2) / s` (softness) and
/// `z = min(|t|, |u|) / s` (collinearity). Points outside fail at once with
/// [`Error::Kinematics`] instead of attempting transports that the banks cannot serve
/// within any reasonable time.
///
/// The defaults cover every row of the old Monte Carlo table (its smallest `x` is
/// `1.0018e-6`, its smallest `z` `8.06e-11`) and exclude the points that the shipped and
/// the legacy banks were measured not to serve (`(s - mH^2) / mH^2 = 1e-7`; `t = -1e-6`
/// GeV^2 at `s = 1e6` GeV^2, `z = 1e-12`; `u = -1e-4` GeV^2 at `s = 4e6` GeV^2,
/// `z = 2.5e-11`). Inside the region a point can still fail when the bank has no source
/// near it (for example within `1e-12` of the non-planar branch surface `4 - b + s = 0`
/// of a crossing), but then within [`EngineOptions::escalation_budget`].
///
/// A scan of 36 points along the edges (`supported_region_scan` in
/// `tests/ew_engine.rs`: `s` from `2e4` to `1.6e7` GeV^2 with `z` down to `6e-11`, and
/// `x` down to `1.1e-6`) with the shipped bank and a 30 s budget returned a value at every
/// point. Most took under 1.5 s; at `s >= 4e6` GeV^2 with `z <= 1e-10`, and in the soft
/// and collinear corner (`x <= 1e-5` with `z <= 1e-8`), they used the whole budget and
/// missed the tolerance `1e-6` (estimates `2e-6` to `4e-4`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SupportedRegion {
    /// Smallest admitted `(s - mH^2) / s`.
    pub min_softness: f64,
    /// Smallest admitted `min(|t|, |u|) / s`.
    pub min_collinearity: f64,
}

impl Default for SupportedRegion {
    fn default() -> Self {
        Self {
            min_softness: 1e-6,
            min_collinearity: 5e-11,
        }
    }
}

impl SupportedRegion {
    /// Check `point` (invariants in units of `mV^2`).
    ///
    /// # Errors
    /// [`Error::Kinematics`] naming the violated bound.
    pub fn check(&self, point: &EwPoint) -> Result<()> {
        let [s, t, b] = point.point();
        let u = point.u();
        let s64 = s.to_f64();
        let softness = (s - b).to_f64() / s64;
        let collinearity = t.to_f64().abs().min(u.to_f64().abs()) / s64;
        if !(softness >= self.min_softness) {
            return Err(Error::Kinematics(format!(
                "(s - mH^2) / s = {softness:.3e} is below the supported {:.1e} (soft limit beyond \
                 the coverage of the banks; see SupportedRegion)",
                self.min_softness
            )));
        }
        if !(collinearity >= self.min_collinearity) {
            return Err(Error::Kinematics(format!(
                "min(|t|, |u|) / s = {collinearity:.3e} is below the supported {:.1e} (collinear \
                 limit beyond the coverage of the banks; see SupportedRegion)",
                self.min_collinearity
            )));
        }
        Ok(())
    }
}

/// Settings of one kernel rung (RustFlow's `FlowOptions` for `transport_from`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KernelSettings {
    /// Accuracy of the transported masters on RustFlow's scale `max(1, |value|)`,
    /// including the error inherited from the source; the source needs at least this
    /// many verified digits.
    pub digits: u32,
    /// Additional digits of the per-chart error budget `10^-(digits + guard)`.
    /// `digits + guard_digits <= 27` selects double-double arithmetic, more selects MPFR.
    pub guard_digits: u32,
    /// Largest Taylor order of a chart.
    pub series_order: usize,
    /// Largest number of accepted plus rejected steps of one transport.
    pub max_steps: usize,
}

impl KernelSettings {
    fn flow_options(&self) -> FlowOptions {
        FlowOptions {
            digits: self.digits,
            guard_digits: self.guard_digits,
            series_order: self.series_order,
            max_steps: self.max_steps,
            max_precision_attempts: 2,
            workers: 1,
            ..FlowOptions::default()
        }
    }
}

/// How the provider turns the requested masses into the evaluated point.
///
/// The stored boundaries sit at two mass ratios `b = mH^2 / mV^2` (those of
/// [`super::transport::MassRatio`]). By default the point is evaluated exactly at the
/// requested ratio: the kernel transports in `b` as well, from sources at the nearest
/// stored ratio (preferred, [`EngineOptions::prefer_same_mass_ratio`]; the default
/// card's ratios lie `1e-9` from the stored ones). The charts are the same as at fixed
/// `b`; the exact preparation of a segment that also moves in `b` costs about 1.4 ms per
/// transport, measured as 1% more CPU per point than [`SnapConvention::KeepTU`] with the
/// shipped bank and 10 to 13% more with the legacy banks, whose transports take one
/// chart. Snapping `b` to the stored ratio changes the physics; the two snapping
/// conventions exist to reproduce numbers computed that way (the old code's), so with
/// them the snapped point is the target: [`EwEstimate::relative_error`] and
/// [`EwEstimate::met`] refer to it, and the shift to the requested masses is reported
/// for information in [`EwEstimate::displacement`] (a bound, not part of the estimate).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum SnapConvention {
    /// No snapping: `b` is the requested ratio exactly, `t` and `u` are the batch's and
    /// `s = mH^2 - t - u`.
    #[default]
    Exact,
    /// Snap `b` to a stored ratio within [`EngineOptions::mass_ratio_tolerance`]; keep `t`
    /// and `u`, `s` absorbs the shift `(b_snapped - b) mV^2`. The amplitude changes by
    /// about the relative shift of `b`: `1.6e-7` with the legacy parameter card, `8e-10`
    /// (W) and `2.7e-9` (Z) with the default card.
    KeepTU,
    /// Snap `b` within [`EngineOptions::mass_ratio_tolerance`] and keep `s` and `t`; `u`
    /// absorbs the shift `(b_snapped - b) mV^2`: the old code's convention, for
    /// reproducing its numbers. With the legacy card the shift is `2.3e-3` GeV^2, which
    /// changes the amplitude by up to `1.4e-1` at `|u| ~ 1e-2` GeV^2: on 240 of the
    /// 29,175 rows of the old Monte Carlo table (0.82%, all with `|u|` or `|t|` below
    /// 100 GeV^2) `2 Re(EW HEFT^*)` at the requested masses differs from the snapped
    /// value by more than `1e-5`, up to `4.6e-2`. With the default card the shift is
    /// `1e-5` GeV^2.
    KeepST,
}

/// Growth of the bank by the engine's own results.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WriteBack {
    /// Only results with at least this many verified digits are stored.
    pub min_verified_digits: u32,
    /// A result is stored only if no record of its cell and mass ratio lies within this
    /// [`transport_cost`] (bounds the growth: about one record per `e^separation`
    /// factor in each singular polynomial).
    pub min_separation: f64,
    /// Largest number of records this engine inserts; further results are used but not
    /// stored ([`KernelReport::write_back_error`] says why).
    pub max_records: usize,
    /// Largest number of bytes (estimated from the values' precision) this engine
    /// inserts.
    pub max_bytes: usize,
}

impl Default for WriteBack {
    fn default() -> Self {
        Self {
            min_verified_digits: 18,
            min_separation: 0.05,
            max_records: 50_000,
            max_bytes: 512 << 20,
        }
    }
}

/// Options of [`EwEngine`].
#[derive(Clone, Debug)]
pub struct EngineOptions {
    /// Default relative tolerance on the amplitude in the helicity-summed Gram norm, used
    /// by [`crate::matrix_element::FormFactorProvider::form_factors`]. The default
    /// `1e-6` corresponds to the user's precision target of `1e-5` on the squared matrix
    /// elements with a safety factor: `|EW|^2` has twice the amplitude's relative error,
    /// and `2 Re(EW HEFT^*)` has it divided by the cosine of the angle between the two
    /// amplitudes (above 0.9 on the old Monte Carlo sample).
    pub tolerance: f64,
    /// Worker threads (1: everything on the calling thread). Clamped to 1 without a
    /// Symbolica licence, and then the engine can only be used from the thread that
    /// built it (see the module documentation).
    pub threads: usize,
    /// The production rung: double-double kernel. Its `digits` is a minimum: the digits
    /// requested for a target are `max(digits, ceil(-log10 tolerance) + kernel_margin)`
    /// over the points that need the target, capped so that `digits + guard_digits`
    /// stays within double-double (27). A tight local budget makes the kernel restart in
    /// MPFR near singular surfaces (25 to 50 times slower), so the production budget
    /// follows the tolerance instead of being fixed high.
    pub kernel: KernelSettings,
    /// Decimal digits requested from the masters beyond the tolerance: they cover the
    /// cancellation of the projection (typically 4 to 6 digits, up to 20 near
    /// threshold, where the escalation takes over).
    pub kernel_margin: u32,
    /// The escalation rung: kernel at more digits, in double-double while `digits +
    /// 6 <= 27` and in MPFR (with this rung's guard digits) beyond. Its `digits` is the
    /// most that is requested; fewer are requested when they suffice, and never more
    /// than the source holds.
    pub escalation: KernelSettings,
    /// Stored boundaries tried per target and rung before giving up on that rung: up to
    /// this many at the target's mass ratio and, with
    /// [`EngineOptions::prefer_same_mass_ratio`], up to this many more at the other
    /// stored ratio, so at most twice this many transports per rung. After a transport
    /// exhausts its step budget the candidates that are not nearer are skipped.
    pub candidates: usize,
    /// Largest [`transport_cost`] of a source that is tried at all.
    pub max_cost: f64,
    /// Try records at the target's mass ratio before records at the other one.
    pub prefer_same_mass_ratio: bool,
    /// Converted boundaries kept in memory.
    pub memo_capacity: usize,
    /// Take the verified digits of a stored record as what its own per-coefficient error
    /// estimates support (`floor(-log10(largest error))`, capped by its precision and by
    /// its claim plus [`STORED_ERROR_LIFT_MARGIN`]) when that exceeds its claim. The
    /// converted legacy records claim 24 digits (a cap of the conversion) while their
    /// stored errors, the old code's estimates, support 25 to 28; the kernel otherwise
    /// propagates a floor of `10^-24` from every source. Tolerances beyond about `1e-10`
    /// in the soft corner (`(s - mH^2) / s < 1e-4`) depend on this trust in the old
    /// code's error estimates.
    pub trust_stored_errors: bool,
    /// MPFR bits of an escalated projection (doubled, up to four times this, while the
    /// projection's rounding still dominates).
    pub projection_bits: u32,
    /// Use RustFlow's checked transport as the last rung. It is tried only when it can do
    /// better than the kernel: some stored source lies within [`EngineOptions::max_cost`]
    /// of the target, the kernel's failures were not all step-budget exhaustions, and a
    /// source holds the digits it needs.
    pub checked_fallback: bool,
    /// Wall time a point may take. Every transport of the point runs with a deadline at
    /// the end of this budget (RustFlow checks it between charts) and the budget is
    /// checked between candidates and rungs, so a point returns within the budget plus
    /// one kernel chart: with its best value and estimate (`met = false` if that misses
    /// the tolerance) when every vector was obtained, otherwise with [`Error::Cache`].
    pub escalation_budget: std::time::Duration,
    /// Options of the checked transport (its `threads` is ignored: it runs inside the
    /// engine's task).
    pub checked: EwOptions,
    /// Insert transported vectors into the bank (off by default).
    pub write_back: Option<WriteBack>,
    /// Stored records whose mass ratio lies within this absolute distance of the target's
    /// count as being at the target's ratio for [`EngineOptions::prefer_same_mass_ratio`];
    /// with a snapping [`SnapConvention`] a requested ratio within this distance of a
    /// stored one is also replaced by it (see [`super::transport::snap_mass_ratio`]).
    pub mass_ratio_tolerance: f64,
    /// How the provider builds points from a batch: exactly at the requested mass ratio
    /// (the default) or snapped to a stored one.
    pub snap_convention: SnapConvention,
    /// [`crate::matrix_element::FormFactorProvider::form_factors`] fails when a point
    /// misses the tolerance (`true`) or returns the best value (`false`).
    pub strict: bool,
    /// Points outside this region fail at once ([`SupportedRegion`]); `None` accepts
    /// every physical point.
    pub supported_region: Option<SupportedRegion>,
}

impl Default for EngineOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-6,
            threads: 1,
            kernel: KernelSettings {
                digits: 12,
                guard_digits: 6,
                series_order: 48,
                max_steps: 300,
            },
            kernel_margin: 6,
            escalation: KernelSettings {
                digits: 30,
                guard_digits: 10,
                series_order: 64,
                max_steps: 400,
            },
            candidates: 3,
            max_cost: 14.0,
            prefer_same_mass_ratio: true,
            memo_capacity: 1024,
            trust_stored_errors: true,
            projection_bits: 128,
            checked_fallback: true,
            escalation_budget: std::time::Duration::from_secs(120),
            checked: EwOptions {
                insert_results: false,
                max_steps: 300,
                max_candidates: 2,
                ..EwOptions::default()
            },
            write_back: None,
            mass_ratio_tolerance: 1e-6,
            snap_convention: SnapConvention::Exact,
            strict: true,
            supported_region: Some(SupportedRegion::default()),
        }
    }
}

/// How a master vector was obtained, in escalation order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Rung {
    /// The bank holds the target itself.
    Hit,
    /// Double-double kernel ([`EngineOptions::kernel`]).
    Kernel,
    /// Kernel at more digits, double-double or MPFR ([`EngineOptions::escalation`]).
    KernelEscalated,
    /// RustFlow's checked transport.
    Checked,
}

/// What happened for one of the seven master vectors of a point.
#[derive(Clone, Debug)]
pub struct KernelReport {
    /// Family of the masters.
    pub family: Family,
    /// The crossed point `(s, t, b)`.
    pub target: [Rational; 3],
    /// How the accepted values were obtained.
    pub rung: Rung,
    /// The stored point they were transported from (the target for a hit).
    pub source: [Rational; 3],
    /// Verified digits of that source.
    pub source_verified_digits: u32,
    /// The first 120 characters of the source's provenance.
    pub source_provenance: String,
    /// [`transport_cost`] between source and target.
    pub cost: f64,
    /// Whether the source has the target's mass ratio.
    pub same_mass_ratio: bool,
    /// Accepted charts (kernel) or steps (checked).
    pub steps: usize,
    /// Rejected step proposals.
    pub rejected_steps: usize,
    /// Largest Taylor order.
    pub series_order: usize,
    /// Working precision in bits.
    pub working_bits: u32,
    /// Verified digits of the result (RustFlow's scale).
    pub verified_digits: u32,
    /// Largest absolute error estimate of the result.
    pub largest_error: f64,
    /// Admissible candidates of the rung that produced the result.
    pub candidates: usize,
    /// Why candidates (of any rung) were given up, in order.
    pub rejections: Vec<String>,
    /// Whether the converted source came from the memo.
    pub memo_hit: bool,
    /// Index search.
    pub selection: StageTime,
    /// Record-to-boundary conversion (zero on a memo hit).
    pub conversion: StageTime,
    /// Transport, including failed candidates of the rung that produced the result.
    pub transport: StageTime,
    /// Selection, conversion and transport of the rungs that failed before the one that
    /// produced the result.
    pub discarded: StageTime,
    /// Whether the result was inserted into the bank.
    pub inserted: bool,
    /// Why the insertion failed, if it did (the result is used regardless).
    pub write_back_error: Option<String>,
}

impl KernelReport {
    /// CPU seconds of selection, conversion and transport, including the failed rungs
    /// for this vector.
    pub fn cpu_seconds(&self) -> f64 {
        self.selection.cpu_seconds()
            + self.conversion.cpu_seconds()
            + self.transport.cpu_seconds()
            + self.discarded.cpu_seconds()
    }

    fn spent(&self) -> StageTime {
        self.selection
            .plus(self.conversion)
            .plus(self.transport)
            .plus(self.discarded)
    }
}

/// The difference between the evaluated point and the point the input describes: a
/// snapped mass ratio ([`SnapConvention::KeepTU`], [`SnapConvention::KeepST`]) or an
/// `s + t + u - mH^2` inconsistency beyond rounding that was absorbed into `s`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Displacement {
    /// Largest [`transport_cost`] between the evaluated and the described point over the
    /// seven crossed targets (0 when they coincide).
    pub cost: f64,
    /// Relative change of the amplitude in the helicity-summed Gram norm between the two
    /// points: [`DISPLACEMENT_SENSITIVITY`] times `cost` (1 when the two points lie in
    /// different cells). For a counted displacement whose bound exceeds a tenth of the
    /// tolerance, the evaluated difference plus the described point's own error estimate
    /// instead (the described point is evaluated after the requested one, within what
    /// remains of the point's budget; if it cannot be evaluated the bound is used).
    pub relative: f64,
    /// Whether `relative` was evaluated rather than bounded.
    pub evaluated: bool,
    /// Whether [`EwEstimate::relative_error`] includes `relative`: true for an `s + t +
    /// u` inconsistency of the input, false for a mass ratio snapped on purpose (the
    /// snapped point is then the target, and `relative` bounds its shift from the
    /// requested masses for information).
    pub counted: bool,
}

/// The form factors of one boson at one point with their error estimate.
#[derive(Clone, Debug)]
pub struct EwEstimate {
    /// The exact point evaluated.
    pub point: EwPoint,
    /// `F1..F4` rounded to binary64 (normalisation of [`crate::types`]).
    pub form_factors: FormFactors<f64>,
    /// The projection: full-precision values and the composition of the error.
    pub projection: Projected,
    /// The tolerance that was requested.
    pub tolerance: f64,
    /// Whether the estimate ([`EwEstimate::relative_error`]) meets the tolerance.
    pub met: bool,
    /// The highest rung any of the seven vectors needed.
    pub rung: Rung,
    /// The seven vectors, in the order of [`NEEDED`].
    pub transports: Vec<KernelReport>,
    /// Escalation steps taken, in order.
    pub escalations: Vec<String>,
    /// All projections of this point.
    pub projection_time: StageTime,
    /// Number of projections (1 without escalation).
    pub projections: usize,
    /// Work not reflected in `transports`: escalated vectors that were not better,
    /// vectors replaced by better ones, failed escalations and the evaluation of the
    /// described point for [`EwEstimate::displacement`].
    pub discarded: StageTime,
    /// The effect of evaluating at a point other than the one the input describes.
    pub displacement: Displacement,
}

impl EwEstimate {
    /// Estimated relative error of the amplitude in the helicity-summed Gram norm: that
    /// of the evaluation ([`Projected::relative_error`]) plus that of a counted
    /// displacement ([`Displacement::counted`]: an `s + t + u` inconsistency of the
    /// input). A mass ratio snapped on purpose is not counted: the snapped point is the
    /// target.
    pub fn relative_error(&self) -> f64 {
        if self.displacement.counted {
            self.projection.relative_error + self.displacement.relative
        } else {
            self.projection.relative_error
        }
    }

    /// CPU seconds spent on this point, including failed and discarded attempts
    /// (vectors shared with other points of the batch are counted for each).
    pub fn cpu_seconds(&self) -> f64 {
        self.spent().cpu_seconds()
    }

    /// All stage times of this point summed.
    fn spent(&self) -> StageTime {
        self.transports
            .iter()
            .fold(StageTime::default(), |sum, report| sum.plus(report.spent()))
            .plus(self.projection_time)
            .plus(self.discarded)
    }
}

/// Whether `point` differs from the point its input describes only by a mass ratio
/// snapped on purpose: it is snapped, and the described point keeps its `s` and `t`
/// ([`SnapConvention::KeepST`]) or its `t` and `u` ([`SnapConvention::KeepTU`]). An
/// `s + t + u` inconsistency of the input (alone or together with snapping) is not.
fn snapped_on_purpose(point: &EwPoint, described: &EwPoint) -> bool {
    if point.snapped().is_none() {
        return false;
    }
    let (p, d) = (point.point(), described.point());
    p[1] == d[1] && (p[0] == d[0] || point.u() == described.u())
}

/// `||A_a - A_b|| / ||A_b||` in the helicity-summed Gram norm at `point = (s, t, b)`
/// (units of `mV^2`) for two sets of form factors of the same boson.
fn gram_relative_difference(
    a: &[Complex<symbolica::domains::float::Float>; 4],
    b: &[Complex<symbolica::domains::float::Float>; 4],
    point: &[Rational; 3],
) -> f64 {
    let [s, t, mass_ratio] = point;
    let u = &(mass_ratio - s) - t;
    let classes = helicity_weights(&Mandelstam {
        s: s.to_f64(),
        t: t.to_f64(),
        u: u.to_f64(),
        mh2: mass_ratio.to_f64(),
    });
    let (mut difference, mut norm) = (0.0f64, 0.0f64);
    for class in classes {
        let (mut dre, mut dim, mut re, mut im) = (0.0, 0.0, 0.0, 0.0);
        for row in 0..4 {
            let delta_re = (a[row].re.clone() - &b[row].re).to_f64();
            let delta_im = (a[row].im.clone() - &b[row].im).to_f64();
            dre += class[row] * delta_re;
            dim += class[row] * delta_im;
            re += class[row] * b[row].re.to_f64();
            im += class[row] * b[row].im.to_f64();
        }
        difference += dre * dre + dim * dim;
        norm += re * re + im * im;
    }
    if norm > 0.0 {
        (difference / norm).sqrt()
    } else {
        f64::INFINITY
    }
}

/// One transport of [`EwEngine::cost_study`].
#[derive(Clone, Debug)]
pub struct CostSample {
    /// Family of the target.
    pub family: Family,
    /// Crossing index of the target (0 to 3).
    pub crossing: usize,
    /// [`transport_cost`] between source and target.
    pub cost: f64,
    /// Whether the transport succeeded.
    pub succeeded: bool,
    /// Accepted charts.
    pub steps: usize,
    /// Largest Taylor order.
    pub series_order: usize,
    /// Working precision in bits.
    pub working_bits: u32,
    /// CPU seconds of the transport.
    pub seconds: f64,
}

/// One-time costs of [`EwEngine::new`].
#[derive(Clone, Copy, Debug, Default)]
pub struct EngineLoadTimes {
    /// Loading both canonical systems and extracting their singular polynomials.
    pub systems: StageTime,
    /// Building both canonical kernels.
    pub kernels: StageTime,
    /// Building (or fetching the process-wide) compiled projection.
    pub projection: StageTime,
    /// Building the source index from the bank.
    pub index: StageTime,
}

/// How [`EwEngine::evaluate_point`] obtains and projects the vectors.
#[derive(Clone, Copy)]
enum Mode {
    /// Production rung, projection in double-double, escalation to the tolerance.
    Production,
    /// Fixed kernel settings and projection arithmetic, no escalation.
    Fixed(KernelSettings, Arithmetic),
}

/// A transported (or stored) master vector with its report.
#[derive(Clone)]
struct Transported {
    boundary: Arc<CachedBoundary>,
    report: KernelReport,
}

/// Why a kernel rung produced nothing.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct RungFailure {
    /// No admissible source within the cost cap.
    no_candidates: bool,
    /// Every attempted transport exhausted its step budget.
    only_limits: bool,
    /// The point's budget ran out.
    expired: bool,
    /// At least one transport missed the requested accuracy.
    accuracy: bool,
}

/// The deadline of one point and the cancellation that enforces it inside RustFlow.
#[derive(Clone, Default)]
struct Budget {
    deadline: Option<Instant>,
    context: RunContext,
    /// Keeps the watchdog's registration alive (the watchdog holds a weak reference).
    _flag: Option<Arc<AtomicBool>>,
}

impl Budget {
    fn expired(&self) -> bool {
        self.context.cancellation.is_cancelled()
            || self.deadline.is_some_and(|d| Instant::now() >= d)
    }
}

/// One thread per engine that cancels the transports of points whose deadline passed
/// (RustFlow checks its cancellation token between charts). It uses no Symbolica state.
struct Watchdog {
    shared: Arc<(Mutex<WatchState>, Condvar)>,
}

#[derive(Default)]
struct WatchState {
    entries: Vec<(Instant, Weak<AtomicBool>)>,
    shutdown: bool,
}

impl Watchdog {
    fn start() -> std::io::Result<Self> {
        let shared: Arc<(Mutex<WatchState>, Condvar)> = Arc::default();
        let worker = shared.clone();
        std::thread::Builder::new()
            .name("pp_hj-ew-deadlines".into())
            .spawn(move || {
                let (lock, signal) = &*worker;
                let Ok(mut state) = lock.lock() else {
                    return;
                };
                loop {
                    if state.shutdown {
                        return;
                    }
                    let now = Instant::now();
                    state
                        .entries
                        .retain(|(deadline, flag)| match flag.upgrade() {
                            Some(flag) if *deadline <= now => {
                                flag.store(true, Ordering::Relaxed);
                                false
                            }
                            Some(_) => true,
                            None => false,
                        });
                    let next = state.entries.iter().map(|(d, _)| *d).min();
                    state = match next {
                        Some(deadline) => match signal
                            .wait_timeout(state, deadline.saturating_duration_since(now))
                        {
                            Ok((guard, _)) => guard,
                            Err(_) => return,
                        },
                        None => match signal.wait(state) {
                            Ok(guard) => guard,
                            Err(_) => return,
                        },
                    };
                }
            })?;
        Ok(Self { shared })
    }

    fn register(&self, deadline: Instant, flag: &Arc<AtomicBool>) {
        let (lock, signal) = &*self.shared;
        if let Ok(mut state) = lock.lock() {
            state.entries.push((deadline, Arc::downgrade(flag)));
            signal.notify_one();
        }
    }
}

impl Drop for Watchdog {
    fn drop(&mut self) {
        let (lock, signal) = &*self.shared;
        if let Ok(mut state) = lock.lock() {
            state.shutdown = true;
            signal.notify_one();
        }
    }
}

/// What is known about one target before transporting.
struct Target {
    family: Family,
    point: [Rational; 3],
    cell: Cell,
    sheets: Vec<bool>,
    z: Vec<f64>,
    germ: RootGerm,
    destination: BTreeMap<Symbol, Atom>,
}

/// The index entries of one cell.
#[derive(Default)]
struct Group {
    infos: Vec<RecordInfo>,
    /// Flat `ln |P_k|` coordinates, `stride` per entry.
    z: Vec<f64>,
    /// The coordinate with the widest spread in the cell.
    key: usize,
    /// Entry ids sorted by coordinate `key`: the search scans only the window of
    /// entries whose `key` coordinate alone does not already exceed the bound.
    order: Vec<u32>,
}

impl Group {
    /// Choose the sort coordinate and sort the entries.
    fn finalize(&mut self, stride: usize) {
        let count = self.infos.len();
        if count == 0 || stride == 0 {
            return;
        }
        let spread = |k: usize| {
            let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
            for id in 0..count {
                let x = self.z[id * stride + k];
                if x.is_finite() {
                    low = low.min(x);
                    high = high.max(x);
                }
            }
            high - low
        };
        self.key = (0..stride)
            .max_by(|&a, &b| spread(a).total_cmp(&spread(b)))
            .unwrap_or(0);
        let key = self.key;
        let z = &self.z;
        let mut order: Vec<u32> = (0..count as u32).collect();
        order.sort_by(|&a, &b| {
            z[a as usize * stride + key].total_cmp(&z[b as usize * stride + key])
        });
        self.order = order;
    }

    /// Insert the last pushed entry at its sorted position.
    fn insert_sorted(&mut self, stride: usize) {
        let id = self.infos.len() - 1;
        if self.order.len() != id {
            self.finalize(stride);
            return;
        }
        let x = self.z[id * stride + self.key];
        let key = self.key;
        let z = &self.z;
        let position = self
            .order
            .partition_point(|&other| z[other as usize * stride + key] < x);
        self.order.insert(position, id as u32);
    }
}

/// The best candidates of a search, at the target's mass ratio and at others.
struct Best {
    same: Vec<(f64, usize)>,
    other: Vec<(f64, usize)>,
    limit: usize,
    max_cost: f64,
    prefer_same: bool,
}

impl Best {
    fn bound_of(&self, list: &[(f64, usize)]) -> f64 {
        if list.len() < self.limit {
            self.max_cost
        } else {
            list.last().map_or(self.max_cost, |c| c.0)
        }
    }

    fn bound(&self, same_b: bool) -> f64 {
        if same_b || !self.prefer_same {
            self.bound_of(&self.same)
        } else {
            self.bound_of(&self.other)
        }
    }

    /// The largest bound of the two lists: no entry beyond it can enter either.
    fn window(&self) -> f64 {
        if self.prefer_same {
            self.bound_of(&self.same).max(self.bound_of(&self.other))
        } else {
            self.bound_of(&self.same)
        }
    }

    fn push(&mut self, same_b: bool, cost: f64, id: usize) {
        let limit = self.limit;
        let list = if same_b || !self.prefer_same {
            &mut self.same
        } else {
            &mut self.other
        };
        let position = list.partition_point(|c| c.0 <= cost);
        list.insert(position, (cost, id));
        list.truncate(limit);
    }
}

#[derive(Default)]
struct FamilyIndex {
    stride: usize,
    groups: HashMap<Cell, Group>,
    records: usize,
    skipped: usize,
}

struct Candidate {
    info: RecordInfo,
    cost: f64,
    same_b: bool,
}

/// Bounded map of converted boundaries.
struct Memo {
    capacity: usize,
    clock: AtomicU64,
    map: Mutex<HashMap<(Family, [u8; 16]), (Arc<CachedBoundary>, u64)>>,
    hits: AtomicU64,
    misses: AtomicU64,
}

impl Memo {
    fn new(capacity: usize) -> Self {
        Self {
            capacity,
            clock: AtomicU64::new(0),
            map: Mutex::new(HashMap::new()),
            hits: AtomicU64::new(0),
            misses: AtomicU64::new(0),
        }
    }

    fn get(&self, key: &(Family, [u8; 16])) -> Option<Arc<CachedBoundary>> {
        let tick = self.clock.fetch_add(1, Ordering::Relaxed);
        let mut map = self.map.lock().ok()?;
        let entry = map.get_mut(key)?;
        entry.1 = tick;
        self.hits.fetch_add(1, Ordering::Relaxed);
        Some(entry.0.clone())
    }

    fn insert(&self, key: (Family, [u8; 16]), boundary: Arc<CachedBoundary>) {
        self.misses.fetch_add(1, Ordering::Relaxed);
        if self.capacity == 0 {
            return;
        }
        let tick = self.clock.fetch_add(1, Ordering::Relaxed);
        if let Ok(mut map) = self.map.lock() {
            if map.len() >= self.capacity {
                // Evict the least recently used eighth at once.
                let mut ages: Vec<u64> = map.values().map(|(_, t)| *t).collect();
                ages.sort_unstable();
                let cut = ages[(ages.len() / 8).min(ages.len() - 1)];
                map.retain(|_, (_, t)| *t > cut);
            }
            map.insert(key, (boundary, tick));
        }
    }
}

/// Statistics of the boundary memo.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct MemoStats {
    /// Boundaries held.
    pub held: usize,
    /// Look-ups served from the memo.
    pub hits: u64,
    /// Conversions performed.
    pub misses: u64,
}

/// The production evaluator of the electroweak form factors.
pub struct EwEngine {
    systems: [HiggsJetIntegralSystem; 2],
    singular: [SingularSet; 2],
    projection: Arc<Projection>,
    bank: Arc<PointBank>,
    index: RwLock<[FamilyIndex; 2]>,
    memo: Memo,
    options: EngineOptions,
    threads: usize,
    pool: Option<rayon::ThreadPool>,
    checked: OnceLock<std::result::Result<EwEvaluator, String>>,
    warnings: Vec<String>,
    load: EngineLoadTimes,
    /// Whether Symbolica was licensed when the engine was built; without a licence every
    /// evaluation passes [`crate::symbolic_guard::enter`].
    licensed: bool,
    watchdog: OnceLock<Option<Watchdog>>,
    written_records: AtomicUsize,
    written_bytes: AtomicUsize,
}

impl std::fmt::Debug for EwEngine {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("EwEngine")
            .field("threads", &self.threads)
            .field("licensed", &self.licensed)
            .field("options", &self.options)
            .field("warnings", &self.warnings)
            .finish()
    }
}

fn family_slot(family: Family) -> usize {
    match family {
        Family::Planar => 0,
        Family::Nonplanar => 1,
    }
}

fn short(text: &str, limit: usize) -> String {
    if text.len() <= limit {
        text.to_owned()
    } else {
        let mut end = limit;
        while !text.is_char_boundary(end) {
            end -= 1;
        }
        format!("{}...", &text[..end])
    }
}

fn approximate(point: &[Rational; 3]) -> String {
    format!(
        "({:.6e}, {:.6e}, {:.6e})",
        point[0].to_f64(),
        point[1].to_f64(),
        point[2].to_f64()
    )
}

fn largest_error(boundary: &CachedBoundary) -> f64 {
    boundary
        .accuracy
        .comparison_errors()
        .iter()
        .flatten()
        .map(|e| e.to_f64())
        .fold(0.0, f64::max)
}

impl EwEngine {
    /// Load the systems, build the kernels, the projection and the source index of
    /// `bank`.
    ///
    /// Without a Symbolica licence the engine runs on one thread, and only on the owner
    /// thread of the restricted state ([`crate::symbolic_guard`],
    /// [`EwEngine::owner_thread`]); the calling thread becomes the owner when there is
    /// none.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for inconsistent options, [`Error::RustFlow`] or
    /// [`Error::Unsupported`] when a system, a kernel or the projection cannot be built,
    /// or when Symbolica is not licensed and the calling thread may not use it (another
    /// thread of this process owns the restricted state, or another process of the user
    /// holds Symbolica's lock).
    pub fn new(bank: Arc<PointBank>, options: EngineOptions) -> Result<Self> {
        if !(options.tolerance > 0.0)
            || options.candidates == 0
            || options.threads == 0
            || !(options.max_cost > 0.0)
            || options.projection_bits < 107
        {
            return Err(Error::InvalidInput(
                "tolerance, candidates, threads and max_cost must be positive and \
                 projection_bits above 106"
                    .into(),
            ));
        }
        if let Some(region) = options.supported_region
            && !(region.min_softness >= 0.0 && region.min_collinearity >= 0.0)
        {
            return Err(Error::InvalidInput(
                "the supported region's bounds must be non-negative".into(),
            ));
        }
        if let Some(policy) = options.write_back
            && !(policy.min_separation >= 0.0)
        {
            return Err(Error::InvalidInput(
                "the write-back separation must be non-negative".into(),
            ));
        }
        let licensed = crate::symbolic_guard::is_licensed();
        if !licensed {
            crate::symbolic_guard::enter("building an electroweak engine")?;
        }
        if options.kernel.digits + options.kernel.guard_digits > 27 {
            return Err(Error::InvalidInput(
                "the production kernel rung must fit double-double arithmetic \
                 (digits + guard_digits <= 27)"
                    .into(),
            ));
        }
        super::transport::snap_mass_ratio(&Rational::from(2), options.mass_ratio_tolerance)?;
        options.kernel.flow_options().validate()?;
        options.escalation.flow_options().validate()?;
        crate::data::install();
        let mut load = EngineLoadTimes::default();
        let watch = Stopwatch::start();
        let planar = HiggsJetIntegralSystem::load(plugin_kind(Family::Planar), NAMESPACE)?;
        let nonplanar = HiggsJetIntegralSystem::load(plugin_kind(Family::Nonplanar), NAMESPACE)?;
        let singular = [
            SingularSet::of_system(&planar)?,
            SingularSet::of_system(&nonplanar)?,
        ];
        load.systems = watch.stop();
        let watch = Stopwatch::start();
        planar.canonical_system().kernel()?;
        nonplanar.canonical_system().kernel()?;
        load.kernels = watch.stop();
        let watch = Stopwatch::start();
        let projection = Projection::shared()?;
        load.projection = watch.stop();
        let mut warnings = Vec::new();
        let mut threads = options.threads;
        if threads > 1 && !licensed {
            let warning = format!(
                "Symbolica is not licensed: the electroweak engine runs on one thread instead \
                 of {threads}, and only on the thread that built it (an unlicensed Symbolica \
                 aborts the process when a second thread uses it)"
            );
            eprintln!("pp_hj: {warning}");
            warnings.push(warning);
            threads = 1;
        }
        let pool = if threads > 1 {
            Some(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .thread_name(|index| format!("pp_hj-ew-{index}"))
                    .build()
                    .map_err(|e| Error::InvalidInput(format!("worker pool: {e}")))?,
            )
        } else {
            None
        };
        let engine = Self {
            systems: [planar, nonplanar],
            singular,
            projection,
            memo: Memo::new(options.memo_capacity),
            bank,
            index: RwLock::new([FamilyIndex::default(), FamilyIndex::default()]),
            options,
            threads,
            pool,
            checked: OnceLock::new(),
            warnings,
            load,
            licensed,
            watchdog: OnceLock::new(),
            written_records: AtomicUsize::new(0),
            written_bytes: AtomicUsize::new(0),
        };
        let watch = Stopwatch::start();
        engine.rebuild_index()?;
        let mut engine = engine;
        engine.load.index = watch.stop();
        Ok(engine)
    }

    /// Rebuild the source index from the bank, e.g. after records were added to it by
    /// other code. Records on a singular surface or not on their physical root sheets
    /// are skipped (counted in [`EwEngine::index_counts`]).
    ///
    /// # Errors
    /// Never at present; kept fallible for banks that fail to enumerate.
    pub fn rebuild_index(&self) -> Result<()> {
        let mut fresh = [FamilyIndex::default(), FamilyIndex::default()];
        for family in [Family::Planar, Family::Nonplanar] {
            let index = &mut fresh[family_slot(family)];
            index.stride = self.singular(family).len();
            for info in self.bank.infos(family) {
                self.add_to_index(index, info, false);
            }
            let stride = index.stride;
            for group in index.groups.values_mut() {
                group.finalize(stride);
            }
        }
        *self
            .index
            .write()
            .map_err(|_| Error::InvalidInput("source index lock poisoned".into()))? = fresh;
        Ok(())
    }

    fn add_to_index(&self, index: &mut FamilyIndex, info: RecordInfo, keep_sorted: bool) {
        let set = self.singular(info.family);
        let admissible = set.cell(&info.point).ok().filter(|_| {
            physical_root_sheets(info.family, &info.point)
                .is_ok_and(|sheets| sheets == info.root_sheets)
        });
        let stride = index.stride;
        match admissible {
            Some(cell) => {
                let group = index.groups.entry(cell).or_default();
                group.z.extend(set.log_coordinates(&info.point));
                group.infos.push(info);
                if keep_sorted {
                    group.insert_sorted(stride);
                }
                index.records += 1;
            }
            None => index.skipped += 1,
        }
    }

    /// Records indexed and records skipped (singular point or non-physical sheets), per
    /// family `[planar, non-planar]`.
    pub fn index_counts(&self) -> [(usize, usize); 2] {
        match self.index.read() {
            Ok(index) => [
                (index[0].records, index[0].skipped),
                (index[1].records, index[1].skipped),
            ],
            Err(_) => [(0, 0); 2],
        }
    }

    /// The options.
    pub fn options(&self) -> &EngineOptions {
        &self.options
    }

    /// Worker threads actually used (after the licence clamp).
    pub fn threads(&self) -> usize {
        self.threads
    }

    /// Without a Symbolica licence, the thread from which the engine can be used now: the
    /// owner of the process's restricted Symbolica state ([`crate::symbolic_guard::owner`]).
    /// `None` with a licence (any thread may call), and also while no live thread owns
    /// it (the next thread that calls becomes the owner). [`EwEngine::evaluate`],
    /// [`EwEngine::evaluate_fixed`] and [`EwEngine::cost_study`] return
    /// [`Error::Unsupported`] on any other thread instead of letting Symbolica abort the
    /// process.
    pub fn owner_thread(&self) -> Option<ThreadId> {
        if self.licensed {
            None
        } else {
            crate::symbolic_guard::owner()
        }
    }

    /// Whether the calling thread may use the engine now (see [`EwEngine::owner_thread`]).
    pub fn usable_here(&self) -> bool {
        self.licensed || crate::symbolic_guard::usable_here()
    }

    /// Prepare an evaluation on the calling thread: `Ok(false)` with a licence (any
    /// thread, the engine's own pool); without one, `Ok(true)` after making sure the
    /// calling thread may use Symbolica (it becomes the owner of the restricted state if
    /// there is none), and the evaluation must then stay on this thread.
    ///
    /// # Errors
    /// [`Error::Unsupported`] without a licence when another thread or process owns
    /// Symbolica's restricted state ([`crate::symbolic_guard::enter`]).
    pub fn claim_calling_thread(&self) -> Result<bool> {
        if self.licensed {
            return Ok(false);
        }
        crate::symbolic_guard::enter("an electroweak evaluation")?;
        Ok(true)
    }

    fn check_thread(&self, what: &str) -> Result<()> {
        if self.licensed {
            Ok(())
        } else {
            crate::symbolic_guard::enter(what)
        }
    }

    /// A budget for one point starting now, enforced inside RustFlow by the watchdog.
    fn budget(&self) -> Budget {
        let budget = self.options.escalation_budget;
        let Some(deadline) = Instant::now().checked_add(budget) else {
            return Budget::default();
        };
        let watchdog = self
            .watchdog
            .get_or_init(|| Watchdog::start().ok())
            .as_ref();
        let flag = Arc::new(AtomicBool::new(false));
        match watchdog {
            Some(watchdog) => watchdog.register(deadline, &flag),
            // Without a watchdog thread the budget is still checked between transports.
            None => {}
        }
        Budget {
            deadline: Some(deadline),
            context: RunContext {
                cancellation: CancellationToken::from_flag(flag.clone()),
                progress: None,
            },
            _flag: Some(flag),
        }
    }

    /// Warnings raised at construction (e.g. the thread clamp without a licence).
    pub fn warnings(&self) -> &[String] {
        &self.warnings
    }

    /// One-time costs of the construction.
    pub fn load_times(&self) -> EngineLoadTimes {
        self.load
    }

    /// The bank the engine draws from (and writes to, with [`EngineOptions::write_back`]).
    pub fn bank(&self) -> &Arc<PointBank> {
        &self.bank
    }

    /// The compiled projection.
    pub fn projection(&self) -> &Arc<Projection> {
        &self.projection
    }

    /// The canonical system of `family`.
    pub fn system(&self, family: Family) -> &HiggsJetIntegralSystem {
        &self.systems[family_slot(family)]
    }

    /// The singular polynomials of `family`.
    pub fn singular(&self, family: Family) -> &SingularSet {
        &self.singular[family_slot(family)]
    }

    /// Statistics of the boundary memo.
    pub fn memo_stats(&self) -> MemoStats {
        MemoStats {
            held: self.memo.map.lock().map(|m| m.len()).unwrap_or(0),
            hits: self.memo.hits.load(Ordering::Relaxed),
            misses: self.memo.misses.load(Ordering::Relaxed),
        }
    }

    fn target(&self, family: Family, point: &[Rational; 3]) -> Result<Target> {
        let set = self.singular(family);
        let cell = set.cell(point)?;
        let sheets = physical_root_sheets(family, point)?;
        let system = self.system(family);
        Ok(Target {
            family,
            point: point.clone(),
            cell,
            z: set.log_coordinates(point),
            germ: root_germ(system, &sheets)?,
            sheets,
            destination: coordinates(system, point),
        })
    }

    /// Admissible stored boundaries for `target` with at least `digits` verified digits,
    /// best first, and the exact hit if the bank holds the target.
    fn candidates(
        &self,
        target: &Target,
        digits: u32,
        limit: usize,
    ) -> Result<(Vec<Candidate>, Option<RecordInfo>, usize)> {
        let index = self
            .index
            .read()
            .map_err(|_| Error::InvalidInput("source index lock poisoned".into()))?;
        let family = &index[family_slot(target.family)];
        let Some(group) = family.groups.get(&target.cell) else {
            return Ok((Vec::new(), None, 0));
        };
        let stride = family.stride;
        let b = &target.point[2];
        let b64 = b.to_f64();
        let window = self.options.mass_ratio_tolerance;
        // Records within the mass-ratio tolerance count as being at the target's ratio
        // (the stored ratios lie 0.56 apart, so at most one of them does).
        let same_ratio = |stored: &Rational| {
            if window > 0.0 {
                (stored.to_f64() - b64).abs() <= window
            } else {
                stored == b
            }
        };
        let mut best = Best {
            same: Vec::new(),
            other: Vec::new(),
            limit,
            max_cost: self.options.max_cost,
            prefer_same: self.options.prefer_same_mass_ratio,
        };
        let mut hit = None;
        let key = group.key;
        let anchor = target.z[key];
        let coordinate = |id: usize| group.z[id * stride + key];
        let mut visit = |id: usize, best: &mut Best| {
            let info = &group.infos[id];
            if self.effective_digits(info) < digits || info.root_sheets != target.sheets {
                return;
            }
            let same_b = same_ratio(&info.point[2]);
            let z = &group.z[id * stride..(id + 1) * stride];
            let bound = best.bound(same_b);
            let cost = transport_cost_bounded(&target.z, z, bound);
            if cost == 0.0 && info.point == target.point {
                hit = Some(info.clone());
                return;
            }
            if cost <= bound {
                best.push(same_b, cost, id);
            }
        };
        // Scan outwards from the target's position in the sort order; the key
        // coordinate alone is a lower bound of the cost.
        let start = group
            .order
            .partition_point(|&id| coordinate(id as usize) < anchor);
        for &id in &group.order[start..] {
            if coordinate(id as usize) - anchor > best.window() {
                break;
            }
            visit(id as usize, &mut best);
        }
        for &id in group.order[..start].iter().rev() {
            if anchor - coordinate(id as usize) > best.window() {
                break;
            }
            visit(id as usize, &mut best);
        }
        let candidates: Vec<Candidate> = best
            .same
            .into_iter()
            .chain(best.other)
            .map(|(cost, id)| Candidate {
                same_b: same_ratio(&group.infos[id].point[2]),
                info: group.infos[id].clone(),
                cost,
            })
            .collect();
        // The number of admissible records is reported only when nothing was found.
        let admissible = if candidates.is_empty() {
            group
                .infos
                .iter()
                .filter(|info| {
                    self.effective_digits(info) >= digits && info.root_sheets == target.sheets
                })
                .count()
        } else {
            candidates.len()
        };
        Ok((candidates, hit, admissible))
    }

    /// Verified digits of a stored record as the engine uses them: its claim, or with
    /// [`EngineOptions::trust_stored_errors`] what its largest stored error supports on
    /// RustFlow's scale `max(1, |value|)` when that is more, capped by its precision and
    /// by its claim plus [`STORED_ERROR_LIFT_MARGIN`].
    pub fn effective_digits(&self, info: &RecordInfo) -> u32 {
        if !self.options.trust_stored_errors {
            return info.verified_digits;
        }
        let cap = ((f64::from(info.bits) * std::f64::consts::LOG10_2) as u32)
            .saturating_sub(4)
            .min(info.verified_digits + STORED_ERROR_LIFT_MARGIN);
        let supported = if info.max_error > 0.0 {
            (-info.max_error.log10()).floor().clamp(0.0, 1e6) as u32
        } else {
            cap
        };
        info.verified_digits.max(supported.min(cap))
    }

    fn convert(&self, info: &RecordInfo) -> Result<(Arc<CachedBoundary>, bool, StageTime)> {
        let watch = Stopwatch::start();
        let key = (info.family, info.digest);
        if let Some(boundary) = self.memo.get(&key) {
            return Ok((boundary, true, watch.stop()));
        }
        let record = self.bank.record(info)?.ok_or_else(|| {
            Error::Cache(format!(
                "the record at {} is no longer in the bank",
                approximate(&info.point)
            ))
        })?;
        // Indexed records are regular points of their cell on the physical sheets, and
        // the kernel tests the ends of every segment exactly: RustFlow's exact domain
        // test of the source is not repeated here.
        let digits = self.effective_digits(info);
        let boundary = if digits > record.verified_digits {
            let mut trusted = (*record).clone();
            trusted.verified_digits = digits;
            cached_boundary_unchecked(self.system(info.family), &trusted)?
        } else {
            cached_boundary_unchecked(self.system(info.family), &record)?
        };
        let boundary = Arc::new(boundary);
        self.memo.insert(key, boundary.clone());
        Ok((boundary, false, watch.stop()))
    }

    fn empty_report(&self, target: &Target, rung: Rung) -> KernelReport {
        KernelReport {
            family: target.family,
            target: target.point.clone(),
            rung,
            source: target.point.clone(),
            source_verified_digits: 0,
            source_provenance: String::new(),
            cost: 0.0,
            same_mass_ratio: true,
            steps: 0,
            rejected_steps: 0,
            series_order: 0,
            working_bits: 0,
            verified_digits: 0,
            largest_error: 0.0,
            candidates: 0,
            rejections: Vec::new(),
            memo_hit: false,
            selection: StageTime::default(),
            conversion: StageTime::default(),
            transport: StageTime::default(),
            discarded: StageTime::default(),
            inserted: false,
            write_back_error: None,
        }
    }

    /// Transport `target` with the kernel at `settings`, trying the best candidates
    /// with at least `source_digits` verified digits, within `budget`. On failure the
    /// time spent is added to `spent` and the reason to `failure`.
    #[allow(clippy::too_many_arguments)]
    fn kernel_transport(
        &self,
        target: &Target,
        rung: Rung,
        settings: &KernelSettings,
        source_digits: u32,
        budget: &Budget,
        history: &mut Vec<String>,
        spent: &mut StageTime,
        failure: &mut RungFailure,
    ) -> Result<Transported> {
        *failure = RungFailure::default();
        let mut report = self.empty_report(target, rung);
        let watch = Stopwatch::start();
        let (candidates, hit, admissible) =
            self.candidates(target, source_digits, self.options.candidates)?;
        report.selection = watch.stop();
        report.candidates = candidates.len();
        if let Some(info) = hit {
            match self.convert(&info) {
                Ok((boundary, memo_hit, conversion)) => {
                    report.rung = Rung::Hit;
                    report.memo_hit = memo_hit;
                    report.conversion = conversion;
                    report.source_verified_digits = boundary.accuracy.verified_digits();
                    report.source_provenance = short(&info.provenance, 120);
                    report.verified_digits = boundary.accuracy.verified_digits();
                    report.largest_error = largest_error(&boundary);
                    report.rejections = std::mem::take(history);
                    return Ok(Transported { boundary, report });
                }
                Err(error) => history.push(format!("stored record at the target: {error}")),
            }
        }
        if candidates.is_empty() {
            *spent = spent.plus(report.selection);
            failure.no_candidates = true;
            let reason = format!(
                "{rung:?}: no stored boundary of cell {} with {} or more verified digits within \
                 cost {} of the target ({admissible} admissible record(s) in the cell)",
                target.cell, source_digits, self.options.max_cost
            );
            history.push(reason);
            return Err(Error::Cache(format!(
                "no stored boundary can serve (s, t, b) = {} of the {:?} family: {}",
                approximate(&target.point),
                target.family,
                history.join("; ")
            )));
        }
        let flow = settings.flow_options();
        let range = EpsilonRange::new(0, EPSILON_ORDERS as i32 - 1)?;
        let system = self.system(target.family);
        let mut transport_time = StageTime::default();
        let mut conversion_time = StageTime::default();
        let mut attempted = 0usize;
        let mut limits = 0usize;
        // After a transport exhausts its step budget, sources that are not nearer would
        // need even more steps: they are skipped.
        let mut limit_cost = f64::INFINITY;
        for candidate in &candidates {
            let label = approximate(&candidate.info.point);
            if budget.expired() {
                failure.expired = true;
                history.push(format!(
                    "{rung:?}: the point's budget of {:?} is exhausted",
                    self.options.escalation_budget
                ));
                break;
            }
            if candidate.cost >= limit_cost {
                history.push(format!(
                    "{rung:?} source {label} (cost {:.3}) skipped after a step-budget failure \
                     from a nearer source",
                    candidate.cost
                ));
                continue;
            }
            let (source, memo_hit, conversion) = match self.convert(&candidate.info) {
                Ok(converted) => converted,
                Err(error) => {
                    history.push(format!("{rung:?} source {label}: unusable record: {error}"));
                    continue;
                }
            };
            conversion_time = conversion_time.plus(conversion);
            let watch = Stopwatch::start();
            let outcome = system.transport().transport_from(
                &source,
                &target.destination,
                Some(&target.germ),
                range,
                &flow,
                &budget.context,
            );
            transport_time = transport_time.plus(watch.stop());
            attempted += 1;
            match outcome {
                Ok(result) => {
                    let boundary = Arc::new(result.boundary);
                    if let Some(diagnostics) = &result.diagnostics {
                        report.steps = diagnostics.steps;
                        report.rejected_steps = diagnostics.rejected_steps;
                        report.series_order = diagnostics.series_order;
                        report.working_bits = diagnostics.working_bits;
                    }
                    report.source = candidate.info.point.clone();
                    report.source_verified_digits = source.accuracy.verified_digits();
                    report.source_provenance = short(&candidate.info.provenance, 120);
                    report.cost = candidate.cost;
                    report.same_mass_ratio = candidate.same_b;
                    report.memo_hit = memo_hit;
                    report.verified_digits = boundary.accuracy.verified_digits();
                    report.largest_error = largest_error(&boundary);
                    report.conversion = conversion_time;
                    report.transport = transport_time;
                    report.rejections = std::mem::take(history);
                    let mut transported = Transported { boundary, report };
                    self.write_back(target, &mut transported);
                    return Ok(transported);
                }
                Err(error) => {
                    use symbolica_amflow::Error as Flow;
                    if matches!(error, Flow::Cancelled) {
                        failure.expired = true;
                        history.push(format!(
                            "{rung:?} source {label} (cost {:.3}): stopped at the end of the \
                             point's budget of {:?}",
                            candidate.cost, self.options.escalation_budget
                        ));
                        break;
                    }
                    let recoverable = matches!(
                        error,
                        Flow::Unsupported(_)
                            | Flow::Accuracy(_)
                            | Flow::Limit(_)
                            | Flow::Numerical(_)
                            | Flow::InsufficientPrecision { .. }
                            | Flow::InvalidInput(_)
                    );
                    if matches!(error, Flow::Limit(_)) {
                        limits += 1;
                        limit_cost = limit_cost.min(candidate.cost);
                    }
                    if matches!(error, Flow::Accuracy(_)) {
                        failure.accuracy = true;
                    }
                    history.push(format!(
                        "{rung:?} source {label} (cost {:.3}): {error}",
                        candidate.cost
                    ));
                    if !recoverable {
                        *spent = spent
                            .plus(report.selection)
                            .plus(conversion_time)
                            .plus(transport_time);
                        return Err(error.into());
                    }
                }
            }
        }
        *spent = spent
            .plus(report.selection)
            .plus(conversion_time)
            .plus(transport_time);
        failure.only_limits = attempted > 0 && limits == attempted;
        let what = if failure.expired {
            "the point's budget ran out before a stored boundary could be transported to"
        } else {
            "no stored boundary could be transported to"
        };
        Err(Error::Cache(format!(
            "{what} (s, t, b) = {} of the {:?} family: {}",
            approximate(&target.point),
            target.family,
            history.join("; ")
        )))
    }

    fn checked_evaluator(&self) -> Result<&EwEvaluator> {
        self.checked
            .get_or_init(|| {
                let source: Arc<dyn BoundarySource> = self.bank.clone();
                EwEvaluator::new(
                    source,
                    EwOptions {
                        threads: 1,
                        insert_results: false,
                        insert_checkpoints: false,
                        ..self.options.checked.clone()
                    },
                )
                .map_err(|e| e.to_string())
            })
            .as_ref()
            .map_err(|message| Error::Unsupported(format!("checked transport: {message}")))
    }

    /// Whether RustFlow's checked transport at `digits` could do better than the kernel
    /// rungs whose failure is `failure`: it draws from the same bank, so it needs a
    /// source within reach that holds the digits it requires, a kernel failure other than
    /// step-budget exhaustion (its steps are dearer), and time left.
    fn checked_can_help(
        &self,
        target: &Target,
        digits: u32,
        failure: &RungFailure,
        budget: &Budget,
    ) -> std::result::Result<(), String> {
        if !self.options.checked_fallback {
            return Err("the checked rung is disabled".into());
        }
        if budget.expired() {
            return Err("the point's budget is exhausted".into());
        }
        if failure.no_candidates {
            return Err(format!(
                "no stored source lies within cost {} of the target",
                self.options.max_cost
            ));
        }
        if failure.only_limits {
            return Err("every kernel transport exhausted its step budget".into());
        }
        let needed = digits + self.options.checked.source_margin_digits;
        match self.candidates(target, needed, 1) {
            Ok((found, hit, _)) if !found.is_empty() || hit.is_some() => Ok(()),
            _ => Err(format!(
                "no source within reach holds the {needed} digits the checked transport needs"
            )),
        }
    }

    /// RustFlow's checked transport at `digits`.
    fn checked_transport(
        &self,
        target: &Target,
        digits: u32,
        budget: &Budget,
        history: &mut Vec<String>,
        spent: &mut StageTime,
    ) -> Result<Transported> {
        let evaluator = self.checked_evaluator()?;
        let mut report = self.empty_report(target, Rung::Checked);
        let watch = Stopwatch::start();
        let outcome =
            evaluator.masters_with_context(target.family, &target.point, digits, &budget.context);
        report.transport = watch.stop();
        let masters = outcome.inspect_err(|error| {
            *spent = spent.plus(report.transport);
            history.push(format!("Checked at {digits} digits: {error}"));
        })?;
        let watch = Stopwatch::start();
        let boundary = Arc::new(cached_boundary(
            self.system(target.family),
            &masters.record,
        )?);
        report.conversion = watch.stop();
        report.source = masters.report.source.clone();
        report.source_verified_digits = masters.report.source_verified_digits;
        report.steps = masters.report.steps;
        report.rejected_steps = masters.report.rejected_steps;
        report.series_order = masters.report.expansion_order;
        report.working_bits = masters.report.working_bits;
        report.verified_digits = boundary.accuracy.verified_digits();
        report.largest_error = largest_error(&boundary);
        report.candidates = masters.report.candidates;
        history.extend(masters.report.rejections.iter().cloned());
        report.rejections = std::mem::take(history);
        let mut transported = Transported { boundary, report };
        self.write_back(target, &mut transported);
        Ok(transported)
    }

    /// Insert a transported vector into the bank when [`EngineOptions::write_back`] asks
    /// for it and no record of its cell and mass ratio is nearer than the separation.
    fn write_back(&self, target: &Target, transported: &mut Transported) {
        let Some(policy) = self.options.write_back else {
            return;
        };
        if transported.report.rung == Rung::Hit
            || transported.boundary.accuracy.verified_digits() < policy.min_verified_digits
        {
            return;
        }
        // Size of the record, estimated from its values' precision (values and errors).
        let bytes: usize = transported
            .boundary
            .coefficients
            .iter()
            .flatten()
            .map(|value| 2 * (value.re.prec() as usize / 8 + 16))
            .sum::<usize>()
            * 3
            / 2;
        if self.written_records.load(Ordering::Relaxed) >= policy.max_records
            || self.written_bytes.load(Ordering::Relaxed) + bytes > policy.max_bytes
        {
            transported.report.write_back_error = Some(format!(
                "write-back limit reached ({} records, {} bytes of at most {} and {})",
                self.written_records.load(Ordering::Relaxed),
                self.written_bytes.load(Ordering::Relaxed),
                policy.max_records,
                policy.max_bytes
            ));
            return;
        }
        // Separation from the stored records (all digits, same mass ratio).
        match self.candidates(target, 0, 1) {
            Ok((nearest, hit, _)) => {
                if hit.is_some()
                    || nearest
                        .first()
                        .is_some_and(|c| c.same_b && c.cost < policy.min_separation)
                {
                    return;
                }
            }
            Err(error) => {
                transported.report.write_back_error = Some(error.to_string());
                return;
            }
        }
        let system = self.system(target.family);
        let outcome = boundary_record(system, &transported.boundary).and_then(|mut record| {
            let evidence = match transported.report.rung {
                Rung::Checked => "verified by RustFlow's checked recomputation",
                _ => "estimated by RustFlow's canonical kernel (single pass)",
            };
            record.provenance = format!(
                "pp_hj {:?} transport, error {evidence}, from (s, t, b) = {} [{}]",
                transported.report.rung,
                approximate(&transported.report.source),
                short(&transported.report.source_provenance, 60)
            );
            self.bank.insert_record(&record)
        });
        match outcome {
            Ok(crate::cache::InsertOutcome::Kept) => {}
            Ok(_) => {
                transported.report.inserted = true;
                self.written_records.fetch_add(1, Ordering::Relaxed);
                self.written_bytes.fetch_add(bytes, Ordering::Relaxed);
                let info = self
                    .bank
                    .nearest_info(
                        target.family,
                        &target.point,
                        &crate::cache::Query {
                            limit: 1,
                            min_verified_digits: 0,
                            root_sheets: Some(target.sheets.clone()),
                            same_b: true,
                        },
                    )
                    .into_iter()
                    .map(|(_, info)| info)
                    .find(|info| info.point == target.point);
                match (info, self.index.write()) {
                    (Some(info), Ok(mut index)) => {
                        let slot = family_slot(target.family);
                        self.add_to_index(&mut index[slot], info, true);
                    }
                    _ => {
                        transported.report.write_back_error =
                            Some("inserted record could not be indexed".into());
                    }
                }
            }
            Err(error) => transported.report.write_back_error = Some(error.to_string()),
        }
    }

    /// Digits requested from the production rung for points with `tolerance`.
    pub fn production_digits(&self, tolerance: f64) -> u32 {
        let kernel = self.options.kernel;
        let wanted = (-tolerance.log10()).ceil().max(0.0) as u32 + self.options.kernel_margin;
        wanted
            .max(kernel.digits)
            .min(DOUBLE_DOUBLE_DIGITS.saturating_sub(kernel.guard_digits))
    }

    /// The vector for `target` at the production rung (digits from the tightest
    /// tolerance of the points that need it), falling back to the higher rungs when it
    /// fails, and finally, for a tolerance tighter than the base digits can serve, to
    /// the kernel at its base digits (the point then reports the larger estimate).
    fn obtain(&self, target: &Target, tolerance: f64, budget: &Budget) -> Result<Transported> {
        let mut history = Vec::new();
        let mut spent = StageTime::default();
        let mut failure = RungFailure::default();
        let kernel = KernelSettings {
            digits: self.production_digits(tolerance),
            ..self.options.kernel
        };
        let first = match self.kernel_transport(
            target,
            Rung::Kernel,
            &kernel,
            kernel.digits,
            budget,
            &mut history,
            &mut spent,
            &mut failure,
        ) {
            Ok(result) => return Ok(result),
            Err(error) => error,
        };
        let mut outcome = Err(first);
        if !failure.expired && !failure.no_candidates {
            outcome = self.escalate(
                target,
                kernel.digits + 2,
                failure,
                budget,
                &mut history,
                &mut spent,
            );
        } else if failure.no_candidates {
            // The higher rungs need sources with more digits within the same reach: there
            // are none.
            history.push(
                "KernelEscalated and Checked skipped: no source within reach at the \
                 production digits"
                    .into(),
            );
        }
        if outcome.is_err()
            && kernel.digits > self.options.kernel.digits
            && (failure.accuracy || failure.no_candidates)
            && !budget.expired()
        {
            // The tolerance asks for more digits than the sources and the kernel can
            // give: return what the base rung gives, with its honest estimate.
            let base = self.options.kernel;
            let mut retry = RungFailure::default();
            outcome = self.kernel_transport(
                target,
                Rung::Kernel,
                &base,
                base.digits,
                budget,
                &mut history,
                &mut spent,
                &mut retry,
            );
        }
        match outcome {
            Ok(mut result) => {
                result.report.discarded = result.report.discarded.plus(spent);
                Ok(result)
            }
            Err(error) => Err(error_with_history(error, &history)),
        }
    }

    /// The vector for `target` at a rung above the production one, with `digits` digits
    /// requested: the kernel at those digits (double-double while they fit, MPFR
    /// beyond), then the checked transport when it can do better
    /// ([`EwEngine::checked_can_help`]). `failure` is the failure of the rung below.
    fn escalate(
        &self,
        target: &Target,
        digits: u32,
        below: RungFailure,
        budget: &Budget,
        history: &mut Vec<String>,
        spent: &mut StageTime,
    ) -> Result<Transported> {
        let digits = digits
            .min(self.options.escalation.digits)
            .max(self.options.kernel.digits);
        let guard = self.options.kernel.guard_digits;
        let settings = if digits + guard <= DOUBLE_DOUBLE_DIGITS {
            KernelSettings {
                digits,
                guard_digits: guard,
                ..self.options.escalation
            }
        } else {
            KernelSettings {
                digits,
                ..self.options.escalation
            }
        };
        // Sources need one digit more than requested (their own floor is propagated).
        let mut failure = RungFailure::default();
        let error = match self.kernel_transport(
            target,
            Rung::KernelEscalated,
            &settings,
            digits + 1,
            budget,
            history,
            spent,
            &mut failure,
        ) {
            Ok(result) => return Ok(result),
            Err(error) => error,
        };
        // The checked rung reuses the bank: judge it by both kernel rungs' failures.
        let combined = RungFailure {
            no_candidates: below.no_candidates && failure.no_candidates,
            only_limits: below.only_limits && (failure.only_limits || failure.no_candidates),
            expired: below.expired || failure.expired,
            accuracy: below.accuracy || failure.accuracy,
        };
        let checked_digits = digits.max(16);
        match self.checked_can_help(target, checked_digits, &combined, budget) {
            Ok(()) => self.checked_transport(target, checked_digits, budget, history, spent),
            Err(reason) => {
                history.push(format!("Checked skipped: {reason}"));
                Err(error)
            }
        }
    }

    /// Transport each of the seven targets of `point` from each of its
    /// [`EngineOptions::candidates`] best sources (not only until the first success) at
    /// `kernel`, on the calling thread, to relate the selection metric to the kernel's
    /// actual cost. Nothing is stored.
    ///
    /// # Errors
    /// As [`EwEngine::evaluate`] for the targets.
    pub fn cost_study(&self, point: &EwPoint, kernel: KernelSettings) -> Result<Vec<CostSample>> {
        self.check_thread("EwEngine::cost_study")?;
        let flow = kernel.flow_options();
        let range = EpsilonRange::new(0, EPSILON_ORDERS as i32 - 1)?;
        let context = RunContext::default();
        let crossed = point.crossings();
        let mut samples = Vec::new();
        for (family, crossing) in NEEDED {
            let target = self.target(family, &crossed[crossing])?;
            let (candidates, _, _) =
                self.candidates(&target, kernel.digits, self.options.candidates)?;
            for candidate in candidates {
                let (source, _, _) = self.convert(&candidate.info)?;
                let watch = Stopwatch::start();
                let outcome = self.system(family).transport().transport_from(
                    &source,
                    &target.destination,
                    Some(&target.germ),
                    range,
                    &flow,
                    &context,
                );
                let seconds = watch.stop().cpu_seconds();
                let diagnostics = outcome.as_ref().ok().and_then(|r| r.diagnostics.clone());
                samples.push(CostSample {
                    family,
                    crossing,
                    cost: candidate.cost,
                    succeeded: outcome.is_ok(),
                    steps: diagnostics.as_ref().map_or(0, |d| d.steps),
                    series_order: diagnostics.as_ref().map_or(0, |d| d.series_order),
                    working_bits: diagnostics.as_ref().map_or(0, |d| d.working_bits),
                    seconds,
                });
            }
        }
        Ok(samples)
    }

    /// Run `task` over `items` on the worker pool (inside it: nested calls share the
    /// pool through rayon's work stealing), or on the calling thread without a pool.
    fn run<T: Sync, R: Send>(&self, items: &[T], task: impl Fn(&T) -> R + Sync + Send) -> Vec<R> {
        match &self.pool {
            Some(pool) => pool.install(|| items.par_iter().with_max_len(1).map(&task).collect()),
            None => items.iter().map(task).collect(),
        }
    }

    /// The form factors at many points, one result per point, each meeting its
    /// tolerance when the escalation ladder allows.
    ///
    /// Points are independent tasks of the worker pool, and the seven vectors of a point
    /// are nested tasks, so one expensive point does not hold up the others (rayon's
    /// work stealing) and a single point still uses up to seven threads. Only the points
    /// in flight hold transported vectors (about 50 kB each).
    ///
    /// # Errors
    /// Per point: [`Error::InvalidInput`] for a tolerance that is not positive,
    /// [`Error::Kinematics`] for a point on a singular surface or outside
    /// [`EngineOptions::supported_region`], [`Error::Cache`] when no stored boundary can
    /// serve one of its vectors at any rung within the point's budget. The outer result
    /// fails when the number of tolerances differs from the number of points, and with
    /// [`Error::Unsupported`] when Symbolica is not licensed and the calling thread may not
    /// use it ([`EwEngine::owner_thread`], [`crate::symbolic_guard`]).
    pub fn evaluate(
        &self,
        points: &[EwPoint],
        tolerances: &[f64],
    ) -> Result<Vec<Result<EwEstimate>>> {
        if tolerances.len() != points.len() {
            return Err(Error::InvalidInput(format!(
                "{} tolerances for {} points",
                tolerances.len(),
                points.len()
            )));
        }
        self.check_thread("EwEngine::evaluate")?;
        let jobs: Vec<usize> = (0..points.len()).collect();
        let results = self.run(&jobs, |&p| {
            self.evaluate_point(&points[p], tolerances[p], Mode::Production)
        });
        super::timing::release_free_memory();
        Ok(results)
    }

    /// The form factors with every vector transported at the given kernel settings
    /// (double-double when `digits + guard_digits <= 27`, MPFR beyond; sources need
    /// `kernel.digits` verified digits) and one projection in `arithmetic`, without
    /// escalation; for reference evaluations and calibration. The estimates' tolerance
    /// is infinite.
    ///
    /// No time budget and no [`EngineOptions::supported_region`] apply, and snapped
    /// points carry no [`EwEstimate::displacement`].
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for invalid settings, [`Error::Unsupported`] on the wrong
    /// thread as for [`EwEngine::evaluate`]; per point as [`EwEngine::evaluate`], without
    /// the higher rungs.
    pub fn evaluate_fixed(
        &self,
        points: &[EwPoint],
        kernel: KernelSettings,
        arithmetic: Arithmetic,
    ) -> Result<Vec<Result<EwEstimate>>> {
        kernel.flow_options().validate()?;
        self.check_thread("EwEngine::evaluate_fixed")?;
        let jobs: Vec<usize> = (0..points.len()).collect();
        let results = self.run(&jobs, |&p| {
            self.evaluate_point(&points[p], f64::INFINITY, Mode::Fixed(kernel, arithmetic))
        });
        super::timing::release_free_memory();
        Ok(results)
    }

    fn evaluate_point(&self, point: &EwPoint, tolerance: f64, mode: Mode) -> Result<EwEstimate> {
        if !(tolerance > 0.0) {
            return Err(Error::InvalidInput(format!(
                "the tolerance must be positive, got {tolerance}"
            )));
        }
        let Mode::Production = mode else {
            return self.evaluate_at(point, tolerance, mode, &Budget::default());
        };
        if let Some(region) = &self.options.supported_region {
            region.check(point)?;
        }
        let budget = self.budget();
        let Some(described) = point.described() else {
            return self.evaluate_at(point, tolerance, mode, &budget);
        };
        // The point evaluated differs from the one the input describes (snapped mass
        // ratio, or an s + t + u inconsistency absorbed into s).
        let cost = self.displacement_cost(point, &described);
        let bound = DISPLACEMENT_SENSITIVITY * cost;
        if snapped_on_purpose(point, &described) {
            // The snapped point is the target: the estimate refers to it, and the shift
            // to the requested masses is reported as information (the bound only, so
            // that snapping costs nothing extra).
            let mut estimate = self.evaluate_at(point, tolerance, mode, &budget)?;
            estimate.displacement = Displacement {
                cost,
                relative: if bound.is_finite() { bound } else { 1.0 },
                evaluated: false,
                counted: false,
            };
            estimate.met = estimate.relative_error() <= tolerance;
            return Ok(estimate);
        }
        if bound <= DISPLACEMENT_BOUND_SHARE * tolerance {
            let mut estimate = self.evaluate_at(point, tolerance - bound, mode, &budget)?;
            estimate.tolerance = tolerance;
            estimate.displacement = Displacement {
                cost,
                relative: bound,
                evaluated: false,
                counted: true,
            };
            estimate.met = estimate.relative_error() <= tolerance;
            return Ok(estimate);
        }
        // The requested (snapped) point first, so that it is returned within the budget;
        // the described point gets what remains of it.
        let mut estimate = self.evaluate_at(point, tolerance, mode, &budget)?;
        let reference = described
            .check_physical_region()
            .and_then(|()| self.evaluate_at(&described, tolerance, mode, &budget));
        estimate.displacement = match reference {
            Ok(reference) => {
                estimate.discarded = estimate.discarded.plus(reference.spent());
                Displacement {
                    cost,
                    relative: gram_relative_difference(
                        &estimate.projection.values,
                        &reference.projection.values,
                        described.point(),
                    ) + reference.relative_error(),
                    evaluated: true,
                    counted: true,
                }
            }
            Err(error) => {
                // Without the described point the bound stands in, or, when the two
                // points lie in different cells, the whole amplitude.
                let relative = if bound.is_finite() { bound } else { 1.0 };
                estimate.escalations.push(format!(
                    "the described point could not be evaluated ({}): displacement bounded by \
                     {relative:.2e}",
                    short(&error.to_string(), 200)
                ));
                Displacement {
                    cost,
                    relative,
                    evaluated: false,
                    counted: true,
                }
            }
        };
        estimate.met = estimate.relative_error() <= tolerance;
        Ok(estimate)
    }

    /// Largest [`transport_cost`] between the crossed targets of `point` and of
    /// `described`; infinite when some target lies in another cell.
    fn displacement_cost(&self, point: &EwPoint, described: &EwPoint) -> f64 {
        let (a, b) = (point.crossings(), described.crossings());
        let mut cost = 0.0f64;
        for (family, crossing) in NEEDED {
            let set = self.singular(family);
            match (set.cell(&a[crossing]), set.cell(&b[crossing])) {
                (Ok(x), Ok(y)) if x == y => {
                    cost = cost.max(transport_cost(
                        &set.log_coordinates(&a[crossing]),
                        &set.log_coordinates(&b[crossing]),
                    ));
                }
                _ => return f64::INFINITY,
            }
        }
        cost
    }

    /// The vectors and the projection of `point`, escalated to `tolerance` in
    /// production mode, within `budget`.
    fn evaluate_at(
        &self,
        point: &EwPoint,
        tolerance: f64,
        mode: Mode,
        budget: &Budget,
    ) -> Result<EwEstimate> {
        let crossed = point.crossings();
        let targets = NEEDED
            .iter()
            .map(|&(family, crossing)| self.target(family, &crossed[crossing]))
            .collect::<Result<Vec<Target>>>()?;
        // Non-planar vectors first: they are the longer tasks.
        let order = [4usize, 5, 6, 0, 1, 2, 3];
        let computed = self.run(&order, |&slot| {
            let target = &targets[slot];
            match mode {
                Mode::Production => self.obtain(target, tolerance.min(1.0), budget),
                Mode::Fixed(kernel, _) => {
                    let mut history = Vec::new();
                    let mut spent = StageTime::default();
                    let mut failure = RungFailure::default();
                    self.kernel_transport(
                        target,
                        Rung::Kernel,
                        &kernel,
                        kernel.digits,
                        budget,
                        &mut history,
                        &mut spent,
                        &mut failure,
                    )
                }
            }
        });
        let mut slots: Vec<Option<Transported>> = (0..SLOTS).map(|_| None).collect();
        for (&slot, result) in order.iter().zip(computed) {
            slots[slot] = Some(result?);
        }
        let slots: Vec<Transported> = slots
            .into_iter()
            .map(|s| s.expect("every slot ran"))
            .collect();
        let targets: Vec<&Target> = targets.iter().collect();
        match mode {
            Mode::Production => self.finish(point, tolerance, &targets, slots, budget),
            Mode::Fixed(_, arithmetic) => {
                let watch = Stopwatch::start();
                let projected = self.project(point, &slots, arithmetic)?;
                Ok(self.estimate(
                    point,
                    f64::INFINITY,
                    slots,
                    projected,
                    Vec::new(),
                    watch.stop(),
                    1,
                    StageTime::default(),
                ))
            }
        }
    }

    fn project(
        &self,
        point: &EwPoint,
        slots: &[Transported],
        arithmetic: Arithmetic,
    ) -> Result<Projected> {
        let masters: [MasterValues<'_>; SLOTS] = std::array::from_fn(|slot| MasterValues {
            coefficients: &slots[slot].boundary.coefficients,
            errors: slots[slot].boundary.accuracy.comparison_errors(),
        });
        self.projection
            .evaluate(point.point(), point.mv2(), &masters, arithmetic)
    }

    /// Project and escalate until the tolerance is met, the ladder ends or the point's
    /// budget runs out.
    fn finish(
        &self,
        point: &EwPoint,
        tolerance: f64,
        targets: &[&Target],
        mut slots: Vec<Transported>,
        budget: &Budget,
    ) -> Result<EwEstimate> {
        let mut escalations = Vec::new();
        let mut arithmetic = Arithmetic::Double;
        let mut projection_time = StageTime::default();
        let mut projections = 0usize;
        let mut exhausted = [false; SLOTS];
        let mut discarded = StageTime::default();
        let projected = loop {
            let watch = Stopwatch::start();
            let projected = self.project(point, &slots, arithmetic)?;
            projection_time = projection_time.plus(watch.stop());
            projections += 1;
            if projected.relative_error <= tolerance {
                break projected;
            }
            if projected.rounding_relative_error > tolerance / 2.0 || projected.ill_conditioned {
                let bits = match arithmetic {
                    Arithmetic::Double => Some(self.options.projection_bits),
                    Arithmetic::Multiple(bits) if bits < 4 * self.options.projection_bits => {
                        Some(2 * bits)
                    }
                    Arithmetic::Multiple(_) => None,
                };
                if let Some(bits) = bits {
                    escalations.push(format!(
                        "projection rounding {:.2e} (relative): MPFR projection at {bits} bits",
                        projected.rounding_relative_error
                    ));
                    arithmetic = Arithmetic::Multiple(bits);
                    continue;
                }
            }
            if projected.master_relative_error <= tolerance / 2.0 {
                break projected;
            }
            if budget.expired() {
                escalations.push(format!(
                    "escalation budget of {:?} exhausted",
                    self.options.escalation_budget
                ));
                break projected;
            }
            // Escalate the vector with the largest contribution that can still escalate.
            let candidate = (0..SLOTS)
                .filter(|&slot| !exhausted[slot] && slots[slot].report.rung != Rung::Checked)
                .max_by(|&a, &b| {
                    projected.slot_relative_errors[a].total_cmp(&projected.slot_relative_errors[b])
                });
            let Some(slot) = candidate else {
                break projected;
            };
            let current = &slots[slot].report;
            let factor = projected.slot_relative_errors[slot] / (tolerance / (2.0 * SLOTS as f64));
            let digits = (current.verified_digits + factor.max(1.0).log10().ceil() as u32 + 1)
                .clamp(
                    self.options.kernel.digits + 1,
                    self.options.escalation.digits,
                );
            let mut history = Vec::new();
            let mut spent = StageTime::default();
            let outcome = match current.rung {
                Rung::Hit | Rung::Kernel => self.escalate(
                    targets[slot],
                    digits,
                    RungFailure::default(),
                    budget,
                    &mut history,
                    &mut spent,
                ),
                Rung::KernelEscalated => {
                    let checked_digits = digits.max(16);
                    match self.checked_can_help(
                        targets[slot],
                        checked_digits,
                        &RungFailure::default(),
                        budget,
                    ) {
                        Ok(()) => self.checked_transport(
                            targets[slot],
                            checked_digits,
                            budget,
                            &mut history,
                            &mut spent,
                        ),
                        Err(reason) => Err(Error::Cache(format!("Checked skipped: {reason}"))),
                    }
                }
                _ => Err(Error::Cache("no further rung".into())),
            };
            discarded = discarded.plus(spent);
            match outcome {
                Ok(better) => {
                    escalations.push(format!(
                        "vector {slot} ({:?}): relative contribution {:.2e}, {:?} at {} digits -> {:?} with {} digits",
                        targets[slot].family,
                        projected.slot_relative_errors[slot],
                        current.rung,
                        current.verified_digits,
                        better.report.rung,
                        better.report.verified_digits
                    ));
                    // Keep the more accurate of the two; the other one's work is
                    // discarded.
                    if better.report.largest_error < slots[slot].report.largest_error {
                        discarded = discarded.plus(slots[slot].report.spent());
                        slots[slot] = better;
                    } else {
                        discarded = discarded.plus(better.report.spent());
                        exhausted[slot] = true;
                    }
                }
                Err(error) => {
                    escalations.push(format!(
                        "vector {slot}: escalation failed: {}",
                        short(&error.to_string(), 300)
                    ));
                    exhausted[slot] = true;
                }
            }
        };
        Ok(self.estimate(
            point,
            tolerance,
            slots,
            projected,
            escalations,
            projection_time,
            projections,
            discarded,
        ))
    }

    #[allow(clippy::too_many_arguments)]
    fn estimate(
        &self,
        point: &EwPoint,
        tolerance: f64,
        slots: Vec<Transported>,
        projected: Projected,
        escalations: Vec<String>,
        projection_time: StageTime,
        projections: usize,
        discarded: StageTime,
    ) -> EwEstimate {
        let rung = slots
            .iter()
            .map(|s| s.report.rung)
            .max()
            .unwrap_or(Rung::Hit);
        let form_factors = FormFactors {
            values: std::array::from_fn(|i| {
                symbolica::domains::float::Complex::new(
                    projected.values[i].re.to_f64(),
                    projected.values[i].im.to_f64(),
                )
            }),
        };
        EwEstimate {
            point: point.clone(),
            form_factors,
            met: projected.relative_error <= tolerance,
            tolerance,
            rung,
            transports: slots.into_iter().map(|s| s.report).collect(),
            escalations,
            projection_time,
            projections,
            projection: projected,
            discarded,
            displacement: Displacement::default(),
        }
    }
}

fn error_with_history(error: Error, history: &[String]) -> Error {
    match error {
        Error::Cache(message) => {
            let joined = history.join("; ");
            if joined.is_empty() {
                Error::Cache(message)
            } else if message.contains("budget") && !joined.contains("budget") {
                Error::Cache(format!("{message}; {joined}"))
            } else {
                Error::Cache(joined)
            }
        }
        other => other,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The windowed search returns exactly the candidates of an exhaustive scan.
    #[test]
    fn windowed_search_equals_exhaustive_search() {
        let bank = PointBank::new();
        bank.load_dir(crate::cache::default_bank_dir()).unwrap();
        let engine = EwEngine::new(
            Arc::new(bank),
            EngineOptions {
                candidates: 4,
                ..EngineOptions::default()
            },
        )
        .unwrap();
        let mh2 = 125.09f64 * 125.09;
        let mut compared = 0;
        for (s, t) in [
            (1.0e6, -3.0e5),
            (2.0e4, -1.0e2),
            (1.6e7, -5.0e3),
            (4.0e5, -3.8e5),
            (1.57e4, -10.0),
        ] {
            for mv in [80.385f64, 91.1876, 85.0] {
                let point =
                    EwPoint::from_invariants(s, t, mh2 - s - t, mh2, mv * mv, 1e-6).unwrap();
                for (family, crossing) in NEEDED {
                    let target = engine.target(family, &point.crossings()[crossing]).unwrap();
                    for digits in [12, 26] {
                        let (found, _, _) = engine.candidates(&target, digits, 4).unwrap();
                        // Exhaustive: every admissible entry, same mass ratio first.
                        let index = engine.index.read().unwrap();
                        let family_index = &index[family_slot(family)];
                        let group = &family_index.groups[&target.cell];
                        let stride = family_index.stride;
                        let mut same = Vec::new();
                        let mut other = Vec::new();
                        for (id, info) in group.infos.iter().enumerate() {
                            if engine.effective_digits(info) < digits
                                || info.root_sheets != target.sheets
                            {
                                continue;
                            }
                            let cost =
                                transport_cost(&target.z, &group.z[id * stride..(id + 1) * stride]);
                            if cost > engine.options.max_cost
                                || (cost == 0.0 && info.point == target.point)
                            {
                                continue;
                            }
                            if (info.point[2].to_f64() - target.point[2].to_f64()).abs()
                                <= engine.options.mass_ratio_tolerance
                            {
                                same.push((cost, id));
                            } else {
                                other.push((cost, id));
                            }
                        }
                        same.sort_by(|a, b| a.0.total_cmp(&b.0));
                        other.sort_by(|a, b| a.0.total_cmp(&b.0));
                        same.truncate(4);
                        other.truncate(4);
                        let expected: Vec<f64> =
                            same.iter().chain(&other).map(|(cost, _)| *cost).collect();
                        let obtained: Vec<f64> = found.iter().map(|c| c.cost).collect();
                        assert_eq!(obtained, expected, "{family:?} {crossing} {s} {t} {mv}");
                        compared += 1;
                    }
                }
            }
        }
        assert_eq!(compared, 5 * 3 * 7 * 2);
    }
}
