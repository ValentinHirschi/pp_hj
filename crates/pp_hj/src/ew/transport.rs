//! Transport of stored boundary values to a phase-space point with RustFlow and
//! projection onto the four electroweak form factors.
//!
//! # What is computed
//!
//! For one vector boson of mass `mV` and one physical point of `g g -> H g` the form
//! factors are linear combinations of the canonical masters of the planar family at the
//! four crossings `(s, u, b)`, `(s, t, b)`, `(u, t, b)`, `(t, s, b)` of the dimensionless
//! point `(s, t) / mV^2`, `b = mH^2 / mV^2`, and of the non-planar family at the last
//! three. [`EwEvaluator`] obtains each of these seven vectors by asking a
//! [`BoundarySource`] for stored values near the crossed point, transporting the nearest
//! usable one with RustFlow (and falling back to the next when RustFlow rejects a path),
//! and hands the seven results to RustFlow's projector. The result is in the
//! normalisation of the old `expew.wls`, i.e. it includes `-1/(4 pi)^4` and `mV^-4`
//! (see [`crate::types`]). Verified destinations are written back to the source, so a
//! repeated point is a pure look-up.
//!
//! All numerical transport is RustFlow's: this module only selects sources, converts
//! between [`BoundaryRecord`] and RustFlow's `CachedBoundary`, and runs independent
//! transports on a rayon pool, each with a private RustFlow cache.
//!
//! # Which stored boundaries are used
//!
//! A stored boundary can serve a target only if it lies in the same [`Chamber`] (for the
//! non-planar family this includes the side of `4 - b + s = 0`) and carries
//! [`EwOptions::source_margin_digits`] more verified digits than requested. Candidates
//! are tried nearest first; a candidate is given up when RustFlow rejects its path or
//! cannot reach the accuracy, and after [`EwOptions::max_candidates`] failures, or when no
//! candidate exists, the evaluation ends with [`Error::Cache`]. The cost of a transport
//! grows steeply with the distance from its source (RustFlow takes steps of a fraction
//! of the distance to the nearest singularity of the pulled-back system), so the sixteen
//! shipped seeds serve the neighbourhood of `sqrt(s) = 1 TeV` at central scattering
//! angles; a dense bank is needed for phase-space integration.
//!
//! # Checked and single-pass transports
//!
//! [`Verification::Checked`] (the default) is RustFlow's checked transport: every result
//! is recomputed at twenty more digits and thirty-two more series orders, and carries
//! RustFlow's error estimate. [`Verification::SinglePass`] keeps the first continuation
//! only, through RustFlow's public path, compile and transport interfaces; it costs
//! between one third (many steps) and two thirds (one step) of the checked transport
//! and its errors are nominal. `examples/ew_bench.rs` measures both.
//!
//! # Exact input from `f64` kinematics
//!
//! RustFlow needs exact rational coordinates. [`EwPoint::from_f64`] forms the three
//! dimensionless ratios from the exact binary values of the `f64` arguments and then,
//! depending on [`Rationalization`], keeps them ([`Rationalization::Dyadic`]) or replaces
//! each by the simplest rational within a relative tolerance
//! ([`Rationalization::Simplest`], the analogue of the old code's `Rationalize[.., 10^-16]`
//! on the same ratios). The choice does not change a result beyond the rounding of the
//! `f64` input itself; its effect on the run time is reported by `examples/ew_bench.rs`.
//!
//! # Mass-ratio policy
//!
//! The stored boundaries of the old grid and of the shipped seeds sit at
//! `mH^2 / mW^2 = 13074/5399` and `mH^2 / mZ^2 = 14631/7775`. When the requested
//! `mH^2 / mV^2` is within [`KinematicsPolicy::mass_ratio_tolerance`] of one of these, the
//! exact rational is used for `b` (and therefore for `u = b - s - t`), while `s / mV^2`,
//! `t / mV^2` and the overall `mV^-4` keep the requested mass. This is what the old code
//! did with a tolerance of `1e-4`; the default here is `1e-6`. Any other mass ratio is
//! transported in `b` as well, from the nearest stored point.

use std::collections::{BTreeMap, HashMap};
use std::sync::Arc;
use std::time::{Duration, Instant};

use rayon::prelude::*;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::coefficient::Coefficient;
use symbolica::domains::float::{Complex, Float, RealLike};
use symbolica::domains::rational::Rational;
use symbolica_amflow::algebraic::RootSeed;
use symbolica_amflow::gg_hg::{HiggsJetFormFactors, HiggsJetIntegralSystem};
use symbolica_amflow::kinematics::KinematicPath;
use symbolica_amflow::transport_cache::{
    BoundaryAccuracy, CachedBoundary, CachedPoint, EpsilonRange, PointKind, RootGerm, RootSheet,
    RustFlowCache,
};
use symbolica_amflow::{FlowDiagnostics, FlowOptions, Precision, RunContext, StepSizeStrategy};

use super::germ::{Chamber, Sign, physical_root_sheets, plugin_kind, root_germ, root_sheets};
use super::seeds::{EPSILON_ORDERS, MemoryBoundarySource, load_seeds, transport_distance};
use super::{BoundaryRecord, BoundarySource, Family};
use crate::types::{FormFactors, Invariants};
use crate::{Error, Result};

/// Symbolica namespace of the two systems. RustFlow's boundary identities depend on it,
/// so it is fixed for the whole crate.
pub const NAMESPACE: &str = "pp_hj";

/// The families and crossings (zero-based index into [`crossings`]) that enter the form
/// factors, in the order of [`EwResult::transports`]: the planar family at all four
/// crossings, the non-planar family at crossings 2, 3 and 4.
pub const NEEDED: [(Family, usize); 7] = [
    (Family::Planar, 0),
    (Family::Planar, 1),
    (Family::Planar, 2),
    (Family::Planar, 3),
    (Family::Nonplanar, 1),
    (Family::Nonplanar, 2),
    (Family::Nonplanar, 3),
];

/// The two mass ratios `mH^2 / mV^2` at which boundary values are stored.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum MassRatio {
    /// `mH^2 / mW^2 = 13074/5399`.
    W,
    /// `mH^2 / mZ^2 = 14631/7775`.
    Z,
}

impl MassRatio {
    /// Both ratios.
    pub const ALL: [MassRatio; 2] = [MassRatio::W, MassRatio::Z];

    /// The exact ratio.
    pub fn value(self) -> Rational {
        match self {
            MassRatio::W => Rational::from((13074, 5399)),
            MassRatio::Z => Rational::from((14631, 7775)),
        }
    }
}

/// How the dimensionless ratios built from `f64` input become exact rationals.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Rationalization {
    /// Keep the exact ratio of the binary values of the two `f64` numbers (numerator and
    /// denominator of up to 53 bits each).
    Dyadic,
    /// Replace the exact ratio by the simplest rational within this relative tolerance
    /// (continued-fraction rounding, the analogue of the old code's `Rationalize`).
    Simplest {
        /// Relative width of the admitted interval, `0 < tolerance < 1`.
        relative_tolerance: f64,
    },
}

/// Conversion of requested kinematics into the exact point that is evaluated.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KinematicsPolicy {
    /// Treatment of `f64` input.
    pub rationalization: Rationalization,
    /// A requested `mH^2 / mV^2` within this absolute distance of a [`MassRatio`] is
    /// replaced by it. Zero disables snapping.
    pub mass_ratio_tolerance: f64,
}

impl Default for KinematicsPolicy {
    fn default() -> Self {
        Self {
            rationalization: Rationalization::Simplest {
                relative_tolerance: 1e-16,
            },
            mass_ratio_tolerance: 1e-6,
        }
    }
}

/// One exact evaluation point of the electroweak form factors.
#[derive(Clone, Debug, PartialEq)]
pub struct EwPoint {
    /// `(s / mV^2, t / mV^2, b)` with `b` the mass ratio that is actually used.
    pub point: [Rational; 3],
    /// `mV^2` in GeV^2; enters only the overall factor `mV^-4`.
    pub mv2: Rational,
    /// The stored mass ratio `b` was snapped to, if any.
    pub snapped: Option<MassRatio>,
}

fn exact(name: &str, value: f64) -> Result<Rational> {
    Rational::try_from(value)
        .map_err(|_| Error::InvalidInput(format!("{name} = {value} is not a finite number")))
}

impl EwPoint {
    /// Build the point from `f64` invariants in GeV^2 (`s`, `t`, `mH^2`, `mV^2`).
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for non-finite input or non-positive masses,
    /// [`Error::Kinematics`] when the resulting point is outside the physical region
    /// `s > mH^2`, `t < 0`, `u < 0`.
    pub fn from_f64(s: f64, t: f64, mh2: f64, mv2: f64, policy: &KinematicsPolicy) -> Result<Self> {
        let mut point = Self::from_rationals(
            exact("s", s)?,
            exact("t", t)?,
            exact("mH^2", mh2)?,
            exact("mV^2", mv2)?,
            policy.mass_ratio_tolerance,
        )?;
        if let Rationalization::Simplest { relative_tolerance } = policy.rationalization {
            if !(relative_tolerance > 0.0 && relative_tolerance < 1.0) {
                return Err(Error::InvalidInput(
                    "the rationalisation tolerance must lie strictly between 0 and 1".into(),
                ));
            }
            let tolerance = exact("tolerance", relative_tolerance)?;
            let keep = if point.snapped.is_some() { 2 } else { 3 };
            for coordinate in point.point.iter_mut().take(keep) {
                *coordinate = coordinate.round(&tolerance);
            }
            point.check_physical()?;
        }
        Ok(point)
    }

    /// Build the point from exact invariants in GeV^2; only the mass-ratio snapping of
    /// the policy applies.
    ///
    /// # Errors
    /// As [`EwPoint::from_f64`].
    pub fn from_rationals(
        s: Rational,
        t: Rational,
        mh2: Rational,
        mv2: Rational,
        mass_ratio_tolerance: f64,
    ) -> Result<Self> {
        if mh2.is_zero() || mh2.is_negative() || mv2.is_zero() || mv2.is_negative() {
            return Err(Error::InvalidInput(
                "the squared Higgs and vector-boson masses must be positive".into(),
            ));
        }
        if !(mass_ratio_tolerance >= 0.0) {
            return Err(Error::InvalidInput(
                "the mass-ratio tolerance must be non-negative".into(),
            ));
        }
        let tolerance = exact("mass-ratio tolerance", mass_ratio_tolerance)?;
        let mut b = &mh2 / &mv2;
        let snapped = MassRatio::ALL
            .into_iter()
            .find(|ratio| (&b - &ratio.value()).abs() <= tolerance && !tolerance.is_zero());
        if let Some(ratio) = snapped {
            b = ratio.value();
        }
        let point = Self {
            point: [&s / &mv2, &t / &mv2, b],
            mv2,
            snapped,
        };
        point.check_physical()?;
        Ok(point)
    }

    fn check_physical(&self) -> Result<()> {
        let [s, t, b] = &self.point;
        let u = &(b - s) - t;
        if s > b && t.is_negative() && u.is_negative() {
            Ok(())
        } else {
            Err(Error::Kinematics(format!(
                "(s, t, mH^2) / mV^2 = {} is outside the physical region s > mH^2, t < 0, u < 0",
                approximate(&self.point)
            )))
        }
    }

    /// The four crossed points of the canonical systems, see [`crossings`].
    pub fn crossings(&self) -> [[Rational; 3]; 4] {
        crossings(&self.point)
    }

    /// `mH^2 / mV^2` as used (after snapping).
    pub fn mass_ratio(&self) -> &Rational {
        &self.point[2]
    }
}

/// The crossings of `point = (s, t, b)` at which masters are needed, in RustFlow's
/// order: `(s, u, b)`, `(s, t, b)`, `(u, t, b)`, `(t, s, b)` with `u = b - s - t`.
pub fn crossings(point: &[Rational; 3]) -> [[Rational; 3]; 4] {
    let [s, t, b] = point;
    let u = &(b - s) - t;
    [
        [s.clone(), u.clone(), b.clone()],
        [s.clone(), t.clone(), b.clone()],
        [u, t.clone(), b.clone()],
        [t.clone(), s.clone(), b.clone()],
    ]
}

fn approximate(point: &[Rational; 3]) -> String {
    format!(
        "({:.6}, {:.6}, {:.6})",
        point[0].to_f64(),
        point[1].to_f64(),
        point[2].to_f64()
    )
}

/// How a transported vector of masters is validated.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verification {
    /// RustFlow's checked transport: the continuation is repeated at a higher working
    /// precision and series order, the two results must agree to the requested digits,
    /// and the error estimate of every coefficient is the measured difference plus the
    /// propagated error of the stored boundary. Results are written back to the source.
    Checked,
    /// One RustFlow continuation at the first working precision and series order. Every
    /// step still passes RustFlow's local acceptance checks (series tail, defect of the
    /// differential equation, conditioning, root sheets), but the result is not
    /// recomputed: the reported errors are the *nominal* `10^-digits * max(1, |value|)`,
    /// an assumption backed by the local tolerance of `10^-(digits + 8)` or tighter, not
    /// a measurement. Results are never written back to the source, so only checked
    /// values are ever used as starting points.
    SinglePass,
}

/// Options of [`EwEvaluator`].
#[derive(Clone, Debug)]
pub struct EwOptions {
    /// Requested decimal digits of the transported masters, in RustFlow's mixed scale
    /// (`error <= 10^-digits * max(1, |value|)`). Stored boundaries with fewer verified
    /// digits are not used.
    pub digits: u32,
    /// Guard digits of RustFlow's first working precision (`digits + guard_digits`).
    pub guard_digits: u32,
    /// Order of the local series expansions of RustFlow's first attempt.
    pub series_order: usize,
    /// Upper bound on RustFlow's precision and order refinements of one transport.
    pub max_precision_attempts: usize,
    /// Upper bound on the step proposals of one RustFlow continuation; a path that
    /// needs more is given up and the next stored boundary is tried.
    pub max_steps: usize,
    /// RustFlow's step proposal policy.
    pub step_size_strategy: StepSizeStrategy,
    /// Validation of transported results.
    pub verification: Verification,
    /// Verified digits a stored boundary must have beyond `digits` to be used as the
    /// start of a transport. RustFlow propagates the error of the starting values and
    /// rejects the result, after the full transport, when it exceeds the requested
    /// accuracy; a boundary known only to the requested digits always ends that way.
    /// A stored boundary at exactly the requested point needs `digits` only.
    pub source_margin_digits: u32,
    /// Number of stored boundaries tried, nearest first, before a point is given up.
    pub max_candidates: usize,
    /// Worker threads for independent transports and projections. With one thread
    /// everything runs on the calling thread (required without a Symbolica licence).
    pub threads: usize,
    /// Decimal working digits of the projection onto the form factors.
    pub projection_digits: u32,
    /// Conversion of requested kinematics into the evaluated point.
    pub kinematics: KinematicsPolicy,
    /// Write every verified destination back to the boundary source
    /// ([`Verification::Checked`] only).
    pub insert_results: bool,
    /// Also write back the verified intermediate endpoints of multi-step transports.
    pub insert_checkpoints: bool,
}

impl Default for EwOptions {
    fn default() -> Self {
        Self {
            digits: 16,
            guard_digits: 20,
            series_order: 32,
            max_precision_attempts: 3,
            max_steps: 1000,
            step_size_strategy: StepSizeStrategy::Halving,
            verification: Verification::Checked,
            source_margin_digits: 3,
            max_candidates: 3,
            threads: 1,
            projection_digits: 60,
            kinematics: KinematicsPolicy::default(),
            insert_results: true,
            insert_checkpoints: false,
        }
    }
}

impl EwOptions {
    /// The RustFlow options of one transport.
    pub fn flow_options(&self) -> FlowOptions {
        FlowOptions {
            digits: self.digits,
            guard_digits: self.guard_digits,
            series_order: self.series_order,
            max_precision_attempts: self.max_precision_attempts,
            max_steps: self.max_steps,
            step_size_strategy: self.step_size_strategy,
            max_boundary_attempts: 1,
            workers: 1,
            ..FlowOptions::default()
        }
    }
}

/// Wall-clock and CPU time of one stage. The CPU time is that of the executing thread
/// and is available on Linux only.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct StageTime {
    /// Elapsed wall-clock time.
    pub wall: Duration,
    /// CPU time consumed by the thread, if the platform reports it.
    pub cpu: Option<Duration>,
}

impl StageTime {
    /// Sum of two stages.
    pub fn plus(self, other: StageTime) -> StageTime {
        StageTime {
            wall: self.wall + other.wall,
            cpu: match (self.cpu, other.cpu) {
                (Some(a), Some(b)) => Some(a + b),
                _ => None,
            },
        }
    }
}

struct Stopwatch {
    wall: Instant,
    cpu: Option<Duration>,
}

impl Stopwatch {
    fn start() -> Self {
        Self {
            wall: Instant::now(),
            cpu: thread_cpu_time(),
        }
    }

    fn stop(&self) -> StageTime {
        StageTime {
            wall: self.wall.elapsed(),
            cpu: match (self.cpu, thread_cpu_time()) {
                (Some(start), Some(end)) => end.checked_sub(start),
                _ => None,
            },
        }
    }
}

/// CPU time of the calling thread from `/proc/thread-self/schedstat` (nanoseconds on
/// CPU); `None` where that file does not exist.
fn thread_cpu_time() -> Option<Duration> {
    let text = std::fs::read_to_string("/proc/thread-self/schedstat").ok()?;
    let nanoseconds = text.split_whitespace().next()?.parse::<u64>().ok()?;
    Some(Duration::from_nanos(nanoseconds))
}

/// What happened in one of the seven transports of a form-factor evaluation.
#[derive(Clone, Debug)]
pub struct TransportReport {
    /// Family of the masters.
    pub family: Family,
    /// The crossed point `(s, t, b)` the masters were needed at.
    pub target: [Rational; 3],
    /// The stored point the accepted values came from (the target itself for a hit).
    pub source: [Rational; 3],
    /// `true` when the source already held the target and nothing was transported.
    pub cache_hit: bool,
    /// [`transport_distance`] between source and target.
    pub distance: f64,
    /// Accepted expansion steps of RustFlow's final profile (0 for a hit).
    pub steps: usize,
    /// Rejected step proposals of RustFlow's final profile.
    pub rejected_steps: usize,
    /// Working precision in bits of RustFlow's final profile.
    pub working_bits: u32,
    /// Series order of RustFlow's final profile.
    pub expansion_order: usize,
    /// Verified digits of the source boundary.
    pub source_verified_digits: u32,
    /// Digits of the result in RustFlow's mixed scale: verified by recomputation for
    /// [`Verification::Checked`], nominal for [`Verification::SinglePass`].
    pub verified_digits: u32,
    /// `false` when the digits and errors of the result are nominal.
    pub verified: bool,
    /// Usable stored boundaries that were available for this target.
    pub candidates: usize,
    /// Reasons why nearer candidates were given up, in the order they were tried.
    pub rejections: Vec<String>,
    /// Records written back to the boundary source.
    pub inserted: usize,
    /// Conversion of the accepted candidate into RustFlow's boundary type.
    pub convert: StageTime,
    /// RustFlow's transport from the accepted candidate (zero for a hit).
    pub transport: StageTime,
}

/// Canonical masters of one family at one point, with their history.
#[derive(Clone, Debug)]
pub struct Masters {
    /// Values, error estimates and provenance.
    pub record: Arc<BoundaryRecord>,
    /// How the values were obtained.
    pub report: TransportReport,
    boundary: CachedBoundary,
}

/// The four electroweak form factors of one boson at one point.
#[derive(Clone, Debug)]
pub struct EwResult {
    /// The exact point that was evaluated.
    pub point: EwPoint,
    /// `F1..F4` in the normalisation of the old `expew.wls`.
    pub form_factors: FormFactors<Float>,
    /// RustFlow's estimate of the absolute error of each form factor.
    pub absolute_errors: [Float; 4],
    /// RustFlow's conservative relative digits; `None` for an unresolved zero.
    pub verified_relative_digits: [Option<u32>; 4],
    /// The seven transports, in the order of [`NEEDED`].
    pub transports: Vec<TransportReport>,
    /// Time of the projection onto the form factors.
    pub projection: StageTime,
}

impl EwResult {
    /// The form factors rounded to `f64`.
    pub fn to_f64(&self) -> FormFactors<f64> {
        FormFactors {
            values: std::array::from_fn(|i| {
                let value = &self.form_factors.values[i];
                Complex::new(value.re.to_f64(), value.im.to_f64())
            }),
        }
    }

    /// Estimated relative error of each form factor (`absolute error / |value|`).
    pub fn relative_errors(&self) -> [f64; 4] {
        std::array::from_fn(|i| {
            let value = &self.form_factors.values[i];
            let norm = (value.re.to_f64().powi(2) + value.im.to_f64().powi(2)).sqrt();
            self.absolute_errors[i].to_f64() / norm
        })
    }

    /// `true` when all seven vectors of masters were found in the boundary source.
    pub fn is_cache_hit(&self) -> bool {
        self.transports.iter().all(|report| report.cache_hit)
    }
}

/// Time spent constructing an [`EwEvaluator`].
#[derive(Clone, Copy, Debug, Default)]
pub struct LoadTimings {
    /// Loading the planar canonical system.
    pub planar: StageTime,
    /// Loading the non-planar canonical system.
    pub nonplanar: StageTime,
    /// Loading RustFlow's form-factor projector (which loads both systems once more).
    pub projector: StageTime,
    /// Checking that the first non-planar crossing does not enter the form factors.
    pub self_check: StageTime,
}

/// Evaluator of the two-loop electroweak form factors.
///
/// Owns the two canonical systems, RustFlow's projector and the transport options, and
/// draws its starting values from a [`BoundarySource`].
pub struct EwEvaluator {
    systems: [HiggsJetIntegralSystem; 2],
    projector: HiggsJetFormFactors,
    source: Arc<dyn BoundarySource>,
    options: EwOptions,
    flow: FlowOptions,
    pool: Option<rayon::ThreadPool>,
    load: LoadTimings,
}

fn rational_of(atom: &Atom) -> Result<Rational> {
    let reduced = atom.together().cancel();
    if let AtomView::Num(number) = reduced.as_view()
        && let Coefficient::Complex(value) = number.get_coeff_view().to_owned()
        && value.im.is_zero()
    {
        return Ok(value.re);
    }
    Err(Error::InvalidInput(format!(
        "coordinate {atom} is not an exact real rational"
    )))
}

/// What is known about a target before anything is transported.
struct Plan {
    chamber: Chamber,
    sheets: Vec<bool>,
    candidates: Vec<Arc<BoundaryRecord>>,
}

/// RustFlow failures that concern one source or one path, after which the next stored
/// boundary is tried.
fn concerns_the_path(error: &symbolica_amflow::Error) -> bool {
    use symbolica_amflow::Error as Flow;
    matches!(
        error,
        Flow::Unsupported(_)
            | Flow::IncompleteReduction(_)
            | Flow::Accuracy(_)
            | Flow::InsufficientPrecision { .. }
            | Flow::Limit(_)
            | Flow::Numerical(_)
    )
}

/// A second owner of an error value (errors are not `Clone`; RustFlow and I/O errors
/// keep their message only).
fn duplicate(error: &Error) -> Error {
    match error {
        Error::InvalidInput(message) => Error::InvalidInput(message.clone()),
        Error::Kinematics(message) => Error::Kinematics(message.clone()),
        Error::Cache(message) => Error::Cache(message.clone()),
        Error::Accuracy(message) => Error::Accuracy(message.clone()),
        Error::Unsupported(message) => Error::Unsupported(message.clone()),
        Error::RustFlow(inner) => {
            Error::RustFlow(symbolica_amflow::Error::Numerical(inner.to_string()))
        }
        Error::Io(inner) => Error::Io(std::io::Error::new(inner.kind(), inner.to_string())),
    }
}

impl EwEvaluator {
    /// Load the two canonical systems and the projector and attach a boundary source.
    /// [`crate::data::install`] is called first.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for inconsistent options, [`Error::RustFlow`] when RustFlow
    /// cannot build a system, [`Error::Unsupported`] when the pinned RustFlow data give
    /// weight to the first non-planar crossing, which this evaluator does not compute.
    pub fn new(source: Arc<dyn BoundarySource>, options: EwOptions) -> Result<Self> {
        if options.max_candidates == 0 || options.threads == 0 || options.projection_digits == 0 {
            return Err(Error::InvalidInput(
                "max_candidates, threads and projection_digits must be positive".into(),
            ));
        }
        let flow = options.flow_options();
        flow.validate()?;
        crate::data::install();
        let mut load = LoadTimings::default();
        let watch = Stopwatch::start();
        let planar = HiggsJetIntegralSystem::load(plugin_kind(Family::Planar), NAMESPACE)?;
        load.planar = watch.stop();
        let watch = Stopwatch::start();
        let nonplanar = HiggsJetIntegralSystem::load(plugin_kind(Family::Nonplanar), NAMESPACE)?;
        load.nonplanar = watch.stop();
        let watch = Stopwatch::start();
        let projector = HiggsJetFormFactors::load(NAMESPACE)?;
        load.projector = watch.stop();
        let pool = if options.threads > 1 {
            Some(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(options.threads)
                    .thread_name(|index| format!("pp_hj-ew-{index}"))
                    .build()
                    .map_err(|e| Error::InvalidInput(format!("worker pool: {e}")))?,
            )
        } else {
            None
        };
        let mut evaluator = Self {
            systems: [planar, nonplanar],
            projector,
            source,
            options,
            flow,
            pool,
            load,
        };
        let watch = Stopwatch::start();
        evaluator.check_unused_crossing()?;
        evaluator.load.self_check = watch.stop();
        Ok(evaluator)
    }

    /// An evaluator on a fresh [`MemoryBoundarySource`] holding the shipped seeds.
    ///
    /// # Errors
    /// As [`EwEvaluator::new`] and [`load_seeds`].
    pub fn with_seeds(options: EwOptions) -> Result<Self> {
        let evaluator = Self::new(Arc::new(MemoryBoundarySource::new()), options)?;
        evaluator.insert_shipped_seeds()?;
        Ok(evaluator)
    }

    /// Verify the shipped seed bundle against the loaded systems and add its sixteen
    /// records to the boundary source. Returns the number of records.
    ///
    /// # Errors
    /// As [`load_seeds`] and [`BoundarySource::insert`].
    pub fn insert_shipped_seeds(&self) -> Result<usize> {
        let records = load_seeds(&self.systems[0], &self.systems[1])?;
        let count = records.len();
        for record in records {
            self.source.insert(record)?;
        }
        Ok(count)
    }

    /// The canonical system of `family`.
    pub fn system(&self, family: Family) -> &HiggsJetIntegralSystem {
        match family {
            Family::Planar => &self.systems[0],
            Family::Nonplanar => &self.systems[1],
        }
    }

    /// RustFlow's form-factor projector.
    pub fn projector(&self) -> &HiggsJetFormFactors {
        &self.projector
    }

    /// The boundary source.
    pub fn source(&self) -> &Arc<dyn BoundarySource> {
        &self.source
    }

    /// The options the evaluator was built with.
    pub fn options(&self) -> &EwOptions {
        &self.options
    }

    /// Time spent in [`EwEvaluator::new`].
    pub fn load_timings(&self) -> LoadTimings {
        self.load
    }

    fn coordinates(&self, family: Family, point: &[Rational; 3]) -> BTreeMap<Symbol, Atom> {
        self.system(family)
            .basis_map()
            .coordinates
            .iter()
            .zip(point)
            .map(|(&symbol, value)| (symbol, Atom::num(value.clone())))
            .collect()
    }

    /// Convert a stored record into RustFlow's boundary type, as supplied evidence.
    ///
    /// The verified digits are capped by what the stored precision can carry in
    /// RustFlow's convention.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for a malformed record, [`Error::RustFlow`] when RustFlow
    /// rejects the point or the claimed accuracy.
    pub fn to_cached_boundary(&self, record: &BoundaryRecord) -> Result<CachedBoundary> {
        super::seeds::validate_record(record)?;
        let system = self.system(record.family);
        let working_bits = record
            .coefficients
            .iter()
            .flatten()
            .map(|value| value.re.prec().min(value.im.prec()))
            .min()
            .ok_or_else(|| Error::InvalidInput("boundary record without coefficients".into()))?;
        let mut verified_digits = record.verified_digits;
        while verified_digits > 1 && Precision::decimal(verified_digits)?.bits > working_bits {
            verified_digits -= 1;
        }
        let boundary = CachedBoundary {
            identity: system.transport().identity().clone(),
            point: CachedPoint::Exact(self.coordinates(record.family, &record.point))
                .with_root_germ(root_germ(system, &record.root_sheets)?)?,
            kind: PointKind::Physical,
            range: EpsilonRange::new(0, EPSILON_ORDERS as i32 - 1)?,
            coefficients: record.coefficients.clone(),
            accuracy: BoundaryAccuracy::supplied(
                verified_digits,
                working_bits,
                record.errors.clone(),
                &record.provenance,
            )?,
        };
        boundary.validate()?;
        Ok(boundary)
    }

    /// Convert a RustFlow boundary of `family` into a storable record.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] when the boundary has no exact real coordinates, no root
    /// germ or not exactly the five epsilon orders 0..=4.
    pub fn to_record(&self, family: Family, boundary: &CachedBoundary) -> Result<BoundaryRecord> {
        let system = self.system(family);
        let coordinates = boundary.point.restart_coordinates()?;
        let mut point = Vec::with_capacity(3);
        for symbol in &system.basis_map().coordinates {
            let value = coordinates.get(symbol).ok_or_else(|| {
                Error::InvalidInput("boundary point lacks a coordinate of the system".into())
            })?;
            point.push(rational_of(value)?);
        }
        let point: [Rational; 3] = point
            .try_into()
            .map_err(|_| Error::InvalidInput("boundary point is not three-dimensional".into()))?;
        let germ = boundary
            .point
            .root_germ()
            .ok_or_else(|| Error::InvalidInput("boundary without a root germ".into()))?;
        if boundary.range.leading != 0 || boundary.coefficients.len() != EPSILON_ORDERS {
            return Err(Error::InvalidInput(
                "boundary does not hold the epsilon orders 0..=4".into(),
            ));
        }
        Ok(BoundaryRecord {
            family,
            point,
            root_sheets: root_sheets(system, germ)?,
            coefficients: boundary.coefficients.clone(),
            errors: boundary.accuracy.comparison_errors().to_vec(),
            verified_digits: boundary.accuracy.verified_digits(),
            provenance: boundary.accuracy.provenance().to_owned(),
        })
    }

    /// Classify `target` and select the stored boundaries that can serve it: same
    /// chamber (including the side of the non-planar branch surface) and enough verified
    /// digits, nearest first. Nothing is transported.
    fn plan(&self, family: Family, target: &[Rational; 3]) -> Result<Plan> {
        let chamber = Chamber::of(family, target)?;
        let sheets = physical_root_sheets(family, target)?;
        let total = self.source.len(family);
        let digits = self.options.digits;
        let source_digits = digits.saturating_add(self.options.source_margin_digits);
        let mut limit = self.options.max_candidates;
        let (candidates, offered) = loop {
            let offered = self.source.nearest(family, target, limit)?;
            let count = offered.len();
            let usable: Vec<_> = offered
                .into_iter()
                .filter(|record| {
                    let hit = record.point == *target && record.root_sheets == sheets;
                    let needed = if hit { digits } else { source_digits };
                    record.family == family
                        && record.verified_digits >= needed
                        && Chamber::of(family, &record.point).is_ok_and(|c| c == chamber)
                })
                .collect();
            if usable.len() >= self.options.max_candidates || count < limit || limit >= total {
                break (usable, count);
            }
            limit = limit.saturating_mul(4);
        };
        if candidates.is_empty() {
            let hint = if chamber.root6 == Some(Sign::Positive) {
                " The point lies on the side 4 - b + s > 0 of the non-planar branch surface \
                 (a crossed invariant |t| or |u| below (4 - b) mV^2), which the shipped seeds \
                 do not cover."
            } else {
                ""
            };
            return Err(Error::Cache(format!(
                "no stored boundary can reach (s, t, b) = {} of the {family:?} family: the source \
                 holds {total} record(s) of this family and offered {offered}, none of them in \
                 chamber {chamber} with at least {source_digits} verified digits.{hint}",
                approximate(target),
            )));
        }
        Ok(Plan {
            chamber,
            sheets,
            candidates,
        })
    }

    /// Check, without transporting anything, that the boundary source holds a usable
    /// starting point (same chamber, enough verified digits) for each of the seven
    /// vectors of masters `point` needs. A straight path can still be rejected by
    /// RustFlow later; this is the cheap necessary condition.
    ///
    /// # Errors
    /// [`Error::Kinematics`] or [`Error::Cache`] for the first target without one.
    pub fn reachable(&self, point: &EwPoint) -> Result<()> {
        let crossed = point.crossings();
        for (family, crossing) in NEEDED {
            self.plan(family, &crossed[crossing])?;
        }
        Ok(())
    }

    /// Canonical masters of `family` at `target = (s, t, b)` on the physical root
    /// sheets: a stored record when the source holds the point, otherwise the result of
    /// a RustFlow transport from the nearest usable stored boundary.
    ///
    /// # Errors
    /// [`Error::Kinematics`] when the target lies on a singular surface, [`Error::Cache`]
    /// when no stored boundary can reach it (none in its chamber, or every candidate
    /// path was rejected), [`Error::RustFlow`] for failures unrelated to the path.
    pub fn masters(&self, family: Family, target: &[Rational; 3]) -> Result<Masters> {
        let plan = self.plan(family, target)?;
        self.transport(family, target, &plan)
    }

    fn transport(&self, family: Family, target: &[Rational; 3], plan: &Plan) -> Result<Masters> {
        let system = self.system(family);
        let mut report = TransportReport {
            family,
            target: target.clone(),
            source: target.clone(),
            cache_hit: false,
            distance: 0.0,
            steps: 0,
            rejected_steps: 0,
            working_bits: 0,
            expansion_order: 0,
            source_verified_digits: 0,
            verified_digits: 0,
            verified: true,
            candidates: plan.candidates.len(),
            rejections: Vec::new(),
            inserted: 0,
            convert: StageTime::default(),
            transport: StageTime::default(),
        };
        if let Some(hit) = plan
            .candidates
            .iter()
            .find(|record| record.point == *target && record.root_sheets == plan.sheets)
        {
            let watch = Stopwatch::start();
            let boundary = self.to_cached_boundary(hit)?;
            report.convert = watch.stop();
            report.cache_hit = true;
            report.source_verified_digits = hit.verified_digits;
            report.verified_digits = boundary.accuracy.verified_digits();
            return Ok(Masters {
                record: hit.clone(),
                report,
                boundary,
            });
        }
        let destination = self.coordinates(family, target);
        let germ = root_germ(system, &plan.sheets)?;
        let context = RunContext::default();
        for candidate in plan.candidates.iter().take(self.options.max_candidates) {
            let label = approximate(&candidate.point);
            let watch = Stopwatch::start();
            let source = match self.to_cached_boundary(candidate) {
                Ok(source) => source,
                Err(error) => {
                    report
                        .rejections
                        .push(format!("source {label}: unusable record: {error}"));
                    continue;
                }
            };
            let convert = watch.stop();
            let watch = Stopwatch::start();
            let mut cache = RustFlowCache::default();
            let outcome = match self.options.verification {
                Verification::Checked => cache.insert(source).and_then(|()| {
                    let result = system.evaluate(
                        &mut cache,
                        &destination,
                        &germ,
                        EPSILON_ORDERS as i32 - 1,
                        &self.flow,
                        &context,
                    )?;
                    let diagnostics = result.transport.map(|solution| solution.diagnostics);
                    Ok((result.boundary, diagnostics))
                }),
                Verification::SinglePass => self
                    .single_pass(system, &source, &destination, &germ, &context)
                    .map(|(boundary, diagnostics)| (boundary, Some(diagnostics))),
            };
            let transport = watch.stop();
            let (boundary, diagnostics) = match outcome {
                Ok(result) => result,
                Err(error) if concerns_the_path(&error) => {
                    report.rejections.push(format!("source {label}: {error}"));
                    continue;
                }
                Err(error) => return Err(error.into()),
            };
            let record = Arc::new(self.to_record(family, &boundary)?);
            if let Some(diagnostics) = diagnostics {
                report.steps = diagnostics.steps;
                report.rejected_steps = diagnostics.rejected_steps;
                report.working_bits = diagnostics.working_bits;
                report.expansion_order = diagnostics.expansion_order;
            }
            let checked = self.options.verification == Verification::Checked;
            report.verified = checked;
            report.source = candidate.point.clone();
            report.distance = transport_distance(&candidate.point, target);
            report.source_verified_digits = candidate.verified_digits;
            report.verified_digits = record.verified_digits;
            report.convert = convert;
            report.transport = transport;
            if self.options.insert_results && checked {
                self.source.insert((*record).clone())?;
                report.inserted += 1;
                if self.options.insert_checkpoints {
                    // The private cache now holds the source, the destination and the
                    // verified intermediate endpoints of the accepted trajectory.
                    for entry in cache.entries() {
                        let checkpoint = self.to_record(family, entry)?;
                        if checkpoint.point != candidate.point && checkpoint.point != record.point {
                            self.source.insert(checkpoint)?;
                            report.inserted += 1;
                        }
                    }
                }
            }
            return Ok(Masters {
                record,
                report,
                boundary,
            });
        }
        Err(Error::Cache(format!(
            "no stored boundary could be transported to (s, t, b) = {} of the {family:?} family \
             (chamber {}); {} candidate(s) tried: {}",
            approximate(target),
            plan.chamber,
            report.rejections.len(),
            report.rejections.join("; ")
        )))
    }

    /// One RustFlow continuation along the straight segment from `source` to
    /// `destination` at the first working precision and series order of the options,
    /// through RustFlow's public path, compile and transport interfaces. The path is
    /// admitted by RustFlow's own domain and root-sheet guard, and the root sheets reached
    /// at the end are compared with the requested germ.
    fn single_pass(
        &self,
        system: &HiggsJetIntegralSystem,
        source: &CachedBoundary,
        destination: &BTreeMap<Symbol, Atom>,
        germ: &RootGerm,
        context: &RunContext,
    ) -> std::result::Result<(CachedBoundary, FlowDiagnostics), symbolica_amflow::Error> {
        use symbolica_amflow::Error as Flow;
        let identity = system.transport().identity();
        let digits = self.flow.digits;
        let precision = Precision::decimal(digits + self.flow.guard_digits)?;
        let target = CachedPoint::Exact(destination.clone()).with_root_germ(germ.clone())?;
        if !identity.conditions_admit_straight_path(&source.point, &target, precision, digits)? {
            return Err(Flow::Unsupported(
                "the straight path leaves the regular domain of the system or does not reach the \
                 requested root sheets"
                    .into(),
            ));
        }
        let path = KinematicPath::straight_line(
            symbolica::symbol!("pp_hj::ew_path_parameter"),
            &source.point.restart_coordinates()?,
            destination,
        )?;
        let range = EpsilonRange::new(0, EPSILON_ORDERS as i32 - 1)?;
        let compiled = system
            .canonical_system()
            .pullback(&path, EPSILON_ORDERS - 1)?
            .prepare_with_context(context)?
            .compile_with_context(precision, context)?;
        let (zero, one) = (precision.real(0), precision.real(1));
        if compiled.singularities().iter().any(|pole| {
            pole.re >= zero
                && pole.re <= one
                && precision.norm(&Complex::new(zero.clone(), pole.im.clone()))
                    <= precision.tolerance(digits + 8)
        }) {
            return Err(Flow::Unsupported(
                "the straight path meets a singularity of the system".into(),
            ));
        }
        let source_germ = source
            .point
            .root_germ()
            .ok_or_else(|| Flow::InvalidInput("stored boundary without a root germ".into()))?;
        let seeds: BTreeMap<Symbol, RootSeed> = source_germ
            .sheets
            .iter()
            .map(|(&symbol, sheet)| {
                (
                    symbol,
                    match sheet {
                        RootSheet::Principal => RootSeed::Principal,
                        RootSheet::Opposite => RootSeed::Opposite,
                    },
                )
            })
            .collect();
        let boundary = source.as_epsilon_boundary(&Atom::new(), range, precision)?;
        let result = compiled.transport(
            &boundary,
            &[precision.i(1)],
            &seeds,
            &self.flow,
            context,
            false,
        )?;
        // The sheets reached at the end, relative to the principal roots there.
        let principal: BTreeMap<Symbol, RootSeed> = seeds
            .keys()
            .map(|&symbol| (symbol, RootSeed::Principal))
            .collect();
        let reference = compiled.branch_state_at(&result.branches.point, &principal)?;
        for ((symbol, value), (_, positive)) in result.branches.roots.iter().zip(&reference.roots) {
            let scale = precision.norm(positive);
            let reached = if precision.norm(&precision.sub(value, positive)) * 4 < scale {
                RootSheet::Principal
            } else if precision.norm(&precision.add(value, positive)) * 4 < scale {
                RootSheet::Opposite
            } else {
                return Err(Flow::Accuracy("transported root sheet is ambiguous".into()));
            };
            if germ.sheets.get(symbol) != Some(&reached) {
                return Err(Flow::Unsupported(
                    "the straight path reaches a root sheet other than the physical one".into(),
                ));
            }
        }
        let nominal = digits.min(source.accuracy.verified_digits());
        let tolerance = precision.tolerance(nominal);
        let coefficients = result.solution.coefficients;
        let errors: Vec<Vec<Float>> = coefficients
            .iter()
            .map(|row| {
                row.iter()
                    .map(|value| {
                        let norm = precision.norm(value);
                        if norm > one {
                            tolerance.clone() * &norm
                        } else {
                            tolerance.clone()
                        }
                    })
                    .collect()
            })
            .collect();
        let boundary = CachedBoundary {
            identity: identity.clone(),
            point: target,
            kind: PointKind::Physical,
            range,
            coefficients,
            accuracy: BoundaryAccuracy::supplied(
                nominal,
                precision.bits,
                errors,
                &format!(
                    "single RustFlow continuation at {} decimal digits and series order {}, \
                     not recomputed: nominal accuracy; source: {}",
                    digits + self.flow.guard_digits,
                    self.flow.series_order,
                    source.accuracy.provenance()
                ),
            )?,
        };
        boundary.validate()?;
        Ok((boundary, result.solution.diagnostics))
    }

    /// A boundary at `point` with all masters equal to `value` and no error, used where
    /// RustFlow's projector demands a boundary whose values it never reads.
    fn constant_boundary(
        &self,
        family: Family,
        point: &[Rational; 3],
        value: i64,
        verified_digits: u32,
    ) -> Result<CachedBoundary> {
        let system = self.system(family);
        let precision = Precision::decimal(verified_digits)?;
        let n = family.dimension();
        let boundary = CachedBoundary {
            identity: system.transport().identity().clone(),
            point: CachedPoint::Exact(self.coordinates(family, point))
                .with_root_germ(root_germ(system, &physical_root_sheets(family, point)?)?)?,
            kind: PointKind::Physical,
            range: EpsilonRange::new(0, EPSILON_ORDERS as i32 - 1)?,
            coefficients: vec![vec![precision.i(value); n]; EPSILON_ORDERS],
            accuracy: BoundaryAccuracy::supplied(
                verified_digits,
                precision.bits,
                vec![vec![precision.real(0); n]; EPSILON_ORDERS],
                "placeholder without numerical content: the first crossing of NP_EW1 has zero \
                 weight in all four form factors",
            )?,
        };
        boundary.validate()?;
        Ok(boundary)
    }

    /// RustFlow's projector insists on four non-planar boundaries although the first
    /// crossing has no weight. Establish that fact for the loaded data through the
    /// projector itself: with all masters that are computed set to zero and the masters
    /// of the first non-planar crossing set to one, every form factor must vanish.
    fn check_unused_crossing(&self) -> Result<()> {
        let point = [
            Rational::from((7971503245i64, 51071474i64)),
            Rational::from((-2233407629i64, 25953770i64)),
            MassRatio::W.value(),
        ];
        let crossed = crossings(&point);
        let digits = 30;
        let planar = crossed
            .iter()
            .map(|c| self.constant_boundary(Family::Planar, c, 0, digits))
            .collect::<Result<Vec<_>>>()?;
        let nonplanar = crossed
            .iter()
            .enumerate()
            .map(|(index, c)| {
                self.constant_boundary(Family::Nonplanar, c, i64::from(index == 0), digits)
            })
            .collect::<Result<Vec<_>>>()?;
        let [s, t, b] = point.map(Atom::num);
        let result = self.projector.evaluate(
            &s,
            &t,
            &b,
            &Atom::num(1),
            &planar,
            &nonplanar,
            Precision::decimal(digits)?,
        )?;
        if result
            .values
            .iter()
            .any(|value| value.re.to_f64() != 0.0 || value.im.to_f64() != 0.0)
        {
            return Err(Error::Unsupported(
                "the form factors of the pinned RustFlow data depend on the first non-planar \
                 crossing, which this evaluator does not transport"
                    .into(),
            ));
        }
        Ok(())
    }

    fn project(
        &self,
        point: &EwPoint,
        masters: [&Masters; 7],
    ) -> Result<(FormFactors<Float>, [Float; 4], [Option<u32>; 4], StageTime)> {
        let watch = Stopwatch::start();
        let crossed = point.crossings();
        let placeholder_digits = masters
            .iter()
            .map(|m| m.boundary.accuracy.verified_digits())
            .max()
            .unwrap_or(self.options.digits);
        let planar: Vec<CachedBoundary> = masters[..4].iter().map(|m| m.boundary.clone()).collect();
        let mut nonplanar =
            vec![self.constant_boundary(Family::Nonplanar, &crossed[0], 0, placeholder_digits)?];
        nonplanar.extend(masters[4..].iter().map(|m| m.boundary.clone()));
        let [s, t, b] = &point.point;
        let result = self.projector.evaluate(
            &Atom::num(s * &point.mv2),
            &Atom::num(t * &point.mv2),
            &Atom::num(b * &point.mv2),
            &Atom::num(point.mv2.clone()),
            &planar,
            &nonplanar,
            Precision::decimal(self.options.projection_digits)?,
        )?;
        Ok((
            FormFactors {
                values: result.values,
            },
            result.absolute_errors,
            result.verified_relative_digits,
            watch.stop(),
        ))
    }

    fn run<T: Sync, R: Send>(&self, items: &[T], task: impl Fn(&T) -> R + Sync + Send) -> Vec<R> {
        match &self.pool {
            Some(pool) if items.len() > 1 => {
                pool.install(|| items.par_iter().with_max_len(1).map(&task).collect())
            }
            _ => items.iter().map(task).collect(),
        }
    }

    /// The form factors at one point. The seven transports run on the worker pool.
    ///
    /// # Errors
    /// As [`EwEvaluator::masters`]; [`Error::RustFlow`] when the projection fails.
    pub fn evaluate(&self, point: &EwPoint) -> Result<EwResult> {
        self.evaluate_batch(std::slice::from_ref(point))
            .pop()
            .expect("one result per point")
    }

    /// The form factors at one point given as `f64` invariants in GeV^2, converted with
    /// the kinematics policy of the options.
    ///
    /// # Errors
    /// As [`EwPoint::from_f64`] and [`EwEvaluator::evaluate`].
    pub fn evaluate_f64(&self, s: f64, t: f64, mh2: f64, mv2: f64) -> Result<EwResult> {
        self.evaluate(&EwPoint::from_f64(
            s,
            t,
            mh2,
            mv2,
            &self.options.kinematics,
        )?)
    }

    /// The form factors at many points. All transports of the batch are independent
    /// tasks on the worker pool (identical crossed points are transported once), each
    /// with its own RustFlow cache; the projections follow on the same pool. The result
    /// has one entry per input point, in order.
    pub fn evaluate_batch(&self, points: &[EwPoint]) -> Vec<Result<EwResult>> {
        let mut index: HashMap<(Family, [Rational; 3]), usize> = HashMap::new();
        let mut tasks: Vec<(Family, [Rational; 3])> = Vec::new();
        let mut wiring: Vec<[usize; 7]> = Vec::with_capacity(points.len());
        for point in points {
            let crossed = point.crossings();
            wiring.push(NEEDED.map(|(family, crossing)| {
                let key = (family, crossed[crossing].clone());
                *index.entry(key.clone()).or_insert_with(|| {
                    tasks.push(key);
                    tasks.len() - 1
                })
            }));
        }
        // Select sources for every target first. A point with a target no stored boundary
        // can reach fails here, before any of its other targets is transported.
        let plans = self.run(&tasks, |(family, target)| self.plan(*family, target));
        let mut wanted = vec![false; tasks.len()];
        for wires in &wiring {
            if wires.iter().all(|&wire| plans[wire].is_ok()) {
                for &wire in wires {
                    wanted[wire] = true;
                }
            }
        }
        // Longest tasks first: the non-planar transports dominate the wall time.
        let mut order: Vec<usize> = (0..tasks.len()).filter(|&task| wanted[task]).collect();
        order.sort_by_key(|&task| (tasks[task].0 == Family::Planar, task));
        let computed = self.run(&order, |&task| {
            let (family, target) = &tasks[task];
            match &plans[task] {
                Ok(plan) => self.transport(*family, target, plan),
                Err(error) => Err(duplicate(error)),
            }
        });
        let mut masters: Vec<Option<Result<Masters>>> = (0..tasks.len()).map(|_| None).collect();
        for (task, result) in order.into_iter().zip(computed) {
            masters[task] = Some(result);
        }
        let jobs: Vec<(&EwPoint, &[usize; 7])> = points.iter().zip(&wiring).collect();
        self.run(&jobs, |&(point, wires)| {
            if let Some(error) = wires.iter().find_map(|&wire| plans[wire].as_ref().err()) {
                return Err(duplicate(error));
            }
            let mut inputs = Vec::with_capacity(7);
            for &wire in wires {
                match &masters[wire] {
                    Some(Ok(masters)) => inputs.push(masters),
                    Some(Err(error)) => return Err(duplicate(error)),
                    None => {
                        return Err(Error::InvalidInput(
                            "a planned transport was not run".into(),
                        ));
                    }
                }
            }
            let inputs: [&Masters; 7] = inputs
                .try_into()
                .map_err(|_| Error::InvalidInput("seven transports per point expected".into()))?;
            let (form_factors, absolute_errors, verified_relative_digits, projection) =
                self.project(point, inputs)?;
            Ok(EwResult {
                point: point.clone(),
                form_factors,
                absolute_errors,
                verified_relative_digits,
                transports: inputs.iter().map(|m| m.report.clone()).collect(),
                projection,
            })
        })
    }

    /// The W and Z form factors at many phase-space points with `f64` invariants in
    /// GeV^2, as one batch. Entry `i` holds the W result and the Z result of
    /// `invariants[i]`.
    pub fn evaluate_bosons(
        &self,
        invariants: &[Invariants<f64>],
        mw2: f64,
        mz2: f64,
    ) -> Vec<[Result<EwResult>; 2]> {
        let mut points = Vec::new();
        let mut slots: Vec<std::result::Result<usize, Error>> = Vec::new();
        for invariant in invariants {
            for mv2 in [mw2, mz2] {
                match EwPoint::from_f64(
                    invariant.s,
                    invariant.t,
                    invariant.mh2,
                    mv2,
                    &self.options.kinematics,
                ) {
                    Ok(point) => {
                        slots.push(Ok(points.len()));
                        points.push(point);
                    }
                    Err(error) => slots.push(Err(error)),
                }
            }
        }
        let mut results: Vec<Option<Result<EwResult>>> =
            self.evaluate_batch(&points).into_iter().map(Some).collect();
        let mut slots = slots.into_iter().map(|slot| match slot {
            Ok(index) => results[index].take().expect("each result is used once"),
            Err(error) => Err(error),
        });
        (0..invariants.len())
            .map(|_| {
                let w = slots.next().expect("two slots per point");
                let z = slots.next().expect("two slots per point");
                [w, z]
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn r(numerator: i64, denominator: i64) -> Rational {
        Rational::from((numerator, denominator))
    }

    #[test]
    fn f64_kinematics_become_exact_points() {
        let (s, t, mh2) = (1.0e6, -2.95745822106593405e5, 125.09f64 * 125.09);
        let mw2 = 80.38499404477372f64.powi(2);
        let policy = KinematicsPolicy::default();
        let simplest = EwPoint::from_f64(s, t, mh2, mw2, &policy).unwrap();
        assert_eq!(simplest.snapped, Some(MassRatio::W));
        assert_eq!(simplest.point[2], r(13074, 5399));
        assert_eq!(simplest.mv2, Rational::try_from(mw2).unwrap());
        let dyadic = EwPoint::from_f64(
            s,
            t,
            mh2,
            mw2,
            &KinematicsPolicy {
                rationalization: Rationalization::Dyadic,
                ..policy
            },
        )
        .unwrap();
        assert_eq!(
            dyadic.point[0],
            &Rational::try_from(s).unwrap() / &Rational::try_from(mw2).unwrap()
        );
        for index in 0..2 {
            let (a, b) = (simplest.point[index].to_f64(), dyadic.point[index].to_f64());
            assert!(((a - b) / b).abs() < 3e-16, "{a} {b}");
            // The simplest rational is much smaller than the ratio of two 53-bit numbers.
            assert!(
                simplest.point[index].to_string().len() < dyadic.point[index].to_string().len()
            );
        }
        assert!((simplest.point[0].to_f64() - s / mw2).abs() < 1e-12);
        // The Z mass of the legacy card snaps to the Z ratio, a 0.1% heavier boson does not.
        let z = EwPoint::from_f64(s, t, mh2, 91.1876f64.powi(2), &policy).unwrap();
        assert_eq!(z.snapped, Some(MassRatio::Z));
        let other = EwPoint::from_f64(s, t, mh2, 91.28f64.powi(2), &policy).unwrap();
        assert_eq!(other.snapped, None);
        assert!((other.mass_ratio().to_f64() - mh2 / 91.28f64.powi(2)).abs() < 1e-14);
        // Snapping can be switched off, and the old tolerance of 1e-4 is wider.
        let unsnapped = EwPoint::from_f64(
            s,
            t,
            mh2,
            mw2,
            &KinematicsPolicy {
                mass_ratio_tolerance: 0.0,
                ..policy
            },
        )
        .unwrap();
        assert_eq!(unsnapped.snapped, None);
        let loose = KinematicsPolicy {
            mass_ratio_tolerance: 1e-4,
            ..policy
        };
        let mv2 = mh2 / (13074.0 / 5399.0 + 5e-5);
        assert_eq!(
            EwPoint::from_f64(s, t, mh2, mv2, &policy).unwrap().snapped,
            None
        );
        assert_eq!(
            EwPoint::from_f64(s, t, mh2, mv2, &loose).unwrap().snapped,
            Some(MassRatio::W)
        );
    }

    #[test]
    fn unphysical_and_invalid_input_is_refused() {
        let policy = KinematicsPolicy::default();
        let (mh2, mw2) = (125.09f64 * 125.09, 80.385f64 * 80.385);
        for (s, t) in [(1.0e6, 1.0), (1.0e6, -1.0e6), (1.0e4, -1.0), (1.0e6, 0.0)] {
            assert!(
                matches!(
                    EwPoint::from_f64(s, t, mh2, mw2, &policy),
                    Err(Error::Kinematics(_))
                ),
                "{s} {t}"
            );
        }
        for (s, t, h, v) in [
            (f64::NAN, -1.0, mh2, mw2),
            (1.0e6, f64::INFINITY, mh2, mw2),
            (1.0e6, -1.0e5, -1.0, mw2),
            (1.0e6, -1.0e5, mh2, 0.0),
        ] {
            assert!(matches!(
                EwPoint::from_f64(s, t, h, v, &policy),
                Err(Error::InvalidInput(_))
            ));
        }
        let bad = KinematicsPolicy {
            rationalization: Rationalization::Simplest {
                relative_tolerance: 0.0,
            },
            ..policy
        };
        assert!(matches!(
            EwPoint::from_f64(1.0e6, -1.0e5, mh2, mw2, &bad),
            Err(Error::InvalidInput(_))
        ));
    }

    #[test]
    fn crossings_follow_rustflow() {
        let point = [r(10, 1), r(-3, 1), r(2, 1)];
        assert_eq!(
            crossings(&point),
            [
                [r(10, 1), r(-5, 1), r(2, 1)],
                [r(10, 1), r(-3, 1), r(2, 1)],
                [r(-5, 1), r(-3, 1), r(2, 1)],
                [r(-3, 1), r(10, 1), r(2, 1)],
            ]
        );
        let atoms = HiggsJetFormFactors::crossings(point.clone().map(Atom::num));
        for (mine, theirs) in crossings(&point).iter().zip(&atoms) {
            for (a, b) in mine.iter().zip(theirs) {
                assert_eq!(&rational_of(b).unwrap(), a);
            }
        }
    }
}
