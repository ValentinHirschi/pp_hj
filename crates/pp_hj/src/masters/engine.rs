//! The engine of the QCD master integrals: the DiffExp vectors of the one- and two-loop
//! bases ([`super::systems`]) at any physical point and loop mass, from the boundary
//! grid's point banks ([`crate::cache::v2`], [`super::banks`]).
//!
//! # What a request gets
//!
//! A [`VectorRequest`] names the system, the grid mass whose bank holds the sources (top or
//! bottom) and the target `(pp4, s, t)` in units of the loop mass squared
//! (`pp4 = mH^2/m^2`; any mass ratio). [`MasterEngine::vector`] returns the vector there:
//!
//! 1. **Bank node.** A record at the target, exactly or within a relative
//!    [`EngineOptions::snap`] in `s` and `t` at the same `pp4` (targets that come from
//!    binary64 invariants), is returned as it is, with its stored error estimates and the
//!    effect of the snap added. A record at the crossed target `(pp4, s, u)` serves as well:
//!    the masters there give the target's by relabelling `t <-> u`
//!    ([`MasterVector::crossed`]).
//! 2. **Transport.** Otherwise a source and a path are chosen ([`MasterEngine::plan`]): at
//!    the grid's mass ratio by [`select_source`] (the nearest record of the target's cell
//!    whose straight segment avoids the singular set, else a two-segment path through a
//!    waypoint of the cell); at another mass ratio from the records nearest to the same
//!    physical point at the grid mass, along one straight segment in all three coordinates
//!    `(pp4, s, t)`, else through that physical point at the grid mass and then along the
//!    ray `x -> x m^2/m'^2` (the change of the mass alone). Every segment passes the exact
//!    test of [`SingularSet::check_segment`] before any numerical work. The target and the
//!    crossed target are both planned and the plan with fewer segments, then the shorter
//!    distance, is taken (the target's own on a tie): the grid holds both orientations of
//!    every point, a subset or a reduced bank need not. The vector is then transported by
//!    a [`MasterTransport`]: RustFlow's general route ([`GeneralRouteTransport`]) until a
//!    faster kernel implements the same trait. If the bank of the requested grid mass
//!    offers no path, the other grid mass's bank is tried.
//!
//! Where no record shares the target's cell, the error ([`Error::Cache`]) names the loci
//! that separate the target from the nearest records: reaching it needs a path through
//! complex kinematics, which the general route does not provide. Such cells lie below the
//! grid's lowest energy, `sqrt(s) = 129 GeV` (for the two-loop top system where `z > 0.79`
//! and `t > -545 GeV^2`, or `z < 0.21` and `u > -545 GeV^2`: below `sqrt(s)` = 127.2-127.7
//! GeV, depending on `z`), and in thin slivers just above the top threshold at the edge angles;
//! two of the slivers reach into the grid's range, for the two-loop top system:
//! `sqrt(s)` = 346.11..346.90 GeV at `z < 0.00524` and at `z > 0.99476` (see
//! [`super::singular`]). The one-loop systems and the bottom mass have no such cells
//! there.
//!
//! # Errors of transported vectors
//!
//! A transport is linear in the boundary values, so the source's errors propagate through
//! the (unknown) transport matrix. The banks assign every coefficient of a master the same
//! relative error `rho` on the scale of that master's largest coefficient
//! ([`super::banks`]); a transported vector gets the same kind of model:
//!
//! ```text
//! error(i, k) = (SEGMENT_SAFETY^segments * rho_source + tau) * max_k' |v(i, k')| + a_source
//! ```
//!
//! with `rho_source` the largest relative error of the source record (over its masters),
//! `a_source` the largest absolute error of its vanishing masters, and `tau` the
//! transport's own relative error (RustFlow's target digits, with one digit of margin).
//! The model is conservative: transports between stored neighbours reproduce the stored
//! values to 30-86 digits where the banks claim 11-22 (`work/qcd/systems`), and the
//! tests compare transported vectors with stored neighbours against these estimates.
//!
//! # Region
//!
//! The grid covers `sqrt(s)/mH = 129/125 .. 30099/125` and `z = -t/(s - mH^2) = 0.005 ..
//! 0.995` ([`in_grid_range`]). [`RegionPolicy::Anywhere`] (the default) transports targets
//! outside that range from the nearest admissible record like any other (the old code did
//! the same); such transports are longer, the collinear edges `z -> 0, 1` and the soft edge
//! `s -> mH^2` need many short charts, and the result reports the distance travelled.
//! [`RegionPolicy::GridRange`] refuses them; [`RegionPolicy::NodesOnly`] refuses every
//! target that is not a bank node.
//!
//! # Budget
//!
//! Every transport runs within a [`TransportBudget`] ([`EngineOptions::budget`]): a
//! deterministic number of Taylor charts built over all its segments (RustFlow announces
//! each chart before building it; the transport cancels the run when the count would
//! exceed the budget), and a wall-clock cap as a safety net (a deadline thread cancels the
//! RustFlow run; RustFlow checks the cancellation before every chart and in the exact
//! preparation, the transport between the stages of a segment). A stage that cannot be
//! interrupted, the exact pullback of a segment (2-10 minutes), can overrun the cap by its
//! length: a 60 s cap has fired about 175 s into a two-loop transport. Building a two-loop chart
//! costs about a minute of one core, a one-loop chart a fraction of a second, and the
//! exact preparation of a segment four to six minutes. The defaults
//! ([`DEFAULT_TRANSPORT_CHARTS`] two-loop charts, [`ONE_LOOP_CHART_FACTOR`] times as many
//! one-loop ones, [`DEFAULT_TRANSPORT_SECONDS`]) are above what every transport we measured
//! in the bulk of the grid needs (two loops: 1 chart next to a node, 2-13 between the
//! nodes, 6-18 minutes in all; one loop: 1 chart in the bulk and at most 23 outside the
//! grid), while a two-loop top transport next to the grid's collinear edges (`z` near
//! 0.005 or 0.995) or far outside its range, which on the general route needs 60 charts
//! and more (an hour and more: the campaign point C4 at 450.1 GeV, `z = 0.0052`, needs 59),
//! fails after the budget's 20 charts, about three times the cost of a typical bulk
//! transport, with [`Error::Budget`]. The failure is per point and
//! remembered (a repeated request fails at once), the other points of a batch are served;
//! the budget bounds each transport, not a batch: on one thread a batch with `k` such points
//! takes up to `k` budgets longer, on several threads the other transports run meanwhile;
//! its message names the point, the system, the plan and how to raise the budget. Every
//! other failure of a transport is an [`Error::Transport`] with the same description. The
//! counts of every transport are reported ([`VectorOrigin::Transported`]).
//!
//! # Another transport
//!
//! A faster kernel (RustFlow's single-pass kernel for non-canonical systems, in
//! preparation) implements [`MasterTransport`] and is given to [`MasterEngine::new`] (or
//! [`crate::qcd::grid_provider::GridProvider::with_transport`]); sources, paths, caches,
//! error propagation and everything downstream stay as they are. The contract of
//! [`MasterTransport::transport`]: carry `values[k][i]` (`eps^k` of master `i`, on the
//! principal root sheets at the start, which is a bank record) along the straight segments
//! from `start` through `path` (each already admitted by the exact singular-set test, the
//! coordinates exact rationals `(pp4, s, t)`, `pp4` constant or not), return the values at
//! the destination on its principal sheets, the transport's own relative error on each
//! master's scale, and the seconds of its stages; refuse a segment it cannot do with an
//! error rather than return an unverified value; and stop with [`Error::Budget`] once it
//! would exceed [`TransportJob::budget`] (its own deterministic unit of work, at most
//! [`TransportBudget::charts_for`] the system, and the wall-clock cap): the budget stays
//! the safeguard against pathological targets with any transport.
//! [`MasterTransport::uses_symbolic_kernel`] says whether the one-thread rule of an
//! unlicensed Symbolica applies.
//!
//! # Threads and the licence
//!
//! The general route uses Symbolica's symbolic kernel for every segment (and to build its
//! systems, about half a minute for the two-loop system, once per process and route). With
//! a licence [`MasterEngine::vectors`] runs the requests of a batch in parallel; without
//! one they run one after the other on the calling thread, which must be (or become) the
//! owner of the restricted state ([`crate::symbolic_guard`]). Bank lookups need no licence.

use std::collections::{BTreeMap, HashMap, VecDeque};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use rayon::prelude::*;
use serde::Serialize;
use symbolica::domains::float::{Complex, Float, RealLike};
use symbolica::domains::rational::Rational;
use symbolica_amflow::{FlowOptions, Progress, RunContext};

use super::banks::{Mass, bank_files, default_bank_dirs};
use super::singular::{SingularSet, SourcePlan, SourceSearch, select_source};
use super::systems::System;
use super::transport::{ChartCounts, GeneralRoute, StageSeconds};
use crate::cache::v2::{BankFile, CODE_QCD_ONE_LOOP, CODE_QCD_TWO_LOOP, Record};
use crate::qcd_amplitude::masters::{DiffExpVector, ORDERS};
use crate::{Error, Result};

/// Binary precision of the master values handed out (about 58 digits; the banks hold 25-30
/// correct digits and the transports deliver 30-40).
pub const MASTER_BITS: u32 = 192;

/// The default relative distance within which a target's `s` and `t` (in units of the loop
/// mass squared, same `pp4`) are taken to be those of a bank node.
pub const DEFAULT_SNAP: f64 = 1e-13;

/// Factor applied to the relative offset of a snapped target, as the error estimate of
/// using the node's values there (the masters' logarithmic derivatives are moderate).
pub const SNAP_SAFETY: f64 = 1e3;

/// Amplification assumed per transport segment for the source's relative error.
pub const SEGMENT_SAFETY: f64 = 4.0;

/// The default number of vectors kept by an engine (two-loop vectors take about 0.3 MB).
pub const DEFAULT_CACHE_CAPACITY: usize = 64;

/// The default chart budget of a two-loop transport ([`TransportBudget::charts`]).
pub const DEFAULT_TRANSPORT_CHARTS: usize = 20;

/// One-loop transports may build this many times [`TransportBudget::charts`] (their charts
/// cost about 1/200 of a two-loop chart).
pub const ONE_LOOP_CHART_FACTOR: usize = 10;

/// The default wall-clock cap of one transport in seconds ([`TransportBudget::seconds`]).
pub const DEFAULT_TRANSPORT_SECONDS: f64 = 3600.0;

/// The budget of one transport of the masters (module documentation, "Budget").
///
/// The deterministic limit is the number of Taylor charts the transport builds
/// ([`TransportBudget::charts`], counted over all its segments), so that whether a point
/// is served does not depend on the machine, its load or the number of threads; the
/// wall-clock cap ([`TransportBudget::seconds`]) is a safety net. A transport that uses
/// either up fails with [`Error::Budget`] (per point; the other points of a batch are
/// not affected), naming the point, the system, the plan and how to raise the budget.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct TransportBudget {
    /// The most Taylor charts a two-loop transport may build over all its segments (the
    /// accepted steps; building a chart is the expensive part of the series, about a
    /// minute of one core; [`DEFAULT_TRANSPORT_CHARTS`]). One-loop transports may build
    /// [`ONE_LOOP_CHART_FACTOR`] times as many. At least 1.
    pub charts: usize,
    /// The wall-clock cap of a transport in seconds, counted from its first segment
    /// (building the route, once per process, is not included) and checked between the
    /// stages of a segment and before every chart ([`DEFAULT_TRANSPORT_SECONDS`]; `inf`:
    /// no cap): an exact pullback in progress (2-10 minutes) is not interrupted, so the
    /// cap can be overrun by one. It bounds one transport, not a batch. Positive.
    pub seconds: f64,
}

impl Default for TransportBudget {
    fn default() -> Self {
        TransportBudget {
            charts: DEFAULT_TRANSPORT_CHARTS,
            seconds: DEFAULT_TRANSPORT_SECONDS,
        }
    }
}

impl TransportBudget {
    /// No limit (reference transports and measurements).
    pub fn unlimited() -> TransportBudget {
        TransportBudget {
            charts: usize::MAX,
            seconds: f64::INFINITY,
        }
    }

    /// The charts a transport of `system` may build.
    pub fn charts_for(&self, system: System) -> usize {
        match system {
            System::TwoLoop => self.charts,
            System::OneLoop => self.charts.saturating_mul(ONE_LOOP_CHART_FACTOR),
        }
    }

    /// Check the budget.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for zero charts or seconds that are not positive.
    pub fn validate(&self) -> Result<()> {
        if self.charts == 0 {
            return Err(Error::InvalidInput("the QCD transport budget needs at least one Taylor chart".into()));
        }
        if !(self.seconds > 0.0) {
            return Err(Error::InvalidInput(format!(
                "the QCD transport wall-clock cap must be positive (or inf), got {}",
                self.seconds
            )));
        }
        Ok(())
    }

    /// How to raise the budget, for messages.
    pub fn how_to_raise(&self) -> String {
        format!(
            "raise the transport budget (now {} Taylor chart{} per two-loop transport, {ONE_LOOP_CHART_FACTOR} \
             times as many at one loop, and {} s; defaults {DEFAULT_TRANSPORT_CHARTS} and \
             {DEFAULT_TRANSPORT_SECONDS:.0} s) with `--qcd-transport-charts N` and \
             `--qcd-transport-seconds S` (Python `qcd_transport_charts=`, `qcd_transport_seconds=`; \
             Rust `CalculatorBuilder::qcd_transport_budget`)",
            self.charts_text(),
            if self.charts == 1 { "" } else { "s" },
            self.seconds_text()
        )
    }

    fn charts_text(&self) -> String {
        if self.charts == usize::MAX { "unlimited".into() } else { self.charts.to_string() }
    }

    fn seconds_text(&self) -> String {
        if self.seconds.is_finite() { self.seconds.to_string() } else { "inf".into() }
    }
}

/// A deadline that cancels a RustFlow run: a thread waits until the deadline or until
/// the guard is dropped (the transport ended), whichever comes first.
struct Deadline {
    _stop: std::sync::mpsc::Sender<()>,
    fired: Arc<AtomicBool>,
}

impl Deadline {
    /// Arm a deadline `seconds` from now on the run's cancellation flag; `None` without a
    /// cap.
    fn arm(context: &RunContext, seconds: f64) -> Result<Option<Deadline>> {
        if !seconds.is_finite() {
            return Ok(None);
        }
        let duration = Duration::try_from_secs_f64(seconds.max(0.0)).unwrap_or(Duration::MAX);
        let (stop, wait) = std::sync::mpsc::channel::<()>();
        let flag = context.cancellation.flag();
        let fired = Arc::new(AtomicBool::new(false));
        let mark = fired.clone();
        std::thread::Builder::new()
            .name("pp_hj-qcd-deadline".into())
            .spawn(move || {
                if let Err(std::sync::mpsc::RecvTimeoutError::Timeout) = wait.recv_timeout(duration) {
                    mark.store(true, Ordering::Relaxed);
                    flag.store(true, Ordering::Relaxed);
                }
            })?;
        Ok(Some(Deadline { _stop: stop, fired }))
    }

    fn fired(deadline: &Option<Deadline>) -> bool {
        deadline.as_ref().is_some_and(|d| d.fired.load(Ordering::Relaxed))
    }
}

/// What the engine does with targets outside the grid's range (module documentation).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize)]
pub enum RegionPolicy {
    /// Transport every physical target from the nearest admissible record (default).
    #[default]
    Anywhere,
    /// Refuse targets outside the grid's range; transport within it.
    GridRange,
    /// Bank nodes only: refuse every target that needs a transport.
    NodesOnly,
}

impl RegionPolicy {
    /// Parse `anywhere`, `grid` (or `grid-range`) or `nodes`.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for another name.
    pub fn parse(text: &str) -> Result<RegionPolicy> {
        match text.trim().to_ascii_lowercase().as_str() {
            "anywhere" | "any" | "default" => Ok(RegionPolicy::Anywhere),
            "grid" | "grid-range" | "grid_range" => Ok(RegionPolicy::GridRange),
            "nodes" | "nodes-only" | "nodes_only" | "no-transport" => Ok(RegionPolicy::NodesOnly),
            other => Err(Error::InvalidInput(format!(
                "unknown QCD region policy '{other}' (anywhere, grid or nodes)"
            ))),
        }
    }

    /// The name of the policy.
    pub fn name(self) -> &'static str {
        match self {
            RegionPolicy::Anywhere => "anywhere",
            RegionPolicy::GridRange => "grid",
            RegionPolicy::NodesOnly => "nodes",
        }
    }
}

/// The grid's range in `s/mH^2`: `(129/125)^2 .. (30099/125)^2`.
pub fn grid_s_range() -> (Rational, Rational) {
    (Rational::from((129 * 129, 125 * 125)), Rational::from((30099 * 30099, 125 * 125)))
}

/// The grid's range in `z = -t/(s - mH^2)`: `1/200 .. 199/200`.
pub fn grid_z_range() -> (Rational, Rational) {
    (Rational::from((1, 200)), Rational::from((199, 200)))
}

/// Whether a point `(pp4, s, t)` (units of any loop mass squared; `pp4 = mH^2/m^2`) lies in
/// the grid's range of `s/mH^2` and `z = -t/(s - mH^2)` (both ends included).
pub fn in_grid_range(point: &[Rational; 3]) -> bool {
    let [pp4, s, t] = point;
    if pp4.is_zero() || s <= pp4 {
        return false;
    }
    let x = s / pp4;
    let z = -(t / &(s - pp4));
    let (s_lo, s_hi) = grid_s_range();
    let (z_lo, z_hi) = grid_z_range();
    x >= s_lo && x <= s_hi && z >= z_lo && z <= z_hi
}

/// `(sqrt(s)/mH, z)` of a point `(pp4, s, t)` (`z = -t/(s - mH^2)`), in binary64.
fn physical(point: &[Rational; 3]) -> (f64, f64) {
    let [pp4, s, t] = point;
    let x = (s / pp4).to_f64();
    let z = if s == pp4 { f64::NAN } else { (-(t / &(s - pp4))).to_f64() };
    (x.sqrt(), z)
}

/// Options of a [`MasterEngine`].
#[derive(Clone, Debug)]
pub struct EngineOptions {
    /// Directories searched for the banks, in order ([`default_bank_dirs`]: the installed
    /// release in `$PP_HJ_CACHE_DIR/qcd`, then the shipped subset). Per system and grid
    /// mass the first directory that has the bank is used ([`bank_files`]).
    pub directories: Vec<PathBuf>,
    /// Bank files given explicitly (`qcd-*.pphj`); they are used before the directories.
    pub files: Vec<PathBuf>,
    /// Relative distance within which a target is taken to be a node ([`DEFAULT_SNAP`]).
    pub snap: f64,
    /// How far the source selection searches.
    pub search: SourceSearch,
    /// Targets outside the grid's range.
    pub region: RegionPolicy,
    /// Vectors kept between requests ([`DEFAULT_CACHE_CAPACITY`]).
    pub cache_capacity: usize,
    /// The budget of every transport ([`TransportBudget`]).
    pub budget: TransportBudget,
}

impl Default for EngineOptions {
    fn default() -> Self {
        EngineOptions {
            directories: default_bank_dirs(),
            files: Vec::new(),
            snap: DEFAULT_SNAP,
            search: SourceSearch::default(),
            region: RegionPolicy::default(),
            cache_capacity: DEFAULT_CACHE_CAPACITY,
            budget: TransportBudget::default(),
        }
    }
}

/// A request for one DiffExp vector.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct VectorRequest {
    /// The basis.
    pub system: System,
    /// The grid mass whose bank holds the sources (the loop's own: top for the top loop).
    pub mass: Mass,
    /// The target `(pp4, s, t)` in units of the loop mass squared.
    pub point: [Rational; 3],
}

impl VectorRequest {
    /// The target as `(s, t, pp4)`, the order of [`DiffExpVector::point`].
    pub fn vector_point(&self) -> [Rational; 3] {
        [self.point[1].clone(), self.point[2].clone(), self.point[0].clone()]
    }

    /// The same request at the crossed point `(pp4, s, u)`, `u = pp4 - s - t`: the same
    /// masters with `t` and `u` exchanged.
    pub fn crossed(&self) -> VectorRequest {
        let [pp4, s, t] = &self.point;
        VectorRequest {
            system: self.system,
            mass: self.mass,
            point: [pp4.clone(), s.clone(), &(pp4 - s) - t],
        }
    }
}

/// Where a vector came from.
#[derive(Clone, Debug, Serialize)]
pub enum VectorOrigin {
    /// A bank record at the target (or within the snap).
    Node {
        /// The bank file.
        bank: String,
        /// The record's index in the file.
        record: usize,
        /// The largest relative offset of the target's `s`, `t` from the node's (0 for an
        /// exact hit).
        snapped: f64,
    },
    /// Transported from a bank record.
    Transported {
        /// The bank file of the source.
        bank: String,
        /// The source record's index in the file.
        record: usize,
        /// The source point `(pp4, s, t)` as text.
        start: [String; 3],
        /// Straight segments travelled.
        segments: usize,
        /// The transport's name ([`MasterTransport::name`]).
        route: &'static str,
        /// Log-scaled distance of the source from the target (or its image at the grid
        /// mass).
        distance: f64,
        /// Working precision in bits.
        bits: u32,
        /// The Taylor charts of the transport (its deterministic work).
        charts: ChartCounts,
        /// Notes of the transport (retries at a higher precision).
        notes: Vec<String>,
    },
}

impl VectorOrigin {
    /// Whether the vector was transported.
    pub fn is_transported(&self) -> bool {
        matches!(self, VectorOrigin::Transported { .. })
    }
}

/// Wall-clock seconds of one vector.
#[derive(Clone, Debug, Default, Serialize)]
pub struct VectorSeconds {
    /// Opening the banks (first use of a system and mass only).
    pub open: f64,
    /// Node lookup.
    pub lookup: f64,
    /// Source selection (exact segment tests included).
    pub plan: f64,
    /// The transport's stages (zero for a node).
    pub transport: StageSeconds,
    /// Building the transport's system (first use of a route only).
    pub route: f64,
    /// Reading and converting the record.
    pub convert: f64,
}

impl VectorSeconds {
    /// Sum of all stages.
    pub fn total(&self) -> f64 {
        self.open + self.lookup + self.plan + self.transport.total() + self.route + self.convert
    }
}

/// A DiffExp vector with its origin and cost.
#[derive(Clone, Debug)]
pub struct MasterVector {
    /// The vector (point `(s, t, pp4)`, values `eps^0..eps^5`, absolute error estimates).
    pub vector: DiffExpVector<Float>,
    /// Whether the vector is that of the crossed point `(pp4, s, u)` of the request (a node
    /// stored only in that orientation, or a transport to the crossed target when that was
    /// the better plan): its masters serve the request after the exchange of `t` and `u`
    /// ([`crate::qcd_amplitude::masters::MasterValues::swap_tu`]).
    pub crossed: bool,
    /// Where it came from.
    pub origin: VectorOrigin,
    /// What it cost.
    pub seconds: VectorSeconds,
}

/// One transport: boundary values at `start` carried along straight segments through
/// `path` (waypoints, then the destination).
pub struct TransportJob<'a> {
    /// The basis.
    pub system: System,
    /// The grid mass of the source bank (sets the precision of the route).
    pub mass: Mass,
    /// The source point `(pp4, s, t)`.
    pub start: &'a [Rational; 3],
    /// `values[k][i]`: `eps^k` coefficient of master `i` at the start, on the physical
    /// (principal) root sheets.
    pub values: &'a [Vec<Complex<Float>>],
    /// The points after the start: waypoints, then the destination.
    pub path: &'a [[Rational; 3]],
    /// The budget of the transport: an implementation stops with [`Error::Budget`] when it
    /// would build more charts (or its own deterministic unit of work) than
    /// [`TransportBudget::charts_for`] the system, or run beyond `budget.seconds`.
    pub budget: TransportBudget,
}

/// The result of a [`TransportJob`].
#[derive(Clone, Debug)]
pub struct TransportOutcome {
    /// `values[k][i]` at the destination.
    pub values: Vec<Vec<Complex<Float>>>,
    /// The transport's own relative error on each master's scale (boundary errors not
    /// included).
    pub relative_error: f64,
    /// Stage timings, summed over the segments.
    pub seconds: StageSeconds,
    /// Seconds spent building the route's system (zero once built).
    pub route_seconds: f64,
    /// Working precision in bits.
    pub bits: u32,
    /// The Taylor charts built and the steps proposed (the deterministic measure of the
    /// work).
    pub charts: ChartCounts,
    /// Notes (retries).
    pub notes: Vec<String>,
}

/// A transport of the QCD masters along straight segments. The engine chooses sources and
/// paths and propagates the errors; an implementation only carries the values.
pub trait MasterTransport: Send + Sync {
    /// A short name for reports.
    fn name(&self) -> &'static str;

    /// Whether [`MasterTransport::transport`] uses Symbolica's symbolic kernel (then it is
    /// subject to the one-thread rule without a licence, [`crate::symbolic_guard`]).
    fn uses_symbolic_kernel(&self) -> bool;

    /// Carry `job.values` from `job.start` along `job.path` within `job.budget`.
    ///
    /// # Errors
    /// [`Error::Budget`] when the budget is used up (a short statement of which limit, the
    /// engine adds the point, the plan and how to raise it); otherwise a segment the
    /// transport refuses or cannot complete.
    fn transport(&self, job: &TransportJob<'_>) -> Result<TransportOutcome>;
}

/// Digits, guard digits and series order of the general route.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub struct FlowSettings {
    /// Target decimal digits.
    pub digits: u32,
    /// Guard digits of the working precision.
    pub guard_digits: u32,
    /// Taylor order of the charts.
    pub series_order: usize,
}

impl FlowSettings {
    /// The defaults per system and grid mass (the timing spike of the systems: the two-loop
    /// system at the bottom mass needs about 70 working digits to compile its pole
    /// locations, the others 40).
    pub fn default_for(system: System, mass: Mass) -> FlowSettings {
        match (system, mass) {
            (System::TwoLoop, Mass::Bottom) => FlowSettings {
                digits: 40,
                guard_digits: 30,
                series_order: 60,
            },
            _ => FlowSettings {
                digits: 30,
                guard_digits: 10,
                series_order: 60,
            },
        }
    }
}

/// Key of a route: the system and the fixed mass ratio (`None`: `pp4` is a coordinate).
type RouteKey = (System, Option<Rational>);

/// RustFlow's general route as a [`MasterTransport`] ([`GeneralRoute`]): a route per system
/// and fixed mass ratio (built once, about half a minute for the two-loop system); segments
/// at a fixed `pp4` use the route with `pp4` substituted, others the route in all three
/// coordinates. A segment whose compilation fails in the pole-root finding is retried with
/// 30 more guard digits (twice at most).
pub struct GeneralRouteTransport {
    routes: Mutex<HashMap<RouteKey, Arc<Mutex<Option<Arc<GeneralRoute>>>>>>,
    overrides: Mutex<HashMap<(System, Mass), FlowSettings>>,
}

impl Default for GeneralRouteTransport {
    fn default() -> Self {
        Self::new()
    }
}

impl std::fmt::Debug for GeneralRouteTransport {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let routes = self.routes.lock().map(|r| r.len()).unwrap_or(0);
        f.debug_struct("GeneralRouteTransport").field("routes", &routes).finish()
    }
}

impl GeneralRouteTransport {
    /// A transport with the default settings ([`FlowSettings::default_for`]).
    pub fn new() -> Self {
        GeneralRouteTransport {
            routes: Mutex::new(HashMap::new()),
            overrides: Mutex::new(HashMap::new()),
        }
    }

    /// Use other flow settings for a system and grid mass.
    pub fn with_settings(self, system: System, mass: Mass, settings: FlowSettings) -> Self {
        self.overrides
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .insert((system, mass), settings);
        self
    }

    /// The flow settings of a system and grid mass.
    pub fn settings(&self, system: System, mass: Mass) -> FlowSettings {
        self.overrides
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .get(&(system, mass))
            .copied()
            .unwrap_or_else(|| FlowSettings::default_for(system, mass))
    }

    /// The route of a system, built on first use; returns it and the seconds spent building.
    fn route(&self, system: System, fixed: Option<Rational>) -> Result<(Arc<GeneralRoute>, f64)> {
        let slot = {
            let mut routes = self.routes.lock().unwrap_or_else(|e| e.into_inner());
            routes
                .entry((system, fixed.clone()))
                .or_insert_with(|| Arc::new(Mutex::new(None)))
                .clone()
        };
        let mut guard = slot.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(route) = guard.as_ref() {
            return Ok((route.clone(), 0.0));
        }
        let clock = Instant::now();
        let route = Arc::new(match &fixed {
            Some(pp4) => GeneralRoute::at_mass_ratio(system, pp4)?,
            None => GeneralRoute::new(system)?,
        });
        *guard = Some(route.clone());
        Ok((route, clock.elapsed().as_secs_f64()))
    }
}

/// Whether a failure of the general route is RustFlow's chart budget
/// ([`FlowOptions::max_steps`]) used up.
fn step_budget_exhausted(error: &Error) -> bool {
    matches!(error, Error::RustFlow(symbolica_amflow::Error::Limit(message)) if message.contains("budget exhausted"))
}

/// Whether a failure of the general route is the pole-root finding that more working
/// digits cure.
fn retry_with_more_digits(error: &Error) -> bool {
    let text = error.to_string();
    text.contains("did not converge") || text.contains("root finding") || text.contains("InsufficientPrecision")
}

impl MasterTransport for GeneralRouteTransport {
    fn name(&self) -> &'static str {
        "general-route"
    }

    fn uses_symbolic_kernel(&self) -> bool {
        true
    }

    fn transport(&self, job: &TransportJob<'_>) -> Result<TransportOutcome> {
        job.budget.validate()?;
        let fixed = job.path.iter().all(|p| p[0] == job.start[0]);
        let (route, route_seconds) = self.route(job.system, fixed.then(|| job.start[0].clone()))?;
        let mut settings = self.settings(job.system, job.mass);
        let mut notes = Vec::new();
        let limit = job.budget.charts_for(job.system);
        // RustFlow announces every chart it is about to build (a progress event, then a
        // cancellation check before the chart): the count over every segment and attempt,
        // and a cancellation once it would exceed the limit
        let built = Arc::new(AtomicUsize::new(0));
        let over = Arc::new(AtomicBool::new(false));
        let context = RunContext::default();
        let context = {
            let (built, over, flag) = (built.clone(), over.clone(), context.cancellation.flag());
            RunContext {
                progress: Some(Arc::new(move |event| {
                    if let Progress::Step { .. } = event
                        && built.fetch_add(1, Ordering::Relaxed) >= limit
                    {
                        over.store(true, Ordering::Relaxed);
                        flag.store(true, Ordering::Relaxed);
                    }
                })),
                ..context
            }
        };
        let clock = Instant::now();
        let deadline = Deadline::arm(&context, job.budget.seconds)?;
        let exhausted = |error: Option<&Error>| -> Option<Error> {
            let charts = built.load(Ordering::Relaxed).min(limit);
            let elapsed = clock.elapsed().as_secs_f64();
            if over.load(Ordering::Relaxed) || error.is_some_and(step_budget_exhausted) {
                Some(Error::Budget(format!(
                    "the transport built its {limit} Taylor chart{} in {elapsed:.0} s without reaching the end of \
                     the path",
                    if limit == 1 { "" } else { "s" }
                )))
            } else if Deadline::fired(&deadline) {
                Some(Error::Budget(format!(
                    "the transport reached its wall-clock cap of {} s after {charts} Taylor chart{}",
                    job.budget.seconds_text(),
                    if charts == 1 { "" } else { "s" }
                )))
            } else {
                None
            }
        };
        for attempt in 0..3 {
            let flow = FlowOptions {
                digits: settings.digits,
                guard_digits: settings.guard_digits,
                series_order: settings.series_order,
                // at most 32 proposals per chart: the chart limit binds first
                max_steps: limit.saturating_mul(32),
                ..Default::default()
            };
            match route.transport_path(job.start, job.values, job.path, &flow, &context) {
                Ok(done) => {
                    return Ok(TransportOutcome {
                        values: done.values,
                        relative_error: 10f64.powi(1 - settings.digits as i32),
                        seconds: done.seconds,
                        route_seconds,
                        bits: done.bits,
                        charts: done.charts,
                        notes,
                    });
                }
                Err(error) => {
                    if let Some(budget) = exhausted(Some(&error)) {
                        return Err(budget);
                    }
                    if attempt < 2 && retry_with_more_digits(&error) {
                        notes.push(format!(
                            "retried with {} guard digits after: {error}",
                            settings.guard_digits + 30
                        ));
                        settings.guard_digits += 30;
                    } else {
                        return Err(error);
                    }
                }
            }
        }
        unreachable!("the loop returns")
    }
}

/// A DiffExp vector given at a point of its own ([`MasterEngine::insert`]).
struct StoredVector {
    system: System,
    mass: Mass,
    /// `(pp4, s, t)`.
    point: [Rational; 3],
    vector: DiffExpVector<Float>,
}

/// A bank file with a lookup of its nodes.
struct IndexedBank {
    name: String,
    file: BankFile,
    pp4: Rational,
    /// `s` (binary64 bits of a positive number, ordered as the values) to the records of
    /// that energy: `(t in binary64, index)`.
    rows: BTreeMap<u64, Vec<(f64, usize)>>,
}

impl IndexedBank {
    fn open(path: &Path, system: System, mass: Mass) -> Result<IndexedBank> {
        let file = BankFile::open(path)?;
        let expected = match system {
            System::OneLoop => CODE_QCD_ONE_LOOP,
            System::TwoLoop => CODE_QCD_TWO_LOOP,
        };
        if file.layout.code != expected {
            return Err(Error::Cache(format!(
                "{}: family code {} is not that of the {system} system",
                path.display(),
                file.layout.code
            )));
        }
        let pp4 = mass.pp4();
        let mut rows: BTreeMap<u64, Vec<(f64, usize)>> = BTreeMap::new();
        for (index, entry) in file.index.iter().enumerate() {
            let point = &entry.head.point;
            if point[0] != pp4 {
                return Err(Error::Cache(format!(
                    "{}: record {index} has pp4 = {}, not the grid's {} pp4 = {pp4}",
                    path.display(),
                    point[0],
                    mass.name()
                )));
            }
            let s = point[1].to_f64();
            if !(s > 0.0) {
                return Err(Error::Cache(format!("{}: record {index} has s <= 0", path.display())));
            }
            rows.entry(s.to_bits()).or_default().push((point[2].to_f64(), index));
        }
        Ok(IndexedBank {
            name: path.display().to_string(),
            file,
            pp4,
            rows,
        })
    }

    /// The record at `point` exactly, else the one within the relative `snap` in `s` and
    /// `t` (same `pp4`), with the largest relative offset.
    fn node(&self, point: &[Rational; 3], snap: f64) -> Option<(usize, f64)> {
        if point[0] != self.pp4 {
            return None;
        }
        let (s, t) = (point[1].to_f64(), point[2].to_f64());
        if !(s > 0.0) || !t.is_finite() {
            return None;
        }
        let low = (s * (1.0 - 2.0 * snap)).max(0.0).to_bits();
        let high = (s * (1.0 + 2.0 * snap)).to_bits();
        let mut best: Option<(usize, f64)> = None;
        for (&key, list) in self.rows.range(low..=high) {
            let ds = (f64::from_bits(key) - s).abs() / s;
            for &(tr, index) in list {
                let dt = (tr - t).abs() / t.abs().max(f64::MIN_POSITIVE);
                if ds <= snap && dt <= snap {
                    let entry = &self.file.index[index].head.point;
                    if entry[1] == point[1] && entry[2] == point[2] {
                        return Some((index, 0.0));
                    }
                    let offset = ds.max(dt);
                    if best.is_none_or(|(_, o)| offset < o) {
                        best = Some((index, offset));
                    }
                }
            }
        }
        best
    }
}

/// The name of the given vectors in reports ([`MasterEngine::insert`]).
pub const STORED: &str = "given vectors";

/// Add the effect of using a node's values at a target a relative `offset` away.
fn add_snap_error(vector: &mut DiffExpVector<Float>, offset: f64) {
    if offset > 0.0 {
        for (series, errors) in vector.values.iter().zip(vector.errors.iter_mut()) {
            let scale = series.iter().map(magnitude).fold(0.0, f64::max);
            for e in errors.iter_mut() {
                *e += SNAP_SAFETY * offset * scale;
            }
        }
    }
}

/// The vector of a bank record at [`MASTER_BITS`] (its point in the order `(s, t, pp4)`).
///
/// # Errors
/// A record that does not hold `eps^0..eps^5` or lies on a non-principal root sheet.
pub fn vector_of_record(record: &Record, leading: i8) -> Result<DiffExpVector<Float>> {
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
    let masters = record.coefficients[0].len();
    let values = (0..masters)
        .map(|i| {
            std::array::from_fn(|k| {
                let z = &record.coefficients[k][i];
                Complex::new(widen(&z.re), widen(&z.im))
            })
        })
        .collect();
    let errors = (0..masters)
        .map(|i| std::array::from_fn(|k| record.errors[k][i].to_f64()))
        .collect();
    Ok(DiffExpVector {
        point: [record.point[1].clone(), record.point[2].clone(), record.point[0].clone()],
        values,
        errors,
    })
}

/// A copy of `x` at [`MASTER_BITS`].
fn widen(x: &Float) -> Float {
    let mut y = x.clone();
    y.set_prec(MASTER_BITS);
    y
}

/// The magnitude of a complex number in binary64.
fn magnitude(z: &Complex<Float>) -> f64 {
    z.re.to_f64().hypot(z.im.to_f64())
}

/// `(rho, a)`: the largest error relative to its master's scale (masters with a non-zero
/// scale) and the largest absolute error of a master that vanishes.
fn error_profile(values: &[Vec<Complex<Float>>], errors: &[Vec<Float>]) -> (f64, f64) {
    let masters = values.first().map_or(0, Vec::len);
    let mut rho = 0.0f64;
    let mut absolute = 0.0f64;
    for i in 0..masters {
        let scale = values.iter().map(|row| magnitude(&row[i])).fold(0.0, f64::max);
        let error = errors.iter().map(|row| row[i].to_f64()).fold(0.0, f64::max);
        if scale > 0.0 {
            rho = rho.max(error / scale);
        } else {
            absolute = absolute.max(error);
        }
    }
    (rho, absolute)
}

/// The vector at the destination of a transport, with the error model of the module
/// documentation.
fn transported_vector(
    point: [Rational; 3],
    outcome: &TransportOutcome,
    source_profile: (f64, f64),
    segments: usize,
) -> DiffExpVector<Float> {
    let masters = outcome.values.first().map_or(0, Vec::len);
    let amplification = SEGMENT_SAFETY.powi(segments as i32);
    let (rho, absolute) = source_profile;
    let relative = amplification * rho + outcome.relative_error;
    let values: Vec<[Complex<Float>; ORDERS]> = (0..masters)
        .map(|i| {
            std::array::from_fn(|k| {
                let z = &outcome.values[k][i];
                Complex::new(widen(&z.re), widen(&z.im))
            })
        })
        .collect();
    let errors = values
        .iter()
        .map(|series| {
            let scale = series.iter().map(magnitude).fold(0.0, f64::max);
            let e = relative * scale + amplification * absolute;
            [e; ORDERS]
        })
        .collect();
    DiffExpVector {
        point: [point[1].clone(), point[2].clone(), point[0].clone()],
        values,
        errors,
    }
}

/// A plan: the bank part, the plan within it.
struct Plan {
    part: usize,
    plan: SourcePlan,
}

/// The plan of [`MasterEngine::plan`], for reports.
#[derive(Clone, Debug, Serialize)]
pub struct PlanReport {
    /// The bank file of the source.
    pub bank: String,
    /// The grid mass of that bank.
    pub mass: Mass,
    /// The source record's index.
    pub record: usize,
    /// The source point `(pp4, s, t)`.
    pub start: [String; 3],
    /// Waypoints and target.
    pub path: Vec<[String; 3]>,
    /// Log-scaled distance.
    pub distance: f64,
    /// Whether the target is a node (then no path).
    pub node: bool,
    /// Whether the node or the path serves the crossed target `(pp4, s, u)` (then `path`
    /// ends there).
    pub crossed: bool,
}

fn text_point(p: &[Rational; 3]) -> [String; 3] {
    [p[0].to_string(), p[1].to_string(), p[2].to_string()]
}

/// The plan to a target at another mass ratio than the bank's (module documentation).
fn plan_other_ratio(
    bank: &BankFile,
    bank_pp4: &Rational,
    set: &SingularSet,
    target: &[Rational; 3],
    search: SourceSearch,
) -> Result<SourcePlan> {
    let factor = bank_pp4 / &target[0];
    // the same physical point at the bank's mass ratio
    let image = [bank_pp4.clone(), &target[1] * &factor, &target[2] * &factor];
    let cell = set.signs(&image);
    if cell.iter().all(|&s| s != 0) {
        for (index, distance) in bank.candidates(&image, Some(&cell)).into_iter().take(search.direct) {
            let point = &bank.index[index].head.point;
            let start = [point[0].clone(), point[1].clone(), point[2].clone()];
            if set.check_segment(&start, target).is_ok() {
                return Ok(SourcePlan {
                    source: index,
                    start,
                    path: vec![target.clone()],
                    distance,
                });
            }
        }
    }
    // through the image: a plan at the bank's ratio, then the change of mass alone
    set.check_segment(&image, target).map_err(|obstruction| {
        Error::Cache(format!(
            "no straight segment reaches the mass ratio pp4 = {} from the {} bank (pp4 = {bank_pp4}) at \
             this point: {obstruction}",
            target[0],
            set.system()
        ))
    })?;
    let mut plan = select_source(bank, set, &image, search)?;
    plan.path.push(target.clone());
    Ok(plan)
}

/// The vectors kept by an engine (oldest evicted first beyond the capacity).
struct VectorCache {
    entries: HashMap<VectorRequest, Arc<MasterVector>>,
    order: VecDeque<VectorRequest>,
    capacity: usize,
    base: usize,
}

impl VectorCache {
    fn get(&self, key: &VectorRequest) -> Option<Arc<MasterVector>> {
        self.entries.get(key).cloned()
    }

    /// The point of a kept vector of the same system and grid mass within the relative
    /// `snap` of the request's in every coordinate (the request's own orientation), with the
    /// relative offset.
    fn near(&self, key: &VectorRequest, snap: f64) -> Option<([Rational; 3], f64)> {
        let target: Vec<f64> = key.point.iter().map(Rational::to_f64).collect();
        let mut best: Option<([Rational; 3], f64)> = None;
        for other in self.entries.keys() {
            if other.system != key.system || other.mass != key.mass {
                continue;
            }
            let mut offset = 0.0f64;
            for (a, b) in other.point.iter().zip(&target) {
                offset = offset.max((a.to_f64() - b).abs() / b.abs().max(f64::MIN_POSITIVE));
            }
            if offset <= snap && best.as_ref().is_none_or(|(_, o)| offset < *o) {
                best = Some((other.point.clone(), offset));
            }
        }
        best
    }

    fn insert(&mut self, key: VectorRequest, value: Arc<MasterVector>) {
        if self.entries.insert(key.clone(), value).is_none() {
            self.order.push_back(key);
        }
        while self.entries.len() > self.capacity.max(1) {
            let Some(oldest) = self.order.pop_front() else { break };
            self.entries.remove(&oldest);
        }
    }
}

/// Counters of an engine.
#[derive(Clone, Debug, Default, Serialize)]
pub struct EngineStatistics {
    /// Vectors served from the cache.
    pub cached: usize,
    /// Bank nodes (exact or snapped).
    pub nodes: usize,
    /// Transports.
    pub transports: usize,
    /// Seconds of all transports.
    pub transport_seconds: f64,
}

/// The engine of the QCD master integrals (module documentation).
pub struct MasterEngine {
    options: EngineOptions,
    transport: Arc<dyn MasterTransport>,
    banks: Mutex<HashMap<(System, Mass), Arc<Mutex<Option<Arc<Vec<Arc<IndexedBank>>>>>>>>,
    /// Vectors given at points of their own ([`MasterEngine::insert`]).
    stored: Mutex<Vec<StoredVector>>,
    /// The snap ([`EngineOptions::snap`]) as binary64 bits ([`MasterEngine::set_snap`]).
    snap: AtomicU64,
    cache: Mutex<VectorCache>,
    inflight: Mutex<HashMap<VectorRequest, Arc<Mutex<()>>>>,
    /// Requests that failed (not for a missing licence): repeated requests fail at once
    /// instead of repeating a transport ([`MasterEngine::forget_failures`]).
    failures: Mutex<HashMap<VectorRequest, (crate::ErrorKind, String)>>,
    statistics: Mutex<EngineStatistics>,
}

impl std::fmt::Debug for MasterEngine {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("MasterEngine")
            .field("options", &self.options)
            .field("transport", &self.transport.name())
            .finish()
    }
}

impl MasterEngine {
    /// An engine with the given options and transport.
    pub fn new(options: EngineOptions, transport: Arc<dyn MasterTransport>) -> MasterEngine {
        let capacity = options.cache_capacity.max(1);
        let snap_bits = options.snap.to_bits();
        MasterEngine {
            options,
            transport,
            banks: Mutex::new(HashMap::new()),
            stored: Mutex::new(Vec::new()),
            snap: AtomicU64::new(snap_bits),
            cache: Mutex::new(VectorCache {
                entries: HashMap::new(),
                order: VecDeque::new(),
                capacity,
                base: capacity,
            }),
            inflight: Mutex::new(HashMap::new()),
            failures: Mutex::new(HashMap::new()),
            statistics: Mutex::new(EngineStatistics::default()),
        }
    }

    /// The failure remembered for the request, or for one within the snap of it.
    fn failure_near(&self, request: &VectorRequest) -> Option<(crate::ErrorKind, String)> {
        let failures = self.failures.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(found) = failures.get(request) {
            return Some(found.clone());
        }
        let snap = self.snap();
        let target: Vec<f64> = request.point.iter().map(Rational::to_f64).collect();
        failures
            .iter()
            .find(|(other, _)| {
                other.system == request.system
                    && other.mass == request.mass
                    && other
                        .point
                        .iter()
                        .zip(&target)
                        .all(|(a, b)| (a.to_f64() - b).abs() <= snap * b.abs().max(f64::MIN_POSITIVE))
            })
            .map(|(_, found)| found.clone())
    }

    /// Forget the failed requests, so that they are tried again.
    pub fn forget_failures(&self) {
        self.failures.lock().unwrap_or_else(|e| e.into_inner()).clear();
    }

    /// The relative distance within which a target is taken to be a node.
    pub fn snap(&self) -> f64 {
        f64::from_bits(self.snap.load(Ordering::Relaxed))
    }

    /// Set the snap ([`EngineOptions::snap`]); the vectors and failures kept are forgotten.
    pub fn set_snap(&self, snap: f64) {
        self.snap.store(snap.to_bits(), Ordering::Relaxed);
        self.forget();
    }

    /// Forget the vectors and failures kept.
    fn forget(&self) {
        let mut cache = self.cache.lock().unwrap_or_else(|e| e.into_inner());
        cache.entries.clear();
        cache.order.clear();
        drop(cache);
        self.forget_failures();
    }

    /// Add the DiffExp vector of the top or bottom loop at its own point (`point` =
    /// `(s, t, pp4)` in units of the loop mass squared, any mass ratio): requests at that
    /// point (within the snap in all three coordinates) get it as a node, before any
    /// bank. One loop for 14 masters, two loops for 447.
    ///
    /// # Errors
    /// Another number of masters, or error estimates of another shape.
    pub fn insert(&self, mass: Mass, vector: DiffExpVector<Float>) -> Result<()> {
        let system = match vector.values.len() {
            14 => System::OneLoop,
            447 => System::TwoLoop,
            n => return Err(Error::InvalidInput(format!("a QCD DiffExp vector has 14 or 447 masters, got {n}"))),
        };
        let errors = vector.error_estimates()?.into_owned();
        let values = vector
            .values
            .iter()
            .map(|series| std::array::from_fn(|k| Complex::new(widen(&series[k].re), widen(&series[k].im))))
            .collect();
        let point = [vector.point[2].clone(), vector.point[0].clone(), vector.point[1].clone()];
        self.stored.lock().unwrap_or_else(|e| e.into_inner()).push(StoredVector {
            system,
            mass,
            point,
            vector: DiffExpVector {
                point: vector.point,
                values,
                errors,
            },
        });
        self.forget();
        Ok(())
    }

    /// Add a QCD bank file (schema version 2) to the banks of its system and grid mass
    /// (read from the file); it is searched after those already open.
    ///
    /// # Errors
    /// An unreadable file, another family, or records at a mass ratio other than the
    /// grid's.
    pub fn add_bank(&self, path: &Path) -> Result<(System, Mass)> {
        let file = BankFile::open(path)?;
        let system = match file.layout.code {
            CODE_QCD_ONE_LOOP => System::OneLoop,
            CODE_QCD_TWO_LOOP => System::TwoLoop,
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
        let mass = Mass::of_pp4(&first.head.point[0]).ok_or_else(|| {
            Error::InvalidInput(format!(
                "{}: the mass ratio pp4 = {} is neither the grid's top nor its bottom",
                path.display(),
                first.head.point[0]
            ))
        })?;
        drop(file);
        let bank = Arc::new(IndexedBank::open(path, system, mass)?);
        let slot = self.slot(system, mass);
        let mut guard = slot.lock().unwrap_or_else(|e| e.into_inner());
        let mut list: Vec<Arc<IndexedBank>> = match guard.as_ref() {
            Some(open) => open.as_ref().clone(),
            // the banks of the options first, if there are any
            None => self.open_paths(system, mass).unwrap_or_default(),
        };
        list.push(bank);
        *guard = Some(Arc::new(list));
        drop(guard);
        self.forget();
        Ok((system, mass))
    }

    /// The number of given vectors and of records of the banks opened so far.
    pub fn stored_len(&self) -> usize {
        let vectors = self.stored.lock().unwrap_or_else(|e| e.into_inner()).len();
        let banks = self.banks.lock().unwrap_or_else(|e| e.into_inner());
        let records: usize = banks
            .values()
            .filter_map(|slot| slot.lock().ok().and_then(|g| g.as_ref().map(|list| list.iter().map(|b| b.file.len()).sum::<usize>())))
            .sum();
        vectors + records
    }

    /// The given vector at a target (exactly, else within the snap in all coordinates).
    fn find_stored(&self, request: &VectorRequest) -> Option<(usize, DiffExpVector<Float>, f64)> {
        let (index, offset) = self.find_stored_index(request)?;
        let stored = self.stored.lock().unwrap_or_else(|e| e.into_inner());
        Some((index, stored[index].vector.clone(), offset))
    }

    /// The index of the given vector at a target and the relative offset.
    fn find_stored_index(&self, request: &VectorRequest) -> Option<(usize, f64)> {
        let snap = self.snap();
        let stored = self.stored.lock().unwrap_or_else(|e| e.into_inner());
        let mut best: Option<(usize, f64)> = None;
        for (index, entry) in stored.iter().enumerate() {
            if entry.system != request.system || entry.mass != request.mass {
                continue;
            }
            if entry.point == request.point {
                best = Some((index, 0.0));
                break;
            }
            let mut offset = 0.0f64;
            for (a, b) in entry.point.iter().zip(&request.point) {
                let (a, b) = (a.to_f64(), b.to_f64());
                offset = offset.max((a - b).abs() / b.abs().max(f64::MIN_POSITIVE));
            }
            if offset <= snap && best.is_none_or(|(_, o)| offset < o) {
                best = Some((index, offset));
            }
        }
        best
    }

    /// An engine over the default bank directories with RustFlow's general route.
    pub fn with_defaults() -> MasterEngine {
        MasterEngine::new(EngineOptions::default(), Arc::new(GeneralRouteTransport::new()))
    }

    /// The options.
    pub fn options(&self) -> &EngineOptions {
        &self.options
    }

    /// The transport.
    pub fn transport(&self) -> &Arc<dyn MasterTransport> {
        &self.transport
    }

    /// The counters so far.
    pub fn statistics(&self) -> EngineStatistics {
        self.statistics.lock().unwrap_or_else(|e| e.into_inner()).clone()
    }

    /// Keep at least `vectors` vectors until the next call (the vectors of one batch);
    /// `0` restores the configured capacity.
    pub fn reserve(&self, vectors: usize) {
        let mut cache = self.cache.lock().unwrap_or_else(|e| e.into_inner());
        cache.capacity = cache.base.max(vectors);
    }

    /// The bank files of a system and grid mass: the explicit files of the options that
    /// hold them, else the first directory that has them ([`bank_files`]).
    pub fn bank_paths(&self, system: System, mass: Mass) -> Vec<PathBuf> {
        let explicit: Vec<PathBuf> = self
            .options
            .files
            .iter()
            .filter(|path| {
                BankFile::open(path).is_ok_and(|file| {
                    let code = match system {
                        System::OneLoop => CODE_QCD_ONE_LOOP,
                        System::TwoLoop => CODE_QCD_TWO_LOOP,
                    };
                    file.layout.code == code && file.index.first().is_some_and(|e| e.head.point[0] == mass.pp4())
                })
            })
            .cloned()
            .collect();
        if !explicit.is_empty() {
            return explicit;
        }
        bank_files(&self.options.directories, system, mass)
    }

    /// The slot of the banks of a system and grid mass.
    fn slot(&self, system: System, mass: Mass) -> Arc<Mutex<Option<Arc<Vec<Arc<IndexedBank>>>>>> {
        let mut banks = self.banks.lock().unwrap_or_else(|e| e.into_inner());
        banks
            .entry((system, mass))
            .or_insert_with(|| Arc::new(Mutex::new(None)))
            .clone()
    }

    /// Open the banks of the options for a system and grid mass.
    fn open_paths(&self, system: System, mass: Mass) -> Result<Vec<Arc<IndexedBank>>> {
        self.bank_paths(system, mass)
            .iter()
            .map(|path| IndexedBank::open(path, system, mass).map(Arc::new))
            .collect()
    }

    /// The opened banks of a system and grid mass, with the seconds spent opening them.
    fn banks(&self, system: System, mass: Mass) -> Result<(Arc<Vec<Arc<IndexedBank>>>, f64)> {
        let slot = self.slot(system, mass);
        let mut guard = slot.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(banks) = guard.as_ref() {
            return Ok((banks.clone(), 0.0));
        }
        let clock = Instant::now();
        let paths = self.bank_paths(system, mass);
        if paths.is_empty() {
            let searched: Vec<String> = self
                .options
                .files
                .iter()
                .chain(&self.options.directories)
                .map(|p| p.display().to_string())
                .collect();
            return Err(Error::MissingBank(format!(
                "no {} bank of the {} grid mass ({}-{}.pphj) in {}; install the QCD grid with \
                 `pp_hj_cache qcd fetch` (into $PP_HJ_CACHE_DIR/qcd)",
                system,
                mass.name(),
                system.name(),
                mass.name(),
                if searched.is_empty() { "no directory".to_string() } else { searched.join(", ") }
            )));
        }
        let opened = paths
            .iter()
            .map(|path| IndexedBank::open(path, system, mass).map(Arc::new))
            .collect::<Result<Vec<_>>>()?;
        let opened = Arc::new(opened);
        *guard = Some(opened.clone());
        Ok((opened, clock.elapsed().as_secs_f64()))
    }

    /// The banks of a request's system and grid mass; without any, and with given vectors
    /// in a nodes-only engine, the error says that the target is not a stored point.
    fn banks_or_stored_error(&self, request: &VectorRequest) -> Result<(Arc<Vec<Arc<IndexedBank>>>, f64)> {
        match self.banks(request.system, request.mass) {
            Ok(banks) => Ok(banks),
            Err(error) => {
                let given = !self.stored.lock().unwrap_or_else(|e| e.into_inner()).is_empty();
                if given && self.options.region == RegionPolicy::NodesOnly {
                    Err(Error::Unsupported(format!(
                        "the {} masters of the {} loop at (pp4, s, t) = ({}, {}, {}) are not a stored node \
                         (no given vector there, and no bank): this point needs a transport",
                        request.system,
                        request.mass.name(),
                        request.point[0],
                        request.point[1],
                        request.point[2]
                    )))
                } else {
                    Err(error)
                }
            }
        }
    }

    /// The node of the target in the banks of its grid mass, if any.
    fn find_node(&self, banks: &[Arc<IndexedBank>], point: &[Rational; 3]) -> Option<(usize, usize, f64)> {
        let snap = self.snap();
        let mut best: Option<(usize, usize, f64)> = None;
        for (part, bank) in banks.iter().enumerate() {
            if let Some((index, offset)) = bank.node(point, snap)
                && best.is_none_or(|(_, _, o)| offset < o)
            {
                best = Some((part, index, offset));
                if offset == 0.0 {
                    break;
                }
            }
        }
        best
    }

    /// The source and path for a target in the banks of one grid mass.
    fn plan_in(&self, system: System, banks: &[Arc<IndexedBank>], target: &[Rational; 3]) -> Result<Plan> {
        let set = SingularSet::of(system)?;
        let mut best: Option<Plan> = None;
        let mut first_error: Option<Error> = None;
        for (part, bank) in banks.iter().enumerate() {
            let result = if target[0] == bank.pp4 {
                select_source(&bank.file, set, target, self.options.search)
            } else {
                plan_other_ratio(&bank.file, &bank.pp4, set, target, self.options.search)
            };
            match result {
                Ok(plan) => {
                    if best.as_ref().is_none_or(|b| plan.distance < b.plan.distance) {
                        best = Some(Plan { part, plan });
                    }
                }
                Err(error) => {
                    if first_error.is_none() {
                        first_error = Some(error);
                    }
                }
            }
        }
        best.ok_or_else(|| first_error.unwrap_or_else(|| Error::Cache("no bank to plan in".into())))
    }

    /// Check a target: physical (`s > pp4`, `t < 0`, `u = pp4 - s - t < 0`), off the
    /// singular set of the system, and allowed by the region policy.
    fn check_target(&self, request: &VectorRequest) -> Result<()> {
        let [pp4, s, t] = &request.point;
        let zero = Rational::zero();
        let u = &(pp4 - s) - t;
        if !(pp4 > &zero && s > pp4 && t < &zero && u < zero) {
            return Err(Error::Kinematics(format!(
                "the {} masters are needed at (pp4, s, t) = ({pp4}, {s}, {t}) in units of the loop \
                 mass squared, which is not a physical point of p p > H j (s > mH^2, t < 0, u < 0)",
                request.system
            )));
        }
        let set = SingularSet::of(request.system)?;
        let vanishing = set.vanishing(&request.point);
        if !vanishing.is_empty() {
            let names: Vec<&str> = vanishing.iter().map(|&k| set.factors()[k].text()).collect();
            return Err(Error::Kinematics(format!(
                "the target lies on the singular set of the {} system ({} = 0): the differential \
                 equations of the masters are singular there and no transport can end on it",
                request.system,
                names.join(" = 0, ")
            )));
        }
        Ok(())
    }

    /// The point a request is served at when it is within the snap of a stored point: a
    /// given vector or a bank node (at the request's point or the crossed one, returned in
    /// the request's orientation), or a vector already kept; with the relative offset (0 for
    /// an exact hit). `None` when the request would be transported. Callers that evaluate
    /// coefficients with the masters move their point there first: the coefficients of the
    /// amplitudes cancel strongly, and must be evaluated at the masters' point.
    pub fn snap_target(&self, request: &VectorRequest) -> Option<([Rational; 3], f64)> {
        let uncross = |p: [Rational; 3], crossed: bool| -> [Rational; 3] {
            if crossed {
                let u = &(&p[0] - &p[1]) - &p[2];
                [p[0].clone(), p[1].clone(), u]
            } else {
                p
            }
        };
        let crossed_request = request.crossed();
        for (candidate, crossed) in [(request, false), (&crossed_request, true)] {
            if let Some((index, offset)) = self.find_stored_index(candidate) {
                let stored = self.stored.lock().unwrap_or_else(|e| e.into_inner());
                return Some((uncross(stored[index].point.clone(), crossed), offset));
            }
        }
        if let Some(found) = self.cache.lock().unwrap_or_else(|e| e.into_inner()).near(request, self.snap()) {
            return Some(found);
        }
        let (banks, _) = self.banks(request.system, request.mass).ok()?;
        for (candidate, crossed) in [(request, false), (&crossed_request, true)] {
            if let Some((part, index, offset)) = self.find_node(&banks, &candidate.point) {
                let point = &banks[part].file.index[index].head.point;
                let point = [point[0].clone(), point[1].clone(), point[2].clone()];
                return Some((uncross(point, crossed), offset));
            }
        }
        None
    }

    /// The plan for a request without carrying it out: `None` for a node.
    ///
    /// # Errors
    /// As [`MasterEngine::vector`] before the transport.
    pub fn plan(&self, request: &VectorRequest) -> Result<PlanReport> {
        self.check_target(request)?;
        let crossed_request = request.crossed();
        for (candidate, crossed) in [(request, false), (&crossed_request, true)] {
            if let Some((index, vector, _)) = self.find_stored(candidate) {
                let start = [vector.point[2].clone(), vector.point[0].clone(), vector.point[1].clone()];
                return Ok(PlanReport {
                    bank: STORED.into(),
                    mass: request.mass,
                    record: index,
                    start: text_point(&start),
                    path: Vec::new(),
                    distance: 0.0,
                    node: true,
                    crossed,
                });
            }
        }
        let (banks, _) = self.banks_or_stored_error(request)?;
        let node = match self.find_node(&banks, &request.point) {
            Some(found) => Some((found, false)),
            None => self.find_node(&banks, &crossed_request.point).map(|found| (found, true)),
        };
        if let Some(((part, index, _), crossed)) = node {
            let point = &banks[part].file.index[index].head.point;
            let start = [point[0].clone(), point[1].clone(), point[2].clone()];
            return Ok(PlanReport {
                bank: banks[part].name.clone(),
                mass: request.mass,
                record: index,
                start: text_point(&start),
                path: Vec::new(),
                distance: 0.0,
                node: true,
                crossed,
            });
        }
        let (plan, mass, banks, crossed) = self.plan_either(request, banks)?;
        Ok(PlanReport {
            bank: banks[plan.part].name.clone(),
            mass,
            record: plan.plan.source,
            start: text_point(&plan.plan.start),
            path: plan.plan.path.iter().map(text_point).collect(),
            distance: plan.plan.distance,
            node: false,
            crossed,
        })
    }

    /// The plan for the request's target or for the crossed target `(pp4, s, u)`, whose
    /// masters give the target's by relabelling `t <-> u`: the one with fewer segments, then
    /// the shorter distance, the target's own on a tie (module documentation). The error
    /// is the target's own when neither can be reached. `true` with a plan for the crossed
    /// target.
    fn plan_either(
        &self,
        request: &VectorRequest,
        banks: Arc<Vec<Arc<IndexedBank>>>,
    ) -> Result<(Plan, Mass, Arc<Vec<Arc<IndexedBank>>>, bool)> {
        let direct = self.plan_with_fallback(request, banks.clone());
        let crossed_request = request.crossed();
        // the crossed target is physical with the target; it is planned only off the
        // singular set (which need not be symmetric under t <-> u)
        let off_set = SingularSet::of(request.system).is_ok_and(|set| set.vanishing(&crossed_request.point).is_empty());
        if !off_set {
            return direct.map(|(plan, mass, banks)| (plan, mass, banks, false));
        }
        let crossed = self.plan_with_fallback(&crossed_request, banks);
        match (direct, crossed) {
            (Ok(d), Ok(c)) => {
                let key = |plan: &Plan| (plan.plan.path.len(), plan.plan.distance);
                let (dk, ck) = (key(&d.0), key(&c.0));
                if ck.0 < dk.0 || (ck.0 == dk.0 && ck.1 < dk.1) {
                    Ok((c.0, c.1, c.2, true))
                } else {
                    Ok((d.0, d.1, d.2, false))
                }
            }
            (Ok(d), Err(_)) => Ok((d.0, d.1, d.2, false)),
            (Err(_), Ok(c)) => Ok((c.0, c.1, c.2, true)),
            (Err(error), Err(_)) => Err(error),
        }
    }

    /// The plan in the banks of the requested grid mass, else in those of the other.
    fn plan_with_fallback(
        &self,
        request: &VectorRequest,
        banks: Arc<Vec<Arc<IndexedBank>>>,
    ) -> Result<(Plan, Mass, Arc<Vec<Arc<IndexedBank>>>)> {
        match self.plan_in(request.system, &banks, &request.point) {
            Ok(plan) => Ok((plan, request.mass, banks)),
            Err(error) => {
                let other = match request.mass {
                    Mass::Top => Mass::Bottom,
                    Mass::Bottom => Mass::Top,
                };
                if request.point[0] == request.mass.pp4() {
                    return Err(error);
                }
                let Ok((other_banks, _)) = self.banks(request.system, other) else {
                    return Err(error);
                };
                match self.plan_in(request.system, &other_banks, &request.point) {
                    Ok(plan) => Ok((plan, other, other_banks)),
                    Err(_) => Err(error),
                }
            }
        }
    }

    /// The DiffExp vector of a request (module documentation), from the cache when it was
    /// computed before.
    ///
    /// # Errors
    /// [`Error::Kinematics`] for an unphysical target or one on the singular set;
    /// [`Error::MissingBank`] without banks; [`Error::Cache`] without an admissible source;
    /// [`Error::Unsupported`] when the region policy refuses the target; [`Error::Budget`]
    /// when the transport uses up its budget, [`Error::Transport`] when it fails otherwise;
    /// [`Error::InvalidInput`] at once (not remembered) for an invalid
    /// [`EngineOptions::budget`].
    pub fn vector(&self, request: &VectorRequest) -> Result<Arc<MasterVector>> {
        self.options.budget.validate()?;
        if let Some(hit) = self.cache.lock().unwrap_or_else(|e| e.into_inner()).get(request) {
            self.statistics.lock().unwrap_or_else(|e| e.into_inner()).cached += 1;
            return Ok(hit);
        }
        if let Some((kind, message)) = self.failure_near(request) {
            return Err(kind.with_message(message));
        }
        let slot = {
            let mut inflight = self.inflight.lock().unwrap_or_else(|e| e.into_inner());
            inflight
                .entry(request.clone())
                .or_insert_with(|| Arc::new(Mutex::new(())))
                .clone()
        };
        let result = {
            let _busy = slot.lock().unwrap_or_else(|e| e.into_inner());
            let failed = self.failure_near(request);
            let hit = self.cache.lock().unwrap_or_else(|e| e.into_inner()).get(request);
            if let Some(hit) = hit {
                self.statistics.lock().unwrap_or_else(|e| e.into_inner()).cached += 1;
                Ok(hit)
            } else if let Some((kind, message)) = failed {
                Err(kind.with_message(message))
            } else {
                match self.compute(request) {
                    Ok(vector) => {
                        let vector = Arc::new(vector);
                        self.cache
                            .lock()
                            .unwrap_or_else(|e| e.into_inner())
                            .insert(request.clone(), vector.clone());
                        Ok(vector)
                    }
                    Err(error) => {
                        if !crate::symbolic_guard::is_licence_error(&error) {
                            let mut failures = self.failures.lock().unwrap_or_else(|e| e.into_inner());
                            if failures.len() >= 4096 {
                                failures.clear();
                            }
                            failures.insert(request.clone(), (error.kind(), error.message()));
                        }
                        Err(error)
                    }
                }
            }
        };
        let mut inflight = self.inflight.lock().unwrap_or_else(|e| e.into_inner());
        if Arc::strong_count(&slot) <= 2 {
            inflight.remove(request);
        }
        result
    }

    /// The vectors of several requests: in parallel on `pool` (or rayon's global pool) when
    /// the transport may run on several threads, else one after the other on this thread.
    pub fn vectors(&self, requests: &[VectorRequest], pool: Option<&rayon::ThreadPool>) -> Vec<Result<Arc<MasterVector>>> {
        let parallel = !self.transport.uses_symbolic_kernel() || crate::symbolic_guard::is_licensed();
        if !parallel || requests.len() <= 1 {
            return requests.iter().map(|r| self.vector(r)).collect();
        }
        let run = || requests.par_iter().map(|r| self.vector(r)).collect();
        match pool {
            Some(pool) => pool.install(run),
            None => run(),
        }
    }

    fn compute(&self, request: &VectorRequest) -> Result<MasterVector> {
        self.check_target(request)?;
        let mut seconds = VectorSeconds::default();
        let clock = Instant::now();
        // a given vector at the point, or at the crossed point (t <-> u)
        let crossed_request = request.crossed();
        for (candidate, crossed) in [(request, false), (&crossed_request, true)] {
            if let Some((index, mut vector, offset)) = self.find_stored(candidate) {
                add_snap_error(&mut vector, offset);
                seconds.lookup = clock.elapsed().as_secs_f64();
                self.statistics.lock().unwrap_or_else(|e| e.into_inner()).nodes += 1;
                return Ok(MasterVector {
                    vector,
                    crossed,
                    origin: VectorOrigin::Node {
                        bank: STORED.into(),
                        record: index,
                        snapped: offset,
                    },
                    seconds,
                });
            }
        }
        let (banks, open) = self.banks_or_stored_error(request)?;
        seconds.open = open;
        let clock = Instant::now();
        // a node of the banks at the point, or at the crossed point (the grid holds both,
        // a subset need not)
        let node = match self.find_node(&banks, &request.point) {
            Some(found) => Some((found, false)),
            None => self.find_node(&banks, &crossed_request.point).map(|found| (found, true)),
        };
        seconds.lookup = clock.elapsed().as_secs_f64();
        if let Some(((part, index, offset), crossed)) = node {
            let clock = Instant::now();
            let bank = &banks[part];
            let record = bank.file.record(index)?;
            let mut vector = vector_of_record(&record, bank.file.layout.leading)?;
            add_snap_error(&mut vector, offset);
            seconds.convert = clock.elapsed().as_secs_f64();
            self.statistics.lock().unwrap_or_else(|e| e.into_inner()).nodes += 1;
            return Ok(MasterVector {
                vector,
                crossed,
                origin: VectorOrigin::Node {
                    bank: bank.name.clone(),
                    record: index,
                    snapped: offset,
                },
                seconds,
            });
        }
        match self.options.region {
            RegionPolicy::NodesOnly => {
                return Err(Error::Unsupported(format!(
                    "the {} masters of the {} loop at (pp4, s, t) = ({}, {}, {}) are not a stored node, \
                     and transports are switched off (region policy 'nodes'): this point needs a \
                     transport",
                    request.system,
                    request.mass.name(),
                    request.point[0],
                    request.point[1],
                    request.point[2]
                )));
            }
            RegionPolicy::GridRange if !in_grid_range(&request.point) => {
                let (root_s, z) = physical(&request.point);
                return Err(Error::Unsupported(format!(
                    "the point (sqrt(s)/mH, z) = ({root_s:.6}, {z:.6}) lies outside the QCD grid's range \
                     (sqrt(s)/mH = 1.032..240.8, i.e. 129..30099 GeV at mH = 125, and z = 0.005..0.995) \
                     and the region policy 'grid' refuses transports beyond it"
                )));
            }
            _ => {}
        }
        let clock = Instant::now();
        let (plan, mass, banks, crossed) = self.plan_either(request, banks)?;
        seconds.plan = clock.elapsed().as_secs_f64();
        let bank = &banks[plan.part];
        let clock = Instant::now();
        let record = bank.file.record(plan.plan.source)?;
        let source = vector_of_record(&record, bank.file.layout.leading)?;
        let values: Vec<Vec<Complex<Float>>> = (0..ORDERS)
            .map(|k| source.values.iter().map(|series| series[k].clone()).collect())
            .collect();
        let profile = error_profile(&values, &record.errors);
        seconds.convert = clock.elapsed().as_secs_f64();
        let outcome = self
            .transport
            .transport(&TransportJob {
                system: request.system,
                mass,
                start: &plan.plan.start,
                values: &values,
                path: &plan.plan.path,
                budget: self.options.budget,
            })
            .map_err(|error| {
                let destination = if crossed { &crossed_request.point } else { &request.point };
                self.transport_failure(request, &bank.name, mass, &plan.plan, destination, crossed, error)
            })?;
        seconds.transport = outcome.seconds.clone();
        seconds.route = outcome.route_seconds;
        let segments = plan.plan.path.len();
        let destination = if crossed { crossed_request.point.clone() } else { request.point.clone() };
        let vector = transported_vector(destination, &outcome, profile, segments);
        {
            let mut statistics = self.statistics.lock().unwrap_or_else(|e| e.into_inner());
            statistics.transports += 1;
            statistics.transport_seconds += outcome.seconds.total();
        }
        Ok(MasterVector {
            vector,
            crossed,
            origin: VectorOrigin::Transported {
                bank: bank.name.clone(),
                record: plan.plan.source,
                start: text_point(&plan.plan.start),
                segments,
                route: self.transport.name(),
                distance: plan.plan.distance,
                bits: outcome.bits,
                charts: outcome.charts,
                notes: outcome.notes,
            },
            seconds,
        })
    }

    /// The error of a failed transport with what a user needs to know: the point, the
    /// system and loop, the plan, and for a budget how to raise it. A missing licence and
    /// invalid input are passed on as they are; every other failure becomes
    /// [`Error::Transport`].
    #[allow(clippy::too_many_arguments)]
    fn transport_failure(
        &self,
        request: &VectorRequest,
        bank: &str,
        mass: Mass,
        plan: &SourcePlan,
        destination: &[Rational; 3],
        crossed: bool,
        error: Error,
    ) -> Error {
        if crate::symbolic_guard::is_licence_error(&error) || matches!(error, Error::InvalidInput(_)) {
            return error;
        }
        let (root_s, z) = physical(&request.point);
        let approx = |p: &[Rational; 3]| format!("({:.6}, {:.6}, {:.6})", p[0].to_f64(), p[1].to_f64(), p[2].to_f64());
        let segments = plan.path.len();
        let what = format!(
            "the {} masters of the {} loop at (sqrt(s)/mH, z) = ({root_s:.6}, {z:.6}) [(pp4, s, t) = {} in units \
             of the loop mass squared]",
            request.system,
            request.mass.name(),
            approx(&request.point)
        );
        let route = format!(
            "plan: {segments} straight segment{} from record {} of {bank} ({} grid mass) at (pp4, s, t) = {} to {}{} \
             (log-distance {:.4}), transport '{}'",
            if segments == 1 { "" } else { "s" },
            plan.source,
            mass.name(),
            approx(&plan.start),
            approx(destination),
            if crossed { ", the crossed target (t <-> u)" } else { "" },
            plan.distance,
            self.transport.name()
        );
        match error {
            Error::Budget(detail) => {
                // why the budget may have run out: the wall-clock cap (a safety net that the
                // machine's load and an uninterruptible exact stage can reach), a chart limit
                // below the default, or a point that needs many charts
                let why = if detail.contains("wall-clock cap") {
                    "The wall-clock cap is a safety net, checked between the stages of a segment and before \
                     every chart (an exact stage of a segment, minutes long, is not interrupted, so the cap can \
                     be overrun by one); on a loaded machine raise it"
                } else if self.options.budget.charts < DEFAULT_TRANSPORT_CHARTS {
                    "The chart limit is below the default"
                } else {
                    "Points next to the grid's collinear edges (z near 0.005 or 0.995) and outside its range \
                     need far more Taylor charts on the general route"
                };
                Error::Budget(format!(
                    "{what} were not reached within the transport budget: {detail}; {route}. {why}; to try \
                     anyway, {}",
                    self.options.budget.how_to_raise()
                ))
            }
            other => Error::Transport(format!("{what} could not be transported: {other}; {route}")),
        }
    }

    /// Read the record of a node (for tests and diagnostics): the vector at the grid
    /// point `(pp4, s, t)` exactly.
    ///
    /// # Errors
    /// No bank, or no record at the point.
    pub fn node_vector(&self, system: System, mass: Mass, point: &[Rational; 3]) -> Result<DiffExpVector<Float>> {
        let (banks, _) = self.banks(system, mass)?;
        for bank in banks.iter() {
            if let Some(index) = bank.file.find(point) {
                return vector_of_record(&bank.file.record(index)?, bank.file.layout.leading);
            }
        }
        Err(Error::Cache(format!(
            "no {system} record of the {} bank at (pp4, s, t) = ({}, {}, {})",
            mass.name(),
            point[0],
            point[1],
            point[2]
        )))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn r(n: i64, d: i64) -> Rational {
        Rational::from((n, d))
    }

    #[test]
    fn grid_range_is_the_grids() {
        let pp4 = Mass::Top.pp4();
        // sqrt(s) = 1000 GeV, z = 0.3 in units of mt^2 = 359375/12
        let m2 = Mass::Top.mass_squared();
        let s = &Rational::from(1_000_000) / &m2;
        let t = -(&(&s - &pp4) * &r(3, 10));
        assert!(in_grid_range(&[pp4.clone(), s.clone(), t]));
        let t = -(&(&s - &pp4) * &r(999, 1000));
        assert!(!in_grid_range(&[pp4.clone(), s.clone(), t]));
        let s_low = &Rational::from(128 * 128) / &m2;
        let t = -(&(&s_low - &pp4) * &r(1, 2));
        assert!(!in_grid_range(&[pp4.clone(), s_low, t]));
        // the grid's own corners are inside
        let s_edge = &Rational::from(129 * 129) / &m2;
        let t = -(&(&s_edge - &pp4) * &r(1, 200));
        assert!(in_grid_range(&[pp4, s_edge, t]));
    }

    #[test]
    fn region_policies_parse() {
        assert_eq!(RegionPolicy::parse("grid").unwrap(), RegionPolicy::GridRange);
        assert_eq!(RegionPolicy::parse("Anywhere").unwrap(), RegionPolicy::Anywhere);
        assert_eq!(RegionPolicy::parse("nodes").unwrap(), RegionPolicy::NodesOnly);
        assert!(RegionPolicy::parse("everywhere").is_err());
    }

    #[test]
    fn error_profile_and_model() {
        let c = |x: f64| Complex::new(Float::with_val(64, x), Float::with_val(64, 0.0));
        let values = vec![vec![c(2.0), c(0.0)], vec![c(-4.0), c(0.0)]];
        let errors = vec![
            vec![Float::with_val(64, 1e-20), Float::with_val(64, 3e-30)],
            vec![Float::with_val(64, 4e-20), Float::with_val(64, 0.0)],
        ];
        let (rho, absolute) = error_profile(&values, &errors);
        assert!((rho - 1e-20).abs() < 1e-35);
        assert!((absolute - 3e-30).abs() < 1e-45);
        // six orders: eps^0 (1, 0.5), eps^1 (-8, 0), zeros above
        let mut transported = vec![vec![c(1.0), c(0.5)], vec![c(-8.0), c(0.0)]];
        transported.extend((2..ORDERS).map(|_| vec![c(0.0), c(0.0)]));
        let outcome = TransportOutcome {
            values: transported,
            relative_error: 1e-29,
            seconds: StageSeconds::default(),
            route_seconds: 0.0,
            bits: 149,
            charts: ChartCounts::default(),
            notes: Vec::new(),
        };
        let v = transported_vector([r(12, 23), r(30, 1), r(-10, 1)], &outcome, (rho, absolute), 2);
        assert_eq!(v.point[2], r(12, 23));
        let expected = (16.0 * 1e-20 + 1e-29) * 8.0 + 16.0 * 3e-30;
        assert!((v.errors[0][0] - expected).abs() <= 1e-12 * expected);
        assert!(v.errors[0].iter().all(|e| *e == v.errors[0][0]));
    }
}
