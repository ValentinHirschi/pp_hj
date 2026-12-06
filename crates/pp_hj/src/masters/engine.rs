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
//!    a [`MasterTransport`]: RustFlow's single-pass kernel ([`KernelTransport`], the
//!    default; about half a second for a two-loop transport in the bulk of the grid) or,
//!    for validation, RustFlow's general route ([`GeneralRouteTransport`]; minutes)
//!    ([`QcdTransport`]). If the bank of the requested grid mass offers no path, the other
//!    grid mass's bank is tried.
//!
//! Where no record shares the target's cell, the plan goes through complex kinematics
//! ([`super::singular::complex_path`]): from a nearby record whose straight segment crosses
//! the loci in between at simple points (one, else two), every crossing is passed off the
//! real section on the side of its `+i0` prescription and the path returns to the real
//! target ([`super::singular`], "Complex kinematics"); both transports carry such paths
//! (the kernel transports along complex segments as along real ones, [`super::kernel`]; the
//! general route prepares each bridge once, on
//! the real line between its ends, and passes its vertex as a complex waypoint of that
//! line's parameter, [`super::transport`]). Such cells lie below the grid's lowest energy,
//! `sqrt(s) = 129 GeV` (for the two-loop top system where `z > 0.79` and `t > -545 GeV^2`, or
//! `z < 0.21` and `u > -545 GeV^2`: below `sqrt(s)` = 127.2-127.7 GeV, depending on `z`; for
//! the two-loop bottom system below `sqrt(s) = mH^2/sqrt(mH^2 - MB^2)` = 125.07 GeV), in thin
//! slivers just above the top threshold at the edge angles, two of which reach into the
//! grid's range for the two-loop top system (`sqrt(s)` = 346.11..346.90 GeV at `z < 0.00524`
//! and at `z > 0.99476`), and beyond the grid's angles for the two-loop bottom system
//! (`z < 0.00113` and `z > 0.99887`, `z (1 - z) < MB^2/mH^2`). The one-loop systems have none.
//! Where no such path can be planned (more than two loci between the target and every
//! nearby record), the error ([`Error::Cache`]) names the loci in between.
//!
//! # Errors of transported vectors
//!
//! A transport is linear in the boundary values: an error of the source becomes an error
//! at the destination through the transport's propagator. The source record carries an
//! absolute error for every coefficient ([`super::banks`]), and the transport receives
//! them ([`TransportJob::errors`]) and returns, for every coefficient at the destination,
//! the source's errors carried along the path plus its own truncation and rounding
//! ([`TransportOutcome::errors`]); these are the errors of the transported vector. Nothing
//! is assumed about the amplification, which is far from uniform: small masters inherit
//! the errors of large ones (by factors of 1e2-1e4 between neighbours in the bulk of the
//! grid, up to 1e9 and more in the 129 GeV corners and for the bottom system at 9-30 TeV).
//! [`KernelTransport`] carries the errors through its own propagators; the general route,
//! which transports the values only, takes them from the same kernel along the same
//! segments ([`GeneralRouteTransport`]). The errors are estimates of the kind of the
//! source's: the banks' claims are far above the true errors of their values
//! (transports between stored neighbours reproduce the stored values to 30-86 digits
//! where the banks claim 11-22).
//!
//! The transport's own error is held below [`EngineOptions::transport_target`] times
//! `max(1, |coefficient|)` ([`TransportJob::target`]; 1e-16 by default, which leaves five
//! digits for the cancellations of the form factors' coefficients under their default
//! target 1e-11): the kernel chooses its working precision from it and from the source's
//! errors and repeats a transport that misses it with more digits
//! ([`super::kernel`], "Precision").
//!
//! # Region
//!
//! The grid covers `sqrt(s)/mH = 129/125 .. 30099/125` and `z = -t/(s - mH^2) = 0.005 ..
//! 0.995` ([`in_grid_range`]). [`RegionPolicy::Anywhere`] (the default) transports targets
//! outside that range from the nearest admissible record like any other (the old code did
//! the same); such transports are longer, the collinear edges `z -> 0, 1` and the soft edge
//! `s -> mH^2` need more charts, and the result reports the distance travelled.
//! [`RegionPolicy::GridRange`] refuses them; [`RegionPolicy::NodesOnly`] refuses every
//! target that is not a bank node.
//!
//! # Budget
//!
//! Every transport runs within a [`TransportBudget`] ([`EngineOptions::budget`]): a
//! deterministic number of Taylor charts built over all its segments and attempts
//! (RustFlow announces each chart before building it; the transport cancels the run when
//! the count would exceed the budget), and a wall-clock cap as a safety net (a deadline
//! thread cancels the RustFlow run, which checks the cancellation before every chart).
//! The defaults are those of the kernel ([`DEFAULT_TRANSPORT_CHARTS`] two-loop charts,
//! [`ONE_LOOP_CHART_FACTOR`] times as many one-loop ones, [`DEFAULT_TRANSPORT_SECONDS`]):
//! a two-loop kernel transport builds one chart next to a node, 1-9 between the nodes, up
//! to 12 in the 129 GeV corners and up to 21 outside the grid in our measurements (with a
//! repetition at more digits, up to about twice that), each in about 0.3-0.7 s in
//! double-double arithmetic, about 1.5 s in multiprecision arithmetic. The general route
//! needs far more: a two-loop chart costs about a minute of one core, the exact preparation
//! of a segment four to six minutes, which cannot be interrupted (the cap can be overrun by
//! one), and next to the grid's collinear edges (`z` near 0.005 or 0.995) and far outside
//! its range it needs 60 charts and more; its defaults are
//! [`GENERAL_ROUTE_TRANSPORT_CHARTS`] charts and
//! [`GENERAL_ROUTE_TRANSPORT_SECONDS`] s ([`QcdTransport::default_budget`]). A transport
//! that uses up its budget fails with [`Error::Budget`]. The failure is per point and
//! remembered (a repeated request fails at once), the other points of a batch are served;
//! the budget bounds each transport, not a batch: on one thread a batch with `k` such
//! points takes up to `k` budgets longer, on several threads the other transports run
//! meanwhile; its message names the point, the system, the plan and how to raise the
//! budget. Every other failure of a transport is an [`Error::Transport`] with the same
//! description. The counts of every transport are reported ([`VectorOrigin::Transported`]).
//!
//! # Another transport
//!
//! Another transport implements [`MasterTransport`] and is given to [`MasterEngine::new`]
//! (or [`crate::qcd::grid_provider::GridProvider::with_transport`]); sources, paths,
//! caches and everything downstream stay as they are. The contract of
//! [`MasterTransport::transport`]: carry `values[k][i]` (`eps^k` of master `i`, on the
//! principal root sheets at the start, which is a bank record) with their absolute errors
//! `errors[k][i]` along the straight segments from `start` through `path` (each already
//! admitted by the exact singular-set test, the coordinates exact rationals
//! `(pp4, s, t)`, `pp4` constant or not; with [`TransportJob::imaginary`] the points of a
//! path through complex kinematics, whose roots are followed continuously from segment to
//! segment; a transport that cannot follow such a path refuses it with an error), return
//! the values at the destination on its
//! principal sheets, the error of every value (the source's errors carried along the path
//! plus the transport's own), the transport's own largest relative error and the seconds
//! of its stages; refuse a segment it cannot do with an error rather than return an
//! unverified value; and stop with [`Error::Budget`] once it would exceed
//! [`TransportJob::budget`] (its own deterministic unit of work, at most
//! [`TransportJob::chart_limit`], and the wall-clock cap): the budget stays
//! the safeguard against pathological targets with any transport.
//! [`MasterTransport::uses_symbolic_kernel`] says whether the one-thread rule of an
//! unlicensed Symbolica applies.
//!
//! # Threads and the licence
//!
//! Both transports use Symbolica: the kernel to build its exact data (11 to 54 s for the
//! two-loop system, once per process) and for the coordinates of every transport, the
//! general route for every segment (and to build its systems, about half a minute for the
//! two-loop system, once per process and route). With a licence
//! [`MasterEngine::vectors`] runs the requests of a batch in parallel; without one they
//! run one after the other on the calling thread, which must be (or become) the owner of
//! the restricted state ([`crate::symbolic_guard`]). Bank lookups need no licence.

use std::collections::{BTreeMap, HashMap, VecDeque};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, LazyLock, Mutex};
use std::time::{Duration, Instant};

use rayon::prelude::*;
use serde::Serialize;
use symbolica::domains::float::{Complex, Float, RealLike};
use symbolica::domains::rational::Rational;
use symbolica_amflow::{FlowOptions, Progress, RunContext};

use super::banks::{Mass, bank_files, default_bank_dirs};
use super::grow::{Growth, GrowthOptions, GrowthStatistics};
use super::kernel::{KernelSettings, KernelTransport};
use super::singular::{SingularSet, SourcePlan, SourceSearch, select_source};
use super::systems::System;
use super::transport::{ChartCounts, GeneralRoute, StageSeconds};
use crate::binary64::nearest_f64;
use crate::cache::v2::{BankFile, CODE_QCD_ONE_LOOP, CODE_QCD_TWO_LOOP, Record};
use crate::qcd_amplitude::masters::{DiffExpVector, ORDERS};
use crate::setup::RouteMass;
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

/// The default number of vectors kept by an engine (two-loop vectors take about 0.3 MB).
pub const DEFAULT_CACHE_CAPACITY: usize = 64;

/// The default accuracy of a transport's own error relative to `max(1, |coefficient|)`
/// ([`EngineOptions::transport_target`]): 16 digits, which leave five digits for the
/// cancellations of the form factors' coefficients under their default target 1e-11.
pub const DEFAULT_TRANSPORT_TARGET: f64 = 1e-16;

/// The default chart budget of a two-loop transport ([`TransportBudget::charts`]), sized for
/// the kernel: it builds one chart next to a node, 1-9 between the nodes and at most 16 in
/// the 129 GeV corners and outside the grid, about twice that with a repetition at more
/// digits.
pub const DEFAULT_TRANSPORT_CHARTS: usize = 64;

/// One-loop transports may build this many times [`TransportBudget::charts`] (their charts
/// cost about 1/200 of a two-loop chart).
pub const ONE_LOOP_CHART_FACTOR: usize = 10;

/// The default wall-clock cap of one transport in seconds ([`TransportBudget::seconds`]),
/// sized for the kernel: a two-loop kernel transport takes at most about 40 s (in
/// multiprecision arithmetic in the 129 GeV corners), most take under a second.
pub const DEFAULT_TRANSPORT_SECONDS: f64 = 600.0;

/// The default chart budget of a two-loop transport on the general route
/// ([`QcdTransport::default_budget`]): a two-loop chart there costs about a minute of one
/// core; 1 chart next to a node and 2-13 between the nodes (6-18 minutes), while next to
/// the grid's collinear edges and far outside its range it needs 60 and more.
pub const GENERAL_ROUTE_TRANSPORT_CHARTS: usize = 20;

/// The default wall-clock cap of one transport on the general route in seconds.
pub const GENERAL_ROUTE_TRANSPORT_SECONDS: f64 = 3600.0;

/// The budget of one transport of the masters (module documentation, "Budget").
///
/// The deterministic limit is the number of Taylor charts the transport builds
/// ([`TransportBudget::charts`], counted over all its segments and attempts), so that
/// whether a point is served does not depend on the machine, its load or the number of
/// threads; the wall-clock cap ([`TransportBudget::seconds`]) is a safety net. A transport
/// that uses either up fails with [`Error::Budget`] (per point; the other points of a
/// batch are not affected), naming the point, the system, the plan and how to raise the
/// budget. The default is the kernel's; [`QcdTransport::default_budget`] gives that of
/// either transport.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct TransportBudget {
    /// The most Taylor charts a two-loop transport may build over all its segments and
    /// attempts ([`DEFAULT_TRANSPORT_CHARTS`] for the kernel, about 0.3 s each in
    /// double-double arithmetic; [`GENERAL_ROUTE_TRANSPORT_CHARTS`] for the general route,
    /// about a minute of one core each). One-loop transports may build
    /// [`ONE_LOOP_CHART_FACTOR`] times as many. At least 1.
    pub charts: usize,
    /// The wall-clock cap of a transport in seconds, counted from its first segment
    /// (making the kernel, read or built, or the route, once per process, is not included) and checked
    /// before every chart, after the progress display that the chart's announcement may
    /// run, and before a transport that came back complete is accepted (and on the general
    /// route before and after every stage of a segment: an exact pullback in progress, 2-10
    /// minutes, is not interrupted, so the cap can be overrun by one)
    /// ([`DEFAULT_TRANSPORT_SECONDS`], [`GENERAL_ROUTE_TRANSPORT_SECONDS`]; `inf`: no cap).
    /// Where threads exist a timer also stops a chart in progress. It bounds one transport,
    /// not a batch. Positive.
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

    /// The default budget of the general route ([`GENERAL_ROUTE_TRANSPORT_CHARTS`],
    /// [`GENERAL_ROUTE_TRANSPORT_SECONDS`]).
    pub fn general_route() -> TransportBudget {
        TransportBudget {
            charts: GENERAL_ROUTE_TRANSPORT_CHARTS,
            seconds: GENERAL_ROUTE_TRANSPORT_SECONDS,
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

    /// How to raise the budget, for messages. A build without the command-line tools (the
    /// browser build) does not name their options.
    pub fn how_to_raise(&self) -> String {
        let how = if cfg!(feature = "cli") {
            "`--qcd-transport-charts N` and `--qcd-transport-seconds S` (Python `qcd_transport_charts=`, \
             `qcd_transport_seconds=`; Rust `CalculatorBuilder::qcd_transport_budget`)"
        } else {
            "`qcd_transport_charts=` and `qcd_transport_seconds=` of the calculator (Rust \
             `CalculatorBuilder::qcd_transport_budget`)"
        };
        format!(
            "raise the transport budget (now {} Taylor chart{} per two-loop transport, {ONE_LOOP_CHART_FACTOR} \
             times as many at one loop, and {} s; defaults {DEFAULT_TRANSPORT_CHARTS} and \
             {DEFAULT_TRANSPORT_SECONDS:.0} s with the kernel, {GENERAL_ROUTE_TRANSPORT_CHARTS} and \
             {GENERAL_ROUTE_TRANSPORT_SECONDS:.0} s on the general route) with {how}",
            self.charts_text(),
            if self.charts == 1 { "" } else { "s" },
            self.seconds_text()
        )
    }

    fn charts_text(&self) -> String {
        if self.charts == usize::MAX { "unlimited".into() } else { self.charts.to_string() }
    }

    pub(super) fn seconds_text(&self) -> String {
        if self.seconds.is_finite() { self.seconds.to_string() } else { "inf".into() }
    }
}

/// The transport of the QCD masters ([`MasterTransport`]): RustFlow's single-pass kernel
/// (the default) or, for validation, its general route.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize)]
pub enum QcdTransport {
    /// [`KernelTransport`]: about half a second for a two-loop transport in the bulk of the
    /// grid, a few seconds in its corners and outside it.
    #[default]
    Kernel,
    /// [`GeneralRouteTransport`]: minutes for a two-loop transport in the bulk of the grid,
    /// an hour and more next to its collinear edges (an independent check of the kernel's
    /// values).
    GeneralRoute,
}

impl QcdTransport {
    /// Parse `kernel` or `general` (or `general-route`).
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for another name.
    pub fn parse(text: &str) -> Result<QcdTransport> {
        match text.trim().to_ascii_lowercase().as_str() {
            "kernel" | "default" => Ok(QcdTransport::Kernel),
            "general" | "general-route" | "general_route" => Ok(QcdTransport::GeneralRoute),
            other => Err(Error::InvalidInput(format!(
                "unknown QCD transport '{other}' (kernel or general)"
            ))),
        }
    }

    /// The name of the transport (`kernel` or `general`).
    pub fn name(self) -> &'static str {
        match self {
            QcdTransport::Kernel => "kernel",
            QcdTransport::GeneralRoute => "general",
        }
    }

    /// The default budget of the transport: [`TransportBudget::default`] for the kernel,
    /// [`TransportBudget::general_route`] for the general route.
    pub fn default_budget(self) -> TransportBudget {
        match self {
            QcdTransport::Kernel => TransportBudget::default(),
            QcdTransport::GeneralRoute => TransportBudget::general_route(),
        }
    }

    /// A new transport of this kind with its default settings (kernels built on
    /// [`KernelSettings::default`]'s workers).
    pub fn build(self) -> Arc<dyn MasterTransport> {
        self.build_with_workers(KernelSettings::default().workers)
    }

    /// A new transport of this kind whose kernels are built on `workers` threads (with a
    /// Symbolica licence; one without), e.g. the calculator's threads.
    pub fn build_with_workers(self, workers: usize) -> Arc<dyn MasterTransport> {
        let settings = KernelSettings {
            workers: workers.max(1),
            ..KernelSettings::default()
        };
        match self {
            QcdTransport::Kernel => Arc::new(KernelTransport::new(settings)),
            QcdTransport::GeneralRoute => Arc::new(GeneralRouteTransport::with_workers(settings.workers)),
        }
    }
}

/// The control of one RustFlow run of a transport: the cancellation flag that the chart
/// budget, the wall-clock cap and a cancelled [`crate::progress::Monitor`] set, the count of
/// the charts built over every segment and attempt of the run, and their report to the
/// monitor of the calling thread.
///
/// The wall-clock cap is checked on the thread of the run, in the progress callback that
/// RustFlow calls before every Taylor chart ([`RunControl::poll`]): that needs no thread, so
/// the cap holds on a platform without threads ([`crate::platform::THREADS`]). The callback
/// looks at the clock before the chart is counted and again after the monitor's poll, which
/// can be a progress display that takes its time; and a run that comes back complete is
/// accepted only if the cap has not passed meanwhile ([`RunControl::expired`]). Where threads
/// exist a timer thread sets the same flags at the deadline as well, so that the checks
/// RustFlow makes inside a chart stop the run there. Either way [`RunControl::timed_out`]
/// tells that the cap ended the run.
pub(super) struct RunControl {
    /// The context to give RustFlow.
    pub(super) context: RunContext,
    built: Arc<AtomicUsize>,
    over: Arc<AtomicBool>,
    timed_out: Arc<AtomicBool>,
    monitor: Option<crate::progress::Monitor>,
    limit: usize,
    /// When the run began, and its wall-clock cap (`None`: no cap).
    started: Instant,
    cap: Option<Duration>,
    /// The timer thread of the cap; it ends when the control is dropped.
    _timer: Option<Timer>,
}

impl RunControl {
    /// A control that cancels the run before it builds chart `limit + 1` (RustFlow
    /// announces every chart, then checks the cancellation before building it), `seconds`
    /// from now (infinite: no cap), and at once when the calling thread's monitor is
    /// cancelled.
    pub(super) fn new(limit: usize, seconds: f64) -> Result<RunControl> {
        Self::with_timer(limit, seconds, crate::platform::THREADS)
    }

    /// [`RunControl::new`] with or without the timer thread of the cap.
    fn with_timer(limit: usize, seconds: f64, timer: bool) -> Result<RunControl> {
        let monitor = crate::progress::current();
        let built = Arc::new(AtomicUsize::new(0));
        let over = Arc::new(AtomicBool::new(false));
        let timed_out = Arc::new(AtomicBool::new(false));
        let cancellation = symbolica_amflow::CancellationToken::default();
        let flag = cancellation.flag();
        if let Some(monitor) = &monitor {
            monitor.link(&flag);
        }
        let cap = seconds.is_finite().then(|| Duration::try_from_secs_f64(seconds.max(0.0)).unwrap_or(Duration::MAX));
        let started = Instant::now();
        let progress: Arc<dyn Fn(Progress) + Send + Sync> = {
            let (built, over, timed_out, monitor, flag) =
                (built.clone(), over.clone(), timed_out.clone(), monitor.clone(), flag.clone());
            Arc::new(move |event| {
                // the wall-clock cap, with every event: the chart just announced is not built
                if cap.is_some_and(|cap| started.elapsed() >= cap) {
                    timed_out.store(true, Ordering::Relaxed);
                    flag.store(true, Ordering::Relaxed);
                    return;
                }
                let step = matches!(event, Progress::Step { .. });
                if step {
                    if built.fetch_add(1, Ordering::Relaxed) >= limit {
                        over.store(true, Ordering::Relaxed);
                        flag.store(true, Ordering::Relaxed);
                        return;
                    }
                    if let Some(monitor) = &monitor {
                        monitor.add_charts(1);
                    }
                }
                if let Some(monitor) = &monitor {
                    monitor.poll();
                    if monitor.is_cancelled() {
                        flag.store(true, Ordering::Relaxed);
                    }
                    // the poll can be a progress display that took long: the cap again,
                    // before the chart is built (which is then not one of the run's charts)
                    if cap.is_some_and(|cap| started.elapsed() >= cap) {
                        if step {
                            built.fetch_sub(1, Ordering::Relaxed);
                        }
                        timed_out.store(true, Ordering::Relaxed);
                        flag.store(true, Ordering::Relaxed);
                    }
                }
            })
        };
        let timer = match cap {
            Some(cap) if timer => Some(Timer::arm(cap, flag, timed_out.clone())?),
            _ => None,
        };
        Ok(RunControl {
            context: RunContext {
                cancellation,
                progress: Some(progress),
            },
            built,
            over,
            timed_out,
            monitor,
            limit,
            started,
            cap,
            _timer: timer,
        })
    }

    /// Whether the wall-clock cap has passed now; if so the run is marked as stopped at its
    /// cap ([`RunControl::timed_out`]) and cancelled. Asked before a run that came back
    /// complete is accepted: without a timer thread nothing stops the last chart of a run,
    /// and the callback's own checks come before it.
    pub(super) fn expired(&self) -> bool {
        let expired = self.cap.is_some_and(|cap| self.started.elapsed() >= cap);
        if expired {
            self.timed_out.store(true, Ordering::Relaxed);
            self.context.cancellation.flag().store(true, Ordering::Relaxed);
        }
        expired
    }

    /// A check of the wall-clock cap and of the monitor between two stages of the run that
    /// RustFlow does not announce: what the progress callback does with an event, then the
    /// cancellation.
    pub(super) fn poll(context: &RunContext, stage: &str) -> Result<()> {
        if let Some(progress) = &context.progress {
            progress(Progress::Stage { name: stage.into() });
        }
        Ok(context.cancellation.check()?)
    }

    /// The charts built so far (at most the limit).
    pub(super) fn charts(&self) -> usize {
        self.built.load(Ordering::Relaxed).min(self.limit)
    }

    /// Whether the run was stopped for its chart limit.
    pub(super) fn over(&self) -> bool {
        self.over.load(Ordering::Relaxed)
    }

    /// Whether the run was stopped at its wall-clock cap: by the check before a chart or by
    /// the timer thread.
    pub(super) fn timed_out(&self) -> bool {
        self.timed_out.load(Ordering::Relaxed)
    }

    /// Whether the calling thread's monitor was cancelled.
    pub(super) fn cancelled(&self) -> bool {
        self.monitor.as_ref().is_some_and(crate::progress::Monitor::is_cancelled)
    }
}

/// The error of a transport stopped by a cancelled monitor.
pub(super) fn cancelled_transport() -> Error {
    Error::Cancelled("the transport of the master integrals was cancelled".into())
}

/// The timer thread of a wall-clock cap: it waits until the cap or until the guard is
/// dropped (the transport ended), whichever comes first, and at the cap sets the run's
/// cancellation flag and the mark that tells why.
struct Timer {
    _stop: std::sync::mpsc::Sender<()>,
}

impl Timer {
    fn arm(cap: Duration, flag: Arc<AtomicBool>, timed_out: Arc<AtomicBool>) -> Result<Timer> {
        let (stop, wait) = std::sync::mpsc::channel::<()>();
        std::thread::Builder::new()
            .name("pp_hj-qcd-deadline".into())
            .spawn(move || {
                if let Err(std::sync::mpsc::RecvTimeoutError::Timeout) = wait.recv_timeout(cap) {
                    timed_out.store(true, Ordering::Relaxed);
                    flag.store(true, Ordering::Relaxed);
                }
            })?;
        Ok(Timer { _stop: stop })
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
    /// release in `$PP_HJ_CACHE_DIR/qcd`, then the shipped subset in the source tree or,
    /// with the cargo feature `embedded-qcd-bank`, inside the library). Per system and grid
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
    /// The budget of every transport ([`TransportBudget`]; the default is the kernel's,
    /// [`QcdTransport::default_budget`] gives that of either transport).
    pub budget: TransportBudget,
    /// The accuracy of every transport's own error relative to `max(1, |coefficient|)`
    /// ([`DEFAULT_TRANSPORT_TARGET`], [`TransportJob::target`]); the kernel chooses its
    /// working precision from it and from the source's errors.
    pub transport_target: f64,
    /// Grown layers whose QCD records (`<layer>/qcd/<system>-<mass>.pphj`) are searched
    /// after the banks above; their records below the grid's standard of accuracy are
    /// ignored ([`super::grow`]). None by default; the `Calculator` adds the grid's
    /// (`<grid>/grown`, [`super::banks::default_grown_layers`]) when it uses the default banks.
    pub grown: Vec<PathBuf>,
    /// Keep transported vectors as records of a grown layer ([`super::grow`]; off by
    /// default).
    pub growth: Option<GrowthOptions>,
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
            transport_target: DEFAULT_TRANSPORT_TARGET,
            grown: Vec::new(),
            growth: None,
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
        /// The digits that the transport's own error was held to
        /// ([`TransportOutcome::digits`]).
        digits: u32,
        /// The transport's own largest error relative to `max(1, |coefficient|)`
        /// ([`TransportOutcome::relative_error`]); the vector's errors also hold the
        /// source's errors carried along the path.
        own_error: f64,
        /// The Taylor charts of the transport (its deterministic work).
        charts: ChartCounts,
        /// Whether the transport's own error met its target ([`TransportOutcome::target_met`]).
        target_met: bool,
        /// Notes of the transport (repetitions at a higher precision).
        notes: Vec<String>,
        /// The loci the path passed through complex kinematics, each with the side of its
        /// `+i0` prescription (empty for a real path).
        #[serde(skip_serializing_if = "Vec::is_empty")]
        complex: Vec<String>,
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
    /// Whether it came from a record of a grown layer (a node of it, or transported from
    /// it; [`super::grow`]).
    pub grown: bool,
}

/// One transport: boundary values at `start`, with their errors, carried along straight
/// segments through `path` (waypoints, then the destination).
pub struct TransportJob<'a> {
    /// The basis.
    pub system: System,
    /// The grid mass of the source bank (sets the precision of the general route).
    pub mass: Mass,
    /// The source point `(pp4, s, t)`.
    pub start: &'a [Rational; 3],
    /// `values[k][i]`: `eps^k` coefficient of master `i` at the start, on the physical
    /// (principal) root sheets.
    pub values: &'a [Vec<Complex<Float>>],
    /// `errors[k][i]`: the absolute error of `values[k][i]` (the source record's per
    /// coefficient; finite, not negative).
    pub errors: &'a [Vec<f64>],
    /// The points after the start: waypoints, then the destination (their real parts).
    pub path: &'a [[Rational; 3]],
    /// The imaginary parts of the points of `path`: empty for a real path; otherwise one per
    /// point, zero for the destination (a path through complex kinematics,
    /// [`super::singular::SourcePlan::imaginary`]).
    pub imaginary: &'a [[Rational; 3]],
    /// The budget of the transport: an implementation stops with [`Error::Budget`] when it
    /// would build more charts (or its own deterministic unit of work) than
    /// [`TransportJob::chart_limit`], or run beyond `budget.seconds`.
    pub budget: TransportBudget,
    /// The accuracy that the transport's own error should reach, relative to
    /// `max(1, |coefficient|)` ([`EngineOptions::transport_target`]): the kernel chooses its
    /// working precision from it and from `errors`; the general route has fixed digits.
    pub target: f64,
}

impl TransportJob<'_> {
    /// Check that the errors have the shape of the values and are finite and not negative.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] otherwise.
    pub fn check(&self) -> Result<()> {
        let shape = self.errors.len() == self.values.len()
            && self.errors.iter().zip(self.values).all(|(e, v)| e.len() == v.len());
        if !shape {
            return Err(Error::InvalidInput("a transport's source errors need the shape of its values".into()));
        }
        if self.errors.iter().flatten().any(|e| !(e.is_finite() && *e >= 0.0)) {
            return Err(Error::InvalidInput("a transport's source errors must be finite and not negative".into()));
        }
        if !self.imaginary.is_empty()
            && (self.imaginary.len() != self.path.len()
                || self.imaginary.last().is_some_and(|last| last.iter().any(|x| !x.is_zero())))
        {
            return Err(Error::InvalidInput(
                "the imaginary parts of a transport's path need one per point, and the destination is real".into(),
            ));
        }
        Ok(())
    }

    /// Whether the path leaves the real section.
    pub fn is_complex(&self) -> bool {
        self.imaginary.iter().flatten().any(|x| !x.is_zero())
    }

    /// The Taylor charts this job may build: [`TransportBudget::charts_for`] the system, times
    /// one plus the number of complex points of its path (each bridge of a path through
    /// complex kinematics adds two segments next to a locus, about a transport's worth of
    /// charts; a real path keeps the budget as it is).
    pub fn chart_limit(&self) -> usize {
        let bridges = self.imaginary.iter().filter(|p| p.iter().any(|x| !x.is_zero())).count();
        self.budget.charts_for(self.system).saturating_mul(1 + bridges)
    }
}

/// The result of a [`TransportJob`].
#[derive(Clone, Debug)]
pub struct TransportOutcome {
    /// `values[k][i]` at the destination.
    pub values: Vec<Vec<Complex<Float>>>,
    /// `errors[k][i]`: the absolute error estimate of `values[k][i]`: the source's errors
    /// carried along the path plus the transport's own error.
    pub errors: Vec<Vec<f64>>,
    /// The transport's own largest error (truncation and rounding, without the source's
    /// errors) relative to `max(1, |coefficient|)`.
    pub relative_error: f64,
    /// The digits that the transport's own error was held to (its target).
    pub digits: u32,
    /// Whether the transport's own error met that target. A transport that misses it
    /// (its repetitions at more digits exhausted, or stopped by the budget after an
    /// attempt had finished) returns that attempt's values with their honest errors, the
    /// miss included, and says so in [`Self::notes`].
    pub target_met: bool,
    /// Stage timings, summed over the segments.
    pub seconds: StageSeconds,
    /// Seconds spent building the transport's system or kernel (zero once built).
    pub route_seconds: f64,
    /// Working precision in bits.
    pub bits: u32,
    /// The Taylor charts built and the steps proposed (the deterministic measure of the
    /// work).
    pub charts: ChartCounts,
    /// Notes (repetitions at a higher precision).
    pub notes: Vec<String>,
}

/// A transport of the QCD masters along straight segments. The engine chooses sources and
/// paths; an implementation carries the values and their errors.
pub trait MasterTransport: Send + Sync {
    /// A short name for reports.
    fn name(&self) -> &'static str;

    /// Whether [`MasterTransport::transport`] uses Symbolica's symbolic kernel (then it is
    /// subject to the one-thread rule without a licence, [`crate::symbolic_guard`]).
    fn uses_symbolic_kernel(&self) -> bool;

    /// The budget this transport is sized for ([`QcdTransport::default_budget`]; by default
    /// the kernel's, [`TransportBudget::default`]): for messages.
    fn default_budget(&self) -> TransportBudget {
        TransportBudget::default()
    }

    /// Carry `job.values` with their errors `job.errors` from `job.start` along `job.path`
    /// within `job.budget` (module documentation, "Another transport").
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

/// A route, built on first use by the first transport that needs it (the others wait for
/// it).
type RouteSlot = Arc<Mutex<Option<Arc<GeneralRoute>>>>;

/// The routes of the process: for each system the route in all three coordinates and the
/// routes at the two mass ratios of the grid ([`Mass::pp4`]), six at most. A route is the
/// differential equations of its system as RustFlow takes them (with `pp4` substituted or
/// not), in symbols of a namespace of the routes' own ([`GeneralRoute::new`]): nothing of
/// it belongs to the transport that prepared it, whose settings ([`FlowSettings`]) are read
/// at every transport, and it is not changed once it is built. Every
/// [`GeneralRouteTransport`] of the process uses the same ones, as every
/// [`KernelTransport`] uses the process's kernels.
static SHARED_ROUTES: LazyLock<Mutex<HashMap<RouteKey, RouteSlot>>> = LazyLock::new(|| Mutex::new(HashMap::new()));

/// RustFlow's general route as a [`MasterTransport`] ([`GeneralRoute`]), for validation: a
/// route per system and fixed mass ratio (built once, about half a minute for the two-loop
/// system); segments at a fixed `pp4` use the route with `pp4` substituted, others the
/// route in all three coordinates. The routes in all three coordinates and those at the
/// grid's two mass ratios ([`Mass::pp4`]) are the process's, six at most, built once for
/// all calculators: a route is the differential equations of its system as RustFlow takes
/// them, nothing of it belongs to the transport that prepared it, and it is not changed
/// once it is built. The engine asks for no other: its sources are records of the banks,
/// which are at the grid's mass ratios. A route at another fixed mass ratio (a job given to
/// the transport directly, from a source at a mass ratio of its own) stays with this
/// transport, since the number of such ratios has no bound. A segment whose compilation
/// fails in the pole-root finding is retried with 30 more guard digits (twice at most).
///
/// The general route transports the values only. The source's errors are carried along
/// the same segments by the kernel's propagators ([`KernelTransport`] at 30 + 10 digits:
/// one to forty seconds, next to the general route's minutes), and the general route's own
/// error, `10^(1 - digits)` of each master's scale, is added. The kernel's errors bound
/// those of its own values, which differ from the general route's by the two transports'
/// own errors; the kernel's own error is part of what is added.
pub struct GeneralRouteTransport {
    /// The routes of this transport alone: those at a fixed mass ratio that is not the
    /// grid's.
    routes: Mutex<HashMap<RouteKey, RouteSlot>>,
    overrides: Mutex<HashMap<(System, Mass), FlowSettings>>,
    /// The settings of the kernel that carries the source's errors along the segments (the
    /// kernel is the process's).
    errors: KernelTransport,
}

impl Default for GeneralRouteTransport {
    fn default() -> Self {
        Self::new()
    }
}

impl std::fmt::Debug for GeneralRouteTransport {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        // its own routes: those of the process are not this transport's
        let routes = self.routes.lock().map(|r| r.len()).unwrap_or(0);
        f.debug_struct("GeneralRouteTransport").field("routes", &routes).finish()
    }
}

impl GeneralRouteTransport {
    /// A transport with the default settings ([`FlowSettings::default_for`]).
    pub fn new() -> Self {
        Self::with_workers(KernelSettings::default().workers)
    }

    /// A transport with the default settings whose error-carrying kernel is built on
    /// `workers` threads (with a Symbolica licence).
    pub fn with_workers(workers: usize) -> Self {
        GeneralRouteTransport {
            routes: Mutex::new(HashMap::new()),
            overrides: Mutex::new(HashMap::new()),
            errors: KernelTransport::new(KernelSettings {
                workers: workers.max(1),
                ..KernelSettings::with_digits(30)
            }),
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

    /// The route of a system, built on first use; returns it and the seconds spent building
    /// (zero for a route that was there, whichever transport of the process built it). A
    /// route in all three coordinates or at a mass ratio of the grid is the process's
    /// ([`SHARED_ROUTES`]); a build that fails leaves nothing behind, and the next transport
    /// that needs the route builds it.
    ///
    /// The construction (half a minute to a minute for the two-loop system) is a set-up
    /// stage, announced to the monitor of this thread before the slot of the route is
    /// locked for it: the announcement calls a progress display, which must not run under
    /// that lock ([`super::kernel::KernelTransport`] does the same for the kernels). A call
    /// that finds the route being built, by this calculator or by another, waits for it and
    /// stops when it is cancelled.
    fn route(&self, system: System, fixed: Option<Rational>) -> Result<(Arc<GeneralRoute>, f64)> {
        let at = match &fixed {
            None => RouteMass::Coordinate,
            Some(pp4) => Mass::of_pp4(pp4).map_or(RouteMass::Other, RouteMass::Grid),
        };
        let slot = {
            let routes = if at.shared() { &*SHARED_ROUTES } else { &self.routes };
            let mut routes = routes.lock().unwrap_or_else(|e| e.into_inner());
            routes
                .entry((system, fixed.clone()))
                .or_insert_with(|| Arc::new(Mutex::new(None)))
                .clone()
        };
        if let Some(route) = crate::progress::lock(&slot)?.as_ref() {
            return Ok((route.clone(), 0.0));
        }
        let loops = if system == System::TwoLoop { 2 } else { 1 };
        let stage = crate::progress::begin_setup(crate::setup::general_route(loops, at));
        let built = (|| {
            // a cancellation that came with the announcement stops the call before the
            // construction, which cannot be interrupted
            stage.check()?;
            let mut guard = crate::progress::lock(&slot)?;
            if let Some(route) = guard.as_ref() {
                return Ok((route.clone(), 0.0, false));
            }
            let clock = Instant::now();
            let route = Arc::new(match &fixed {
                Some(pp4) => GeneralRoute::at_mass_ratio(system, pp4)?,
                None => GeneralRoute::new(system)?,
            });
            *guard = Some(route.clone());
            Ok((route, clock.elapsed().as_secs_f64(), true))
        })();
        stage.end(matches!(built, Ok((_, _, true))));
        built.map(|(route, seconds, _)| (route, seconds))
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

    fn default_budget(&self) -> TransportBudget {
        TransportBudget::general_route()
    }

    fn transport(&self, job: &TransportJob<'_>) -> Result<TransportOutcome> {
        job.budget.validate()?;
        job.check()?;
        crate::progress::check()?;
        // the source's errors along the same segments, before the general route's minutes,
        // within the job's budget: its own count of charts (a kernel chart is not a chart of
        // the general route; at least the kernel's default) and the job's wall-clock cap,
        // which the general route then shares (it gets what remains)
        let clock = Instant::now();
        let carried = self
            .errors
            .transport(&TransportJob {
                budget: TransportBudget {
                    charts: job.budget.charts.max(DEFAULT_TRANSPORT_CHARTS),
                    seconds: job.budget.seconds,
                },
                ..*job
            })
            .map_err(|error| match error {
                Error::Budget(detail) => Error::Budget(format!(
                    "the kernel that carries the source's errors along the general route's path did not reach its end: \
                     {detail}"
                )),
                other => other,
            })?;
        // what remains of the cap: positive or infinite (the budget is validated). Building the
        // error kernel, once per process, is not part of a transport's cap
        // ([`TransportBudget::seconds`]), here as for the kernel's own transports.
        let remaining = job.budget.seconds - (clock.elapsed().as_secs_f64() - carried.route_seconds).max(0.0);
        if remaining <= 0.0 {
            return Err(Error::Budget(format!(
                "the transport reached its wall-clock cap of {} s while the kernel carried the source's errors, \
                 before the general route started",
                job.budget.seconds_text()
            )));
        }
        let fixed = job.path.iter().all(|p| p[0] == job.start[0]) && job.imaginary.iter().all(|p| p[0].is_zero());
        let (route, route_seconds) = self.route(job.system, fixed.then(|| job.start[0].clone()))?;
        let mut settings = self.settings(job.system, job.mass);
        let mut notes = Vec::new();
        let limit = job.chart_limit();
        // RustFlow announces every chart it is about to build (a progress event, then a
        // cancellation check before the chart): the count over every segment and attempt,
        // and a cancellation once it would exceed the limit or the monitor is cancelled
        let control = RunControl::new(limit, remaining)?;
        let context = &control.context;
        let exhausted = |error: Option<&Error>| -> Option<Error> {
            let charts = control.charts();
            let elapsed = clock.elapsed().as_secs_f64();
            if control.over() || error.is_some_and(step_budget_exhausted) {
                Some(Error::Budget(format!(
                    "the transport built its {limit} Taylor chart{} in {elapsed:.0} s without reaching the end of \
                     the path",
                    if limit == 1 { "" } else { "s" }
                )))
            } else if control.timed_out() {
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
            let transported = if job.is_complex() {
                route.transport_complex_path(job.start, job.values, job.path, job.imaginary, &flow, context)
            } else {
                route.transport_path(job.start, job.values, job.path, &flow, context)
            };
            // a path that was completed after the cap is not accepted: without a timer thread
            // nothing stops its last chart, and its last stage is not followed by a check
            let transported = match transported {
                Ok(_) if control.expired() => Err(Error::Budget("the wall-clock cap passed before the end of the path".into())),
                other => other,
            };
            match transported {
                Ok(done) => {
                    // the general route's own error on each master's scale, and the
                    // source's errors as the kernel carried them
                    let tau = 10f64.powi(1 - settings.digits as i32);
                    let masters = done.values.first().map_or(0, Vec::len);
                    let scales: Vec<f64> = (0..masters)
                        .map(|i| done.values.iter().map(|row| magnitude(&row[i])).fold(0.0, f64::max))
                        .collect();
                    let own: Vec<Vec<f64>> = done.values.iter().map(|row| (0..row.len()).map(|i| tau * scales[i]).collect()).collect();
                    let errors = own
                        .iter()
                        .zip(&carried.errors)
                        .map(|(own, carried)| own.iter().zip(carried).map(|(a, b)| a + b).collect())
                        .collect();
                    notes.extend(carried.notes.iter().map(|note| format!("the kernel that carries the errors: {note}")));
                    return Ok(TransportOutcome {
                        relative_error: super::kernel::relative_to_unit(&done.values, &own),
                        errors,
                        digits: settings.digits,
                        values: done.values,
                        seconds: done.seconds,
                        route_seconds: route_seconds + carried.route_seconds,
                        bits: done.bits,
                        charts: done.charts,
                        // the general route has fixed digits; the error kernel's miss, if
                        // any, is in its errors and notes
                        target_met: carried.target_met,
                        notes,
                    });
                }
                Err(error) => {
                    if control.cancelled() {
                        return Err(cancelled_transport());
                    }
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
    /// Whether the file is a grown layer's.
    grown: bool,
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
            grown: false,
            file,
            pp4,
            rows,
        })
    }

    /// Open a grown layer's bank: only its records at the grid mass ratio that meet the
    /// grid's standard of accuracy ([`crate::grids::qcd_standard`]) are indexed.
    fn open_grown(path: &Path, system: System, mass: Mass) -> Result<IndexedBank> {
        let mut file = BankFile::open(path)?;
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
        let standard = crate::grids::qcd_standard(system, mass);
        let pp4 = mass.pp4();
        file.index.retain(|entry| entry.head.verified_digits >= standard && entry.head.point[0] == pp4);
        let mut rows: BTreeMap<u64, Vec<(f64, usize)>> = BTreeMap::new();
        for (index, entry) in file.index.iter().enumerate() {
            let s = entry.head.point[1].to_f64();
            if s > 0.0 {
                rows.entry(s.to_bits()).or_default().push((entry.head.point[2].to_f64(), index));
            }
        }
        Ok(IndexedBank { name: path.display().to_string(), grown: true, file, pp4, rows })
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

/// The banks to use: all, or with `official_only` those not of a grown layer.
fn usable(banks: Arc<Vec<Arc<IndexedBank>>>, official_only: bool) -> Arc<Vec<Arc<IndexedBank>>> {
    if official_only && banks.iter().any(|b| b.grown) {
        Arc::new(banks.iter().filter(|b| !b.grown).cloned().collect())
    } else {
        banks
    }
}

/// Check a record read from a grown layer before it is used: its accuracy claim holds and
/// it is at the grid's standard (the layer may have been changed since it was written).
fn check_grown(record: &Record, bank: &str) -> Result<()> {
    crate::cache::v2::validate_accuracy(record).map_err(|error| {
        Error::Cache(format!(
            "{bank}: a grown record at (pp4, s, t) = ({}) fails its accuracy claim ({error}); remove the file \
             or install the grown layer again",
            record.point.iter().map(ToString::to_string).collect::<Vec<_>>().join(", ")
        ))
    })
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
        .map(|i| std::array::from_fn(|k| nearest_f64(&record.errors[k][i])))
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

/// The absolute errors `errors[k][i]` of a record's coefficients in binary64, rounded up.
fn record_errors(record: &Record) -> Vec<Vec<f64>> {
    record
        .errors
        .iter()
        .map(|row| {
            row.iter()
                .map(|e| {
                    let x = nearest_f64(e);
                    if x.is_finite() { x * (1.0 + 2.0 * f64::EPSILON) } else { f64::INFINITY }
                })
                .collect()
        })
        .collect()
}

/// The vector at the destination of a transport: its values, and its errors as the
/// transport gives them (the source's errors carried along the path plus its own).
fn transported_vector(point: [Rational; 3], outcome: &TransportOutcome) -> DiffExpVector<Float> {
    let masters = outcome.values.first().map_or(0, Vec::len);
    let values: Vec<[Complex<Float>; ORDERS]> = (0..masters)
        .map(|i| {
            std::array::from_fn(|k| {
                let z = &outcome.values[k][i];
                Complex::new(widen(&z.re), widen(&z.im))
            })
        })
        .collect();
    let errors = (0..masters)
        .map(|i| std::array::from_fn(|k| outcome.errors.get(k).and_then(|row| row.get(i)).copied().unwrap_or(f64::INFINITY)))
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
    /// Waypoints and target (their real parts).
    pub path: Vec<[String; 3]>,
    /// The imaginary parts of the points of `path` for a path through complex kinematics
    /// (empty for a real path).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub imaginary: Vec<[String; 3]>,
    /// The loci a path through complex kinematics passes, with the sides of their `+i0`
    /// prescriptions.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub bridges: Vec<super::singular::Bridge>,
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
                return Ok(SourcePlan::real(index, start, vec![target.clone()], distance));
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
    plan.push_real(target.clone());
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
    /// The transport target ([`EngineOptions::transport_target`]) as binary64 bits
    /// ([`MasterEngine::set_transport_target`]).
    target: AtomicU64,
    cache: Mutex<VectorCache>,
    /// The vectors obtained without the grown layers ([`MasterEngine::vector_official`]).
    official: Mutex<VectorCache>,
    inflight: Mutex<HashMap<VectorRequest, Arc<Mutex<()>>>>,
    /// Requests that failed (not for a missing licence): repeated requests fail at once
    /// instead of repeating a transport ([`MasterEngine::forget_failures`]).
    failures: Mutex<HashMap<VectorRequest, (crate::ErrorKind, String)>>,
    statistics: Mutex<EngineStatistics>,
    /// Growth of the grid ([`EngineOptions::growth`]).
    growth: Option<Growth>,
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
        let target_bits = options.transport_target.to_bits();
        let growth = options.growth.clone().map(Growth::new);
        MasterEngine {
            growth,
            options,
            transport,
            banks: Mutex::new(HashMap::new()),
            stored: Mutex::new(Vec::new()),
            snap: AtomicU64::new(snap_bits),
            target: AtomicU64::new(target_bits),
            cache: Mutex::new(VectorCache {
                entries: HashMap::new(),
                order: VecDeque::new(),
                capacity,
                base: capacity,
            }),
            official: Mutex::new(VectorCache {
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

    /// The accuracy of every transport's own error relative to `max(1, |coefficient|)`
    /// ([`EngineOptions::transport_target`]).
    pub fn transport_target(&self) -> f64 {
        f64::from_bits(self.target.load(Ordering::Relaxed))
    }

    /// Set the transport target ([`EngineOptions::transport_target`]); when it changes, the
    /// vectors and failures kept are forgotten.
    pub fn set_transport_target(&self, target: f64) {
        if self.target.swap(target.to_bits(), Ordering::Relaxed) != target.to_bits() {
            self.forget();
        }
    }

    /// Forget the vectors and failures kept.
    fn forget(&self) {
        for cache in [&self.cache, &self.official] {
            let mut cache = cache.lock().unwrap_or_else(|e| e.into_inner());
            cache.entries.clear();
            cache.order.clear();
        }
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

    /// An engine over the default bank directories with RustFlow's single-pass kernel.
    pub fn with_defaults() -> MasterEngine {
        MasterEngine::new(EngineOptions::default(), Arc::new(KernelTransport::default()))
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

    /// Open the banks of the options for a system and grid mass: the official ones, then
    /// those of the grown layers.
    fn open_paths(&self, system: System, mass: Mass) -> Result<Vec<Arc<IndexedBank>>> {
        let mut out: Vec<Arc<IndexedBank>> = self
            .bank_paths(system, mass)
            .iter()
            .map(|path| IndexedBank::open(path, system, mass).map(Arc::new))
            .collect::<Result<_>>()?;
        out.extend(self.open_grown(system, mass)?);
        Ok(out)
    }

    /// The commit locks of the grids whose banks the options name (the parents of the bank
    /// directories and grown layers that are grids), held shared while banks are opened; an
    /// error for a grid whose installation was interrupted ([`crate::grids::reading`]).
    fn pin_grids(&self) -> Result<Vec<std::fs::File>> {
        let mut roots: Vec<&Path> = Vec::new();
        for directory in self.options.directories.iter().chain(&self.options.grown) {
            if let Some(parent) = directory.parent()
                && parent.join(crate::grids::WORK).is_dir()
                && !roots.contains(&parent)
            {
                roots.push(parent);
            }
        }
        let mut locks = Vec::new();
        for root in roots {
            locks.extend(crate::grids::reading(root)?);
        }
        Ok(locks)
    }

    /// The banks of the grown layers for a system and grid mass ([`EngineOptions::grown`]).
    pub fn grown_paths(&self, system: System, mass: Mass) -> Vec<PathBuf> {
        let mut out = Vec::new();
        for layer in &self.options.grown {
            let path = crate::grids::grown::qcd_path(layer, system, mass);
            if path.is_file() && !out.contains(&path) {
                out.push(path);
            }
        }
        out
    }

    fn open_grown(&self, system: System, mass: Mass) -> Result<Vec<Arc<IndexedBank>>> {
        self.grown_paths(system, mass)
            .iter()
            .map(|path| IndexedBank::open_grown(path, system, mass).map(Arc::new))
            .collect()
    }

    /// Write the records that growth kept into the grown layer ([`super::grow`]) and use
    /// them from now on. Returns what was written (empty without growth).
    ///
    /// # Errors
    /// As [`Growth::flush`]; the records then stay waiting.
    pub fn flush_growth(&self) -> Result<Vec<(System, Mass, crate::grids::grown::QcdMerge)>> {
        let Some(growth) = &self.growth else {
            return Ok(Vec::new());
        };
        let merged = growth.flush()?;
        for (system, mass, _) in &merged {
            let slot = self.slot(*system, *mass);
            let mut guard = slot.lock().unwrap_or_else(|e| e.into_inner());
            if let Some(open) = guard.as_ref() {
                let mut list: Vec<Arc<IndexedBank>> = open.iter().filter(|b| !b.grown).cloned().collect();
                list.extend(self.open_grown(*system, *mass)?);
                *guard = Some(Arc::new(list));
            }
        }
        Ok(merged)
    }

    /// What growth did so far (`None` without growth).
    pub fn growth_statistics(&self) -> Option<GrowthStatistics> {
        self.growth.as_ref().map(Growth::statistics)
    }

    /// Records that growth kept and has not written yet.
    pub fn growth_pending(&self) -> usize {
        self.growth.as_ref().map_or(0, Growth::pending)
    }

    /// The opened banks of a system and grid mass, with the seconds spent opening them.
    fn banks(&self, system: System, mass: Mass) -> Result<(Arc<Vec<Arc<IndexedBank>>>, f64)> {
        let slot = self.slot(system, mass);
        let mut guard = slot.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(banks) = guard.as_ref() {
            return Ok((banks.clone(), 0.0));
        }
        let clock = Instant::now();
        // not in the middle of an installation's switch of a grid the banks belong to
        let _reading = self.pin_grids()?;
        let paths = self.bank_paths(system, mass);
        if paths.is_empty() && self.grown_paths(system, mass).is_empty() {
            let searched: Vec<String> = self
                .options
                .files
                .iter()
                .chain(&self.options.directories)
                .map(|p| p.display().to_string())
                .collect();
            return Err(Error::MissingBank(format!(
                "no {} bank of the {} grid mass ({}-{}.pphj) in {}; {}",
                system,
                mass.name(),
                system.name(),
                mass.name(),
                if searched.is_empty() { "no directory".to_string() } else { searched.join(", ") },
                crate::grids::install_hint()
            )));
        }
        let mut opened = paths
            .iter()
            .map(|path| IndexedBank::open(path, system, mass).map(Arc::new))
            .collect::<Result<Vec<_>>>()?;
        opened.extend(self.open_grown(system, mass)?);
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
        self.snap_target_with(request, false)
    }

    /// [`Self::snap_target`], with `official_only` without the grown layers (as
    /// [`Self::vector_official`] serves the request).
    pub fn snap_target_with(&self, request: &VectorRequest, official_only: bool) -> Option<([Rational; 3], f64)> {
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
        let cache = if official_only { &self.official } else { &self.cache };
        if let Some(found) = cache.lock().unwrap_or_else(|e| e.into_inner()).near(request, self.snap()) {
            return Some(found);
        }
        let (banks, _) = self.banks(request.system, request.mass).ok()?;
        let banks = usable(banks, official_only);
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
                    imaginary: Vec::new(),
                    bridges: Vec::new(),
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
                imaginary: Vec::new(),
                bridges: Vec::new(),
                distance: 0.0,
                node: true,
                crossed,
            });
        }
        let (plan, mass, banks, crossed) = self.plan_either(request, banks, false)?;
        Ok(PlanReport {
            bank: banks[plan.part].name.clone(),
            mass,
            record: plan.plan.source,
            start: text_point(&plan.plan.start),
            path: plan.plan.path.iter().map(text_point).collect(),
            imaginary: plan.plan.imaginary.iter().map(text_point).collect(),
            bridges: plan.plan.bridges.clone(),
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
        official_only: bool,
    ) -> Result<(Plan, Mass, Arc<Vec<Arc<IndexedBank>>>, bool)> {
        let direct = self.plan_with_fallback(request, banks.clone(), official_only);
        let crossed_request = request.crossed();
        // the crossed target is physical with the target; it is planned only off the
        // singular set (which need not be symmetric under t <-> u)
        let off_set = SingularSet::of(request.system).is_ok_and(|set| set.vanishing(&crossed_request.point).is_empty());
        if !off_set {
            return direct.map(|(plan, mass, banks)| (plan, mass, banks, false));
        }
        let crossed = self.plan_with_fallback(&crossed_request, banks, official_only);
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
        official_only: bool,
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
                let other_banks = usable(other_banks, official_only);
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
        crate::progress::check()?;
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
        // another call may be transporting the same request: wait for it, but stop when
        // this call is cancelled (the slot is released below either way)
        let result = match crate::progress::lock(&slot) {
            Err(error) => Err(error),
            Ok(_busy) => {
                let failed = self.failure_near(request);
                let hit = self.cache.lock().unwrap_or_else(|e| e.into_inner()).get(request);
                if let Some(hit) = hit {
                    self.statistics.lock().unwrap_or_else(|e| e.into_inner()).cached += 1;
                    Ok(hit)
                } else if let Some((kind, message)) = failed {
                    Err(kind.with_message(message))
                } else {
                    match self.compute(request, false) {
                        Ok(vector) => {
                            let vector = Arc::new(vector);
                            self.cache
                                .lock()
                                .unwrap_or_else(|e| e.into_inner())
                                .insert(request.clone(), vector.clone());
                            Ok(vector)
                        }
                        Err(error) => {
                            // a missing licence and a cancellation say nothing about the request
                            if !crate::symbolic_guard::is_licence_error(&error) && !crate::progress::is_cancellation(&error) {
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
            }
        };
        let mut inflight = self.inflight.lock().unwrap_or_else(|e| e.into_inner());
        if Arc::strong_count(&slot) <= 2 {
            inflight.remove(request);
        }
        result
    }

    /// Whether [`Self::vector`] would transport for `request` now (nothing cached or
    /// remembered for it, no given vector or bank node at the target or at the crossed
    /// target, a target the region policy admits), for the announcements of progress
    /// reports ([`crate::progress`]). Opens the banks; `false` where it cannot tell.
    pub fn will_transport(&self, request: &VectorRequest) -> bool {
        if self.cache.lock().unwrap_or_else(|e| e.into_inner()).get(request).is_some()
            || self.failure_near(request).is_some()
            || self.check_target(request).is_err()
        {
            return false;
        }
        let crossed = request.crossed();
        if self.find_stored_index(request).is_some() || self.find_stored_index(&crossed).is_some() {
            return false;
        }
        let Ok((banks, _)) = self.banks_or_stored_error(request) else {
            return false;
        };
        if self.find_node(&banks, &request.point).is_some() || self.find_node(&banks, &crossed.point).is_some() {
            return false;
        }
        match self.options.region {
            RegionPolicy::NodesOnly => false,
            RegionPolicy::GridRange => in_grid_range(&request.point),
            RegionPolicy::Anywhere => true,
        }
    }

    /// The vector of a request from the official banks only, without the grown layers (and
    /// without the vectors kept from requests served with them): what the engine serves
    /// without growth. A kept vector that came from the official banks is reused; the others
    /// are kept in a cache of their own; failures are not remembered.
    ///
    /// # Errors
    /// As [`Self::vector`].
    pub fn vector_official(&self, request: &VectorRequest) -> Result<Arc<MasterVector>> {
        self.options.budget.validate()?;
        crate::progress::check()?;
        if let Some(hit) = self.official.lock().unwrap_or_else(|e| e.into_inner()).get(request) {
            return Ok(hit);
        }
        // a vector the engine obtained from the official banks already serves as it is
        let kept = self.cache.lock().unwrap_or_else(|e| e.into_inner()).get(request).filter(|hit| !hit.grown);
        let vector = match kept {
            Some(hit) => hit,
            None => Arc::new(self.compute(request, true)?),
        };
        self.official
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .insert(request.clone(), vector.clone());
        Ok(vector)
    }

    /// Whether a grown layer of the options holds QCD records ([`EngineOptions::grown`]).
    pub fn has_grown(&self) -> bool {
        self.options.grown.iter().any(|layer| !crate::grids::grown::qcd_files(layer).is_empty())
    }

    /// The vectors of several requests: in parallel on `pool` (or rayon's global pool) when
    /// the transport may run on several threads, else one after the other on this thread.
    pub fn vectors(&self, requests: &[VectorRequest], pool: Option<&rayon::ThreadPool>) -> Vec<Result<Arc<MasterVector>>> {
        self.vectors_with(requests, pool, false)
    }

    /// [`Self::vectors`], with `official_only` through [`Self::vector_official`].
    pub fn vectors_with(
        &self,
        requests: &[VectorRequest],
        pool: Option<&rayon::ThreadPool>,
        official_only: bool,
    ) -> Vec<Result<Arc<MasterVector>>> {
        let one = |r: &VectorRequest| if official_only { self.vector_official(r) } else { self.vector(r) };
        // on a platform without threads rayon's global pool would become the calling thread
        let parallel = crate::platform::THREADS
            && (!self.transport.uses_symbolic_kernel() || crate::symbolic_guard::is_licensed());
        if !parallel || requests.len() <= 1 {
            return requests.iter().map(one).collect();
        }
        let monitor = crate::progress::current();
        let run = || {
            requests
                .par_iter()
                .map(|r| crate::progress::scoped(monitor.as_ref(), || one(r)))
                .collect()
        };
        match pool {
            Some(pool) => pool.install(run),
            None => run(),
        }
    }

    fn compute(&self, request: &VectorRequest, official_only: bool) -> Result<MasterVector> {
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
                    grown: false,
                });
            }
        }
        let (banks, open) = self.banks_or_stored_error(request)?;
        let banks = usable(banks, official_only);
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
            if bank.grown {
                check_grown(&record, &bank.name)?;
            }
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
                grown: bank.grown,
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
        let (plan, mass, banks, crossed) = self.plan_either(request, banks, official_only)?;
        seconds.plan = clock.elapsed().as_secs_f64();
        let bank = &banks[plan.part];
        let clock = Instant::now();
        let record = bank.file.record(plan.plan.source)?;
        if bank.grown {
            check_grown(&record, &bank.name)?;
        }
        let source = vector_of_record(&record, bank.file.layout.leading)?;
        let values: Vec<Vec<Complex<Float>>> = (0..ORDERS)
            .map(|k| source.values.iter().map(|series| series[k].clone()).collect())
            .collect();
        let errors = record_errors(&record);
        seconds.convert = clock.elapsed().as_secs_f64();
        let finished = || crate::progress::report(|monitor| monitor.transports_done(1));
        let outcome = self
            .transport
            .transport(&TransportJob {
                system: request.system,
                mass,
                start: &plan.plan.start,
                values: &values,
                errors: &errors,
                path: &plan.plan.path,
                imaginary: &plan.plan.imaginary,
                budget: self.options.budget,
                target: self.transport_target(),
            })
            .inspect(|_| finished())
            .map_err(|error| {
                if !crate::progress::is_cancellation(&error) {
                    finished();
                }
                let destination = if crossed { &crossed_request.point } else { &request.point };
                self.transport_failure(request, &bank.name, mass, &plan.plan, destination, crossed, error)
            })?;
        seconds.transport = outcome.seconds.clone();
        seconds.route = outcome.route_seconds;
        let segments = plan.plan.path.len();
        let destination = if crossed { crossed_request.point.clone() } else { request.point.clone() };
        if let Some(growth) = &self.growth {
            growth.offer(request.system, &destination, &outcome, self.transport_target(), !plan.plan.bridges.is_empty(), || {
                super::grow::provenance(
                    self.transport.name(),
                    &bank.name,
                    plan.plan.source,
                    &plan.plan.start,
                    &plan.plan.path,
                    &plan.plan.bridges,
                    &outcome,
                )
            });
        }
        let vector = transported_vector(destination, &outcome);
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
                digits: outcome.digits,
                own_error: outcome.relative_error,
                charts: outcome.charts,
                target_met: outcome.target_met,
                notes: outcome.notes,
                complex: plan.plan.bridges.iter().map(ToString::to_string).collect(),
            },
            seconds,
            grown: bank.grown,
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
        if crate::symbolic_guard::is_licence_error(&error)
            || matches!(error, Error::InvalidInput(_) | Error::Cancelled(_))
        {
            return error;
        }
        let (root_s, z) = physical(&request.point);
        let approx = |p: &[Rational; 3]| format!("({:.6}, {:.6}, {:.6})", p[0].to_f64(), p[1].to_f64(), p[2].to_f64());
        let segments = plan.path.len();
        let complex = if plan.bridges.is_empty() {
            String::new()
        } else {
            format!(
                ", through complex kinematics around {}",
                plan.bridges.iter().map(ToString::to_string).collect::<Vec<_>>().join(" and ")
            )
        };
        let what = format!(
            "the {} masters of the {} loop at (sqrt(s)/mH, z) = ({root_s:.6}, {z:.6}) [(pp4, s, t) = {} in units \
             of the loop mass squared]",
            request.system,
            request.mass.name(),
            approx(&request.point)
        );
        let route = format!(
            "plan: {segments} straight segment{} from record {} of {bank} ({} grid mass) at (pp4, s, t) = {} to {}{}{complex} \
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
                let general = self.transport.default_budget() == TransportBudget::general_route();
                let why = if detail.contains("wall-clock cap") {
                    if general {
                        "The wall-clock cap is a safety net, checked between the stages of a segment and before \
                         every chart (an exact stage of a segment, minutes long, is not interrupted, so the cap \
                         can be overrun by one); on a loaded machine raise it"
                    } else {
                        "The wall-clock cap is a safety net, checked before every chart; on a loaded machine \
                         raise it"
                    }
                } else if self.options.budget.charts < self.transport.default_budget().charts {
                    "The chart limit is below the transport's default"
                } else if general {
                    "Points next to the grid's collinear edges (z near 0.005 or 0.995) and outside its range \
                     need far more Taylor charts on the general route than on the kernel (the default transport)"
                } else {
                    "Points far outside the grid's range or next to the singular loci need many Taylor charts"
                };
                Error::Budget(format!(
                    "{what} were not reached within the transport budget: {detail}; {route}. {why}; to try \
                     anyway, {}{}",
                    self.options.budget.how_to_raise(),
                    if plan.bridges.is_empty() {
                        ""
                    } else {
                        " (a path through complex kinematics may build one plus its bridges times as many charts)"
                    }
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
    fn transported_vectors_take_the_transports_errors() {
        let c = |x: f64| Complex::new(Float::with_val(64, x), Float::with_val(64, 0.0));
        // six orders: eps^0 (1, 0.5), eps^1 (-8, 0), zeros above
        let mut values = vec![vec![c(1.0), c(0.5)], vec![c(-8.0), c(0.0)]];
        values.extend((2..ORDERS).map(|_| vec![c(0.0), c(0.0)]));
        let mut errors = vec![vec![1e-20, 3e-25], vec![4e-19, 2e-30]];
        errors.extend((2..ORDERS).map(|k| vec![1e-22 * k as f64, 0.0]));
        let outcome = TransportOutcome {
            values,
            errors: errors.clone(),
            relative_error: 1e-29,
            digits: 30,
            target_met: true,
            seconds: StageSeconds::default(),
            route_seconds: 0.0,
            bits: 149,
            charts: ChartCounts::default(),
            notes: Vec::new(),
        };
        let v = transported_vector([r(12, 23), r(30, 1), r(-10, 1)], &outcome);
        assert_eq!(v.point, [r(30, 1), r(-10, 1), r(12, 23)]);
        // per master and order, as the transport gives them
        for (i, series) in v.errors.iter().enumerate() {
            for (k, e) in series.iter().enumerate() {
                assert_eq!(*e, errors[k][i]);
            }
        }
    }

    #[test]
    fn transports_parse_and_have_their_budgets() {
        assert_eq!(QcdTransport::parse("kernel").unwrap(), QcdTransport::Kernel);
        assert_eq!(QcdTransport::parse("General").unwrap(), QcdTransport::GeneralRoute);
        assert_eq!(QcdTransport::parse("general-route").unwrap(), QcdTransport::GeneralRoute);
        assert!(QcdTransport::parse("fast").is_err());
        assert_eq!(QcdTransport::default(), QcdTransport::Kernel);
        assert_eq!(QcdTransport::Kernel.default_budget(), TransportBudget::default());
        assert_eq!(QcdTransport::GeneralRoute.default_budget().charts, GENERAL_ROUTE_TRANSPORT_CHARTS);
        assert_eq!(QcdTransport::GeneralRoute.default_budget().seconds, GENERAL_ROUTE_TRANSPORT_SECONDS);
        assert_eq!(QcdTransport::GeneralRoute.name(), "general");
        assert_eq!(GeneralRouteTransport::new().default_budget(), TransportBudget::general_route());
        assert_eq!(KernelTransport::default().default_budget(), TransportBudget::default());
    }

    #[test]
    fn source_errors_need_the_shape_of_the_values() {
        let c = |x: f64| Complex::new(Float::with_val(64, x), Float::with_val(64, 0.0));
        let values = vec![vec![c(1.0), c(2.0)]];
        let point = [r(12, 23), r(30, 1), r(-10, 1)];
        let path = [point.clone()];
        let job = |errors: &[Vec<f64>]| {
            TransportJob {
                system: System::OneLoop,
                mass: Mass::Top,
                start: &point,
                values: &values,
                errors,
                path: &path,
                imaginary: &[],
                budget: TransportBudget::default(),
                target: DEFAULT_TRANSPORT_TARGET,
            }
            .check()
            .is_ok()
        };
        assert!(job(&[vec![1e-20, 0.0]]));
        assert!(!job(&[vec![1e-20]]));
        assert!(!job(&[vec![1e-20, -1.0]]));
        assert!(!job(&[vec![f64::NAN, 0.0]]));
        assert!(!job(&[vec![1e-20, 0.0], vec![0.0, 0.0]]));
    }

    /// What RustFlow does with an event: the cancellation first, then the callback.
    fn announce(control: &RunControl) -> bool {
        control.context.emit(Progress::Step { index: 0 }).is_ok()
    }

    #[test]
    fn the_wall_clock_cap_is_seen_before_a_chart_without_a_thread() {
        // no timer thread: the platform without threads
        let control = RunControl::with_timer(8, 0.05, false).unwrap();
        assert!(announce(&control), "the first chart is announced within the cap");
        assert_eq!((control.charts(), control.timed_out(), control.over()), (1, false, false));
        std::thread::sleep(Duration::from_millis(120));
        // nothing set the flag while the chart was built
        assert!(control.context.cancellation.check().is_ok());
        // the announcement of the next chart sees the cap; that chart is not built or counted
        assert!(announce(&control));
        assert!(control.context.cancellation.check().is_err());
        assert_eq!((control.charts(), control.timed_out(), control.over()), (1, true, false));
        assert!(!announce(&control));
        assert_eq!(control.charts(), 1);
    }

    #[test]
    fn the_wall_clock_cap_is_seen_between_stages_without_a_thread() {
        let control = RunControl::with_timer(8, 0.05, false).unwrap();
        assert!(RunControl::poll(&control.context, "pullback").is_ok());
        std::thread::sleep(Duration::from_millis(120));
        assert!(RunControl::poll(&control.context, "pullback").is_err());
        assert_eq!((control.charts(), control.timed_out(), control.over()), (0, true, false));
    }

    #[test]
    fn the_wall_clock_cap_is_seen_after_a_slow_display_without_a_thread() {
        // No timer thread. The monitor's poll (a progress display) takes longer than the cap:
        // the chart it was told of is announced within the cap, but must not be built.
        let monitor = crate::progress::Monitor::new();
        monitor.poll_on_this_thread(Duration::ZERO, |_| {
            std::thread::sleep(Duration::from_millis(120));
            false
        });
        monitor.run(|| {
            let control = RunControl::with_timer(8, 0.05, false).unwrap();
            assert!(announce(&control), "the chart is announced within the cap");
            assert!(control.context.cancellation.check().is_err(), "the cap passed while the display ran");
            // stopped at the cap, and the chart that was not built is not counted
            assert_eq!((control.charts(), control.timed_out(), control.over()), (0, true, false));
            assert!(!control.cancelled(), "the cap, not a cancelled monitor");
        });
        assert_eq!(monitor.snapshot().charts, 1, "the display was told of the chart");
    }

    #[test]
    fn a_run_that_ends_after_its_cap_is_not_accepted() {
        // no timer thread: the last chart of a run is followed by no event, so nothing has
        // looked at the clock when the run comes back complete
        let control = RunControl::with_timer(8, 0.05, false).unwrap();
        assert!(announce(&control));
        assert!(!control.expired(), "within the cap");
        std::thread::sleep(Duration::from_millis(120));
        assert!(control.context.cancellation.check().is_ok() && !control.timed_out());
        assert!(control.expired());
        assert_eq!((control.charts(), control.timed_out(), control.over()), (1, true, false));
        assert!(control.context.cancellation.check().is_err());
        // without a cap a run never expires
        let control = RunControl::with_timer(8, f64::INFINITY, false).unwrap();
        std::thread::sleep(Duration::from_millis(5));
        assert!(!control.expired() && !control.timed_out());
    }

    #[test]
    fn a_timer_that_fires_inside_a_chart_marks_the_cap() {
        // with the timer thread: it sets the flag while a chart is being built, RustFlow's
        // checks inside the chart end the run, and no event reaches the callback any more
        let control = RunControl::with_timer(8, 0.05, true).unwrap();
        assert!(announce(&control));
        assert!(!control.timed_out());
        let waited = Instant::now();
        while control.context.cancellation.check().is_ok() && waited.elapsed() < Duration::from_secs(20) {
            std::thread::sleep(Duration::from_millis(5));
        }
        assert!(control.context.cancellation.check().is_err(), "the timer did not fire");
        // the reason is known although the callback never saw the deadline
        assert_eq!((control.charts(), control.timed_out(), control.over()), (1, true, false));
        assert!(!announce(&control));
    }

    #[test]
    fn the_chart_limit_and_no_cap() {
        let control = RunControl::with_timer(2, f64::INFINITY, crate::platform::THREADS).unwrap();
        assert!(announce(&control) && announce(&control));
        // the third chart is announced, not built
        assert!(announce(&control));
        assert!(control.context.cancellation.check().is_err());
        assert_eq!((control.charts(), control.timed_out(), control.over()), (2, false, true));
        // a cap of zero seconds stops the run at its first event
        let control = RunControl::with_timer(2, 0.0, false).unwrap();
        assert!(announce(&control));
        assert!(control.context.cancellation.check().is_err());
        assert_eq!((control.charts(), control.timed_out(), control.over()), (0, true, false));
    }
}
