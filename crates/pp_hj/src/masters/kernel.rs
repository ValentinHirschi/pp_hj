//! Transport of the QCD masters with RustFlow's single-pass kernel for general algebraic
//! systems ([`AlgebraicKernel`]): [`KernelTransport`], the engine's default
//! [`MasterTransport`].
//!
//! # The kernel
//!
//! The kernel extracts the exact data of a system once (11 to 54 s for the two-loop system,
//! depending on [`KernelSettings::workers`], which a calculator sets to its threads; 0.4 GB; a
//! cancelled monitor stops the construction, [`crate::progress`]), keeps them in the evaluator
//! cache for later processes ([`super::kernel_file`]: 6.9 MB for the two-loop system, 2.9 kB
//! for the one-loop one; a later process reads the two-loop file in about a tenth of a
//! second), and then transports the coefficients of all masters and `eps` orders along a path
//! in one numerical pass. Nothing symbolic happens per segment: the
//! polynomials are restricted to it with integer arithmetic, and the segment is tested
//! exactly for singular points. A two-loop transport takes about 0.3-0.7 s in the bulk of the grid,
//! about 1 s next to its collinear edges and 2-6 s around the thresholds, in the 129 GeV
//! corners and outside the grid (16 digits in double-double arithmetic); changes of the
//! mass ratio are ordinary segments.
//!
//! All of pp_hj's use of the kernel's interface is in this module.
//!
//! # One kernel per system and process
//!
//! The kernel of a system is made once per process, by the first transport that needs it,
//! and every [`KernelTransport`] of the process uses it from then on, whatever calculator
//! it belongs to and whatever thread it runs on: a calculator made later makes none.
//!
//! Nothing of a kernel belongs to the transport that made it. A kernel is the exact data
//! of its system: the shipped differential equations ([`super::systems::ParsedSystem::load`]),
//! parsed in a namespace of symbols of the kernel's own ([`super::kernel_file::namespace`]),
//! for [`super::kernel_file::orders`] orders of `eps`. The threads of the construction
//! ([`KernelSettings::workers`]) decide how long it takes and nothing of what is built:
//! RustFlow converts the matrix entries on them and collects the results in the order of
//! the entries, and everything after that runs on one thread. The other settings
//! ([`KernelSettings::digits`], [`KernelSettings::series_order`],
//! [`KernelSettings::escalations`]) are read at every transport, and RustFlow's kernel is
//! immutable once built (what it derives lazily, the dependencies of a request per number
//! of `eps` orders, is a function of its data). So a transport returns the same bits
//! whichever transport built the kernel, and on however many threads.
//!
//! The kernel stays until the process ends (in the browser build: until the page is closed
//! or loaded again), as the compiled coefficient functions do: its memory is not given back
//! when the calculator that built it is dropped. The slots belong to the process: a child
//! forked while another thread builds a kernel inherits a slot that stays locked, and waits
//! (a call with a monitor stops when that is cancelled).
//!
//! # Between processes
//!
//! A construction stores the exact data, RustFlow's prepared connection, in the evaluator
//! cache directory ([`crate::ew::projection::evaluator_cache_dir`]), and the first transport
//! of a later process that needs the kernel reads them from there and makes the kernel from
//! them, without parsing the equations ([`super::kernel_file`]: the file, its key and its
//! checks). The kernel made so is the one a construction makes, bit for bit. A file that is
//! missing, damaged, of another version or refused for any other reason costs only the
//! construction, which replaces it; `PP_HJ_EVALUATOR_CACHE=off` keeps nothing. In the browser
//! build the directory is in the page's memory, and the page keeps it in the browser's
//! storage between visits when that works.
//!
//! # Errors
//!
//! The kernel gives an error estimate for every coefficient. The request carries the
//! source's errors ([`TransportJob::errors`], absolute, per coefficient); the kernel
//! carries them through its propagators along the path and adds its own truncation and
//! rounding: [`TransportOutcome::errors`]. Nothing is assumed about the amplification:
//! small masters inherit the errors of large ones, by factors of 1e2-1e4 between
//! neighbours in the bulk of the grid and up to 1e9 and more in the 129 GeV corners and
//! for the bottom system at 9-30 TeV.
//!
//! # Precision
//!
//! The transport's own error (truncation and rounding) must stay below
//! [`TransportJob::target`] times `max(1, |coefficient|)`, or a tenth of the source's own
//! relative error where that is larger: a source cannot be transported to more digits
//! than it has ([`first_digits`]). The engine's default target, 1e-16, gives 16 digits,
//! which run with 4 guard digits in double-double arithmetic; up to 23 digits do
//! ([`guard_digits`]), more run with 10 guard digits in multiprecision arithmetic (30 + 10
//! is the general route's accuracy); a path through complex kinematics runs with
//! [`COMPLEX_GUARD_DIGITS`] more. Where the transport's own error misses its target,
//! the transport is repeated with more working digits, at most
//! [`KernelSettings::escalations`] times; a transport that still misses it returns its
//! values with their honest errors and a note ([`TransportOutcome::target_met`] false). So
//! does a transport whose repetition cannot finish (it uses up the budget, or the kernel
//! refuses it): the attempt that reached the destination is returned instead of an error.
//!
//! # Budget
//!
//! The kernel announces every Taylor chart before it builds it; the transport counts the
//! charts of all segments and attempts and cancels the run before the first one beyond
//! [`TransportJob::chart_limit`] (the budget's charts for the system, times one plus the
//! bridges of a path through complex kinematics), with [`Error::Budget`]. The
//! wall-clock cap cancels the run as well (the kernel checks the cancellation before every
//! chart). A two-loop transport builds 1 chart next to a node, 1-9 between the nodes, up
//! to 12 in the 129 GeV corners and up to 21 outside the grid (2 TeV, `z = 0.997`, in our
//! measurements); a two-loop chart costs about 0.3-0.7 s in double-double arithmetic. A
//! cancelled [`crate::progress::Monitor`] stops the run the same way, before its next chart,
//! with [`Error::Cancelled`]; the charts are reported to it as they are built.
//!
//! # Complex kinematics
//!
//! A path through complex kinematics ([`TransportJob::imaginary`], planned by
//! [`super::singular::complex_path`] where no record shares the target's cell) has points with
//! complex coordinates. The system's kernel transports along its straight complex segments as
//! along real ones (RustFlow's complex segments: the polynomials restricted exactly to Gaussian
//! lines, every root followed by its value, the sheets at the destination reported), in one
//! call with the real segments of the path; the destination must be on the principal sheets.
//! Its local budget has [`COMPLEX_GUARD_DIGITS`] more digits, since the charts of one segment
//! do not see how the segments after it amplify their errors. Real paths are transported
//! exactly as before.

use std::collections::BTreeMap;
use std::sync::{Arc, Mutex};
use std::time::Instant;

use serde::Serialize;
use symbolica::atom::{Atom, Symbol};
use symbolica::domains::float::{Complex, Float, RealLike};
use symbolica::domains::rational::Rational;
use symbolica_amflow::algebraic::{AlgebraicKernel, KernelRequest, KernelSolution};
use symbolica_amflow::transport_cache::{RootGerm, RootSheet};
use symbolica_amflow::{FlowOptions, RunContext};

use super::engine::{MasterTransport, RunControl, TransportJob, TransportOutcome, cancelled_transport};
use super::kernel_file;
use super::systems::System;
use super::transport::{ChartCounts, StageSeconds};
use crate::binary64::nearest_f64;
use crate::{Error, Result};

/// The digits claimed for the boundary values handed to the kernel: the source's errors
/// are given per coefficient, so the claim only adds a floor of `1e-70 max(1, |value|)` to
/// them; it keeps the numerical zeros of a bank (values below their errors) inside the
/// range of double-double arithmetic.
const BOUNDARY_DIGITS: u32 = 70;

/// The fewest digits of a transport (fewer would not be faster in double-double
/// arithmetic).
pub const MIN_DIGITS: u32 = 16;

/// The most digits of a first attempt.
pub const MAX_DIGITS: u32 = 200;

/// Digits and guard digits together that run in double-double arithmetic.
pub const DOUBLE_DOUBLE_DIGITS: u32 = 27;

/// The most working digits (digits and guard digits) of any attempt: the kernel keeps its
/// error accounts in binary64 and supports up to 280.
pub const MAX_WORKING_DIGITS: u32 = 270;

/// Step proposals (accepted and rejected) the kernel may check per chart of the budget: a
/// safety net behind the chart count, which binds first.
const PROPOSALS_PER_CHART: usize = 32;

/// More guard digits for a path through complex kinematics: the local budget of a chart does
/// not see how the segments after it amplify its errors, and the bridges next to a locus
/// amplify more than real segments (24 working digits for 16 digits, still double-double
/// arithmetic; without them L001's two-loop bottom path needed a multiprecision repetition).
pub const COMPLEX_GUARD_DIGITS: u32 = 4;

/// The guard digits of the local error budget of every chart for a transport to `digits`
/// digits: 4 while digits and guard digits fit double-double arithmetic (at most 23
/// digits), 10 beyond (multiprecision arithmetic).
pub fn guard_digits(digits: u32) -> u32 {
    if digits + 4 <= DOUBLE_DOUBLE_DIGITS { 4 } else { 10 }
}

/// The digits of a transport's first attempt: those of the job's `target` (relative to
/// `max(1, |coefficient|)`), but no more than one beyond the source's own relative error
/// `source` on the same scale (a source cannot be transported to more digits than it
/// has), and at least [`MIN_DIGITS`]. A target or source that is not positive does not
/// limit the digits.
pub fn first_digits(target: f64, source: f64) -> u32 {
    let digits = |x: f64, round: fn(f64) -> f64| -> u32 {
        if x > 0.0 && x.is_finite() {
            round(-x.log10()).clamp(0.0, f64::from(MAX_DIGITS)) as u32
        } else {
            MAX_DIGITS
        }
    };
    let from_target = digits(target, f64::ceil);
    let from_source = digits(source, f64::floor).saturating_add(1);
    from_target.min(from_source).clamp(MIN_DIGITS, MAX_DIGITS)
}

/// The largest error of a table relative to `max(1, |value|)`.
pub fn relative_to_unit(values: &[Vec<Complex<Float>>], errors: &[Vec<f64>]) -> f64 {
    values
        .iter()
        .flatten()
        .zip(errors.iter().flatten())
        .map(|(value, error)| error / modulus(value).max(1.0))
        .fold(0.0, f64::max)
}

fn modulus(z: &Complex<Float>) -> f64 {
    z.re.to_f64().hypot(z.im.to_f64())
}

/// A binary64 upper bound of a non-negative error given as a float (the conversion
/// rounds to nearest).
fn upper(error: &Float) -> f64 {
    let x = nearest_f64(error);
    if x.is_finite() { x * (1.0 + 2.0 * f64::EPSILON) } else { f64::INFINITY }
}

/// Settings of a [`KernelTransport`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub struct KernelSettings {
    /// The digits of every transport's first attempt; `None` (the default): chosen per
    /// transport from its target and the source's errors ([`first_digits`]).
    pub digits: Option<u32>,
    /// The largest Taylor order of a chart (the kernel takes what each step needs).
    pub series_order: usize,
    /// Threads of the construction of a kernel (with a Symbolica licence; one without, and
    /// one on a platform without threads). The default is 8; a calculator's transports use
    /// its threads
    /// ([`super::engine::QcdTransport::build_with_workers`]).
    pub workers: usize,
    /// Repetitions of a transport with more working digits when its own error missed its
    /// target: first at least 30 + 10 digits, then 20 more.
    pub escalations: usize,
}

impl Default for KernelSettings {
    fn default() -> Self {
        KernelSettings {
            digits: None,
            series_order: 120,
            workers: 8,
            escalations: 2,
        }
    }
}

impl KernelSettings {
    /// Fixed digits for every transport (at least [`MIN_DIGITS`]), whatever the target
    /// and the source.
    pub fn with_digits(digits: u32) -> KernelSettings {
        KernelSettings {
            digits: Some(digits.max(MIN_DIGITS)),
            ..KernelSettings::default()
        }
    }
}

/// Where the kernel of a route came from.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum KernelOrigin {
    /// Read from its file in the evaluator cache.
    Read(std::path::PathBuf),
    /// Built: stored in its file, or not (`None`: no cache, or the write failed), with the
    /// reason why a file there was not used or the store failed.
    Built { stored: Option<std::path::PathBuf>, note: Option<String> },
}

impl KernelOrigin {
    /// Whether the kernel was read from the evaluator cache.
    pub fn is_read(&self) -> bool {
        matches!(self, KernelOrigin::Read(_))
    }
}

/// The kernel of one system.
struct KernelRoute {
    kernel: AlgebraicKernel,
    variables: Vec<Symbol>,
    roots: Vec<Symbol>,
    origin: KernelOrigin,
}

impl KernelRoute {
    /// The threads a kernel is built on when `workers` are asked for: one without a licence
    /// and on a platform without threads (RustFlow starts a thread per further worker).
    fn workers(workers: usize) -> usize {
        crate::platform::threads(if crate::symbolic_guard::is_licensed() { workers.max(1) } else { 1 })
    }

    /// The kernel of `system`: read from its file in the evaluator cache `cache` when that
    /// holds one that RustFlow accepts, else built on `workers` threads ([`Self::workers`])
    /// and stored there (module documentation, "Between processes"; no cache: built and kept
    /// nowhere). The caller has announced the stage to `monitor` and holds the slot of the
    /// kernel: nothing in here runs a monitor's poll (a progress display must never run under
    /// that lock, [`KernelTransport::route`]).
    fn new(system: System, workers: usize, monitor: Option<&crate::progress::Monitor>, cache: Option<&std::path::Path>) -> Result<KernelRoute> {
        let mut note = None;
        if let Some(directory) = cache {
            match kernel_file::read(directory, system) {
                Ok(Some(read)) => {
                    return Ok(KernelRoute {
                        kernel: AlgebraicKernel::from_prepared(&read.connection),
                        variables: read.variables,
                        roots: read.roots,
                        origin: KernelOrigin::Read(kernel_file::file(directory, system)),
                    });
                }
                Ok(None) => {}
                Err(problem) => note = Some(format!("kernel file not used: {problem}")),
            }
        }
        // the stage may have been announced as a read (a file was there): it is a
        // construction now, and a display must say so (no poll here: the slot is held)
        let loops = if system == System::TwoLoop { 2 } else { 1 };
        if let Some(monitor) = monitor {
            monitor.reannounce(&crate::setup::transport_kernel(loops, workers, false));
        }
        if workers == 1 && system == System::TwoLoop && crate::symbolic_guard::is_licensed() {
            one_thread_hint(cache.is_some() && crate::setup::compiled_kept() == crate::progress::Kept::Machine);
        }
        // the construction checks the cancellation between its conversions: a cancelled
        // monitor stops it (the next transport builds the kernel again)
        let context = RunContext::default();
        if let Some(monitor) = monitor {
            monitor.link(&context.cancellation.flag());
        }
        let prepared = match kernel_file::prepare(system, workers, &context) {
            Err(_) if monitor.is_some_and(crate::progress::Monitor::is_cancelled) => {
                return Err(Error::Cancelled(format!("the construction of the {system} transport kernel was cancelled")));
            }
            other => other?,
        };
        let stored = cache.and_then(|directory| match kernel_file::store(directory, system, &prepared.connection) {
            Ok(path) => Some(path),
            Err(problem) => {
                let problem = format!("kernel file not written: {problem}");
                note = Some(note.take().map_or_else(|| problem.clone(), |earlier| format!("{earlier}; {problem}")));
                None
            }
        });
        Ok(KernelRoute {
            kernel: AlgebraicKernel::from_prepared(&prepared.connection),
            variables: prepared.variables,
            roots: prepared.roots,
            origin: KernelOrigin::Built { stored, note },
        })
    }

    fn coordinates(&self, point: &[Rational; 3]) -> BTreeMap<Symbol, Atom> {
        self.variables
            .iter()
            .zip(point)
            .map(|(symbol, value)| (*symbol, Atom::num(value.clone())))
            .collect()
    }

    /// The coordinates of a point with imaginary parts (none: a real point).
    fn complex_coordinates(&self, point: &[Rational; 3], imaginary: Option<&[Rational; 3]>) -> BTreeMap<Symbol, Atom> {
        match imaginary {
            Some(imaginary) if imaginary.iter().any(|x| !x.is_zero()) => self
                .variables
                .iter()
                .zip(point.iter().zip(imaginary))
                .map(|(symbol, (re, im))| {
                    let value =
                        if im.is_zero() { Atom::num(re.clone()) } else { Atom::num(Complex::new(re.clone(), im.clone())) };
                    (*symbol, value)
                })
                .collect(),
            _ => self.coordinates(point),
        }
    }

    /// The principal sheet of every root (`None` for a system without roots).
    fn principal(&self) -> Option<RootGerm> {
        (!self.roots.is_empty()).then(|| RootGerm {
            sheets: self.roots.iter().map(|&symbol| (symbol, RootSheet::Principal)).collect(),
        })
    }
}

/// Print once per process that the two-loop kernel is being built on one thread while the
/// machine has more (the threads of the calculator that builds it, default 1, bound it);
/// `kept`: with an evaluator cache that takes files, from which later processes read it.
fn one_thread_hint(kept: bool) {
    static HINTED: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
    let more = std::thread::available_parallelism().map_or(1, std::num::NonZeroUsize::get);
    if more > 1 && !HINTED.swap(true, std::sync::atomic::Ordering::Relaxed) {
        let once = if kept { "once: later processes read it from the evaluator cache" } else { "once per process" };
        eprintln!(
            "pp_hj: building the two-loop transport kernel on 1 thread (about a minute, {once}); pass threads=N \
             (Python), --threads N (command line) or CalculatorBuilder::threads to shorten it"
        );
    }
}

/// What one attempt of a transport ran with.
#[derive(Clone, Copy, Debug)]
struct Attempt {
    /// Digits and guard digits of the local error budget of every chart.
    working: u32,
}

/// The kernel of one system, built on first use by the first transport of the process that
/// needs it (the others wait for it).
type RouteSlot = Mutex<Option<Arc<KernelRoute>>>;

/// The kernels of the process, one per system (module documentation, "One kernel per system
/// and process"): [`System::OneLoop`], then [`System::TwoLoop`].
static ROUTES: [RouteSlot; 2] = [const { Mutex::new(None) }; 2];

/// The slot of the process's kernel of `system`.
fn slot(system: System) -> &'static RouteSlot {
    &ROUTES[match system {
        System::OneLoop => 0,
        System::TwoLoop => 1,
    }]
}

/// The kernel of `system` in `slot` ([`KernelTransport::route`]), made on `workers` threads
/// with the evaluator cache `cache` (the unit tests give slots and directories of their own).
fn route_in(slot: &RouteSlot, system: System, workers: usize, cache: Option<std::path::PathBuf>) -> Result<(Arc<KernelRoute>, f64)> {
    // another call may be making the kernel, for this calculator or for another: wait for
    // it, but stop when cancelled
    if let Some(route) = crate::progress::lock(slot)?.as_ref() {
        return Ok((route.clone(), 0.0));
    }
    crate::symbolic_guard::enter("building a QCD transport kernel")?;
    crate::progress::check()?;
    let workers = KernelRoute::workers(workers);
    let loops = if system == System::TwoLoop { 2 } else { 1 };
    let stored = cache.as_deref().is_some_and(|directory| kernel_file::is_stored(directory, system));
    let whole = Instant::now();
    let mut stage = crate::progress::begin_setup(crate::setup::transport_kernel(loops, workers, stored));
    let built = (|| {
        // a cancellation that came with the announcement stops the call before the
        // construction, which checks only between its conversions
        stage.check()?;
        let mut guard = crate::progress::lock(slot)?;
        if let Some(route) = guard.as_ref() {
            return Ok((route.clone(), 0.0, false));
        }
        let clock = Instant::now();
        let route = Arc::new(KernelRoute::new(system, workers, stage.monitor(), cache.as_deref())?);
        *guard = Some(route.clone());
        Ok((route, clock.elapsed().as_secs_f64(), true))
    })();
    // the record says what happened: a read, or a construction
    if let Ok((route, _, true)) = &built
        && route.origin.is_read() != stored
    {
        stage.turned_out(crate::setup::transport_kernel(loops, workers, route.origin.is_read()));
    }
    // the slot is free again: the end of the stage may call a display
    stage.end(matches!(built, Ok((_, _, true))));
    // the stage as a whole, with its two calls of a display (its record has the seconds
    // from the announcement to the end of the construction)
    built.map(|(route, seconds, made)| (route, if made { whole.elapsed().as_secs_f64() } else { seconds }))
}

/// RustFlow's single-pass kernel as a [`MasterTransport`] (module documentation): the
/// settings of its transports. The kernels themselves, one per system, belong to the process
/// and are built on first use.
#[derive(Debug)]
pub struct KernelTransport {
    settings: KernelSettings,
}

impl Default for KernelTransport {
    fn default() -> Self {
        Self::new(KernelSettings::default())
    }
}

impl KernelTransport {
    /// A transport with the given settings.
    pub fn new(settings: KernelSettings) -> KernelTransport {
        KernelTransport { settings }
    }

    /// The settings.
    pub fn settings(&self) -> KernelSettings {
        self.settings
    }

    /// The process's kernel of a system, made here on first use: read from the evaluator
    /// cache, or built on this transport's [`KernelSettings::workers`] and stored there
    /// ([`KernelRoute::new`]); returns it and the seconds of its set-up stage: the read or
    /// the construction, and the progress display that its announcement and its end call (the
    /// callers take these seconds off a transport's wall-clock cap, and a display that is
    /// slow there is no more time of the transport than the construction is). Zero for a
    /// kernel that was there, whichever transport of the process made it. A build that
    /// fails or is cancelled leaves nothing behind: the next transport that needs the
    /// kernel, of this calculator or of another, makes it again.
    ///
    /// The stage is announced as a read when the evaluator cache holds a file of the kernel,
    /// else as a construction; when it turns out otherwise (a file that RustFlow refuses is
    /// built again, a file that another process stored meanwhile is read), the record of the
    /// stage says what happened.
    ///
    /// The construction is announced to the monitor of this thread before the slot of the
    /// kernel is locked, and nothing runs the monitor's poll while the lock is held: the
    /// announcement of a set-up stage calls a progress display, and a display that asks a
    /// transport for another point (this one, or that of another calculator: the slot is
    /// the process's) would otherwise wait for the lock of the call that invoked it. A
    /// kernel that such a call (or another thread) built meanwhile is used.
    fn route(&self, system: System) -> Result<(Arc<KernelRoute>, f64)> {
        route_in(slot(system), system, self.settings.workers, crate::ew::projection::evaluator_cache_dir())
    }

    /// The digits of a job's first attempt (module documentation, "Precision").
    pub fn digits_for(&self, job: &TransportJob<'_>) -> u32 {
        match self.settings.digits {
            Some(digits) => digits.max(MIN_DIGITS),
            None => first_digits(job.target, relative_to_unit(job.values, job.errors)),
        }
    }

    /// The working digits of the attempt after one with `working` working digits whose own
    /// error missed its target by the factor `miss` (`None`: the kernel refused the
    /// attempt).
    fn escalated(working: u32, miss: Option<f64>) -> u32 {
        let more = match miss {
            Some(ratio) if ratio.is_finite() && ratio > 1.0 => (ratio.log10().ceil() as u32).saturating_add(2).max(10),
            _ => 10,
        };
        working.saturating_add(more).clamp(40, MAX_WORKING_DIGITS)
    }

    /// One attempt: the kernel's transport along the job's path with the local budget of
    /// `attempt`, the source's errors included. The request's digits are 1 (the kernel
    /// measures them against the errors at the destination, the source's included): the
    /// transport's own errors are checked against the job's target by the caller. The points
    /// of a path through complex kinematics carry their imaginary parts.
    fn attempt(
        &self,
        route: &KernelRoute,
        job: &TransportJob<'_>,
        attempt: Attempt,
        max_steps: usize,
        context: &RunContext,
    ) -> Result<KernelSolution> {
        let Some((destination, waypoints)) = job.path.split_last() else {
            return Err(Error::InvalidInput("an empty transport path".into()));
        };
        let flow = FlowOptions {
            digits: 1,
            guard_digits: attempt.working - 1,
            series_order: self.settings.series_order,
            max_steps,
            ..Default::default()
        };
        let source = route.coordinates(job.start);
        let imaginary = |index: usize| job.imaginary.get(index);
        let end = route.complex_coordinates(destination, imaginary(waypoints.len()));
        let stops: Vec<_> =
            waypoints.iter().enumerate().map(|(index, p)| route.complex_coordinates(p, imaginary(index))).collect();
        let germ = route.principal();
        let errors: Vec<Vec<Float>> = job
            .errors
            .iter()
            .map(|row| row.iter().map(|&e| Float::with_val(53, e)).collect())
            .collect();
        let request = KernelRequest::new(&source, &end, germ.as_ref(), job.values, &errors, BOUNDARY_DIGITS);
        let solution = route.kernel.transport_path(&request, &stops, &flow, context)?;
        // The roots must arrive on the principal sheet of the destination.
        if solution.germ != germ {
            return Err(Error::Unsupported("the segment ends on a root sheet other than the physical one".into()));
        }
        Ok(solution)
    }
}

/// Whether a failure of an attempt is one that more working digits can cure: the kernel's
/// precision attempts. Its accuracy test is not: an attempt asks for one digit, so the
/// error estimate, the source's errors included, exceeds a tenth of `max(1, |coefficient|)`
/// (the source's errors grew beyond what the transport can serve).
fn escalatable(error: &Error) -> bool {
    matches!(error, Error::RustFlow(symbolica_amflow::Error::InsufficientPrecision { .. }))
}

/// Whether a failure is the kernel's own step budget ([`FlowOptions::max_steps`]).
fn steps_exhausted(error: &Error) -> bool {
    matches!(error, Error::RustFlow(symbolica_amflow::Error::Limit(message)) if message.contains("budget exhausted"))
}

impl MasterTransport for KernelTransport {
    fn name(&self) -> &'static str {
        "kernel"
    }

    fn uses_symbolic_kernel(&self) -> bool {
        // building a kernel does; a transport makes Symbolica numbers of its coordinates
        true
    }

    fn transport(&self, job: &TransportJob<'_>) -> Result<TransportOutcome> {
        job.budget.validate()?;
        job.check()?;
        crate::progress::check()?;
        let (route, route_seconds) = self.route(job.system)?;
        crate::symbolic_guard::enter("running a QCD transport")?;
        let limit = job.chart_limit();
        let digits = self.digits_for(job);
        let target = 10f64.powi(-(digits as i32));
        // the charts of every segment and attempt; a cancellation before the first one
        // beyond the limit, at the wall-clock cap, and at once when the monitor is cancelled
        let clock = Instant::now();
        let control = RunControl::new(limit, job.budget.seconds)?;
        let context = &control.context;
        let budget_error = |error: Option<&Error>| -> Option<Error> {
            let elapsed = clock.elapsed().as_secs_f64();
            let used = control.charts();
            if control.over() {
                Some(Error::Budget(format!(
                    "the transport built its {limit} Taylor chart{} in {elapsed:.1} s without reaching the end of \
                     the path",
                    if limit == 1 { "" } else { "s" }
                )))
            } else if control.timed_out() {
                Some(Error::Budget(format!(
                    "the transport reached its wall-clock cap of {} s after {used} Taylor chart{}",
                    job.budget.seconds_text(),
                    if used == 1 { "" } else { "s" }
                )))
            } else if error.is_some_and(steps_exhausted) {
                Some(Error::Budget(format!(
                    "the transport checked {} step proposals ({used} Taylor charts) in {elapsed:.1} s without \
                     reaching the end of the path",
                    limit.saturating_mul(PROPOSALS_PER_CHART)
                )))
            } else {
                None
            }
        };
        let complex_guard = if job.is_complex() { COMPLEX_GUARD_DIGITS } else { 0 };
        let mut attempt = Attempt {
            working: (digits + guard_digits(digits) + complex_guard).min(MAX_WORKING_DIGITS),
        };
        let mut notes = Vec::new();
        let mut escalations = 0;
        // the best attempt that reached the destination but missed its target (the smallest
        // miss): kept when a repetition with more digits cannot finish, so that the point is
        // served with its honest (larger) errors instead of failing
        let mut finished: Option<(KernelSolution, u32, f64)> = None;
        let (solution, target_met) = loop {
            let max_steps = limit.saturating_mul(PROPOSALS_PER_CHART);
            // An attempt that came back complete after the cap is not accepted: where no
            // timer thread stops a chart in progress, and where the display of its last chart
            // took long, a run can finish after its cap. It is then treated as stopped at the
            // cap (an earlier attempt that finished in time is still returned, below).
            let attempted = match self.attempt(&route, job, attempt, max_steps, context) {
                Ok(_) if control.expired() => Err(Error::Budget("the wall-clock cap passed before the end of the path".into())),
                other => other,
            };
            let miss = match attempted {
                Ok(solution) => {
                    // the transport's own error against its target
                    let mut worst = 0.0f64;
                    for (row, errors) in solution.coefficients.iter().zip(&solution.transport_errors) {
                        for (value, error) in row.iter().zip(errors) {
                            let ratio = upper(error) / (target * modulus(value).max(1.0));
                            worst = if ratio.is_nan() { f64::INFINITY } else { worst.max(ratio) };
                        }
                    }
                    if worst <= 1.0 {
                        break (solution, true);
                    }
                    if finished.as_ref().is_none_or(|(_, _, best)| worst < *best) {
                        finished = Some((solution, attempt.working, worst));
                    }
                    if escalations == self.settings.escalations {
                        let (solution, working, worst) = finished.take().expect("an attempt was kept");
                        notes.push(format!(
                            "the transport's own error misses its target of {digits} digits by a factor {worst:.2e} with \
                             {working} working digits (the best attempt); its errors include it"
                        ));
                        break (solution, false);
                    }
                    Some(worst)
                }
                Err(error) => {
                    if control.cancelled() {
                        return Err(cancelled_transport());
                    }
                    let stop = budget_error(Some(&error));
                    let last = escalations == self.settings.escalations || !escalatable(&error);
                    if stop.is_some() || last {
                        if let Some((solution, working, worst)) = finished.take() {
                            let why = stop.as_ref().map_or_else(|| error.to_string(), ToString::to_string);
                            notes.push(format!(
                                "the repetition with {} working digits did not finish ({why}); the attempt with {working} \
                                 working digits is returned, its own error missing its target of {digits} digits by a factor \
                                 {worst:.2e} (its errors include it)",
                                attempt.working
                            ));
                            break (solution, false);
                        }
                        return Err(stop.unwrap_or(error));
                    }
                    None
                }
            };
            let next = Self::escalated(attempt.working, miss);
            notes.push(match miss {
                Some(ratio) => format!(
                    "repeated with {next} working digits: with {} the transport's own error missed its target of {digits} \
                     digits by a factor {ratio:.2e}",
                    attempt.working
                ),
                None => format!("repeated with {next} working digits after the kernel refused {}", attempt.working),
            });
            attempt.working = next;
            escalations += 1;
        };
        let seconds = clock.elapsed().as_secs_f64();
        let errors: Vec<Vec<f64>> = solution.errors.iter().map(|row| row.iter().map(upper).collect()).collect();
        let own: Vec<Vec<f64>> = solution.transport_errors.iter().map(|row| row.iter().map(upper).collect()).collect();
        let relative_error = relative_to_unit(&solution.coefficients, &own);
        let diagnostics = &solution.diagnostics;
        let built = control.charts();
        Ok(TransportOutcome {
            relative_error,
            errors,
            digits,
            target_met,
            seconds: StageSeconds {
                transport: seconds,
                ..StageSeconds::default()
            },
            route_seconds,
            bits: solution.working_bits,
            charts: ChartCounts {
                charts: built,
                proposals: built + diagnostics.rejected_steps,
                rejected: diagnostics.rejected_steps,
            },
            notes,
            values: solution.coefficients,
        })
    }
}

#[cfg(test)]
mod tests {
    use sha2::{Digest, Sha256};

    use super::*;
    use crate::masters::banks::Mass;
    use crate::qcd_amplitude::masters::ORDERS;
    use crate::masters::engine::TransportBudget;
    use crate::masters::release::grid_point;
    use crate::masters::test_support::symbolic;

    /// The SHA-256 of everything a kernel holds, as its `Debug` text (which goes into the
    /// hash, not into memory: that of the two-loop kernel is large).
    fn digest(route: &KernelRoute) -> String {
        struct Hashed(Sha256);
        impl std::fmt::Write for Hashed {
            fn write_str(&mut self, text: &str) -> std::fmt::Result {
                self.0.update(text.as_bytes());
                Ok(())
            }
        }
        let mut hashed = Hashed(Sha256::new());
        std::fmt::Write::write_fmt(&mut hashed, format_args!("{:?} {:?} {:?}", route.kernel, route.variables, route.roots))
            .expect("a hash takes any text");
        hashed.0.finalize().iter().map(|byte| format!("{byte:02x}")).collect()
    }

    /// One transport with `route` from the grid point (999 GeV, 6) to (1002 GeV, 6) at the
    /// top mass, of made-up boundary values (the equations are linear: any values are a
    /// boundary): every coefficient at the destination, and its error.
    fn transported(route: &KernelRoute, system: System) -> (Vec<Vec<Complex<Float>>>, Vec<Vec<Float>>) {
        let (start, end) = (grid_point(Mass::Top, 999, 6), grid_point(Mass::Top, 1002, 6));
        let values: Vec<Vec<Complex<Float>>> = (0..ORDERS)
            .map(|k| {
                (0..system.dimension())
                    .map(|i| {
                        let part = |n: usize| Float::with_val(200, ((7 * i + 3 * k + n) % 11) as f64 / 8.0 - 0.5);
                        Complex::new(part(1), part(5))
                    })
                    .collect()
            })
            .collect();
        let errors = vec![vec![0.0; system.dimension()]; ORDERS];
        let job = TransportJob {
            system,
            mass: Mass::Top,
            start: &start,
            values: &values,
            errors: &errors,
            path: std::slice::from_ref(&end),
            imaginary: &[],
            budget: TransportBudget::default(),
            target: 1e-16,
        };
        let transport = KernelTransport::default();
        let attempt = Attempt {
            working: MIN_DIGITS + guard_digits(MIN_DIGITS),
        };
        let max_steps = job.chart_limit().saturating_mul(PROPOSALS_PER_CHART);
        let solution = transport
            .attempt(route, &job, attempt, max_steps, &RunContext::default())
            .expect("a transport between neighbouring grid points");
        (solution.coefficients, solution.errors)
    }

    /// Build the kernel of `system` twice, outside the slot of the process: on one thread
    /// and, with a licence, on four (without one a kernel is built on one thread, and the two
    /// are two builds of the same kind). What they hold and what they transport must be the
    /// same, bit for bit: a kernel serves every calculator of the process, whatever the
    /// threads of the one that built it.
    fn same_on_any_threads(system: System) {
        let more = KernelRoute::workers(4);
        let one = KernelRoute::new(system, 1, None, None).expect("the kernel on one thread");
        let other = KernelRoute::new(system, more, None, None).expect("the kernel on more threads");
        assert_eq!(digest(&one), digest(&other), "{system}: 1 and {more} threads build other kernels");
        let (values, errors) = transported(&one, system);
        let (other_values, other_errors) = transported(&other, system);
        assert_eq!(values.len(), ORDERS);
        assert!(values.iter().flatten().any(|value| value.re.to_f64() != 0.0), "nothing was transported");
        assert!(values == other_values, "{system}: the kernels built on 1 and {more} threads transport other values");
        assert!(errors == other_errors, "{system}: the kernels built on 1 and {more} threads give other errors");
        // and a kernel transports the same bits twice
        assert!(transported(&one, system).0 == values);
    }

    #[test]
    fn a_kernel_is_the_same_on_however_many_threads_it_was_built() {
        symbolic(|| same_on_any_threads(System::OneLoop));
    }

    #[test]
    #[ignore = "slow: builds the two-loop kernel twice, run with --include-ignored in a release build"]
    fn the_two_loop_kernel_is_the_same_on_however_many_threads_it_was_built() {
        symbolic(|| same_on_any_threads(System::TwoLoop));
    }

    /// A directory of its own for a test, empty.
    fn fresh_directory(name: &str) -> std::path::PathBuf {
        static NEXT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let number = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let directory = std::env::temp_dir().join(format!("pp_hj-kernel-{name}-{}-{number}", std::process::id()));
        let _ = std::fs::remove_dir_all(&directory);
        std::fs::create_dir_all(&directory).unwrap();
        directory
    }

    /// The kernel of `system` in a slot of its own (as in a new process) with the evaluator
    /// cache `cache`, under a monitor: the route and the set-up stages the call recorded.
    fn in_a_new_process(system: System, cache: Option<&std::path::Path>) -> (Arc<KernelRoute>, Vec<crate::progress::SetupRecord>) {
        let slot: RouteSlot = Mutex::new(None);
        let monitor = crate::progress::Monitor::new();
        let (route, _) = monitor.run(|| route_in(&slot, system, 1, cache.map(std::path::Path::to_path_buf))).expect("the kernel");
        assert!(slot.lock().unwrap().is_some(), "the slot holds the kernel");
        (route, monitor.snapshot().setups)
    }

    /// What the set-up stages of a call made: `read` or `built`, by their records.
    fn made(setups: &[crate::progress::SetupRecord]) -> Vec<&'static str> {
        setups
            .iter()
            .filter(|record| record.setup.kind == crate::progress::SetupKind::TransportKernel)
            .map(|record| if record.setup.done.starts_with("read the ") { "read" } else { "built" })
            .collect()
    }

    /// A kernel built and stored by one process is read by the next one, which parses no
    /// equations, and is the same kernel: what it holds and what it transports, bit for bit.
    /// The records of the two set-up stages say which made what.
    fn stored_and_read(system: System) {
        let directory = fresh_directory("read");
        let (built, setups) = in_a_new_process(system, Some(&directory));
        let file = kernel_file::file(&directory, system);
        assert_eq!(built.origin, KernelOrigin::Built { stored: Some(file.clone()), note: None });
        assert!(file.is_file());
        assert_eq!(made(&setups), ["built"], "{setups:?}");
        let (read, setups) = in_a_new_process(system, Some(&directory));
        assert_eq!(read.origin, KernelOrigin::Read(file.clone()));
        assert_eq!(made(&setups), ["read"], "{setups:?}");
        let loops = if system == System::TwoLoop { "two" } else { "one" };
        assert_eq!(setups[0].to_string().split(" in ").next(), Some(format!("read the {loops}-loop transport kernel from the evaluator cache").as_str()));
        assert_eq!(digest(&built), digest(&read), "{system}: the kernel read is another kernel");
        assert_eq!((&built.variables, &built.roots), (&read.variables, &read.roots));
        let (values, errors) = transported(&built, system);
        assert!(values == transported(&read, system).0 && errors == transported(&read, system).1, "{system}: other bits");
        // the kernel that a construction without a cache makes is the same as well
        let plain = KernelRoute::new(system, 1, None, None).expect("a kernel without a cache");
        assert_eq!(plain.origin, KernelOrigin::Built { stored: None, note: None });
        assert_eq!(digest(&plain), digest(&built));
        std::fs::remove_dir_all(&directory).unwrap();
    }

    #[test]
    fn a_kernel_stored_by_one_process_is_read_by_the_next() {
        symbolic(|| stored_and_read(System::OneLoop));
    }

    #[test]
    #[ignore = "slow: builds the two-loop kernel twice, run with --include-ignored in a release build"]
    fn the_two_loop_kernel_stored_by_one_process_is_read_by_the_next() {
        symbolic(|| stored_and_read(System::TwoLoop));
    }

    /// A damaged, truncated, foreign or emptied file is refused: the kernel is built as
    /// without it, the record says so although a read was announced, and the file is replaced
    /// by the same bytes as the first construction wrote, which the next process reads.
    #[test]
    fn a_kernel_file_that_fails_its_checks_is_built_again_and_replaced() {
        symbolic(|| {
            let system = System::OneLoop;
            let directory = fresh_directory("refused");
            let (first, _) = in_a_new_process(system, Some(&directory));
            let file = kernel_file::file(&directory, system);
            let good = std::fs::read(&file).unwrap();
            let mut damaged = good.clone();
            let middle = damaged.len() / 2;
            damaged[middle] ^= 0x10;
            let mut version = good.clone();
            version[20] = version[20].wrapping_add(1);
            let foreign = std::fs::read(std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/qcd/systems/1l.json.gz")).unwrap();
            for (what, bytes) in [("damaged", damaged), ("truncated", good[..good.len() / 2].to_vec()), ("of another version", version), ("foreign", foreign), ("empty", Vec::new())] {
                std::fs::write(&file, &bytes).unwrap();
                let (route, setups) = in_a_new_process(system, Some(&directory));
                match &route.origin {
                    KernelOrigin::Built { stored: Some(path), note: Some(note) } => {
                        assert_eq!(path, &file);
                        assert!(note.starts_with("kernel file not used: "), "{what}: {note}");
                    }
                    other => panic!("{what}: {other:?}"),
                }
                assert_eq!(made(&setups), ["built"], "{what}: {setups:?}");
                assert_eq!(digest(&route), digest(&first), "{what}");
                assert!(std::fs::read(&file).unwrap() == good, "{what}: the file was not replaced by the same bytes");
                assert!(in_a_new_process(system, Some(&directory)).0.origin.is_read(), "{what}");
            }
            // nothing else was left in the directory (no temporary files)
            let names: Vec<_> = std::fs::read_dir(&directory).unwrap().map(|entry| entry.unwrap().file_name()).collect();
            assert_eq!(names, [file.file_name().unwrap().to_owned()]);
            std::fs::remove_dir_all(&directory).unwrap();
        });
    }

    /// Without an evaluator cache (`PP_HJ_EVALUATOR_CACHE=off`) a kernel is built in every
    /// process and stored nowhere; a cache directory that cannot be written costs only the file.
    #[test]
    fn without_a_cache_a_kernel_is_built_and_stored_nowhere() {
        symbolic(|| {
            let (route, setups) = in_a_new_process(System::OneLoop, None);
            assert_eq!(route.origin, KernelOrigin::Built { stored: None, note: None });
            assert_eq!(made(&setups), ["built"]);
            let directory = fresh_directory("unwritable");
            let blocked = directory.join("a file, not a directory");
            std::fs::write(&blocked, b"").unwrap();
            let (route, _) = in_a_new_process(System::OneLoop, Some(&blocked));
            match &route.origin {
                KernelOrigin::Built { stored: None, note: Some(note) } => assert!(note.contains("kernel file not written: "), "{note}"),
                other => panic!("{other:?}"),
            }
            std::fs::remove_dir_all(&directory).unwrap();
        });
    }

    /// Writers that store the same kernel at once, as processes sharing a directory do,
    /// leave one whole file and no temporary one; a read marks the file as used.
    #[test]
    fn writers_at_once_leave_one_whole_file_and_a_read_marks_it() {
        symbolic(|| {
            let system = System::OneLoop;
            let directory = fresh_directory("writers");
            let prepared = kernel_file::prepare(system, 1, &RunContext::default()).unwrap();
            let store = || kernel_file::store(&directory, system, &prepared.connection).expect("a store");
            if crate::symbolic_guard::is_licensed() {
                std::thread::scope(|scope| {
                    for _ in 0..8 {
                        scope.spawn(store);
                    }
                });
            } else {
                // without a licence Symbolica belongs to one thread: one writer after another
                (0..8).for_each(|_| {
                    store();
                });
            }
            let file = kernel_file::file(&directory, system);
            let names: Vec<_> = std::fs::read_dir(&directory).unwrap().map(|entry| entry.unwrap().path()).collect();
            assert_eq!(names, [file.clone()]);
            assert!(std::fs::read(&file).unwrap() == prepared.connection.to_bytes(kernel_file::key(system).as_bytes()).unwrap());
            let old = std::time::SystemTime::now() - std::time::Duration::from_secs(10 * 24 * 3600);
            std::fs::OpenOptions::new().append(true).open(&file).unwrap().set_modified(old).unwrap();
            assert!(kernel_file::read(&directory, system).unwrap().is_some());
            let modified = std::fs::metadata(&file).unwrap().modified().unwrap();
            assert!(modified > old + std::time::Duration::from_secs(9 * 24 * 3600), "the read did not mark the file");
            std::fs::remove_dir_all(&directory).unwrap();
        });
    }

    #[test]
    fn the_kernels_of_the_process_have_a_slot_per_system() {
        assert!(!std::ptr::eq(slot(System::OneLoop), slot(System::TwoLoop)));
        assert!(std::ptr::eq(slot(System::TwoLoop), slot(System::TwoLoop)));
        // a transport holds its settings and no kernel
        assert_eq!(std::mem::size_of::<KernelTransport>(), std::mem::size_of::<KernelSettings>());
    }

    #[test]
    fn first_digits_follow_the_target_and_the_source() {
        // the engine's default target: 16 digits in double-double arithmetic
        assert_eq!(first_digits(1e-16, 1e-25), 16);
        assert_eq!(guard_digits(16), 4);
        // a tighter target: as many digits as the source has, and one more
        assert_eq!(first_digits(1e-30, 1e-25), 26);
        assert_eq!(first_digits(1e-30, 3e-25), 25);
        assert_eq!(first_digits(1e-20, 1e-25), 20);
        // never fewer than 16 digits
        assert_eq!(first_digits(1e-8, 1e-25), MIN_DIGITS);
        assert_eq!(first_digits(1e-30, 1e-10), MIN_DIGITS);
        // an exact source or no target do not limit
        assert_eq!(first_digits(1e-30, 0.0), 30);
        assert_eq!(first_digits(0.0, 1e-40), 41);
        assert_eq!(first_digits(0.0, 0.0), MAX_DIGITS);
        // double-double up to 23 digits, multiprecision beyond
        assert_eq!(guard_digits(23), 4);
        assert_eq!(guard_digits(24), 10);
        assert_eq!(guard_digits(30), 10);
    }

    #[test]
    fn escalations_add_working_digits() {
        // a refusal or a small miss: 30 + 10 at least, then 10 more
        assert_eq!(KernelTransport::escalated(20, None), 40);
        assert_eq!(KernelTransport::escalated(20, Some(3.0)), 40);
        assert_eq!(KernelTransport::escalated(40, None), 50);
        // a large miss: its digits and two more
        assert_eq!(KernelTransport::escalated(40, Some(1e15)), 57);
        assert_eq!(KernelTransport::escalated(260, Some(1e15)), MAX_WORKING_DIGITS);
    }

    #[test]
    fn source_errors_are_measured_on_the_kernels_scale() {
        let c = |x: f64| Complex::new(Float::with_val(64, x), Float::with_val(64, 0.0));
        let values = vec![vec![c(1e3), c(1e-5)], vec![c(0.5), c(0.0)]];
        let errors = vec![vec![1e-20, 1e-22], vec![1e-24, 3e-21]];
        // 1e-20 / 1e3, 1e-22 / 1, 1e-24 / 1, 3e-21 / 1
        assert!((relative_to_unit(&values, &errors) - 3e-21).abs() < 1e-35);
    }
}
