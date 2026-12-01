//! Transport of the QCD masters with RustFlow's single-pass kernel for general algebraic
//! systems ([`AlgebraicKernel`]): [`KernelTransport`], the engine's default
//! [`MasterTransport`].
//!
//! # The kernel
//!
//! The kernel extracts the exact data of a system once (8-44 s for the two-loop system,
//! depending on [`KernelSettings::workers`], which a calculator sets to its threads; 0.4 GB;
//! once per transport and system, shared by all threads; a cancelled monitor stops the
//! construction, [`crate::progress`]) and then transports the coefficients of all masters and `eps` orders along
//! a path in one numerical pass. Nothing symbolic happens per segment: the polynomials are
//! restricted to it with integer arithmetic, and the segment is tested exactly for
//! singular points. A two-loop transport takes about 0.3-0.7 s in the bulk of the grid,
//! about 1 s next to its collinear edges and 2-6 s around the thresholds, in the 129 GeV
//! corners and outside the grid (16 digits in double-double arithmetic); changes of the
//! mass ratio are ordinary segments.
//!
//! All of pp_hj's use of the kernel's interface is in this module.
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
//! [`PIECE_GUARD_DIGITS`] more. Where the transport's own error misses its target,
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
//! The kernel transports along straight segments between real points. A path through
//! complex kinematics ([`TransportJob::imaginary`], planned by
//! [`super::singular::complex_path`] where no record shares the target's cell) has segments
//! with a complex end. Each such segment `x(l) = a + l (b - a)` is a system of its own: the
//! system's matrices restricted to it (`A(x(l)) dx/dl`, the radicands `R(x(l))`), with
//! Gaussian rational coefficients in the real parameter `0 <= l <= 1`, which the kernel takes
//! as it is (its documented scope includes Gaussian coefficients and complex radicands, whose
//! roots it follows along the segment and whose sheets it reports). Its exact data are
//! extracted once per segment (20-40 s on one thread for the two-loop system, kept for the
//! most recent [`LINE_KERNELS`] segments; the time is reported with the kernel's own
//! construction, outside the wall-clock cap), and the transport along it takes a second or
//! two. The real segments of the path run on the system's kernel as before; the values, their
//! errors and the sheets of the roots pass from one piece to the next, and the destination
//! must be on the principal sheets. The transport's own error of a path of several pieces is
//! carried by a second pass of every piece after the first with the own errors so far as
//! the boundary errors (a kernel request takes one set of boundary errors), so complex paths
//! run their transports twice; real paths are transported exactly as before.

use std::collections::{BTreeMap, HashMap, VecDeque};
use std::sync::{Arc, Mutex, OnceLock};
use std::time::Instant;

use serde::Serialize;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::domains::float::{Complex, Float, RealLike};
use symbolica::domains::rational::Rational;
use symbolica_amflow::algebraic::{
    AlgebraicKernel, AlgebraicKinematicSystem, KernelRequest, KernelSolution, SquareRoot,
};
use symbolica_amflow::transport_cache::{RootGerm, RootSheet};
use symbolica_amflow::{FlowOptions, RunContext};

use super::engine::{Deadline, MasterTransport, RunControl, TransportJob, TransportOutcome, cancelled_transport};
use super::systems::{ParsedSystem, System};
use super::transport::{ChartCounts, StageSeconds};
use crate::progress::Stage;
use crate::qcd_amplitude::masters::ORDERS;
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

/// More guard digits for a path through complex kinematics: its pieces are separate kernel
/// runs, and the local budget of one does not see how the pieces after it amplify its
/// errors (24 working digits for 16 digits, still double-double arithmetic).
pub const PIECE_GUARD_DIGITS: u32 = 4;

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
    let x = error.to_f64();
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
    /// Threads of the construction of a kernel (with a Symbolica licence; one without). The
    /// default is 8; a calculator's transports use its threads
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

/// The kernel of one system.
struct KernelRoute {
    kernel: AlgebraicKernel,
    variables: Vec<Symbol>,
    roots: Vec<Symbol>,
    system: System,
    /// The namespace of the system's symbols (its roots name the sheets of a germ).
    namespace: String,
    /// The system as RustFlow takes it, loaded again on the first complex segment (to be
    /// restricted to it).
    restrictable: OnceLock<std::result::Result<AlgebraicKinematicSystem, String>>,
}

/// The kernel of one complex segment `x(l) = a + l (b - a)` of a path: the system restricted
/// to it (module documentation, "Complex kinematics").
struct LineKernel {
    kernel: AlgebraicKernel,
    parameter: Symbol,
}

/// The kernels of complex segments kept by a transport.
pub const LINE_KERNELS: usize = 16;

/// A line kernel, built on first use by the first transport that needs it.
type LineSlot = Arc<Mutex<Option<Arc<LineKernel>>>>;

/// The most recent line kernels (oldest evicted first).
#[derive(Default)]
struct LineCache {
    slots: HashMap<String, LineSlot>,
    order: VecDeque<String>,
}

/// One piece of a path: real straight segments through these points on the system's
/// kernel, or one complex segment on its own kernel.
enum Piece {
    Real(Vec<[Rational; 3]>),
    Line(Arc<LineKernel>),
}

/// The system restricted to the straight segment from `a` to `b` (each `(real parts,
/// imaginary parts)` of `(pp4, s, t)`): one variable, `parameter`, with `x(l) = a + l (b - a)`,
/// the matrices `sum_v A_v(x(l)) (b_v - a_v)` and the radicands `R(x(l))`.
fn restricted_system(
    full: &AlgebraicKinematicSystem,
    variables: &[Symbol],
    a: (&[Rational; 3], &[Rational; 3]),
    b: (&[Rational; 3], &[Rational; 3]),
    parameter: Symbol,
) -> AlgebraicKinematicSystem {
    let number = |re: &Rational, im: &Rational| -> Atom {
        if im.is_zero() {
            Atom::num(re.clone())
        } else {
            Atom::num(Complex::new(re.clone(), im.clone()))
        }
    };
    let l = Atom::var(parameter);
    let mut rules: HashMap<Symbol, Atom> = HashMap::new();
    let mut directions = Vec::with_capacity(3);
    for (v, &variable) in variables.iter().enumerate().take(3) {
        let start = number(&a.0[v], &a.1[v]);
        let direction = number(&(&b.0[v] - &a.0[v]), &(&b.1[v] - &a.1[v]));
        rules.insert(variable, if direction.is_zero() { start } else { &start + &(&l * &direction) });
        directions.push(direction);
    }
    let substitute = |x: &Atom| -> Atom {
        x.replace_map(|view, _, out| {
            if let AtomView::Var(var) = view
                && let Some(value) = rules.get(&var.get_symbol())
            {
                **out = value.clone();
            }
        })
    };
    let n = full.derivatives.values().next().map_or(0, Vec::len);
    let mut matrix = vec![vec![Atom::new(); n]; n];
    for (variable, direction) in variables.iter().zip(&directions) {
        let Some(source) = full.derivatives.get(variable) else {
            continue;
        };
        if direction.is_zero() {
            continue;
        }
        for (row, out) in source.iter().zip(matrix.iter_mut()) {
            for (entry, target) in row.iter().zip(out.iter_mut()) {
                if !entry.is_zero() {
                    *target = &*target + &(&substitute(entry) * direction);
                }
            }
        }
    }
    let roots = full
        .roots
        .iter()
        .map(|root| SquareRoot {
            symbol: root.symbol,
            radicand: substitute(&root.radicand).expand(),
        })
        .collect();
    AlgebraicKinematicSystem {
        epsilon: full.epsilon,
        derivatives: BTreeMap::from([(parameter, matrix)]),
        roots,
    }
}

impl KernelRoute {
    fn new(system: System, workers: usize) -> Result<KernelRoute> {
        crate::symbolic_guard::enter("building a QCD transport kernel")?;
        crate::progress::check()?;
        let namespace = format!("pp_hj_qcd_kernel_{}", system.name().replace('-', "_"));
        let parsed = ParsedSystem::load(system, &namespace)?;
        let workers = if crate::symbolic_guard::is_licensed() { workers.max(1) } else { 1 };
        if workers == 1 && system == System::TwoLoop && crate::symbolic_guard::is_licensed() {
            one_thread_hint();
        }
        // the construction checks the cancellation between its conversions: a cancelled
        // monitor stops it (the next transport builds the kernel again)
        let context = RunContext::default();
        let monitor = crate::progress::current();
        let stage = monitor.as_ref().map(|m| (m.stage(), m.snapshot().detail));
        if let Some(monitor) = &monitor {
            monitor.link(&context.cancellation.flag());
            monitor.set_stage(
                Stage::Setup,
                format!("building the {system} transport kernel on {workers} thread{} (once per calculator)", if workers == 1 { "" } else { "s" }),
            );
        }
        let built = AlgebraicKernel::new(&parsed.kinematic_system(), parsed.orders.max(ORDERS), workers, &context);
        if let (Some(monitor), Some((stage, detail))) = (&monitor, stage) {
            monitor.set_stage(stage, detail);
        }
        let kernel = match built {
            Err(_) if monitor.as_ref().is_some_and(crate::progress::Monitor::is_cancelled) => {
                return Err(Error::Cancelled(format!("the construction of the {system} transport kernel was cancelled")));
            }
            other => other?,
        };
        Ok(KernelRoute {
            kernel,
            variables: parsed.variables.clone(),
            roots: parsed.roots.iter().map(|root| root.symbol).collect(),
            system,
            namespace,
            restrictable: OnceLock::new(),
        })
    }

    /// The system as RustFlow takes it, in the namespace of the kernel (loaded on first use).
    fn restrictable(&self) -> Result<&AlgebraicKinematicSystem> {
        self.restrictable
            .get_or_init(|| {
                ParsedSystem::load(self.system, &self.namespace)
                    .map(|parsed| parsed.kinematic_system())
                    .map_err(|e| e.to_string())
            })
            .as_ref()
            .map_err(|e| Error::InvalidInput(e.clone()))
    }

    /// The parameter of the restricted systems.
    fn parameter(&self) -> Symbol {
        symbolica::symbol!(&format!("{}::segment_parameter", self.namespace))
    }

    fn coordinates(&self, point: &[Rational; 3]) -> BTreeMap<Symbol, Atom> {
        self.variables
            .iter()
            .zip(point)
            .map(|(symbol, value)| (*symbol, Atom::num(value.clone())))
            .collect()
    }

    /// The principal sheet of every root (`None` for a system without roots).
    fn principal(&self) -> Option<RootGerm> {
        (!self.roots.is_empty()).then(|| RootGerm {
            sheets: self.roots.iter().map(|&symbol| (symbol, RootSheet::Principal)).collect(),
        })
    }
}

/// Print once per process that the two-loop kernel is being built on one thread while the
/// machine has more (the calculator's threads, default 1, bound it).
fn one_thread_hint() {
    static HINTED: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
    let more = std::thread::available_parallelism().map_or(1, std::num::NonZeroUsize::get);
    if more > 1 && !HINTED.swap(true, std::sync::atomic::Ordering::Relaxed) {
        eprintln!(
            "pp_hj: building the two-loop transport kernel on 1 thread (about a minute, once per calculator); pass \
             threads=N (Python), --threads N (command line) or CalculatorBuilder::threads to shorten it"
        );
    }
}

/// What one attempt of a transport ran with.
#[derive(Clone, Copy, Debug)]
struct Attempt {
    /// Digits and guard digits of the local error budget of every chart.
    working: u32,
}

/// The kernel of one system, built on first use by the first transport that needs it (the
/// others wait for it).
type RouteSlot = Arc<Mutex<Option<Arc<KernelRoute>>>>;

/// RustFlow's single-pass kernel as a [`MasterTransport`] (module documentation): one
/// kernel per system, built on first use.
pub struct KernelTransport {
    settings: KernelSettings,
    routes: Mutex<HashMap<System, RouteSlot>>,
    lines: Mutex<LineCache>,
}

impl Default for KernelTransport {
    fn default() -> Self {
        Self::new(KernelSettings::default())
    }
}

impl std::fmt::Debug for KernelTransport {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("KernelTransport")
            .field("settings", &self.settings)
            .finish_non_exhaustive()
    }
}

impl KernelTransport {
    /// A transport with the given settings.
    pub fn new(settings: KernelSettings) -> KernelTransport {
        KernelTransport {
            settings,
            routes: Mutex::new(HashMap::new()),
            lines: Mutex::new(LineCache::default()),
        }
    }

    /// The settings.
    pub fn settings(&self) -> KernelSettings {
        self.settings
    }

    /// The kernel of a system, built on first use; returns it and the seconds spent
    /// building. A build that fails is tried again by the next transport.
    fn route(&self, system: System) -> Result<(Arc<KernelRoute>, f64)> {
        let slot = {
            let mut routes = self.routes.lock().unwrap_or_else(|e| e.into_inner());
            routes.entry(system).or_insert_with(|| Arc::new(Mutex::new(None))).clone()
        };
        // another call may be building the kernel: wait for it, but stop when cancelled
        let mut guard = crate::progress::lock(&slot)?;
        if let Some(route) = guard.as_ref() {
            return Ok((route.clone(), 0.0));
        }
        let clock = Instant::now();
        let route = Arc::new(KernelRoute::new(system, self.settings.workers)?);
        *guard = Some(route.clone());
        Ok((route, clock.elapsed().as_secs_f64()))
    }

    /// The digits of a job's first attempt (module documentation, "Precision").
    pub fn digits_for(&self, job: &TransportJob<'_>) -> u32 {
        match self.settings.digits {
            Some(digits) => digits.max(MIN_DIGITS),
            None => first_digits(job.target, relative_to_unit(job.values, job.errors)),
        }
    }

    /// The kernel of the complex segment from `a` to `b` (each `(real parts, imaginary
    /// parts)`), built on first use; returns it and the seconds spent building.
    fn line(
        &self,
        route: &KernelRoute,
        a: (&[Rational; 3], &[Rational; 3]),
        b: (&[Rational; 3], &[Rational; 3]),
    ) -> Result<(Arc<LineKernel>, f64)> {
        let key = [a.0, a.1, b.0, b.1]
            .iter()
            .flat_map(|point| point.iter().map(ToString::to_string))
            .fold(route.system.name().to_string(), |key, x| format!("{key};{x}"));
        let slot = {
            let mut lines = self.lines.lock().unwrap_or_else(|e| e.into_inner());
            if !lines.slots.contains_key(&key) {
                lines.order.push_back(key.clone());
                while lines.order.len() > LINE_KERNELS {
                    if let Some(old) = lines.order.pop_front() {
                        lines.slots.remove(&old);
                    }
                }
            }
            lines.slots.entry(key).or_insert_with(|| Arc::new(Mutex::new(None))).clone()
        };
        let mut guard = crate::progress::lock(&slot)?;
        if let Some(line) = guard.as_ref() {
            return Ok((line.clone(), 0.0));
        }
        let clock = Instant::now();
        crate::symbolic_guard::enter("building the kernel of a complex segment")?;
        let parameter = route.parameter();
        let system = restricted_system(route.restrictable()?, &route.variables, a, b, parameter);
        let workers = if crate::symbolic_guard::is_licensed() { self.settings.workers.max(1) } else { 1 };
        let context = RunContext::default();
        let monitor = crate::progress::current();
        let stage = monitor.as_ref().map(|m| (m.stage(), m.snapshot().detail));
        if let Some(monitor) = &monitor {
            monitor.link(&context.cancellation.flag());
            monitor.set_stage(
                Stage::Setup,
                format!("building the {} kernel of a segment through complex kinematics", route.system),
            );
        }
        let built = AlgebraicKernel::new(&system, ORDERS, workers, &context);
        if let (Some(monitor), Some((stage, detail))) = (&monitor, stage) {
            monitor.set_stage(stage, detail);
        }
        let kernel = match built {
            Err(_) if monitor.as_ref().is_some_and(crate::progress::Monitor::is_cancelled) => {
                return Err(Error::Cancelled(
                    "the construction of the kernel of a complex segment was cancelled".into(),
                ));
            }
            other => other?,
        };
        let line = Arc::new(LineKernel { kernel, parameter });
        *guard = Some(line.clone());
        Ok((line, clock.elapsed().as_secs_f64()))
    }

    /// The pieces of a job's path through complex kinematics: runs of real segments, and
    /// every complex segment with its kernel; with the seconds spent building those.
    fn pieces(&self, route: &KernelRoute, job: &TransportJob<'_>) -> Result<(Vec<Piece>, f64)> {
        let zero: [Rational; 3] = std::array::from_fn(|_| Rational::zero());
        let mut points: Vec<(&[Rational; 3], &[Rational; 3])> = vec![(job.start, &zero)];
        points.extend(job.path.iter().zip(job.imaginary));
        let real = |im: &[Rational; 3]| im.iter().all(Rational::is_zero);
        let mut pieces = Vec::new();
        let mut run: Vec<[Rational; 3]> = Vec::new();
        let mut seconds = 0.0;
        for pair in points.windows(2) {
            let (a, b) = (pair[0], pair[1]);
            if real(a.1) && real(b.1) {
                if run.is_empty() {
                    run.push(a.0.clone());
                }
                run.push(b.0.clone());
            } else {
                if !run.is_empty() {
                    pieces.push(Piece::Real(std::mem::take(&mut run)));
                }
                let (line, built) = self.line(route, a, b)?;
                seconds += built;
                pieces.push(Piece::Line(line));
            }
        }
        if !run.is_empty() {
            pieces.push(Piece::Real(run));
        }
        Ok((pieces, seconds))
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
    /// transport's own errors are checked against the job's target by the caller. A path
    /// through complex kinematics runs on its `pieces`.
    fn attempt(
        &self,
        route: &KernelRoute,
        pieces: Option<&[Piece]>,
        job: &TransportJob<'_>,
        attempt: Attempt,
        max_steps: usize,
        context: &RunContext,
    ) -> Result<KernelSolution> {
        if let Some(pieces) = pieces {
            return self.attempt_pieces(route, pieces, job, attempt, max_steps, context);
        }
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
        let end = route.coordinates(destination);
        let stops: Vec<_> = waypoints.iter().map(|p| route.coordinates(p)).collect();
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

    /// One attempt along a path through complex kinematics (module documentation, "Complex
    /// kinematics"): every piece with the values, errors and root sheets the one before left;
    /// every piece after the first a second time with the transport's own errors so far as
    /// its boundary errors, which carries them along. The second pass repeats charts of the
    /// first; it shares the cancellation (the wall-clock cap, a cancelled monitor) but not the
    /// count of charts, which measures the first pass. The solution is the last piece's,
    /// with the own errors of the whole path, its largest working precision and the steps of
    /// the first pass.
    fn attempt_pieces(
        &self,
        route: &KernelRoute,
        pieces: &[Piece],
        job: &TransportJob<'_>,
        attempt: Attempt,
        max_steps: usize,
        context: &RunContext,
    ) -> Result<KernelSolution> {
        let flow = FlowOptions {
            digits: 1,
            guard_digits: attempt.working - 1,
            series_order: self.settings.series_order,
            max_steps,
            ..Default::default()
        };
        let germ = route.principal();
        let errors: Vec<Vec<Float>> = job
            .errors
            .iter()
            .map(|row| row.iter().map(|&e| Float::with_val(53, e)).collect())
            .collect();
        let quiet = RunContext {
            cancellation: context.cancellation.clone(),
            progress: None,
        };
        let run = |piece: &Piece,
                   values: &[Vec<Complex<Float>>],
                   errors: &[Vec<Float>],
                   germ: Option<&RootGerm>,
                   complete: bool,
                   context: &RunContext|
         -> Result<KernelSolution> {
            Ok(match piece {
                Piece::Real(points) => {
                    let (first, rest) = points.split_first().expect("a run has two points");
                    let (last, middle) = rest.split_last().expect("a run has two points");
                    let (source, end) = (route.coordinates(first), route.coordinates(last));
                    let stops: Vec<_> = middle.iter().map(|p| route.coordinates(p)).collect();
                    let request = KernelRequest::new(&source, &end, germ, values, errors, BOUNDARY_DIGITS)
                        .with_complete_errors(complete);
                    route.kernel.transport_path(&request, &stops, &flow, context)?
                }
                Piece::Line(line) => {
                    let source = BTreeMap::from([(line.parameter, Atom::num(0))]);
                    let end = BTreeMap::from([(line.parameter, Atom::num(1))]);
                    let request = KernelRequest::new(&source, &end, germ, values, errors, BOUNDARY_DIGITS)
                        .with_complete_errors(complete);
                    line.kernel.transport_path(&request, &[], &flow, context)?
                }
            })
        };
        let mut current: Option<KernelSolution> = None;
        let mut own: Option<Vec<Vec<Float>>> = None;
        let (mut steps, mut rejected, mut bits) = (0, 0, 0);
        for piece in pieces {
            let (values, total, start) = match &current {
                None => (job.values, &errors[..], germ.as_ref()),
                Some(previous) => (&previous.coefficients[..], &previous.errors[..], previous.germ.as_ref()),
            };
            let next = run(piece, values, total, start, current.is_some(), context)?;
            let next_own = match &own {
                None => next.transport_errors.clone(),
                Some(so_far) => run(piece, values, so_far, start, true, &quiet)?.errors,
            };
            steps += next.diagnostics.steps;
            rejected += next.diagnostics.rejected_steps;
            bits = bits.max(next.working_bits);
            own = Some(next_own);
            current = Some(next);
        }
        let mut solution = current.ok_or_else(|| Error::InvalidInput("an empty transport path".into()))?;
        // The roots must arrive on the principal sheet of the destination.
        if solution.germ != germ {
            return Err(Error::Unsupported(
                "the path through complex kinematics ends on a root sheet other than the physical one".into(),
            ));
        }
        solution.transport_errors = own.expect("a path has a piece");
        solution.working_bits = bits;
        solution.diagnostics.steps = steps;
        solution.diagnostics.rejected_steps = rejected;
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
        let (route, mut route_seconds) = self.route(job.system)?;
        // the kernels of the complex segments, built before the clock of the budget starts,
        // as the system's kernel is
        let pieces = if job.is_complex() {
            let (pieces, seconds) = self.pieces(&route, job)?;
            route_seconds += seconds;
            Some(pieces)
        } else {
            None
        };
        crate::symbolic_guard::enter("running a QCD transport")?;
        let limit = job.chart_limit();
        let digits = self.digits_for(job);
        let target = 10f64.powi(-(digits as i32));
        // the charts of every segment and attempt; a cancellation before the first one
        // beyond the limit, and at once when the monitor is cancelled
        let control = RunControl::new(limit);
        let context = &control.context;
        let clock = Instant::now();
        let deadline = Deadline::arm(context, job.budget.seconds)?;
        let budget_error = |error: Option<&Error>| -> Option<Error> {
            let elapsed = clock.elapsed().as_secs_f64();
            let used = control.charts();
            if control.over() {
                Some(Error::Budget(format!(
                    "the transport built its {limit} Taylor chart{} in {elapsed:.1} s without reaching the end of \
                     the path",
                    if limit == 1 { "" } else { "s" }
                )))
            } else if Deadline::fired(&deadline) {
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
        let pieces_guard = if pieces.is_some() { PIECE_GUARD_DIGITS } else { 0 };
        let mut attempt = Attempt {
            working: (digits + guard_digits(digits) + pieces_guard).min(MAX_WORKING_DIGITS),
        };
        let mut notes = Vec::new();
        let mut escalations = 0;
        // the best attempt that reached the destination but missed its target (the smallest
        // miss): kept when a repetition with more digits cannot finish, so that the point is
        // served with its honest (larger) errors instead of failing
        let mut finished: Option<(KernelSolution, u32, f64)> = None;
        let (solution, target_met) = loop {
            let max_steps = limit.saturating_mul(PROPOSALS_PER_CHART);
            let miss = match self.attempt(&route, pieces.as_deref(), job, attempt, max_steps, context) {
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
    use super::*;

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
