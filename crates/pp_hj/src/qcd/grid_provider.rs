//! The two-loop QCD form factors (and the one-loop amplitudes to `eps^2`) at any physical
//! point, from the master integrals of the QCD boundary grid: [`GridProvider`], the
//! [`QcdFormFactorProvider`] that pp_hj registers by default.
//!
//! # From a request to the form factors
//!
//! For a piece (a [`Contribution`]), a subprocess and a batch of points (pp_hj's `s, t, u`
//! at the batch's `mH^2`), at every point:
//!
//! 1. **Exact point.** The binary64 invariants `t`, `u`, the Higgs and quark masses become
//!    exact rationals (the shortest decimal that rounds to each binary64 value, so that a
//!    decimal input such as `MT = 173.0547` is taken as written); `s = mH^2 - t - u`. A mass
//!    whose ratio to `mH` is the grid's ([`TwoLoopInputs::top_on_grid`],
//!    [`TwoLoopInputs::bottom_on_grid`]) is taken as the grid's exactly.
//! 2. **Amplitude set and orientation** (as the plugin, never its defective `qqhg3` files):
//!
//!    | subprocess | set | invariants | form factors |
//!    |---|---|---|---|
//!    | `g g > H g` | `gghg` | `(s, t)`, or `(s, u)` and Bose symmetry when `|u| < |t|` | as given |
//!    | `q q~ > H g` / `q~ q > H g` | `qqhg1` | `(s, t)` / `(s, u)` | as given |
//!    | `q g > H q` / `g q > H q` | `qqhg2` | `(s, t)` / `(s, u)` | as given |
//!    | `q~ g > H q~` / `g q~ > H q~` | `qqhg2` | `(s, t)` / `(s, u)` | `FF1 <-> FF2` |
//!
//!    The `g g > H g` coefficients lose many digits where `u_ch` is small; the provider
//!    evaluates them on the side `|t_ch| <= |u_ch|` and maps the form factors back with
//!    Bose symmetry ([`crate::tensor::bose_image`]).
//! 3. **Pruning.** Only the master vectors the piece needs are obtained
//!    ([`QcdPiece::needs`]): one- and two-loop at the loop mass of a `*qcd` or same-mass
//!    bubble piece, the one-loop vectors of both masses for the two-mass pieces `ytmb`,
//!    `ybmt` (the two-mass masters factorise). A request with top pieces only never touches
//!    the bottom banks.
//! 4. **Masters.** The vectors come from the [`MasterEngine`]: bank nodes, or transports
//!    from the nearest admissible record ([`crate::masters::engine`]) with RustFlow's
//!    single-pass kernel ([`GridProviderOptions::transport`]: about half a second for a
//!    two-loop transport in the bulk of the grid, a few seconds in its corners; the general
//!    route, minutes per transport, for validation). They are obtained at
//!    one orientation per point (the side `|t| <= |u|`) and relabelled `t <-> u` where
//!    the set is evaluated at the other ([`crate::qcd_amplitude::masters::MasterValues::swap_tu`]),
//!    so every orientation and piece at a point pays the transports once. Batches run their
//!    transports in parallel ([`GridProvider::prepare`] gathers every piece of a request
//!    first).
//! 5. **Form factors.** Evaluator #2 with its precision ladder
//!    ([`QcdFormFactorEvaluator`], [`GridProviderOptions::target`]), then pp_hj's
//!    normalisation ([`super::one_loop::from_plugin`]).
//!
//! Errors: the estimates of the ladder (rounding, binary64 output and the propagated master
//! errors) and what is dropped beyond `eps^-2` and `L^2`. The master errors are those of
//! the bank records, and for a transported vector those of its source carried along the
//! path coefficient by coefficient plus the transport's own
//! ([`crate::masters::engine`], "Errors of transported vectors"); the transports aim at
//! [`TRANSPORT_TARGET_MARGIN`] times the ladder's target for their own error. A point that cannot be served is an error in its slot (its message starts with
//! the point's `sqrt(s)` and `z`): [`Error::Budget`] when a transport uses up its budget
//! ([`crate::masters::engine::TransportBudget`], [`GridProviderOptions::engine`]),
//! [`Error::Transport`] when a transport fails otherwise, [`Error::Cache`] when no record
//! can reach the point. A missing bank ([`Error::MissingBank`]) or a missing Symbolica
//! licence fails the whole call.
//!
//! # Refused points
//!
//! * `t = u` exactly (checked on the exact rationals): the two-loop `gghg` and `qqhg1`
//!   coefficients of `ytqcd` and `ybqcd` have a spurious singularity there and the
//!   two-loop differential equations a singular locus; every two-loop piece is refused with
//!   [`Error::Accuracy`]. Points next to it are served with errors growing like
//!   `(z - 1/2)^-2` (the coefficients' cancellations and the transported errors), as long
//!   as the transports reach them: at `sqrt(s)` = 1 TeV the default budget serves
//!   `|z - 1/2|` = 1e-5 (two-loop bottom form factors to 2e-6 of their scale) but not 1e-6
//!   ([`Error::Budget`]); from about 1e-8 the transport is refused for its error
//!   ([`Error::Transport`]).
//! * Points on another singular locus of the masters' differential equations (for example
//!   `s = 4 mt^2`) are refused with [`Error::Kinematics`] by the engine.
//! * The region policy ([`RegionPolicy`]) decides about points outside the grid's range.
//! * Where no record of a system shares the target's cell of its singular set (below the
//!   grid's lowest energy at large angles, for the two-loop top system where `z > 0.79` and
//!   `t > -545 GeV^2` or `z < 0.21` and `u > -545 GeV^2`; for the two-loop bottom system below
//!   125.07 GeV; two slivers of the two-loop top system inside the grid's range,
//!   `sqrt(s)` = 346.11..346.90 GeV at `z < 0.00524` and `z > 0.99476`; beyond the grid's
//!   angles for the two-loop bottom system, `z < 0.00113` and `z > 0.99887`), the masters
//!   are transported along a path through complex kinematics with the `+i0` continuation
//!   ([`crate::masters::singular`], "Complex kinematics"). Only where no such path can be
//!   planned do the pieces that need that system fail with [`Error::Cache`] naming the loci
//!   in the way.
//! * A transport that uses up its budget fails with [`Error::Budget`] for its point
//!   ([`crate::masters::engine::TransportBudget`]). The kernel serves every point of the
//!   grid's range and outside it within its default budget; on the general route the
//!   two-loop top transports next to the grid's collinear edges and far outside its range
//!   need far more Taylor charts than in the bulk.
//!
//! # Threads and the licence
//!
//! With a Symbolica licence the transports and the coefficient evaluations of a batch run
//! on a private pool of [`GridProviderOptions::threads`] threads; without one, on the
//! calling thread (both transports use Symbolica: the kernel for its construction and the
//! coordinates of every transport, the general route for every segment, see
//! [`crate::symbolic_guard`]). The `Calculator` passes its own thread count
//! (`--threads`, Python `threads=`, default 1: the transports one after the other).

use std::collections::{HashMap, HashSet, VecDeque};
use std::sync::{Arc, Mutex, OnceLock};
use std::time::Instant;

use rayon::prelude::*;
use serde::Serialize;
use symbolica::domains::float::Complex;
use symbolica::domains::rational::Rational;

use super::one_loop;
use super::options::Scheme;
use super::provider::{LaurentFormFactors, QcdFormFactorProvider, TwoLoopInputs};
use super::subprocess::{Channel, Subprocess};
use crate::kinematics::{KinematicsBatch, Mandelstam};
use crate::masters::System;
use crate::masters::banks::Mass;
use crate::masters::engine::{EngineOptions, MasterEngine, MasterTransport, MasterVector, QcdTransport, RegionPolicy, VectorOrigin, VectorRequest};
use crate::params::decimal_from_f64;
use crate::progress::Stage;
use crate::qcd_amplitude::coefficients::{AmplitudeSet, CounterTermSettings, QcdPiece, QcdPoint};
use crate::qcd_amplitude::form_factors::{Arithmetic, QcdFormFactorEvaluator, QcdFormFactors, QcdRequest};
use crate::qcd_amplitude::labels::MassLabel;
use crate::qcd_amplitude::masters::{MasterRules, MasterValues};
use crate::tensor::bose_image;
use crate::{Contribution, Error, ErrorKind, Result};

type C = Complex<f64>;

/// The default relative target of the coefficient ladder (on each form factor's scale).
pub const DEFAULT_TARGET: f64 = 1e-11;

/// The default largest MPFR precision of the coefficient ladder (bits).
pub const DEFAULT_MAX_BITS: u32 = 848;

/// The default number of results kept.
pub const DEFAULT_RESULT_ENTRIES: usize = 4096;

/// The number of per-point reports kept ([`GridProvider::reports`]).
pub const REPORT_ENTRIES: usize = 4096;

/// The largest number of transports run at once by default with a licence.
pub const DEFAULT_MAX_THREADS: usize = 8;

/// The transports aim at this times the ladder's target ([`GridProviderOptions::target`])
/// for their own error, relative to `max(1, |coefficient|)`, unless
/// [`EngineOptions::transport_target`] is smaller: five digits for the cancellations of
/// the coefficients. The default target, 1e-11, gives the engine's default transport
/// target, 1e-16.
pub const TRANSPORT_TARGET_MARGIN: f64 = 1e-5;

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

/// Options of a [`GridProvider`].
#[derive(Clone, Debug)]
pub struct GridProviderOptions {
    /// The master engine: banks, snap, region policy, vector cache, transport budget
    /// (the kernel's by default: with the general route use
    /// [`QcdTransport::default_budget`], or [`GridProviderOptions::with_transport`]).
    pub engine: EngineOptions,
    /// The transport of the masters ([`GridProvider::new`]): the kernel (default) or the
    /// general route.
    pub transport: QcdTransport,
    /// Relative target of the coefficient ladder on each form factor's scale
    /// ([`DEFAULT_TARGET`]); the master errors are reported, not reduced.
    pub target: f64,
    /// Largest MPFR precision of the coefficient ladder ([`DEFAULT_MAX_BITS`]).
    pub max_bits: u32,
    /// Threads of the private pool (`None`: with a licence the available parallelism up to
    /// [`DEFAULT_MAX_THREADS`], without one 1).
    pub threads: Option<usize>,
    /// Results kept ([`DEFAULT_RESULT_ENTRIES`]).
    pub result_entries: usize,
    /// Evaluate `g g > H g` on the side `|t_ch| <= |u_ch|` and map back with Bose symmetry
    /// (default `true`; `false` evaluates the set at `(s, t)` always, for checks).
    pub bose_orientation: bool,
    /// Relative distance within which a quark's mass ratio `m^2/mH^2` is taken to be the
    /// grid's ([`DEFAULT_MASS_SNAP`]): a mass given with 17 digits, such as
    /// `MT = 173.05466381079324`, uses the grid's records without a transport in the mass,
    /// with the effect of the difference added to the error estimates.
    pub mass_snap: f64,
}

/// The default [`GridProviderOptions::mass_snap`].
pub const DEFAULT_MASS_SNAP: f64 = 1e-13;

/// Factor applied to the relative offset of a snapped mass ratio, as the error estimate
/// of using the grid's mass.
pub const MASS_SNAP_SAFETY: f64 = 1e3;

impl Default for GridProviderOptions {
    fn default() -> Self {
        GridProviderOptions {
            engine: EngineOptions::default(),
            transport: QcdTransport::default(),
            target: DEFAULT_TARGET,
            max_bits: DEFAULT_MAX_BITS,
            threads: None,
            result_entries: DEFAULT_RESULT_ENTRIES,
            bose_orientation: true,
            mass_snap: DEFAULT_MASS_SNAP,
        }
    }
}

impl GridProviderOptions {
    /// The default options with another transport and that transport's default budget.
    pub fn with_transport(transport: QcdTransport) -> GridProviderOptions {
        let mut options = GridProviderOptions {
            transport,
            ..GridProviderOptions::default()
        };
        options.engine.budget = transport.default_budget();
        options
    }

    /// The transport target of the engine: [`EngineOptions::transport_target`], or
    /// [`TRANSPORT_TARGET_MARGIN`] times the ladder's target if that is smaller.
    pub fn transport_target(&self) -> f64 {
        self.engine.transport_target.min(self.target * TRANSPORT_TARGET_MARGIN)
    }
}

/// A point of a request in exact arithmetic (GeV^2).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct ExactPoint {
    s: Rational,
    t: Rational,
    u: Rational,
    mh2: Rational,
    /// `mt^2` and `mb^2` (zero for a massless bottom).
    mt2: Rational,
    mb2: Rational,
    /// The relative offsets (binary64 bits; 0 when exact) of the top and bottom mass
    /// ratios snapped to the grid's, and of the point moved onto a stored one
    /// ([`GridProvider::settle`]).
    offsets: [u64; 3],
}

impl ExactPoint {
    /// `sqrt(s)` in GeV and `z = -t/(s - mH^2)` (pp_hj's `t`), for messages.
    fn describe(&self) -> String {
        let z = if self.s == self.mh2 { f64::NAN } else { (-(&self.t / &(&self.s - &self.mh2))).to_f64() };
        format!("sqrt(s) = {:.6} GeV, z = {z:.6}", self.s.to_f64().sqrt())
    }

    /// The point of `points[index]` with the masses of `inputs`; a mass ratio within
    /// `mass_snap` of the grid's is the grid's.
    fn new(points: &KinematicsBatch<f64>, index: usize, inputs: &TwoLoopInputs, mass_snap: f64) -> Result<ExactPoint> {
        let k = points.get(index);
        let mh2 = decimal_from_f64(inputs.mh2)?;
        let t = decimal_from_f64(k.t)?;
        let u = decimal_from_f64(k.u)?;
        let s = &(&mh2 - &t) - &u;
        let mass2 = |on_grid: bool, ratio: (i64, i64), m: f64| -> Result<(Rational, f64)> {
            let grid = &mh2 * &Rational::from(ratio);
            if on_grid {
                return Ok((grid, 0.0));
            }
            if !(m > 0.0) {
                return Ok((Rational::zero(), 0.0));
            }
            let m = decimal_from_f64(m)?;
            let m2 = &m * &m;
            let offset = (&(&m2 / &grid) - &Rational::from(1)).to_f64().abs();
            if offset <= mass_snap { Ok((grid, offset)) } else { Ok((m2, 0.0)) }
        };
        let (mt2, top) = mass2(inputs.top_on_grid, (23, 12), inputs.mt)?;
        let (mb2, bottom) = mass2(inputs.bottom_on_grid, (441, 390625), inputs.mb)?;
        Ok(ExactPoint {
            s,
            t,
            u,
            mh2,
            mt2,
            mb2,
            offsets: [top.to_bits(), bottom.to_bits(), 0],
        })
    }

    /// The point moved onto `node`, the stored point `(pp4, s, x)` of `request` (made at this
    /// point, in units of its loop mass squared, the masters' orientation): the invariants,
    /// and the loop mass if the stored mass ratio differs, become the stored ones; `offset`
    /// is recorded.
    fn moved_to(&self, request: &VectorRequest, node: &[Rational; 3], offset: f64) -> ExactPoint {
        let m2 = &self.mh2 / &node[0];
        let s = &node[1] * &m2;
        let x = &node[2] * &m2;
        let other = &(&self.mh2 - &s) - &x;
        let (t, u) = if self.t_side() { (x, other) } else { (other, x) };
        let mut moved = ExactPoint {
            s,
            t,
            u,
            ..self.clone()
        };
        match request.mass {
            Mass::Top => moved.mt2 = m2,
            Mass::Bottom => moved.mb2 = m2,
        }
        moved.offsets[2] = f64::from_bits(self.offsets[2]).max(offset).to_bits();
        moved
    }

    /// The largest snapped offset (masses and point) that matters for a piece.
    fn mass_offset(&self, piece: QcdPiece) -> f64 {
        let needs = piece.needs();
        let mut offset = f64::from_bits(self.offsets[2]);
        if needs[0] || needs[2] {
            offset = offset.max(f64::from_bits(self.offsets[0]));
        }
        if needs[1] || needs[3] {
            offset = offset.max(f64::from_bits(self.offsets[1]));
        }
        offset
    }

    /// Whether `|t| <= |u|`: the orientation at which the masters are obtained.
    fn t_side(&self) -> bool {
        self.t.abs() <= self.u.abs()
    }

    /// The master point `(pp4, s, x)` of the loop mass squared `m2` with `x` the invariant
    /// of the masters' orientation.
    fn master_point(&self, m2: &Rational) -> [Rational; 3] {
        let x = if self.t_side() { &self.t } else { &self.u };
        [&self.mh2 / m2, &self.s / m2, x / m2]
    }
}

/// What a result depends on.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct ResultKey {
    piece: QcdPiece,
    subprocess: Subprocess,
    point: ExactPoint,
    nf: u8,
    mass_on_shell: bool,
    yukawa_on_shell: bool,
}

/// The results kept (oldest dropped first).
struct ResultCache {
    entries: HashMap<ResultKey, LaurentFormFactors>,
    order: VecDeque<ResultKey>,
    capacity: usize,
}

impl ResultCache {
    fn insert(&mut self, key: ResultKey, value: LaurentFormFactors) {
        if self.entries.insert(key.clone(), value).is_none() {
            self.order.push_back(key);
        }
        while self.entries.len() > self.capacity.max(1) {
            let Some(oldest) = self.order.pop_front() else { break };
            self.entries.remove(&oldest);
        }
    }
}

/// Where the masters of a point came from and what the point cost: one report per piece
/// and point evaluated ([`GridProvider::reports`]).
#[derive(Clone, Debug, Serialize)]
pub struct PointReport {
    /// The piece (`ytqcd`, ...).
    pub piece: &'static str,
    /// The subprocess (`g g > H g`, ...).
    pub subprocess: &'static str,
    /// `(s, t, u)` in GeV^2.
    pub point: [f64; 3],
    /// The master vectors: `(system, grid mass, origin, seconds)`.
    pub vectors: Vec<VectorReport>,
    /// Seconds to turn the vectors into the amplitudes' masters.
    pub masters_seconds: f64,
    /// Seconds of the coefficient ladder.
    pub form_factor_seconds: f64,
    /// The arithmetic the ladder settled on.
    pub arithmetic: String,
    /// The relative error estimate of the returned orders (`eps^-2..eps^0` at two loops,
    /// `eps^0..eps^2` at one loop, `L^0..L^2`; rounding, masters, dropped terms) on each
    /// form factor's scale, in pp_hj's normalisation.
    pub kept_relative_error: f64,
    /// The ladder's relative error estimate (rounding and masters) on the form factors'
    /// scales, over every order it computed (also the vanishing `eps^-3` and `L^3, L^4`).
    pub relative_error: f64,
    /// Its master part.
    pub master_relative_error: f64,
    /// Whether the ladder met its target.
    pub target_met: bool,
    /// Whether the form factors were evaluated at the Bose-symmetric orientation.
    pub bose_swapped: bool,
}

/// One master vector of a [`PointReport`].
#[derive(Clone, Debug, Serialize)]
pub struct VectorReport {
    /// `qcd-1l` or `qcd-2l`.
    pub system: &'static str,
    /// `top` or `bottom`.
    pub mass: &'static str,
    /// Where the vector came from.
    pub origin: VectorOrigin,
    /// What it cost (when it was obtained; a vector from the cache is reported with its
    /// original cost).
    pub seconds: crate::masters::engine::VectorSeconds,
}

/// The QCD form factors from the boundary grid (module documentation).
pub struct GridProvider {
    options: GridProviderOptions,
    engine: Arc<MasterEngine>,
    /// Whether the vectors come from the official banks only ([`Self::official_view`]).
    official_only: bool,
    pool: OnceLock<Option<Arc<rayon::ThreadPool>>>,
    results: Mutex<ResultCache>,
    reports: Mutex<VecDeque<PointReport>>,
}

impl std::fmt::Debug for GridProvider {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("GridProvider")
            .field("options", &self.options)
            .field("engine", &self.engine)
            .finish()
    }
}

impl Default for GridProvider {
    fn default() -> Self {
        Self::new(GridProviderOptions::default())
    }
}

/// A per-point failure as a value that can be copied into several slots.
#[derive(Clone, Debug)]
struct Failure {
    kind: ErrorKind,
    message: String,
}

impl Failure {
    fn of(error: &Error) -> Failure {
        Failure {
            kind: error.kind(),
            message: error.message(),
        }
    }

    fn error(&self) -> Error {
        self.kind.with_message(self.message.clone())
    }
}

/// Whether an error concerns the whole call rather than one point: no licence, no bank,
/// a cancellation.
fn is_global(error: &Error) -> bool {
    crate::symbolic_guard::is_licence_error(error) || matches!(error, Error::MissingBank(_) | Error::Cancelled(_))
}

/// The threads of the batch work for `options` ([`GridProvider::threads`]).
fn threads_of(options: &GridProviderOptions) -> usize {
    crate::platform::threads(match options.threads {
        Some(n) => n.max(1),
        None if crate::symbolic_guard::is_licensed() => std::thread::available_parallelism()
            .map_or(1, |n| n.get())
            .min(DEFAULT_MAX_THREADS),
        None => 1,
    })
}

impl GridProvider {
    /// A provider with the transport of [`GridProviderOptions::transport`] (RustFlow's
    /// single-pass kernel by default).
    pub fn new(options: GridProviderOptions) -> GridProvider {
        // the kernels are built on the provider's threads (one by default in a calculator)
        let transport = options.transport.build_with_workers(threads_of(&options));
        Self::with_transport(options, transport)
    }

    /// A provider with another transport of the masters ([`GridProviderOptions::transport`]
    /// is then not used).
    pub fn with_transport(options: GridProviderOptions, transport: Arc<dyn MasterTransport>) -> GridProvider {
        let engine = Arc::new(MasterEngine::new(options.engine.clone(), transport));
        engine.set_transport_target(options.transport_target());
        let capacity = options.result_entries;
        GridProvider {
            options,
            engine,
            official_only: false,
            pool: OnceLock::new(),
            results: Mutex::new(ResultCache {
                entries: HashMap::new(),
                order: VecDeque::new(),
                capacity,
            }),
            reports: Mutex::new(VecDeque::new()),
        }
    }

    /// The same provider without the grown layers of the grid: its master vectors come from
    /// the official banks only ([`MasterEngine::vector_official`]), as without growth. It
    /// shares the engine (kernels, banks) and keeps results of its own. The `Calculator`
    /// evaluates with it the points that miss their precision target when grown records are
    /// in use ([`crate::masters::grow`]).
    pub fn official_view(&self) -> GridProvider {
        let capacity = self.options.result_entries;
        GridProvider {
            options: self.options.clone(),
            engine: self.engine.clone(),
            official_only: true,
            pool: OnceLock::new(),
            results: Mutex::new(ResultCache {
                entries: HashMap::new(),
                order: VecDeque::new(),
                capacity,
            }),
            reports: Mutex::new(VecDeque::new()),
        }
    }

    /// The vector of a request, from the official banks only for an official view.
    fn vector(&self, request: &VectorRequest) -> Result<Arc<MasterVector>> {
        if self.official_only { self.engine.vector_official(request) } else { self.engine.vector(request) }
    }

    /// The default provider: the banks of [`crate::masters::banks::default_bank_dirs`], the
    /// kernel, the default options.
    pub fn shared_default() -> Arc<GridProvider> {
        Arc::new(GridProvider::default())
    }

    /// The options.
    pub fn options(&self) -> &GridProviderOptions {
        &self.options
    }

    /// The master engine.
    pub fn engine(&self) -> &Arc<MasterEngine> {
        &self.engine
    }

    /// The per-point reports so far (the latest [`REPORT_ENTRIES`]).
    pub fn reports(&self) -> Vec<PointReport> {
        self.reports.lock().unwrap_or_else(|e| e.into_inner()).iter().cloned().collect()
    }

    /// Forget the reports.
    pub fn clear_reports(&self) {
        self.reports.lock().unwrap_or_else(|e| e.into_inner()).clear();
    }

    /// The number of threads of the batch work.
    pub fn threads(&self) -> usize {
        threads_of(&self.options)
    }

    /// Whether the batch work runs on several threads.
    fn parallel(&self) -> bool {
        self.threads() > 1 && (crate::symbolic_guard::is_licensed() || !self.engine.transport().uses_symbolic_kernel())
    }

    fn pool(&self) -> Option<Arc<rayon::ThreadPool>> {
        self.pool
            .get_or_init(|| {
                let threads = self.threads();
                (threads > 1)
                    .then(|| {
                        rayon::ThreadPoolBuilder::new()
                            .num_threads(threads)
                            .thread_name(|i| format!("pp_hj-qcd-{i}"))
                            .build()
                            .ok()
                            .map(Arc::new)
                    })
                    .flatten()
            })
            .clone()
    }

    /// The point at which the pieces are evaluated: the given one, or, when one of the
    /// vectors the pieces need is within the snap of a stored point (a bank node, a given
    /// vector, a vector already obtained), that stored point, so that the masters and the
    /// coefficients are taken at the same exact point (the coefficients cancel strongly:
    /// evaluated a relative 1e-16 away from their masters they lose up to the cancellation's
    /// digits). The offset enters the error estimates.
    fn settle(&self, point: &ExactPoint, pieces: &[QcdPiece]) -> ExactPoint {
        for &piece in pieces {
            for request in Self::requests(piece, point) {
                if let Some((node, offset)) = self.engine.snap_target_with(&request, self.official_only) {
                    if offset == 0.0 && node == request.point {
                        return point.clone();
                    }
                    return point.moved_to(&request, &node, offset);
                }
            }
        }
        point.clone()
    }

    /// The vector requests of a piece at a point (pruned by the piece's needs).
    fn requests(piece: QcdPiece, point: &ExactPoint) -> Vec<VectorRequest> {
        let needs = piece.needs();
        let mut out = Vec::new();
        for (flag, system, mass, m2) in [
            (needs[0], System::OneLoop, Mass::Top, &point.mt2),
            (needs[2], System::TwoLoop, Mass::Top, &point.mt2),
            (needs[1], System::OneLoop, Mass::Bottom, &point.mb2),
            (needs[3], System::TwoLoop, Mass::Bottom, &point.mb2),
        ] {
            if flag && !m2.is_zero() {
                out.push(VectorRequest {
                    system,
                    mass,
                    point: point.master_point(m2),
                });
            }
        }
        out
    }

    /// Check what a piece needs of the inputs.
    fn check_piece(piece: QcdPiece, point: &ExactPoint) -> Result<()> {
        let needs = piece.needs();
        if (needs[1] || needs[3]) && point.mb2.is_zero() {
            return Err(Error::InvalidInput(format!(
                "the QCD piece {} has a massive bottom loop and needs a positive bottom mass MB",
                piece.plugin_name()
            )));
        }
        if (needs[0] || needs[2]) && point.mt2.is_zero() {
            return Err(Error::InvalidInput(format!(
                "the QCD piece {} has a massive top loop and needs a positive top mass MT",
                piece.plugin_name()
            )));
        }
        if piece.loops() == 2 && point.t == point.u {
            return Err(Error::Accuracy(format!(
                "the two-loop QCD piece {} is not evaluated at t = u exactly (t = u = {}): the \
                 two-loop g g > H g and q q~ > H g coefficients have a spurious singularity there and \
                 the two-loop differential equations a singular locus; move the point off t = u \
                 (near it the transports need many Taylor charts and the errors grow: at \
                 sqrt(s) = 1 TeV the default budget serves |z - 1/2| >= 1e-5, not 1e-6)",
                piece.plugin_name(),
                point.t
            )));
        }
        Ok(())
    }

    /// Obtain the vectors of `pieces` at every point (in parallel), keeping them for the
    /// form factors that follow; returns per point the failure of its vectors, if any.
    fn gather(&self, pieces: &[QcdPiece], points: &[Result<ExactPoint>]) -> Result<Vec<Option<Failure>>> {
        // an invalid budget is the caller's error, for the whole call, before any work
        self.engine.options().budget.validate()?;
        let mut requests: Vec<VectorRequest> = Vec::new();
        let mut seen: HashSet<VectorRequest> = HashSet::new();
        // binary64 coordinates of the requests so far, to skip a target within the snap of
        // an earlier one (the engine serves it from that one's vector)
        let mut approximate: Vec<(System, Mass, [f64; 3])> = Vec::new();
        let snap = self.engine.snap();
        let settled: Vec<Option<ExactPoint>> = points
            .iter()
            .map(|point| point.as_ref().ok().map(|point| self.settle(point, pieces)))
            .collect();
        for point in settled.iter().flatten() {
            for &piece in pieces {
                if Self::check_piece(piece, point).is_err() {
                    continue;
                }
                for request in Self::requests(piece, point) {
                    if !seen.insert(request.clone()) {
                        continue;
                    }
                    let x = request.point.each_ref().map(Rational::to_f64);
                    let near = approximate.iter().any(|(system, mass, y)| {
                        *system == request.system
                            && *mass == request.mass
                            && x.iter().zip(y).all(|(a, b)| (a - b).abs() <= snap * b.abs().max(f64::MIN_POSITIVE))
                    });
                    if near {
                        continue;
                    }
                    approximate.push((request.system, request.mass, x));
                    requests.push(request);
                }
            }
        }
        self.engine.reserve(requests.len());
        // the transports announced to the monitor: the requests that are not served from a
        // cache or a bank node
        let monitor = crate::progress::current();
        let planned = match &monitor {
            Some(monitor) => {
                crate::progress::check()?;
                let planned = requests.iter().filter(|r| self.engine.will_transport(r)).count();
                monitor.add_transports(planned);
                if planned > 0 {
                    monitor.set_stage(Stage::Transports, "master integrals");
                }
                planned
            }
            None => 0,
        };
        let before = monitor.as_ref().map_or(0, crate::progress::Monitor::transports_finished);
        let pool = if self.parallel() { self.pool() } else { None };
        let results = if self.parallel() {
            self.engine.vectors_with(&requests, pool.as_deref(), self.official_only)
        } else {
            requests.iter().map(|r| self.vector(r)).collect()
        };
        if let Some(monitor) = &monitor {
            crate::progress::check()?;
            // transports announced but served otherwise (a vector obtained meanwhile)
            let finished = monitor.transports_finished().saturating_sub(before);
            monitor.transports_done(planned.saturating_sub(finished));
        }
        let mut failed: HashMap<VectorRequest, Failure> = HashMap::new();
        for (request, result) in requests.iter().zip(&results) {
            if let Err(error) = result {
                if is_global(error) {
                    return Err(error.kind().with_message(error.message()));
                }
                failed.insert(request.clone(), Failure::of(error));
            }
        }
        Ok(settled
            .iter()
            .map(|point| {
                let point = point.as_ref()?;
                pieces
                    .iter()
                    .flat_map(|&piece| Self::requests(piece, point))
                    .find_map(|request| failed.get(&request).cloned())
                    .map(|failure| Failure {
                        message: format!(
                            "at {}{}: {}",
                            point.describe(),
                            if point.t_side() {
                                ""
                            } else {
                                " (its masters are taken at the exchanged orientation t <-> u, i.e. z -> 1 - z)"
                            },
                            failure.message
                        ),
                        ..failure
                    })
            })
            .collect())
    }

    /// The form factors of one piece at one point (the vectors are fetched from the
    /// engine, normally from its cache).
    fn evaluate_point(
        &self,
        piece: QcdPiece,
        subprocess: Subprocess,
        k: &Mandelstam<f64>,
        point: &ExactPoint,
        settings: CounterTermSettings,
    ) -> Result<(LaurentFormFactors, PointReport)> {
        Self::check_piece(piece, point)?;
        let settled = self.settle(point, &[piece]);
        let point = &settled;
        let (set, crossed, exchange) = amplitude_set(subprocess);
        // the set's invariant t_ch, and for g g > H g the Bose-symmetric choice
        let mut x_is_t = !crossed;
        let mut bose = false;
        if set == AmplitudeSet::Gghg && self.options.bose_orientation && point.u.abs() < point.t.abs() {
            x_is_t = false;
            bose = true;
        }
        let requests = Self::requests(piece, point);
        let mut vectors: Vec<(VectorRequest, Arc<MasterVector>)> = Vec::new();
        for request in requests {
            let vector = self.vector(&request)?;
            vectors.push((request, vector));
        }
        let clock = Instant::now();
        let rules = MasterRules::shared()?;
        let one = Rational::from(1);
        let mt2 = if point.mt2.is_zero() { one.clone() } else { point.mt2.clone() };
        let mb2 = if point.mb2.is_zero() { one.clone() } else { point.mb2.clone() };
        // the amplitudes' masters of every vector, at the requests' orientation (a vector
        // stored at the crossed point is relabelled t <-> u), then the two-mass masters
        // from the one-loop masters of both masses (as masters_from_vectors)
        let mut masters: MasterValues<symbolica::domains::float::Float> = MasterValues::default();
        let mut one_loop: [Option<MasterValues<symbolica::domains::float::Float>>; 2] = [None, None];
        for (request, vector) in &vectors {
            let label = match request.mass {
                Mass::Top => MassLabel::Top,
                Mass::Bottom => MassLabel::Bottom,
            };
            let values = match request.system {
                System::OneLoop => rules.one_loop(&vector.vector, label)?,
                System::TwoLoop => rules.two_loop(&vector.vector, label)?,
            };
            let values = if vector.crossed { values.swap_tu() } else { values };
            if request.system == System::OneLoop {
                one_loop[usize::from(request.mass == Mass::Bottom)] = Some(values.clone());
            }
            masters.extend(values);
        }
        if let [Some(top), Some(bottom)] = &one_loop {
            masters.extend(MasterValues::he(top, bottom, &mt2, &mb2, rules.he_factors())?);
        }
        // the masters are at the side |t| <= |u|; the set is evaluated at (s, x)
        let x = if x_is_t { &point.t } else { &point.u };
        let masters_side_is_x = (x == &point.t) == point.t_side();
        let masters = if masters_side_is_x { masters } else { masters.swap_tu() };
        let masters_seconds = clock.elapsed().as_secs_f64();
        let qcd_point = QcdPoint {
            s: point.s.clone(),
            t: x.clone(),
            mh2: point.mh2.clone(),
            mt2,
            mb2,
        };
        let request = QcdRequest {
            settings,
            target: self.options.target,
            max_bits: self.options.max_bits,
        };
        let clock = Instant::now();
        let ff = QcdFormFactorEvaluator.evaluate(set, piece, &qcd_point, &masters, &request)?;
        let form_factor_seconds = clock.elapsed().as_secs_f64();
        let mut laurent = to_laurent(&ff, subprocess, k, exchange, bose);
        let offset = point.mass_offset(piece);
        if offset > 0.0 {
            // the grid's mass stands for the given one: add the effect of the difference
            for i in 0..4 {
                let scale = laurent.coefficients.iter().flatten().map(|row| row[i].re.hypot(row[i].im)).fold(0.0, f64::max);
                for bounds in laurent.errors.iter_mut() {
                    for row in bounds.iter_mut() {
                        row[i] += MASS_SNAP_SAFETY * offset * scale;
                    }
                }
            }
        }
        let report = PointReport {
            piece: piece.plugin_name(),
            subprocess: subprocess.label(),
            point: [k.s, k.t, k.u],
            vectors: vectors
                .iter()
                .map(|(r, v)| VectorReport {
                    system: r.system.name(),
                    mass: r.mass.name(),
                    origin: v.origin.clone(),
                    seconds: v.seconds.clone(),
                })
                .collect(),
            masters_seconds,
            form_factor_seconds,
            arithmetic: match ff.arithmetic {
                Arithmetic::Binary64 => "binary64".into(),
                Arithmetic::DoubleDouble => "double-double".into(),
                Arithmetic::Multiple(bits) => format!("mpfr-{bits}"),
            },
            kept_relative_error: kept_relative_error(&laurent),
            relative_error: ff.relative_error(),
            master_relative_error: ff.master_relative_error(),
            target_met: ff.target_met,
            bose_swapped: bose,
        };
        Ok((laurent, report))
    }

    /// The form factors of a piece over a batch (the shared work of
    /// [`QcdFormFactorProvider::two_loop`] and [`QcdFormFactorProvider::one_loop`]).
    fn provide(
        &self,
        piece: QcdPiece,
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        inputs: &TwoLoopInputs,
    ) -> Result<Vec<Result<LaurentFormFactors>>> {
        // an invalid budget is the caller's error, for the whole call, before any work
        self.engine.options().budget.validate()?;
        let settings = CounterTermSettings {
            nf: u32::from(inputs.nf),
            mass_on_shell: inputs.mass_scheme == Scheme::OnShell,
            yukawa_on_shell: inputs.yukawa_scheme == Scheme::OnShell,
        };
        let exact: Vec<Result<ExactPoint>> = (0..points.len()).map(|i| ExactPoint::new(points, i, inputs, self.options.mass_snap)).collect();
        let key = |point: &ExactPoint| ResultKey {
            piece,
            subprocess,
            point: point.clone(),
            nf: inputs.nf,
            mass_on_shell: settings.mass_on_shell,
            yukawa_on_shell: settings.yukawa_on_shell,
        };
        let mut out: Vec<Option<Result<LaurentFormFactors>>> = Vec::with_capacity(points.len());
        {
            let cache = self.results.lock().unwrap_or_else(|e| e.into_inner());
            for point in &exact {
                out.push(match point {
                    Err(error) => Some(Err(error.kind().with_message(error.message()))),
                    Ok(point) => cache.entries.get(&key(point)).cloned().map(Ok),
                });
            }
        }
        let missing: Vec<usize> = (0..points.len()).filter(|&i| out[i].is_none()).collect();
        let monitor = crate::progress::current();
        if let Some(monitor) = &monitor {
            monitor.add_points(points.len());
            monitor.points_done(points.len() - missing.len());
        }
        if !missing.is_empty() {
            let wanted: Vec<Result<ExactPoint>> = missing
                .iter()
                .map(|&i| exact[i].as_ref().map(Clone::clone).map_err(|e| e.kind().with_message(e.message())))
                .collect();
            let failures = self.gather(&[piece], &wanted)?;
            if let Some(monitor) = &monitor {
                monitor.set_stage(Stage::FormFactors, format!("{}, {}", piece.plugin_name(), subprocess.label()));
            }
            let evaluate = |slot: usize| -> Result<(LaurentFormFactors, PointReport)> {
                let i = missing[slot];
                if let Some(failure) = &failures[slot] {
                    return Err(failure.error());
                }
                crate::progress::check()?;
                let point = exact[i].as_ref().map_err(|e| e.kind().with_message(e.message()))?;
                self.evaluate_point(piece, subprocess, &points.get(i), point, settings)
            };
            let work = |slot: usize| -> Result<(LaurentFormFactors, PointReport)> {
                let result = evaluate(slot);
                if !matches!(&result, Err(error) if crate::progress::is_cancellation(error)) {
                    crate::progress::report(|monitor| monitor.points_done(1));
                }
                result
            };
            let computed: Vec<Result<(LaurentFormFactors, PointReport)>> = match (self.parallel(), self.pool()) {
                (true, Some(pool)) if missing.len() > 1 => pool.install(|| {
                    (0..missing.len())
                        .into_par_iter()
                        .map(|slot| crate::progress::scoped(monitor.as_ref(), || work(slot)))
                        .collect()
                }),
                _ => (0..missing.len()).map(work).collect(),
            };
            let mut cache = self.results.lock().unwrap_or_else(|e| e.into_inner());
            let mut reports = self.reports.lock().unwrap_or_else(|e| e.into_inner());
            for (slot, result) in computed.into_iter().enumerate() {
                let i = missing[slot];
                out[i] = Some(match result {
                    Ok((laurent, report)) => {
                        if let Ok(point) = &exact[i] {
                            cache.insert(key(point), laurent.clone());
                        }
                        reports.push_back(report);
                        while reports.len() > REPORT_ENTRIES {
                            reports.pop_front();
                        }
                        Ok(laurent)
                    }
                    Err(error) if is_global(&error) => return Err(error),
                    Err(error) => Err(error),
                });
            }
        }
        Ok(out.into_iter().map(|r| r.expect("every slot is filled")).collect())
    }

    /// Obtain, in parallel, the master vectors every piece of `contributions` needs at every
    /// point of the batch (the transports of a whole request at once), and keep them for the
    /// form factors that follow. Points that fail are left to the later calls, which report
    /// them.
    ///
    /// # Errors
    /// Missing banks or licence (the whole call).
    pub fn prepare_vectors(
        &self,
        contributions: &[Contribution],
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        inputs: &TwoLoopInputs,
    ) -> Result<()> {
        let mut pieces: Vec<QcdPiece> = Vec::new();
        for &c in contributions {
            let Some(p) = piece(c) else { continue };
            // the one-loop pieces need masters only for g g > H g beyond eps^0
            if p.loops() == 1 && subprocess.has_quarks() {
                continue;
            }
            if !pieces.contains(&p) {
                pieces.push(p);
            }
        }
        if pieces.is_empty() {
            return Ok(());
        }
        let exact: Vec<Result<ExactPoint>> = (0..points.len()).map(|i| ExactPoint::new(points, i, inputs, self.options.mass_snap)).collect();
        self.gather(&pieces, &exact).map(|_| ())
    }
}

/// The largest error of a Laurent table relative to its form factor's largest coefficient.
fn kept_relative_error(laurent: &LaurentFormFactors) -> f64 {
    let mut worst = 0.0f64;
    for i in 0..4 {
        let scale = laurent.coefficients.iter().flatten().map(|row| row[i].re.hypot(row[i].im)).fold(0.0, f64::max);
        let error = laurent.errors.iter().flatten().map(|row| row[i]).fold(0.0, f64::max);
        if scale > 0.0 {
            worst = worst.max(error / scale);
        }
    }
    worst
}

/// The plugin's form factors (per unit Yukawa coupling, without the fudge factor) of an
/// amplitude set as pp_hj's Laurent form factors of `subprocess` at `k`: `FF1 <-> FF2` when
/// `exchange`; for `bose`, `ff` is the set at `(s, u)` and the result is mapped back with
/// Bose symmetry.
fn to_laurent(ff: &QcdFormFactors, subprocess: Subprocess, k: &Mandelstam<f64>, exchange: bool, bose: bool) -> LaurentFormFactors {
    let (lowest, highest) = if ff.leading_order < 0 { (-2, 0) } else { (0, 2) };
    let fudge = subprocess.channel().plugin_fudge_factor();
    let n_ff = ff.set.form_factors();
    let zero = C::new(0.0, 0.0);
    // the point at which the set was evaluated, in pp_hj's (s, t, u)
    let (s, t, u) = if bose { (k.s, k.u, k.t) } else { (k.s, k.t, k.u) };
    let order = |raw: &[C]| -> [C; 4] {
        let mut v = [zero; 4];
        for i in 0..n_ff {
            let j = if exchange && n_ff == 2 { 1 - i } else { i };
            v[i] = C::new(raw[j].re * fudge, raw[j].im * fudge);
        }
        v
    };
    let unit = one_loop::from_plugin(subprocess, &[C::new(fudge, 0.0); 4], s, t, u, 1.0);
    let factors: [f64; 4] = std::array::from_fn(|i| if i < n_ff { unit[i].re.hypot(unit[i].im) } else { 0.0 });
    let dropped = ff.dropped(lowest, 2);
    let map_back = |values: [C; 4]| -> [C; 4] { if bose { bose_image(&values, k) } else { values } };
    let map_errors = |e: [f64; 4]| -> [f64; 4] {
        if bose {
            // C1 -> (u/t) C1, C2 <-> -C3, C4 -> C4 (for the point k)
            [e[0] * (k.u / k.t).abs(), e[2], e[1], e[3]]
        } else {
            e
        }
    };
    let mut coefficients = Vec::new();
    let mut errors = Vec::new();
    for o in lowest..=highest {
        let index = (o - ff.leading_order) as usize;
        let mut rows = [[zero; 4]; 3];
        let mut bounds = [[0.0; 4]; 3];
        for n in 0..3 {
            let Some(raw) = ff.coefficients.get(index).and_then(|r| r.get(n)) else {
                continue;
            };
            rows[n] = map_back(one_loop::from_plugin(subprocess, &order(raw), s, t, u, 1.0));
            let raw_errors = &ff.errors[index][n];
            let mut e = [0.0; 4];
            for i in 0..n_ff {
                let j = if exchange && n_ff == 2 { 1 - i } else { i };
                let scale = ff
                    .coefficients
                    .iter()
                    .flatten()
                    .map(|r| r[j].re.hypot(r[j].im))
                    .fold(0.0, f64::max);
                let bound = factors[i] * (raw_errors[j] + dropped * scale);
                e[i] = if bound.is_nan() { f64::INFINITY } else { bound };
            }
            bounds[n] = map_errors(e);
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

impl QcdFormFactorProvider for GridProvider {
    fn two_loop(
        &self,
        contribution: Contribution,
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        inputs: &TwoLoopInputs,
    ) -> Result<Vec<Result<LaurentFormFactors>>> {
        let piece = piece(contribution)
            .filter(|p| p.loops() == 2)
            .ok_or_else(|| Error::Unsupported(format!("{contribution:?} is not a two-loop QCD piece")))?;
        self.provide(piece, subprocess, points, inputs)
    }

    fn one_loop(
        &self,
        contribution: Contribution,
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        inputs: &TwoLoopInputs,
    ) -> Result<Vec<Result<LaurentFormFactors>>> {
        let piece = piece(contribution)
            .filter(|p| p.loops() == 1)
            .ok_or_else(|| Error::Unsupported(format!("{contribution:?} is not a one-loop QCD piece")))?;
        self.provide(piece, subprocess, points, inputs)
    }

    fn prepare(
        &self,
        contributions: &[Contribution],
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        inputs: &TwoLoopInputs,
    ) -> Result<()> {
        self.prepare_vectors(contributions, subprocess, points, inputs)
    }
}

/// The region policy of a provider's engine.
impl GridProvider {
    /// The engine's region policy.
    pub fn region(&self) -> RegionPolicy {
        self.engine.options().region
    }

    /// Set the relative target of the coefficient ladder (and with it the transport target,
    /// [`GridProviderOptions::transport_target`]); the results kept are forgotten.
    pub fn set_target(&mut self, target: f64) {
        self.options.target = target;
        self.engine.set_transport_target(self.options.transport_target());
        self.forget_results();
    }

    /// Set the largest MPFR precision of the coefficient ladder; the results kept are
    /// forgotten.
    pub fn set_max_bits(&mut self, bits: u32) {
        self.options.max_bits = bits;
        self.forget_results();
    }

    /// Set the relative distance within which points and mass ratios are taken to be
    /// stored ones (the engine's [`EngineOptions::snap`] and [`GridProviderOptions::mass_snap`]).
    pub fn set_snap(&mut self, snap: f64) {
        self.options.mass_snap = snap;
        self.engine.set_snap(snap);
        self.forget_results();
    }

    /// Add a QCD bank file ([`MasterEngine::add_bank`]).
    ///
    /// # Errors
    /// As [`MasterEngine::add_bank`].
    pub fn add_bank(&self, path: &std::path::Path) -> Result<()> {
        self.engine.add_bank(path)?;
        self.forget_results();
        Ok(())
    }

    /// Add every `qcd-*.pphj` bank of a directory ([`Self::add_bank`]).
    ///
    /// # Errors
    /// As [`Self::add_bank`]; a directory without QCD banks.
    pub fn add_bank_dir(&self, dir: &std::path::Path) -> Result<()> {
        let mut paths: Vec<_> = std::fs::read_dir(dir)
            .map_err(|e| Error::Cache(format!("{}: {e}", dir.display())))?
            .filter_map(|entry| entry.ok().map(|e| e.path()))
            .filter(|p| {
                p.extension().is_some_and(|x| x == crate::cache::FILE_EXTENSION)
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

    /// Add the DiffExp vector of the top or bottom loop at its own point
    /// ([`MasterEngine::insert`]).
    ///
    /// # Errors
    /// As [`MasterEngine::insert`].
    pub fn insert(&self, mass: Mass, vector: crate::qcd_amplitude::masters::DiffExpVector<symbolica::domains::float::Float>) -> Result<()> {
        self.engine.insert(mass, vector)?;
        self.forget_results();
        Ok(())
    }

    /// The number of given vectors and of records of the banks opened so far.
    pub fn stored_len(&self) -> usize {
        self.engine.stored_len()
    }

    /// Forget the results kept.
    fn forget_results(&self) {
        let mut cache = self.results.lock().unwrap_or_else(|e| e.into_inner());
        cache.entries.clear();
        cache.order.clear();
    }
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
    }

    #[test]
    fn exact_points_take_the_decimals_as_written() {
        let batch = KinematicsBatch::from_s_t(vec![1.0e6], vec![-295752.5845992912], 15625.0).unwrap();
        let inputs = TwoLoopInputs {
            mh2: 15625.0,
            mt: 173.0547,
            mb: 4.2,
            yt: 1.0,
            yb: 1.0,
            nf: 5,
            mass_scheme: Scheme::MsBar,
            yukawa_scheme: Scheme::MsBar,
            top_on_grid: false,
            bottom_on_grid: true,
        };
        let point = ExactPoint::new(&batch, 0, &inputs, DEFAULT_MASS_SNAP).unwrap();
        assert_eq!(point.mh2, Rational::from(15625));
        assert_eq!(point.t, crate::params::decimal("-295752.5845992912").unwrap());
        assert_eq!(&(&point.s + &point.t) + &point.u, point.mh2);
        assert_eq!(point.mt2, &crate::params::decimal("173.0547").unwrap() * &crate::params::decimal("173.0547").unwrap());
        assert_eq!(point.mb2, Rational::from((441, 25)));
        assert!(point.t_side());
        // the masters' point in units of mt^2
        let p = point.master_point(&point.mt2);
        assert_eq!(p[0], &point.mh2 / &point.mt2);
        // top on the grid: the grid's ratio exactly
        let on = TwoLoopInputs { top_on_grid: true, ..inputs };
        let point = ExactPoint::new(&batch, 0, &on, DEFAULT_MASS_SNAP).unwrap();
        assert_eq!(point.mt2, Rational::from((359375, 12)));
        assert_eq!(&point.mh2 / &point.mt2, Mass::Top.pp4());
        // a 17-digit decimal of the grid's top mass: snapped to the grid's ratio
        let card = TwoLoopInputs { mt: 173.05466381079324, ..inputs };
        let point = ExactPoint::new(&batch, 0, &card, DEFAULT_MASS_SNAP).unwrap();
        assert_eq!(point.mt2, Rational::from((359375, 12)));
        let offset = point.mass_offset(QcdPiece::TopQcd);
        assert!(offset > 0.0 && offset < 1e-15, "{offset}");
        assert_eq!(point.mass_offset(QcdPiece::BottomQcd), 0.0);
        // without the snap it is a mass of its own
        let point = ExactPoint::new(&batch, 0, &card, 0.0).unwrap();
        assert_ne!(point.mt2, Rational::from((359375, 12)));
    }

    #[test]
    fn t_equal_u_is_refused_for_two_loop_pieces_only() {
        let point = ExactPoint {
            s: Rational::from(1_000_000),
            t: Rational::from((-984375, 2)),
            u: Rational::from((-984375, 2)),
            mh2: Rational::from(15625),
            mt2: Rational::from((359375, 12)),
            mb2: Rational::from((441, 25)),
            offsets: [0, 0, 0],
        };
        let error = GridProvider::check_piece(QcdPiece::TopQcd, &point).unwrap_err();
        assert_eq!(error.kind(), ErrorKind::Accuracy);
        assert!(GridProvider::check_piece(QcdPiece::BottomTopBubble, &point).is_err());
        assert!(GridProvider::check_piece(QcdPiece::Top, &point).is_ok());
        let massless = ExactPoint {
            mb2: Rational::zero(),
            t: Rational::from(-400_000),
            u: Rational::from(-584_375),
            ..point
        };
        assert_eq!(
            GridProvider::check_piece(QcdPiece::TopBottomBubble, &massless).unwrap_err().kind(),
            ErrorKind::InvalidInput
        );
        assert!(GridProvider::check_piece(QcdPiece::TopQcd, &massless).is_ok());
    }

    #[test]
    fn pruning_follows_the_pieces() {
        let point = ExactPoint {
            s: Rational::from(1_000_000),
            t: Rational::from(-300_000),
            u: Rational::from(-684_375),
            mh2: Rational::from(15625),
            mt2: Rational::from((359375, 12)),
            mb2: Rational::from((441, 25)),
            offsets: [0, 0, 0],
        };
        let systems = |piece| -> Vec<(System, Mass)> {
            GridProvider::requests(piece, &point).into_iter().map(|r| (r.system, r.mass)).collect()
        };
        assert_eq!(systems(QcdPiece::TopQcd), vec![(System::OneLoop, Mass::Top), (System::TwoLoop, Mass::Top)]);
        assert_eq!(systems(QcdPiece::TopTopBubble), systems(QcdPiece::TopQcd));
        assert_eq!(
            systems(QcdPiece::BottomQcd),
            vec![(System::OneLoop, Mass::Bottom), (System::TwoLoop, Mass::Bottom)]
        );
        assert_eq!(
            systems(QcdPiece::TopBottomBubble),
            vec![(System::OneLoop, Mass::Top), (System::OneLoop, Mass::Bottom)]
        );
        assert_eq!(systems(QcdPiece::Top), vec![(System::OneLoop, Mass::Top)]);
        // the masters' orientation is the side |t| <= |u|
        let r = &GridProvider::requests(QcdPiece::Top, &point)[0];
        assert_eq!(r.point[2], &point.t / &point.mt2);
        let crossed = ExactPoint {
            t: point.u.clone(),
            u: point.t.clone(),
            ..point.clone()
        };
        assert_eq!(GridProvider::requests(QcdPiece::Top, &crossed)[0].point, r.point);
    }
}
