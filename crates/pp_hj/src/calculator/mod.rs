//! The user-facing layer: one [`Calculator`] that owns the parameters, the matrix-element
//! evaluator with all providers, the point bank, the precision target and the threads.
//!
//! ```no_run
//! use pp_hj::calculator::{Calculator, NamedTerm};
//! use pp_hj::matrix_element::{AlphaS, HelicitySelection};
//!
//! let calculator = Calculator::builder().legacy_param_card().build()?;
//! let points = calculator.invariants(vec![1.0e6], vec![-2.95745822106593405e5])?;
//! let terms = [NamedTerm::parse("|HEFT|^2")?, NamedTerm::parse("GGGHQCD^2==2")?];
//! let values = calculator.evaluate(&terms, &points, AlphaS::Reference, HelicitySelection::Summed)?;
//! println!("|HEFT|^2 = {:e}, |top|^2 = {:e}", values[0][0], values[1][0]);
//! # Ok::<(), pp_hj::Error>(())
//! ```
//!
//! # What it owns
//!
//! * [`Parameters`]: the pp_hj defaults (`MW = 80.385`), the old plugin's
//!   `param_card.dat` ([`CalculatorBuilder::legacy_param_card`], see *Legacy mode*) or
//!   any [`SmInputs`].
//! * A [`MatrixElement`] with the HEFT and top-loop providers, and, created on the first
//!   evaluation that needs an electroweak amplitude, the electroweak provider
//!   ([`EwProvider`]) with its engine (whose compiled projection takes about 7 s to build
//!   once per process) and the point bank ([`crate::cache::default_banks`]: explicit
//!   bank paths, every `*.pphj` of `$PP_HJ_CACHE_DIR`, the shipped bank embedded in the
//!   library). Users of HEFT and the top loop pay for none of it
//!   ([`Calculator::ew_ready`]).
//! * The precision target on every evaluated quantity (default
//!   [`crate::matrix_element::DEFAULT_PRECISION_TARGET`] = 1e-5) and the number of
//!   threads.
//!
//! # Quantities
//!
//! A quantity is a [`NamedTerm`]: `|HEFT|^2`, `|top|^2`, `|EW|^2`, `2Re(EW HEFT*)` (the
//! four entries of the old interface, `GGGHEFT^2==2`, `GGGHQCD^2==2`, `GGGHEW^2==2`,
//! `GGGHEW^2==1 GGGHEFT^2==1`), every other square or interference of HEFT, top, W and
//! Z, or a sum of them; see [`terms`].
//!
//! # Legacy mode and snapping
//!
//! The electroweak point bank stores boundary values at two mass ratios
//! `b = mH^2 / mV^2`. By default ([`SnapConvention::Exact`]) every point is evaluated at
//! the requested masses exactly. [`CalculatorBuilder::legacy_param_card`] selects the
//! old plugin's `param_card.dat` together with the old code's convention
//! [`SnapConvention::KeepST`]: the mass ratio is snapped to the stored one, keeping `s`
//! and `t` (`u` absorbs the shift), exactly as the old code evaluated. An explicit
//! snapping convention ([`CalculatorBuilder::snap_convention`] with
//! [`SnapConvention::KeepST`] or [`SnapConvention::KeepTU`]) is a deliberate choice to
//! evaluate at the snapped point: that point **is** the target, so the error estimates,
//! [`Evaluation::term_met`] and tight precision targets refer to it, and legacy mode
//! reproduces the old numbers to about `1e-15` at MadGraph's check point (largest
//! deviation measured `1.2e-15`; the tests assert `1e-12`), with estimates below `1e-14`
//! that meet a target of `1e-12`. The shift between the snapped point and the requested masses
//! is not an error of the evaluation; it is reported for information as
//! [`FormFactorEvaluation::snapping_shifts`]: a bound on the relative change of the
//! amplitude, [`crate::ew::engine::DISPLACEMENT_SENSITIVITY`] times the transport cost
//! between the two points ([`crate::ew::engine::Displacement`]), so that snapping costs
//! no extra evaluation. At MadGraph's check point with the legacy card the bound is
//! `1.5e-6` for W and `4.2e-8` for Z (the actual changes are `8.6e-8` and `1.3e-9`); on
//! the old Monte Carlo table the actual change of `2 Re(EW HEFT*)` exceeds `1e-5` at 240
//! of 29,175 points (all with `|u|` or `|t|` below 100 GeV^2) and reaches `4.6e-2`. For
//! physics at the requested masses use the default [`SnapConvention::Exact`]; to know the
//! actual change at a point, evaluate it both ways.
//!
//! # Threads and the Symbolica licence
//!
//! With [`CalculatorBuilder::threads`] `n > 1` the calculator starts a private rayon pool
//! of `n` threads for the HEFT and top-loop evaluation and gives the electroweak engine
//! `n` threads of its own. With a Symbolica licence (`SYMBOLICA_LICENSE`) a calculator
//! may be shared by any number of threads, and nothing below applies.
//!
//! Symbolica's symbolic kernel is used when the parameters are derived (in
//! [`CalculatorBuilder::build`], unless [`CalculatorBuilder::parameters`] supplies
//! derived ones) and by the electroweak engine (its construction on the first
//! electroweak evaluation, and every electroweak evaluation). Without a licence Symbolica
//! allows it on one thread per user and aborts the process when another thread uses it.
//! `pp_hj` turns that into errors ([`crate::symbolic_guard`]): the first thread of the
//! process that does such work becomes the owner, and on any other thread these calls
//! return [`Error::Unsupported`] (recognised by [`crate::symbolic_guard::is_licence_error`];
//! the Python module raises `pp_hj.LicenceError`) instead of aborting. Ownership passes
//! to the next thread that asks once the owner thread has exited, so a calculator built
//! by a worker thread that has finished can be used by another thread. Every evaluation
//! with an electroweak amplitude runs on the calling thread, with one electroweak thread
//! (a warning, [`Calculator::warnings`]). HEFT and top-loop evaluations use no symbolic
//! kernel: they run on any thread, also from a calculator built on another thread, and
//! with all `n` threads. On Linux, `pp_hj` also detects another process of the same user
//! that holds Symbolica's lock and returns the same error; on other systems run one
//! process per user at a time. [`licence_status`] reports the state.

use std::collections::{BTreeMap, HashSet};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use symbolica::domains::float::Complex;

use crate::cache::{
    AppendReport, BankStats, FAMILIES, LoadReport, PointBank, SaveReport, VerifyReport,
    default_banks, family_name,
};
use crate::ew::Family;
use crate::ew::engine::{EngineOptions, SnapConvention, WriteBack};
use crate::ew::provider::EwProvider;
use crate::ggh::{self, EpsOrder, EwBosons, EwLoops};
use crate::kinematics::{DEFAULT_TOLERANCE, KinematicsBatch, MomentumBatch};
use crate::matrix_element::{
    AlphaS, DEFAULT_PRECISION_TARGET, DetailedEvaluation, HelicitySelection, MatrixElement, Term,
};
use crate::params::{Parameters, SmInputs, decimal_from_f64};
use crate::{Contribution, Error, FormFactors, Result};

pub mod madgraph;
pub mod terms;

pub use terms::{NamedTerm, OrderConstraint, parse_order_constraints};

/// The website where Symbolica licences are requested.
pub const SYMBOLICA_WEBSITE: &str = "https://symbolica.io";

/// Whether Symbolica runs licensed, and what that means for the threads of `pp_hj`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LicenceStatus {
    /// Whether a valid licence is active (`SYMBOLICA_LICENSE`).
    pub licensed: bool,
    /// The number of threads the electroweak engine may use: `None` for any number
    /// (licensed), `Some(1)` without a licence.
    pub max_threads: Option<usize>,
    /// A sentence for users.
    pub summary: String,
}

/// The licence state of Symbolica in this process.
pub fn licence_status() -> LicenceStatus {
    let licensed = crate::symbolic_guard::is_licensed();
    let summary = if licensed {
        "Symbolica is licensed: the electroweak engine may use any number of threads.".into()
    } else {
        format!(
            "Symbolica is not licensed: it runs in single-core mode. Deriving parameters and \
             every electroweak computation must happen on one thread per user: the first \
             thread of this process that does such work owns it until it exits, other \
             threads get an error, and so does a second process of the same user (Linux; \
             elsewhere it aborts). The electroweak engine uses one thread; HEFT and top-loop \
             evaluations are not affected. A licence is free for one core; for multicore use \
             request a trial licence at {SYMBOLICA_WEBSITE} and set SYMBOLICA_LICENSE."
        )
    };
    LicenceStatus {
        licensed,
        max_threads: (!licensed).then_some(1),
        summary,
    }
}

/// Kinematic input: invariants or momenta.
#[derive(Clone, Debug, PartialEq)]
pub enum Points {
    /// Invariants `s`, `t`, `u` at the Higgs mass of the parameters.
    Invariants(KinematicsBatch<f64>),
    /// Momenta in MadGraph order `g g > H g`, validated with the calculator's momentum
    /// tolerance ([`CalculatorBuilder::momentum_tolerance`]).
    Momenta(MomentumBatch<f64>),
}

impl Points {
    /// Number of points.
    pub fn len(&self) -> usize {
        match self {
            Points::Invariants(batch) => batch.len(),
            Points::Momenta(batch) => batch.len(),
        }
    }

    /// Whether there are no points.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// The result of [`Calculator::evaluate_detailed`]: values, error estimates and flags of
/// every quantity at every point. With a snapping convention (legacy mode) the estimates
/// and flags refer to the snapped electroweak point (module documentation, *Legacy mode
/// and snapping*).
#[derive(Clone, Debug, PartialEq)]
pub struct Evaluation {
    /// The readable names of the quantities, in request order.
    pub names: Vec<String>,
    /// `values[q][i]`: quantity `q` at point `i` (NaN where the point failed).
    pub values: Vec<Vec<f64>>,
    /// Estimated bounds on the absolute errors (infinite where the point failed).
    pub errors: Vec<Vec<f64>>,
    /// The errors relative to the scale the precision target applies to: `|value|` for a
    /// modulus squared, `max(|value|, eta * 2 ||A_L|| ||A_R||)` for an interference
    /// (see [`crate::matrix_element`]); for a sum of terms, the summed error relative to
    /// the summed scales.
    pub relative_errors: Vec<Vec<f64>>,
    /// Whether quantity `q` met the precision target at point `i` (a sum of terms meets
    /// it when every term does).
    pub term_met: Vec<Vec<bool>>,
    /// Whether every quantity met the target at the point (false at failures).
    pub met: Vec<bool>,
    /// The failure at every point, if any, as a message naming the contribution.
    pub failures: Vec<Option<String>>,
    /// The precision target that applied.
    pub precision_target: f64,
    /// Total number of point re-requests made to the providers.
    pub rerequested_points: usize,
}

impl Evaluation {
    /// Number of points.
    pub fn len(&self) -> usize {
        self.met.len()
    }

    /// Whether there are no points.
    pub fn is_empty(&self) -> bool {
        self.met.is_empty()
    }

    /// Whether every quantity met the target at every point.
    pub fn all_met(&self) -> bool {
        self.met.iter().all(|&met| met)
    }
}

/// Form factors of one contribution over a batch, with error estimates.
#[derive(Clone, Debug, PartialEq)]
pub struct FormFactorEvaluation {
    /// The contribution.
    pub contribution: Contribution,
    /// `F1..F4` at every point in the normalisation of [`crate::types`] (the old scripts'
    /// output); NaN where the point failed.
    pub values: Vec<[Complex<f64>; 4]>,
    /// The provider's estimate of the relative error of the amplitude in the
    /// helicity-summed Gram norm (0 for closed forms: rounding only; infinite at
    /// failures).
    pub relative_errors: Vec<f64>,
    /// The tolerance that was requested.
    pub tolerance: f64,
    /// For an electroweak contribution evaluated with a snapping convention (legacy mode,
    /// or [`CalculatorBuilder::snap_convention`]): a bound on the relative change of the
    /// amplitude between the snapped point that was evaluated (the target, to which
    /// `relative_errors` refer) and the requested masses, for information (module
    /// documentation, *Legacy mode and snapping*). 0 without snapping, NaN at failures.
    pub snapping_shifts: Vec<f64>,
    /// The failure at every point, if any.
    pub failures: Vec<Option<String>>,
}

/// One of the old `g g -> H` processes ([`crate::ggh`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum GgHPiece {
    /// `|HEFT tree|^2`, the old `GGHEFT^2==2 QCD^2==4`.
    HeftBorn,
    /// `2 Re(HEFT one loop conj(HEFT tree))`, the old `GGHEFT^2==2 QCD^2==6`.
    HeftVirtual,
    /// `2 Re(EW two loops conj(HEFT tree))`, the old `GGHEFT^2==1 GGHEW^2==1 QCD^2==4`.
    EwHeftBorn(EwBosons),
    /// The old `GGHEFT^2==1 GGHEW^2==1 QCD^2==6` ([`crate::ggh::ew_heft_virtual`]).
    EwHeftVirtual(EwBosons),
}

/// Settings of the `g g -> H` pieces, mirroring the old parameters.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GgHOptions {
    /// The renormalisation scale (`MU_R`); `None` means `mH`, the only scale the old
    /// constants are valid at.
    pub mu_r: Option<f64>,
    /// `eps_order_HEFT`: the Laurent coefficient of the HEFT one-loop amplitude.
    pub eps_order: EpsOrder,
    /// `n_loops_EW`: which electroweak loop orders enter.
    pub ew_loops: EwLoops,
    /// The strong coupling; `None` means the reference value of the parameters.
    pub alpha_s: Option<f64>,
}

impl Default for GgHOptions {
    fn default() -> Self {
        Self {
            mu_r: None,
            eps_order: EpsOrder::Finite,
            ew_loops: EwLoops::Both,
            alpha_s: None,
        }
    }
}

/// The coefficients of the `g g -> H` tensor structure (GeV^-1, [`crate::ggh`]) of the
/// amplitudes of [`madgraph::GGH_AMPLITUDES`], in that order: HEFT tree, HEFT one loop,
/// EW two loops (W, Z), EW three loops (W, Z). Loop orders excluded by
/// [`GgHOptions::ew_loops`] are zero.
pub type GgHCoefficients = [Complex<f64>; 6];

/// One family's records that the calculator's bank gained since it was loaded (the
/// electroweak engine's write-back, [`CalculatorBuilder::grow_bank`]).
#[derive(Clone, Debug)]
pub struct GrownFile {
    /// The family.
    pub family: Family,
    /// The file written.
    pub path: PathBuf,
    /// Number of grown records of the family.
    pub records: usize,
}

/// Builder of a [`Calculator`].
#[derive(Clone, Debug)]
pub struct CalculatorBuilder {
    inputs: SmInputs,
    parameters: Option<Parameters>,
    legacy: bool,
    precision_target: f64,
    threads: usize,
    bank_paths: Vec<PathBuf>,
    default_banks: bool,
    engine_options: EngineOptions,
    snap_convention: Option<SnapConvention>,
    momentum_tolerance: f64,
}

impl Default for CalculatorBuilder {
    fn default() -> Self {
        Self {
            inputs: SmInputs::pp_hj_default(),
            parameters: None,
            legacy: false,
            precision_target: DEFAULT_PRECISION_TARGET,
            threads: 1,
            bank_paths: Vec::new(),
            default_banks: true,
            engine_options: EngineOptions::default(),
            snap_convention: None,
            momentum_tolerance: DEFAULT_TOLERANCE,
        }
    }
}

impl CalculatorBuilder {
    /// The defaults: pp_hj inputs ([`SmInputs::pp_hj_default`], `MW = 80.385`),
    /// precision target 1e-5, one thread, the default banks, the default electroweak
    /// engine options and momentum tolerance [`crate::kinematics::DEFAULT_TOLERANCE`].
    pub fn new() -> Self {
        Self::default()
    }

    /// Standard Model inputs.
    pub fn inputs(mut self, inputs: SmInputs) -> Self {
        self.inputs = inputs;
        self.parameters = None;
        self
    }

    /// Parameters derived already (avoids deriving them again).
    pub fn parameters(mut self, parameters: Parameters) -> Self {
        self.inputs = parameters.inputs().clone();
        self.parameters = Some(parameters);
        self
    }

    /// The old plugin's `param_card.dat` ([`SmInputs::legacy_param_card`],
    /// `aEWM1 = 132.2319`) and the old code's convention for snapping the electroweak
    /// mass ratios ([`SnapConvention::KeepST`]): reproduces the old numbers, with error
    /// estimates that refer to the snapped point (module documentation, *Legacy mode and
    /// snapping*).
    pub fn legacy_param_card(mut self) -> Self {
        self.inputs = SmInputs::legacy_param_card();
        self.parameters = None;
        self.legacy = true;
        self
    }

    /// The reference strong coupling (used where no per-point value is given).
    ///
    /// # Errors
    /// [`Error::InvalidInput`] unless positive and finite.
    pub fn alpha_s(mut self, alpha_s: f64) -> Result<Self> {
        if !(alpha_s > 0.0 && alpha_s.is_finite()) {
            return Err(Error::InvalidInput(format!(
                "the strong coupling must be positive and finite, got {alpha_s}"
            )));
        }
        self.inputs.alpha_s = decimal_from_f64(alpha_s)?;
        self.parameters = None;
        Ok(self)
    }

    /// The relative precision requested on every evaluated quantity.
    pub fn precision_target(mut self, target: f64) -> Self {
        self.precision_target = target;
        self
    }

    /// The number of threads (module documentation).
    pub fn threads(mut self, threads: usize) -> Self {
        self.threads = threads;
        self
    }

    /// Add a bank file or a directory of `*.pphj` files; explicit banks come first in
    /// [`crate::cache::default_banks`].
    pub fn bank(mut self, path: impl Into<PathBuf>) -> Self {
        self.bank_paths.push(path.into());
        self
    }

    /// Whether to add `$PP_HJ_CACHE_DIR` and the shipped bank to the explicit banks
    /// (default `true`). With `false` only the explicit banks are used.
    pub fn default_banks(mut self, use_them: bool) -> Self {
        self.default_banks = use_them;
        self
    }

    /// Options of the electroweak engine (its thread count and, in legacy mode, its
    /// snapping convention are set by the calculator). They replace what
    /// [`CalculatorBuilder::work_budget`] and [`CalculatorBuilder::grow_bank`] set before.
    pub fn engine_options(mut self, options: EngineOptions) -> Self {
        self.engine_options = options;
        self
    }

    /// How electroweak points treat the mass ratio (default [`SnapConvention::Exact`]: the
    /// requested masses; legacy mode [`SnapConvention::KeepST`]). [`SnapConvention::KeepST`]
    /// and [`SnapConvention::KeepTU`] snap it to a stored ratio on purpose: the snapped
    /// point is then the target of the precision control (module documentation, *Legacy
    /// mode and snapping*).
    pub fn snap_convention(mut self, convention: SnapConvention) -> Self {
        self.snap_convention = Some(convention);
        self
    }

    /// The deterministic work budget of every electroweak point, in kernel-chart units
    /// ([`EngineOptions::work_budget`]; default
    /// [`crate::ew::engine::DEFAULT_WORK_BUDGET`] = 15,000, about 3 core-minutes): the
    /// most each phase of a point may count before it returns its best value (flagged when
    /// it misses the target) or fails with [`Error::Cache`]. Counted from what the
    /// transports do, not from time, so results do not depend on the machine, its load or
    /// the number of threads; a wall-time cap ([`EngineOptions::escalation_budget`],
    /// 15 minutes) remains as a safety net. Points that need more than the budget are
    /// rare: the old Monte Carlo table needs a median of 30 units per row and at most
    /// 9,242. Must be at least 1 ([`CalculatorBuilder::build`] fails otherwise); a budget
    /// below 46 units serves only points stored in the bank, since a transport starts
    /// only when the remaining work pays for one chart at the price of RustFlow's MPFR
    /// fallback ([`EngineOptions::work_budget`]).
    pub fn work_budget(mut self, units: u64) -> Self {
        self.engine_options.work_budget = units;
        self
    }

    /// Let the electroweak engine insert its verified transport results into the bank
    /// ([`WriteBack`] defaults), so that later points start nearer; save them with
    /// [`Calculator::save_grown`] or [`Calculator::append_grown`].
    pub fn grow_bank(mut self, grow: bool) -> Self {
        self.engine_options.write_back = grow.then(WriteBack::default);
        self
    }

    /// The relative tolerance of the momentum checks (on-shell conditions and momentum
    /// conservation, [`crate::kinematics::PhaseSpacePoint::validate`]).
    pub fn momentum_tolerance(mut self, tolerance: f64) -> Self {
        self.momentum_tolerance = tolerance;
        self
    }

    /// Derive the parameters and set up the evaluator; nothing electroweak is built.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for invalid inputs, a precision target or tolerance that
    /// is not positive and finite, zero threads or a zero work budget;
    /// [`Error::Unsupported`] when the
    /// thread pool cannot be started, or without a Symbolica licence when the parameters
    /// must be derived on a thread that may not use Symbolica (module documentation;
    /// derived [`CalculatorBuilder::parameters`] need no Symbolica).
    pub fn build(self) -> Result<Calculator> {
        if self.threads == 0 {
            return Err(Error::InvalidInput(
                "the calculator needs at least one thread".into(),
            ));
        }
        if self.engine_options.work_budget == 0 {
            return Err(Error::InvalidInput(
                "the electroweak work budget must be at least one unit".into(),
            ));
        }
        if !(self.momentum_tolerance > 0.0 && self.momentum_tolerance.is_finite()) {
            return Err(Error::InvalidInput(format!(
                "the momentum tolerance must be positive and finite, got {}",
                self.momentum_tolerance
            )));
        }
        let parameters = match self.parameters {
            Some(parameters) => parameters,
            None => Parameters::new(self.inputs)?,
        };
        let licensed = crate::symbolic_guard::is_licensed();
        let pool = if self.threads > 1 {
            Some(Arc::new(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(self.threads)
                    .thread_name(|index| format!("pp_hj-calculator-{index}"))
                    .build()
                    .map_err(|error| {
                        Error::Unsupported(format!(
                            "cannot start a pool of {} threads: {error}",
                            self.threads
                        ))
                    })?,
            ))
        } else {
            None
        };
        let mut base =
            MatrixElement::new(parameters.clone()).with_precision_target(self.precision_target)?;
        if let Some(pool) = &pool {
            base = base.with_thread_pool(pool.clone());
        }
        let mut warnings = Vec::new();
        if self.threads > 1 && !licensed {
            let warning = format!(
                "Symbolica is not licensed: evaluations with electroweak amplitudes run on \
                 one thread instead of {} (HEFT and top-loop evaluations use all of them); \
                 request a licence at {SYMBOLICA_WEBSITE} and set SYMBOLICA_LICENSE",
                self.threads
            );
            eprintln!("pp_hj: {warning}");
            warnings.push(warning);
        }
        let mut engine_options = self.engine_options;
        engine_options.threads = if licensed { self.threads } else { 1 };
        if let Some(convention) = self.snap_convention {
            engine_options.snap_convention = convention;
        } else if self.legacy {
            engine_options.snap_convention = SnapConvention::KeepST;
        }
        Ok(Calculator {
            parameters,
            base,
            pool,
            threads: self.threads,
            licensed,
            legacy: self.legacy,
            momentum_tolerance: self.momentum_tolerance,
            bank_paths: self.bank_paths,
            default_banks: self.default_banks,
            engine_options,
            bank: Mutex::new(None),
            ew: Mutex::new(None),
            warnings: Mutex::new(warnings),
        })
    }
}

/// The bank of a calculator and the digests of the records it was loaded with.
struct BankState {
    bank: Arc<PointBank>,
    sources: Mutex<Vec<LoadReport>>,
    known: Mutex<[HashSet<[u8; 16]>; 2]>,
}

impl BankState {
    fn remember(&self) {
        let mut known = self.known.lock().expect("bank digests");
        for (slot, family) in known.iter_mut().zip(FAMILIES) {
            slot.extend(self.bank.infos(family).iter().map(|info| info.digest));
        }
    }
}

/// The electroweak provider and the evaluator that uses it.
struct EwState {
    provider: Arc<EwProvider>,
    matrix_element: MatrixElement,
}

/// The `pp_hj` calculator (module documentation). It is `Send` and `Sync`; clone the
/// [`Parameters`] rather than the calculator to share inputs. Without a Symbolica licence
/// its electroweak work runs only on the owner thread of the restricted state (module
/// documentation, *Threads and the Symbolica licence*).
pub struct Calculator {
    parameters: Parameters,
    base: MatrixElement,
    pool: Option<Arc<rayon::ThreadPool>>,
    threads: usize,
    licensed: bool,
    legacy: bool,
    momentum_tolerance: f64,
    bank_paths: Vec<PathBuf>,
    default_banks: bool,
    engine_options: EngineOptions,
    bank: Mutex<Option<Arc<BankState>>>,
    ew: Mutex<Option<Arc<EwState>>>,
    warnings: Mutex<Vec<String>>,
}

impl std::fmt::Debug for Calculator {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Calculator")
            .field("parameters", &self.parameters.inputs())
            .field("precision_target", &self.precision_target())
            .field("threads", &self.threads)
            .field("licensed", &self.licensed)
            .field("legacy", &self.legacy)
            .field("ew_ready", &self.ew_ready())
            .finish()
    }
}

/// The aggregation of [`Term`] results into the requested quantities.
struct Plan {
    terms: Vec<Term>,
    /// For each quantity, the indices of its terms in `terms`.
    parts: Vec<Vec<usize>>,
}

impl Plan {
    fn new(quantities: &[NamedTerm]) -> Result<Self> {
        if quantities.is_empty() {
            return Err(Error::InvalidInput("no quantity requested".into()));
        }
        let mut terms: Vec<Term> = Vec::new();
        let parts = quantities
            .iter()
            .map(|quantity| {
                quantity
                    .terms()
                    .iter()
                    .map(|term| match terms.iter().position(|t| t == term) {
                        Some(index) => index,
                        None => {
                            terms.push(term.clone());
                            terms.len() - 1
                        }
                    })
                    .collect()
            })
            .collect();
        Ok(Self { terms, parts })
    }

    fn needs_ew(&self) -> bool {
        self.terms.iter().any(|term| {
            term.contributions()
                .iter()
                .any(|c| matches!(c, Contribution::EwW | Contribution::EwZ))
        })
    }

    fn values(&self, values: &[Vec<f64>]) -> Vec<Vec<f64>> {
        self.parts
            .iter()
            .map(|parts| {
                let n = values[parts[0]].len();
                (0..n)
                    .map(|i| parts.iter().map(|&p| values[p][i]).sum())
                    .collect()
            })
            .collect()
    }
}

impl Calculator {
    /// A builder with the defaults ([`CalculatorBuilder::new`]).
    pub fn builder() -> CalculatorBuilder {
        CalculatorBuilder::new()
    }

    /// A calculator with the defaults.
    ///
    /// # Errors
    /// As [`CalculatorBuilder::build`].
    pub fn new() -> Result<Self> {
        CalculatorBuilder::new().build()
    }

    /// The parameters.
    pub fn parameters(&self) -> &Parameters {
        &self.parameters
    }

    /// Whether the calculator was built with the old parameter card
    /// ([`CalculatorBuilder::legacy_param_card`]).
    pub fn is_legacy(&self) -> bool {
        self.legacy
    }

    /// The precision target.
    pub fn precision_target(&self) -> f64 {
        self.base.precision_target()
    }

    /// Change the precision target.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] unless positive and finite.
    pub fn set_precision_target(&mut self, target: f64) -> Result<()> {
        self.base.set_precision_target(target)?;
        let mut ew = self.ew.lock().expect("electroweak state");
        if let Some(state) = ew.as_ref() {
            let mut matrix_element = state.matrix_element.clone();
            matrix_element.set_precision_target(target)?;
            *ew = Some(Arc::new(EwState {
                provider: state.provider.clone(),
                matrix_element,
            }));
        }
        Ok(())
    }

    /// The number of threads requested.
    pub fn threads(&self) -> usize {
        self.threads
    }

    /// The number of threads the electroweak engine uses (1 without a Symbolica licence).
    pub fn ew_threads(&self) -> usize {
        self.engine_options.threads
    }

    /// Whether Symbolica was licensed when the calculator was built.
    pub fn licensed(&self) -> bool {
        self.licensed
    }

    /// The deterministic work budget of every electroweak point
    /// ([`CalculatorBuilder::work_budget`]).
    pub fn work_budget(&self) -> u64 {
        self.engine_options.work_budget
    }

    /// The relative tolerance of the momentum checks.
    pub fn momentum_tolerance(&self) -> f64 {
        self.momentum_tolerance
    }

    /// The electroweak engine options in use (threads and snapping convention resolved).
    pub fn engine_options(&self) -> &EngineOptions {
        &self.engine_options
    }

    /// Warnings recorded so far (licence, electroweak engine).
    pub fn warnings(&self) -> Vec<String> {
        self.warnings.lock().expect("warnings").clone()
    }

    /// Whether the electroweak engine has been built.
    pub fn ew_ready(&self) -> bool {
        self.ew.lock().expect("electroweak state").is_some()
    }

    /// Whether the point bank has been loaded.
    pub fn bank_ready(&self) -> bool {
        self.bank.lock().expect("bank state").is_some()
    }

    /// The evaluator of HEFT and the top loop (no electroweak provider).
    pub fn matrix_element(&self) -> &MatrixElement {
        &self.base
    }

    /// The evaluator with the electroweak provider registered, building the electroweak
    /// engine if needed.
    ///
    /// # Errors
    /// As [`Calculator::ew_provider`].
    pub fn ew_matrix_element(&self) -> Result<MatrixElement> {
        Ok(self.ew_state()?.matrix_element.clone())
    }

    /// The electroweak provider, building the engine (and loading the bank) if needed.
    ///
    /// # Errors
    /// [`Error::Cache`] or [`Error::Io`] when the bank cannot be loaded, and as
    /// [`crate::ew::engine::EwEngine::new`] (including [`Error::Unsupported`] without a
    /// Symbolica licence on a thread that may not use it).
    pub fn ew_provider(&self) -> Result<Arc<EwProvider>> {
        Ok(self.ew_state()?.provider.clone())
    }

    fn bank_state(&self) -> Result<Arc<BankState>> {
        let mut slot = self.bank.lock().expect("bank state");
        if let Some(state) = slot.as_ref() {
            return Ok(state.clone());
        }
        let (bank, sources) = if self.default_banks {
            let defaults = default_banks(&self.bank_paths)?;
            (defaults.bank, defaults.sources)
        } else {
            if self.bank_paths.is_empty() {
                return Err(Error::InvalidInput(
                    "the default banks are disabled and no bank path was given".into(),
                ));
            }
            let bank = PointBank::new();
            let mut sources = Vec::new();
            for path in &self.bank_paths {
                if path.is_dir() {
                    sources.extend(bank.load_dir(path)?);
                } else {
                    sources.push(bank.load(path)?);
                }
            }
            (bank, sources)
        };
        let state = Arc::new(BankState {
            bank: Arc::new(bank),
            sources: Mutex::new(sources),
            known: Mutex::new([HashSet::new(), HashSet::new()]),
        });
        state.remember();
        *slot = Some(state.clone());
        Ok(state)
    }

    fn ew_state(&self) -> Result<Arc<EwState>> {
        let mut slot = self.ew.lock().expect("electroweak state");
        if let Some(state) = slot.as_ref() {
            return Ok(state.clone());
        }
        let bank = self.bank_state()?;
        let provider = Arc::new(EwProvider::from_bank(
            &self.parameters,
            bank.bank.clone(),
            self.engine_options.clone(),
        )?);
        // Without a licence the provider keeps every evaluation that needs it on the
        // calling thread (FormFactorProvider::claim_calling_thread).
        let matrix_element = self
            .base
            .clone()
            .with_provider(Contribution::EwW, provider.clone())
            .with_provider(Contribution::EwZ, provider.clone());
        self.warnings
            .lock()
            .expect("warnings")
            .extend(provider.engine().warnings().iter().cloned());
        let state = Arc::new(EwState {
            provider,
            matrix_element,
        });
        *slot = Some(state.clone());
        Ok(state)
    }

    fn matrix_element_for(&self, needs_ew: bool) -> Result<MatrixElement> {
        if needs_ew {
            self.ew_matrix_element()
        } else {
            Ok(self.base.clone())
        }
    }

    /// A batch of invariants with `u = mH^2 - s - t`.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] when the lengths differ.
    pub fn invariants(&self, s: Vec<f64>, t: Vec<f64>) -> Result<Points> {
        Ok(Points::Invariants(KinematicsBatch::from_s_t(
            s,
            t,
            self.parameters.mh2(),
        )?))
    }

    /// A batch of invariants with explicit `u` (recommended near the soft and collinear
    /// limits, where `mH^2 - s - t` loses digits); `s + t + u = mH^2` is checked to the
    /// closure tolerance of [`crate::matrix_element`].
    ///
    /// # Errors
    /// [`Error::InvalidInput`] when the lengths differ.
    pub fn invariants_with_u(&self, s: Vec<f64>, t: Vec<f64>, u: Vec<f64>) -> Result<Points> {
        Ok(Points::Invariants(KinematicsBatch::from_s_t_u(
            s,
            t,
            u,
            self.parameters.mh2(),
        )?))
    }

    /// A batch of momenta from row-major data: 16 numbers per point, MadGraph order
    /// `g g > H g` (`p1, p2, pH, pg`, each `E, px, py, pz` in GeV).
    ///
    /// # Errors
    /// [`Error::InvalidInput`] when the length is not a multiple of 16.
    pub fn momenta(&self, rows: &[f64]) -> Result<Points> {
        Ok(Points::Momenta(MomentumBatch::from_rows(rows)?))
    }

    /// The invariants of a batch (momenta are validated and converted with stable
    /// products).
    ///
    /// # Errors
    /// [`Error::Kinematics`] for an invalid point (named).
    pub fn kinematics(&self, points: &Points) -> Result<KinematicsBatch<f64>> {
        match points {
            Points::Invariants(batch) => Ok(batch.clone()),
            Points::Momenta(momenta) => {
                momenta.mandelstam(&self.parameters.mh2(), &self.momentum_tolerance)
            }
        }
    }

    /// Evaluate quantities over a batch to the precision target: one vector per quantity.
    /// Points that miss the target keep their best values ([`Self::evaluate_detailed`]
    /// flags them).
    ///
    /// # Errors
    /// Invalid input (named point), a missing provider, or a provider failure at a point
    /// (named point and contribution).
    pub fn evaluate(
        &self,
        quantities: &[NamedTerm],
        points: &Points,
        alpha_s: AlphaS<'_>,
        helicity: HelicitySelection,
    ) -> Result<Vec<Vec<f64>>> {
        let plan = Plan::new(quantities)?;
        let engine = self.matrix_element_for(plan.needs_ew())?;
        let values = match points {
            Points::Invariants(batch) => engine.evaluate(&plan.terms, batch, alpha_s, helicity)?,
            Points::Momenta(momenta) => engine.evaluate_momenta(
                &plan.terms,
                momenta,
                alpha_s,
                helicity,
                self.momentum_tolerance,
            )?,
        };
        Ok(plan.values(&values))
    }

    /// [`Self::evaluate`] with error estimates, flags and per-point failures. Errors
    /// concern the input as a whole; failures at single points are reported in
    /// [`Evaluation::failures`] and the other points are evaluated.
    ///
    /// # Errors
    /// Invalid input (named point) or a missing provider.
    pub fn evaluate_detailed(
        &self,
        quantities: &[NamedTerm],
        points: &Points,
        alpha_s: AlphaS<'_>,
        helicity: HelicitySelection,
    ) -> Result<Evaluation> {
        let plan = Plan::new(quantities)?;
        let engine = self.matrix_element_for(plan.needs_ew())?;
        let detailed = self.detailed(&engine, &plan.terms, points, alpha_s, helicity)?;
        Ok(aggregate(quantities, &plan, detailed))
    }

    fn detailed(
        &self,
        engine: &MatrixElement,
        terms: &[Term],
        points: &Points,
        alpha_s: AlphaS<'_>,
        helicity: HelicitySelection,
    ) -> Result<DetailedEvaluation> {
        match points {
            Points::Invariants(batch) => engine.evaluate_detailed(terms, batch, alpha_s, helicity),
            Points::Momenta(momenta) => engine.evaluate_momenta_detailed(
                terms,
                momenta,
                alpha_s,
                helicity,
                self.momentum_tolerance,
            ),
        }
    }

    /// The form factors of one contribution with error estimates, requested at relative
    /// tolerance `tolerance` on the amplitude (default: the share of the precision
    /// target the evaluator's first request uses, `0.25 * target`). Failures at single
    /// points are reported per point. For an electroweak contribution with a snapping
    /// convention the estimates refer to the snapped point and
    /// [`FormFactorEvaluation::snapping_shifts`] bounds its shift from the requested
    /// masses.
    ///
    /// # Errors
    /// Invalid input (a point that fails validation is named), an electroweak engine
    /// that cannot be built, or without a Symbolica licence an electroweak contribution
    /// on a thread that may not use Symbolica.
    pub fn form_factors(
        &self,
        contribution: Contribution,
        points: &Points,
        tolerance: Option<f64>,
    ) -> Result<FormFactorEvaluation> {
        let tolerance = tolerance
            .unwrap_or(self.base.precision_control().initial_share * self.precision_target());
        if !(tolerance > 0.0 && tolerance.is_finite()) {
            return Err(Error::InvalidInput(format!(
                "the tolerance must be positive and finite, got {tolerance}"
            )));
        }
        let batch = self.kinematics(points)?;
        batch.check_physical()?;
        let ew = matches!(contribution, Contribution::EwW | Contribution::EwZ);
        let tolerances = vec![tolerance; batch.len()];
        // (form factors, relative error, snapping shift) per point.
        let results: Vec<Result<(FormFactors<f64>, f64, f64)>> = if ew {
            let provider = self.ew_provider()?;
            let call = || provider.evaluate(contribution, &batch, &tolerances);
            let estimates = match &self.pool {
                Some(pool) if self.licensed => pool.install(call)?,
                _ => call()?,
            };
            estimates
                .into_iter()
                .map(|result| {
                    result.map(|estimate| {
                        let displacement = estimate.displacement;
                        let shift = if displacement.counted {
                            0.0
                        } else {
                            displacement.relative
                        };
                        let relative_error = estimate.relative_error();
                        (estimate.form_factors, relative_error, shift)
                    })
                })
                .collect()
        } else {
            let provider = self
                .base
                .provider(contribution)
                .ok_or_else(|| {
                    Error::Unsupported(format!("no provider is registered for {contribution:?}"))
                })?
                .clone();
            let call =
                || provider.form_factors_estimated_per_point(contribution, &batch, &tolerances);
            let estimates = match &self.pool {
                Some(pool) => pool.install(call)?,
                None => call()?,
            };
            estimates
                .into_iter()
                .map(|result| {
                    result.map(|estimated| (estimated.form_factors, estimated.relative_error, 0.0))
                })
                .collect()
        };
        let nan = Complex::new(f64::NAN, f64::NAN);
        let mut evaluation = FormFactorEvaluation {
            contribution,
            values: Vec::with_capacity(batch.len()),
            relative_errors: Vec::with_capacity(batch.len()),
            tolerance,
            snapping_shifts: Vec::with_capacity(batch.len()),
            failures: Vec::with_capacity(batch.len()),
        };
        for (index, result) in results.into_iter().enumerate() {
            match result {
                Ok((FormFactors { values }, relative_error, shift)) => {
                    evaluation.values.push(values);
                    evaluation.relative_errors.push(relative_error);
                    evaluation.snapping_shifts.push(shift);
                    evaluation.failures.push(None);
                }
                Err(error) => {
                    evaluation.values.push([nan; 4]);
                    evaluation.relative_errors.push(f64::INFINITY);
                    evaluation.snapping_shifts.push(f64::NAN);
                    evaluation
                        .failures
                        .push(Some(format!("{contribution:?} at point {index}: {error}")));
                }
            }
        }
        Ok(evaluation)
    }

    /// The colour-stripped complex helicity amplitudes `A(l1, l2, l4)` of the coherent sum
    /// of `contributions` (full amplitude `f^{abc} A`), indexed by
    /// [`crate::tensor::HelicityConfiguration::index`] (MadGraph order `---, --+, ...,
    /// +++`), with HELAS phases. The eight `(24/256) |A_h|^2` add up to the helicity sum.
    /// The form factors meet the precision target on `|sum A|^2` only, so a configuration
    /// is accurate to about the target times the summed value: `(24/256) |A_h|^2` equals
    /// the per-helicity value of [`Self::evaluate`] to rounding where the configuration
    /// carries a sizeable part of the sum, while a strongly suppressed configuration, for
    /// which [`Self::evaluate`] re-requests more precise form factors, can differ much
    /// more relative to its own value
    /// ([`crate::matrix_element::MatrixElement::helicity_amplitudes`]).
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for invariants (the phases depend on the momenta) or no
    /// contribution; as [`Self::evaluate`].
    pub fn helicity_amplitudes(
        &self,
        contributions: &[Contribution],
        points: &Points,
        alpha_s: AlphaS<'_>,
    ) -> Result<Vec<[Complex<f64>; 8]>> {
        let Points::Momenta(momenta) = points else {
            return Err(Error::InvalidInput(
                "complex helicity amplitudes need momenta: their phases depend on the \
                 azimuth of the outgoing gluon"
                    .into(),
            ));
        };
        let ew = contributions
            .iter()
            .any(|c| matches!(c, Contribution::EwW | Contribution::EwZ));
        let engine = self.matrix_element_for(ew)?;
        engine.helicity_amplitudes(contributions, momenta, alpha_s, self.momentum_tolerance)
    }

    fn ggh_parameters(&self, options: &GgHOptions) -> Result<(Parameters, f64)> {
        let parameters = match options.alpha_s {
            Some(alpha_s) => self.parameters.with_alpha_s(alpha_s)?,
            None => self.parameters.clone(),
        };
        let mu_r = options.mu_r.unwrap_or(parameters.mh());
        Ok((parameters, mu_r))
    }

    /// One of the old `g g -> H` processes, in GeV^2 ([`crate::ggh`]).
    ///
    /// # Errors
    /// [`Error::Unsupported`] outside the validity range of the old constants (masses
    /// within 1e-4 of the constants' mass point, `muR = mH`).
    pub fn ggh(&self, piece: GgHPiece, options: &GgHOptions) -> Result<f64> {
        let (parameters, mu_r) = self.ggh_parameters(options)?;
        match piece {
            GgHPiece::HeftBorn => Ok(ggh::heft_born(&parameters)),
            GgHPiece::HeftVirtual => ggh::heft_virtual(&parameters, mu_r, options.eps_order),
            GgHPiece::EwHeftBorn(bosons) => {
                ggh::ew_heft_born(&parameters, mu_r, bosons, options.ew_loops)
            }
            GgHPiece::EwHeftVirtual(bosons) => ggh::ew_heft_virtual(
                &parameters,
                mu_r,
                bosons,
                options.ew_loops,
                options.eps_order,
            ),
        }
    }

    /// The `g g -> H` coefficients ([`GgHCoefficients`]).
    ///
    /// # Errors
    /// As [`Self::ggh`].
    pub fn ggh_coefficients(&self, options: &GgHOptions) -> Result<GgHCoefficients> {
        let (parameters, mu_r) = self.ggh_parameters(options)?;
        let zero = Complex::new(0.0, 0.0);
        let two = matches!(options.ew_loops, EwLoops::TwoLoop | EwLoops::Both);
        let three = matches!(options.ew_loops, EwLoops::ThreeLoop | EwLoops::Both);
        let two_loop = |boson| -> Result<Complex<f64>> {
            let value = ggh::ew_two_loop(&parameters, boson, mu_r)?;
            Ok(if two { value } else { zero })
        };
        let three_loop = |boson| -> Result<Complex<f64>> {
            let value = ggh::ew_three_loop(&parameters, boson, mu_r)?;
            Ok(if three { value } else { zero })
        };
        Ok([
            ggh::heft_tree(&parameters),
            ggh::heft_one_loop(&parameters, mu_r, options.eps_order)?,
            two_loop(ggh::Boson::W)?,
            two_loop(ggh::Boson::Z)?,
            three_loop(ggh::Boson::W)?,
            three_loop(ggh::Boson::Z)?,
        ])
    }

    /// A sum of products of `g g -> H` amplitudes (indices into
    /// [`madgraph::GGH_AMPLITUDES`], first `<=` second): `|a_i|^2 mH^4/64` for `i == j`,
    /// `2 Re(a_i conj a_j) mH^4/64` otherwise, in GeV^2.
    ///
    /// # Errors
    /// As [`Self::ggh`]; [`Error::InvalidInput`] for an index beyond 5.
    pub fn ggh_pairs(&self, pairs: &[(usize, usize)], options: &GgHOptions) -> Result<f64> {
        let coefficients = self.ggh_coefficients(options)?;
        let mh = self.parameters.mh();
        let mut total = 0.0;
        for &(i, j) in pairs {
            let (Some(a), Some(b)) = (coefficients.get(i), coefficients.get(j)) else {
                return Err(Error::InvalidInput(format!(
                    "g g > H has six amplitudes, got the pair ({i}, {j})"
                )));
            };
            total += if i == j {
                ggh::squared(*a, mh)
            } else {
                ggh::interference(*a, *b, mh)
            };
        }
        Ok(total)
    }

    /// The `g g -> H` quantity selected by old coupling orders, e.g.
    /// `GGHEFT^2==1 GGHEW^2==1 QCD^2==6`, in GeV^2.
    ///
    /// # Errors
    /// As [`madgraph::split_orders`] and [`Self::ggh`].
    pub fn ggh_orders(&self, orders: &str, options: &GgHOptions) -> Result<f64> {
        let constraints = parse_order_constraints(orders)?;
        let listing = madgraph::split_orders(madgraph::Process::GgH, &constraints)?;
        let pairs: Vec<(usize, usize)> = listing
            .entries
            .iter()
            .filter(|entry| entry.chosen)
            .flat_map(|entry| entry.pairs.iter().copied())
            .collect();
        self.ggh_pairs(&pairs, options)
    }

    /// The point bank, loading it if needed (it is shared with the electroweak engine).
    ///
    /// # Errors
    /// [`Error::Cache`], [`Error::Io`] or [`Error::InvalidInput`] when a bank cannot be
    /// loaded.
    pub fn bank(&self) -> Result<Arc<PointBank>> {
        Ok(self.bank_state()?.bank.clone())
    }

    /// What was loaded into the bank, in order.
    ///
    /// # Errors
    /// As [`Self::bank`].
    pub fn bank_sources(&self) -> Result<Vec<LoadReport>> {
        Ok(self
            .bank_state()?
            .sources
            .lock()
            .expect("bank sources")
            .clone())
    }

    /// Statistics of the bank, one entry per family.
    ///
    /// # Errors
    /// As [`Self::bank`].
    pub fn bank_statistics(&self) -> Result<Vec<BankStats>> {
        let bank = self.bank()?;
        Ok(FAMILIES.iter().map(|&family| bank.stats(family)).collect())
    }

    /// Merge a bank file or a directory of `*.pphj` files into the bank (the records are
    /// counted as loaded, not grown). An electroweak engine that exists already re-indexes
    /// the bank.
    ///
    /// # Errors
    /// As [`crate::cache::PointBank::load`].
    pub fn load_bank(&self, path: impl AsRef<Path>) -> Result<Vec<LoadReport>> {
        let path = path.as_ref();
        let state = self.bank_state()?;
        let reports = if path.is_dir() {
            state.bank.load_dir(path)?
        } else {
            vec![state.bank.load(path)?]
        };
        state.remember();
        state
            .sources
            .lock()
            .expect("bank sources")
            .extend(reports.iter().cloned());
        if let Some(ew) = self.ew.lock().expect("electroweak state").as_ref() {
            ew.provider.engine().rebuild_index()?;
        }
        Ok(reports)
    }

    /// Number of records per family ([`crate::cache::FAMILIES`] order) that the bank
    /// gained since it was loaded.
    ///
    /// # Errors
    /// As [`Self::bank`].
    pub fn grown_records(&self) -> Result<[usize; 2]> {
        let state = self.bank_state()?;
        let known = state.known.lock().expect("bank digests");
        let mut counts = [0; 2];
        for ((count, family), known) in counts.iter_mut().zip(FAMILIES).zip(known.iter()) {
            *count = state
                .bank
                .infos(family)
                .iter()
                .filter(|info| !known.contains(&info.digest))
                .count();
        }
        Ok(counts)
    }

    fn grown_bank(&self) -> Result<PointBank> {
        let state = self.bank_state()?;
        let known = state.known.lock().expect("bank digests").clone();
        state.bank.filtered(|info| {
            let index = FAMILIES.iter().position(|&f| f == info.family).unwrap_or(0);
            !known[index].contains(&info.digest)
        })
    }

    /// The file of one family's grown records: `<directory>/<stem>_<family>.pphj`.
    pub fn grown_path(directory: impl AsRef<Path>, stem: &str, family: Family) -> PathBuf {
        directory
            .as_ref()
            .join(format!("{stem}_{}.pphj", family_name(family)))
    }

    /// Write the records the bank gained since it was loaded to
    /// `<directory>/<stem>_planar.pphj` and `<directory>/<stem>_nonplanar.pphj`
    /// (replacing them; families without grown records are skipped). Use one stem per
    /// job and merge afterwards, or [`Self::append_grown`] for a shared file.
    ///
    /// # Errors
    /// As [`crate::cache::PointBank::save`].
    pub fn save_grown(
        &self,
        directory: impl AsRef<Path>,
        stem: &str,
    ) -> Result<Vec<(GrownFile, SaveReport)>> {
        let grown = self.grown_bank()?;
        let mut written = Vec::new();
        for family in FAMILIES {
            let records = grown.infos(family).len();
            if records == 0 {
                continue;
            }
            let path = Self::grown_path(&directory, stem, family);
            let report = grown.save(family, &path)?;
            written.push((
                GrownFile {
                    family,
                    path,
                    records,
                },
                report,
            ));
        }
        Ok(written)
    }

    /// Append the records the bank gained since it was loaded to
    /// `<directory>/<stem>_planar.pphj` and `<directory>/<stem>_nonplanar.pphj`, creating
    /// them if needed (safe for several processes sharing the files, where the file
    /// system supports locks; see `docs/cache-format.md`).
    ///
    /// # Errors
    /// As [`crate::cache::PointBank::append`].
    pub fn append_grown(
        &self,
        directory: impl AsRef<Path>,
        stem: &str,
    ) -> Result<Vec<(GrownFile, AppendReport)>> {
        let grown = self.grown_bank()?;
        let mut written = Vec::new();
        for family in FAMILIES {
            let records = grown.infos(family).len();
            if records == 0 {
                continue;
            }
            let path = Self::grown_path(&directory, stem, family);
            let report = grown.append(family, &path)?;
            written.push((
                GrownFile {
                    family,
                    path,
                    records,
                },
                report,
            ));
        }
        Ok(written)
    }

    /// Save every record of one family of the bank to `path`.
    ///
    /// # Errors
    /// As [`crate::cache::PointBank::save`].
    pub fn save_bank(&self, family: Family, path: impl AsRef<Path>) -> Result<SaveReport> {
        self.bank()?.save(family, path)
    }
}

/// Combine the per-term results of the evaluator into the quantities.
fn aggregate(quantities: &[NamedTerm], plan: &Plan, detailed: DetailedEvaluation) -> Evaluation {
    let n = detailed.len();
    let mut evaluation = Evaluation {
        names: quantities.iter().map(|q| q.name().to_string()).collect(),
        values: Vec::new(),
        errors: Vec::new(),
        relative_errors: Vec::new(),
        term_met: Vec::new(),
        met: detailed.target_met.clone(),
        failures: detailed
            .failures
            .iter()
            .map(|failure| failure.as_ref().map(|f| f.error.to_string()))
            .collect(),
        precision_target: detailed.precision_target,
        rerequested_points: detailed.rerequested_points(),
    };
    for parts in &plan.parts {
        let terms: Vec<_> = parts.iter().map(|&p| &detailed.terms[p]).collect();
        let mut values = Vec::with_capacity(n);
        let mut errors = Vec::with_capacity(n);
        let mut relative = Vec::with_capacity(n);
        let mut met = Vec::with_capacity(n);
        for i in 0..n {
            let value: f64 = terms.iter().map(|t| t.values[i]).sum();
            let error: f64 = terms.iter().map(|t| t.errors[i]).sum();
            let scale: f64 = terms.iter().map(|t| t.scales[i]).sum();
            values.push(value);
            errors.push(error);
            relative.push(if error == 0.0 { 0.0 } else { error / scale });
            met.push(terms.iter().all(|t| t.target_met[i]));
        }
        evaluation.values.push(values);
        evaluation.errors.push(errors);
        evaluation.relative_errors.push(relative);
        evaluation.term_met.push(met);
    }
    evaluation
}

/// Merge bank files or directories into one file per family,
/// `<directory>/<stem>_planar.pphj` and `<directory>/<stem>_nonplanar.pphj` (families
/// without records are skipped); at points present in several inputs the more accurate
/// record is kept, and the output does not depend on the order of the inputs.
///
/// # Errors
/// As [`crate::cache::PointBank::load`] and [`crate::cache::PointBank::save`];
/// [`Error::InvalidInput`] for no input.
pub fn merge_banks(
    inputs: &[PathBuf],
    directory: impl AsRef<Path>,
    stem: &str,
) -> Result<Vec<(PathBuf, SaveReport)>> {
    if inputs.is_empty() {
        return Err(Error::InvalidInput("no bank to merge".into()));
    }
    let bank = PointBank::new();
    for path in inputs {
        if path.is_dir() {
            bank.load_dir(path)?;
        } else {
            bank.load(path)?;
        }
    }
    let mut written = Vec::new();
    for family in FAMILIES {
        if bank.infos(family).is_empty() {
            continue;
        }
        let path = Calculator::grown_path(&directory, stem, family);
        let report = bank.save(family, &path)?;
        written.push((path, report));
    }
    Ok(written)
}

/// Check a bank file ([`crate::cache::PointBank::verify_file`]; `deep` decodes every
/// record).
///
/// # Errors
/// [`Error::Cache`] for a damaged file, [`Error::Io`] when it cannot be read.
pub fn verify_bank(path: impl AsRef<Path>, deep: bool) -> Result<VerifyReport> {
    PointBank::verify_file(path, deep)
}

/// Counts of a [`BankStats`] in plain types: records, stored bytes, records by verified
/// digits and by boson mass ratio (as decimal text).
pub fn bank_counts(
    stats: &BankStats,
) -> (usize, u64, BTreeMap<u32, usize>, BTreeMap<String, usize>) {
    let by_b = stats
        .by_b()
        .into_iter()
        .map(|(b, count)| (crate::cache::format_rational(&b), count))
        .collect();
    (
        stats.records,
        stats.stored_bytes,
        stats.by_verified_digits.clone(),
        by_b,
    )
}
