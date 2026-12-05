//! The user-facing layer: one [`Calculator`] that owns the parameters, the matrix-element
//! evaluator with all providers, the point bank, the precision target and the threads.
//!
//! ```no_run
//! use pp_hj::calculator::{Calculator, NamedTerm};
//! use pp_hj::matrix_element::{AlphaS, HelicitySelection};
//!
//! let calculator = Calculator::new()?;
//! let points = calculator.invariants(vec![1.0e6], vec![-2.95745822106593405e5])?;
//! let terms = [NamedTerm::parse("|HEFT|^2")?, NamedTerm::parse("GGGHQCD^2==2")?];
//! let values = calculator.evaluate(&terms, &points, AlphaS::Reference, HelicitySelection::Summed)?;
//! println!("|HEFT|^2 = {:e}, |top|^2 = {:e}", values[0][0], values[1][0]);
//! # Ok::<(), pp_hj::Error>(())
//! ```
//!
//! # What it owns
//!
//! * [`Parameters`]: the pp_hj defaults (`MW = 80.385`) or any [`SmInputs`]
//!   ([`CalculatorBuilder::inputs`]; a MadGraph `param_card.dat` is read by
//!   [`madgraph::parse_param_card`]).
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
//! # Plain and detailed evaluations
//!
//! [`Calculator::evaluate`] and [`Calculator::evaluate_subprocess`] return the values. A
//! value whose estimated relative error is 1 or more (no significant digit) raises
//! [`Error::Accuracy`], naming the point. Values that miss the precision target by less
//! are returned, and the call records one [`Shortfall`] in [`Calculator::warnings`] (the
//! first of a calculator is also printed to standard error). The detailed evaluations
//! ([`Calculator::evaluate_detailed`], [`Calculator::evaluate_subprocess_detailed`])
//! return every point with its error estimate and flags, whatever its accuracy.
//! [`Calculator::evaluate_with_shortfall`] and
//! [`Calculator::evaluate_subprocess_with_shortfall`] return the shortfall instead of
//! recording it, for hosts that report it their own way (the Python module warns).
//!
//! # Inputs and mass ratios
//!
//! Every calculator starts from the one default parameter set,
//! [`SmInputs::pp_hj_default`] (`MH = 125`, `MT = ymt = 125 sqrt(23/12)`, `MB = ymb = 4.2`,
//! `MW = 80.385`), whatever it evaluates; [`CalculatorBuilder::inputs`] replaces it.
//!
//! The electroweak point bank stores boundary values at two mass ratios
//! `b = mH^2 / mV^2` (those of the old code's grid, at `MH = 125.09`,
//! [`SmInputs::electroweak_reference`]). Every point is evaluated at the masses of the
//! parameters exactly: when their ratio differs from the stored ones (as at the default
//! `MH = 125`), the transport moves in `b` as well, and the error estimates refer to the
//! point asked for.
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
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

use symbolica::domains::float::Complex;

use crate::cache::{
    AppendReport, BankStats, FAMILIES, LoadReport, PointBank, SaveReport, SkippedFile,
    VerifyReport, default_banks, family_name,
};
use crate::ew::Family;
use crate::ew::engine::{EngineOptions, WriteBack};
use crate::ew::provider::EwProvider;
use crate::ggh::{self, EpsOrder, EwBosons, EwLoops, GgHHelicity};
use crate::kinematics::{DEFAULT_TOLERANCE, KinematicsBatch, MomentumBatch, RECONSTRUCTION_SENSITIVITY};
use crate::matrix_element::{
    AlphaS, DEFAULT_PRECISION_TARGET, DetailedEvaluation, HelicitySelection, MatrixElement, Term,
};
use crate::params::{Parameters, SmInputs, decimal_from_f64};
use crate::masters::engine::{QcdTransport, RegionPolicy, TransportBudget};
use crate::qcd::grid_provider::{GridProvider, GridProviderOptions};
use crate::qcd::provider::QcdFormFactorProvider;
use crate::qcd::{QcdEvaluator, QcdOptions, RenormalisationScale, Subprocess};
use crate::{Contribution, Error, FormFactors, Result};

/// Whether the construction of an electroweak engine has been recorded as the one that
/// read or compiled the projection of the process (`Calculator::ew_state`): one record
/// says so, also when two calculators built their first engines at the same time.
static PROJECTION_RECORDED: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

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
    /// (licensed), `Some(1)` without a licence and on a platform without threads
    /// ([`crate::platform::THREADS`]).
    pub max_threads: Option<usize>,
    /// A sentence for users.
    pub summary: String,
}

/// The warning of a calculator that was asked for `requested` threads on a platform without
/// threads ([`crate::platform::THREADS`]).
fn one_thread_warning(requested: usize) -> String {
    format!(
        "{} of pp_hj runs on one thread: threads={requested} is taken as threads=1",
        crate::platform::name()
    )
}

/// The licence state of Symbolica in this process.
pub fn licence_status() -> LicenceStatus {
    let licensed = crate::symbolic_guard::is_licensed();
    if !crate::platform::THREADS {
        // Symbolica asks for no licence key on this platform, and nothing can use a second thread
        return LicenceStatus {
            licensed,
            max_threads: Some(1),
            summary: "WebAssembly build: Symbolica needs no licence key here, and every computation runs on one \
                      thread (a request for more threads is taken as one)."
                .into(),
        };
    }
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
/// every quantity at every point.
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

    /// The values of a plain evaluation ([`Calculator::evaluate`]) and the [`Shortfall`]
    /// of the points that missed the precision target, if any; `kinematics` describes a
    /// point for the messages. The evaluation has no failures (the plain evaluations raise
    /// them first).
    ///
    /// # Errors
    /// [`Error::Accuracy`] when a value has no significant digit (an estimated relative
    /// error of 1 or more), naming the worst such point, its kinematics and its estimate.
    pub fn into_plain(self, kinematics: impl Fn(usize) -> String) -> Result<(Vec<Vec<f64>>, Option<Shortfall>)> {
        let n = self.len();
        // (quantity, point, relative error) of the worst value without a significant digit
        // and of the worst miss, and their counts
        let mut rough: Option<(usize, usize, f64)> = None;
        let mut roughs = 0usize;
        let mut worst: Option<(usize, usize, f64)> = None;
        let mut missed = 0usize;
        for i in 0..n {
            let mut point_missed = false;
            for q in 0..self.values.len() {
                let relative = self.relative_errors[q][i];
                if relative >= 1.0 || relative.is_nan() {
                    roughs += 1;
                    if rough.is_none_or(|(_, _, r)| relative > r || relative.is_nan()) {
                        rough = Some((q, i, relative));
                    }
                } else if !self.term_met[q][i] {
                    point_missed = true;
                    if worst.is_none_or(|(_, _, r)| relative > r) {
                        worst = Some((q, i, relative));
                    }
                }
            }
            missed += usize::from(point_missed);
        }
        if let Some((q, i, relative)) = rough {
            let others = match roughs - 1 {
                0 => String::new(),
                1 => "; one more value has none".to_string(),
                more => format!("; {more} more values have none"),
            };
            return Err(Error::Accuracy(format!(
                "{} at point {i} ({}) has no significant digit: its relative error estimate is {relative:.1e} \
                 (precision target {:.0e}){others}. The detailed evaluation returns such values flagged",
                self.names[q],
                kinematics(i),
                self.precision_target
            )));
        }
        let shortfall = worst.map(|(q, i, relative)| Shortfall {
            missed,
            points: n,
            target: self.precision_target,
            quantity: self.names[q].clone(),
            point: i,
            kinematics: kinematics(i),
            relative_error: relative,
        });
        Ok((self.values, shortfall))
    }
}

/// The most shortfalls of plain evaluations that [`Calculator::warnings`] keeps.
pub const MAX_SHORTFALL_WARNINGS: usize = 100;

/// The points of a plain evaluation ([`Calculator::evaluate`],
/// [`Calculator::evaluate_subprocess`]) that missed the precision target. Their values were
/// returned, each with an estimated relative error below 1 (a value without a significant
/// digit raises [`Error::Accuracy`]); the detailed evaluations flag them point by point.
#[derive(Clone, Debug, PartialEq)]
pub struct Shortfall {
    /// The points at which some quantity missed the target.
    pub missed: usize,
    /// The points of the evaluation.
    pub points: usize,
    /// The precision target.
    pub target: f64,
    /// The quantity with the largest relative error estimate among the misses.
    pub quantity: String,
    /// Its point: the index in the batch.
    pub point: usize,
    /// The point's kinematics (`sqrt(s) = ... GeV, z = ...`).
    pub kinematics: String,
    /// The largest relative error estimate among the misses.
    pub relative_error: f64,
}

impl std::fmt::Display for Shortfall {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} of {} point{} missed the precision target {:.0e} (largest relative error estimate {:.1e}: {} at point {}, \
             {}); the values are returned, the detailed evaluation flags them",
            self.missed,
            self.points,
            if self.points == 1 { "" } else { "s" },
            self.target,
            self.relative_error,
            self.quantity,
            self.point,
            self.kinematics
        )
    }
}

/// The most points of a quick request ([`is_quick`]).
pub const QUICK_POINTS: usize = 64;

/// Whether a request is quick: at most [`QUICK_POINTS`] points of HEFT and the one-loop
/// amplitudes from their closed forms (`g g > H g` at `eps^0`, as `gg_eps0` says; every
/// order of the quark channels), with no electroweak amplitude, no two-loop piece and no
/// master integral, hence no transport and no kernel. Such a request takes well under a
/// second; hosts may run it without a [`crate::progress::Monitor`] (the Python module
/// does, so that a call of one point costs microseconds).
pub fn is_quick(
    subprocess: Subprocess,
    contributions: impl IntoIterator<Item = Contribution>,
    gg_eps0: bool,
    points: usize,
) -> bool {
    points <= QUICK_POINTS
        && (subprocess != Subprocess::GgHg || gg_eps0)
        && contributions
            .into_iter()
            .all(|c| matches!(c, Contribution::Heft | Contribution::TopLoop | Contribution::BottomLoop))
}

/// Form factors of a QCD piece over a batch ([`Calculator::qcd_form_factors`]).
#[derive(Clone, Debug, PartialEq)]
pub struct QcdFormFactorEvaluation {
    /// The contribution.
    pub contribution: Contribution,
    /// The subprocess.
    pub subprocess: Subprocess,
    /// The order in `eps`.
    pub order: i8,
    /// Whether the values are in the plugin's normalisation.
    pub plugin: bool,
    /// Per point: `F1..F4` (`g g > H g`) or `F1, F2` and two zeros (quark channels); NaN
    /// at failures.
    pub values: Vec<[Complex<f64>; 4]>,
    /// Bounds on the absolute errors (infinite at failures).
    pub errors: Vec<[f64; 4]>,
    /// The failure at every point, if any.
    pub failures: Vec<Option<String>>,
}

/// The pole check of a two-loop QCD piece over a batch ([`Calculator::qcd_pole_check`]).
#[derive(Clone, Debug, PartialEq)]
pub struct QcdPoleCheckEvaluation {
    /// The two-loop piece.
    pub contribution: Contribution,
    /// The subprocess.
    pub subprocess: Subprocess,
    /// Per point, `[eps^-2, eps^-1]`: the largest difference between the piece's pole and
    /// Catani's prediction over the form factors, relative to the form factor's scale (NaN
    /// at failures).
    pub relative: Vec<[f64; 2]>,
    /// The same differences relative to the sum of the two error bounds (0 where both
    /// vanish, infinite at failures): at most about 1 when the poles cancel within the
    /// estimates.
    pub against_bounds: Vec<[f64; 2]>,
    /// The failure at every point, if any.
    pub failures: Vec<Option<String>>,
}

/// Form factors of one contribution over a batch, with error estimates.
#[derive(Clone, Debug, PartialEq)]
pub struct FormFactorEvaluation {
    /// The contribution.
    pub contribution: Contribution,
    /// `F1..F4` at every point in the normalisation of [`crate::types`] (the old scripts'
    /// output); NaN where the point failed.
    pub values: Vec<[Complex<f64>; 4]>,
    /// The estimate of the relative error of the amplitude in the helicity-summed Gram
    /// norm for the returned binary64 values: the provider's estimate including the
    /// rounding of its values to binary64 (for the HEFT closed form a bound on its binary64
    /// arithmetic, [`crate::heft::rounding_errors`]); infinite at failures. A tolerance
    /// below binary64 precision (about `1e-16`) cannot be met.
    pub relative_errors: Vec<f64>,
    /// The tolerance that was requested.
    pub tolerance: f64,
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

/// A `g g -> H` value with its error estimate ([`Calculator::ggh_detailed`],
/// [`Calculator::ggh_pairs_detailed`], [`Calculator::ggh_orders_detailed`]).
///
/// The pieces are closed forms of the parameters and of the old analytic constants (read
/// as binary64), so the error estimate is a bound on the binary64 rounding of their
/// evaluation ([`GGH_COEFFICIENT_ROUNDINGS`], [`GGH_PRODUCT_ROUNDINGS`]); the accuracy of
/// the constants themselves (40 digits) is not part of it. The precision target applies as
/// for `g g > H g`: `error <= target * scale` with `scale = |value|`, or 1% of the
/// Cauchy-Schwarz bound `2 |a| |b| mH^4/64` of the interferences when that is larger.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GgHEvaluation {
    /// The value in GeV^2.
    pub value: f64,
    /// The estimated absolute error in GeV^2.
    pub error: f64,
    /// `error / scale` (0 for an exact zero).
    pub relative_error: f64,
    /// Whether the value meets the precision target.
    pub met: bool,
    /// The precision target that applied.
    pub precision_target: f64,
    /// The helicity configuration of the gluons, `None` for the helicity sum.
    pub helicity: Option<GgHHelicity>,
}

/// Rounded binary64 operations charged to every `g g -> H` coefficient, in unit roundoffs
/// of its modulus: the derived parameters, the coupling, the constant and the form factor
/// take about a dozen, counted generously.
pub const GGH_COEFFICIENT_ROUNDINGS: f64 = 32.0;

/// Rounded binary64 operations charged to every product of two coefficients (the square or
/// interference and the tensor square `mH^4/64`), in unit roundoffs of its bound; the sum
/// of the products adds one per product.
pub const GGH_PRODUCT_ROUNDINGS: f64 = 8.0;

/// The estimated error and the scale of the target of a sum of `g g -> H` products
/// ([`GgHEvaluation`]).
fn ggh_error(pairs: &[(usize, usize)], coefficients: &[Option<Complex<f64>>; 6], mh: f64, value: f64) -> (f64, f64) {
    let modulus = |index: usize| coefficients[index].map_or(0.0, |a| a.re.hypot(a.im));
    let tensor = ggh::tensor_square(mh);
    let (mut bounds, mut interferences) = (0.0, 0.0);
    for &(i, j) in pairs {
        let bound = modulus(i) * modulus(j) * tensor * if i == j { 1.0 } else { 2.0 };
        bounds += bound;
        if i != j {
            interferences += bound;
        }
    }
    let roundings = 2.0 * GGH_COEFFICIENT_ROUNDINGS + GGH_PRODUCT_ROUNDINGS + pairs.len() as f64;
    let error = roundings * (f64::EPSILON / 2.0) * bounds;
    (error, value.abs().max(0.01 * interferences))
}

/// The products of `g g -> H` coefficients (indices into [`madgraph::GGH_AMPLITUDES`]) that
/// a piece adds up ([`crate::ggh`]).
fn ggh_piece_pairs(piece: GgHPiece) -> Vec<(usize, usize)> {
    // W first, Z second, as in GGH_AMPLITUDES (two loops: 2, 3; three loops: 4, 5).
    let bosons = |bosons: EwBosons| -> &'static [usize] {
        match bosons {
            EwBosons::Both => &[0, 1],
            EwBosons::W => &[0],
            EwBosons::Z => &[1],
        }
    };
    match piece {
        GgHPiece::HeftBorn => vec![(0, 0)],
        GgHPiece::HeftVirtual => vec![(0, 1)],
        GgHPiece::EwHeftBorn(b) => bosons(b).iter().map(|&k| (0, 2 + k)).collect(),
        GgHPiece::EwHeftVirtual(b) => bosons(b).iter().flat_map(|&k| [(0, 4 + k), (1, 2 + k)]).collect(),
    }
}

/// One `g g -> H` coefficient (index into [`madgraph::GGH_AMPLITUDES`]). Only the
/// electroweak ones need the mass point of the old constants, and only the one-loop ones
/// need `muR = mH`.
fn ggh_coefficient(
    index: usize,
    parameters: &Parameters,
    mu_r: f64,
    options: &GgHOptions,
) -> Result<Complex<f64>> {
    let zero = Complex::new(0.0, 0.0);
    let two = matches!(options.ew_loops, EwLoops::TwoLoop | EwLoops::Both);
    let three = matches!(options.ew_loops, EwLoops::ThreeLoop | EwLoops::Both);
    let two_loop = |boson| -> Result<Complex<f64>> {
        let value = ggh::ew_two_loop(parameters, boson, mu_r)?;
        Ok(if two { value } else { zero })
    };
    let three_loop = |boson| -> Result<Complex<f64>> {
        let value = ggh::ew_three_loop(parameters, boson, mu_r)?;
        Ok(if three { value } else { zero })
    };
    match index {
        0 => Ok(ggh::heft_tree(parameters)),
        1 => ggh::heft_one_loop(parameters, mu_r, options.eps_order),
        2 => two_loop(ggh::Boson::W),
        3 => two_loop(ggh::Boson::Z),
        4 => three_loop(ggh::Boson::W),
        5 => three_loop(ggh::Boson::Z),
        _ => Err(Error::InvalidInput(format!(
            "g g > H has six amplitudes (0..5), got {index}"
        ))),
    }
}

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

/// What [`Calculator::save_grid`] wrote.
#[derive(Clone, Debug, serde::Serialize)]
pub struct GridSave {
    /// The grown layer (`None` without growth).
    pub layer: Option<PathBuf>,
    /// The QCD files written.
    pub qcd: Vec<GridSaveFile>,
    /// The electroweak files appended to.
    pub electroweak: Vec<GridSaveFile>,
    /// The QCD engine's growth so far ([`crate::masters::grow::GrowthStatistics`]).
    pub growth: Option<crate::masters::grow::GrowthStatistics>,
    /// Electroweak records grown since the bank was loaded.
    pub ew_grown: usize,
}

/// One file of a [`GridSave`].
#[derive(Clone, Debug, serde::Serialize)]
pub struct GridSaveFile {
    /// `qcd-2l-top`, `planar`, ...
    pub bank: String,
    /// The file.
    pub path: PathBuf,
    /// Records offered to it.
    pub written: usize,
    /// Records new to it.
    pub added: usize,
    /// Records in it afterwards.
    pub records: usize,
}

/// Writes the grown records when an evaluation returns ([`Calculator::save_grid`]); a
/// failure becomes a warning, the evaluation's result stands.
struct GridOnReturn<'a>(&'a Calculator);

impl Drop for GridOnReturn<'_> {
    fn drop(&mut self) {
        if self.0.growth_layer.is_none() || std::thread::panicking() {
            return;
        }
        if let Err(error) = self.0.save_grid() {
            self.0.warn_once(Some(format!("the grown records could not be written to the grid: {error}")));
        }
    }
}

/// Builder of a [`Calculator`].
#[derive(Clone, Debug)]
pub struct CalculatorBuilder {
    inputs: SmInputs,
    qcd: QcdOptions,
    two_loop: Option<Arc<dyn QcdFormFactorProvider>>,
    qcd_banks: Vec<PathBuf>,
    qcd_region: RegionPolicy,
    qcd_transport: QcdTransport,
    qcd_budget: Option<TransportBudget>,
    parameters: Option<Parameters>,
    precision_target: f64,
    threads: usize,
    bank_paths: Vec<PathBuf>,
    default_banks: bool,
    engine_options: EngineOptions,
    momentum_tolerance: f64,
    grow_grid: bool,
    grown_dir: Option<PathBuf>,
    growth_rule: crate::masters::grow::GrowthRule,
}

impl Default for CalculatorBuilder {
    fn default() -> Self {
        Self {
            inputs: SmInputs::pp_hj_default(),
            qcd: QcdOptions::default(),
            two_loop: None,
            qcd_banks: Vec::new(),
            qcd_region: RegionPolicy::default(),
            qcd_transport: QcdTransport::default(),
            qcd_budget: None,
            parameters: None,
            precision_target: DEFAULT_PRECISION_TARGET,
            threads: 1,
            bank_paths: Vec::new(),
            default_banks: true,
            engine_options: EngineOptions::default(),
            momentum_tolerance: DEFAULT_TOLERANCE,
            grow_grid: false,
            grown_dir: None,
            growth_rule: crate::masters::grow::GrowthRule::default(),
        }
    }
}

impl CalculatorBuilder {
    /// The defaults: pp_hj inputs ([`SmInputs::pp_hj_default`]: `MH = 125`,
    /// `MT = ymt = 125 sqrt(23/12)`, `MB = ymb = 4.2`, `MW = 80.385`), the default QCD
    /// options, precision target 1e-5, one thread, the default banks, the default
    /// electroweak engine options and momentum tolerance
    /// [`crate::kinematics::DEFAULT_TOLERANCE`].
    pub fn new() -> Self {
        Self::default()
    }

    /// Standard Model inputs.
    pub fn inputs(mut self, inputs: SmInputs) -> Self {
        self.inputs = inputs;
        self.parameters = None;
        self
    }

    /// The Higgs mass `MH` in GeV (a decimal), on top of the inputs so far: one mass
    /// changes only that mass.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for a text that is not a decimal.
    pub fn mh(self, value: &str) -> Result<Self> {
        self.with_input(|inputs, v| inputs.mh = v, value)
    }

    /// The top mass of the loops `MT` in GeV (a decimal), on top of the inputs so far.
    ///
    /// # Errors
    /// As [`Self::mh`].
    pub fn mt(self, value: &str) -> Result<Self> {
        self.with_input(|inputs, v| inputs.mt = v, value)
    }

    /// The top Yukawa mass `ymt` in GeV (a decimal), on top of the inputs so far.
    ///
    /// # Errors
    /// As [`Self::mh`].
    pub fn ymt(self, value: &str) -> Result<Self> {
        self.with_input(|inputs, v| inputs.ymt = v, value)
    }

    /// The bottom mass of the loops `MB` in GeV (a decimal, zero allowed), on top of the
    /// inputs so far.
    ///
    /// # Errors
    /// As [`Self::mh`].
    pub fn mb(self, value: &str) -> Result<Self> {
        self.with_input(|inputs, v| inputs.mb = v, value)
    }

    /// The bottom Yukawa mass `ymb` in GeV (a decimal, zero allowed), on top of the inputs
    /// so far.
    ///
    /// # Errors
    /// As [`Self::mh`].
    pub fn ymb(self, value: &str) -> Result<Self> {
        self.with_input(|inputs, v| inputs.ymb = v, value)
    }

    fn with_input(
        mut self,
        set: impl FnOnce(&mut SmInputs, symbolica::domains::rational::Rational),
        value: &str,
    ) -> Result<Self> {
        set(&mut self.inputs, crate::params::decimal(value)?);
        self.parameters = None;
        Ok(self)
    }

    /// Parameters derived already (avoids deriving them again).
    pub fn parameters(mut self, parameters: Parameters) -> Self {
        self.inputs = parameters.inputs().clone();
        self.parameters = Some(parameters);
        self
    }

    /// The options of the QCD pieces ([`crate::qcd`]; default [`QcdOptions::default`]).
    /// They do not change the inputs.
    pub fn qcd_options(mut self, options: QcdOptions) -> Self {
        self.qcd = options;
        self
    }

    /// Another source of the two-loop QCD form factors than the default
    /// [`GridProvider`] (the master integrals of the QCD boundary grid: bank nodes and
    /// transports, [`crate::qcd::grid_provider`]).
    pub fn qcd_two_loop(mut self, provider: Arc<dyn QcdFormFactorProvider>) -> Self {
        self.two_loop = Some(provider);
        self
    }

    /// A bank of the QCD master integrals for the default two-loop source: a `qcd-*.pphj`
    /// file or a directory of them (repeatable; searched before `$PP_HJ_CACHE_DIR/qcd` and
    /// the shipped subset, [`crate::masters::banks::default_bank_dirs`]).
    pub fn qcd_bank(mut self, path: impl Into<PathBuf>) -> Self {
        self.qcd_banks.push(path.into());
        self
    }

    /// What the default two-loop source does with points outside the QCD grid's range
    /// ([`RegionPolicy`]; default: transport from the nearest admissible record).
    pub fn qcd_region(mut self, region: RegionPolicy) -> Self {
        self.qcd_region = region;
        self
    }

    /// The transport of the master integrals of the default two-loop source
    /// ([`QcdTransport`]): RustFlow's single-pass kernel (the default; about half a second
    /// for a two-loop transport in the bulk of the grid) or its general route (minutes per
    /// transport; for validation).
    pub fn qcd_transport(mut self, transport: QcdTransport) -> Self {
        self.qcd_transport = transport;
        self
    }

    /// The budget of every master transport of the default two-loop source
    /// ([`TransportBudget`]: Taylor charts, deterministic, and a wall-clock cap; default
    /// that of the transport, [`QcdTransport::default_budget`]: for the kernel
    /// [`crate::masters::engine::DEFAULT_TRANSPORT_CHARTS`] charts per two-loop transport and
    /// [`crate::masters::engine::DEFAULT_TRANSPORT_SECONDS`] s). A transport that uses it
    /// up fails for its point with [`Error::Budget`]; the other points are served.
    pub fn qcd_transport_budget(mut self, budget: TransportBudget) -> Self {
        self.qcd_budget = Some(budget);
        self
    }

    /// The budget that [`Self::build`] gives the transports: the one set, else the
    /// transport's default.
    pub fn qcd_transport_budget_or_default(&self) -> TransportBudget {
        self.qcd_budget.unwrap_or_else(|| self.qcd_transport.default_budget())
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

    /// The relative precision requested on every evaluated quantity (DOCUMENTATION.md,
    /// "Precision target and error estimates"). It sets the tolerance of HEFT, the one-loop
    /// and the electroweak amplitudes and the flags of every term. The two-loop QCD form
    /// factors do not depend on it: their coefficients are evaluated to a fixed relative
    /// `1e-11` ([`crate::qcd::grid_provider::DEFAULT_TARGET`]) and their master integrals
    /// carry the errors of the grid and the transports, all propagated into the estimates.
    /// A two-loop term whose estimate exceeds the target is flagged as missed, not
    /// re-requested.
    pub fn precision_target(mut self, target: f64) -> Self {
        self.precision_target = target;
        self
    }

    /// The number of threads (module documentation). On a platform without threads (the
    /// WebAssembly build, [`crate::platform::THREADS`]) a request for more than one is taken
    /// as one, with a warning ([`Calculator::warnings`]).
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

    /// Options of the electroweak engine (its thread count is set by the calculator).
    /// They replace what [`CalculatorBuilder::work_budget`] and
    /// [`CalculatorBuilder::grow_bank`] set before.
    pub fn engine_options(mut self, options: EngineOptions) -> Self {
        self.engine_options = options;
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
    /// 688. Must be at least 1 ([`CalculatorBuilder::build`] fails otherwise); a budget
    /// below 46 units serves only points stored in the bank, since a transport starts
    /// only when the remaining work pays for one chart at the price of RustFlow's MPFR
    /// fallback ([`EngineOptions::work_budget`]).
    pub fn work_budget(mut self, units: u64) -> Self {
        self.engine_options.work_budget = units;
        self
    }

    /// Grow the grid during the run (off by default; [`crate::grids`]): both engines keep
    /// their useful transported results, so that later points start nearer, and the
    /// calculator writes them into the grid's grown layer (`<grid>/grown`, or
    /// [`Self::grown_dir`]) at the end of every evaluation (also an interrupted one) and on
    /// [`Calculator::save_grid`]. The electroweak engine stores its verified results under
    /// the [`WriteBack`] rule (accuracy, separation, limits); the QCD engine stores two-loop
    /// vectors whose transport was long and whose accuracy meets the grid's standard
    /// ([`crate::masters::grow`]). Several processes may grow the same grid at once.
    pub fn grow_grid(mut self, grow: bool) -> Self {
        self.grow_grid = grow;
        self.engine_options.write_back = grow.then(WriteBack::default);
        self
    }

    /// The same as [`Self::grow_grid`] (the earlier name, when only the electroweak bank
    /// grew); [`Calculator::save_grown`] and [`Calculator::append_grown`] still write the
    /// electroweak records to files of your choice.
    pub fn grow_bank(self, grow: bool) -> Self {
        self.grow_grid(grow)
    }

    /// The rule by which the QCD engine keeps transported vectors when the grid grows
    /// ([`crate::masters::grow::GrowthRule`]; default: transports of at least
    /// [`crate::masters::grow::DEFAULT_MIN_CHARTS`] Taylor charts, at most 10,000 records).
    pub fn growth_rule(mut self, rule: crate::masters::grow::GrowthRule) -> Self {
        self.growth_rule = rule;
        self
    }

    /// The grown layer that growth writes to, and that is read in addition to the grid's
    /// own (`<grid>/grown`): for example one directory per Monte Carlo campaign, or a
    /// writable directory next to a grid installed read-only.
    pub fn grown_dir(mut self, directory: impl Into<PathBuf>) -> Self {
        self.grown_dir = Some(directory.into());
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
        let qcd = self.qcd;
        qcd.validate()?;
        let parameters = match self.parameters {
            Some(parameters) => parameters,
            None => Parameters::new(self.inputs)?,
        };
        let licensed = crate::symbolic_guard::is_licensed();
        // a platform without threads serves every request on one, with a warning
        let threads = crate::platform::threads(self.threads);
        let pool = if threads > 1 {
            Some(Arc::new(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .thread_name(|index| format!("pp_hj-calculator-{index}"))
                    .build()
                    .map_err(|error| {
                        Error::Unsupported(format!(
                            "cannot start a pool of {threads} threads: {error}"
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
        if threads != self.threads {
            let warning = one_thread_warning(self.threads);
            // on standard error once per process: a notebook builds many calculators
            static PRINTED: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
            if !PRINTED.swap(true, Ordering::Relaxed) {
                eprintln!("pp_hj: {warning}");
            }
            warnings.push(warning);
        }
        if threads > 1 && !licensed {
            let warning = format!(
                "Symbolica is not licensed: evaluations with electroweak amplitudes run on \
                 one thread instead of {threads} (HEFT and top-loop evaluations use all of them); \
                 request a licence at {SYMBOLICA_WEBSITE} and set SYMBOLICA_LICENSE"
            );
            eprintln!("pp_hj: {warning}");
            warnings.push(warning);
        }
        let mut engine_options = self.engine_options;
        engine_options.threads = if licensed { threads } else { 1 };
        if let Some(missing) = self.qcd_banks.iter().find(|path| !path.exists()) {
            return Err(Error::InvalidInput(format!(
                "the QCD bank {} does not exist",
                missing.display()
            )));
        }
        let qcd_budget = self.qcd_budget.unwrap_or_else(|| self.qcd_transport.default_budget());
        qcd_budget.validate()?;
        if self.grow_grid && crate::platform::WEBASSEMBLY {
            return Err(Error::Unsupported(
                "the grid cannot grow in the WebAssembly build of pp_hj (grow_grid): growth writes a grown layer \
                 under file locks, which this platform does not have. Results are the same without it; a native \
                 installation of pp_hj can grow and pack a grid"
                    .into(),
            ));
        }
        // the grown layer written by growth: the one given, else the grid's
        let growth_layer = match (&self.grown_dir, self.grow_grid) {
            (Some(directory), true) => Some(directory.clone()),
            (None, true) => Some(crate::grids::grown_layer(&crate::grids::default_dir()?)),
            (_, false) => None,
        };
        if let Some(layer) = &growth_layer {
            // growth needs file locks: say so now, not after the evaluations
            drop(crate::grids::grown::lock(layer, true)?);
        }
        let grid = if self.two_loop.is_none() {
            let mut options = GridProviderOptions::with_transport(self.qcd_transport);
            let (directories, files): (Vec<PathBuf>, Vec<PathBuf>) =
                self.qcd_banks.iter().cloned().partition(|path| path.is_dir());
            options.engine.files = files;
            options.engine.directories = directories.into_iter().chain(options.engine.directories).collect();
            options.engine.region = self.qcd_region;
            options.engine.budget = qcd_budget;
            // the grid's grown layer with the default banks; without them, only an explicit one
            options.engine.grown = if self.default_banks {
                crate::masters::banks::default_grown_layers()
            } else {
                Vec::new()
            };
            if let Some(directory) = &self.grown_dir
                && !options.engine.grown.contains(directory)
            {
                options.engine.grown.push(directory.clone());
            }
            if let Some(layer) = &growth_layer {
                if !options.engine.grown.contains(layer) {
                    options.engine.grown.push(layer.clone());
                }
                options.engine.growth = Some(crate::masters::grow::GrowthOptions {
                    layer: layer.clone(),
                    rule: self.growth_rule,
                });
            }
            // the calculator's threads bound the transports too (one thread: one after
            // the other)
            options.threads = Some(threads);
            Some(Arc::new(GridProvider::new(options)))
        } else {
            None
        };
        let two_loop: Arc<dyn QcdFormFactorProvider> = match (&self.two_loop, &grid) {
            (Some(provider), _) => provider.clone(),
            (None, Some(grid)) => grid.clone(),
            (None, None) => unreachable!("a default source when none is given"),
        };
        Ok(Calculator {
            parameters,
            qcd,
            two_loop,
            grid,
            official: std::sync::OnceLock::new(),
            base,
            pool,
            threads,
            licensed,
            momentum_tolerance: self.momentum_tolerance,
            bank_paths: self.bank_paths,
            default_banks: self.default_banks,
            engine_options,
            grown_dir: self.grown_dir,
            growth_layer,
            ew_saved: Mutex::new(HashSet::new()),
            bank: Mutex::new(None),
            ew: Mutex::new(None),
            warnings: Mutex::new(warnings),
            shortfalls: AtomicUsize::new(0),
        })
    }
}

/// The bank of a calculator and the digests of the records it was loaded with.
struct BankState {
    bank: Arc<PointBank>,
    sources: Mutex<Vec<LoadReport>>,
    skipped: Mutex<Vec<SkippedFile>>,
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
    qcd: QcdOptions,
    two_loop: Arc<dyn QcdFormFactorProvider>,
    grid: Option<Arc<GridProvider>>,
    /// The default two-loop source without the grown layers ([`GridProvider::official_view`]),
    /// made when first needed.
    official: std::sync::OnceLock<Arc<GridProvider>>,
    base: MatrixElement,
    pool: Option<Arc<rayon::ThreadPool>>,
    threads: usize,
    licensed: bool,
    momentum_tolerance: f64,
    bank_paths: Vec<PathBuf>,
    default_banks: bool,
    engine_options: EngineOptions,
    /// A grown layer given explicitly ([`CalculatorBuilder::grown_dir`]), read in addition.
    grown_dir: Option<PathBuf>,
    /// The grown layer that growth writes to (`None`: no growth).
    growth_layer: Option<PathBuf>,
    /// The digests of the grown electroweak records written so far.
    ew_saved: Mutex<HashSet<[u8; 16]>>,
    bank: Mutex<Option<Arc<BankState>>>,
    ew: Mutex<Option<Arc<EwState>>>,
    warnings: Mutex<Vec<String>>,
    /// Shortfalls of plain evaluations so far ([`Calculator::record_shortfall`]).
    shortfalls: AtomicUsize,
}

impl std::fmt::Debug for Calculator {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Calculator")
            .field("parameters", &self.parameters.inputs())
            .field("precision_target", &self.precision_target())
            .field("threads", &self.threads)
            .field("licensed", &self.licensed)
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

    /// Whether a term needs the QCD evaluator (a two-loop QCD piece, or a QCD output mode
    /// other than the plugin's `eps^0`), which [`crate::matrix_element::MatrixElement`]
    /// does not provide.
    fn needs_qcd_evaluator(&self, options: &QcdOptions) -> bool {
        let contributions: Vec<Contribution> = self.terms.iter().flat_map(Term::contributions).collect();
        !crate::qcd::generic_evaluator_suffices(Subprocess::GgHg, contributions, options)
    }

    fn needs_ew(&self) -> bool {
        self.terms.iter().any(|term| {
            term.contributions()
                .iter()
                .any(|c| matches!(c, Contribution::EwW | Contribution::EwZ))
        })
    }

    /// The error for the W and Z amplitudes in a request that goes to the QCD evaluator
    /// because of two-loop QCD pieces: their interference with a two-loop QCD piece is not
    /// available (in any subprocess), and in `g g > H g` W or Z terms and two-loop QCD terms
    /// are evaluated in separate calls. `None` when neither applies.
    fn ew_with_two_loop_qcd(&self, subprocess: Subprocess) -> Option<Error> {
        let ew = |term: &Term| {
            term.contributions()
                .iter()
                .any(|c| matches!(c, Contribution::EwW | Contribution::EwZ))
        };
        let two_loop = |term: &Term| term.contributions().iter().any(|c| c.is_qcd_two_loop());
        if let Some(term) = self.terms.iter().find(|term| ew(term) && two_loop(term)) {
            return Some(Error::Unsupported(format!(
                "{}: the interference of the W and Z amplitudes with the two-loop QCD pieces is \
                 not available (neither old plugin computed it, and this release does not \
                 include it)",
                terms::term_name(term)
            )));
        }
        let names = |select: &dyn Fn(&Term) -> bool| -> Vec<String> {
            self.terms.iter().filter(|term| select(term)).map(terms::term_name).collect()
        };
        let (ew_terms, two_loop_terms) = (names(&ew), names(&two_loop));
        (subprocess == Subprocess::GgHg && !ew_terms.is_empty() && !two_loop_terms.is_empty()).then(|| {
            Error::Unsupported(format!(
                "the W and Z terms ({}) and the two-loop QCD terms ({}) cannot share a call: \
                 the former are evaluated at eps^0 by the generic g g > H g evaluator, the latter \
                 by the QCD evaluator; evaluate them in separate calls",
                ew_terms.join(", "),
                two_loop_terms.join(", ")
            ))
        })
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

    /// The precision target.
    pub fn precision_target(&self) -> f64 {
        self.base.precision_target()
    }

    /// Change the precision target ([`CalculatorBuilder::precision_target`]: the two-loop
    /// QCD form factors keep their fixed target, and are flagged against the new one).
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

    /// The number of threads of the calculator: the number requested, or 1 on a platform
    /// without threads ([`crate::platform::THREADS`]).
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

    /// The electroweak engine options in use (with the thread count resolved).
    pub fn engine_options(&self) -> &EngineOptions {
        &self.engine_options
    }

    /// Warnings recorded so far (licence, electroweak engine, a bottom-mass QCD piece at
    /// `nf = 5`, plain evaluations whose points missed the precision target: their
    /// [`Shortfall`]s, at most [`MAX_SHORTFALL_WARNINGS`]).
    pub fn warnings(&self) -> Vec<String> {
        self.warnings.lock().expect("warnings").clone()
    }

    /// Record the [`Shortfall`] of a plain evaluation in [`Self::warnings`] (the first
    /// [`MAX_SHORTFALL_WARNINGS`] of them, then one note that later ones are not kept); with
    /// `print`, the first of the calculator is also printed to standard error. The plain
    /// evaluations call it with `print`; a host that reports shortfalls its own way (the
    /// Python module warns) calls it without.
    pub fn record_shortfall(&self, shortfall: &Shortfall, print: bool) {
        let count = self.shortfalls.fetch_add(1, Ordering::Relaxed);
        let text = match count {
            0..MAX_SHORTFALL_WARNINGS => shortfall.to_string(),
            MAX_SHORTFALL_WARNINGS => format!(
                "more than {MAX_SHORTFALL_WARNINGS} plain evaluations missed the precision target; the later ones are \
                 not recorded"
            ),
            _ => return,
        };
        if print && count == 0 {
            eprintln!("pp_hj: warning: {text} (later ones are recorded in the calculator's warnings)");
        }
        self.warnings.lock().expect("warnings").push(text);
    }

    /// Whether an evaluation of `quantities` for `subprocess` at `points` points is quick
    /// ([`is_quick`]) with this calculator's QCD output mode.
    pub fn is_quick_evaluation(&self, subprocess: Subprocess, quantities: &[NamedTerm], points: usize) -> bool {
        is_quick(
            subprocess,
            quantities.iter().flat_map(NamedTerm::contributions),
            self.qcd.one_loop_at_eps0(),
            points,
        )
    }

    /// `sqrt(s) = ... GeV, z = ...` of the point `index` of a batch (for messages).
    fn point_text(&self, points: &Points, index: usize) -> String {
        match self.kinematics(points) {
            Ok(batch) if index < batch.s.len() => {
                let (s, t) = (batch.s[index], batch.t[index]);
                let z = -t / (s - self.parameters.mh() * self.parameters.mh());
                format!("sqrt(s) = {:.6} GeV, z = {z:.6}", s.sqrt())
            }
            _ => format!("point {index}"),
        }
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
        let (bank, sources, skipped) = if self.default_banks {
            let defaults = default_banks(&self.bank_paths)?;
            (defaults.bank, defaults.sources, defaults.skipped)
        } else {
            if self.bank_paths.is_empty() {
                return Err(Error::InvalidInput(
                    "the default banks are disabled and no bank path was given".into(),
                ));
            }
            let bank = PointBank::new();
            let mut sources = Vec::new();
            let mut skipped = Vec::new();
            for path in &self.bank_paths {
                if path.is_dir() {
                    let (reports, other) = bank.load_dir_noting(path)?;
                    sources.extend(reports);
                    skipped.extend(other);
                } else {
                    sources.push(bank.load(path)?);
                }
            }
            (bank, sources, skipped)
        };
        let mut sources = sources;
        let mut skipped = skipped;
        if let Some(directory) = &self.grown_dir
            && directory.is_dir()
            && crate::grids::active_dir().map(|grid| crate::grids::grown_layer(&grid)).as_ref() != Some(directory)
        {
            let (reports, other) = bank.load_dir_noting(directory)?;
            sources.extend(reports);
            skipped.extend(other);
        }
        self.note_skipped(&skipped);
        let state = Arc::new(BankState {
            bank: Arc::new(bank),
            sources: Mutex::new(sources),
            skipped: Mutex::new(skipped),
            known: Mutex::new([HashSet::new(), HashSet::new()]),
        });
        state.remember();
        *slot = Some(state.clone());
        Ok(state)
    }

    fn ew_state(&self) -> Result<Arc<EwState>> {
        if let Some(state) = self.ew.lock().expect("electroweak state").as_ref() {
            return Ok(state.clone());
        }
        // Announced before the lock is taken, and ended after it is released: the
        // announcement of a set-up stage and its end run a monitor's poll (a display), which
        // must not run under this lock. The engine belongs to this calculator; the compiled
        // projection, the long part of the first construction, to the process (and to the
        // evaluator cache), and the announcement says which of the two is built.
        let projection = if crate::ew::projection::Projection::shared_is_built() {
            crate::setup::ProjectionAt::Built
        } else if crate::ew::projection::Projection::in_cache() {
            crate::setup::ProjectionAt::Cached
        } else {
            crate::setup::ProjectionAt::Missing
        };
        let mut stage = crate::progress::begin_setup(crate::setup::electroweak_engine(projection));
        let built = stage.check().and_then(|()| self.build_ew_state());
        // The record says what was done with the projection, and only the construction that
        // made the projection of the process says that it read or compiled it: a file of
        // the cache that failed its checks was compiled again (and one that another process
        // stored meanwhile was read); and between the announcement and the construction
        // another calculator may have made the projection, in a display that the
        // announcement called or on another thread. This engine then only used it.
        if projection != crate::setup::ProjectionAt::Built
            && let Ok((_, true, had_projection)) = built
        {
            let made_here = !had_projection
                && crate::ew::projection::Projection::shared_is_built()
                && PROJECTION_RECORDED
                    .compare_exchange(false, true, Ordering::SeqCst, Ordering::SeqCst)
                    .is_ok();
            let was = match crate::ew::projection::Projection::shared() {
                Ok(shared) if made_here => match shared.origin() {
                    crate::ew::projection::EvaluatorOrigin::Loaded(_) => crate::setup::ProjectionAt::Cached,
                    crate::ew::projection::EvaluatorOrigin::Built { .. } => crate::setup::ProjectionAt::Missing,
                },
                _ if crate::ew::projection::Projection::shared_is_built() => crate::setup::ProjectionAt::Built,
                _ => projection,
            };
            if was != projection {
                stage.turned_out(crate::setup::electroweak_engine(was));
            }
        }
        stage.end(matches!(built, Ok((_, true, _))));
        built.map(|(state, _, _)| state)
    }

    /// The electroweak state, built unless another call built it meanwhile (`true`: built
    /// here), and whether the process had its projection when this construction began.
    fn build_ew_state(&self) -> Result<(Arc<EwState>, bool, bool)> {
        let mut slot = self.ew.lock().expect("electroweak state");
        if let Some(state) = slot.as_ref() {
            return Ok((state.clone(), false, true));
        }
        let had_projection = crate::ew::projection::Projection::shared_is_built();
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
        Ok((state, true, had_projection))
    }

    fn matrix_element_for(&self, needs_ew: bool) -> Result<MatrixElement> {
        if needs_ew {
            self.ew_matrix_element()
        } else {
            Ok(self.base.clone())
        }
    }

    /// A batch of invariants with `u = MH^2 - s - t`, completed from the exact squared
    /// Higgs mass of the parameters and the binary64 `s`, `t` with compensated arithmetic
    /// ([`crate::kinematics::closing_invariant`]): `u` is exact up to its own rounding to
    /// binary64, also in the collinear limit `u -> 0`, where `MH^2 - s` loses every digit
    /// of `u` to the rounding of `s`. That remaining rounding (half a unit in the last
    /// place of `u`) is propagated to the error estimates
    /// ([`crate::kinematics::reconstruction_uncertainty`]). Near the collinear limits, `u`
    /// from the momenta ([`Self::invariants_with_u`], [`Self::momenta`]) stays preferable
    /// when `s` and `t` are themselves rounded.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] when the lengths differ.
    pub fn invariants(&self, s: Vec<f64>, t: Vec<f64>) -> Result<Points> {
        if s.len() != t.len() {
            return Err(Error::InvalidInput(format!(
                "s and t must have the same length, got {} and {}",
                s.len(),
                t.len()
            )));
        }
        let (high, low, low_error) = self.parameters.mh2_parts();
        let u = s
            .iter()
            .zip(&t)
            .map(|(&s, &t)| crate::kinematics::closing_invariant(high, low, low_error, s, t).0)
            .collect();
        Ok(Points::Invariants(KinematicsBatch::from_s_t_u(
            s,
            t,
            u,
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

    /// Per point, the relative uncertainty of a `u` that was reconstructed from `s` and `t`
    /// ([`crate::kinematics::reconstruction_uncertainty`], as by [`Self::invariants`]), for
    /// invariant input; `None` for momenta or when no `u` is a reconstruction.
    fn reconstructed(&self, points: &Points, batch: &KinematicsBatch<f64>) -> Option<Vec<f64>> {
        match points {
            Points::Invariants(_) => batch.reconstruction_uncertainties(self.parameters.mh2_parts()),
            Points::Momenta(_) => None,
        }
    }

    /// Evaluate quantities over a batch to the precision target: one vector per quantity.
    /// Values that miss the target are returned, and the call records one [`Shortfall`]
    /// ([`Self::warnings`]; [`Self::evaluate_detailed`] flags them point by point); a value
    /// without a significant digit (an estimated relative error of 1 or more) raises
    /// [`Error::Accuracy`].
    ///
    /// The quantities are those of `g g > H g`. When they contain a two-loop QCD piece, or
    /// when the QCD output mode is not the plugin's `eps^0` ([`QcdOptions::output`]), the
    /// whole request goes to the QCD evaluator, as [`Self::evaluate_subprocess`] with
    /// [`Subprocess::GgHg`] (and the CLI and Python) does: the output mode then applies to
    /// every quantity, and quantities that have no such order are refused. In particular
    /// electroweak quantities (`|EW|^2`, `2Re(EW top*)`, ...), which exist at `eps^0`
    /// only, fail with `--qcd-output laurent:1` or `orders:1,0` with [`Error::Unsupported`]
    /// instead of returning their `eps^0` values as before the QCD pieces existed; ask for
    /// them with the default output (or `laurent:0`, or `remainder`, whose one-loop orders
    /// are `eps^0`). For the same reason electroweak quantities and quantities with
    /// two-loop QCD pieces cannot share one call: evaluate them in separate calls. Their
    /// interference (`2Re(W ytqcd*)`, `|EW+ytqcd|^2`) is not available: neither old plugin
    /// computed it.
    ///
    /// # Errors
    /// Invalid input (named point), a missing provider, or a provider failure at a point
    /// (named point and contribution); [`Error::Unsupported`] for quantities without the
    /// order the QCD output mode asks for, and for electroweak quantities with two-loop QCD
    /// ones (above); [`Error::Accuracy`] for a value without a significant digit.
    pub fn evaluate(
        &self,
        quantities: &[NamedTerm],
        points: &Points,
        alpha_s: AlphaS<'_>,
        helicity: HelicitySelection,
    ) -> Result<Vec<Vec<f64>>> {
        let (values, shortfall) = self.evaluate_with_shortfall(quantities, points, alpha_s, helicity)?;
        if let Some(shortfall) = &shortfall {
            self.record_shortfall(shortfall, true);
        }
        Ok(values)
    }

    /// [`Self::evaluate`] that returns the [`Shortfall`] of the points that missed the
    /// precision target instead of recording it.
    ///
    /// # Errors
    /// As [`Self::evaluate`].
    pub fn evaluate_with_shortfall(
        &self,
        quantities: &[NamedTerm],
        points: &Points,
        alpha_s: AlphaS<'_>,
        helicity: HelicitySelection,
    ) -> Result<(Vec<Vec<f64>>, Option<Shortfall>)> {
        let _grid = self.grid_on_return();
        crate::progress::check()?;
        let plan = Plan::new(quantities)?;
        if plan.needs_qcd_evaluator(&self.qcd) {
            // two-loop QCD pieces (or QCD output modes): the QCD evaluator of g g > H g
            return self.evaluate_subprocess_with_shortfall(
                Subprocess::GgHg,
                quantities,
                points,
                alpha_s,
                RenormalisationScale::Reference,
                helicity,
            );
        }
        let engine = self.matrix_element_for(plan.needs_ew())?;
        // the plain values are those of the detailed evaluation (the engine computes it
        // either way), checked for their accuracy
        let detailed = self.detailed(&engine, &plan.terms, points, alpha_s, helicity)?;
        crate::progress::check()?;
        if detailed.failures.iter().any(Option::is_some) {
            let failure = detailed.failures.into_iter().flatten().next().expect("a failure was found");
            return Err(failure.error);
        }
        aggregate(quantities, &plan, detailed).into_plain(|index| self.point_text(points, index))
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
        let _grid = self.grid_on_return();
        crate::progress::check()?;
        let plan = Plan::new(quantities)?;
        if plan.needs_qcd_evaluator(&self.qcd) {
            return self.evaluate_subprocess_detailed(
                Subprocess::GgHg,
                quantities,
                points,
                alpha_s,
                RenormalisationScale::Reference,
                helicity,
            );
        }
        let engine = self.matrix_element_for(plan.needs_ew())?;
        let detailed = self.detailed(&engine, &plan.terms, points, alpha_s, helicity)?;
        crate::progress::check()?;
        Ok(aggregate(quantities, &plan, detailed))
    }

    /// The options of the QCD pieces.
    pub fn qcd_options(&self) -> &QcdOptions {
        &self.qcd
    }

    /// The default two-loop source ([`GridProvider`]: its engine, reports and statistics),
    /// unless another one was given ([`CalculatorBuilder::qcd_two_loop`]).
    pub fn qcd_grid(&self) -> Option<&Arc<GridProvider>> {
        self.grid.as_ref()
    }

    /// The evaluator of the QCD pieces with this calculator's parameters, QCD options and
    /// two-loop source ([`crate::qcd::evaluator`]), at the amplitude tolerance
    /// `0.25 x` the precision target. Its results come from the grown layer as they are: the
    /// guarantee of growth ([`crate::masters::grow`], the official banks redoing what misses
    /// the target) is the calculator's, in its evaluation methods.
    ///
    /// # Errors
    /// Invalid QCD options.
    pub fn qcd_evaluator(&self) -> Result<QcdEvaluator> {
        QcdEvaluator::new(self.parameters.clone(), self.qcd)?
            .with_two_loop(self.two_loop.clone())
            .with_tolerance(0.25 * self.precision_target())
    }

    /// [`QcdOptions::bottom_counted_twice`], without the bottom-mass pieces when the bottom
    /// quark is massless (`MB = 0`: no bottom loop, no bottom counted twice).
    fn flavour_warning(&self, contributions: impl IntoIterator<Item = Contribution>) -> Option<String> {
        let massless_bottom = self.parameters.mb() == 0.0;
        self.qcd.bottom_counted_twice(
            contributions
                .into_iter()
                .filter(|c| !(massless_bottom && c.has_massive_bottom())),
        )
    }

    /// A warning (printed once, [`Self::warnings`]) for every bank file that was skipped
    /// because it is a point bank of another schema version.
    fn note_skipped(&self, skipped: &[SkippedFile]) {
        for file in skipped {
            self.warn_once(Some(format!("{} skipped: {}", file.path.display(), file.reason)));
        }
    }

    /// Record a warning once (and print it to standard error the first time).
    fn warn_once(&self, warning: Option<String>) {
        if let Some(warning) = warning {
            let mut warnings = self.warnings.lock().expect("warnings");
            if !warnings.contains(&warning) {
                eprintln!("pp_hj: warning: {warning}");
                warnings.push(warning);
            }
        }
    }

    /// [`Self::evaluate`] for any partonic subprocess ([`Subprocess`]; the points use
    /// pp_hj's convention `s = (p1+p2)^2`, `t = (p1-p4)^2` in MadGraph order for every
    /// subprocess) at the renormalisation scale `mu_r` of the QCD pieces
    /// ([`RenormalisationScale::Reference`] is [`QcdOptions::mu_r`], default `MH`).
    /// `g g > H g` terms of HEFT, the one-loop and the electroweak pieces at `eps^0` are
    /// evaluated with precision control by the generic evaluator (they do not depend on
    /// the scale); every other request (quark subprocesses, other output modes of
    /// [`QcdOptions`], two-loop pieces) by [`QcdEvaluator`], which evaluates the one-loop
    /// amplitudes to `0.25 x` the precision target (escalating the arithmetic) and flags
    /// what misses it. A helicity configuration `(l1, l2, l4)` gives the helicities of the
    /// partons `p1`, `p2`, `p4` for every subprocess.
    ///
    /// Terms with a bottom-mass piece at `nf = 5` and `MB > 0` record a warning
    /// ([`QcdOptions::bottom_counted_twice`], [`Self::warnings`]). Values that miss the
    /// precision target are returned and recorded as one [`Shortfall`], as in
    /// [`Self::evaluate`].
    ///
    /// # Errors
    /// As [`Self::evaluate`] (a failure at a point is raised with its kind; a value without a
    /// significant digit raises [`Error::Accuracy`]); [`Error::Unsupported`] for orders a
    /// piece does not have (e.g. `eps^1` of a two-loop piece, or the electroweak pieces
    /// beyond `eps^0`), for an interference of W or Z with a two-loop QCD piece (neither
    /// plugin had it), and for W or Z terms requested together with two-loop QCD terms
    /// (evaluate them in separate calls).
    pub fn evaluate_subprocess(
        &self,
        subprocess: Subprocess,
        quantities: &[NamedTerm],
        points: &Points,
        alpha_s: AlphaS<'_>,
        mu_r: RenormalisationScale<'_>,
        helicity: HelicitySelection,
    ) -> Result<Vec<Vec<f64>>> {
        let (values, shortfall) =
            self.evaluate_subprocess_with_shortfall(subprocess, quantities, points, alpha_s, mu_r, helicity)?;
        if let Some(shortfall) = &shortfall {
            self.record_shortfall(shortfall, true);
        }
        Ok(values)
    }

    /// [`Self::evaluate_subprocess`] that returns the [`Shortfall`] of the points that missed
    /// the precision target instead of recording it.
    ///
    /// # Errors
    /// As [`Self::evaluate_subprocess`].
    pub fn evaluate_subprocess_with_shortfall(
        &self,
        subprocess: Subprocess,
        quantities: &[NamedTerm],
        points: &Points,
        alpha_s: AlphaS<'_>,
        mu_r: RenormalisationScale<'_>,
        helicity: HelicitySelection,
    ) -> Result<(Vec<Vec<f64>>, Option<Shortfall>)> {
        let _grid = self.grid_on_return();
        crate::progress::check()?;
        let plan = Plan::new(quantities)?;
        let contributions: Vec<Contribution> =
            plan.terms.iter().flat_map(Term::contributions).collect();
        self.warn_once(self.flavour_warning(contributions.iter().copied()));
        if crate::qcd::generic_evaluator_suffices(subprocess, contributions, &self.qcd) {
            mu_r.check(points.len())?;
            return self.evaluate_with_shortfall(quantities, points, alpha_s, helicity);
        }
        if let Some(error) = plan.ew_with_two_loop_qcd(subprocess) {
            return Err(error);
        }
        let result = self.qcd_evaluate(subprocess, &plan, points, alpha_s, mu_r, helicity)?;
        crate::progress::check()?;
        if let Some((failure, kind)) = result
            .failures
            .iter()
            .zip(&result.failure_kinds)
            .find_map(|(failure, kind)| failure.as_ref().zip(*kind))
        {
            return Err(kind.with_message(failure.clone()));
        }
        self.qcd_aggregate(quantities, &plan, &result)
            .into_plain(|index| self.point_text(points, index))
    }

    fn qcd_evaluate(
        &self,
        subprocess: Subprocess,
        plan: &Plan,
        points: &Points,
        alpha_s: AlphaS<'_>,
        mu_r: RenormalisationScale<'_>,
        helicity: HelicitySelection,
    ) -> Result<crate::qcd::QcdEvaluation> {
        let batch = self.kinematics(points)?;
        let mut result = self
            .qcd_evaluator()?
            .evaluate(subprocess, &plan.terms, &batch, alpha_s, mu_r, helicity)?;
        self.official_fallback(subprocess, plan, &batch, alpha_s, mu_r, helicity, &mut result)?;
        Ok(result)
    }

    /// The guarantee of growth ([`crate::masters::grow`]): when the default two-loop source
    /// reads grown records, every point of `result` that misses the precision target in a
    /// term (or fails) is evaluated again from the official banks only
    /// ([`GridProvider::official_view`]); a point that failed takes the official result, and
    /// every term that misses the target takes the official value when that meets the target
    /// or has the smaller relative error ([`merge_official`]). So grown records never turn a
    /// term that the official grid serves within the target into a miss, and a value that
    /// they serve is kept only when it meets the target. Without grown records nothing
    /// happens.
    #[allow(clippy::too_many_arguments)]
    fn official_fallback(
        &self,
        subprocess: Subprocess,
        plan: &Plan,
        batch: &KinematicsBatch<f64>,
        alpha_s: AlphaS<'_>,
        mu_r: RenormalisationScale<'_>,
        helicity: HelicitySelection,
        result: &mut crate::qcd::QcdEvaluation,
    ) -> Result<()> {
        let Some(official) = self.official_source() else { return Ok(()) };
        let target = self.precision_target();
        let missed: Vec<usize> = (0..result.failures.len())
            .filter(|&i| result.failures[i].is_some() || (0..result.values.len()).any(|q| misses(term_error(result, q, i), target)))
            .collect();
        if missed.is_empty() {
            return Ok(());
        }
        let sub = batch.select(&missed);
        let alpha_values: Vec<f64>;
        let alpha_s = match alpha_s {
            AlphaS::PerPoint(values) => {
                alpha_values = missed.iter().map(|&i| values[i]).collect();
                AlphaS::PerPoint(&alpha_values)
            }
            other => other,
        };
        let mu_values: Vec<f64>;
        let mu_r = match mu_r {
            RenormalisationScale::PerPoint(values) => {
                mu_values = missed.iter().map(|&i| values[i]).collect();
                RenormalisationScale::PerPoint(&mu_values)
            }
            other => other,
        };
        let redo = match self
            .official_evaluator(official)
            .and_then(|evaluator| evaluator.evaluate(subprocess, &plan.terms, &sub, alpha_s, mu_r, helicity))
        {
            Ok(redo) => redo,
            Err(error) if crate::progress::is_cancellation(&error) => return Err(error),
            // the official banks alone cannot serve the batch: keep what was served
            Err(_) => return Ok(()),
        };
        merge_official(result, &redo, &missed, target);
        Ok(())
    }

    /// The official view of the default two-loop source when it reads grown records (the
    /// guarantee of growth applies), else `None`.
    fn official_source(&self) -> Option<Arc<GridProvider>> {
        let grid = self.grid.as_ref()?;
        if !std::ptr::addr_eq(Arc::as_ptr(&self.two_loop), Arc::as_ptr(grid)) || !grid.engine().has_grown() {
            return None;
        }
        Some(self.official.get_or_init(|| Arc::new(grid.official_view())).clone())
    }

    /// [`Self::qcd_evaluator`] with the official view as the two-loop source.
    fn official_evaluator(&self, official: Arc<GridProvider>) -> Result<QcdEvaluator> {
        QcdEvaluator::new(self.parameters.clone(), self.qcd)?
            .with_two_loop(official)
            .with_tolerance(0.25 * self.precision_target())
    }

    /// The guarantee of growth for the per-point results of the form factors, the finite
    /// remainders and the pole checks: when the default two-loop source reads grown records,
    /// the points that failed or that `misses` are evaluated again from the official banks
    /// only (`redo` on those points); a point that failed takes the official result, the
    /// others go through `merge` (the served result, the official one), which keeps per
    /// coefficient the official value where the served one misses the target and the
    /// official one meets it or is more accurate. A failure of the official banks keeps what
    /// was served.
    fn official_redo<T>(
        &self,
        batch: &KinematicsBatch<f64>,
        results: &mut [Result<T>],
        misses: impl Fn(&T) -> bool,
        redo: impl FnOnce(&QcdEvaluator, &KinematicsBatch<f64>) -> Result<Vec<Result<T>>>,
        merge: impl Fn(&mut T, T),
    ) -> Result<()> {
        let Some(official) = self.official_source() else { return Ok(()) };
        let missed: Vec<usize> =
            (0..results.len()).filter(|&i| results[i].as_ref().map_or(true, &misses)).collect();
        if missed.is_empty() {
            return Ok(());
        }
        let again = match self.official_evaluator(official).and_then(|evaluator| redo(&evaluator, &batch.select(&missed))) {
            Ok(again) => again,
            Err(error) if crate::progress::is_cancellation(&error) => return Err(error),
            Err(_) => return Ok(()),
        };
        for (&i, official) in missed.iter().zip(again) {
            let Ok(official) = official else { continue };
            match &mut results[i] {
                Ok(served) => merge(served, official),
                failed => *failed = Ok(official),
            }
        }
        Ok(())
    }

    /// [`Self::official_redo`] for form factors and finite remainders, coefficient by
    /// coefficient ([`amplitude_errors`]).
    fn official_amplitudes(
        &self,
        batch: &KinematicsBatch<f64>,
        results: &mut [Result<crate::qcd::evaluator::Amplitude>],
        redo: impl FnOnce(&QcdEvaluator, &KinematicsBatch<f64>) -> Result<Vec<Result<crate::qcd::evaluator::Amplitude>>>,
    ) -> Result<()> {
        let target = self.precision_target();
        self.official_redo(
            batch,
            results,
            |served| amplitude_errors(served).iter().any(|&e| misses(e, target)),
            redo,
            |served, official| merge_amplitude(served, &official, target),
        )
    }

    /// [`Self::evaluate_subprocess`] with error estimates and per-point failures
    /// ([`Evaluation`]).
    ///
    /// # Errors
    /// As [`Self::evaluate_subprocess`], except that failures at single points are
    /// reported in [`Evaluation::failures`].
    pub fn evaluate_subprocess_detailed(
        &self,
        subprocess: Subprocess,
        quantities: &[NamedTerm],
        points: &Points,
        alpha_s: AlphaS<'_>,
        mu_r: RenormalisationScale<'_>,
        helicity: HelicitySelection,
    ) -> Result<Evaluation> {
        let _grid = self.grid_on_return();
        crate::progress::check()?;
        let plan = Plan::new(quantities)?;
        let contributions: Vec<Contribution> =
            plan.terms.iter().flat_map(Term::contributions).collect();
        self.warn_once(self.flavour_warning(contributions.iter().copied()));
        if crate::qcd::generic_evaluator_suffices(subprocess, contributions, &self.qcd) {
            mu_r.check(points.len())?;
            return self.evaluate_detailed(quantities, points, alpha_s, helicity);
        }
        if let Some(error) = plan.ew_with_two_loop_qcd(subprocess) {
            return Err(error);
        }
        let result = self.qcd_evaluate(subprocess, &plan, points, alpha_s, mu_r, helicity)?;
        crate::progress::check()?;
        Ok(self.qcd_aggregate(quantities, &plan, &result))
    }

    /// The quantities of a QCD evaluation with their errors and flags.
    fn qcd_aggregate(&self, quantities: &[NamedTerm], plan: &Plan, result: &crate::qcd::QcdEvaluation) -> Evaluation {
        let n = result.failures.len();
        let target = self.precision_target();
        let mut evaluation = Evaluation {
            names: quantities.iter().map(|q| q.name().to_string()).collect(),
            values: Vec::new(),
            errors: Vec::new(),
            relative_errors: Vec::new(),
            term_met: Vec::new(),
            met: vec![true; n],
            failures: result.failures.clone(),
            precision_target: target,
            rerequested_points: 0,
        };
        for parts in &plan.parts {
            let mut values = Vec::with_capacity(n);
            let mut errors = Vec::with_capacity(n);
            let mut relative = Vec::with_capacity(n);
            let mut met = Vec::with_capacity(n);
            for i in 0..n {
                let value: f64 = parts.iter().map(|&p| result.values[p][i]).sum();
                let error: f64 = parts.iter().map(|&p| result.errors[p][i]).sum();
                let scale: f64 = parts.iter().map(|&p| result.scales[p][i]).sum();
                let rel = if error == 0.0 { 0.0 } else { error / scale };
                // a term that failed at the point is NaN and misses the target; the
                // point's flag also covers its failure
                let ok = value.is_finite() && rel <= target;
                values.push(value);
                errors.push(error);
                relative.push(rel);
                met.push(ok);
                evaluation.met[i] &= ok && result.failures[i].is_none();
            }
            evaluation.values.push(values);
            evaluation.errors.push(errors);
            evaluation.relative_errors.push(relative);
            evaluation.term_met.push(met);
        }
        evaluation
    }

    /// The form factors of a QCD piece (or HEFT) for a subprocess at `eps^order`, in
    /// pp_hj's normalisation or (with `plugin = true`, QCD pieces only) as the old plugin
    /// returned them (its tensor basis, Yukawa coupling and overall factor included), with
    /// bounds on their absolute errors; failures per point.
    ///
    /// # Errors
    /// Invalid points, a contribution or order that is not available.
    pub fn qcd_form_factors(
        &self,
        contribution: Contribution,
        subprocess: Subprocess,
        points: &Points,
        order: i8,
        plugin: bool,
    ) -> Result<QcdFormFactorEvaluation> {
        let _grid = self.grid_on_return();
        crate::progress::check()?;
        self.warn_once(self.flavour_warning([contribution]));
        let batch = self.kinematics(points)?;
        let kinematic = self.reconstructed(points, &batch);
        let evaluator = self.qcd_evaluator()?;
        let mut results = if plugin {
            evaluator.plugin_form_factors(contribution, subprocess, &batch, order)?
        } else {
            evaluator.form_factors(contribution, subprocess, &batch, order)?
        };
        self.official_amplitudes(&batch, &mut results, |official, sub| {
            if plugin {
                official.plugin_form_factors(contribution, subprocess, sub, order)
            } else {
                official.form_factors(contribution, subprocess, sub, order)
            }
        })?;
        crate::progress::check()?;
        let nan = Complex::new(f64::NAN, f64::NAN);
        let mut evaluation = QcdFormFactorEvaluation {
            contribution,
            subprocess,
            order,
            plugin,
            values: Vec::with_capacity(results.len()),
            errors: Vec::with_capacity(results.len()),
            failures: Vec::with_capacity(results.len()),
        };
        for (index, result) in results.into_iter().enumerate() {
            match result {
                Ok((values, mut errors)) => {
                    // a u reconstructed from s and t: its rounding, to first order
                    if let Some(kinematic) = &kinematic {
                        for (error, value) in errors.iter_mut().zip(&values) {
                            *error += RECONSTRUCTION_SENSITIVITY * kinematic[index] * value.re.hypot(value.im);
                        }
                    }
                    evaluation.values.push(values);
                    evaluation.errors.push(errors);
                    evaluation.failures.push(None);
                }
                Err(error) => {
                    evaluation.values.push([nan; 4]);
                    evaluation.errors.push([f64::INFINITY; 4]);
                    evaluation.failures.push(Some(format!("point {index}: {error}")));
                }
            }
        }
        Ok(evaluation)
    }

    /// The finite remainder of a QCD piece's amplitude for a subprocess
    /// ([`crate::qcd::ir`]): for a two-loop piece `[F2 - Ihat F1 / (8 pi^2)]_(eps^0)` with
    /// the one-loop amplitude `F1` of the same Yukawa coupling, for the one-loop pieces and
    /// HEFT their `eps^0` form factors; at the scale of the QCD options, in pp_hj's
    /// normalisation or (with `plugin = true`, QCD pieces only) in the plugin's, with
    /// bounds on the absolute errors and failures per point. The result's `order` is 0.
    ///
    /// # Errors
    /// As [`Self::qcd_form_factors`].
    pub fn qcd_finite_remainder(
        &self,
        contribution: Contribution,
        subprocess: Subprocess,
        points: &Points,
        plugin: bool,
    ) -> Result<QcdFormFactorEvaluation> {
        let _grid = self.grid_on_return();
        crate::progress::check()?;
        self.warn_once(self.flavour_warning([contribution]));
        let batch = self.kinematics(points)?;
        let kinematic = self.reconstructed(points, &batch);
        let mut results = self.qcd_evaluator()?.finite_remainder(contribution, subprocess, &batch, plugin)?;
        self.official_amplitudes(&batch, &mut results, |official, sub| {
            official.finite_remainder(contribution, subprocess, sub, plugin)
        })?;
        crate::progress::check()?;
        let nan = Complex::new(f64::NAN, f64::NAN);
        let mut evaluation = QcdFormFactorEvaluation {
            contribution,
            subprocess,
            order: 0,
            plugin,
            values: Vec::with_capacity(results.len()),
            errors: Vec::with_capacity(results.len()),
            failures: Vec::with_capacity(results.len()),
        };
        for (index, result) in results.into_iter().enumerate() {
            match result {
                Ok((values, mut errors)) => {
                    // a u reconstructed from s and t: its rounding, to first order
                    if let Some(kinematic) = &kinematic {
                        for (error, value) in errors.iter_mut().zip(&values) {
                            *error += RECONSTRUCTION_SENSITIVITY * kinematic[index] * value.re.hypot(value.im);
                        }
                    }
                    evaluation.values.push(values);
                    evaluation.errors.push(errors);
                    evaluation.failures.push(None);
                }
                Err(error) => {
                    evaluation.values.push([nan; 4]);
                    evaluation.errors.push([f64::INFINITY; 4]);
                    evaluation.failures.push(Some(format!("point {index}: {error}")));
                }
            }
        }
        Ok(evaluation)
    }

    /// The poles `eps^-2`, `eps^-1` of a two-loop QCD piece against Catani's prediction
    /// from the one-loop amplitude of the same Yukawa coupling (zero for the pieces with a
    /// closed heavy-quark loop) at every point ([`crate::qcd::ir::check_poles`]), at the
    /// scale of the QCD options: the infrared poles cancel in the finite remainder when
    /// these differences are at the level of the error estimates.
    ///
    /// # Errors
    /// Invalid points, a contribution that is not a two-loop QCD piece; failures per point.
    pub fn qcd_pole_check(
        &self,
        contribution: Contribution,
        subprocess: Subprocess,
        points: &Points,
    ) -> Result<QcdPoleCheckEvaluation> {
        let _grid = self.grid_on_return();
        crate::progress::check()?;
        self.warn_once(self.flavour_warning([contribution]));
        let batch = self.kinematics(points)?;
        let mut results = self.qcd_evaluator()?.infrared_poles(contribution, subprocess, &batch)?;
        let target = self.precision_target();
        self.official_redo(
            &batch,
            &mut results,
            |served| served.relative.iter().any(|&e| misses(e, target)),
            |official, sub| official.infrared_poles(contribution, subprocess, sub),
            |served, official| merge_poles(served, &official, target),
        )?;
        crate::progress::check()?;
        let mut evaluation = QcdPoleCheckEvaluation {
            contribution,
            subprocess,
            relative: Vec::with_capacity(results.len()),
            against_bounds: Vec::with_capacity(results.len()),
            failures: Vec::with_capacity(results.len()),
        };
        for (index, result) in results.into_iter().enumerate() {
            match result {
                Ok(check) => {
                    evaluation.relative.push(check.relative);
                    evaluation.against_bounds.push(check.against_bounds);
                    evaluation.failures.push(None);
                }
                Err(error) => {
                    evaluation.relative.push([f64::NAN; 2]);
                    evaluation.against_bounds.push([f64::INFINITY; 2]);
                    evaluation.failures.push(Some(format!("point {index}: {error}")));
                }
            }
        }
        Ok(evaluation)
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
    /// points are reported per point.
    ///
    /// The points are checked as on every other route ([`crate::matrix_element`], "Input
    /// checks": the physical region, the Higgs mass of the parameters, and `s + t + u =
    /// mh2` to the closure tolerance) and evaluated at `(mh2, t, u)`: HEFT and the quark
    /// loops see `s = mh2 - t - u` ([`KinematicsBatch::closed`]), the HEFT error includes
    /// the rounding of that `s` ([`crate::heft::closure_errors`]), and the electroweak
    /// engine takes `t` and `u` as given and reports what an inconsistent `s` would change
    /// in its estimate. An `s` that differs from `mh2 - t - u` within the tolerance
    /// therefore does not change the HEFT and quark-loop values.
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
        let _grid = self.grid_on_return();
        crate::progress::check()?;
        let tolerance = tolerance
            .unwrap_or(self.base.precision_control().initial_share * self.precision_target());
        if !(tolerance > 0.0 && tolerance.is_finite()) {
            return Err(Error::InvalidInput(format!(
                "the tolerance must be positive and finite, got {tolerance}"
            )));
        }
        let batch = self.kinematics(points)?;
        batch.check_physical()?;
        let kinematic = self.reconstructed(points, &batch);
        if tolerance < f64::EPSILON / 2.0 {
            self.warn_once(Some(format!(
                "the form-factor tolerance {tolerance:e} is below the precision of the returned \
                 binary64 values (2^-53 = {:.2e} relative to each component), which cannot meet \
                 it: the relative errors include that rounding",
                f64::EPSILON / 2.0
            )));
        }
        let ew = matches!(contribution, Contribution::EwW | Contribution::EwZ);
        let tolerances = vec![tolerance; batch.len()];
        // (form factors, relative error) per point.
        let results: Vec<Result<(FormFactors<f64>, f64)>> = if ew {
            let provider = self.ew_provider()?;
            let call = || provider.evaluate(contribution, &batch, &tolerances);
            let monitor = crate::progress::current();
            let estimates = match &self.pool {
                Some(pool) if self.licensed => pool.install(|| crate::progress::scoped(monitor.as_ref(), call))?,
                _ => call()?,
            };
            estimates
                .into_iter()
                .map(|result| {
                    result.map(|estimate| {
                        let relative_error = estimate.relative_error();
                        (estimate.form_factors, relative_error)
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
            // One point for the provider and for the rounding bound, as on every other
            // route: checked, then (mh2, t, u) with s = mh2 - t - u.
            let closure = match points {
                Points::Invariants(_) => self.base.closure_tolerance(),
                Points::Momenta(_) => self.base.closure_tolerance().max(16.0 * self.momentum_tolerance),
            };
            self.base.check_points(&batch, closure)?;
            let closed = batch.closed();
            let closed = closed.as_ref();
            let call =
                || provider.form_factors_estimated_per_point(contribution, closed, &tolerances);
            let monitor = crate::progress::current();
            let estimates = match &self.pool {
                Some(pool) => pool.install(|| crate::progress::scoped(monitor.as_ref(), call))?,
                None => call()?,
            };
            estimates
                .into_iter()
                .enumerate()
                .map(|(index, result)| {
                    result.map(|estimated| {
                        // The HEFT closed form reports 0 ("rounding only"): its binary64
                        // rounding, bounded, is the error of the returned values.
                        let relative_error = if contribution == Contribution::Heft {
                            let k = closed.get(index);
                            let (rounding, closure) =
                                (crate::heft::rounding_errors(&k), crate::heft::closure_errors(&k));
                            estimated.relative_error
                                + crate::tensor::gram_relative_bound(
                                    &estimated.form_factors.values,
                                    &std::array::from_fn(|i| rounding[i] + closure[i]),
                                    &k,
                                )
                        } else {
                            estimated.relative_error
                        };
                        (estimated.form_factors, relative_error)
                    })
                })
                .collect()
        };
        crate::progress::check()?;
        let nan = Complex::new(f64::NAN, f64::NAN);
        let mut evaluation = FormFactorEvaluation {
            contribution,
            values: Vec::with_capacity(batch.len()),
            relative_errors: Vec::with_capacity(batch.len()),
            tolerance,
            failures: Vec::with_capacity(batch.len()),
        };
        for (index, result) in results.into_iter().enumerate() {
            match result {
                Ok((FormFactors { values }, relative_error)) => {
                    // a u reconstructed from s and t: its rounding, to first order
                    let kinematic = kinematic
                        .as_ref()
                        .map_or(0.0, |k| RECONSTRUCTION_SENSITIVITY * k[index]);
                    evaluation.values.push(values);
                    evaluation.relative_errors.push(relative_error + kinematic);
                    evaluation.failures.push(None);
                }
                Err(error) => {
                    evaluation.values.push([nan; 4]);
                    evaluation.relative_errors.push(f64::INFINITY);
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
        let _grid = self.grid_on_return();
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
        crate::progress::check()?;
        let engine = self.matrix_element_for(ew)?;
        let amplitudes = engine.helicity_amplitudes(contributions, momenta, alpha_s, self.momentum_tolerance)?;
        crate::progress::check()?;
        Ok(amplitudes)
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
        crate::progress::check()?;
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
        let mut coefficients = [Complex::new(0.0, 0.0); 6];
        for (index, slot) in coefficients.iter_mut().enumerate() {
            *slot = ggh_coefficient(index, &parameters, mu_r, options)?;
        }
        Ok(coefficients)
    }

    /// A sum of products of `g g -> H` amplitudes (indices into
    /// [`madgraph::GGH_AMPLITUDES`], first `<=` second): `|a_i|^2 mH^4/64` for `i == j`,
    /// `2 Re(a_i conj a_j) mH^4/64` otherwise, in GeV^2. Only the amplitudes of `pairs`
    /// are evaluated, so the HEFT pieces need no electroweak constants (they hold at any
    /// masses).
    ///
    /// # Errors
    /// As [`Self::ggh`] for the amplitudes of `pairs`; [`Error::InvalidInput`] for an index
    /// beyond 5.
    pub fn ggh_pairs(&self, pairs: &[(usize, usize)], options: &GgHOptions) -> Result<f64> {
        Ok(self.ggh_pairs_detailed(pairs, options, None)?.value)
    }

    /// The coefficients of the amplitudes that `pairs` name (the others stay `None`).
    fn ggh_selected(&self, pairs: &[(usize, usize)], options: &GgHOptions) -> Result<[Option<Complex<f64>>; 6]> {
        if let Some(&(i, j)) = pairs.iter().find(|&&(i, j)| i > 5 || j > 5) {
            return Err(Error::InvalidInput(format!(
                "g g > H has six amplitudes, got the pair ({i}, {j})"
            )));
        }
        let (parameters, mu_r) = self.ggh_parameters(options)?;
        let mut coefficients: [Option<Complex<f64>>; 6] = [None; 6];
        for index in pairs.iter().flat_map(|&(i, j)| [i, j]) {
            if coefficients[index].is_none() {
                coefficients[index] = Some(ggh_coefficient(index, &parameters, mu_r, options)?);
            }
        }
        Ok(coefficients)
    }

    /// The detailed result of a value: its error estimate and flag, and the helicity
    /// configuration's share ([`GgHHelicity::fraction`]).
    fn ggh_evaluation(&self, value: f64, error: f64, scale: f64, helicity: Option<GgHHelicity>) -> GgHEvaluation {
        let fraction = helicity.map_or(1.0, GgHHelicity::fraction);
        let (value, error, scale) = if fraction == 0.0 {
            (0.0, 0.0, 0.0)
        } else {
            (value * fraction, error * fraction, scale * fraction)
        };
        let relative_error = if error == 0.0 { 0.0 } else { error / scale };
        let target = self.precision_target();
        GgHEvaluation {
            value,
            error,
            relative_error,
            met: value.is_finite() && relative_error <= target,
            precision_target: target,
            helicity,
        }
    }

    /// [`Self::ggh_pairs`] with its error estimate and target flag ([`GgHEvaluation`]),
    /// summed over the gluon helicities (`None`) or for one configuration (half of the sum
    /// for `--` and `++`, zero for `-+` and `+-`).
    ///
    /// # Errors
    /// As [`Self::ggh_pairs`].
    pub fn ggh_pairs_detailed(
        &self,
        pairs: &[(usize, usize)],
        options: &GgHOptions,
        helicity: Option<GgHHelicity>,
    ) -> Result<GgHEvaluation> {
        let coefficients = self.ggh_selected(pairs, options)?;
        let mh = self.parameters.mh();
        let mut total = 0.0;
        for &(i, j) in pairs {
            let (Some(a), Some(b)) = (coefficients[i].as_ref(), coefficients[j].as_ref()) else {
                unreachable!("every coefficient of the pairs was evaluated");
            };
            total += if i == j {
                ggh::squared(*a, mh)
            } else {
                ggh::interference(*a, *b, mh)
            };
        }
        let (error, scale) = ggh_error(pairs, &coefficients, mh, total);
        Ok(self.ggh_evaluation(total, error, scale, helicity))
    }

    /// [`Self::ggh`] with its error estimate and target flag ([`GgHEvaluation`]), summed over
    /// the gluon helicities (`None`) or for one configuration ([`GgHHelicity`]). The value
    /// of the helicity sum is that of [`Self::ggh`].
    ///
    /// # Errors
    /// As [`Self::ggh`].
    pub fn ggh_detailed(
        &self,
        piece: GgHPiece,
        options: &GgHOptions,
        helicity: Option<GgHHelicity>,
    ) -> Result<GgHEvaluation> {
        let value = self.ggh(piece, options)?;
        let pairs = ggh_piece_pairs(piece);
        let coefficients = self.ggh_selected(&pairs, options)?;
        let (error, scale) = ggh_error(&pairs, &coefficients, self.parameters.mh(), value);
        Ok(self.ggh_evaluation(value, error, scale, helicity))
    }

    /// The `g g -> H` quantity selected by old coupling orders, e.g.
    /// `GGHEFT^2==1 GGHEW^2==1 QCD^2==6`, in GeV^2.
    ///
    /// # Errors
    /// As [`madgraph::split_orders`] and [`Self::ggh`].
    pub fn ggh_orders(&self, orders: &str, options: &GgHOptions) -> Result<f64> {
        Ok(self.ggh_orders_detailed(orders, options, None)?.value)
    }

    /// [`Self::ggh_orders`] with its error estimate and target flag ([`GgHEvaluation`]),
    /// summed over the gluon helicities (`None`) or for one configuration.
    ///
    /// # Errors
    /// As [`Self::ggh_orders`].
    pub fn ggh_orders_detailed(
        &self,
        orders: &str,
        options: &GgHOptions,
        helicity: Option<GgHHelicity>,
    ) -> Result<GgHEvaluation> {
        let constraints = parse_order_constraints(orders)?;
        let listing = madgraph::split_orders(madgraph::Process::GgH, &constraints)?;
        let pairs: Vec<(usize, usize)> = listing
            .entries
            .iter()
            .filter(|entry| entry.chosen)
            .flat_map(|entry| entry.pairs.iter().copied())
            .collect();
        self.ggh_pairs_detailed(&pairs, options, helicity)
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

    /// The files of the bank directories that were not loaded because they are point banks
    /// of another schema version (QCD banks placed next to the electroweak ones; their place
    /// is the `qcd/` subdirectory), with the reason. Each also records a warning
    /// ([`Self::warnings`]) when the bank is loaded.
    ///
    /// # Errors
    /// As [`Self::bank`].
    pub fn bank_skipped(&self) -> Result<Vec<SkippedFile>> {
        Ok(self
            .bank_state()?
            .skipped
            .lock()
            .expect("skipped bank files")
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
            let (reports, skipped) = state.bank.load_dir_noting(path)?;
            self.note_skipped(&skipped);
            state.skipped.lock().expect("skipped bank files").extend(skipped);
            reports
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

    /// Whether the calculator grows the grid ([`CalculatorBuilder::grow_grid`]).
    pub fn grows_grid(&self) -> bool {
        self.growth_layer.is_some()
    }

    /// The grown layer that growth writes to (`None` without growth).
    pub fn growth_layer(&self) -> Option<&Path> {
        self.growth_layer.as_deref()
    }

    /// Write what growth kept so far into the grown layer ([`CalculatorBuilder::grow_grid`]):
    /// the QCD records merged into `qcd/<system>-<mass>.pphj` under the layer's lock, the
    /// electroweak records appended to `grown_<family>.pphj` under their files' locks. The
    /// calculator does this at the end of every evaluation already (also an interrupted
    /// one); call it before a process ends in another way. Without growth this does
    /// nothing.
    ///
    /// # Errors
    /// An I/O error, a grown layer on a file system without locks.
    pub fn save_grid(&self) -> Result<GridSave> {
        let mut out = GridSave {
            layer: self.growth_layer.clone(),
            qcd: Vec::new(),
            electroweak: Vec::new(),
            growth: self.grid.as_ref().and_then(|grid| grid.engine().growth_statistics()),
            ew_grown: 0,
        };
        let Some(layer) = &self.growth_layer else {
            return Ok(out);
        };
        if let Some(grid) = &self.grid {
            for (system, mass, merged) in grid.engine().flush_growth()? {
                out.qcd.push(GridSaveFile {
                    bank: format!("{}-{}", system.name(), mass.name()),
                    path: merged.path,
                    written: merged.offered,
                    added: merged.added,
                    records: merged.records,
                });
            }
            out.growth = grid.engine().growth_statistics();
        }
        let state = self.bank.lock().expect("bank state").clone();
        if let Some(state) = state {
            let known = state.known.lock().expect("bank digests").clone();
            let mut grown: Vec<[u8; 16]> = Vec::new();
            for (index, family) in FAMILIES.iter().enumerate() {
                grown.extend(
                    state.bank.infos(*family).iter().filter(|i| !known[index].contains(&i.digest)).map(|i| i.digest),
                );
            }
            out.ew_grown = grown.len();
            let mut saved = self.ew_saved.lock().expect("saved electroweak records");
            // new records, and records that replaced others in place, have new digests
            if grown.iter().any(|digest| !saved.contains(digest)) {
                std::fs::create_dir_all(layer)?;
                // the layer's lock: overlay installs and packs see all of it or none
                let _lock = crate::grids::grown::lock(layer, true)?;
                for (file, report) in self.append_grown(layer, crate::grids::grown::EW_STEM)? {
                    out.electroweak.push(GridSaveFile {
                        bank: family_name(file.family).to_owned(),
                        path: file.path,
                        written: file.records,
                        added: report.appended,
                        records: report.records_in_file,
                    });
                }
                saved.extend(grown);
            }
        }
        Ok(out)
    }

    /// A guard that writes the grown records when an evaluation returns (growth only).
    fn grid_on_return(&self) -> GridOnReturn<'_> {
        GridOnReturn(self)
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

/// Whether a relative error misses the target (NaN misses).
fn misses(error: f64, target: f64) -> bool {
    error > target || error.is_nan()
}

/// Whether the official value replaces a served one, by their relative errors: the served
/// one misses the target, and the official one meets it or is more accurate.
fn replaces(served: f64, official: f64, target: f64) -> bool {
    misses(served, target) && (official <= target || official < served || served.is_nan())
}

/// The relative error of term `q` at point `i` (infinite where the point failed or a value
/// or an error is not finite).
fn term_error(evaluation: &crate::qcd::QcdEvaluation, q: usize, i: usize) -> f64 {
    let (value, error, scale) = (evaluation.values[q][i], evaluation.errors[q][i], evaluation.scales[q][i]);
    if evaluation.failures[i].is_some() || !value.is_finite() || !error.is_finite() {
        f64::INFINITY
    } else if error == 0.0 {
        0.0
    } else {
        error / scale
    }
}

/// Merge the official redo of the points `missed` of `result` (`redo`, in that order) term
/// by term: a point that failed takes every term of the official result (where that did not
/// fail); otherwise each term that misses the target takes the official value when that
/// meets the target or is more accurate. Per term, so that a term served within the target
/// by the official banks is never left to a grown record because another term of the point
/// misses the target either way; the named sums of terms keep the guarantee, as the
/// relative error of a sum is at most the largest of its terms'.
fn merge_official(result: &mut crate::qcd::QcdEvaluation, redo: &crate::qcd::QcdEvaluation, missed: &[usize], target: f64) {
    for (j, &i) in missed.iter().enumerate() {
        if redo.failures[j].is_some() {
            continue;
        }
        let failed = result.failures[i].is_some();
        for q in 0..result.values.len() {
            if failed || replaces(term_error(result, q, i), term_error(redo, q, j), target) {
                result.values[q][i] = redo.values[q][j];
                result.errors[q][i] = redo.errors[q][j];
                result.scales[q][i] = redo.scales[q][j];
            }
        }
        if failed {
            result.failures[i] = None;
            result.failure_kinds[i] = None;
        }
    }
}

/// The errors of a point's form factors relative to its largest form factor (infinite
/// where a value or an error is not finite, or every form factor vanishes and an error
/// does not).
fn amplitude_errors(amplitude: &crate::qcd::evaluator::Amplitude) -> [f64; 4] {
    let (values, errors) = amplitude;
    let scale = values.iter().map(|v| v.re.hypot(v.im)).fold(0.0, f64::max);
    std::array::from_fn(|k| {
        let (value, error) = (values[k], errors[k]);
        if !(value.re.is_finite() && value.im.is_finite() && error.is_finite()) {
            f64::INFINITY
        } else if error == 0.0 {
            0.0
        } else if scale > 0.0 {
            error / scale
        } else {
            f64::INFINITY
        }
    })
}

/// Merge an official amplitude into a served one, form factor by form factor ([`replaces`]).
fn merge_amplitude(served: &mut crate::qcd::evaluator::Amplitude, official: &crate::qcd::evaluator::Amplitude, target: f64) {
    let (grown, alone) = (amplitude_errors(served), amplitude_errors(official));
    for k in 0..4 {
        if replaces(grown[k], alone[k], target) {
            served.0[k] = official.0[k];
            served.1[k] = official.1[k];
        }
    }
}

/// Merge an official pole check into a served one, pole by pole: the relative difference
/// from Catani's prediction stands for the error ([`replaces`]).
fn merge_poles(served: &mut crate::qcd::ir::PoleCheck, official: &crate::qcd::ir::PoleCheck, target: f64) {
    for k in 0..2 {
        if replaces(served.relative[k], official.relative[k], target) {
            served.relative[k] = official.relative[k];
            served.against_bounds[k] = official.against_bounds[k];
        }
    }
}


#[cfg(test)]
mod fallback_tests {
    use super::*;

    fn evaluation(terms: &[(f64, f64)], failure: bool) -> crate::qcd::QcdEvaluation {
        crate::qcd::QcdEvaluation {
            values: terms.iter().map(|&(v, _)| vec![v]).collect(),
            errors: terms.iter().map(|&(_, e)| vec![e]).collect(),
            scales: terms.iter().map(|&(v, _)| vec![v.abs()]).collect(),
            failures: vec![failure.then(|| "failed".to_owned())],
            failure_kinds: vec![None],
        }
    }

    /// Gemini's multi-term case: the top term degraded by a grown record (2.3e-10, the
    /// official one 4.8e-15), the bottom term missing a 1e-14 target either way (1.6e-8
    /// served, 1.8e-8 official). The top term takes the official value, the bottom one keeps
    /// the more accurate served value (one largest error over both terms kept both).
    #[test]
    fn the_official_redo_is_merged_term_by_term() {
        let mut served = evaluation(&[(1.0 + 1e-13, 2.3e-10), (2.0, 2.0 * 1.6e-8)], false);
        let official = evaluation(&[(1.0, 4.8e-15), (2.0 + 1e-9, 2.0 * 1.8e-8)], false);
        merge_official(&mut served, &official, &[0], 1e-14);
        assert_eq!((served.values[0][0], served.errors[0][0]), (1.0, 4.8e-15));
        assert_eq!((served.values[1][0], served.errors[1][0]), (2.0, 2.0 * 1.6e-8));
        // a term that meets the target stays as served
        let mut served = evaluation(&[(1.0 + 1e-15, 5e-15), (2.0, 2.0 * 1.6e-8)], false);
        merge_official(&mut served, &official, &[0], 1e-14);
        assert_eq!(served.values[0][0], 1.0 + 1e-15);
        // a failed point takes the official result; an official failure keeps what was served
        let mut failed = evaluation(&[(f64::NAN, f64::INFINITY), (f64::NAN, f64::INFINITY)], true);
        merge_official(&mut failed, &official, &[0], 1e-14);
        assert!(failed.failures[0].is_none() && failed.values[0][0] == 1.0 && failed.values[1][0] == 2.0 + 1e-9);
        let mut kept = evaluation(&[(1.0 + 1e-13, 2.3e-10)], false);
        merge_official(&mut kept, &evaluation(&[(f64::NAN, f64::INFINITY)], true), &[0], 1e-14);
        assert_eq!(kept.values[0][0], 1.0 + 1e-13);
    }

    #[test]
    fn form_factors_and_poles_take_the_official_coefficients_that_the_served_ones_miss() {
        let c = |x: f64| Complex::new(x, 0.0);
        // form factor 0 degraded (6e-11 of the scale, the official 1e-16), 1 within 1e-13
        let mut served = ([c(1.0 + 4e-14), c(0.5), c(0.0), c(-0.25)], [6e-11, 1e-14, 0.0, 1e-16]);
        let official = ([c(1.0), c(0.5 + 1e-15), c(0.0), c(-0.25)], [1e-16, 1e-16, 0.0, 1e-16]);
        merge_amplitude(&mut served, &official, 1e-13);
        assert_eq!((served.0[0].re, served.1[0]), (1.0, 1e-16));
        assert_eq!((served.0[1].re, served.1[1]), (0.5, 1e-14));
        let mut poles = crate::qcd::ir::PoleCheck { relative: [1.1e-14, 5e-17], against_bounds: [3.0, 0.1] };
        let alone = crate::qcd::ir::PoleCheck { relative: [5.6e-17, 1.4e-16], against_bounds: [0.2, 0.3] };
        merge_poles(&mut poles, &alone, 1e-15);
        assert_eq!(poles.relative, [5.6e-17, 5e-17]);
        assert_eq!(poles.against_bounds, [0.2, 0.1]);
    }
}
