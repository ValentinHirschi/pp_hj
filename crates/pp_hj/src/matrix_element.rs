//! Assembly of squared matrix elements of `g g -> H g` from per-contribution form
//! factors, to a requested relative precision.
//!
//! # What is computed
//!
//! Each contribution `c` has tensor coefficients `C^c_i = prefactor_c * F^c_i`
//! ([`tensor_coefficients`]) and the colour-stripped helicity amplitudes
//! `A^c(l1, l2, l4) = sum_i C^c_i S_i(l1, l2, l4)` of [`crate::tensor`]; the full
//! amplitude is `f^{abc} A^c`. All results are built from the Hermitian product
//!
//! ```text
//! <a, b> = (24/256) Re sum_{l1 l2 l4} A^a conj(A^b) ,
//! ```
//!
//! where 24 is `f^{abc} f^{abc}` and 256 averages over the 2 x 2 helicities and 8 x 8
//! colours of the incoming gluons. For sets `L` and `R` of contributions, with
//! `A^L = sum_{c in L} A^c`, a [`Term`] evaluates to
//!
//! ```text
//! |A^L|^2 = <L, L>                  if L = R   (e.g. |EW|^2 with EW = {EwW, EwZ}),
//! 2 Re(A^L conj(A^R)) = 2 <L, R>    otherwise  (e.g. 2 Re(EW conj(HEFT))).
//! ```
//!
//! These are the entries the old plugin printed per squared coupling order, e.g.
//! `(GGGHEW=2)`, `(GGGHEW=1, GGGHEFT=1)` and `(GGGHEFT=2)`.
//!
//! # Helicity-resolved results
//!
//! With [`HelicitySelection::Configuration`] the sum over helicities is restricted to one
//! configuration, with the same factor 24/256. Summing the eight configurations therefore
//! reproduces [`HelicitySelection::Summed`]. (The old code's per-helicity entry point
//! multiplied the result by 4, i.e. it averaged over colours only.) The value depends on
//! the helicities only through the [`crate::tensor::HelicityClass`], and parity-conjugate
//! configurations give equal values. The complex amplitudes themselves, with HELAS
//! phases, are available from [`MatrixElement::helicity_amplitudes`].
//!
//! The class `l1 = l2 = -l4` has the coefficient
//! `H = (s/u) C1 - (u/t) C2 + (t/u) C3 + 2 C4`, which vanishes like `mh2^2 / s^2` for HEFT
//! and cancels about `2 log10(s / mh2)` digits when it is formed from the four
//! coefficients (relative rounding error about `1e-16 (s/mh2)^2`: `2e-12` at 1 TeV, `6e-8`
//! at 13 TeV, `4e-4` at 100 TeV for HEFT). A provider can deliver that combination
//! directly ([`FormFactorProvider::outgoing_opposite_combination`]); the built-in HEFT
//! provider does so in closed form. For the other providers the cancellation is part of
//! the error estimate of every per-helicity term of that class (see below), so the
//! precision target flags the points at which it is not met.
//!
//! # Precision target
//!
//! [`MatrixElement::evaluate`] and [`MatrixElement::evaluate_detailed`] aim at a relative
//! precision `target` ([`PrecisionControl::target`], default
//! [`DEFAULT_PRECISION_TARGET`] = 1e-5, set with [`MatrixElement::with_precision_target`])
//! on every evaluated term at every point:
//!
//! ```text
//! error(term, point) <= target * scale(term, point)
//! scale = |value|                                  for |A^L|^2,
//! scale = max(|value|, eta * 2 ||A^L|| ||A^R||)    for 2 Re(A^L conj(A^R)),
//! ```
//!
//! where the norms are those of the helicity sum (or the moduli of the selected helicity
//! amplitude) and `eta` is [`PrecisionControl::interference_floor`] (default
//! [`DEFAULT_INTERFERENCE_FLOOR`] = 1e-2). An interference is thus measured relative to
//! itself while it is at least `eta` times its Cauchy-Schwarz bound, and relative to
//! `eta` times that bound when it is smaller: an interference that crosses zero needs an
//! absolute precision of `target * eta` of the bound, not an unbounded relative one.
//!
//! ## Error estimate
//!
//! Every provider reports `||delta A^c|| <= eps_c ||A^c||` in the helicity-summed Gram norm
//! ([`FormFactorProvider::form_factors_estimated`]). The assembly bounds the error of a
//! term by the triangle and Cauchy-Schwarz inequalities in that norm:
//!
//! ```text
//! E_L = sum_{c in L} (eps_c ||A^c|| + rounding_c)
//! error(|A^L|^2)            <= 2 ||A^L|| E_L + E_L^2
//! error(2 Re(A^L conj A^R)) <= 2 (||A^L|| E_R + E_L ||A^R|| + E_L E_R)
//! ```
//!
//! plus the binary64 rounding of the assembly itself. For one helicity configuration the
//! moduli `|A^L_h|` replace the norms, and the provider part of `E` is the smaller of two
//! bounds on `|delta A^c_h|`:
//!
//! * `eps_c ||A^c||`, since the Gram norm bounds every helicity amplitude, `|delta A_h| <=
//!   ||delta A||`. Where the selected amplitude is much smaller than the norm (soft and
//!   collinear regions) this is pessimistic by orders of magnitude;
//! * `sqrt((24/256) s t u / 8) |prefactor_c| sum_i |w_ki| e_i` when the provider bounds
//!   the single form factors, `|delta F_i| <= e_i`
//!   ([`FormFactorProvider::form_factors_bounded_per_point`]); `w_ki` are the weights of
//!   [`crate::tensor::helicity_coefficients`] for the class `k` of the configuration
//!   (`s/u`, `u/t`, `t/u`, 2). The top-loop provider supplies such bounds.
//!
//! `rounding_c` is the binary64 rounding of the helicity coefficients (in particular the
//! cancellation of the suppressed class described above).
//!
//! The flags are honest, but some per-helicity misses cannot be cured by escalation. At
//! collinear points (`|u/s|` or `|t/s|` below about `1e-8`) the configurations of the
//! classes `l1 = l4 = -l2` (`+-+`, `-+-`) and `l2 = l4 = -l1` (`-++`, `+--`) are carried
//! by a form factor (`F2` or `F3`) that is suppressed there, while the top-loop provider
//! controls a tolerance on the helicity-summed Gram norm: it stops at its tolerance
//! floor (`1e-15` in double-double) with that suppressed form factor still off by `1e-5`
//! to `0.5` relative to itself, and is never asked for MPFR. Such points stay flagged
//! ([`DetailedEvaluation::target_met`], no underestimates were found). Measured on 4,000
//! random points at target `1e-5`: 139 of the 263 flagged `+-+` terms and 176 of the 278
//! flagged `-++` terms truly miss the target (the others are false alarms of the bound).
//! At `1e6` GeV and `t/s = 1e-12` these configurations can be off by orders of magnitude,
//! again flagged. A per-form-factor target for the providers would cure this.
//!
//! ## Escalation
//!
//! 1. Every provider is asked once for the whole batch, with the tolerance
//!    `max(`[`PrecisionControl::initial_share`] `* target,`
//!    [`PrecisionControl::tolerance_floor`]`)` at every point.
//! 2. At every point where a term misses the target, the error of the term is split into
//!    the shares of the contributions (linearised in `eps_c`) and an irreducible part
//!    (rounding, and contributions that cannot improve further). The contributions with
//!    the largest shares are selected until the others add up to at most half of the
//!    budget `safety * target * scale` (see [`PrecisionControl::safety`]), and each
//!    selected one is asked again at that point with its previous tolerance (or its
//!    estimate, if smaller) times the factor that brings the selected shares within the
//!    budget, never below [`PrecisionControl::tolerance_floor`]. A point whose budget is
//!    spent by the irreducible part is not asked again.
//! 3. The re-requested points of each contribution go to its provider in one call; a
//!    new value replaces the old one only if its estimate is not larger. A contribution
//!    whose estimate does not drop below 0.9 of the previous one, that fails at the point,
//!    or that was already asked at the tolerance floor, is not asked again at that point.
//! 4. Step 2 repeats at most [`PrecisionControl::max_rerequests`] times. Points that still
//!    miss the target keep their best values and are flagged
//!    ([`DetailedEvaluation::target_met`]).
//!
//! A point at which a provider cannot produce a value at all is a failure: the values API
//! ([`MatrixElement::evaluate`]) returns the error, naming the contribution and the point;
//! the detailed API reports it per point ([`DetailedEvaluation::failures`]) and evaluates
//! the other points. Providers that cannot report per point are split by bisection
//! ([`FormFactorProvider::form_factors_estimated_per_point`]). Providers see sub-batches
//! (re-requests, bisection), so their per-point errors should not name a point index: the
//! evaluator prefixes `"<contribution> at point <index>: "` with the index in the
//! caller's batch, keeping the variant of the provider's error.
//!
//! # Evaluation routes
//!
//! * [`product`] uses the helicity classes: `<a, b> = (3/32) (s t u / 4) sum_class
//!   Re(H^a conj(H^b))`, a sum of four terms and the production path;
//! * [`product_from_gram`] contracts the tensor coefficients with the Gram matrix;
//! * [`product_from_amplitudes`] sums explicit helicity amplitudes built from polarisation
//!   vectors.
//!
//! The three agree to rounding (tested). The first needs invariants only, also for a
//! single helicity configuration.
//!
//! # Threads
//!
//! A [`MatrixElement`] runs on the calling thread by default and never touches rayon's
//! global pool. [`MatrixElement::with_threads`] gives it a private pool of that many
//! threads, started on first use and shared by its clones;
//! [`MatrixElement::with_thread_pool`] uses a pool supplied by the caller. Providers are
//! called inside that pool, so providers that parallelise with rayon (the top loop) use
//! its threads.
//!
//! With one thread (the default), and for batches of fewer than [`MIN_PARALLEL_BATCH`]
//! points, an evaluation is serial: the assembly and the HEFT and top-loop providers run
//! on the calling thread only, also when the caller is itself a worker of a rayon pool
//! (for example when it evaluates one batch per task of its own `par_iter`). Providers
//! learn this from [`provider_may_parallelise`], which the top-loop provider checks and
//! other providers that use rayon should check too. Outside any [`MatrixElement`]
//! (called directly), the top-loop provider parallelises over the rayon pool it is called
//! from, and runs serially outside any pool. The electroweak provider
//! ([`crate::ew::provider::EwProvider`], not registered by default) does not consult
//! [`provider_may_parallelise`]: with a Symbolica licence its engine runs its own private
//! pool of [`crate::ew::engine::EngineOptions::threads`] threads whatever the evaluator's
//! setting.
//!
//! Symbolica without a licence (`SYMBOLICA_LICENSE`) allows one thread to use its
//! symbolic kernel and aborts the process when a second one does; `pp_hj` enforces this
//! with errors instead ([`crate::symbolic_guard`]). [`Parameters`] are derived
//! symbolically: derive them once (for example at start-up) and clone them. The HEFT and
//! top-loop evaluation (this module and their providers) does not use the symbolic kernel
//! and runs on any number of threads without a licence. A provider that needs the
//! symbolic kernel (the electroweak one without a licence) says so through
//! [`FormFactorProvider::claim_calling_thread`]: every evaluation that needs it then runs
//! serially on the calling thread, whatever the number of threads (or fails with
//! [`Error::Unsupported`] when that thread may not use Symbolica).
//!
//! # Input checks
//!
//! The invariant-based entry points check every point: finite invariants in the physical
//! region `s > mh2 > 0`, `t < 0`, `u < 0`; closure `|s + t + u - mh2| <= closure_tolerance
//! * s` ([`MatrixElement::with_closure_tolerance`], default
//! [`crate::kinematics::DEFAULT_TOLERANCE`]); and a batch `mh2` equal to the squared Higgs
//! mass of the parameters to [`MH2_TOLERANCE`]. Provider output must be finite, and so
//! must every term value; violations are errors naming the contribution and the point.
//!
//! After the checks every point is evaluated at `(mh2, t, u)`: `s` is replaced by
//! `mh2 - t - u` ([`KinematicsBatch::closed`]), a sum of three positive numbers, before
//! any provider is called. Every provider, the HEFT closed forms and the helicity weights
//! of the assembly (`s/u`, ...) thus see one consistent point, and a closure defect within
//! the tolerance moves `s` only. (Without this, a per-helicity term of the class
//! `l1 = l2 = -l4` would mix the top loop at `mh2 - t - u` with weights at the given `s`,
//! an inconsistency amplified like `(s/mh2)^2` and invisible to the error estimate.) For
//! momenta, `t` and `u` are the stable massless products of
//! [`crate::kinematics::PhaseSpacePoint::mandelstam`] and `mh2` is that of the parameters.

use std::borrow::Cow;
use std::cell::Cell;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, OnceLock};

use rayon::prelude::*;
use symbolica::domains::float::{Complex, FloatLike};

use crate::heft::HeftFormFactors;
use crate::kinematics::{
    DEFAULT_TOLERANCE, KinematicsBatch, Mandelstam, MomentumBatch, RECONSTRUCTION_SENSITIVITY,
    Scalar, at_point, c_add, c_mul, is_finite_value, prefix_error, re_mul_conj,
    strip_point_prefix,
};
use crate::params::Parameters;
use crate::tensor::{
    HelicityAmplitudes, HelicityConfiguration, gram_matrix, helicity_amplitudes,
    helicity_coefficients,
};
use crate::top_loop::TopLoopProvider;
use crate::{Contribution, Error, FormFactors, Result};

/// Colour factor `f^{abc} f^{abc}` of the squared amplitude.
pub const COLOUR_FACTOR: u32 = 24;

/// Average over the initial state: 2 x 2 helicities times 8 x 8 colours.
pub const INITIAL_STATE_AVERAGE: u32 = 256;

/// The two electroweak contributions, whose coherent sum is the old plugin's `GGGHEW`.
pub const EW: [Contribution; 2] = [Contribution::EwW, Contribution::EwZ];

/// Default relative precision requested on every term ([`PrecisionControl::target`]).
pub const DEFAULT_PRECISION_TARGET: f64 = 1e-5;

/// Default `eta` of [`PrecisionControl::interference_floor`].
pub const DEFAULT_INTERFERENCE_FLOOR: f64 = 1e-2;

/// Largest relative difference between the `mh2` of a batch and the squared Higgs mass of
/// the parameters that is accepted as rounding.
pub const MH2_TOLERANCE: f64 = 1e-12;

/// Batches with fewer points run on the calling thread even when a [`MatrixElement`] has
/// a thread pool.
pub const MIN_PARALLEL_BATCH: usize = 64;

/// Smallest number of points handed to one rayon task by the assembly. A point costs
/// some tens of nanoseconds, so smaller tasks would be dominated by scheduling.
const MIN_PARALLEL_CHUNK: usize = 1 << 15;

/// Smallest number of points per rayon task where explicit helicity amplitudes are built
/// (about a microsecond per point).
const MIN_PARALLEL_CHUNK_AMPLITUDES: usize = 1 << 10;

/// Unit roundoff of binary64.
const UNIT_ROUNDOFF: f64 = f64::EPSILON / 2.0;

/// Rounded operations, in unit roundoffs of the absolute values of the summands, charged
/// to every helicity coefficient (prefactor times form factor, weight, products and sums)
/// and to the final product of a term.
const ASSEMBLY_ROUNDINGS: f64 = 8.0;

/// A re-requested contribution whose estimate does not fall below this fraction of the
/// previous one is not asked again at that point.
const STAGNATION: f64 = 0.9;

/// Tightening applied to the tolerance of a contribution whose estimate is infinite.
const BLIND_TIGHTENING: f64 = 1e-3;

/// The number of [`Contribution`] variants: the largest number of distinct columns of an
/// [`AmplitudeBatch`] (a contribution is held at most once), and therefore the inline
/// capacity of the per-point error shares ([`Shares`], which spill to the heap beyond
/// it). [`contribution_slot`] matches every variant, so adding one stops the build there.
const CONTRIBUTION_COUNT: usize = contribution_slot(Contribution::BottomTwoLoopTopBubble) + 1;

/// The position of a contribution in declaration order. Exhaustive on purpose: a new
/// variant must be placed here, and [`CONTRIBUTION_COUNT`] must then name the last one.
const fn contribution_slot(contribution: Contribution) -> usize {
    match contribution {
        Contribution::Heft => 0,
        Contribution::TopLoop => 1,
        Contribution::EwW => 2,
        Contribution::EwZ => 3,
        Contribution::BottomLoop => 4,
        Contribution::TopTwoLoopQcd => 5,
        Contribution::TopTwoLoopTopBubble => 6,
        Contribution::TopTwoLoopBottomBubble => 7,
        Contribution::BottomTwoLoopQcd => 8,
        Contribution::BottomTwoLoopBottomBubble => 9,
        Contribution::BottomTwoLoopTopBubble => 10,
    }
}

thread_local! {
    /// Set on a thread while a [`MatrixElement`] evaluates serially on it (see
    /// [`provider_may_parallelise`]).
    static SERIAL: Cell<bool> = const { Cell::new(false) };
}

/// Whether a provider called on the current thread may spread its work over the current
/// rayon pool: inside a rayon pool, unless the call comes from a [`MatrixElement`] that
/// evaluates serially (one thread, or a batch of fewer than [`MIN_PARALLEL_BATCH`]
/// points). Outside any rayon pool it is false.
///
/// The built-in top-loop provider checks it; providers that use rayon themselves should
/// do the same, so that an evaluator with one thread stays on the calling thread also
/// when the caller is a rayon worker.
pub fn provider_may_parallelise() -> bool {
    rayon::current_thread_index().is_some() && !SERIAL.with(Cell::get)
}

/// Marks the current thread as evaluating serially (or not) until dropped, then restores
/// the previous state.
struct SerialScope {
    previous: bool,
}

impl SerialScope {
    fn enter(serial: bool) -> Self {
        Self {
            previous: SERIAL.with(|flag| flag.replace(serial)),
        }
    }
}

impl Drop for SerialScope {
    fn drop(&mut self) {
        SERIAL.with(|flag| flag.set(self.previous));
    }
}

/// `0..n` mapped serially, or in parallel on the current rayon pool when `parallel` is set
/// and the work is large enough.
fn map_indices<R: Send>(
    n: usize,
    min_chunk: usize,
    parallel: bool,
    f: impl Fn(usize) -> R + Sync + Send,
) -> Vec<R> {
    if parallel && n >= 2 * min_chunk && rayon::current_thread_index().is_some() {
        (0..n)
            .into_par_iter()
            .with_min_len(min_chunk)
            .map(f)
            .collect()
    } else {
        (0..n).map(f).collect()
    }
}

/// A source of form factors for one or more contributions.
///
/// `form_factors` returns one [`FormFactors`] per point of the batch, in the
/// normalisation documented in [`crate::types`] (before the coupling prefactor). The
/// scalar type defaults to binary64, which is what [`MatrixElement`] consumes; providers
/// may additionally implement the trait for higher-precision types.
pub trait FormFactorProvider<T: FloatLike = f64>: Send + Sync {
    /// Called by [`MatrixElement`] on the calling thread before an evaluation that needs
    /// this provider. `Ok(true)` keeps the whole evaluation (every call of every provider,
    /// including the re-requests) serially on the calling thread, whatever the number of
    /// threads; `Err` refuses the evaluation on this thread. The default, `Ok(false)`, lets
    /// the provider run on the evaluator's pool.
    ///
    /// The electroweak provider without a Symbolica licence returns `Ok(true)` after
    /// making sure the calling thread may use Symbolica (it becomes the owner of the
    /// restricted state if there is none), and the [`Error::Unsupported`] of
    /// [`crate::symbolic_guard::enter`] otherwise.
    fn claim_calling_thread(&self) -> Result<bool> {
        Ok(false)
    }

    /// The form factors `F1..F4` of `contribution` at every point of `points`.
    fn form_factors(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<T>,
    ) -> Result<Vec<FormFactors<T>>>;

    /// The form factors of `contribution` at every point of `points`, computed to a
    /// requested accuracy and returned with an estimate of the accuracy reached.
    ///
    /// Accuracy is measured on the amplitude in the helicity-summed Gram norm: with
    /// `A = sum_i F_i T_i` and `||A||^2 = sum_ij F_i conj(F_j) G_ij` (the Gram matrix of
    /// [`crate::tensor::gram_matrix`]), the provider aims at
    /// `||delta A|| <= tolerance[i] * ||A||` at point `i` and reports its own estimate of
    /// `||delta A|| / ||A||` in [`EstimatedFormFactors::relative_error`]. A provider that
    /// cannot reach the tolerance at a point returns its best value there with the larger
    /// estimate (never a worse value with a smaller estimate); it returns `Err` only when
    /// it cannot produce a value at all. `tolerance` has one entry per point.
    ///
    /// The batch may be a sub-batch of the caller's (re-requests, bisection). An error that
    /// names the failing point by its index in `points` is fine here; the default
    /// [`FormFactorProvider::form_factors_estimated_per_point`] removes a leading
    /// `"point 0: "` from the error of a single-point call, and [`MatrixElement`] names the
    /// point by its index in the caller's batch.
    ///
    /// The default implementation suits closed-form providers whose only error is
    /// rounding of the working type: it returns [`FormFactorProvider::form_factors`] with
    /// `relative_error = 0.0`, which means "rounding only, no estimate".
    fn form_factors_estimated(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<T>,
        tolerance: &[f64],
    ) -> Result<Vec<EstimatedFormFactors<T>>> {
        if tolerance.len() != points.len() {
            return Err(Error::InvalidInput(format!(
                "{} tolerances for {} points",
                tolerance.len(),
                points.len()
            )));
        }
        Ok(self
            .form_factors(contribution, points)?
            .into_iter()
            .map(|form_factors| EstimatedFormFactors {
                form_factors,
                relative_error: 0.0,
            })
            .collect())
    }

    /// [`FormFactorProvider::form_factors_estimated`] with one result per point, so that a
    /// point at which no value can be produced does not take the others with it. The
    /// outer `Err` is reserved for failures that concern the whole call (malformed input,
    /// a provider that returns the wrong number of values).
    ///
    /// The per-point errors should describe the failure without a point index (the
    /// provider sees sub-batches): [`MatrixElement`] prefixes
    /// `"<contribution> at point <index>: "` with the index in the caller's batch and keeps
    /// the variant of the error.
    ///
    /// The default implementation calls `form_factors_estimated` on the whole batch and,
    /// if that fails, on its two halves, recursively, until the failing points are
    /// isolated; the error of an isolated point loses a leading `"point 0: "`. A single
    /// failure among `n` points thus costs about `3 n` point evaluations; providers that
    /// know their per-point results (the top loop, the electroweak engine) should override
    /// it.
    fn form_factors_estimated_per_point(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<T>,
        tolerance: &[f64],
    ) -> Result<Vec<Result<EstimatedFormFactors<T>>>> {
        if tolerance.len() != points.len() {
            return Err(Error::InvalidInput(format!(
                "{} tolerances for {} points",
                tolerance.len(),
                points.len()
            )));
        }
        let mut results: Vec<Option<Result<EstimatedFormFactors<T>>>> =
            (0..points.len()).map(|_| None).collect();
        let all: Vec<usize> = (0..points.len()).collect();
        isolate_failures(self, contribution, points, tolerance, &all, &mut results)?;
        Ok(results
            .into_iter()
            .map(|result| result.expect("bisection gives every point a result"))
            .collect())
    }

    /// [`FormFactorProvider::form_factors_estimated_per_point`] together with bounds on the
    /// absolute errors of the single form factors ([`BoundedFormFactors::absolute_errors`]),
    /// or `None` if the provider has no such bounds. [`MatrixElement`] calls this first and
    /// falls back to [`FormFactorProvider::form_factors_estimated_per_point`] on `None`.
    ///
    /// The Gram-norm estimate bounds every helicity amplitude, but where the selected
    /// amplitude is much smaller than the norm (soft and collinear regions) that bound is
    /// pessimistic by orders of magnitude, and per-helicity terms are flagged although
    /// they meet the target. From bounds `e_i` on `|delta F_i|` the evaluator bounds the
    /// helicity coefficients directly and uses the smaller of the two bounds for
    /// [`HelicitySelection::Configuration`] (module documentation); helicity-summed terms
    /// keep the Gram-norm estimate. Bounds of a point that has a class combination
    /// ([`FormFactorProvider::outgoing_opposite_combination`]) are not used for that class.
    ///
    /// The default returns `None` (no bounds, nothing evaluated). The top-loop provider
    /// overrides it with [`crate::top_loop::Evaluation::form_factor_errors`].
    ///
    /// Note for the electroweak provider ([`crate::ew::provider::EwProvider`]), which does
    /// not override it yet and so keeps the Gram-norm bound for single helicities: every
    /// [`crate::ew::engine::EwEstimate`] of `EwProvider::evaluate` already carries
    /// per-form-factor bounds, [`crate::ew::projection::Projected::absolute_errors`]
    /// (`estimate.projection.absolute_errors`). Adding the rounding of the returned values
    /// to binary64 (`2^-53 |F_i|`) gives the `absolute_errors` of this method.
    fn form_factors_bounded_per_point(
        &self,
        _contribution: Contribution,
        _points: &KinematicsBatch<T>,
        _tolerance: &[f64],
    ) -> Option<Result<Vec<Result<BoundedFormFactors<T>>>>> {
        None
    }

    /// The coefficient of the helicity class `l1 = l2 = -l4` in terms of the form factors,
    /// `K = (s/u) F1 - (u/t) F2 + (t/u) F3 + 2 F4`, at every point, computed without the
    /// cancellation that forming it from the four form factors suffers at `s >> mh2`; or
    /// `None` if the provider cannot do better than that.
    ///
    /// [`MatrixElement`] uses it for that class (per-helicity values and complex helicity
    /// amplitudes). The default returns `None`.
    fn outgoing_opposite_combination(
        &self,
        _contribution: Contribution,
        _points: &KinematicsBatch<T>,
    ) -> Option<Result<Vec<Complex<T>>>> {
        None
    }
}

/// Request `indices` of `points` from `provider` and store the results; on failure split
/// the request in two until single failing points remain.
fn isolate_failures<T, P>(
    provider: &P,
    contribution: Contribution,
    points: &KinematicsBatch<T>,
    tolerance: &[f64],
    indices: &[usize],
    results: &mut [Option<Result<EstimatedFormFactors<T>>>],
) -> Result<()>
where
    T: FloatLike,
    P: FormFactorProvider<T> + ?Sized,
{
    if indices.is_empty() {
        return Ok(());
    }
    let selected;
    let (batch, tolerances) = if indices.len() == points.len() {
        (points, tolerance.to_vec())
    } else {
        selected = points.select(indices);
        (&selected, indices.iter().map(|&i| tolerance[i]).collect())
    };
    match provider.form_factors_estimated(contribution, batch, &tolerances) {
        Ok(values) => {
            if values.len() != indices.len() {
                return Err(Error::InvalidInput(format!(
                    "the provider of {contribution:?} returned {} form factors for {} points",
                    values.len(),
                    indices.len()
                )));
            }
            for (&index, value) in indices.iter().zip(values) {
                results[index] = Some(Ok(value));
            }
            Ok(())
        }
        Err(error) if indices.len() == 1 => {
            // The provider may have named the point by its index in the one-point batch.
            results[indices[0]] = Some(Err(strip_point_prefix(0, error)));
            Ok(())
        }
        Err(_) => {
            let (first, second) = indices.split_at(indices.len() / 2);
            isolate_failures(provider, contribution, points, tolerance, first, results)?;
            isolate_failures(provider, contribution, points, tolerance, second, results)
        }
    }
}

/// One provider answer at one point: the estimated form factors and the provider's
/// per-form-factor bounds, if any.
type Answer = Result<(EstimatedFormFactors<f64>, Option<[f64; 4]>)>;

/// Ask a provider for the points of a (sub-)batch: through
/// [`FormFactorProvider::form_factors_bounded_per_point`] if it has bounds, else through
/// [`FormFactorProvider::form_factors_estimated_per_point`]. The answers are converted
/// lazily (a batch of 400k points would otherwise allocate tens of megabytes more), and
/// their number is checked.
fn ask(
    provider: &dyn FormFactorProvider,
    contribution: Contribution,
    points: &KinematicsBatch<f64>,
    tolerance: &[f64],
) -> Result<Box<dyn ExactSizeIterator<Item = Answer>>> {
    let answers: Box<dyn ExactSizeIterator<Item = Answer>> =
        match provider.form_factors_bounded_per_point(contribution, points, tolerance) {
            Some(results) => {
                Box::new(results?.into_iter().map(|result| {
                    result.map(|bounded| (bounded.estimated, bounded.absolute_errors))
                }))
            }
            None => Box::new(
                provider
                    .form_factors_estimated_per_point(contribution, points, tolerance)?
                    .into_iter()
                    .map(|result| result.map(|estimated| (estimated, None))),
            ),
        };
    if answers.len() != points.len() {
        return Err(Error::InvalidInput(format!(
            "the provider of {contribution:?} returned {} results for {} points",
            answers.len(),
            points.len()
        )));
    }
    Ok(answers)
}

/// Form factors together with the provider's estimate of their accuracy, see
/// [`FormFactorProvider::form_factors_estimated`].
#[derive(Clone, Debug)]
pub struct EstimatedFormFactors<T: FloatLike = f64> {
    /// `F1..F4`, normalisation of [`crate::types`].
    pub form_factors: FormFactors<T>,
    /// Estimated `||delta A|| / ||A||` in the helicity-summed Gram norm; `0.0` means that
    /// only rounding of the working type is expected.
    pub relative_error: f64,
}

/// [`EstimatedFormFactors`] with optional bounds on the errors of the single form factors,
/// see [`FormFactorProvider::form_factors_bounded_per_point`].
#[derive(Clone, Debug)]
pub struct BoundedFormFactors<T: FloatLike = f64> {
    /// The form factors and the Gram-norm estimate of their accuracy.
    pub estimated: EstimatedFormFactors<T>,
    /// Bounds `e_i` on the absolute errors `|delta F_i|` of `F1..F4`, in the units of the
    /// form factors (non-negative; infinity for a form factor without a bound), or `None`
    /// at a point without such bounds.
    pub absolute_errors: Option<[f64; 4]>,
}

/// Adapter that turns a closure into a [`FormFactorProvider`].
pub struct FnProvider<F>(pub F);

impl<T, F> FormFactorProvider<T> for FnProvider<F>
where
    T: FloatLike,
    F: Fn(Contribution, &KinematicsBatch<T>) -> Result<Vec<FormFactors<T>>> + Send + Sync,
{
    fn form_factors(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<T>,
    ) -> Result<Vec<FormFactors<T>>> {
        (self.0)(contribution, points)
    }
}

/// Helicity sum or one helicity configuration.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum HelicitySelection {
    /// Sum over the eight physical helicity configurations.
    Summed,
    /// One configuration `(l1, l2, l4)`, normalised so that the eight configurations add
    /// up to [`HelicitySelection::Summed`].
    Configuration(HelicityConfiguration),
}

/// The tensor coefficients `C_i = prefactor * F_i` of one contribution.
#[inline]
pub fn tensor_coefficients<T: FloatLike>(
    prefactor: &Complex<T>,
    form_factors: &FormFactors<T>,
) -> [Complex<T>; 4] {
    std::array::from_fn(|i| c_mul(prefactor, &form_factors.values[i]))
}

/// `24/256` in the scalar type of `representative`.
fn colour_average<T: FloatLike>(representative: &T) -> T {
    representative.from_usize(COLOUR_FACTOR as usize)
        / &representative.from_usize(INITIAL_STATE_AVERAGE as usize)
}

/// The Hermitian product `<a, b>` of the module documentation from the helicity
/// coefficients `H[class]` of the two amplitudes ([`helicity_coefficients`]).
#[inline]
pub fn product_from_helicity_coefficients<T: FloatLike>(
    a: &[Complex<T>; 4],
    b: &[Complex<T>; 4],
    k: &Mandelstam<T>,
    helicity: HelicitySelection,
) -> T {
    let stu = k.s.clone() * &k.t * &k.u;
    let norm = colour_average(&k.s);
    match helicity {
        HelicitySelection::Summed => {
            let mut sum = re_mul_conj(&a[0], &b[0]);
            for class in 1..4 {
                sum += re_mul_conj(&a[class], &b[class]);
            }
            norm * &stu * &sum / &k.s.from_usize(4)
        }
        HelicitySelection::Configuration(configuration) => {
            let class = configuration.class() as usize;
            norm * &stu * &re_mul_conj(&a[class], &b[class]) / &k.s.from_usize(8)
        }
    }
}

/// The Hermitian product `<a, b>` of two amplitudes given by their tensor coefficients
/// `C_i`. `|a|^2` is `product(a, a, ..)` and the interference `2 Re(a conj(b))` is
/// `2 product(a, b, ..)`.
#[inline]
pub fn product<T: FloatLike>(
    a: &[Complex<T>; 4],
    b: &[Complex<T>; 4],
    k: &Mandelstam<T>,
    helicity: HelicitySelection,
) -> T {
    product_from_helicity_coefficients(
        &helicity_coefficients(a, k),
        &helicity_coefficients(b, k),
        k,
        helicity,
    )
}

/// The helicity-summed Hermitian product through the Gram matrix:
/// `(24/256) Re sum_ij a_i conj(b_j) G_ij`.
pub fn product_from_gram<T: FloatLike>(
    a: &[Complex<T>; 4],
    b: &[Complex<T>; 4],
    k: &Mandelstam<T>,
) -> T {
    let gram = gram_matrix(k);
    let mut sum = k.s.zero();
    for i in 0..4 {
        for j in 0..4 {
            sum += re_mul_conj(&a[i], &b[j]) * &gram[i][j];
        }
    }
    colour_average(&k.s) * &sum
}

/// The Hermitian product from explicit helicity amplitudes:
/// `(24/256) Re sum_hel (sum_i a_i S_i) conj(sum_j b_j S_j)`, restricted to one
/// configuration if requested.
pub fn product_from_amplitudes<T: Scalar>(
    a: &[Complex<T>; 4],
    b: &[Complex<T>; 4],
    amplitudes: &HelicityAmplitudes<T>,
    helicity: HelicitySelection,
) -> T {
    let one = |configuration: HelicityConfiguration| {
        re_mul_conj(
            &amplitudes.amplitude(a, configuration),
            &amplitudes.amplitude(b, configuration),
        )
    };
    let sum = match helicity {
        HelicitySelection::Summed => {
            let mut sum = one(HelicityConfiguration::ALL[0]);
            for configuration in &HelicityConfiguration::ALL[1..] {
                sum += one(*configuration);
            }
            sum
        }
        HelicitySelection::Configuration(configuration) => one(configuration),
    };
    colour_average(&sum) * &sum
}

/// A squared amplitude or an interference between two sets of contributions (see the
/// module documentation).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Term {
    left: BTreeSet<Contribution>,
    right: BTreeSet<Contribution>,
}

impl Term {
    /// `|sum of the given contributions|^2`.
    pub fn squared(contributions: &[Contribution]) -> Result<Self> {
        Self::interference(contributions, contributions)
    }

    /// `2 Re[(sum of left) conj(sum of right)]`, or `|sum|^2` if the two sets are equal.
    pub fn interference(left: &[Contribution], right: &[Contribution]) -> Result<Self> {
        if left.is_empty() || right.is_empty() {
            return Err(Error::InvalidInput(
                "a matrix-element term needs at least one contribution on each side".into(),
            ));
        }
        Ok(Self {
            left: left.iter().copied().collect(),
            right: right.iter().copied().collect(),
        })
    }

    /// `|a|^2` if `a == b`, else `2 Re(a conj(b))`.
    pub fn pair(a: Contribution, b: Contribution) -> Self {
        Self {
            left: BTreeSet::from([a]),
            right: BTreeSet::from([b]),
        }
    }

    /// `|HEFT|^2`, the old `GGGHEFT^2==2`.
    pub fn heft_squared() -> Self {
        Self::pair(Contribution::Heft, Contribution::Heft)
    }

    /// `|top loop|^2`, the old `GGGHQCD^2==2`.
    pub fn top_loop_squared() -> Self {
        Self::pair(Contribution::TopLoop, Contribution::TopLoop)
    }

    /// `|EwW + EwZ|^2`, the old `GGGHEW^2==2`.
    pub fn ew_squared() -> Self {
        Self {
            left: BTreeSet::from(EW),
            right: BTreeSet::from(EW),
        }
    }

    /// `2 Re[(EwW + EwZ) conj(HEFT)]`, the old `GGGHEFT^2==1 GGGHEW^2==1`.
    pub fn ew_heft_interference() -> Self {
        Self {
            left: BTreeSet::from(EW),
            right: BTreeSet::from([Contribution::Heft]),
        }
    }

    /// The contributions summed on the left.
    pub fn left(&self) -> &BTreeSet<Contribution> {
        &self.left
    }

    /// The contributions summed on the right (complex conjugated).
    pub fn right(&self) -> &BTreeSet<Contribution> {
        &self.right
    }

    /// Whether both sides are the same set, i.e. the term is a modulus squared.
    pub fn is_square(&self) -> bool {
        self.left == self.right
    }

    /// All contributions the term needs.
    pub fn contributions(&self) -> BTreeSet<Contribution> {
        self.left.union(&self.right).copied().collect()
    }
}

/// The strong coupling to use for a batch.
#[derive(Clone, Copy, Debug)]
pub enum AlphaS<'a> {
    /// The reference value of the [`Parameters`].
    Reference,
    /// One value for all points.
    Constant(f64),
    /// One value per point, in batch order.
    PerPoint(&'a [f64]),
}

impl AlphaS<'_> {
    /// Check the values and the length against a batch of `points` points.
    fn validate(&self, points: usize) -> Result<()> {
        let positive = |value: f64| value > 0.0 && value.is_finite();
        match self {
            AlphaS::Reference => Ok(()),
            AlphaS::Constant(value) if positive(*value) => Ok(()),
            AlphaS::Constant(value) => Err(Error::InvalidInput(format!(
                "the strong coupling must be positive and finite, got {value}"
            ))),
            AlphaS::PerPoint(values) if values.len() != points => {
                Err(Error::InvalidInput(format!(
                    "{} values of the strong coupling were given for {points} points",
                    values.len()
                )))
            }
            AlphaS::PerPoint(values) => match values.iter().position(|value| !positive(*value)) {
                None => Ok(()),
                Some(index) => Err(Error::InvalidInput(format!(
                    "point {index}: the strong coupling must be positive and finite, got {}",
                    values[index]
                ))),
            },
        }
    }

    /// The strong coupling at point `index`.
    #[inline]
    pub(crate) fn value(&self, reference: f64, index: usize) -> f64 {
        match self {
            AlphaS::Reference => reference,
            AlphaS::Constant(value) => *value,
            AlphaS::PerPoint(values) => values[index],
        }
    }

    /// The power of the strong coupling of `contribution`'s prefactor (`aS^(3/2)`, or
    /// `aS^(5/2)` for the two-loop QCD pieces) at point `index`.
    #[inline]
    fn power(&self, contribution: Contribution, reference: f64, index: usize) -> f64 {
        crate::params::alpha_s_power(
            self.value(reference, index),
            contribution.alpha_s_power_halves(),
        )
    }

    /// Check the values and the length against a batch of `points` points (public within
    /// the crate for the QCD evaluator).
    pub(crate) fn check(&self, points: usize) -> Result<()> {
        self.validate(points)
    }
}

/// Check a batch of invariants for an evaluation with `parameters`: finite and physical
/// points, closure within `closure_tolerance`, and the Higgs mass of the parameters.
fn check_batch(
    parameters: &Parameters,
    points: &KinematicsBatch<f64>,
    closure_tolerance: f64,
) -> Result<()> {
    points.check_physical()?;
    let mh2 = parameters.mh2();
    if !((points.mh2 - mh2).abs() <= MH2_TOLERANCE * mh2) {
        return Err(Error::InvalidInput(format!(
            "the batch has mh2 = {} GeV^2 but the parameters have MH^2 = {mh2} GeV^2: \
             a batch must use the Higgs mass of the parameters",
            points.mh2
        )));
    }
    points.check_closure(&closure_tolerance)
}

/// Helicity coefficients of one contribution at one point and the bounds on their
/// binary64 rounding errors. `combination` is the provider's value of the suppressed
/// class ([`FormFactorProvider::outgoing_opposite_combination`]), if any.
fn helicity_data(
    prefactor: &Complex<f64>,
    form_factors: &FormFactors<f64>,
    combination: Option<&Complex<f64>>,
    k: &Mandelstam<f64>,
) -> ([Complex<f64>; 4], [f64; 4]) {
    let tensor = tensor_coefficients(prefactor, form_factors);
    let mut coefficients = helicity_coefficients(&tensor, k);
    // `|re| + |im|` bounds the modulus from above (by at most a factor sqrt(2)) and costs
    // no square root.
    let size = |z: &Complex<f64>| z.re.abs() + z.im.abs();
    let c: [f64; 4] = std::array::from_fn(|i| size(&tensor[i]));
    let (su, ut, tu) = ((k.s / k.u).abs(), (k.u / k.t).abs(), (k.t / k.u).abs());
    let unit = ASSEMBLY_ROUNDINGS * UNIT_ROUNDOFF;
    let mut rounding = [
        unit * su * c[0],
        unit * (su * c[0] + ut * c[1] + tu * c[2] + 2.0 * c[3]),
        unit * ut * c[1],
        unit * tu * c[2],
    ];
    if let Some(combination) = combination {
        coefficients[1] = c_mul(prefactor, combination);
        rounding[1] = unit * size(&coefficients[1]);
    }
    (coefficients, rounding)
}

/// Bounds on the absolute errors of the helicity coefficients `H[class]` of one
/// contribution at one point that follow from bounds `errors` on its form factors:
/// `|delta H_k| <= |prefactor| sum_i |w_ki| e_i`, with the weights of
/// [`helicity_coefficients`]. The class `l1 = l2 = -l4` gets no bound (infinity) when its
/// coefficient comes from the provider's combination, which the form-factor bounds do not
/// cover. The rounding of the coefficients themselves is bounded by [`helicity_data`].
fn class_errors(
    prefactor: &Complex<f64>,
    errors: &[f64; 4],
    combination: bool,
    k: &Mandelstam<f64>,
) -> [f64; 4] {
    let p = prefactor.re.hypot(prefactor.im);
    let (su, ut, tu) = ((k.s / k.u).abs(), (k.u / k.t).abs(), (k.t / k.u).abs());
    // A bound that is not a number (an infinite bound times a vanishing weight or
    // prefactor) is no bound.
    let bound = |x: f64| if x.is_nan() { f64::INFINITY } else { x };
    let outgoing = if combination {
        f64::INFINITY
    } else {
        bound(p * (su * errors[0] + ut * errors[1] + tu * errors[2] + 2.0 * errors[3]))
    };
    [
        bound(p * su * errors[0]),
        outgoing,
        bound(p * ut * errors[1]),
        bound(p * tu * errors[2]),
    ]
}

/// The resolved sides of a term: column indices of an [`AmplitudeBatch`].
struct Sides {
    left: Vec<usize>,
    right: Vec<usize>,
    square: bool,
}

/// One term at one point: value, error bound, scale and the linearised shares of the
/// providers' errors.
struct TermPoint {
    value: f64,
    error: f64,
    scale: f64,
    /// The error bound with every provider error set to zero (rounding only).
    fixed: f64,
    /// `(column, share)`: the part of the error bound proportional to the provider error
    /// of the column, to first order.
    shares: Shares,
}

/// One share per column: inline (without allocation) for up to [`CONTRIBUTION_COUNT`]
/// columns, which is every column a term of an [`AmplitudeBatch`] can have, and on the
/// heap beyond, so that no number of columns can overflow it.
#[derive(Clone, Default)]
struct Shares {
    items: [(usize, f64); CONTRIBUTION_COUNT],
    len: usize,
    spilled: Vec<(usize, f64)>,
}

impl Shares {
    /// Add `share` to the entry of `column`, creating it if needed.
    fn add(&mut self, column: usize, share: f64) {
        match self.items[..self.len]
            .iter_mut()
            .chain(self.spilled.iter_mut())
            .find(|(held, _)| *held == column)
        {
            Some((_, value)) => *value += share,
            None if self.len < CONTRIBUTION_COUNT => {
                self.items[self.len] = (column, share);
                self.len += 1;
            }
            None => self.spilled.push((column, share)),
        }
    }

    fn iter(&self) -> impl Iterator<Item = &(usize, f64)> {
        self.items[..self.len].iter().chain(self.spilled.iter())
    }
}

/// Helicity coefficients (coupling prefactors included) of a set of contributions over a
/// batch of points: the stage between form factors and squared matrix elements. It also
/// holds the providers' error estimates and the rounding bounds of the coefficients, from
/// which [`AmplitudeBatch::estimate`] bounds the error of a term.
#[derive(Clone, Debug)]
pub struct AmplitudeBatch {
    contributions: Vec<Contribution>,
    /// `coefficients[contribution][point]`: `H[class]` of [`helicity_coefficients`].
    coefficients: Vec<Vec<[Complex<f64>; 4]>>,
    /// `errors[contribution][point]`: the provider's relative error in the Gram norm.
    errors: Vec<Vec<f64>>,
    /// `rounding[contribution][point][class]`: bound on the absolute rounding error of
    /// `H[class]`.
    rounding: Vec<Vec<[f64; 4]>>,
    /// `class_errors[contribution]`, for providers that bound their single form factors:
    /// per point and class, the bound on `|delta H[class]|` that follows ([`class_errors`];
    /// infinity where there is none).
    class_errors: Vec<Option<Vec<[f64; 4]>>>,
    /// `s t u` of every point.
    stu: Vec<f64>,
    /// Per point, the relative uncertainty of a `u` reconstructed from `s` and `t`
    /// ([`crate::kinematics::reconstruction_uncertainty`]); `None` when no point has one.
    /// Its effect on every column, [`RECONSTRUCTION_SENSITIVITY`] times it times the
    /// column's modulus, is added to the column's rounding.
    kinematic: Option<Vec<f64>>,
}

/// One contribution's input to [`AmplitudeBatch::build`].
struct ColumnInput<'a> {
    contribution: Contribution,
    form_factors: &'a [FormFactors<f64>],
    combinations: Option<&'a [Complex<f64>]>,
    errors: Option<&'a [f64]>,
    /// Bounds on the absolute errors of the form factors, per point (infinity where the
    /// provider gave none).
    absolute_errors: Option<&'a [[f64; 4]]>,
}

impl AmplitudeBatch {
    /// Build the batch from form factors that were obtained elsewhere (for example
    /// reference numbers): one slice of [`FormFactors`] per listed contribution, each with
    /// one entry per point. The form factors are taken as exact up to binary64 rounding.
    ///
    /// The points are checked as in [`MatrixElement::evaluate`] (physical region, closure
    /// to [`crate::kinematics::DEFAULT_TOLERANCE`], the Higgs mass of `parameters`) and,
    /// like there, the helicity weights are taken at `s = mh2 - t - u`
    /// ([`KinematicsBatch::closed`]); the form factors must be finite.
    pub fn from_form_factors(
        parameters: &Parameters,
        points: &KinematicsBatch<f64>,
        alpha_s: AlphaS<'_>,
        form_factors: &[(Contribution, &[FormFactors<f64>])],
    ) -> Result<Self> {
        let inputs: Vec<ColumnInput<'_>> = form_factors
            .iter()
            .map(|(contribution, values)| ColumnInput {
                contribution: *contribution,
                form_factors: values,
                combinations: None,
                errors: None,
                absolute_errors: None,
            })
            .collect();
        check_batch(parameters, points, DEFAULT_TOLERANCE)?;
        let kinematic = points.reconstruction_uncertainties(parameters.mh2_parts());
        Ok(Self::build(parameters, &points.closed(), alpha_s, &inputs, false)?.with_kinematic(kinematic))
    }

    /// [`Self::from_form_factors`] for form factors with error estimates
    /// ([`EstimatedFormFactors`]), which [`Self::estimate`] propagates to the terms. The
    /// estimates must be non-negative (infinity is accepted).
    pub fn from_estimated_form_factors(
        parameters: &Parameters,
        points: &KinematicsBatch<f64>,
        alpha_s: AlphaS<'_>,
        form_factors: &[(Contribution, &[EstimatedFormFactors<f64>])],
    ) -> Result<Self> {
        let split: Vec<(Contribution, Vec<FormFactors<f64>>, Vec<f64>)> = form_factors
            .iter()
            .map(|(contribution, values)| {
                let errors: Vec<f64> = values.iter().map(|v| v.relative_error).collect();
                if let Some(index) = errors.iter().position(|e| !(*e >= 0.0)) {
                    return Err(Error::InvalidInput(format!(
                        "point {index}: the error estimate of {contribution:?} must be \
                         non-negative, got {}",
                        errors[index]
                    )));
                }
                let values = values.iter().map(|v| v.form_factors.clone()).collect();
                Ok((*contribution, values, errors))
            })
            .collect::<Result<_>>()?;
        let inputs: Vec<ColumnInput<'_>> = split
            .iter()
            .map(|(contribution, values, errors)| ColumnInput {
                contribution: *contribution,
                form_factors: values,
                combinations: None,
                errors: Some(errors),
                absolute_errors: None,
            })
            .collect();
        check_batch(parameters, points, DEFAULT_TOLERANCE)?;
        let kinematic = points.reconstruction_uncertainties(parameters.mh2_parts());
        Ok(Self::build(parameters, &points.closed(), alpha_s, &inputs, false)?.with_kinematic(kinematic))
    }

    /// Build the columns. `points` must have been checked and closed.
    fn build(
        parameters: &Parameters,
        points: &KinematicsBatch<f64>,
        alpha_s: AlphaS<'_>,
        inputs: &[ColumnInput<'_>],
        parallel: bool,
    ) -> Result<Self> {
        alpha_s.validate(points.len())?;
        let n = points.len();
        let mut contributions = Vec::with_capacity(inputs.len());
        let mut coefficients = Vec::with_capacity(inputs.len());
        let mut rounding = Vec::with_capacity(inputs.len());
        let mut errors = Vec::with_capacity(inputs.len());
        let mut class_bounds = Vec::with_capacity(inputs.len());
        for input in inputs {
            let contribution = input.contribution;
            if contributions.contains(&contribution) {
                return Err(Error::InvalidInput(format!(
                    "form factors of {contribution:?} were given twice"
                )));
            }
            let lengths = [
                Some(input.form_factors.len()),
                input.combinations.map(<[_]>::len),
                input.errors.map(<[_]>::len),
                input.absolute_errors.map(<[_]>::len),
            ];
            if lengths.iter().flatten().any(|&length| length != n) {
                return Err(Error::InvalidInput(format!(
                    "{} form factors of {contribution:?} were given for {n} points",
                    input.form_factors.len()
                )));
            }
            check_finite(contribution, input.form_factors, input.combinations)?;
            let stripped = parameters.stripped_prefactor(contribution);
            let reference = parameters.alpha_s();
            let prefactor = |index: usize| {
                let power = alpha_s.power(contribution, reference, index);
                Complex::new(stripped.re * power, stripped.im * power)
            };
            let data = |index: usize| {
                helicity_data(
                    &prefactor(index),
                    &input.form_factors[index],
                    input.combinations.map(|c| &c[index]),
                    &points.get(index),
                )
            };
            class_bounds.push(input.absolute_errors.map(|absolute| {
                (0..n)
                    .map(|index| {
                        class_errors(
                            &prefactor(index),
                            &absolute[index],
                            input.combinations.is_some(),
                            &points.get(index),
                        )
                    })
                    .collect::<Vec<_>>()
            }));
            let (h, r): (Vec<_>, Vec<_>) = if parallel
                && n >= 2 * MIN_PARALLEL_CHUNK
                && rayon::current_thread_index().is_some()
            {
                map_indices(n, MIN_PARALLEL_CHUNK, true, data)
                    .into_iter()
                    .unzip()
            } else {
                let (mut h, mut r) = (Vec::with_capacity(n), Vec::with_capacity(n));
                for index in 0..n {
                    let (coefficients, rounding) = data(index);
                    h.push(coefficients);
                    r.push(rounding);
                }
                (h, r)
            };
            contributions.push(contribution);
            coefficients.push(h);
            rounding.push(r);
            errors.push(input.errors.map_or_else(|| vec![0.0; n], <[f64]>::to_vec));
        }
        let stu = (0..n)
            .map(|index| points.s[index] * points.t[index] * points.u[index])
            .collect();
        Ok(Self {
            contributions,
            coefficients,
            errors,
            rounding,
            class_errors: class_bounds,
            stu,
            kinematic: None,
        })
    }

    /// The batch with the relative uncertainties of reconstructed `u` (one per point, or
    /// `None`) that [`Self::estimate`] propagates.
    fn with_kinematic(mut self, kinematic: Option<Vec<f64>>) -> Self {
        self.kinematic = kinematic;
        self
    }

    /// Number of points.
    pub fn len(&self) -> usize {
        self.stu.len()
    }

    /// Whether the batch holds no point.
    pub fn is_empty(&self) -> bool {
        self.stu.is_empty()
    }

    /// The contributions held, in the order they were requested.
    pub fn contributions(&self) -> &[Contribution] {
        &self.contributions
    }

    fn position(&self, contribution: Contribution) -> Result<usize> {
        self.contributions
            .iter()
            .position(|held| *held == contribution)
            .ok_or_else(|| {
                Error::InvalidInput(format!(
                    "the amplitude batch does not hold the contribution {contribution:?}"
                ))
            })
    }

    /// The helicity coefficients `H[class]` of one contribution at every point, coupling
    /// prefactor included; the squared modulus of a helicity amplitude is
    /// `(s t u / 8) |H[class]|^2`.
    pub fn helicity_coefficients(
        &self,
        contribution: Contribution,
    ) -> Result<&[[Complex<f64>; 4]]> {
        Ok(&self.coefficients[self.position(contribution)?])
    }

    /// The providers' estimates of the relative error of one contribution's amplitude in
    /// the Gram norm, one per point (zero for form factors taken as exact).
    pub fn relative_errors(&self, contribution: Contribution) -> Result<&[f64]> {
        Ok(&self.errors[self.position(contribution)?])
    }

    fn sides(&self, term: &Term) -> Result<Sides> {
        let columns = |set: &BTreeSet<Contribution>| -> Result<Vec<usize>> {
            set.iter().map(|c| self.position(*c)).collect()
        };
        let square = term.is_square();
        Ok(Sides {
            left: columns(&term.left)?,
            right: if square {
                Vec::new()
            } else {
                columns(&term.right)?
            },
            square,
        })
    }

    /// Evaluate one term at every point (in parallel on the current rayon pool when called
    /// from inside one and the batch is large).
    pub fn evaluate(&self, term: &Term, helicity: HelicitySelection) -> Result<Vec<f64>> {
        let sides = self.sides(term)?;
        let parallel = rayon::current_thread_index().is_some();
        Ok(map_indices(
            self.len(),
            MIN_PARALLEL_CHUNK,
            parallel,
            |index| self.term_value(&sides, index, helicity),
        ))
    }

    /// Evaluate one term at every point with the error bound of the module documentation
    /// and the scale it is compared with; `control` supplies the precision target and the
    /// interference floor. Parallel like [`Self::evaluate`].
    pub fn estimate(
        &self,
        term: &Term,
        helicity: HelicitySelection,
        control: &PrecisionControl,
    ) -> Result<TermEvaluation> {
        control.validate()?;
        let sides = self.sides(term)?;
        let parallel = rayon::current_thread_index().is_some();
        let points = map_indices(self.len(), MIN_PARALLEL_CHUNK, parallel, |index| {
            let point = self.term_point(&sides, index, helicity, control.interference_floor);
            (point.value, point.error, point.scale)
        });
        Ok(TermEvaluation::from_points(&points, control.target))
    }

    /// The summed helicity coefficients of a side at a point.
    #[inline]
    fn side_sum(&self, columns: &[usize], index: usize) -> [Complex<f64>; 4] {
        let mut total = self.coefficients[columns[0]][index];
        for &column in &columns[1..] {
            for class in 0..4 {
                total[class] = c_add(&total[class], &self.coefficients[column][index][class]);
            }
        }
        total
    }

    /// `(24/256) stu / 4` for the helicity sum or `(24/256) stu / 8` for one
    /// configuration, and the class of the configuration.
    #[inline]
    fn norm_factor(&self, index: usize, helicity: HelicitySelection) -> (f64, Option<usize>) {
        let average = f64::from(COLOUR_FACTOR) / f64::from(INITIAL_STATE_AVERAGE);
        match helicity {
            HelicitySelection::Summed => (average * self.stu[index] / 4.0, None),
            HelicitySelection::Configuration(configuration) => (
                average * self.stu[index] / 8.0,
                Some(configuration.class() as usize),
            ),
        }
    }

    #[inline]
    fn term_value(&self, sides: &Sides, index: usize, helicity: HelicitySelection) -> f64 {
        let a = self.side_sum(&sides.left, index);
        let b = if sides.square {
            a
        } else {
            self.side_sum(&sides.right, index)
        };
        let (factor, class) = self.norm_factor(index, helicity);
        let weight = if sides.square { 1.0 } else { 2.0 };
        let product = match class {
            None => (0..4).map(|k| re_mul_conj(&a[k], &b[k])).sum::<f64>(),
            Some(k) => re_mul_conj(&a[k], &b[k]),
        };
        weight * factor * product
    }

    /// The value, error bound, scale and provider shares of a term at one point (module
    /// documentation).
    fn term_point(
        &self,
        sides: &Sides,
        index: usize,
        helicity: HelicitySelection,
        interference_floor: f64,
    ) -> TermPoint {
        let value = self.term_value(sides, index, helicity);
        let (factor, class) = self.norm_factor(index, helicity);
        let gram_factor = self.norm_factor(index, HelicitySelection::Summed).0;
        let modulus = |h: &[Complex<f64>; 4]| -> f64 {
            match class {
                None => (factor * h.iter().map(|z| z.norm_squared()).sum::<f64>()).sqrt(),
                Some(k) => factor.sqrt() * h[k].norm_squared().sqrt(),
            }
        };
        // Provider and rounding errors of a column, in the units of the amplitudes. For one
        // configuration the provider error is the smaller of the Gram-norm bound and the
        // bound from the provider's form-factor bounds, if any.
        let column_errors = |column: usize| -> (f64, f64) {
            let h = &self.coefficients[column][index];
            let epsilon = self.errors[column][index];
            let provider = if epsilon == 0.0 {
                0.0
            } else {
                let gram = (gram_factor * h.iter().map(|z| z.norm_squared()).sum::<f64>()).sqrt();
                let in_gram_norm = if gram == 0.0 { 0.0 } else { epsilon * gram };
                match (class, &self.class_errors[column]) {
                    (Some(k), Some(bounds)) => in_gram_norm.min(factor.sqrt() * bounds[index][k]),
                    _ => in_gram_norm,
                }
            };
            let r = &self.rounding[column][index];
            let mut rounding = match class {
                None => (gram_factor * r.iter().map(|x| x * x).sum::<f64>()).sqrt(),
                Some(k) => factor.sqrt() * r[k],
            };
            // a u reconstructed from s and t is uncertain by its rounding (first order)
            if let Some(kinematic) = &self.kinematic
                && kinematic[index] > 0.0
            {
                rounding += RECONSTRUCTION_SENSITIVITY * kinematic[index] * modulus(h);
            }
            (provider, rounding)
        };
        // The provider errors of a side's columns and the sums of provider and rounding
        // errors.
        let side_errors = |columns: &[usize]| -> (Shares, f64, f64) {
            let mut providers = Shares::default();
            let (mut provider_sum, mut rounding_sum) = (0.0, 0.0);
            for &column in columns {
                let (provider, rounding) = column_errors(column);
                providers.add(column, provider);
                provider_sum += provider;
                rounding_sum += rounding;
            }
            (providers, provider_sum, rounding_sum)
        };
        let a = self.side_sum(&sides.left, index);
        let na = modulus(&a);
        let (left_providers, lp, lr) = side_errors(&sides.left);
        let arithmetic = |cs: f64| ASSEMBLY_ROUNDINGS * UNIT_ROUNDOFF * cs;
        let mut shares = Shares::default();
        if sides.square {
            let bound = |e: f64| 2.0 * na * e + e * e;
            let el = lp + lr;
            let cs = na * na;
            let derivative = 2.0 * (na + el);
            for &(column, provider) in left_providers.iter() {
                shares.add(column, provider * derivative);
            }
            TermPoint {
                value,
                error: bound(el) + arithmetic(cs),
                scale: value.abs(),
                fixed: bound(lr) + arithmetic(cs),
                shares,
            }
        } else {
            let b = self.side_sum(&sides.right, index);
            let nb = modulus(&b);
            let (right_providers, rp, rr) = side_errors(&sides.right);
            let bound = |el: f64, er: f64| 2.0 * (na * er + el * nb + el * er);
            let (el, er) = (lp + lr, rp + rr);
            let cs = 2.0 * na * nb;
            let (dl, dr) = (2.0 * (nb + er), 2.0 * (na + el));
            for &(column, provider) in left_providers.iter() {
                shares.add(column, provider * dl);
            }
            for &(column, provider) in right_providers.iter() {
                shares.add(column, provider * dr);
            }
            TermPoint {
                value,
                error: bound(el, er) + arithmetic(cs),
                scale: value.abs().max(interference_floor * cs),
                fixed: bound(lr, rr) + arithmetic(cs),
                shares,
            }
        }
    }
}

/// Check that form factors (and class combinations) are finite; the error names the
/// contribution and the point.
fn check_finite(
    contribution: Contribution,
    form_factors: &[FormFactors<f64>],
    combinations: Option<&[Complex<f64>]>,
) -> Result<()> {
    for (index, values) in form_factors.iter().enumerate() {
        if let Some(message) = non_finite(values, combinations.map(|c| &c[index])) {
            return Err(Error::Accuracy(format!(
                "the provider of {contribution:?} returned {message} at point {index}"
            )));
        }
    }
    Ok(())
}

/// A description of the first non-finite component, if any.
fn non_finite(values: &FormFactors<f64>, combination: Option<&Complex<f64>>) -> Option<String> {
    for (i, z) in values.values.iter().enumerate() {
        if !(is_finite_value(&z.re) && is_finite_value(&z.im)) {
            return Some(format!("a non-finite form factor F{} = {z}", i + 1));
        }
    }
    match combination {
        Some(z) if !(z.re.is_finite() && z.im.is_finite()) => Some(format!(
            "a non-finite combination of the class l1 = l2 = -l4, {z}"
        )),
        _ => None,
    }
}

/// One term evaluated over a batch, with error estimates.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct TermEvaluation {
    /// The value at every point (NaN where a contribution of the term failed).
    pub values: Vec<f64>,
    /// The estimated bound on the absolute error at every point (infinite where a
    /// contribution failed).
    pub errors: Vec<f64>,
    /// The magnitude that the error is compared with: `|value|` for a squared amplitude,
    /// `max(|value|, eta * 2 ||A^L|| ||A^R||)` for an interference (module documentation).
    pub scales: Vec<f64>,
    /// Whether `errors[i] <= target * scales[i]`.
    pub target_met: Vec<bool>,
}

impl TermEvaluation {
    /// From `(value, error, scale)` per point (the parts of a [`TermPoint`] that are kept;
    /// collecting whole term points would move several times the memory).
    fn from_points(points: &[(f64, f64, f64)], target: f64) -> Self {
        Self {
            values: points.iter().map(|p| p.0).collect(),
            errors: points.iter().map(|p| p.1).collect(),
            scales: points.iter().map(|p| p.2).collect(),
            target_met: points.iter().map(|p| p.1 <= target * p.2).collect(),
        }
    }

    /// `errors[i] / scales[i]` (zero where both vanish).
    pub fn relative_errors(&self) -> Vec<f64> {
        self.errors
            .iter()
            .zip(&self.scales)
            .map(|(&e, &s)| if e == 0.0 { 0.0 } else { e / s })
            .collect()
    }
}

/// Settings of the precision control of [`MatrixElement`] (module documentation).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PrecisionControl {
    /// Relative precision requested on every term at every point (default
    /// [`DEFAULT_PRECISION_TARGET`]).
    pub target: f64,
    /// `eta`: an interference is measured relative to at least `eta` times its
    /// Cauchy-Schwarz bound `2 ||A^L|| ||A^R||` (default [`DEFAULT_INTERFERENCE_FLOOR`]).
    pub interference_floor: f64,
    /// The tolerance of the first request to every provider, as a fraction of `target`
    /// (default 0.25: room for two contributions in a sum and for an interference down to
    /// half its Cauchy-Schwarz bound).
    pub initial_share: f64,
    /// Re-requests aim at `safety * target`, so that a re-requested point does not end
    /// just above the target (default 0.5).
    pub safety: f64,
    /// The smallest tolerance asked from a provider, in the first request and in every
    /// re-request (default 1e-15). The top loop cannot return binary64 form factors with
    /// an estimate much below about `4e-16` (the rounding of its output); a smaller
    /// tolerance is answered with that estimate, without further escalation.
    pub tolerance_floor: f64,
    /// The largest number of re-request rounds (default 4).
    pub max_rerequests: usize,
}

impl Default for PrecisionControl {
    fn default() -> Self {
        Self {
            target: DEFAULT_PRECISION_TARGET,
            interference_floor: DEFAULT_INTERFERENCE_FLOOR,
            initial_share: 0.25,
            safety: 0.5,
            tolerance_floor: 1e-15,
            max_rerequests: 4,
        }
    }
}

impl PrecisionControl {
    /// Check the settings: `target`, `initial_share` and `tolerance_floor` finite and
    /// positive, `interference_floor` and `safety` in `(0, 1]`.
    pub fn validate(&self) -> Result<()> {
        let positive = |name: &str, value: f64| {
            if value > 0.0 && value.is_finite() {
                Ok(())
            } else {
                Err(Error::InvalidInput(format!(
                    "the precision setting {name} must be positive and finite, got {value}"
                )))
            }
        };
        let fraction = |name: &str, value: f64| {
            if value > 0.0 && value <= 1.0 {
                Ok(())
            } else {
                Err(Error::InvalidInput(format!(
                    "the precision setting {name} must lie in (0, 1], got {value}"
                )))
            }
        };
        positive("target", self.target)?;
        positive("initial_share", self.initial_share)?;
        positive("tolerance_floor", self.tolerance_floor)?;
        fraction("interference_floor", self.interference_floor)?;
        fraction("safety", self.safety)
    }
}

/// A point at which a term could not be evaluated.
#[derive(Debug)]
pub struct PointFailure {
    /// The contribution whose provider failed, or `None` for a term value that is not
    /// finite.
    pub contribution: Option<Contribution>,
    /// What went wrong; the message names the contribution and the point.
    pub error: Error,
}

/// A re-request that failed; the previous value of the point was kept.
#[derive(Debug)]
pub struct EscalationFailure {
    /// The point, in batch order.
    pub point: usize,
    /// The contribution that was asked again.
    pub contribution: Contribution,
    /// The provider's error, with its original variant and a prefix naming the
    /// contribution and the point. When the whole re-request call failed, every point of
    /// that call shares the one error, prefixed with the contribution and the number of
    /// points.
    pub error: Arc<Error>,
}

/// The re-requests of one round of the escalation.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct RerequestRound {
    /// Number of points asked again, per contribution.
    pub points: BTreeMap<Contribution, usize>,
    /// Number of those that failed or returned unusable values, per contribution.
    pub failed: BTreeMap<Contribution, usize>,
}

/// What the precision control did with one contribution.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ContributionReport {
    /// The provider's final error estimate at every point (NaN where it failed).
    pub relative_errors: Vec<f64>,
    /// The last tolerance asked at every point.
    pub tolerances: Vec<f64>,
    /// How many times every point was asked again.
    pub rerequests: Vec<u32>,
}

/// Result of [`MatrixElement::evaluate_detailed`]: the terms with per-point error
/// estimates, flags and the record of the escalation.
#[derive(Debug)]
pub struct DetailedEvaluation {
    /// One entry per requested term, in order.
    pub terms: Vec<TermEvaluation>,
    /// Whether every term met the precision target at the point (false at failures).
    pub target_met: Vec<bool>,
    /// The first failure at every point, if any.
    pub failures: Vec<Option<PointFailure>>,
    /// Per contribution: final estimates, last tolerances and re-request counts.
    pub contributions: BTreeMap<Contribution, ContributionReport>,
    /// The re-request rounds that took place.
    pub rounds: Vec<RerequestRound>,
    /// Re-requests that failed (the points kept their previous values).
    pub escalation_failures: Vec<EscalationFailure>,
    /// The precision target that applied.
    pub precision_target: f64,
}

impl DetailedEvaluation {
    /// Number of points.
    pub fn len(&self) -> usize {
        self.target_met.len()
    }

    /// Whether the batch was empty.
    pub fn is_empty(&self) -> bool {
        self.target_met.is_empty()
    }

    /// Whether every term met the target at every point.
    pub fn all_met(&self) -> bool {
        self.target_met.iter().all(|&met| met)
    }

    /// Total number of point re-requests over all rounds and contributions.
    pub fn rerequested_points(&self) -> usize {
        self.rounds
            .iter()
            .flat_map(|round| round.points.values())
            .sum()
    }

    /// The values of every term (one vector per term), or the first failure.
    pub fn into_values(self) -> Result<Vec<Vec<f64>>> {
        if let Some(failure) = self.failures.into_iter().flatten().next() {
            return Err(failure.error);
        }
        Ok(self.terms.into_iter().map(|term| term.values).collect())
    }
}

/// Prefix an error with the contribution and the point it concerns.
fn locate(error: Error, contribution: Contribution, index: usize) -> Error {
    prefix_error(error, format_args!("{contribution:?} at point {index}"))
}

/// How a [`MatrixElement`] uses threads.
#[derive(Clone)]
enum Threads {
    /// Everything on the calling thread.
    Calling,
    /// A private pool, started on first use and shared by clones.
    Private {
        count: usize,
        pool: Arc<OnceLock<std::result::Result<rayon::ThreadPool, String>>>,
    },
    /// A pool supplied by the caller.
    Shared(Arc<rayon::ThreadPool>),
}

/// State of one evaluation with precision control.
struct Run<'a> {
    engine: &'a MatrixElement,
    /// The checked batch, closed ([`KinematicsBatch::closed`]).
    points: Cow<'a, KinematicsBatch<f64>>,
    alpha_s: AlphaS<'a>,
    parallel: bool,
    batch: AmplitudeBatch,
    /// Per column and point: the current best form factors.
    form_factors: Vec<Vec<FormFactors<f64>>>,
    /// Per column and point: the last tolerance asked.
    tolerance: Vec<Vec<f64>>,
    /// Per column and point: no further re-request (stagnation, failure or floor).
    exhausted: Vec<Vec<bool>>,
    /// Per column and point: the first request failed.
    failed: Vec<Vec<bool>>,
    /// Per column and point: the number of re-requests.
    rerequests: Vec<Vec<u32>>,
    /// The terms at every point (filled by `escalate`).
    terms: Vec<TermEvaluation>,
    failures: Vec<Option<PointFailure>>,
    rounds: Vec<RerequestRound>,
    escalation_failures: Vec<EscalationFailure>,
}

/// The matrix-element evaluator: parameters, one form-factor provider per contribution,
/// the precision control and the thread setting (module documentation).
///
/// [`MatrixElement::new`] registers the built-in HEFT and top-loop providers; the
/// electroweak providers are registered with [`Self::with_provider`], which also replaces
/// a built-in one, and [`Self::without_provider`] removes one.
#[derive(Clone)]
pub struct MatrixElement {
    parameters: Parameters,
    providers: BTreeMap<Contribution, Arc<dyn FormFactorProvider>>,
    precision: PrecisionControl,
    closure_tolerance: f64,
    threads: Threads,
}

impl std::fmt::Debug for MatrixElement {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("MatrixElement")
            .field("parameters", &self.parameters)
            .field("providers", &self.providers.keys().collect::<Vec<_>>())
            .field("precision", &self.precision)
            .field("closure_tolerance", &self.closure_tolerance)
            .field("threads", &self.threads())
            .finish()
    }
}

impl MatrixElement {
    /// An evaluator with the HEFT provider ([`HeftFormFactors`]), the top-loop provider
    /// ([`TopLoopProvider`], top mass `MT` of the parameters) and the bottom-loop provider
    /// (the same with the bottom mass `MB`) registered, placeholders for the two-loop QCD
    /// pieces, which this evaluator does not compute (the QCD evaluator does,
    /// [`crate::qcd::provider::TwoLoopPlaceholder`]), the default [`PrecisionControl`],
    /// and evaluation on the calling thread. Nothing expensive happens here: the top-loop
    /// kernels are built on first use.
    pub fn new(parameters: Parameters) -> Self {
        let mut providers: BTreeMap<Contribution, Arc<dyn FormFactorProvider>> = BTreeMap::new();
        providers.insert(Contribution::Heft, Arc::new(HeftFormFactors));
        providers.insert(
            Contribution::TopLoop,
            Arc::new(TopLoopProvider::new(&parameters)),
        );
        providers.insert(
            Contribution::BottomLoop,
            Arc::new(TopLoopProvider::bottom(&parameters)),
        );
        for contribution in Contribution::QCD_TWO_LOOP {
            providers.insert(
                contribution,
                Arc::new(crate::qcd::provider::TwoLoopPlaceholder),
            );
        }
        Self {
            parameters,
            providers,
            precision: PrecisionControl::default(),
            closure_tolerance: DEFAULT_TOLERANCE,
            threads: Threads::Calling,
        }
    }

    /// Register (or replace) the provider of one contribution.
    pub fn with_provider(
        mut self,
        contribution: Contribution,
        provider: Arc<dyn FormFactorProvider>,
    ) -> Self {
        self.providers.insert(contribution, provider);
        self
    }

    /// Remove the provider of one contribution (built-in or registered).
    pub fn without_provider(mut self, contribution: Contribution) -> Self {
        self.providers.remove(&contribution);
        self
    }

    /// Register (or replace) the provider of one contribution in place.
    pub fn set_provider(
        &mut self,
        contribution: Contribution,
        provider: Arc<dyn FormFactorProvider>,
    ) {
        self.providers.insert(contribution, provider);
    }

    /// Remove the provider of one contribution in place and return it.
    pub fn remove_provider(
        &mut self,
        contribution: Contribution,
    ) -> Option<Arc<dyn FormFactorProvider>> {
        self.providers.remove(&contribution)
    }

    /// Whether a provider is registered for the contribution.
    pub fn has_provider(&self, contribution: Contribution) -> bool {
        self.providers.contains_key(&contribution)
    }

    /// The provider registered for the contribution.
    pub fn provider(&self, contribution: Contribution) -> Option<&Arc<dyn FormFactorProvider>> {
        self.providers.get(&contribution)
    }

    /// The parameters.
    pub fn parameters(&self) -> &Parameters {
        &self.parameters
    }

    /// Mutable access to the parameters, e.g. to change the reference strong coupling.
    /// Providers are not informed: they own the masses they were built with.
    pub fn parameters_mut(&mut self) -> &mut Parameters {
        &mut self.parameters
    }

    /// The same evaluator with another precision target (module documentation); it must
    /// be positive and finite.
    pub fn with_precision_target(mut self, target: f64) -> Result<Self> {
        self.set_precision_target(target)?;
        Ok(self)
    }

    /// Change the precision target in place.
    pub fn set_precision_target(&mut self, target: f64) -> Result<()> {
        let control = PrecisionControl {
            target,
            ..self.precision
        };
        control.validate()?;
        self.precision = control;
        Ok(())
    }

    /// The precision target.
    pub fn precision_target(&self) -> f64 {
        self.precision.target
    }

    /// The same evaluator with other precision settings ([`PrecisionControl::validate`]).
    pub fn with_precision_control(mut self, control: PrecisionControl) -> Result<Self> {
        control.validate()?;
        self.precision = control;
        Ok(self)
    }

    /// The precision settings.
    pub fn precision_control(&self) -> &PrecisionControl {
        &self.precision
    }

    /// The same evaluator with another relative closure tolerance for the
    /// invariant-based entry points (positive and finite).
    pub fn with_closure_tolerance(mut self, tolerance: f64) -> Result<Self> {
        if !(tolerance > 0.0 && tolerance.is_finite()) {
            return Err(Error::InvalidInput(format!(
                "the closure tolerance must be positive and finite, got {tolerance}"
            )));
        }
        self.closure_tolerance = tolerance;
        Ok(self)
    }

    /// The relative closure tolerance `|s + t + u - mh2| / s` of the invariant-based entry
    /// points.
    pub fn closure_tolerance(&self) -> f64 {
        self.closure_tolerance
    }

    /// The input checks of the module documentation on a batch of invariants, with the
    /// relative closure tolerance `closure_tolerance`: finite physical points, the Higgs
    /// mass of the parameters, and `s + t + u = mh2`.
    pub(crate) fn check_points(&self, points: &KinematicsBatch<f64>, closure_tolerance: f64) -> Result<()> {
        check_batch(&self.parameters, points, closure_tolerance)
    }

    /// The same evaluator with `threads` worker threads: 1 evaluates on the calling thread
    /// (the default); more starts a private rayon pool of that size on first use, shared
    /// by the clones of this evaluator. Batches of fewer than [`MIN_PARALLEL_BATCH`]
    /// points always run on the calling thread. Zero is an error. On a platform without
    /// threads ([`crate::platform::THREADS`]) every number is taken as 1.
    pub fn with_threads(mut self, threads: usize) -> Result<Self> {
        self.set_threads(threads)?;
        Ok(self)
    }

    /// Change the number of threads in place (see [`Self::with_threads`]).
    pub fn set_threads(&mut self, threads: usize) -> Result<()> {
        self.threads = match crate::platform::threads(threads) {
            0 => {
                return Err(Error::InvalidInput(
                    "a matrix-element evaluator needs at least one thread".into(),
                ));
            }
            1 => Threads::Calling,
            count => Threads::Private {
                count,
                pool: Arc::new(OnceLock::new()),
            },
        };
        Ok(())
    }

    /// The same evaluator running on a rayon pool supplied by the caller (for batches of
    /// at least [`MIN_PARALLEL_BATCH`] points).
    pub fn with_thread_pool(mut self, pool: Arc<rayon::ThreadPool>) -> Self {
        self.threads = Threads::Shared(pool);
        self
    }

    /// The number of threads an evaluation may use.
    pub fn threads(&self) -> usize {
        match &self.threads {
            Threads::Calling => 1,
            Threads::Private { count, .. } => *count,
            Threads::Shared(pool) => pool.current_num_threads(),
        }
    }

    /// Run `work` for a batch of `n` points that calls the providers of `contributions`:
    /// in the pool for large batches, else on the calling thread, marked serial for the
    /// providers ([`provider_may_parallelise`]). A provider that claims the calling thread
    /// ([`FormFactorProvider::claim_calling_thread`]) keeps the work on it (or refuses it
    /// with its error). The flag tells `work` whether it runs in the pool.
    fn install<R: Send>(
        &self,
        n: usize,
        contributions: &[Contribution],
        work: impl FnOnce(bool) -> R + Send,
    ) -> Result<R> {
        let mut pinned = false;
        for contribution in contributions {
            if let Some(provider) = self.providers.get(contribution) {
                pinned |= provider.claim_calling_thread()?;
            }
        }
        let pool = match &self.threads {
            _ if pinned || n < MIN_PARALLEL_BATCH => None,
            Threads::Calling => None,
            Threads::Private { count, pool } => Some(
                pool.get_or_init(|| {
                    rayon::ThreadPoolBuilder::new()
                        .num_threads(*count)
                        .thread_name(|index| format!("pp_hj-{index}"))
                        .build()
                        .map_err(|error| error.to_string())
                })
                .as_ref()
                .map_err(|message| {
                    Error::Unsupported(format!("cannot start a pool of {count} threads: {message}"))
                })?,
            ),
            Threads::Shared(pool) => Some(pool.as_ref()),
        };
        Ok(match pool {
            None => {
                let _scope = SerialScope::enter(true);
                work(false)
            }
            Some(pool) => {
                // the monitor of the calling thread goes with the work ([`crate::progress`])
                let monitor = crate::progress::current();
                pool.install(|| {
                    // The pool may run this on the calling thread, which can carry the mark of
                    // an enclosing serial evaluation.
                    let _scope = SerialScope::enter(false);
                    crate::progress::scoped(monitor.as_ref(), || work(true))
                })
            }
        })
    }

    fn provider_of(&self, contribution: Contribution) -> Result<&Arc<dyn FormFactorProvider>> {
        self.providers.get(&contribution).ok_or_else(|| {
            Error::Unsupported(format!(
                "no form-factor provider is registered for {contribution:?}"
            ))
        })
    }

    /// The form factors of one contribution over a batch, from its provider's
    /// [`FormFactorProvider::form_factors`] (no precision control). They must be finite.
    ///
    /// The points are checked and closed as in [`Self::evaluate`] (module documentation):
    /// the provider sees `(mh2, t, u)` with `s = mh2 - t - u`, the point that
    /// [`AmplitudeBatch::from_form_factors`] and every other evaluation route use.
    pub fn form_factors(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
    ) -> Result<Vec<FormFactors<f64>>> {
        let provider = self.provider_of(contribution)?;
        check_batch(&self.parameters, points, self.closure_tolerance)?;
        let points = points.closed();
        let points = points.as_ref();
        let values = self.install(points.len(), &[contribution], |_| {
            provider.form_factors(contribution, points)
        })??;
        if values.len() != points.len() {
            return Err(Error::InvalidInput(format!(
                "the provider of {contribution:?} returned {} form factors for {} points",
                values.len(),
                points.len()
            )));
        }
        check_finite(contribution, &values, None)?;
        Ok(values)
    }

    /// The provider's combination of the suppressed class, checked.
    fn combinations(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
    ) -> Result<Option<Vec<Complex<f64>>>> {
        let provider = self.provider_of(contribution)?;
        match provider.outgoing_opposite_combination(contribution, points) {
            None => Ok(None),
            Some(Err(error)) => Err(error),
            Some(Ok(values)) if values.len() != points.len() => Err(Error::InvalidInput(format!(
                "the provider of {contribution:?} returned {} class combinations for {} points",
                values.len(),
                points.len()
            ))),
            Some(Ok(values)) => Ok(Some(values)),
        }
    }

    /// Ask the providers of the listed contributions for their form factors
    /// ([`FormFactorProvider::form_factors`], no precision control) and convert them into
    /// helicity coefficients. The points are checked and closed as in [`Self::evaluate`].
    pub fn amplitudes(
        &self,
        contributions: &[Contribution],
        points: &KinematicsBatch<f64>,
        alpha_s: AlphaS<'_>,
    ) -> Result<AmplitudeBatch> {
        check_batch(&self.parameters, points, self.closure_tolerance)?;
        alpha_s.validate(points.len())?;
        let kinematic = points.reconstruction_uncertainties(self.parameters.mh2_parts());
        let points = points.closed();
        let unique: BTreeSet<Contribution> = contributions.iter().copied().collect();
        let mut data = Vec::with_capacity(unique.len());
        for &contribution in &unique {
            let values = self.form_factors(contribution, &points)?;
            let combinations = self.combinations(contribution, &points)?;
            data.push((contribution, values, combinations));
        }
        let inputs: Vec<ColumnInput<'_>> = data
            .iter()
            .map(|(contribution, values, combinations)| ColumnInput {
                contribution: *contribution,
                form_factors: values,
                combinations: combinations.as_deref(),
                errors: None,
                absolute_errors: None,
            })
            .collect();
        self.install(points.len(), &[], |parallel| {
            AmplitudeBatch::build(&self.parameters, &points, alpha_s, &inputs, parallel)
                .map(|batch| batch.with_kinematic(kinematic.clone()))
        })?
    }

    /// Evaluate several terms over a batch of invariants to the precision target. The
    /// providers are called once per contribution for the batch, plus the re-requests of
    /// the escalation. Returns one vector per term. Points that miss the target keep their
    /// best values ([`Self::evaluate_detailed`] flags them); a point at which a provider
    /// fails, or a term value that is not finite, is an error naming it.
    pub fn evaluate(
        &self,
        terms: &[Term],
        points: &KinematicsBatch<f64>,
        alpha_s: AlphaS<'_>,
        helicity: HelicitySelection,
    ) -> Result<Vec<Vec<f64>>> {
        self.evaluate_detailed(terms, points, alpha_s, helicity)?
            .into_values()
    }

    /// [`Self::evaluate`] with per-point error estimates, flags and the record of the
    /// escalation. Errors concern the input (unphysical or inconsistent points, a missing
    /// provider, malformed provider output); failures at single points are reported in
    /// [`DetailedEvaluation::failures`].
    pub fn evaluate_detailed(
        &self,
        terms: &[Term],
        points: &KinematicsBatch<f64>,
        alpha_s: AlphaS<'_>,
        helicity: HelicitySelection,
    ) -> Result<DetailedEvaluation> {
        self.evaluate_checked(terms, points, alpha_s, helicity, self.closure_tolerance, true)
            .map(|(detailed, _)| detailed)
    }

    /// `invariants`: the points were given as invariants, whose `u` may have been
    /// reconstructed from `s` and `t` (its uncertainty is then propagated); for momenta
    /// `t` and `u` are the stable products of the momenta.
    fn evaluate_checked<'a>(
        &'a self,
        terms: &[Term],
        points: &'a KinematicsBatch<f64>,
        alpha_s: AlphaS<'a>,
        helicity: HelicitySelection,
        closure_tolerance: f64,
        invariants: bool,
    ) -> Result<(DetailedEvaluation, Run<'a>)> {
        check_batch(&self.parameters, points, closure_tolerance)?;
        let kinematic = if invariants {
            points.reconstruction_uncertainties(self.parameters.mh2_parts())
        } else {
            None
        };
        alpha_s.validate(points.len())?;
        let needed: BTreeSet<Contribution> = terms.iter().flat_map(Term::contributions).collect();
        for &contribution in &needed {
            self.provider_of(contribution)?;
        }
        let needed: Vec<Contribution> = needed.into_iter().collect();
        // One point for every provider and the assembly: (mh2, t, u).
        let points = points.closed();
        self.install(points.len(), &needed, |parallel| -> Result<_> {
            let mut run = Run::start(self, points, alpha_s, &needed, parallel)?;
            if kinematic.is_some() {
                run.batch.kinematic = kinematic.clone();
            }
            let sides: Vec<Sides> = terms
                .iter()
                .map(|term| run.batch.sides(term))
                .collect::<Result<_>>()?;
            run.escalate(&sides, helicity);
            // a cancellation during the re-requests ends the call (nothing partial)
            crate::progress::check()?;
            let detailed = run.finish(&sides);
            Ok((detailed, run))
        })?
    }

    /// [`Self::evaluate`] for a batch of momenta, which are validated with the relative
    /// `tolerance` of [`crate::kinematics::PhaseSpacePoint::validate`]. The squared Higgs
    /// mass is the one of the parameters; the closure of the invariants is then checked to
    /// `max(closure_tolerance, 16 tolerance)`, which validated momenta satisfy.
    pub fn evaluate_momenta(
        &self,
        terms: &[Term],
        momenta: &MomentumBatch<f64>,
        alpha_s: AlphaS<'_>,
        helicity: HelicitySelection,
        tolerance: f64,
    ) -> Result<Vec<Vec<f64>>> {
        self.evaluate_momenta_detailed(terms, momenta, alpha_s, helicity, tolerance)?
            .into_values()
    }

    /// [`Self::evaluate_detailed`] for a batch of momenta (see [`Self::evaluate_momenta`]).
    pub fn evaluate_momenta_detailed(
        &self,
        terms: &[Term],
        momenta: &MomentumBatch<f64>,
        alpha_s: AlphaS<'_>,
        helicity: HelicitySelection,
        tolerance: f64,
    ) -> Result<DetailedEvaluation> {
        let points = momenta.mandelstam(&self.parameters.mh2(), &tolerance)?;
        let closure = self.closure_tolerance.max(16.0 * tolerance);
        self.evaluate_checked(terms, &points, alpha_s, helicity, closure, false)
            .map(|(detailed, _)| detailed)
    }

    /// One term at one point.
    pub fn evaluate_point(
        &self,
        term: &Term,
        point: &Mandelstam<f64>,
        alpha_s: AlphaS<'_>,
        helicity: HelicitySelection,
    ) -> Result<f64> {
        let mut batch = KinematicsBatch::new(point.mh2);
        batch.push(point)?;
        let values = self.evaluate(std::slice::from_ref(term), &batch, alpha_s, helicity)?;
        Ok(values[0][0])
    }

    /// The colour-stripped complex helicity amplitudes `A(l1, l2, l4)` of the coherent sum
    /// of the listed contributions at every point, indexed by
    /// [`HelicityConfiguration::index`]. The full amplitude is `f^{abc} A`; phases follow
    /// the HELAS polarisation vectors of [`crate::tensor`] for the given momenta.
    ///
    /// Like every evaluation, the amplitudes belong to the closed point `(mh2, t, u)`
    /// (module documentation): their moduli are `sqrt(s t u / 8) |H[class]|` there, so that
    /// `(24/256) |A_h|^2` equals the per-helicity value of [`Self::evaluate_momenta`] to
    /// rounding when both use the same form factors, also for momenta whose invariants
    /// are closed only to the validation tolerance. The phase of each amplitude is that of
    /// its tensor structure built from the momenta.
    ///
    /// The form factors are those that meet the precision target on the helicity-summed
    /// `|sum A|^2` of the listed contributions; the suppressed class `l1 = l2 = -l4` uses
    /// the providers' combination where available (module documentation). Since the
    /// target applies to the helicity sum only, a suppressed configuration is accurate to
    /// about the target times the summed value, not the target times itself; there
    /// [`Self::evaluate_momenta`] with [`HelicitySelection::Configuration`], which
    /// re-requests more precise form factors where that configuration needs them, can
    /// differ from `(24/256) |A_h|^2` by much more than rounding relative to the
    /// configuration's own value (measured: agreement to 7e-16 where a configuration
    /// carries more than 1e-3 of the sum, but a relative difference of 4.7e2 for a strongly
    /// suppressed `+--` at a collinear point, a negligible part of the sum). A point at
    /// which a provider fails is an error naming it.
    pub fn helicity_amplitudes(
        &self,
        contributions: &[Contribution],
        momenta: &MomentumBatch<f64>,
        alpha_s: AlphaS<'_>,
        tolerance: f64,
    ) -> Result<Vec<[Complex<f64>; 8]>> {
        if contributions.is_empty() {
            return Err(Error::InvalidInput(
                "helicity amplitudes need at least one contribution".into(),
            ));
        }
        let points = momenta.mandelstam(&self.parameters.mh2(), &tolerance)?;
        let closure = self.closure_tolerance.max(16.0 * tolerance);
        let term = Term::squared(contributions)?;
        let (detailed, run) = self.evaluate_checked(
            std::slice::from_ref(&term),
            &points,
            alpha_s,
            HelicitySelection::Summed,
            closure,
            false,
        )?;
        if let Some(failure) = detailed.failures.into_iter().flatten().next() {
            return Err(failure.error);
        }
        let columns: Vec<usize> = (0..run.batch.contributions.len()).collect();
        // The closed point of the evaluation (module documentation).
        let points = &run.points;
        self.install(points.len(), &[], |parallel| {
            map_indices(
                points.len(),
                MIN_PARALLEL_CHUNK_AMPLITUDES,
                parallel,
                |index| {
                    let total = run.batch.side_sum(&columns, index);
                    let k = points.get(index);
                    let structures = helicity_amplitudes(&momenta.get(index), &k)
                        .map_err(|error| at_point(index, error))?;
                    // The structure that carries each class and its weight.
                    let pivots = [
                        (0, k.s / k.u),
                        (0, k.s / k.u),
                        (1, k.u / k.t),
                        (2, k.t / k.u),
                    ];
                    Ok(std::array::from_fn(|h| {
                        let configuration = HelicityConfiguration::ALL[h];
                        let class = configuration.class() as usize;
                        let (pivot, weight) = pivots[class];
                        let s = &structures.structures(configuration)[pivot];
                        // |S_pivot / weight| is sqrt(stu/8) for closed momenta; fix it to
                        // that of the closed point, keeping the phase.
                        let unit = Complex::new(s.re / weight, s.im / weight);
                        let modulus = unit.norm_squared().sqrt();
                        let closed = (k.s * k.t * k.u / 8.0).sqrt();
                        let ratio = closed / modulus;
                        let scaled = if ratio.is_finite() && ratio > 0.0 {
                            Complex::new(unit.re * ratio, unit.im * ratio)
                        } else {
                            unit
                        };
                        c_mul(&scaled, &total[class])
                    }))
                },
            )
            .into_iter()
            .collect()
        })?
    }
}

impl<'a> Run<'a> {
    /// The first request to every provider and the conversion into helicity coefficients.
    fn start(
        engine: &'a MatrixElement,
        points: Cow<'a, KinematicsBatch<f64>>,
        alpha_s: AlphaS<'a>,
        contributions: &[Contribution],
        parallel: bool,
    ) -> Result<Self> {
        let n = points.len();
        let control = engine.precision;
        let initial = (control.initial_share * control.target).max(control.tolerance_floor);
        let mut failures: Vec<Option<PointFailure>> = (0..n).map(|_| None).collect();
        let mut columns = Vec::with_capacity(contributions.len());
        let mut failed = Vec::with_capacity(contributions.len());
        let mut errors = Vec::with_capacity(contributions.len());
        let mut combinations = Vec::with_capacity(contributions.len());
        let mut bounds: Vec<Option<Vec<[f64; 4]>>> = Vec::with_capacity(contributions.len());
        for &contribution in contributions {
            let provider = engine.provider_of(contribution)?;
            let tolerance = vec![initial; n];
            let results = ask(provider.as_ref(), contribution, &points, &tolerance)?;
            let mut combination = engine.combinations(contribution, &points)?;
            let zero = Complex::new(0.0, 0.0);
            let mut values = Vec::with_capacity(n);
            let mut estimates = Vec::with_capacity(n);
            let mut column_failed = vec![false; n];
            let mut column_bounds: Option<Vec<[f64; 4]>> = None;
            for (index, result) in results.enumerate() {
                let checked = result.and_then(|answer| {
                    validate_estimate(&answer, combination.as_ref().map(|c| &c[index]))
                        .map(|()| answer)
                });
                match checked {
                    Ok((estimated, bounds)) => {
                        estimates.push(estimated.relative_error);
                        values.push(estimated.form_factors);
                        if let Some(absolute) = bounds {
                            column_bounds.get_or_insert_with(|| vec![[f64::INFINITY; 4]; n])
                                [index] = absolute;
                        }
                    }
                    Err(error) => {
                        column_failed[index] = true;
                        estimates.push(f64::NAN);
                        values.push(FormFactors { values: [zero; 4] });
                        if let Some(combination) = combination.as_mut() {
                            combination[index] = zero;
                        }
                        if failures[index].is_none() {
                            failures[index] = Some(PointFailure {
                                contribution: Some(contribution),
                                error: locate(error, contribution, index),
                            });
                        }
                    }
                }
            }
            columns.push((contribution, values));
            failed.push(column_failed);
            errors.push(estimates);
            combinations.push(combination);
            bounds.push(column_bounds);
        }
        // Failed points enter the batch with zero form factors and zero error; the terms
        // that need them are reported as failures.
        let clean: Vec<Vec<f64>> = errors
            .iter()
            .map(|column| {
                column
                    .iter()
                    .map(|e| if e.is_nan() { 0.0 } else { *e })
                    .collect()
            })
            .collect();
        let inputs: Vec<ColumnInput<'_>> = columns
            .iter()
            .zip(&combinations)
            .zip(&clean)
            .zip(&bounds)
            .map(
                |((((contribution, values), combination), errors), bounds)| ColumnInput {
                    contribution: *contribution,
                    form_factors: values,
                    combinations: combination.as_deref(),
                    errors: Some(errors),
                    absolute_errors: bounds.as_deref(),
                },
            )
            .collect();
        let batch = AmplitudeBatch::build(&engine.parameters, &points, alpha_s, &inputs, parallel)?;
        let m = contributions.len();
        Ok(Self {
            engine,
            points,
            alpha_s,
            parallel,
            batch,
            form_factors: columns.into_iter().map(|(_, values)| values).collect(),
            tolerance: vec![vec![initial; n]; m],
            exhausted: vec![vec![false; n]; m],
            failed,
            rerequests: vec![vec![0; n]; m],
            terms: Vec::new(),
            failures,
            rounds: Vec::new(),
            escalation_failures: Vec::new(),
        })
    }

    /// Whether a term can be evaluated at a point (no contribution of it failed there).
    fn available(&self, sides: &Sides, index: usize) -> bool {
        sides
            .left
            .iter()
            .chain(&sides.right)
            .all(|&column| !self.failed[column][index])
    }

    /// Plan the re-requests that one term at one point needs: lowers `requests[column]`
    /// for the selected columns.
    fn plan(&mut self, point: &TermPoint, index: usize, requests: &mut [BTreeMap<usize, f64>]) {
        let control = self.engine.precision;
        let mut need = control.safety * control.target * point.scale - point.fixed;
        let mut candidates: Vec<(usize, f64)> = Vec::new();
        for &(column, share) in point.shares.iter() {
            if share == 0.0 {
                continue;
            }
            if self.exhausted[column][index] {
                need -= share;
            } else {
                candidates.push((column, share));
            }
        }
        if !(need > 0.0) || candidates.is_empty() {
            return;
        }
        candidates.sort_by(|a, b| b.1.total_cmp(&a.1));
        // suffix[k]: the shares of the candidates from k on (finite ones last).
        let mut suffix = vec![0.0; candidates.len() + 1];
        for k in (0..candidates.len()).rev() {
            suffix[k] = suffix[k + 1] + candidates[k].1;
        }
        let chosen = (0..=candidates.len())
            .find(|&k| suffix[k] <= need / 2.0)
            .unwrap_or(candidates.len());
        let chosen_sum: f64 = candidates[..chosen].iter().map(|c| c.1).sum();
        let factor = (need - suffix[chosen]) / chosen_sum;
        for &(column, _) in &candidates[..chosen] {
            let previous = self.tolerance[column][index];
            let current = self.batch.errors[column][index].min(previous);
            let proposal = if factor > 0.0 && factor.is_finite() {
                current * factor
            } else {
                previous * BLIND_TIGHTENING
            };
            let proposal = proposal.max(control.tolerance_floor);
            if !(proposal < previous) {
                // Already asked at the floor: nothing more to gain.
                self.exhausted[column][index] = true;
                continue;
            }
            let entry = requests[column].entry(index).or_insert(proposal);
            *entry = entry.min(proposal);
        }
    }

    /// A term at a point, or the marker of a failed contribution.
    fn term_point(&self, term: &Sides, index: usize, helicity: HelicitySelection) -> TermPoint {
        if self.available(term, index) {
            self.batch.term_point(
                term,
                index,
                helicity,
                self.engine.precision.interference_floor,
            )
        } else {
            TermPoint {
                value: f64::NAN,
                error: f64::INFINITY,
                scale: 0.0,
                fixed: f64::INFINITY,
                shares: Shares::default(),
            }
        }
    }

    /// Store one term point in the evaluations.
    fn store(&mut self, term: usize, index: usize, point: &TermPoint) {
        let target = self.engine.precision.target;
        let evaluation = &mut self.terms[term];
        evaluation.values[index] = point.value;
        evaluation.errors[index] = point.error;
        evaluation.scales[index] = point.scale;
        evaluation.target_met[index] = point.error <= target * point.scale;
    }

    /// Evaluate every term at every point, then run the re-request rounds; afterwards
    /// `self.terms` holds the final values.
    fn escalate(&mut self, sides: &[Sides], helicity: HelicitySelection) {
        let control = self.engine.precision;
        let n = self.points.len();
        self.terms = sides
            .iter()
            .map(|term| {
                let points = map_indices(n, MIN_PARALLEL_CHUNK, self.parallel, |index| {
                    let point = self.term_point(term, index, helicity);
                    (point.value, point.error, point.scale)
                });
                TermEvaluation::from_points(&points, control.target)
            })
            .collect();
        for _ in 0..control.max_rerequests {
            if crate::progress::cancelled() {
                break;
            }
            let mut requests: Vec<BTreeMap<usize, f64>> =
                vec![BTreeMap::new(); self.batch.contributions.len()];
            for index in 0..n {
                for (t, term) in sides.iter().enumerate() {
                    if self.terms[t].target_met[index] || !self.available(term, index) {
                        continue;
                    }
                    let point = self.term_point(term, index, helicity);
                    self.plan(&point, index, &mut requests);
                }
            }
            if requests.iter().all(BTreeMap::is_empty) {
                break;
            }
            let mut round = RerequestRound::default();
            let mut touched = BTreeSet::new();
            for (column, request) in requests.into_iter().enumerate() {
                if request.is_empty() {
                    continue;
                }
                let contribution = self.batch.contributions[column];
                round.points.insert(contribution, request.len());
                let failed = self.rerequest(column, &request);
                if failed > 0 {
                    round.failed.insert(contribution, failed);
                }
                touched.extend(request.keys().copied());
            }
            self.rounds.push(round);
            for index in touched {
                for (t, term) in sides.iter().enumerate() {
                    let point = self.term_point(term, index, helicity);
                    self.store(t, index, &point);
                }
            }
        }
    }

    /// Ask one column's provider again at the given points and tolerances; returns the
    /// number of points that failed.
    fn rerequest(&mut self, column: usize, request: &BTreeMap<usize, f64>) -> usize {
        let contribution = self.batch.contributions[column];
        let indices: Vec<usize> = request.keys().copied().collect();
        let tolerances: Vec<f64> = request.values().copied().collect();
        let sub = self.points.select(&indices);
        let mut failures = 0;
        let results = self
            .engine
            .provider_of(contribution)
            .and_then(|provider| ask(provider.as_ref(), contribution, &sub, &tolerances));
        let combinations = match results {
            Ok(_) => self.engine.combinations(contribution, &sub),
            Err(_) => Ok(None),
        };
        let (results, combinations) = match (results, combinations) {
            (Ok(results), Ok(combinations)) => (results, combinations),
            (Err(error), _) | (_, Err(error)) => {
                // The whole call failed: every point keeps its value and stops here, and
                // all of them share the provider's error (its variant kept).
                let error = Arc::new(prefix_error(
                    error,
                    format_args!(
                        "{contribution:?}, re-request of {} point{}",
                        indices.len(),
                        if indices.len() == 1 { "" } else { "s" }
                    ),
                ));
                for (k, &index) in indices.iter().enumerate() {
                    self.exhausted[column][index] = true;
                    self.tolerance[column][index] = tolerances[k];
                    self.rerequests[column][index] += 1;
                    self.escalation_failures.push(EscalationFailure {
                        point: index,
                        contribution,
                        error: error.clone(),
                    });
                }
                return indices.len();
            }
        };
        let reference = self.engine.parameters.alpha_s();
        let stripped = self.engine.parameters.stripped_prefactor(contribution);
        for (k, result) in results.enumerate() {
            let index = indices[k];
            self.rerequests[column][index] += 1;
            self.tolerance[column][index] = tolerances[k];
            let combination = combinations.as_ref().map(|c| &c[k]);
            let checked =
                result.and_then(|answer| validate_estimate(&answer, combination).map(|()| answer));
            match checked {
                Ok((estimated, bounds)) => {
                    let old = self.batch.errors[column][index];
                    let new = estimated.relative_error;
                    if new <= old {
                        let power = self.alpha_s.power(contribution, reference, index);
                        let prefactor = Complex::new(stripped.re * power, stripped.im * power);
                        let point = self.points.get(index);
                        let (h, r) =
                            helicity_data(&prefactor, &estimated.form_factors, combination, &point);
                        self.batch.coefficients[column][index] = h;
                        self.batch.rounding[column][index] = r;
                        self.batch.errors[column][index] = new;
                        let n = self.points.len();
                        let column_bounds = &mut self.batch.class_errors[column];
                        if let Some(absolute) = bounds {
                            column_bounds.get_or_insert_with(|| vec![[f64::INFINITY; 4]; n])
                                [index] =
                                class_errors(&prefactor, &absolute, combination.is_some(), &point);
                        } else if let Some(bounds) = column_bounds.as_mut() {
                            bounds[index] = [f64::INFINITY; 4];
                        }
                        self.form_factors[column][index] = estimated.form_factors;
                    }
                    if !(new < STAGNATION * old) {
                        self.exhausted[column][index] = true;
                    }
                }
                Err(error) => {
                    failures += 1;
                    self.exhausted[column][index] = true;
                    self.escalation_failures.push(EscalationFailure {
                        point: index,
                        contribution,
                        error: Arc::new(locate(error, contribution, index)),
                    });
                }
            }
        }
        failures
    }

    /// The final values, errors and flags.
    fn finish(&mut self, sides: &[Sides]) -> DetailedEvaluation {
        let control = self.engine.precision;
        let n = self.points.len();
        let mut terms = std::mem::take(&mut self.terms);
        for (term, evaluation) in sides.iter().zip(terms.iter_mut()) {
            for index in 0..n {
                if !self.available(term, index) {
                    continue;
                }
                if !evaluation.values[index].is_finite() {
                    evaluation.target_met[index] = false;
                    if self.failures[index].is_none() {
                        self.failures[index] = Some(PointFailure {
                            contribution: None,
                            error: at_point(
                                index,
                                Error::Kinematics(format!(
                                    "a term evaluates to {} (s = {}, t = {}, u = {}): the \
                                     point is too close to a singular configuration for binary64",
                                    evaluation.values[index],
                                    self.points.s[index],
                                    self.points.t[index],
                                    self.points.u[index]
                                )),
                            ),
                        });
                    }
                } else if evaluation.errors[index].is_nan() {
                    evaluation.errors[index] = f64::INFINITY;
                    evaluation.target_met[index] = false;
                }
            }
        }
        let target_met = (0..n)
            .map(|index| {
                self.failures[index].is_none() && terms.iter().all(|t| t.target_met[index])
            })
            .collect();
        let contributions = self
            .batch
            .contributions
            .iter()
            .enumerate()
            .map(|(column, &contribution)| {
                let relative_errors = (0..n)
                    .map(|index| {
                        if self.failed[column][index] {
                            f64::NAN
                        } else {
                            self.batch.errors[column][index]
                        }
                    })
                    .collect();
                (
                    contribution,
                    ContributionReport {
                        relative_errors,
                        tolerances: self.tolerance[column].clone(),
                        rerequests: self.rerequests[column].clone(),
                    },
                )
            })
            .collect();
        DetailedEvaluation {
            terms,
            target_met,
            failures: std::mem::take(&mut self.failures),
            contributions,
            rounds: std::mem::take(&mut self.rounds),
            escalation_failures: std::mem::take(&mut self.escalation_failures),
            precision_target: control.target,
        }
    }
}

/// Check one provider result: finite form factors (and combination), an estimate and
/// form-factor bounds that are non-negative (infinity allowed).
fn validate_estimate(
    (estimated, bounds): &(EstimatedFormFactors<f64>, Option<[f64; 4]>),
    combination: Option<&Complex<f64>>,
) -> Result<()> {
    if let Some(message) = non_finite(&estimated.form_factors, combination) {
        return Err(Error::Accuracy(format!("the provider returned {message}")));
    }
    if !(estimated.relative_error >= 0.0) {
        return Err(Error::Accuracy(format!(
            "the provider returned the invalid error estimate {}",
            estimated.relative_error
        )));
    }
    if let Some(absolute) = bounds
        && !absolute.iter().all(|&e| e >= 0.0)
    {
        return Err(Error::Accuracy(format!(
            "the provider returned the invalid form-factor error bounds {absolute:?}"
        )));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::heft;
    use crate::kinematics::PhaseSpacePoint;
    use symbolica::domains::rational::Rational;

    fn close(a: f64, b: f64, tolerance: f64) -> bool {
        (a - b).abs() <= tolerance * a.abs().max(b.abs())
    }

    /// Generic complex coefficients for algebraic identities.
    fn rational_coefficients(seed: i64) -> [Complex<Rational>; 4] {
        std::array::from_fn(|i| {
            let i = i as i64;
            Complex::new(
                Rational::from((3 + seed * (2 * i + 1), 7 + i)),
                Rational::from((seed - 4 * i, 5 + 2 * i)),
            )
        })
    }

    #[test]
    fn helicity_classes_and_gram_matrix_give_the_same_product_exactly() {
        let r = |n: i64, d: i64| Rational::from((n, d));
        let k = Mandelstam {
            s: r(41, 3),
            t: r(-13, 7),
            u: r(-9, 4),
            mh2: r(41, 3) + r(-13, 7) + r(-9, 4),
        };
        let (a, b) = (rational_coefficients(1), rational_coefficients(-3));
        let summed = product(&a, &b, &k, HelicitySelection::Summed);
        assert_eq!(summed, product_from_gram(&a, &b, &k));
        // The eight configurations add up to the sum, and parity conjugates are equal.
        let mut total = r(0, 1);
        for configuration in HelicityConfiguration::ALL {
            let one = product(&a, &b, &k, HelicitySelection::Configuration(configuration));
            assert_eq!(
                one,
                product(
                    &a,
                    &b,
                    &k,
                    HelicitySelection::Configuration(configuration.parity_conjugate())
                )
            );
            total += one;
        }
        assert_eq!(total, summed);
        // Hermiticity.
        assert_eq!(summed, product(&b, &a, &k, HelicitySelection::Summed));
    }

    #[test]
    fn explicit_helicity_amplitudes_reproduce_every_configuration() {
        let mh2 = 125.09_f64 * 125.09;
        let point = PhaseSpacePoint::new(
            [500.0, 0.0, 0.0, 500.0],
            [500.0, 0.0, 0.0, -500.0],
            [507.8238, 109.1886, 437.8703, -196.4304],
            [492.1762, -109.1886, -437.8703, 196.4304],
        );
        let k = point.mandelstam(&mh2).unwrap();
        let amplitudes = helicity_amplitudes(&point, &k).unwrap();
        let a: [Complex<f64>; 4] =
            std::array::from_fn(|i| Complex::new(0.3 + i as f64, 1.0 - 0.7 * i as f64));
        let b: [Complex<f64>; 4] =
            std::array::from_fn(|i| Complex::new(-1.1 + 0.4 * i as f64, 0.2 * i as f64));
        let mut selections = vec![HelicitySelection::Summed];
        selections.extend(HelicityConfiguration::ALL.map(HelicitySelection::Configuration));
        let scale = product(&a, &a, &k, HelicitySelection::Summed)
            + product(&b, &b, &k, HelicitySelection::Summed);
        for selection in selections {
            for (x, y) in [(&a, &a), (&a, &b), (&b, &a)] {
                let fast = product(x, y, &k, selection);
                let explicit = product_from_amplitudes(x, y, &amplitudes, selection);
                assert!(
                    (fast - explicit).abs() <= 1e-12 * scale,
                    "{selection:?}: {fast} vs {explicit}"
                );
            }
        }
        assert!(close(
            product(&a, &b, &k, HelicitySelection::Summed),
            product_from_gram(&a, &b, &k),
            1e-12
        ));
    }

    #[test]
    fn shares_hold_any_number_of_columns() {
        // CONTRIBUTION_COUNT columns fit inline; more spill to the heap instead of
        // overflowing (the CORE2 verifier's latent index panic with a fifth contribution).
        assert_eq!(CONTRIBUTION_COUNT, Contribution::ALL.len());
        let mut shares = Shares::default();
        for column in 0..2 * CONTRIBUTION_COUNT + 1 {
            shares.add(column, column as f64);
        }
        for column in 0..2 * CONTRIBUTION_COUNT + 1 {
            shares.add(column, 0.5);
        }
        let held: Vec<(usize, f64)> = shares.iter().copied().collect();
        assert_eq!(held.len(), 2 * CONTRIBUTION_COUNT + 1);
        for (column, share) in held {
            assert_eq!(share, column as f64 + 0.5);
        }
        assert_eq!(shares.spilled.len(), CONTRIBUTION_COUNT + 1);
    }

    #[test]
    fn class_error_bounds_follow_the_helicity_weights() {
        let k = Mandelstam {
            s: 10.0,
            t: -2.0,
            u: -5.0,
            mh2: 3.0,
        };
        let prefactor = Complex::new(0.6, 0.8);
        let errors = [1.0, 2.0, 3.0, 4.0];
        // |p| = 1; weights s/u = -2, u/t = 2.5, t/u = 0.4, 2.
        let bounds = class_errors(&prefactor, &errors, false, &k);
        let expected = [2.0, 2.0 + 5.0 + 1.2 + 8.0, 5.0, 1.2];
        for (bound, expected) in bounds.iter().zip(expected) {
            assert!(close(*bound, expected, 1e-15), "{bound} vs {expected}");
        }
        // With a class combination the suppressed class has no bound; infinite form-factor
        // bounds stay infinite, also against a vanishing prefactor.
        assert_eq!(
            class_errors(&prefactor, &errors, true, &k)[1],
            f64::INFINITY
        );
        let unbounded = [f64::INFINITY; 4];
        let zero = Complex::new(0.0, 0.0);
        assert!(
            class_errors(&zero, &unbounded, false, &k)
                .iter()
                .all(|b| *b == f64::INFINITY)
        );
    }

    #[test]
    fn evaluator_can_be_shared_between_threads() {
        fn shared<T: Send + Sync + Clone>() {}
        shared::<MatrixElement>();
        shared::<AmplitudeBatch>();
        shared::<Parameters>();
    }

    #[test]
    fn terms_follow_the_square_or_interference_rule() {
        assert!(Term::heft_squared().is_square());
        assert!(Term::ew_squared().is_square());
        assert!(!Term::ew_heft_interference().is_square());
        assert_eq!(Term::squared(&EW).unwrap(), Term::ew_squared());
        assert_eq!(
            Term::interference(
                &[Contribution::EwZ, Contribution::EwW],
                &[Contribution::Heft]
            )
            .unwrap(),
            Term::ew_heft_interference()
        );
        assert_eq!(
            Term::pair(Contribution::Heft, Contribution::Heft),
            Term::heft_squared()
        );
        assert_eq!(Term::ew_heft_interference().contributions().len(), 3);
        assert!(Term::squared(&[]).is_err());
    }

    #[test]
    fn batch_evaluation_matches_pointwise_products_and_checks_its_input() {
        let parameters = Parameters::default();
        let mh2 = parameters.mh2();
        let engine = MatrixElement::new(parameters.clone());
        let s: Vec<f64> = (0..70_000)
            .map(|i| mh2 * (1.5 + 0.001 * i as f64))
            .collect();
        let t: Vec<f64> = s
            .iter()
            .enumerate()
            .map(|(i, s)| -(s - mh2) * (0.05 + 0.9 * (i % 97) as f64 / 97.0))
            .collect();
        let points = KinematicsBatch::from_s_t(s, t, mh2).unwrap();
        let alpha_s: Vec<f64> = (0..points.len()).map(|i| 0.1 + 1e-5 * i as f64).collect();
        let values = engine
            .evaluate(
                &[Term::heft_squared()],
                &points,
                AlphaS::PerPoint(&alpha_s),
                HelicitySelection::Summed,
            )
            .unwrap();
        for index in [0, 1, MIN_PARALLEL_CHUNK - 1, MIN_PARALLEL_CHUNK, 69_999] {
            let k = points.get(index);
            let closed = heft::squared_closed_form(&k, &alpha_s[index], &parameters.vev());
            assert!(close(values[0][index], closed, 4e-15), "point {index}");
        }
        // A provider that is not registered, and malformed input.
        assert!(matches!(
            engine.evaluate(&[Term::ew_squared()], &points, AlphaS::Reference, HelicitySelection::Summed),
            Err(Error::Unsupported(m)) if m.contains("EwW")
        ));
        assert!(
            engine
                .evaluate(
                    &[Term::heft_squared()],
                    &points,
                    AlphaS::PerPoint(&alpha_s[1..]),
                    HelicitySelection::Summed
                )
                .is_err()
        );
        assert!(
            engine
                .evaluate(
                    &[Term::heft_squared()],
                    &points,
                    AlphaS::Constant(-0.1),
                    HelicitySelection::Summed
                )
                .is_err()
        );
        let mut unphysical = points.clone();
        unphysical.t[17] = 3.0;
        let error = engine
            .evaluate(
                &[Term::heft_squared()],
                &unphysical,
                AlphaS::Reference,
                HelicitySelection::Summed,
            )
            .unwrap_err();
        assert!(error.to_string().contains("point 17"), "{error}");
        // A provider returning the wrong number of points is caught.
        let short = FnProvider(
            |_: Contribution, _: &KinematicsBatch<f64>| -> Result<Vec<FormFactors<f64>>> {
                Ok(Vec::new())
            },
        );
        let broken =
            MatrixElement::new(parameters).with_provider(Contribution::TopLoop, Arc::new(short));
        assert!(broken.has_provider(Contribution::TopLoop));
        assert!(
            broken
                .evaluate(
                    &[Term::top_loop_squared()],
                    &points,
                    AlphaS::Reference,
                    HelicitySelection::Summed
                )
                .is_err()
        );
    }
}
