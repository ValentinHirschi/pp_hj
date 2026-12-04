//! Finite-top one-loop form factors of `g g -> H g`.
//!
//! # What is computed
//!
//! The four coefficients of the tensor structures `T1..T4` (see [`crate::types`]) of the
//! one-loop amplitude with a top-quark loop of mass `mt`, in the normalisation of the old
//! `higgsew` plugin's `exphj1l.wls`:
//!
//! ```text
//! FF_i(s, t, mH^2, mt) = fflist_i(s/mt^2, t/mt^2, mH^2/mt^2) * i/(16 pi^2) * mt^-3 ,
//! ```
//!
//! so that the amplitude coefficient is `C_i = i (yt/sqrt2) gs^3 FF_i`, `yt = sqrt2 mt / v`.
//! For `mt -> infinity` they approach the effective theory, `mt FF_i -> -i F_i^HEFT / (24 pi^2)`
//! with the `F_i^HEFT` of [`crate::types`]; the first correction is of relative order
//! `max(s, |t|, |u|, mH^2) / mt^2`.
//!
//! # How
//!
//! `fflist` is hard-coded from the old plugin's `FFlist_HJ1L.txt` (kept in `data/top_loop/`),
//! which expresses the form factors through nine canonical one-loop master integrals at four
//! crossings. `data/top_loop/generate_coefficients.py` rewrites each master, together with
//! the square roots that multiply it, as a standard scalar integral with equal internal
//! masses (`m = 1`, every invariant with `+i0`),
//!
//! ```text
//! B(x)    = B0(x) - B0(0)              x in {s, t, u, b}
//! T1(x)   = x C0(0, 0, x)              x in {s, t, u}
//! T2(x)   = (b - x) C0(0, x, b)        x in {s, t, u}
//! D(x, y) = x y D0(0, 0, 0, b; x, y)   (x, y) in {(s, t), (s, u), (t, u)}
//! ```
//!
//! and stores the 50 rational coefficients as polynomials in `b = mH^2/mt^2`, `T = -t/mt^2`,
//! `U = -u/mt^2`, which are all positive in the physical region, over products of `s`, `T`,
//! `U`, `b + T`, `b + U` and `T + U`. The scalar integrals come from HEPKit's OneLoopMaster
//! (crate `oneloop`), in binary64, double-double or MPFR arithmetic.
//!
//! # Accuracy control
//!
//! The representation has spurious poles (`1/(T + U)^2` in the soft limit, up to `1/T^3`
//! and `1/U^3` in the collinear limits, inverse powers of all invariants for a heavy top),
//! and the scalar integrals themselves lose digits at small invariants, next to thresholds
//! and for large ratios of scales. Binary64 is therefore not enough everywhere, and every
//! evaluation returns a bound on its own error, made of
//!
//! * a bound on the error of each scalar function: the precision that MPFR numbers track,
//!   or, in binary64 and double-double arithmetic, a model fitted to and checked on random
//!   points over the whole physical region (see `integrals.rs`);
//! * the rounding of each rational coefficient: the positive and the negative monomials of
//!   its numerator are summed separately, which gives the size of what cancels;
//! * the rounding of the input: the fourth invariant obtained from the three given ones,
//!   and the square-root behaviour at `s = 4 mt^2` and `mH^2 = 4 mt^2`.
//!
//! These are added up per form factor and converted into a relative error of the amplitude
//! in the norm induced by the Gram matrix of the tensor structures, i.e. half the relative
//! error of the helicity-summed squared matrix element. The rounding of a coefficient is
//! counted per coefficient from the generated table (powers, monomial sums, denominator,
//! products and the accumulation over the terms of a form factor). If the result exceeds
//! the tolerance of the evaluator ([`Options::tolerance`], `1e-10` by default) the point is
//! evaluated again in double-double arithmetic and then with MPFR at 256, 512, ... bits
//! (the last step clamped to [`Options::max_bits`]); the result is never a silently
//! inaccurate number. The returned [`Evaluation`] names the arithmetic used.
//!
//! The norm weighs each form factor with the length of its tensor structure. A form factor
//! whose structure is suppressed at a point (`F2` and `F3` in the soft limit, `F3` for
//! `t -> 0`, `F2` for `u -> 0`) is thus known as well as the amplitude needs it, and its own
//! relative error can exceed the bound by many orders of magnitude. Only Gram-consistent
//! contractions inherit the bound: the helicity-summed squared matrix element, the helicity
//! amplitudes, interferences through the Cauchy-Schwarz inequality, i.e. everything
//! [`crate::matrix_element`] computes. [`Evaluation::form_factor_errors`] bounds each form
//! factor separately, for consumers that use single form factors.
//!
//! Values computed in double-double or MPFR arithmetic are returned in binary64; the
//! rounding of the four components is part of both bounds, so estimates do not fall below
//! about `1e-16` times the condition of the tensor decomposition at the point (typically
//! `4e-16`). A tolerance below that floor cannot be reached by any precision: the
//! escalation stops as soon as the estimate is at most twice the floor and the floor alone
//! exceeds the tolerance (then more bits could at most halve the estimate).
//!
//! [`TopLoop::evaluate`] reports a point that no allowed precision brings below the
//! tolerance as [`Error::Accuracy`]; [`TopLoop::evaluate_with`] (and the provider) return
//! the best evaluation with its larger estimate instead. The MPFR precision is limited to
//! [`MAX_MULTI_BITS`]. Input whose invariants, `mt^3` or normalisation are not finite
//! non-zero binary64 numbers in units of `mt^2` is [`Error::InvalidInput`]; a kernel that
//! rejects finite physical input is an accuracy failure of that arithmetic, and the next
//! precision is tried.
//!
//! # Provider
//!
//! [`TopLoopProvider`] serves [`Contribution::TopLoop`](crate::Contribution) to
//! [`crate::matrix_element::MatrixElement`], which registers it by default, with the top
//! mass of the parameters, the per-point tolerance of the precision control and the
//! cancellation-free input [`Point::MassAndTransfers`].
//!
//! # Build
//!
//! OneLoopMaster enables Symbolica's GMP integers and MPFR floats unconditionally, so this
//! module (and with it the crate, whose matrix element registers the top loop by default)
//! needs them whether or not the `native` feature is selected: `native` is effectively
//! mandatory.
//!
//! The binary64 and double-double bounds are empirical, not theorems: on 120000 random
//! points and on the 29175 real-emission points of the old plugin's NLO runs the largest
//! error of a scalar function is 0.56 of its bound, and the largest error of the amplitude
//! on the latter is 0.05 of its estimate. Outside a ratio of 1e8 (binary64) or 1e16
//! (double-double) between the largest and the smallest scale the fixed-precision kernels
//! are not used at all.
//!
//! # Example
//!
//! ```
//! use pp_hj::{Invariants, top_loop::TopLoop};
//!
//! let mut evaluator = TopLoop::new()?;
//! let point = Invariants { s: 1.0e6, t: -2.957458221065934e5, mh2: 125.09 * 125.09 };
//! let evaluation = evaluator.evaluate(&point, 173.0)?;
//! let ff1 = &evaluation.form_factors.values[0];
//! assert!((ff1.re / 6.930258529422464e-11 - 1.0).abs() < 1e-10);
//! assert!((ff1.im / -2.272413226542911e-10 - 1.0).abs() < 1e-10);
//! assert!(evaluation.relative_error < 1e-10);
//! # Ok::<(), pp_hj::Error>(())
//! ```

mod coefficients;
mod integrals;
mod provider;
#[cfg(test)]
mod tests;

use std::sync::{LazyLock, OnceLock};

use rayon::prelude::*;
use symbolica::domains::float::{Complex, DoubleFloat, Float};

use crate::kinematics::Mandelstam;
use crate::tensor::gram_matrix;
use crate::types::{FormFactors, Invariants};
use crate::{Error, Result};

use coefficients::{COEFFICIENTS, MAX_DEGREE, MONOMIALS};
use integrals::{Carrier, Functions, Scalars};

pub use provider::{TopLoopProvider, TopLoopStatistics};

/// One rational coefficient of the generated table: `function` multiplies
/// `sum(monomials) / prod(forms^powers)` in form factor `form_factor`.
pub(crate) struct Coefficient {
    form_factor: u8,
    function: u8,
    monomials: (u16, u16),
    powers: [u8; 6],
}

/// Arithmetic in which a point was evaluated.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Precision {
    /// IEEE binary64.
    Double,
    /// Double-double (about 31 decimal digits).
    DoubleDouble,
    /// MPFR with the given number of binary digits.
    Multi(u32),
}

/// Largest MPFR precision, in binary digits, that [`TopLoop`] accepts
/// ([`Options::max_bits`], [`Precision::Multi`], [`TopLoop::evaluate_multi`]).
///
/// Error estimates are kept in binary64 and floored at `2^-1000` per operation, so they
/// stop improving above about 1000 bits; a larger precision only helps where more than
/// about 3000 bits cancel, and an unreachable tolerance cannot escalate further than this.
pub const MAX_MULTI_BITS: u32 = 4096;

/// Settings of a [`TopLoop`] evaluator.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Options {
    /// Largest accepted estimate of the relative error of the amplitude (in the Gram norm,
    /// i.e. half the relative error of the helicity-summed squared matrix element).
    pub tolerance: f64,
    /// Arithmetic of the first attempt.
    pub start: Precision,
    /// Largest MPFR precision tried before a point is reported as [`Error::Accuracy`]
    /// (at most [`MAX_MULTI_BITS`]). The escalation goes binary64, double-double, MPFR at
    /// `min(256, max_bits)` bits, then doubles the bits, the last step clamped to
    /// `max_bits`.
    pub max_bits: u32,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            tolerance: 1e-10,
            start: Precision::Double,
            max_bits: 1024,
        }
    }
}

impl Options {
    /// Check the settings: a positive tolerance (`f64::INFINITY` accepts the first finite
    /// value), `max_bits <= MAX_MULTI_BITS` and an MPFR start within
    /// `64..=max_bits` bits.
    pub fn validate(&self) -> Result<()> {
        if !(self.tolerance > 0.0) {
            return Err(Error::InvalidInput(format!(
                "the tolerance must be positive, got {}",
                self.tolerance
            )));
        }
        if self.max_bits > MAX_MULTI_BITS {
            return Err(Error::InvalidInput(format!(
                "max_bits = {} exceeds the largest accepted MPFR precision of {MAX_MULTI_BITS} bits",
                self.max_bits
            )));
        }
        if let Precision::Multi(bits) = self.start
            && !(MIN_MULTI_BITS..=self.max_bits).contains(&bits)
        {
            return Err(Error::InvalidInput(format!(
                "the starting precision of {bits} bits is outside {MIN_MULTI_BITS}..={}",
                self.max_bits
            )));
        }
        Ok(())
    }
}

/// Result of one evaluation.
#[derive(Clone, Debug, PartialEq)]
pub struct Evaluation {
    /// The form factors `FF_1..FF_4` in GeV units (see the module documentation).
    pub form_factors: FormFactors<f64>,
    /// Estimated bound on the relative error of the amplitude in the Gram norm.
    ///
    /// This is the error that Gram-consistent contractions inherit: the helicity-summed
    /// squared matrix element (relative error at most twice this), the helicity amplitudes
    /// (absolute error at most this times the Gram norm of the amplitude) and interferences
    /// through the Cauchy-Schwarz inequality. It does not bound the relative error of a
    /// single form factor; see [`Self::form_factor_errors`].
    pub relative_error: f64,
    /// Estimated bounds on the absolute error of each form factor `FF_1..FF_4`, in the
    /// units of the form factors.
    ///
    /// A form factor whose tensor structure is suppressed at the point (`F2`, `F3` in the
    /// soft limit, `F3` for `t -> 0`, `F2` for `u -> 0`) can have an error far above its
    /// own size while the amplitude is accurate; this field shows it. It is made of the
    /// rounding and function errors of the form factor itself plus the input rounding
    /// scaled with the form factor (first order).
    pub form_factor_errors: [f64; 4],
    /// Arithmetic that produced the returned value.
    pub precision: Precision,
}

impl Evaluation {
    /// `form_factor_errors[i] / |FF_i|` (infinite for a form factor that is exactly zero
    /// with a non-zero bound).
    pub fn form_factor_relative_errors(&self) -> [f64; 4] {
        std::array::from_fn(|i| {
            let z = &self.form_factors.values[i];
            let size = z.re.hypot(z.im);
            if self.form_factor_errors[i] == 0.0 {
                0.0
            } else {
                self.form_factor_errors[i] / size
            }
        })
    }
}

/// The kinematic input of one point, in GeV^2.
///
/// The three invariants of `g g -> H g` and the Higgs virtuality are related by
/// `s + t + u = mH^2`. Binary64 values of three of them fix the fourth only up to rounding,
/// which matters next to the collinear limits (`t -> 0` or `u -> 0`), where the amplitude
/// has poles. The variant says which three are given; the fourth is formed in the working
/// precision of the evaluation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Point {
    /// `(s, t, mH^2)`, as in [`Invariants`]; `u = mH^2 - s - t`.
    Invariants {
        /// `(p1 + p2)^2`.
        s: f64,
        /// `(p1 - p4)^2`.
        t: f64,
        /// Squared Higgs mass.
        mh2: f64,
    },
    /// `(s, t, u)`; `mH^2 = s + t + u`. Preferable when `t` and `u` are computed from the
    /// momenta, since no small invariant is then obtained by a cancelling subtraction.
    /// At `s >> mH^2` the sum `s + t + u` cancels instead.
    Mandelstam {
        /// `(p1 + p2)^2`.
        s: f64,
        /// `(p1 - p4)^2`.
        t: f64,
        /// `(p2 - p4)^2`.
        u: f64,
    },
    /// `(mH^2, t, u)`; `s = mH^2 - t - u`, a sum of three positive numbers. The best
    /// conditioned input when `t`, `u` come from the momenta and `mH^2` is the physical
    /// Higgs mass: neither a small invariant nor the Higgs mass is obtained by a
    /// cancelling subtraction, in the collinear limits and at high energy alike.
    /// [`TopLoopProvider`] uses it.
    MassAndTransfers {
        /// Squared Higgs mass.
        mh2: f64,
        /// `(p1 - p4)^2`.
        t: f64,
        /// `(p2 - p4)^2`.
        u: f64,
    },
}

impl From<Invariants<f64>> for Point {
    fn from(k: Invariants<f64>) -> Self {
        Point::Invariants {
            s: k.s,
            t: k.t,
            mh2: k.mh2,
        }
    }
}

impl From<&Invariants<f64>> for Point {
    fn from(k: &Invariants<f64>) -> Self {
        Point::Invariants {
            s: k.s,
            t: k.t,
            mh2: k.mh2,
        }
    }
}

impl From<&Point> for Point {
    fn from(point: &Point) -> Self {
        *point
    }
}

/// Smallest MPFR precision offered.
const MIN_MULTI_BITS: u32 = 64;

/// Rounded operations that form each of the six denominator factors `b + T + U`, `T`,
/// `U`, `b + T`, `b + U`, `T + U` from the scaled invariants.
const FORM_ROUNDINGS: [u32; 6] = [2, 0, 0, 1, 1, 1];

/// For every coefficient of the generated table, a first-order worst-case count of the
/// rounded operations between the scaled invariants and its term `f * c` in the form
/// factor, as [`combine`] performs them, in unit roundoffs relative to
/// `|f| * sum|monomials| / |denominator|`:
///
/// * the powers `x^n` (`n - 1` products each) and the three products of a monomial;
/// * the separate sums of the positive and of the negative monomials (`m - 1` additions
///   for `m` terms of one sign, each bounded by the sum of the absolute values);
/// * the subtraction of the two sums and the division by the denominator;
/// * the denominator: the roundings of its factors ([`FORM_ROUNDINGS`]) and the products;
/// * the product with the function value and the accumulation over the terms of the form
///   factor (one rounding per term, each bounded by the sum of the absolute values).
///
/// The count is derived from the table, so it follows the generated coefficients.
static COEFFICIENT_ROUNDINGS: LazyLock<Vec<f64>> = LazyLock::new(|| {
    let mut terms = [0u32; 4];
    for c in &COEFFICIENTS {
        terms[c.form_factor as usize] += 1;
    }
    COEFFICIENTS
        .iter()
        .map(|c| {
            let monomials = &MONOMIALS[c.monomials.0 as usize..c.monomials.1 as usize];
            let power = |n: u8| u32::from(n.saturating_sub(1));
            let product = monomials
                .iter()
                .map(|&(_, i, j, k)| power(i) + power(j) + power(k) + 3)
                .max()
                .unwrap_or(0);
            let positive = monomials.iter().filter(|m| m.0 > 0).count() as u32;
            let negative = monomials.len() as u32 - positive;
            let sums = positive.max(negative).saturating_sub(1);
            let factors: u32 = c.powers.iter().map(|&p| u32::from(p)).sum();
            let denominator = c
                .powers
                .iter()
                .zip(FORM_ROUNDINGS)
                .map(|(&p, r)| u32::from(p) * r)
                .sum::<u32>()
                + factors.saturating_sub(1);
            f64::from(product + sums + 2 + denominator + 1 + terms[c.form_factor as usize])
        })
        .collect()
});

/// Dimensionless output of the generic core: the old `fflist` and the error bounds.
struct Core<T: Carrier> {
    /// `fflist_1..4(s/mt^2, t/mt^2, mH^2/mt^2)`.
    values: [Complex<T>; 4],
    /// Estimated bound on the relative error of the amplitude in the Gram norm.
    relative_error: f64,
    /// Estimated bounds on the absolute errors of `values`.
    bounds: [f64; 4],
    /// Relative error in the Gram norm that rounding every component of the values to
    /// binary64 causes: `2^-53 sum_i |F_i| sqrt(G_ii) / ||A||`.
    narrowing: f64,
}

/// Form factors in the working precision with their error bounds.
struct Bounded<T: Carrier> {
    form_factors: FormFactors<T>,
    relative_error: f64,
    form_factor_errors: [f64; 4],
    /// See [`Core::narrowing`]; added when the values are returned in binary64.
    narrowing: f64,
}

/// Rounded operations of the normalisation `1/(16 pi^2 mt^3)` and of its product with a
/// form factor, a common relative error of all four.
const NORMALISATION_ROUNDINGS: f64 = 8.0;

/// Running powers `x^0..x^MAX_DEGREE`.
fn powers<T: Carrier>(x: &T) -> [T; MAX_DEGREE + 1] {
    let mut power = x.one();
    std::array::from_fn(|n| {
        if n > 0 {
            power *= x;
        }
        power.clone()
    })
}

/// `sum_j c_ij f_j` for the four form factors and, per form factor, a bound on its absolute
/// error: every term contributes the error of its function times the coefficient, and the
/// rounding of the coefficient itself, for which the numerator is replaced by the sum of
/// the absolute values of its monomials.
fn combine<T: Carrier>(
    functions: &Functions<T>,
    b: &T,
    tt: &T,
    uu: &T,
    unit: f64,
) -> ([Complex<T>; 4], [f64; 4]) {
    let zero = b.zero();
    let (pb, pt, pu) = (powers(b), powers(tt), powers(uu));
    let forms = [
        b.clone() + tt + uu,
        tt.clone(),
        uu.clone(),
        b.clone() + tt,
        b.clone() + uu,
        tt.clone() + uu,
    ];
    let mut values: [Complex<T>; 4] =
        std::array::from_fn(|_| Complex::new(zero.clone(), zero.clone()));
    let mut bounds = [0f64; 4];
    let roundings: &[f64] = &COEFFICIENT_ROUNDINGS;
    for (c, &rounding) in COEFFICIENTS.iter().zip(roundings) {
        let (mut positive, mut negative) = (zero.clone(), zero.clone());
        for &(a, i, j, k) in &MONOMIALS[c.monomials.0 as usize..c.monomials.1 as usize] {
            let monomial = pb[i as usize].clone()
                * &pt[j as usize]
                * &pu[k as usize]
                * &zero.from_i64(i64::from(a.unsigned_abs()));
            if a > 0 {
                positive += monomial;
            } else {
                negative += monomial;
            }
        }
        let mut denominator = zero.one();
        for (form, &power) in forms.iter().zip(&c.powers) {
            for _ in 0..power {
                denominator *= form;
            }
        }
        let value = (positive.clone() - &negative) / &denominator;
        let magnitude = ((positive + negative) / &denominator).to_f64().abs();
        let f = &functions.values[c.function as usize];
        let target = &mut values[c.form_factor as usize];
        target.re += f.re.clone() * &value;
        target.im += f.im.clone() * &value;
        let size = f.re.to_f64().hypot(f.im.to_f64());
        bounds[c.form_factor as usize] +=
            magnitude * (size * rounding * unit + functions.errors[c.function as usize]);
    }
    (values, bounds)
}

/// Gram matrix of the tensor structures summed over polarisations with `-g`
/// ([`crate::tensor::gram_matrix`]), for invariants in arbitrary common units.
fn gram(s: f64, t: f64, u: f64) -> [[f64; 4]; 4] {
    gram_matrix(&Mandelstam {
        s,
        t,
        u,
        mh2: s + t + u,
    })
}

/// `sum_ij F_i conj(F_j) G_ij`: the polarisation sum of the squared tensor `sum_i F_i T_i`
/// (without colour and coupling factors) at the invariants `s`, `t` and `u = mH^2 - s - t`,
/// with the Gram matrix of [`crate::tensor::gram_matrix`] (the single definition in the
/// crate).
///
/// `u` is an argument of its own because `mH^2 - s - t` cancels in the collinear limit.
pub fn gram_contraction(form_factors: &[Complex<f64>; 4], s: f64, t: f64, u: f64) -> f64 {
    let g = gram(s, t, u);
    let mut total = 0.0;
    for i in 0..4 {
        for j in 0..4 {
            let (a, b) = (&form_factors[i], &form_factors[j]);
            total += (a.re * b.re + a.im * b.im) * g[i][j];
        }
    }
    total
}

/// Evaluate `fflist` at the scaled point `(b, T, U)` and bound its error.
fn core<T: Carrier>(scalars: &mut Scalars<T>, b: &T, tt: &T, uu: &T) -> Result<Core<T>> {
    let unit = T::unit_roundoff(scalars.bits());
    let functions = scalars.functions(b, tt, uu)?;
    let (values, bounds) = combine(&functions, b, tt, uu, unit);
    let (b, tt, uu) = (b.to_f64(), tt.to_f64(), uu.to_f64());
    let (s, t, u) = (b + tt + uu, -tt, -uu);
    let g = gram(s, t, u);
    let approximate: [Complex<f64>; 4] =
        std::array::from_fn(|i| Complex::new(values[i].re.to_f64(), values[i].im.to_f64()));
    let norm2 = gram_contraction(&approximate, s, t, u);
    // Triangle inequality in the Gram norm, in which `T_i` has length `sqrt(G_ii)`.
    let in_gram_norm = |absolute: [f64; 4]| {
        let weighted: f64 = (0..4).map(|i| absolute[i] * g[i][i].abs().sqrt()).sum();
        if weighted == 0.0 {
            0.0
        } else if norm2 > 0.0 && norm2.is_finite() && weighted.is_finite() {
            weighted / norm2.sqrt()
        } else {
            f64::INFINITY
        }
    };
    let relative_error = in_gram_norm(bounds);
    let narrowing = in_gram_norm(approximate.map(|z| f64::EPSILON / 2.0 * z.re.hypot(z.im)));
    Ok(Core {
        values,
        relative_error,
        bounds,
        narrowing,
    })
}

/// Sensitivity of the amplitude to the rounding of an invariant `x` (in units of `mt^2`)
/// next to the threshold `x = 4`, where it behaves like `sqrt(x - 4)`.
fn threshold_sensitivity(x: f64, unit: f64) -> f64 {
    4.0 / (1.0 - 4.0 / x).abs().sqrt().max(unit.sqrt())
}

/// Scale the input, run the core and attach the old normalisation `i/(16 pi^2) mt^-3`.
fn evaluate_in<T: Carrier>(scalars: &mut Scalars<T>, point: &Point, mt: f64) -> Result<Bounded<T>> {
    let bits = scalars.bits();
    let lift = |x: f64| T::lift(x, bits);
    let mt = lift(mt);
    let mt2 = mt.clone() * &mt;
    // `cancellation` is the factor by which forming the fourth invariant amplifies the
    // rounding error of the working precision; the amplitude follows it linearly.
    let (b, tt, uu, cancellation) = match *point {
        Point::Invariants { s, t, mh2 } => {
            let uu = lift(s) + &lift(t) - &lift(mh2);
            let cancellation = (s.abs() + t.abs() + mh2.abs()) / uu.to_f64().abs();
            (lift(mh2) / &mt2, -lift(t) / &mt2, uu / &mt2, cancellation)
        }
        Point::Mandelstam { s, t, u } => {
            let b = lift(s) + &lift(t) + &lift(u);
            let cancellation = (s.abs() + t.abs() + u.abs()) / b.to_f64().abs();
            (b / &mt2, -lift(t) / &mt2, -lift(u) / &mt2, cancellation)
        }
        // `s = b + T + U` is formed by the core from three positive numbers.
        Point::MassAndTransfers { mh2, t, u } => {
            (lift(mh2) / &mt2, -lift(t) / &mt2, -lift(u) / &mt2, 1.0)
        }
    };
    let Core {
        values,
        relative_error,
        bounds,
        narrowing,
    } = core(scalars, &b, &tt, &uu)?;
    // Rounding of the scaled invariants themselves.
    let unit = T::unit_roundoff(bits);
    let (bf, sf) = (b.to_f64(), (b.clone() + &tt + &uu).to_f64());
    let input_error = unit
        * (cancellation
            + 4.0
            + NORMALISATION_ROUNDINGS
            + threshold_sensitivity(sf, unit)
            + threshold_sensitivity(bf, unit));
    let zero = scalars.zero();
    let pi = zero.pi();
    let normalisation = zero.one() / &(zero.from_i64(16) * &pi * &pi * &mt2 * &mt);
    let scale = normalisation.to_f64().abs();
    let values = values.map(|z| Complex::new(-z.im * &normalisation, z.re * &normalisation));
    let form_factor_errors = std::array::from_fn(|i| {
        let size = values[i].re.to_f64().hypot(values[i].im.to_f64());
        bounds[i] * scale + input_error * size
    });
    Ok(Bounded {
        form_factors: FormFactors { values },
        relative_error: relative_error + input_error,
        form_factor_errors,
        narrowing,
    })
}

fn check_input(point: &Point, mt: f64) -> Result<()> {
    let (s, t, u, mh2) = match *point {
        Point::Invariants { s, t, mh2 } => (s, t, mh2 - s - t, mh2),
        Point::Mandelstam { s, t, u } => (s, t, u, s + t + u),
        Point::MassAndTransfers { mh2, t, u } => (mh2 - t - u, t, u, mh2),
    };
    if !(s.is_finite() && t.is_finite() && u.is_finite() && mh2.is_finite() && mt.is_finite()) {
        return Err(Error::InvalidInput(format!(
            "non-finite top-loop input: s = {s}, t = {t}, u = {u}, mh2 = {mh2}, mt = {mt}"
        )));
    }
    if mt <= 0.0 {
        return Err(Error::InvalidInput(format!(
            "the top-quark mass must be positive, got mt = {mt}"
        )));
    }
    if !(mh2 > 0.0 && t < 0.0 && u < 0.0) {
        return Err(Error::Kinematics(format!(
            "outside the physical region mh2 > 0, t < 0, u < 0 of g g -> H g: \
             s = {s}, t = {t}, u = {u}, mh2 = {mh2}"
        )));
    }
    // The kernels work in units of mt^2 and the error estimate in binary64: the scaled
    // invariants, mt^3 and the normalisation 1/(16 pi^2 mt^3) must be finite and non-zero.
    let mt2 = mt * mt;
    let mt3 = mt2 * mt;
    let normalisation = 1.0 / (16.0 * std::f64::consts::PI * std::f64::consts::PI * mt3);
    if !(mt2 > 0.0 && mt3 > 0.0 && mt3.is_finite() && normalisation.is_finite()) {
        return Err(Error::InvalidInput(format!(
            "the top-quark mass mt = {mt} GeV is outside the range in which mt^2, mt^3 and \
             1/mt^3 are finite non-zero binary64 numbers"
        )));
    }
    for (name, value) in [("s", s), ("t", t), ("u", u), ("mh2", mh2)] {
        let scaled = value / mt2;
        if !(scaled.is_finite() && scaled != 0.0) {
            return Err(Error::InvalidInput(format!(
                "{name}/mt^2 = {value}/{mt2} is not a finite non-zero binary64 number"
            )));
        }
    }
    Ok(())
}

/// Evaluator of the finite-top one-loop form factors.
///
/// It owns the OneLoopMaster kernels of each working precision, so one instance serves one
/// thread; clone it for further threads (a clone costs about a microsecond, a new
/// evaluator about half a millisecond), or use [`TopLoop::evaluate_batch`], which does so
/// itself.
#[derive(Clone)]
pub struct TopLoop {
    options: Options,
    double: Scalars<f64>,
    double_double: Scalars<DoubleFloat>,
    multi: Vec<(u32, Scalars<Float>)>,
}

impl TopLoop {
    /// An evaluator with the default [`Options`].
    pub fn new() -> Result<Self> {
        Self::with_options(Options::default())
    }

    /// An evaluator with the given settings ([`Options::validate`]).
    pub fn with_options(options: Options) -> Result<Self> {
        options.validate()?;
        Ok(Self {
            options,
            double: Scalars::new(None)?,
            double_double: Scalars::new(None)?,
            multi: Vec::new(),
        })
    }

    /// The settings of this evaluator.
    pub fn options(&self) -> &Options {
        &self.options
    }

    /// The form factors at one point (an [`Invariants`] or a [`Point`], in GeV^2) for a top
    /// quark of mass `mt` in GeV, in the arithmetic that reaches the tolerance.
    ///
    /// The point must lie in the physical region `mH^2 > 0`, `t < 0`, `u < 0`; otherwise
    /// [`Error::Kinematics`] is returned. [`Error::InvalidInput`] means non-finite input, a
    /// non-positive `mt`, or invariants that are not finite non-zero binary64 numbers in
    /// units of `mt^2`. [`Error::Accuracy`] means that the tolerance was not reached with
    /// [`Options::max_bits`] binary digits, or cannot be reached because the rounding of
    /// the output to binary64 exceeds it (module documentation); [`Self::evaluate_with`]
    /// returns the best value instead.
    pub fn evaluate(&mut self, point: impl Into<Point>, mt: f64) -> Result<Evaluation> {
        let tolerance = self.options.tolerance;
        self.escalate(&point.into(), mt, tolerance, true)
    }

    /// The form factors at one point to the given `tolerance` (a bound on the relative
    /// error of the amplitude in the Gram norm, positive; `f64::INFINITY` accepts the first
    /// finite value), escalating the arithmetic as [`Self::evaluate`] does.
    ///
    /// When no allowed precision reaches the tolerance (including a tolerance below the
    /// binary64 output floor of the point, which ends the escalation early), the
    /// evaluation with the smallest error estimate is returned with that (larger)
    /// estimate, as
    /// [`crate::matrix_element::FormFactorProvider::form_factors_estimated`] asks;
    /// [`Error::Accuracy`] remains only for points at which no arithmetic produced a finite
    /// value. Input errors are those of [`Self::evaluate`].
    pub fn evaluate_with(
        &mut self,
        point: impl Into<Point>,
        mt: f64,
        tolerance: f64,
    ) -> Result<Evaluation> {
        if !(tolerance > 0.0) {
            return Err(Error::InvalidInput(format!(
                "the tolerance must be positive, got {tolerance}"
            )));
        }
        self.escalate(&point.into(), mt, tolerance, false)
    }

    /// The precision that follows `precision` in the escalation, if any.
    fn next_precision(&self, precision: Precision) -> Option<Precision> {
        let max_bits = self.options.max_bits;
        match precision {
            Precision::Double => Some(Precision::DoubleDouble),
            Precision::DoubleDouble if max_bits >= MIN_MULTI_BITS => {
                Some(Precision::Multi(max_bits.min(256)))
            }
            Precision::Multi(bits) if bits < max_bits => {
                Some(Precision::Multi(bits.saturating_mul(2).min(max_bits)))
            }
            _ => None,
        }
    }

    /// Evaluate in increasing precision until the estimate is at most `tolerance`. At the
    /// end of the escalation: an error if `strict`, else the best finite evaluation.
    ///
    /// The escalation also ends when the estimate is dominated by the rounding of the
    /// output to binary64 ([`Core::narrowing`]) and that rounding alone exceeds the
    /// tolerance: no precision can then reach the tolerance, and more bits could at most
    /// halve the estimate (without this, an unreachable tolerance below about `4e-16` ran
    /// MPFR at 256 to 1024 bits for nothing, 60 to 110 ms per point).
    fn escalate(
        &mut self,
        point: &Point,
        mt: f64,
        tolerance: f64,
        strict: bool,
    ) -> Result<Evaluation> {
        check_input(point, mt)?;
        let mut precision = self.options.start;
        let mut best: Option<Evaluation> = None;
        loop {
            // A failed attempt (a kernel that returns NaN or rejects its input, an overflow)
            // is retried one level up.
            let mut dominated = false;
            let failure = match self.attempt(point, mt, precision) {
                Ok((evaluation, narrowing)) => {
                    let finite = evaluation
                        .form_factors
                        .values
                        .iter()
                        .all(|z| z.re.is_finite() && z.im.is_finite());
                    if finite && evaluation.relative_error <= tolerance {
                        return Ok(evaluation);
                    }
                    dominated = finite
                        && narrowing >= tolerance
                        && evaluation.relative_error <= 2.0 * narrowing;
                    let message = if !finite {
                        "non-finite form factors".to_owned()
                    } else if dominated {
                        format!(
                            "estimated relative error {:.3e}, dominated by the rounding of the \
                             output to binary64 ({narrowing:.3e}), which no precision removes",
                            evaluation.relative_error
                        )
                    } else {
                        format!("estimated relative error {:.3e}", evaluation.relative_error)
                    };
                    let better = best
                        .as_ref()
                        .is_none_or(|b| evaluation.relative_error < b.relative_error);
                    if finite && better {
                        best = Some(evaluation);
                    }
                    message
                }
                Err(Error::Accuracy(message)) => message,
                Err(other) => return Err(other),
            };
            match self.next_precision(precision) {
                Some(next) if !dominated => precision = next,
                _ => {
                    return match best {
                        Some(best) if !strict => Ok(best),
                        _ => Err(Error::Accuracy(format!(
                            "top-loop form factors at {point:?}, mt = {mt}: tolerance {tolerance:.3e} \
                             not reached at {precision:?} ({failure})"
                        ))),
                    };
                }
            }
        }
    }

    /// The form factors of a slice of points, evaluated in parallel on the current rayon
    /// thread pool; element `i` of the result belongs to `points[i]`. Below 64 points, and on
    /// a platform without threads ([`crate::platform::THREADS`]), the evaluation runs on the
    /// calling thread.
    pub fn evaluate_batch<P>(&self, points: &[P], mt: f64) -> Vec<Result<Evaluation>>
    where
        P: Sync,
        for<'a> &'a P: Into<Point>,
    {
        // Below a few dozen points the thread hand-over costs more than the evaluation. On a
        // platform without threads there is no pool: rayon's global one would try to start
        // its threads before it falls back to this thread.
        if points.len() < 64 || !crate::platform::THREADS {
            let mut evaluator = self.clone();
            return points.iter().map(|p| evaluator.evaluate(p, mt)).collect();
        }
        points
            .par_iter()
            .with_min_len(32)
            .map_init(|| self.clone(), |evaluator, p| evaluator.evaluate(p, mt))
            .collect()
    }

    /// The form factors in double-double arithmetic and the estimate of their relative
    /// error, whatever its size.
    pub fn evaluate_double_double(
        &mut self,
        point: impl Into<Point>,
        mt: f64,
    ) -> Result<(FormFactors<DoubleFloat>, f64)> {
        let point = point.into();
        check_input(&point, mt)?;
        let bounded = evaluate_in(&mut self.double_double, &point, mt)?;
        Ok((bounded.form_factors, bounded.relative_error))
    }

    /// The form factors in MPFR arithmetic at `bits` binary digits (64 to
    /// [`MAX_MULTI_BITS`]) and the estimate of their relative error, whatever its size.
    pub fn evaluate_multi(
        &mut self,
        point: impl Into<Point>,
        mt: f64,
        bits: u32,
    ) -> Result<(FormFactors<Float>, f64)> {
        let point = point.into();
        check_input(&point, mt)?;
        let bounded = evaluate_in(self.multi_scalars(bits)?, &point, mt)?;
        Ok((bounded.form_factors, bounded.relative_error))
    }

    fn multi_scalars(&mut self, bits: u32) -> Result<&mut Scalars<Float>> {
        if !(MIN_MULTI_BITS..=MAX_MULTI_BITS).contains(&bits) {
            return Err(Error::InvalidInput(format!(
                "MPFR precision of {bits} bits is outside {MIN_MULTI_BITS}..={MAX_MULTI_BITS}"
            )));
        }
        let index = match self.multi.iter().position(|(b, _)| *b == bits) {
            Some(index) => index,
            None => {
                self.multi.push((bits, Scalars::new(Some(bits))?));
                self.multi.len() - 1
            }
        };
        Ok(&mut self.multi[index].1)
    }

    /// One attempt at the given precision: the binary64 value of the form factors with the
    /// error estimates, and the relative error in the Gram norm that the rounding of the
    /// values to binary64 alone causes ([`Core::narrowing`], the floor of any estimate of
    /// binary64 output at this point).
    fn attempt(
        &mut self,
        point: &Point,
        mt: f64,
        precision: Precision,
    ) -> Result<(Evaluation, f64)> {
        // Values of a wider arithmetic are rounded to binary64 on the way out: one rounding
        // per component, added to both bounds.
        fn narrow<T: Carrier>(bounded: Bounded<T>, precision: Precision) -> (Evaluation, f64) {
            let values = bounded
                .form_factors
                .values
                .map(|z| Complex::new(z.re.to_f64(), z.im.to_f64()));
            let (relative_error, form_factor_errors) = if precision == Precision::Double {
                (bounded.relative_error, bounded.form_factor_errors)
            } else {
                (
                    bounded.relative_error + bounded.narrowing,
                    std::array::from_fn(|i| {
                        bounded.form_factor_errors[i]
                            + f64::EPSILON / 2.0 * values[i].re.hypot(values[i].im)
                    }),
                )
            };
            let evaluation = Evaluation {
                form_factors: FormFactors { values },
                relative_error,
                form_factor_errors,
                precision,
            };
            (evaluation, bounded.narrowing)
        }
        Ok(match precision {
            Precision::Double => narrow(evaluate_in(&mut self.double, point, mt)?, precision),
            Precision::DoubleDouble => {
                narrow(evaluate_in(&mut self.double_double, point, mt)?, precision)
            }
            Precision::Multi(bits) => narrow(
                evaluate_in(self.multi_scalars(bits)?, point, mt)?,
                precision,
            ),
        })
    }
}

/// An evaluator with the default [`Options`], built once per process; clones of it are
/// cheap.
fn template() -> Result<&'static TopLoop> {
    static TEMPLATE: OnceLock<std::result::Result<TopLoop, String>> = OnceLock::new();
    TEMPLATE
        .get_or_init(|| TopLoop::new().map_err(|error| error.to_string()))
        .as_ref()
        .map_err(|message| Error::Unsupported(message.clone()))
}

thread_local! {
    static DEFAULT: std::cell::RefCell<Option<TopLoop>> = const { std::cell::RefCell::new(None) };
}

/// The form factors at one point with the default [`Options`], using an evaluator kept per
/// thread. See [`TopLoop::evaluate`].
pub fn form_factors(invariants: &Invariants<f64>, mt: f64) -> Result<FormFactors<f64>> {
    DEFAULT.with(|cell| {
        let mut slot = cell.borrow_mut();
        if slot.is_none() {
            *slot = Some(template()?.clone());
        }
        let evaluator = slot.as_mut().expect("the evaluator was just created");
        evaluator.evaluate(invariants, mt).map(|e| e.form_factors)
    })
}

/// The form factors of a slice of points with the default [`Options`], in parallel on the
/// current rayon thread pool. Fails with the error of the first point that cannot be
/// evaluated; use [`TopLoop::evaluate_batch`] to get one result per point.
///
/// The evaluators are cloned from one built once per process, so small batches do not pay
/// for building OneLoopMaster kernels.
pub fn form_factors_batch(points: &[Invariants<f64>], mt: f64) -> Result<Vec<FormFactors<f64>>> {
    template()?
        .evaluate_batch(points, mt)
        .into_iter()
        .map(|r| r.map(|e| e.form_factors))
        .collect()
}
