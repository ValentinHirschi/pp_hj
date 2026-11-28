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
//! error of the helicity-summed squared matrix element. If the result exceeds the tolerance
//! of the evaluator ([`Options::tolerance`], `1e-10` by default) the point is evaluated
//! again in double-double arithmetic and then with MPFR at 256, 512, ... bits; a point that
//! no allowed precision brings below the tolerance is an [`Error::Accuracy`], never a
//! silently inaccurate number. The returned [`Evaluation`] names the arithmetic used.
//!
//! The norm weighs each form factor with the length of its tensor structure. A form factor
//! whose structure is suppressed at a point (`F2` and `F3` in the soft limit, `F3` for
//! `t -> 0`, `F2` for `u -> 0`) is thus known as well as the amplitude needs it, and its own
//! relative error can exceed the bound; lower the tolerance if single form factors matter.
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
#[cfg(test)]
mod tests;

use rayon::prelude::*;
use symbolica::domains::float::{Complex, DoubleFloat, Float};

use crate::types::{FormFactors, Invariants};
use crate::{Error, Result};

use coefficients::{COEFFICIENTS, MAX_DEGREE, MONOMIALS};
use integrals::{Carrier, Functions, Scalars};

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

/// Settings of a [`TopLoop`] evaluator.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Options {
    /// Largest accepted estimate of the relative error of the amplitude (in the Gram norm,
    /// i.e. half the relative error of the helicity-summed squared matrix element).
    pub tolerance: f64,
    /// Arithmetic of the first attempt.
    pub start: Precision,
    /// Largest MPFR precision tried before a point is reported as [`Error::Accuracy`].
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

/// Result of one evaluation.
#[derive(Clone, Debug, PartialEq)]
pub struct Evaluation {
    /// The form factors `FF_1..FF_4` in GeV units (see the module documentation).
    pub form_factors: FormFactors<f64>,
    /// Estimated bound on the relative error of the amplitude in the Gram norm.
    pub relative_error: f64,
    /// Arithmetic that produced the returned value.
    pub precision: Precision,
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
    Mandelstam {
        /// `(p1 + p2)^2`.
        s: f64,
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

/// Rounding errors of one rational coefficient (powers, monomial sums, denominator and the
/// product with the function), in unit roundoffs.
const COEFFICIENT_ROUNDING: f64 = 32.0;
/// Smallest MPFR precision offered.
const MIN_MULTI_BITS: u32 = 64;

/// Dimensionless output of the generic core: the old `fflist` and the error bound.
struct Core<T: Carrier> {
    /// `fflist_1..4(s/mt^2, t/mt^2, mH^2/mt^2)`.
    values: [Complex<T>; 4],
    /// Estimated bound on the relative error of the amplitude in the Gram norm.
    relative_error: f64,
}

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
    for c in &COEFFICIENTS {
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
        bounds[c.form_factor as usize] += magnitude
            * (size * COEFFICIENT_ROUNDING * unit + functions.errors[c.function as usize]);
    }
    (values, bounds)
}

/// Gram matrix of the tensor structures summed over polarisations with `-g`, for invariants
/// in arbitrary common units (`u = mh2 - s - t`).
fn gram(s: f64, t: f64, u: f64) -> [[f64; 4]; 4] {
    let mut g = [[0f64; 4]; 4];
    g[0][0] = s * s * s * t / (2.0 * u);
    g[0][1] = -s * s * u / 4.0;
    g[0][2] = s * s * t * t / (4.0 * u);
    g[0][3] = s * s * t / 2.0;
    g[1][1] = s * u * u * u / (2.0 * t);
    g[1][2] = -s * t * u / 4.0;
    g[1][3] = -s * u * u / 2.0;
    g[2][2] = s * t * t * t / (2.0 * u);
    g[2][3] = s * t * t / 2.0;
    g[3][3] = s * t * u;
    for i in 0..4 {
        for j in 0..i {
            g[i][j] = g[j][i];
        }
    }
    g
}

/// `sum_ij F_i conj(F_j) G_ij`: the polarisation sum of the squared tensor `sum_i F_i T_i`
/// (without colour and coupling factors) at the invariants `s`, `t` and `u = mH^2 - s - t`.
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
    let weighted: f64 = (0..4).map(|i| bounds[i] * g[i][i].abs().sqrt()).sum();
    let relative_error = if weighted == 0.0 {
        0.0
    } else if norm2 > 0.0 && norm2.is_finite() && weighted.is_finite() {
        weighted / norm2.sqrt()
    } else {
        f64::INFINITY
    };
    Ok(Core {
        values,
        relative_error,
    })
}

/// Sensitivity of the amplitude to the rounding of an invariant `x` (in units of `mt^2`)
/// next to the threshold `x = 4`, where it behaves like `sqrt(x - 4)`.
fn threshold_sensitivity(x: f64, unit: f64) -> f64 {
    4.0 / (1.0 - 4.0 / x).abs().sqrt().max(unit.sqrt())
}

/// Scale the input, run the core and attach the old normalisation `i/(16 pi^2) mt^-3`.
fn evaluate_in<T: Carrier>(
    scalars: &mut Scalars<T>,
    point: &Point,
    mt: f64,
) -> Result<(FormFactors<T>, f64)> {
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
    };
    let Core {
        values,
        relative_error,
    } = core(scalars, &b, &tt, &uu)?;
    // Rounding of the scaled invariants themselves.
    let unit = T::unit_roundoff(bits);
    let (bf, sf) = (b.to_f64(), (b.clone() + &tt + &uu).to_f64());
    let input_error = unit
        * (cancellation + 4.0 + threshold_sensitivity(sf, unit) + threshold_sensitivity(bf, unit));
    let zero = scalars.zero();
    let pi = zero.pi();
    let normalisation = zero.one() / &(zero.from_i64(16) * &pi * &pi * &mt2 * &mt);
    let values = values.map(|z| Complex::new(-z.im * &normalisation, z.re * &normalisation));
    Ok((FormFactors { values }, relative_error + input_error))
}

fn check_input(point: &Point, mt: f64) -> Result<()> {
    let (s, t, u, mh2) = match *point {
        Point::Invariants { s, t, mh2 } => (s, t, mh2 - s - t, mh2),
        Point::Mandelstam { s, t, u } => (s, t, u, s + t + u),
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
    Ok(())
}

/// Evaluator of the finite-top one-loop form factors.
///
/// It owns the OneLoopMaster kernels of each working precision, so one instance serves one
/// thread; clone it for further threads, or use [`TopLoop::evaluate_batch`], which does so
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

    /// An evaluator with the given settings.
    pub fn with_options(options: Options) -> Result<Self> {
        if !(options.tolerance > 0.0) {
            return Err(Error::InvalidInput(format!(
                "the tolerance must be positive, got {}",
                options.tolerance
            )));
        }
        if let Precision::Multi(bits) = options.start
            && !(MIN_MULTI_BITS..=options.max_bits).contains(&bits)
        {
            return Err(Error::InvalidInput(format!(
                "the starting precision of {bits} bits is outside {MIN_MULTI_BITS}..={}",
                options.max_bits
            )));
        }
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
    /// [`Error::Kinematics`] is returned. [`Error::Accuracy`] means that the tolerance was
    /// not reached with [`Options::max_bits`] binary digits.
    pub fn evaluate(&mut self, point: impl Into<Point>, mt: f64) -> Result<Evaluation> {
        let point = point.into();
        check_input(&point, mt)?;
        let mut precision = self.options.start;
        loop {
            // A failed attempt (a kernel that returns NaN, an overflow) is retried one level up.
            let failure = match self.attempt(&point, mt, precision) {
                Ok((form_factors, relative_error)) => {
                    let finite = form_factors
                        .values
                        .iter()
                        .all(|z| z.re.is_finite() && z.im.is_finite());
                    if finite && relative_error <= self.options.tolerance {
                        return Ok(Evaluation {
                            form_factors,
                            relative_error,
                            precision,
                        });
                    }
                    format!("estimated relative error {relative_error:.3e}")
                }
                Err(Error::Accuracy(message)) => message,
                Err(other) => return Err(other),
            };
            precision = match precision {
                Precision::Double => Precision::DoubleDouble,
                Precision::DoubleDouble if self.options.max_bits >= 256 => Precision::Multi(256),
                Precision::Multi(bits) if bits.saturating_mul(2) <= self.options.max_bits => {
                    Precision::Multi(bits * 2)
                }
                _ => {
                    return Err(Error::Accuracy(format!(
                        "top-loop form factors at {point:?}, mt = {mt}: tolerance {:.3e} not reached at \
                         {precision:?} ({failure})",
                        self.options.tolerance
                    )));
                }
            };
        }
    }

    /// The form factors of a slice of points, evaluated in parallel on the current rayon
    /// thread pool; element `i` of the result belongs to `points[i]`.
    pub fn evaluate_batch<P>(&self, points: &[P], mt: f64) -> Vec<Result<Evaluation>>
    where
        P: Sync,
        for<'a> &'a P: Into<Point>,
    {
        // Below a few dozen points the thread hand-over costs more than the evaluation.
        if points.len() < 64 {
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
        evaluate_in(&mut self.double_double, &point, mt)
    }

    /// The form factors in MPFR arithmetic at `bits` binary digits (at least 64) and the
    /// estimate of their relative error, whatever its size.
    pub fn evaluate_multi(
        &mut self,
        point: impl Into<Point>,
        mt: f64,
        bits: u32,
    ) -> Result<(FormFactors<Float>, f64)> {
        let point = point.into();
        check_input(&point, mt)?;
        evaluate_in(self.multi_scalars(bits)?, &point, mt)
    }

    fn multi_scalars(&mut self, bits: u32) -> Result<&mut Scalars<Float>> {
        if bits < MIN_MULTI_BITS {
            return Err(Error::InvalidInput(format!(
                "MPFR precision of {bits} bits is below {MIN_MULTI_BITS}"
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

    /// One attempt at the given precision: the binary64 value of the form factors and the
    /// error estimate.
    fn attempt(
        &mut self,
        point: &Point,
        mt: f64,
        precision: Precision,
    ) -> Result<(FormFactors<f64>, f64)> {
        fn narrow<T: Carrier>(
            (form_factors, error): (FormFactors<T>, f64),
        ) -> (FormFactors<f64>, f64) {
            let values = form_factors
                .values
                .map(|z| Complex::new(z.re.to_f64(), z.im.to_f64()));
            (FormFactors { values }, error)
        }
        match precision {
            Precision::Double => evaluate_in(&mut self.double, point, mt).map(narrow),
            Precision::DoubleDouble => evaluate_in(&mut self.double_double, point, mt).map(narrow),
            Precision::Multi(bits) => evaluate_in(self.multi_scalars(bits)?, point, mt).map(narrow),
        }
    }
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
            *slot = Some(TopLoop::new()?);
        }
        let evaluator = slot.as_mut().expect("the evaluator was just created");
        evaluator.evaluate(invariants, mt).map(|e| e.form_factors)
    })
}

/// The form factors of a slice of points with the default [`Options`], in parallel on the
/// current rayon thread pool. Fails with the error of the first point that cannot be
/// evaluated; use [`TopLoop::evaluate_batch`] to get one result per point.
pub fn form_factors_batch(points: &[Invariants<f64>], mt: f64) -> Result<Vec<FormFactors<f64>>> {
    TopLoop::new()?
        .evaluate_batch(points, mt)
        .into_iter()
        .map(|r| r.map(|e| e.form_factors))
        .collect()
}
