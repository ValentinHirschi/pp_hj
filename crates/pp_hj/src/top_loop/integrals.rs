//! The scalar one-loop functions of the top loop, evaluated by HEPKit's OneLoopMaster, with
//! a bound on the error of each value.
//!
//! All functions are dimensionless: invariants are in units of `mt^2`, the internal mass and
//! the renormalisation scale are 1, and every invariant carries the Feynman `+i0`.
//!
//! # Error bounds
//!
//! MPFR values carry their own bound: Symbolica's `Float` lowers its precision whenever
//! digits cancel, and OneLoopMaster evaluates through such numbers. Binary64 and
//! double-double values do not, so their bounds are models of the form
//! `unit roundoff * amplification(kinematics)`, with amplifications that follow the known
//! cancellations of the closed forms and constants fitted to random points with
//! `mH^2/mt^2` between 1e-6 and 1e10 and `|t|/mt^2`, `|u|/mt^2` between 1e-12 and 1e10
//! (`tests::scan_scalar_functions`; on 120000 such points the largest error is 0.56 of its
//! bound). The fit holds up to a ratio of 1e8 (binary64) or 1e16 (double-double) between
//! the largest and the smallest of the invariants and the mass; beyond that the kernels are
//! not used and the caller moves to the next arithmetic. The 16 binary digits by which the
//! precision tracked by MPFR values is distrusted leave a factor of 20 on the same points.

use oneloop::{NativeEvaluator, NativeFloat, ScalarIntegral};
use symbolica::domains::float::{Complex, DoubleFloat, Float, RealLike};

use crate::{Error, Result};

/// Number of scalar functions, in the order of the generated coefficient table:
/// `1, B(s), B(t), B(u), B(b), T1(s), T1(t), T1(u), T2(s), T2(t), T2(u), D(s,t), D(s,u),
/// D(t,u)`.
const FUNCTIONS: usize = super::coefficients::FUNCTIONS;

/// Values of the scalar functions at one point and bounds on their absolute errors.
pub(super) struct Functions<T: NativeFloat> {
    pub(super) values: [Complex<T>; FUNCTIONS],
    pub(super) errors: [f64; FUNCTIONS],
}

/// An arithmetic the form factors can be evaluated in.
pub(super) trait Carrier: NativeFloat {
    /// `value` exactly, at `bits` binary digits where the precision is adjustable.
    fn lift(value: f64, bits: u32) -> Self;
    /// Relative error of one rounded operation at `bits` binary digits.
    fn unit_roundoff(bits: u32) -> f64;
    /// The error model of the fixed-precision kernels, or `None` for an arithmetic that
    /// tracks its own precision.
    const MODEL: Option<Model>;
    /// Bound on the absolute error of a value from the precision it tracks (zero for
    /// arithmetic that does not track any).
    fn tracked_error(value: &Complex<Self>) -> f64;
}

/// Constants of the error model of a fixed-precision arithmetic (see the module
/// documentation), in units of the unit roundoff.
pub(super) struct Model {
    /// Largest ratio between the largest and the smallest of `T`, `U`, `b` and 1 for which
    /// the kernels are used.
    hierarchy_limit: f64,
    /// Factor on the amplification of the one-mass triangle.
    triangle: f64,
    /// Factor on the amplification of the two-mass triangle next to the soft limit.
    soft_triangle: f64,
    /// Factor on the amplification of the box.
    box_integral: f64,
    /// Whether the box loses further digits like the square root of the hierarchy.
    box_hierarchy: bool,
}

impl Carrier for f64 {
    fn lift(value: f64, _: u32) -> Self {
        value
    }
    fn unit_roundoff(_: u32) -> f64 {
        2f64.powi(-53)
    }
    const MODEL: Option<Model> = Some(Model {
        hierarchy_limit: 1e8,
        triangle: 2.0,
        soft_triangle: 2.0,
        box_integral: 1.5,
        box_hierarchy: true,
    });
    fn tracked_error(_: &Complex<Self>) -> f64 {
        0.0
    }
}

impl Carrier for DoubleFloat {
    fn lift(value: f64, _: u32) -> Self {
        DoubleFloat::from(value)
    }
    fn unit_roundoff(_: u32) -> f64 {
        2f64.powi(-104)
    }
    const MODEL: Option<Model> = Some(Model {
        hierarchy_limit: 1e16,
        triangle: 8.0,
        soft_triangle: 4.0,
        box_integral: 3.0,
        box_hierarchy: false,
    });
    fn tracked_error(_: &Complex<Self>) -> f64 {
        0.0
    }
}

/// Binary digits by which the precision tracked by an MPFR value is distrusted.
const TRACKING_SLACK: i32 = 16;

impl Carrier for Float {
    fn lift(value: f64, bits: u32) -> Self {
        Float::with_val(bits, value)
    }
    fn unit_roundoff(bits: u32) -> f64 {
        2f64.powi(-(bits.min(1000) as i32))
    }
    const MODEL: Option<Model> = None;
    fn tracked_error(value: &Complex<Self>) -> f64 {
        let part =
            |x: &Float| x.to_f64().abs() * 2f64.powi(TRACKING_SLACK - x.prec().min(1000) as i32);
        part(&value.re) + part(&value.im)
    }
}

/// OneLoopMaster's two-, three- and four-point evaluators at one working precision.
#[derive(Clone)]
pub(super) struct Scalars<T: Carrier> {
    b0: NativeEvaluator<T>,
    c0: NativeEvaluator<T>,
    d0: NativeEvaluator<T>,
    zero: T,
    bits: u32,
}

/// `|z|` in binary64.
fn size<T: Carrier>(z: &Complex<T>) -> f64 {
    z.re.to_f64().hypot(z.im.to_f64())
}

/// Amplification of the rounding of an invariant `x` next to the threshold `x = 4`, where
/// the functions behave like `sqrt(x - 4)`; an invariant that rounds onto the threshold is
/// off by one unit roundoff.
fn threshold(x: f64, unit: f64) -> f64 {
    4.0 / (1.0 - 4.0 / x).abs().sqrt().max(unit.sqrt())
}

impl<T: Carrier> Scalars<T> {
    /// Evaluators at `bits` binary digits (`None`: the precision of a fixed-precision type).
    pub(super) fn new(bits: Option<u32>) -> Result<Self> {
        let bits = bits.or(T::FIXED_BITS).unwrap_or(T::DEFAULT_BITS);
        let build = |family| {
            NativeEvaluator::<T>::with_binary_precision(family, bits).map_err(|e| {
                Error::Unsupported(format!("OneLoopMaster {family:?} at {bits} bits: {e}"))
            })
        };
        Ok(Self {
            b0: build(ScalarIntegral::B0)?,
            c0: build(ScalarIntegral::C0)?,
            d0: build(ScalarIntegral::D0)?,
            zero: T::zero_at(bits),
            bits,
        })
    }

    /// A zero of the working precision, from which constants are made.
    pub(super) fn zero(&self) -> &T {
        &self.zero
    }

    /// Working precision in binary digits.
    pub(super) fn bits(&self) -> u32 {
        self.bits
    }

    fn real(&self, x: &T) -> Complex<T> {
        Complex::new(x.clone(), self.zero.clone())
    }

    fn finite_part(
        evaluator: &mut NativeEvaluator<T>,
        input: &[Complex<T>],
        zero: &T,
        what: &str,
    ) -> Result<Complex<T>> {
        let mut output = [
            Complex::new(zero.clone(), zero.clone()),
            Complex::new(zero.clone(), zero.clone()),
            Complex::new(zero.clone(), zero.clone()),
        ];
        // The input is finite and physical (checked before any kernel is called), so a
        // rejection is a range or accuracy problem of this arithmetic: report it as such,
        // and the caller moves on to the next precision (MPFR has a wide exponent range).
        evaluator
            .evaluate(input, &mut output)
            .map_err(|e| Error::Accuracy(format!("OneLoopMaster rejected the {what}: {e}")))?;
        let [finite, _, _] = output;
        if finite.re.is_finite() && finite.im.is_finite() {
            Ok(finite)
        } else {
            Err(Error::Accuracy(format!(
                "OneLoopMaster returned a non-finite {what}"
            )))
        }
    }

    /// `B(x) = B0(x; 1, 1) - B0(0; 1, 1)`: the finite part of the equal-mass bubble at `mu = m`.
    fn bubble(&mut self, x: &T) -> Result<Complex<T>> {
        let one = self.real(&self.zero.one());
        let input = [self.real(x), one.clone(), one.clone(), one];
        Self::finite_part(&mut self.b0, &input, &self.zero, "bubble")
    }

    /// `C0(0, x, y; 1, 1, 1)`.
    fn triangle(&mut self, x: &T, y: &T) -> Result<Complex<T>> {
        let (zero, one) = (self.real(&self.zero), self.real(&self.zero.one()));
        let input = [
            zero,
            self.real(x),
            self.real(y),
            one.clone(),
            one.clone(),
            one.clone(),
            one,
        ];
        Self::finite_part(&mut self.c0, &input, &self.zero, "triangle")
    }

    /// `D0(0, 0, 0, b; x, y; 1, 1, 1, 1)` with `x = (p1 + p2)^2` and `y = (p2 + p3)^2`.
    fn box_integral(&mut self, x: &T, y: &T, b: &T) -> Result<Complex<T>> {
        let (zero, one) = (self.real(&self.zero), self.real(&self.zero.one()));
        let input = [
            zero.clone(),
            zero.clone(),
            zero,
            self.real(b),
            self.real(x),
            self.real(y),
            one.clone(),
            one.clone(),
            one.clone(),
            one.clone(),
            one,
        ];
        Self::finite_part(&mut self.d0, &input, &self.zero, "box")
    }

    /// All scalar functions at `b = mH^2/mt^2`, `T = -t/mt^2`, `U = -u/mt^2`:
    ///
    /// ```text
    /// B(x)    = B0(x) - B0(0)              x in {s, t, u, b}
    /// T1(x)   = x C0(0, 0, x)              x in {s, t, u}
    /// T2(x)   = (b - x) C0(0, x, b)        x in {s, t, u}
    /// D(x, y) = x y D0(0, 0, 0, b; x, y)   (x, y) in {(s, t), (s, u), (t, u)}
    /// ```
    ///
    /// `T2(t)` and `T2(u)` are formed as `T1(b) - T1(x)`, which is exact and, for negative
    /// `x`, free of cancellation; `T2(s)` vanishes in the soft limit `s -> b` and is taken
    /// from the two-mass triangle itself.
    ///
    /// Fails with [`Error::Accuracy`] where the kernels of this arithmetic return a
    /// non-finite value or are outside the range in which their error model holds.
    pub(super) fn functions(&mut self, b: &T, tt: &T, uu: &T) -> Result<Functions<T>> {
        let s = b.clone() + tt + uu;
        let t = -tt.clone();
        let u = -uu.clone();
        let (bf, tf, uf) = (b.to_f64(), tt.to_f64().abs(), uu.to_f64().abs());
        let sf = s.to_f64();
        let hierarchy = {
            let scales = [tf, uf, bf.abs(), 1.0];
            scales.iter().copied().fold(0.0, f64::max)
                / scales.iter().copied().fold(f64::INFINITY, f64::min)
        };
        if let Some(model) = &T::MODEL
            && !(hierarchy <= model.hierarchy_limit)
        {
            return Err(Error::Accuracy(format!(
                "scale hierarchy {hierarchy:.1e} beyond the {:.0e} validated for {}-bit kernels",
                model.hierarchy_limit, self.bits
            )));
        }
        let scale = |z: Complex<T>, factor: &T| Complex::new(z.re * factor, z.im * factor);
        let subtract = |a: &Complex<T>, c: &Complex<T>| {
            Complex::new(a.re.clone() - &c.re, a.im.clone() - &c.im)
        };
        // `b - s = -(T + U)` without cancellation.
        let b_minus_s = -(tt.clone() + uu);
        let zero = self.zero.clone();
        let triangle_b = scale(self.triangle(&zero, b)?, b);
        let triangle_t = scale(self.triangle(&zero, &t)?, &t);
        let triangle_u = scale(self.triangle(&zero, &u)?, &u);
        let values = [
            self.real(&self.zero.one()),
            self.bubble(&s)?,
            self.bubble(&t)?,
            self.bubble(&u)?,
            self.bubble(b)?,
            scale(self.triangle(&zero, &s)?, &s),
            triangle_t.clone(),
            triangle_u.clone(),
            scale(self.triangle(&s, b)?, &b_minus_s),
            subtract(&triangle_b, &triangle_t),
            subtract(&triangle_b, &triangle_u),
            scale(self.box_integral(&s, &t, b)?, &(s.clone() * &t)),
            scale(self.box_integral(&s, &u, b)?, &(s.clone() * &u)),
            scale(self.box_integral(&t, &u, b)?, &(t.clone() * &u)),
        ];
        let errors = match &T::MODEL {
            None => std::array::from_fn(|k| T::tracked_error(&values[k])),
            Some(model) => {
                let unit = T::unit_roundoff(self.bits);
                let small = |x: f64| 1.0 / x.abs().max(1.0 / 16.0);
                let (threshold_s, threshold_b) = (threshold(sf, unit), threshold(bf, unit));
                // Bubble: `B = (B + 2) - 2` loses `2 / |B| ~ 12 / |x|` above the range of the
                // small-momentum series.
                let bubble = |k: usize, x: f64| {
                    unit * size(&values[k]) * (32.0 + 400.0 * small(x) + threshold(x, unit))
                };
                // One-mass triangle, the same with a smaller constant.
                let triangle = |value: &Complex<T>, x: f64| {
                    unit * size(value)
                        * model.triangle
                        * (16.0 + 30.0 * small(x) + threshold(x, unit))
                };
                // Two-mass triangle with nearly equal invariants: a divided difference.
                let soft = unit
                    * size(&values[8])
                    * model.soft_triangle
                    * (64.0
                        + 60.0 * (small(bf) + small(sf))
                        + 64.0 * (sf + bf.abs()) / (tf + uf) * (1.0 + 0.2 * small(bf))
                        + threshold_s
                        + threshold_b);
                // Box: `D = (dilogarithms) / beta` with `beta^2 = 1 - 4 (x + y - b) / (x y)`;
                // the dilogarithms are of size `L^2`, and their arguments lose digits like
                // the largest invariant.
                let box_error = |k: usize, x: f64, y: f64, with_s: bool| {
                    let largest = x.abs().max(y.abs()).max(bf.abs());
                    let log = (2.0 + largest).ln();
                    let beta = ((x * y - 4.0 * (x + y - bf)) / (x * y)).abs().sqrt();
                    let mut amplification = model.box_integral;
                    if model.box_hierarchy {
                        amplification *= 1.0 + hierarchy.sqrt() / 16.0;
                    }
                    let at_threshold = threshold_b + if with_s { threshold_s } else { 0.0 };
                    unit * (amplification
                        * ((32.0 * (std::f64::consts::PI.powi(2) + log * log)
                            + 4.0 * largest * log)
                            / beta
                            + 64.0 * size(&values[k]))
                        + at_threshold * size(&values[k]))
                };
                let triangle_b_error = triangle(&triangle_b, bf);
                [
                    0.0,
                    bubble(1, sf),
                    bubble(2, -tf),
                    bubble(3, -uf),
                    bubble(4, bf),
                    triangle(&values[5], sf),
                    triangle(&values[6], -tf),
                    triangle(&values[7], -uf),
                    soft,
                    triangle_b_error + triangle(&values[6], -tf),
                    triangle_b_error + triangle(&values[7], -uf),
                    box_error(11, sf, -tf, true),
                    box_error(12, sf, -uf, true),
                    box_error(13, -tf, -uf, false),
                ]
            }
        };
        Ok(Functions { values, errors })
    }
}
