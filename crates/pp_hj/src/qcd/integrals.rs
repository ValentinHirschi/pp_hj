//! One-scale integrals of the equal-mass one-loop functions, to all the orders in `eps`
//! that the one-loop quark amplitudes need, in binary64, double-double or MPFR.
//!
//! With the internal mass set to 1 and `z` an invariant in units of the mass squared (with
//! the Feynman `+i0`), the tadpole, the bubble and the triangle with one light-like leg
//! follow from
//!
//! ```text
//! L_k(z) = int_0^1 dw log^k(1 - w (1 - w) z - i0)                  k = 0..4,
//! J_k(z) = int_0^1 dw log^k(1 - w (1 - w) z - i0) / (w (1 - w))    k = 1..3 ,
//! ```
//!
//! (`L_1 = -B(z)` with `B = B0(z) - B0(0)` the finite bubble; `J_1 = log^2 y` with
//! `z = -(1 - y)^2 / y`), see [`super::one_loop`]. They are computed by double-exponential
//! (tanh-sinh) quadrature over `[0, 1/2]` (the integrands are symmetric under
//! `w -> 1 - w`).
//!
//! # Without cancellations
//!
//! The argument `f(w) = 1 - w (1 - w) z` is formed without cancellation on every branch,
//! from `z` and the distance to the threshold `tau = 1 - z/4`, which the caller supplies
//! accurately (it is formed from the masses and invariants before any rounding of `z`
//! matters, [`super::one_loop`]):
//!
//! * `z <= 0`: `log f = log1p(|z| w (1 - w))` (both terms positive);
//! * `w (1 - w) z < 1/2`: `log f = log1p(-w (1 - w) z)`;
//! * otherwise below the threshold (`0 < z <= 4`): `f = tau + z (1/2 - w)^2`, with
//!   `1/2 - w` taken from the quadrature rule;
//! * above the threshold: the zeros `w- = 2 / (z (1 + beta))`, `w+ = 1 - w-` with
//!   `beta = sqrt(-4 tau / z)` split `[0, 1/2]` at `w-`, `|f| = z |w - w-| |w+ - w|` with
//!   `w+ - w = beta + (w- - w)` on `[0, w-]` and `beta/2 + (1/2 - w)` on `[w-, 1/2]`
//!   (where `log f = log|f| - i pi`), every distance from the rule.
//!
//! Near the threshold, where `L_1 + 2 ~ sqrt(tau)` and the old form divided by `4 - z`,
//! the integrals are thus accurate to the working precision; the caller's combinations
//! need no division by `tau` either.
//!
//! # Rules and error estimates
//!
//! The quadrature is nested: the rule with step `h` reuses the nodes of the rule with step
//! `2h`, and the difference of the two is the quadrature estimate. For analytic integrands
//! with logarithmic end-point singularities the error falls like `exp(-c/h)`, so the
//! estimate is pessimistic once the finer rule has converged (it is of the size of the
//! error of the coarser rule). The steps are `1/64` in binary64, `1/256` in double-double
//! and `1/512` to `1/2048` in MPFR ([`Arithmetic::rule`]), with the end of the rule where
//! the weights fall below the unit roundoff.
//!
//! Added to the quadrature estimate is a rounding bound: every logarithm is taken to be
//! off by `8 u (1 + |log f|)` (`u` the unit roundoff; the arguments carry a few roundings,
//! the input `z` one), its powers by `k` times that, and the sums by `32 u` times the sums
//! of the absolute values of their terms. In MPFR the precision Symbolica tracks through
//! cancellations is a further floor. `tests::scan_against_references` checks the bounds
//! against 40-digit values.

use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

use symbolica::domains::float::{Complex, DoubleFloat, Float, FloatLike, RealLike};

use crate::kinematics::Scalar;

/// Step of the finest binary64 rule.
const STEP: f64 = 1.0 / 64.0;

/// Largest `|t|` of the binary64 tanh-sinh nodes: beyond it the weights are below `1e-60`
/// of the interval length (the logarithmic end-point singularities need the margin).
const T_MAX: f64 = 4.5;

/// `|z|` of a binary64 complex number.
pub(crate) fn cabs(z: &Complex<f64>) -> f64 {
    z.re.hypot(z.im)
}

/// `|z|` in binary64 of a complex number of any arithmetic.
pub(crate) fn size<T: RealLike>(z: &Complex<T>) -> f64 {
    z.re.to_f64().hypot(z.im.to_f64())
}

/// A tanh-sinh node on `[a, b]`: distances to both ends and the weight per unit length.
#[derive(Clone, Debug)]
pub struct Node<T> {
    /// `(x - a) / (b - a)`.
    from_left: T,
    /// `(b - x) / (b - a)`.
    from_right: T,
    /// Weight per unit interval length (`dx/dt * step / (b - a)`).
    weight: T,
    /// Whether the node belongs to the coarser rule (twice the step).
    coarse: bool,
}

/// The nodes of one nested tanh-sinh rule.
#[derive(Debug)]
pub struct Rule<T> {
    nodes: Vec<Node<T>>,
}

impl<T: Scalar> Rule<T> {
    /// The rule with step `step` up to `|t| <= t_max`, with nodes at the precision of
    /// `zero`.
    fn build(step: f64, t_max: f64, zero: &T) -> Self {
        let half_pi = zero.pi() / zero.from_i64(2);
        let one = zero.one();
        let two = zero.from_i64(2);
        let count = (t_max / step).round() as i64;
        // The step is a power of two: k * step is exact.
        let step_t = zero.from_rational(
            &symbolica::domains::rational::Rational::try_from(step).expect("a finite step"),
        );
        let mut nodes = Vec::with_capacity(2 * count as usize + 1);
        for k in -count..=count {
            let t = step_t.clone() * &zero.from_i64(k);
            let u = half_pi.clone() * &t.sinh();
            // x on [0, 1]: x = 1/(1 + e^{-2u}), 1 - x = 1/(1 + e^{2u}).
            let e = (two.clone() * &u).exp();
            let from_left = e.clone() / &(one.clone() + &e);
            let from_right = one.clone() / &(one.clone() + &e);
            let cosh_u = u.cosh();
            let weight = step_t.clone() * &half_pi * &t.cosh() / &(two.clone() * &cosh_u * &cosh_u);
            let positive = |x: &T| x.to_f64() > 0.0 || (x.is_finite() && *x > zero.zero());
            if !(weight.is_finite() && positive(&weight) && positive(&from_left) && positive(&from_right))
            {
                continue;
            }
            nodes.push(Node {
                from_left,
                from_right,
                weight,
                coarse: k % 2 == 0,
            });
        }
        Self { nodes }
    }
}

/// An arithmetic of the one-scale integrals and of the one-loop quark amplitudes:
/// binary64, double-double or MPFR.
pub trait Arithmetic: Scalar + Send + Sync + 'static {
    /// `value` exactly, at `bits` binary digits where the precision is adjustable.
    fn lift(value: f64, bits: u32) -> Self;
    /// Relative error of one rounded operation at `bits` binary digits.
    fn unit_roundoff(bits: u32) -> f64;
    /// Bound on the absolute error of a value from the precision it tracks (zero for an
    /// arithmetic that tracks none).
    fn tracked_error(value: &Self) -> f64;
    /// The rounding error `a b - fl(a b)` of the product of two binary64 numbers in this
    /// arithmetic (zero where such products are exact).
    fn product_error(a: f64, b: f64, bits: u32) -> Self;
    /// The quadrature rule of this arithmetic at `bits` binary digits (cached).
    fn rule(bits: u32) -> Arc<Rule<Self>>;
}

impl Arithmetic for f64 {
    fn lift(value: f64, _: u32) -> Self {
        value
    }
    fn unit_roundoff(_: u32) -> f64 {
        f64::EPSILON / 2.0
    }
    fn tracked_error(_: &Self) -> f64 {
        0.0
    }
    fn product_error(a: f64, b: f64, _: u32) -> Self {
        a.mul_add(b, -(a * b))
    }
    fn rule(_: u32) -> Arc<Rule<Self>> {
        static RULE: OnceLock<Arc<Rule<f64>>> = OnceLock::new();
        RULE.get_or_init(|| Arc::new(Rule::build(STEP, T_MAX, &0.0))).clone()
    }
}

impl Arithmetic for DoubleFloat {
    fn lift(value: f64, _: u32) -> Self {
        DoubleFloat::from(value)
    }
    fn unit_roundoff(_: u32) -> f64 {
        2f64.powi(-104)
    }
    fn tracked_error(_: &Self) -> f64 {
        0.0
    }
    fn product_error(_: f64, _: f64, _: u32) -> Self {
        // The product of two binary64 numbers is exact in double-double.
        DoubleFloat::from(0.0)
    }
    fn rule(_: u32) -> Arc<Rule<Self>> {
        static RULE: OnceLock<Arc<Rule<DoubleFloat>>> = OnceLock::new();
        RULE.get_or_init(|| Arc::new(Rule::build(1.0 / 256.0, t_max(106), &DoubleFloat::from(0.0))))
            .clone()
    }
}

/// Binary digits by which the precision tracked by an MPFR value is distrusted.
const TRACKING_SLACK: i32 = 16;

impl Arithmetic for Float {
    fn lift(value: f64, bits: u32) -> Self {
        Float::with_val(bits, value)
    }
    fn unit_roundoff(bits: u32) -> f64 {
        2f64.powi(-(bits.min(1000) as i32))
    }
    fn tracked_error(value: &Self) -> f64 {
        value.to_f64().abs() * 2f64.powi(TRACKING_SLACK - value.prec().min(1000) as i32)
    }
    fn product_error(_: f64, _: f64, bits: u32) -> Self {
        // Exact from 106 bits on; the MPFR rungs start at 256.
        Float::with_val(bits, 0.0)
    }
    fn rule(bits: u32) -> Arc<Rule<Self>> {
        static RULES: OnceLock<Mutex<HashMap<u32, Arc<Rule<Float>>>>> = OnceLock::new();
        let rules = RULES.get_or_init(|| Mutex::new(HashMap::new()));
        if let Some(rule) = rules.lock().unwrap_or_else(|e| e.into_inner()).get(&bits) {
            return rule.clone();
        }
        // Built outside the lock (it takes milliseconds); a concurrent build of the same
        // precision gives the same nodes.
        let step = if bits <= 256 {
            1.0 / 512.0
        } else if bits <= 512 {
            1.0 / 1024.0
        } else {
            1.0 / 2048.0
        };
        let rule = Arc::new(Rule::build(step, t_max(bits), &Float::with_val(bits + 32, 0.0)));
        let rule = Arc::new(Rule {
            nodes: rule
                .nodes
                .iter()
                .map(|n| {
                    let at = |x: &Float| {
                        let mut x = x.clone();
                        x.set_precision(bits);
                        x
                    };
                    Node {
                        from_left: at(&n.from_left),
                        from_right: at(&n.from_right),
                        weight: at(&n.weight),
                        coarse: n.coarse,
                    }
                })
                .collect(),
        });
        rules
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .entry(bits)
            .or_insert(rule)
            .clone()
    }
}

/// The end `t_max` of a rule at `bits` binary digits: the weights there, about
/// `exp(-2u)` with `u = (pi/2) sinh t`, are below `2^-bits` with a margin for the
/// `log^4` end-point singularities.
fn t_max(bits: u32) -> f64 {
    let target = 0.5 * f64::from(bits) * std::f64::consts::LN_2 + 40.0;
    (2.0 * target / std::f64::consts::PI).asinh()
}

/// The values of the one-scale integrals at one invariant, with error bounds.
#[derive(Clone, Debug)]
pub struct OneScale<T: FloatLike> {
    /// `L_0 .. L_4` (`L_0 = 1`).
    pub l: [Complex<T>; 5],
    /// `J_0 .. J_3` (`J_0` is not defined and set to zero).
    pub j: [Complex<T>; 4],
    /// Bounds on the absolute errors of `l`.
    pub l_errors: [f64; 5],
    /// Bounds on the absolute errors of `j`.
    pub j_errors: [f64; 4],
}

/// How `log f` is formed on a segment (module documentation).
enum Branch<T> {
    /// `z <= 0`: `log1p(|z| w (1 - w))` with `|z|` given.
    Spacelike(T),
    /// `0 < z <= 4` on `[0, 1/2]`: `log1p(-w (1 - w) z)` or `log(tau + z (1/2 - w)^2)`.
    Below,
    /// Above the threshold on `[0, w-]`: `log1p` or `log(z (w- - w) (beta + w- - w))`.
    BeforeRoot,
    /// Above the threshold on `[w-, 1/2]`: `log(z (w - w-) (beta/2 + 1/2 - w)) - i pi`.
    AfterRoot,
}

struct Sums<T> {
    fine_l: [Complex<T>; 5],
    coarse_l: [Complex<T>; 5],
    fine_j: [Complex<T>; 4],
    coarse_j: [Complex<T>; 4],
    /// `sum weight |log|^k`, `k = 0..4`, of the fine rule (binary64).
    abs_l: [f64; 5],
    /// `sum weight |log|^k / (w (1 - w))`, `k = 0..3`, of the fine rule (binary64).
    abs_j: [f64; 4],
}

impl<T: Arithmetic> OneScale<T> {
    /// The integrals at the invariant `z` (in units of the mass squared; finite) with the
    /// distance to the threshold `tau = 1 - z/4`, given accurately, at `bits` binary digits
    /// (ignored by the fixed-precision arithmetics).
    pub fn new(z: &T, tau: &T, bits: u32) -> Self {
        let zero = z.zero();
        let czero = Complex::new(zero.clone(), zero.clone());
        let mut sums = Sums {
            fine_l: std::array::from_fn(|_| czero.clone()),
            coarse_l: std::array::from_fn(|_| czero.clone()),
            fine_j: std::array::from_fn(|_| czero.clone()),
            coarse_j: std::array::from_fn(|_| czero.clone()),
            abs_l: [0.0; 5],
            abs_j: [0.0; 4],
        };
        let rule = T::rule(bits);
        let half = zero.one() / &zero.from_i64(2);
        if !(*z > zero) {
            let modulus = -z.clone();
            integrate(&rule, z, tau, &zero, &half, &Branch::Spacelike(modulus), None, &mut sums);
        } else if !(*tau < zero) {
            integrate(&rule, z, tau, &zero, &half, &Branch::Below, None, &mut sums);
        } else {
            let four = zero.from_i64(4);
            let beta = (-(four * tau) / z).sqrt();
            let lower = zero.from_i64(2) / &(z.clone() * &(zero.one() + &beta));
            // The length of [w-, 1/2] is beta/2 (no cancellation).
            let upper_length = beta.clone() * &half;
            let roots = Some((lower.clone(), beta));
            integrate(&rule, z, tau, &zero, &lower, &Branch::BeforeRoot, roots.clone(), &mut sums);
            integrate(&rule, z, tau, &lower, &upper_length, &Branch::AfterRoot, roots, &mut sums);
        }
        let unit = T::unit_roundoff(bits);
        let two = zero.from_i64(2);
        let four = zero.from_i64(4);
        let scale = |x: &Complex<T>, f: &T| Complex::new(x.re.clone() * f, x.im.clone() * f);
        let mut l: [Complex<T>; 5] = std::array::from_fn(|_| czero.clone());
        let mut j: [Complex<T>; 4] = std::array::from_fn(|_| czero.clone());
        let mut l_errors = [0.0; 5];
        let mut j_errors = [0.0; 4];
        l[0] = Complex::new(zero.one(), zero.clone());
        for k in 1..5 {
            // The coarse rule has twice the step: its weights are twice as large.
            let fine = scale(&sums.fine_l[k], &two);
            let coarse = scale(&sums.coarse_l[k], &four);
            let difference = Complex::new(fine.re.clone() - &coarse.re, fine.im.clone() - &coarse.im);
            let kf = k as f64;
            let rounding = 2.0
                * unit
                * (8.0 * kf * (sums.abs_l[k - 1] + sums.abs_l[k]) + 32.0 * sums.abs_l[k]);
            l_errors[k] = size(&difference)
                + rounding
                + T::tracked_error(&fine.re)
                + T::tracked_error(&fine.im);
            l[k] = fine;
        }
        for k in 1..4 {
            let fine = scale(&sums.fine_j[k], &two);
            let coarse = scale(&sums.coarse_j[k], &four);
            let difference = Complex::new(fine.re.clone() - &coarse.re, fine.im.clone() - &coarse.im);
            let kf = k as f64;
            let rounding = 2.0
                * unit
                * (8.0 * kf * (sums.abs_j[k - 1] + sums.abs_j[k]) + 32.0 * sums.abs_j[k]);
            j_errors[k] = size(&difference)
                + rounding
                + T::tracked_error(&fine.re)
                + T::tracked_error(&fine.im);
            j[k] = fine;
        }
        Self {
            l,
            j,
            l_errors,
            j_errors,
        }
    }
}

impl OneScale<f64> {
    /// The binary64 integrals at `z`, with `tau = 1 - z/4` formed from `z` (for tests
    /// and invariants away from the threshold).
    pub fn at(z: f64) -> Self {
        Self::new(&z, &(1.0 - z / 4.0), 53)
    }
}

/// Add `weight * log^k` (and `/ (w (1 - w))`) over the segment `[a, a + length]` for the
/// coarse and the fine rule.
#[allow(clippy::too_many_arguments)]
fn integrate<T: Arithmetic>(
    rule: &Rule<T>,
    z: &T,
    tau: &T,
    a: &T,
    length: &T,
    branch: &Branch<T>,
    roots: Option<(T, T)>,
    out: &mut Sums<T>,
) {
    let zero = z.zero();
    let one = zero.one();
    let half = one.clone() / &zero.from_i64(2);
    let minus_pi = -zero.pi();
    for node in &rule.nodes {
        let left = node.from_left.clone() * length;
        let right = node.from_right.clone() * length;
        let w = a.clone() + &left;
        let one_minus_w = one.clone() - &w;
        let product = w.clone() * &one_minus_w;
        let (modulus_log, negative) = match branch {
            Branch::Spacelike(modulus) => ((product.clone() * modulus).log1p(), false),
            Branch::Below => {
                let small = product.clone() * z;
                if small.to_f64() < 0.5 {
                    ((-small).log1p(), false)
                } else {
                    // 1/2 - w is the distance to the right end of [0, 1/2].
                    (
                        (tau.clone() + &(z.clone() * &right * &right)).log(),
                        false,
                    )
                }
            }
            Branch::BeforeRoot => {
                let small = product.clone() * z;
                if small.to_f64() < 0.5 {
                    ((-small).log1p(), false)
                } else {
                    let beta = &roots.as_ref().expect("roots above threshold").1;
                    // w- - w = right, w+ - w = beta + right.
                    (
                        (z.clone() * &right * &(beta.clone() + &right)).log(),
                        false,
                    )
                }
            }
            Branch::AfterRoot => {
                let beta = &roots.as_ref().expect("roots above threshold").1;
                // w - w- = left, w+ - w = beta/2 + (1/2 - w) = beta/2 + right.
                (
                    (z.clone() * &left * &(beta.clone() * &half + &right)).log(),
                    true,
                )
            }
        };
        let log = if negative {
            Complex::new(modulus_log, minus_pi.clone())
        } else {
            Complex::new(modulus_log, zero.clone())
        };
        let weight = node.weight.clone() * length;
        let inverse = one.clone() / &product;
        let weight_f = weight.to_f64();
        let inverse_f = inverse.to_f64();
        let log_size = size(&log);
        let mut power = Complex::new(one.clone(), zero.clone());
        let mut power_size = 1.0;
        out.abs_l[0] += weight_f;
        out.abs_j[0] += weight_f * inverse_f;
        for k in 1..5 {
            power = crate::kinematics::c_mul(&power, &log);
            power_size *= log_size;
            let lk = Complex::new(power.re.clone() * &weight, power.im.clone() * &weight);
            out.fine_l[k] = crate::kinematics::c_add(&out.fine_l[k], &lk);
            out.abs_l[k] += weight_f * power_size;
            if node.coarse {
                out.coarse_l[k] = crate::kinematics::c_add(&out.coarse_l[k], &lk);
            }
            if k < 4 {
                let jk = Complex::new(lk.re.clone() * &inverse, lk.im.clone() * &inverse);
                out.fine_j[k] = crate::kinematics::c_add(&out.fine_j[k], &jk);
                out.abs_j[k] += weight_f * power_size * inverse_f;
                if node.coarse {
                    out.coarse_j[k] = crate::kinematics::c_add(&out.coarse_j[k], &jk);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn first_orders_match_the_closed_forms() {
        // Below threshold (z < 0 and 0 < z < 4), the closed forms are real.
        for z in [-1.0e6, -317.0, -2.5, -1e-3, 0.37, 3.2, 3.999] {
            let one = OneScale::at(z);
            let (l1, j1) = if z < 0.0 {
                let beta = (1.0 - 4.0 / z).sqrt();
                // (beta + 1)/(beta - 1) = (beta + 1)^2 (-z)/4, without cancellation.
                let log = 2.0 * (beta + 1.0).ln() + (-z / 4.0).ln();
                (-2.0 + beta * log, log * log)
            } else {
                // 0 < z < 4: y on the unit circle, y = exp(i phi), log^2 y = -phi^2.
                let root = (4.0 / z - 1.0).sqrt();
                let phi = 2.0 * (1.0 / root).atan();
                (-2.0 + 2.0 * root * (1.0 / root).atan(), -phi * phi)
            };
            assert!((one.l[1].re - l1).abs() <= 1e-13 * l1.abs().max(1.0), "z={z}: L1 {} vs {l1}", one.l[1].re);
            assert!((one.j[1].re - j1).abs() <= 1e-13 * j1.abs().max(1e-6), "z={z}: J1 {} vs {j1}", one.j[1].re);
            assert!(one.l[1].im == 0.0 && one.j[1].im == 0.0);
        }
        // Above threshold: L1 = -2 + beta log((1+beta)/(1-beta)) - i pi beta and
        // J1 = (log((1-beta)/(1+beta)) + i pi)^2.
        for z in [4.001, 6.0, 33.3, 5.6e4, 3.0e7] {
            let one = OneScale::at(z);
            let beta = (1.0 - 4.0 / z).sqrt();
            // (1 + beta)/(1 - beta) = (1 + beta)^2 z/4.
            let log = 2.0 * (1.0 + beta).ln() + (z / 4.0).ln();
            let l1 = Complex::new(-2.0 + beta * log, -std::f64::consts::PI * beta);
            let y = Complex::new(-log, std::f64::consts::PI);
            let j1 = y * y;
            assert!(cabs(&(one.l[1] - l1)) <= 1e-13 * cabs(&l1), "z={z}: {:?} vs {:?}", one.l[1], l1);
            assert!(cabs(&(one.j[1] - j1)) <= 1e-13 * cabs(&j1), "z={z}: {:?} vs {:?}", one.j[1], j1);
            assert!(one.l_errors[4] < 1e-10 * cabs(&one.l[4]).max(1.0));
        }
    }

    #[test]
    fn the_threshold_is_resolved_with_an_accurate_distance() {
        // L1 + 2 = 2 r atan(1/r) below (r = sqrt(4/z - 1) = sqrt(tau / (1 - tau)) ...) and
        // beta (log((1+beta)/(1-beta)) - i pi) above: the combination the amplitudes use.
        for tau in [1e-3, 1e-9, 1e-15, -1e-15, -1e-9, -1e-3] {
            let z = 4.0 * (1.0 - tau);
            let one = OneScale::new(&z, &tau, 53);
            let expected = if tau > 0.0 {
                let root = (tau / (1.0 - tau)).sqrt();
                Complex::new(2.0 * root * (1.0 / root).atan(), 0.0)
            } else {
                let beta = (-4.0 * tau / z).sqrt();
                let log = 2.0 * (1.0 + beta).ln() + (z / 4.0).ln();
                Complex::new(beta * log, -std::f64::consts::PI * beta)
            };
            let got = Complex::new(one.l[1].re + 2.0, one.l[1].im);
            let error = cabs(&(got - expected));
            assert!(error <= 1e-14, "tau = {tau}: L1 + 2 = {got:?} vs {expected:?}");
            assert!(error <= one.l_errors[1], "tau = {tau}: {error:e} above the bound {:e}", one.l_errors[1]);
            // The same in double-double, with z and tau consistent at that precision (as
            // the amplitudes form them).
            let dd_tau = DoubleFloat::from(tau);
            let dd_z = DoubleFloat::from(4.0) * &(DoubleFloat::from(1.0) - &dd_tau);
            let dd = OneScale::new(&dd_z, &dd_tau, 106);
            let dd_l1 = Complex::new(dd.l[1].re.to_f64() + 2.0, dd.l[1].im.to_f64());
            assert!(cabs(&(dd_l1 - expected)) <= 1e-15, "tau = {tau}: double-double {dd_l1:?}");
            assert!(dd.l_errors[1] < 1e-28, "tau = {tau}: double-double bound {:e}", dd.l_errors[1]);
        }
    }

    #[test]
    fn higher_precision_rules_agree_and_bound_themselves() {
        for z in [-2.3e8, -317.0, 0.52, 3.999, 4.001, 886.0, 5.7e8] {
            let f = OneScale::at(z);
            let dd = OneScale::new(&DoubleFloat::from(z), &(DoubleFloat::from(1.0) - &(DoubleFloat::from(z) / &DoubleFloat::from(4.0))), 106);
            let mp = OneScale::new(
                &Float::with_val(256, z),
                &(Float::with_val(256, 1.0) - &(Float::with_val(256, z) / &Float::with_val(256, 4.0))),
                256,
            );
            for k in 1..5 {
                let reference = Complex::new(mp.l[k].re.to_f64(), mp.l[k].im.to_f64());
                let dd_value = Complex::new(dd.l[k].re.to_f64(), dd.l[k].im.to_f64());
                let scale = cabs(&reference).max(1e-300);
                assert!(cabs(&(f.l[k] - reference)) <= f.l_errors[k] + 2e-16 * scale, "z={z} L{k} binary64");
                assert!(cabs(&(dd_value - reference)) <= 2e-16 * scale, "z={z} L{k} double-double");
                assert!(dd.l_errors[k] <= 1e-26 * scale, "z={z} L{k} double-double bound {:e}", dd.l_errors[k]);
                assert!(mp.l_errors[k] <= 1e-60 * scale, "z={z} L{k} MPFR bound {:e}", mp.l_errors[k]);
            }
            for k in 1..4 {
                let reference = Complex::new(mp.j[k].re.to_f64(), mp.j[k].im.to_f64());
                let scale = cabs(&reference).max(1e-300);
                assert!(cabs(&(f.j[k] - reference)) <= f.j_errors[k] + 2e-16 * scale, "z={z} J{k} binary64");
                assert!(mp.j_errors[k] <= 1e-60 * scale, "z={z} J{k} MPFR bound {:e}", mp.j_errors[k]);
            }
        }
    }
}
