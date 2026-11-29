//! One-scale integrals of the equal-mass one-loop functions, to all the orders in `eps`
//! that the one-loop quark amplitudes need.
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
//! `w -> 1 - w`), split at the zero `w- = 2 / (z (1 + sqrt(1 - 4/z)))` of the argument above
//! the threshold `z = 4`, where the logarithm becomes `log|..| - i pi`. Every logarithm is
//! formed without cancellation: `ln_1p(-w (1 - w) z)` where that is small,
//! `(1 - z/4) + z (1/2 - w)^2` below the threshold and `z |w - w-| |w+ - w|` above it, with
//! the distances to the end points supplied by the quadrature rule itself.
//!
//! The quadrature is nested: the rule with step `h` reuses the nodes of the rule with step
//! `2h`, and the difference of the two is the error estimate. For analytic integrands with
//! logarithmic end-point singularities the error falls like `exp(-c/h)`, so the estimate
//! is very pessimistic once the finer rule has converged (it is of the size of the error
//! of the coarser rule).

use symbolica::domains::float::Complex;

/// Step of the finest rule.
const STEP: f64 = 1.0 / 64.0;

/// Largest `|t|` of the tanh-sinh nodes: beyond it the weights are below `1e-200` of the
/// interval length.
const T_MAX: f64 = 4.5;

/// `|z|`.
pub(crate) fn cabs(z: &Complex<f64>) -> f64 {
    z.re.hypot(z.im)
}

/// A tanh-sinh node on `[a, b]`: distances to both ends and the weight per unit length.
#[derive(Clone, Copy)]
struct Node {
    /// `(x - a) / (b - a)`.
    from_left: f64,
    /// `(b - x) / (b - a)`.
    from_right: f64,
    /// Weight per unit interval length (`dx/dt * STEP / (b - a)`).
    weight: f64,
    /// Whether the node belongs to the coarser rule (step `2 STEP`).
    coarse: bool,
}

fn nodes() -> &'static [Node] {
    static NODES: std::sync::OnceLock<Vec<Node>> = std::sync::OnceLock::new();
    NODES.get_or_init(|| {
        let half_pi = std::f64::consts::FRAC_PI_2;
        let count = (T_MAX / STEP).round() as i64;
        let mut list = Vec::with_capacity(2 * count as usize + 1);
        for k in -count..=count {
            let t = k as f64 * STEP;
            let u = half_pi * t.sinh();
            // x on [0, 1]: x = 1/(1 + e^{-2u}), 1 - x = 1/(1 + e^{2u}).
            let from_left = 1.0 / (1.0 + (-2.0 * u).exp());
            let from_right = 1.0 / (1.0 + (2.0 * u).exp());
            let cosh_u = u.cosh();
            let weight = STEP * half_pi * t.cosh() / (2.0 * cosh_u * cosh_u);
            if !(weight > 0.0) || from_left == 0.0 || from_right == 0.0 {
                continue;
            }
            list.push(Node {
                from_left,
                from_right,
                weight,
                coarse: k % 2 == 0,
            });
        }
        list
    })
}

/// The values of the one-scale integrals at one invariant, with error estimates.
#[derive(Clone, Debug)]
pub struct OneScale {
    /// `L_0 .. L_4` (`L_0 = 1`).
    pub l: [Complex<f64>; 5],
    /// `J_0 .. J_3` (`J_0` is not defined and set to zero).
    pub j: [Complex<f64>; 4],
    /// Error estimates of `l` (absolute).
    pub l_errors: [f64; 5],
    /// Error estimates of `j` (absolute).
    pub j_errors: [f64; 4],
}

/// The logarithm `log(1 - w (1 - w) z - i0)` from the distances of `w` to a sub-interval's
/// ends (module documentation).
struct Segment {
    /// Left end.
    a: f64,
    /// Right end.
    b: f64,
    /// Whether the argument is negative inside (between the two zeros above threshold).
    negative: bool,
}

/// Add `weight * f(log)` over a segment, for the coarse and the fine rule.
fn integrate(z: f64, segment: &Segment, roots: Option<(f64, f64)>, out: &mut Sums) {
    let length = segment.b - segment.a;
    for node in nodes() {
        let left = node.from_left * length;
        let right = node.from_right * length;
        let w = segment.a + left;
        let small = w * (1.0 - w) * z;
        let modulus_log = if small.abs() < 0.5 {
            (-small).ln_1p()
        } else if let Some((lower, upper)) = roots {
            // |1 - w(1-w) z| = z |w - w-| |w+ - w|, with the distance to the nearer root
            // taken from the rule.
            let to_lower = if (segment.b - lower).abs() <= f64::EPSILON * lower.abs().max(1e-300) {
                right
            } else if (segment.a - lower).abs() <= f64::EPSILON * lower.abs().max(1e-300) {
                left
            } else {
                (w - lower).abs()
            };
            (z * to_lower * (upper - w).abs()).ln()
        } else {
            // Below threshold: (1 - z/4) + z (1/2 - w)^2, with 1/2 - w from the rule when
            // the segment ends at 1/2.
            let to_half = if segment.b == 0.5 { right } else { 0.5 - w };
            ((1.0 - z / 4.0) + z * to_half * to_half).ln()
        };
        let log = if segment.negative {
            Complex::new(modulus_log, -std::f64::consts::PI)
        } else {
            Complex::new(modulus_log, 0.0)
        };
        let weight = node.weight * length;
        let inverse = 1.0 / (w * (1.0 - w));
        let mut power = Complex::new(1.0, 0.0);
        for k in 1..5 {
            power = power * log;
            let lk = power * Complex::new(weight, 0.0);
            out.fine_l[k] = out.fine_l[k] + lk;
            if node.coarse {
                out.coarse_l[k] = out.coarse_l[k] + lk;
            }
            if k < 4 {
                let jk = lk * Complex::new(inverse, 0.0);
                out.fine_j[k] = out.fine_j[k] + jk;
                if node.coarse {
                    out.coarse_j[k] = out.coarse_j[k] + jk;
                }
            }
        }
    }
}

struct Sums {
    fine_l: [Complex<f64>; 5],
    coarse_l: [Complex<f64>; 5],
    fine_j: [Complex<f64>; 4],
    coarse_j: [Complex<f64>; 4],
}

impl OneScale {
    /// The integrals at the invariant `z` (in units of the mass squared; finite).
    pub fn new(z: f64) -> Self {
        let zero = Complex::new(0.0, 0.0);
        let mut sums = Sums {
            fine_l: [zero; 5],
            coarse_l: [zero; 5],
            fine_j: [zero; 4],
            coarse_j: [zero; 4],
        };
        if z > 4.0 {
            let beta = (1.0 - 4.0 / z).sqrt();
            let lower = 2.0 / (z * (1.0 + beta));
            let upper = 1.0 - lower;
            let roots = Some((lower, upper));
            integrate(z, &Segment { a: 0.0, b: lower, negative: false }, roots, &mut sums);
            integrate(z, &Segment { a: lower, b: 0.5, negative: true }, roots, &mut sums);
        } else {
            integrate(z, &Segment { a: 0.0, b: 0.5, negative: false }, None, &mut sums);
        }
        let two = Complex::new(2.0, 0.0);
        let mut l = [zero; 5];
        let mut j = [zero; 4];
        let mut l_errors = [0.0; 5];
        let mut j_errors = [0.0; 4];
        l[0] = Complex::new(1.0, 0.0);
        for k in 1..5 {
            // The coarse rule has twice the step: its weights are twice as large.
            let fine = sums.fine_l[k] * two;
            let coarse = sums.coarse_l[k] * Complex::new(4.0, 0.0);
            l[k] = fine;
            l_errors[k] = cabs(&(fine - coarse)) + 64.0 * f64::EPSILON * cabs(&fine);
        }
        for k in 1..4 {
            let fine = sums.fine_j[k] * two;
            let coarse = sums.coarse_j[k] * Complex::new(4.0, 0.0);
            j[k] = fine;
            j_errors[k] = cabs(&(fine - coarse)) + 64.0 * f64::EPSILON * cabs(&fine);
        }
        Self { l, j, l_errors, j_errors }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn first_orders_match_the_closed_forms() {
        // Below threshold (z < 0 and 0 < z < 4), the closed forms are real.
        for z in [-1.0e6, -317.0, -2.5, -1e-3, 0.37, 3.2, 3.999] {
            let one = OneScale::new(z);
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
            let one = OneScale::new(z);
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
}
