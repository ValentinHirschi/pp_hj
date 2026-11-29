//! The tensor basis of the plugin's `g g > H g` form factors and its map onto pp_hj's.
//!
//! The QCD plugin decomposes the `g g g H` vertex on the standard structures
//! `T_212, T_332, T_311, T_312` (its UFO model's `gggHTensStruc1..4QCD`), while pp_hj uses the
//! structures of the electroweak plugin ([`crate::tensor`]). With all-incoming gluon
//! momenta `q1, q2, q3` (`q3 = -pg`, the same as pp_hj's `P1, P2, P3`) and
//! `(ij) = qi.qj`, the plugin's structures are
//!
//! ```text
//! L1 = [(12) g^{12} - q2^1 q1^2] [(23) q1^3 - (13) q2^3] / (13)
//! L2 = [(23) g^{23} - q3^2 q2^3] [(13) q2^1 - (12) q3^1] / (12)
//! L3 = [(13) g^{31} - q1^3 q3^1] [(12) q3^2 - (23) q1^2] / (23)
//! L4 = g^{12} [(23) q1^3 - (13) q2^3] + g^{23} [(13) q2^1 - (12) q3^1]
//!    + g^{31} [(12) q3^2 - (23) q1^2] + q3^1 q1^2 q2^3 - q2^1 q3^2 q1^3
//! ```
//!
//! and, comparing term by term with pp_hj's `T1..T4` (`(12) = s/2`, `(13) = t/2`,
//! `(23) = u/2`),
//!
//! ```text
//! L1 = -(u/t) T1,   L2 = (t/s) T2,   L3 = -T3,   L4 = -T4 .
//! ```
//!
//! # Normalisations
//!
//! The plugin's amplitude coefficient of `L_j` is `i G^(2L+1) FF_j`, with the returned form
//! factor `FF_j` including the Yukawa coupling and the overall factor `1/(2 sqrt 2)`. pp_hj's
//! coefficient of `T_i` is `i (y / sqrt 2) G^(2L+1) F_i` (the prefactor of
//! [`crate::params`]), so
//!
//! ```text
//! F_1 = -(u/t) sqrt2 FF_1 / y,   F_2 = (t/s) sqrt2 FF_2 / y,   F_3 = -sqrt2 FF_3 / y,   F_4 = -sqrt2 FF_4 / y
//! ```
//!
//! up to one overall sign common to all form factors and loop orders, which the comparison
//! with the plugin's own one-loop form factors at grid points fixes ([`PLUGIN_SIGN`]).

use symbolica::domains::float::Complex;

/// The overall sign between the plugin's `g g > H g` amplitude and pp_hj's for the same
/// contribution, measured on the plugin's one-loop form factors at grid points (tests of
/// [`super::one_loop`]).
pub const PLUGIN_SIGN: f64 = 1.0;

/// The coefficients `w` of `C^pp_hj_i = w_i C^plugin_i` for the tensor coefficients, at
/// `(s, t, u)` (module documentation, without the overall sign).
pub fn coefficient_weights(s: f64, t: f64, u: f64) -> [f64; 4] {
    [-u / t, t / s, -1.0, -1.0]
}

/// pp_hj's form factors `F_i` of a contribution with Yukawa coupling `y` from the plugin's
/// returned form factors `FF_j` (module documentation).
pub fn from_plugin(ff: &[Complex<f64>; 4], s: f64, t: f64, u: f64, y: f64) -> [Complex<f64>; 4] {
    let w = coefficient_weights(s, t, u);
    let factor = PLUGIN_SIGN * std::f64::consts::SQRT_2 / y;
    std::array::from_fn(|i| Complex::new(ff[i].re * w[i] * factor, ff[i].im * w[i] * factor))
}

/// The plugin's returned form factors `FF_j` from pp_hj's `F_i` (the inverse of
/// [`from_plugin`]).
pub fn to_plugin(f: &[Complex<f64>; 4], s: f64, t: f64, u: f64, y: f64) -> [Complex<f64>; 4] {
    let w = coefficient_weights(s, t, u);
    let factor = PLUGIN_SIGN * y / std::f64::consts::SQRT_2;
    std::array::from_fn(|i| Complex::new(f[i].re * factor / w[i], f[i].im * factor / w[i]))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tensor::{LorentzProducts, contract_structures};

    fn dot(a: &[f64; 4], b: &[f64; 4]) -> f64 {
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
    }

    /// The plugin's structures contracted with three arbitrary (complex-free) vectors.
    fn linlo(q: &[[f64; 4]; 3], e: &[[f64; 4]; 3]) -> [f64; 4] {
        let [q1, q2, q3] = q;
        let [e1, e2, e3] = e;
        let p = |a: &[f64; 4], b: &[f64; 4]| dot(a, b);
        let (p12, p13, p23) = (p(q1, q2), p(q1, q3), p(q2, q3));
        let l1 = (p12 * p(e1, e2) - p(q2, e1) * p(q1, e2)) * (p23 * p(q1, e3) - p13 * p(q2, e3)) / p13;
        let l2 = (p23 * p(e2, e3) - p(q3, e2) * p(q2, e3)) * (p13 * p(q2, e1) - p12 * p(q3, e1)) / p12;
        let l3 = (p13 * p(e3, e1) - p(q1, e3) * p(q3, e1)) * (p12 * p(q3, e2) - p23 * p(q1, e2)) / p23;
        let l4 = p(e1, e2) * (p23 * p(q1, e3) - p13 * p(q2, e3))
            + p(e2, e3) * (p13 * p(q2, e1) - p12 * p(q3, e1))
            + p(e3, e1) * (p12 * p(q3, e2) - p23 * p(q1, e2))
            + p(q3, e1) * p(q1, e2) * p(q2, e3)
            - p(q2, e1) * p(q3, e2) * p(q1, e3);
        [l1, l2, l3, l4]
    }

    #[test]
    fn plugin_structures_are_rescaled_pp_hj_structures() {
        // A physical g g > H g point: P1 = p1, P2 = p2, P3 = -pg.
        let p1 = [500.0, 0.0, 0.0, 500.0];
        let p2 = [500.0, 0.0, 0.0, -500.0];
        let pg = [492.1875, -109.19109249939793, -437.88030840236962, 196.43491540070877];
        let q = [p1, p2, pg.map(|x| -x)];
        let e = [[0.3, 1.1, -0.7, 0.2], [1.3, -0.4, 0.9, 0.5], [-0.8, 0.6, 0.1, 1.7]];
        let cx = |x: f64| Complex::new(x, 0.0);
        let products = LorentzProducts {
            e1p2: cx(dot(&e[0], &q[1])),
            e1p3: cx(dot(&e[0], &q[2])),
            e2p1: cx(dot(&e[1], &q[0])),
            e2p3: cx(dot(&e[1], &q[2])),
            e3p1: cx(dot(&e[2], &q[0])),
            e3p2: cx(dot(&e[2], &q[1])),
            e1e2: cx(dot(&e[0], &e[1])),
            e1e3: cx(dot(&e[0], &e[2])),
            e2e3: cx(dot(&e[1], &e[2])),
        };
        let structures = contract_structures(
            &dot(&q[0], &q[1]),
            &dot(&q[0], &q[2]),
            &dot(&q[1], &q[2]),
            &products,
        );
        let t_pp: [f64; 4] = std::array::from_fn(|i| structures[i].re);
        let s = 2.0 * dot(&q[0], &q[1]);
        let t = 2.0 * dot(&q[0], &q[2]);
        let u = 2.0 * dot(&q[1], &q[2]);
        let l = linlo(&q, &e);
        let w = coefficient_weights(s, t, u);
        for i in 0..4 {
            // L_i = w_i T_i, i.e. C_pp T = C_plugin L requires C_pp_i = w_i C_plugin_i.
            assert!((l[i] - w[i] * t_pp[i]).abs() <= 1e-9 * l[i].abs().max(1.0), "{i}: {} vs {}", l[i], w[i] * t_pp[i]);
        }
        let ff = [Complex::new(1.0, 2.0), Complex::new(-3.0, 0.5), Complex::new(0.25, -1.0), Complex::new(2.0, 2.0)];
        let back = to_plugin(&from_plugin(&ff, s, t, u, 0.7), s, t, u, 0.7);
        for i in 0..4 {
            assert!((back[i].re - ff[i].re).abs() < 1e-13 && (back[i].im - ff[i].im).abs() < 1e-13);
        }
    }
}
