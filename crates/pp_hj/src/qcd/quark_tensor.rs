//! The two tensor structures of the quark channels, their polarisation-summed Gram matrix
//! and their helicity amplitudes.
//!
//! # Structures
//!
//! With the all-incoming slot momenta `q1` (`psi` leg), `q2` (`psibar` leg) and `q3`
//! (gluon) of [`super::subprocess`], the amplitude of a quark channel is
//! `T^a_ij sum_k C_k ubar(q2) Gamma_k^mu u(q1) eps_mu(q3)` with (the old UFO model's
//! `qqgHTensStruc1,2`)
//!
//! ```text
//! Gamma_1^mu = q1^mu qslash3 - (q1.q3) gamma^mu ,    Gamma_2^mu = q2^mu qslash3 - (q2.q3) gamma^mu .
//! ```
//!
//! Both are transverse in the gluon momentum, so the gluon polarisation sum is `-g`.
//!
//! # Gram matrix
//!
//! Summed over the quark spins and the gluon polarisations (a Dirac trace, in four
//! dimensions),
//!
//! ```text
//! sum |ubar Gamma_j u eps|^2 -> G = diag(|S12| S13^2, |S12| S23^2),   Sij = (qi + qj)^2 ,
//! ```
//!
//! the off-diagonal entry vanishing identically ([`gram_diagonal`]; checked against an
//! explicit numerical trace with Dirac matrices in the tests). The squared matrix element
//! of a quark subprocess is therefore
//!
//! ```text
//! |M|^2 = (4 / IDEN) (|C_1|^2 |S12| S13^2 + |C_2|^2 |S12| S23^2) ,
//! ```
//!
//! with the colour sum `C_F N = 4` and `IDEN` = 36 (`q q~`) or 96 (`q g`).
//!
//! # Helicity amplitudes
//!
//! Massless quarks conserve helicity, and each of the four non-vanishing helicity
//! configurations picks exactly one structure (spinor-helicity with the reference vector of
//! the gluon on the other quark leg):
//!
//! ```text
//! <2| Gamma_1.eps+ |1] = -<21> [13]^2 / sqrt2 ,  <2| Gamma_2.eps+ |1] = 0 ,
//! <2| Gamma_2.eps- |1] =  [12] <23>^2 / sqrt2 ,  <2| Gamma_1.eps- |1] = 0 ,
//! ```
//!
//! and the parity conjugates for the other quark helicity. So the helicity classes are
//! "the gluon helicity aligned with structure 1" and "with structure 2", each carried by two
//! parity-conjugate configurations with `|A|^2 = |C_k|^2 |S12| S_k3^2 / 2`
//! ([`QuarkHelicityClass`], [`class_weights`]); their sum is the Gram contraction.

use symbolica::domains::float::Complex;

use super::subprocess::SlotInvariants;

/// The diagonal of the polarisation-summed Gram matrix of `Gamma_1`, `Gamma_2` (the
/// off-diagonal entries vanish): `[|S12| S13^2, |S12| S23^2]`.
pub fn gram_diagonal(k: &SlotInvariants) -> [f64; 2] {
    [k.s12.abs() * k.s13 * k.s13, k.s12.abs() * k.s23 * k.s23]
}

/// The polarisation-summed contraction `sum_jk a_j conj(b_k) G_jk` (real part) of two
/// amplitudes given by their coefficients of `Gamma_1`, `Gamma_2`.
pub fn gram_product(a: &[Complex<f64>; 2], b: &[Complex<f64>; 2], k: &SlotInvariants) -> f64 {
    let g = gram_diagonal(k);
    (a[0].re * b[0].re + a[0].im * b[0].im) * g[0] + (a[1].re * b[1].re + a[1].im * b[1].im) * g[1]
}

/// The two helicity classes of a quark channel (module documentation).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum QuarkHelicityClass {
    /// The configurations carried by `Gamma_1`.
    First,
    /// The configurations carried by `Gamma_2`.
    Second,
}

/// The weights of the two helicity classes: one configuration of class `k` has
/// `|A|^2 = |C_k|^2 w_k`, `w = [|S12| S13^2 / 2, |S12| S23^2 / 2]`.
pub fn class_weights(k: &SlotInvariants) -> [f64; 2] {
    let g = gram_diagonal(k);
    [g[0] / 2.0, g[1] / 2.0]
}

#[cfg(test)]
mod tests {
    use super::*;

    type C = Complex<f64>;
    type M = [[C; 4]; 4];

    fn c(re: f64, im: f64) -> C {
        Complex::new(re, im)
    }

    fn zero() -> M {
        [[c(0.0, 0.0); 4]; 4]
    }

    fn mul(a: &M, b: &M) -> M {
        let mut out = zero();
        for i in 0..4 {
            for j in 0..4 {
                let mut sum = c(0.0, 0.0);
                for k in 0..4 {
                    let p = a[i][k] * b[k][j];
                    sum = sum + p;
                }
                out[i][j] = sum;
            }
        }
        out
    }

    fn add(a: &M, b: &M, factor: C) -> M {
        let mut out = *a;
        for i in 0..4 {
            for j in 0..4 {
                out[i][j] = out[i][j] + b[i][j] * factor;
            }
        }
        out
    }

    fn trace(a: &M) -> C {
        (0..4).fold(c(0.0, 0.0), |sum, i| sum + a[i][i])
    }

    /// Dirac matrices in the Dirac representation.
    fn gammas() -> [M; 4] {
        let mut g = [zero(); 4];
        // gamma^0 = diag(1, 1, -1, -1).
        for i in 0..4 {
            g[0][i][i] = c(if i < 2 { 1.0 } else { -1.0 }, 0.0);
        }
        // gamma^k = [[0, sigma_k], [-sigma_k, 0]].
        let sigma: [[[C; 2]; 2]; 3] = [
            [[c(0.0, 0.0), c(1.0, 0.0)], [c(1.0, 0.0), c(0.0, 0.0)]],
            [[c(0.0, 0.0), c(0.0, -1.0)], [c(0.0, 1.0), c(0.0, 0.0)]],
            [[c(1.0, 0.0), c(0.0, 0.0)], [c(0.0, 0.0), c(-1.0, 0.0)]],
        ];
        for k in 0..3 {
            for i in 0..2 {
                for j in 0..2 {
                    g[k + 1][i][j + 2] = sigma[k][i][j];
                    g[k + 1][i + 2][j] = c(-sigma[k][i][j].re, -sigma[k][i][j].im);
                }
            }
        }
        g
    }

    fn slash(g: &[M; 4], p: &[f64; 4]) -> M {
        let mut out = zero();
        for (mu, sign) in [(0, 1.0), (1, -1.0), (2, -1.0), (3, -1.0)] {
            out = add(&out, &g[mu], c(sign * p[mu], 0.0));
        }
        out
    }

    fn dot(a: &[f64; 4], b: &[f64; 4]) -> f64 {
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
    }

    /// `Gamma_k^mu` (upper index) for the slot momentum `qk`.
    fn structure(g: &[M; 4], qk: &[f64; 4], q3: &[f64; 4], mu: usize) -> M {
        let q3slash = slash(g, q3);
        let mut out = zero();
        out = add(&out, &q3slash, c(qk[mu], 0.0));
        add(&out, &g[mu], c(-dot(qk, q3), 0.0))
    }

    /// Massless momentum with the given energy and angles.
    fn massless(e: f64, theta: f64, phi: f64) -> [f64; 4] {
        [e, e * theta.sin() * phi.cos(), e * theta.sin() * phi.sin(), e * theta.cos()]
    }

    #[test]
    fn gram_matrix_equals_the_dirac_trace() {
        let g = gammas();
        let metric = [1.0, -1.0, -1.0, -1.0];
        // All-incoming massless momenta with arbitrary signs of the energies (the trace is
        // a polynomial in the momenta; crossing signs are checked through |S12|).
        let cases = [
            (massless(3.0, 0.4, 0.3), massless(2.0, 2.0, 1.7), massless(-1.5, 1.1, -0.6)),
            (massless(1.0, 0.2, 0.0), massless(-2.5, 1.9, 2.2), massless(4.0, 2.7, 0.9)),
        ];
        for (q1, q2, q3) in cases {
            let sq = |a: &[f64; 4], b: &[f64; 4]| 2.0 * dot(a, b);
            let k = SlotInvariants { s12: sq(&q1, &q2), s13: sq(&q1, &q3), s23: sq(&q2, &q3) };
            let gram = gram_diagonal(&k);
            for j in 0..2 {
                for l in 0..2 {
                    let qj = if j == 0 { &q1 } else { &q2 };
                    let ql = if l == 0 { &q1 } else { &q2 };
                    // sum_spins,pols = -g_{mu nu} Tr[q2slash Gamma_j^mu q1slash Gamma_l^nu],
                    // times the crossing sign of a fermion line with one outgoing leg.
                    let mut value = c(0.0, 0.0);
                    for mu in 0..4 {
                        let product = mul(
                            &mul(&mul(&slash(&g, &q2), &structure(&g, qj, &q3, mu)), &slash(&g, &q1)),
                            &structure(&g, ql, &q3, mu),
                        );
                        value = value + trace(&product) * c(-metric[mu], 0.0);
                    }
                    let crossing = if k.s12 < 0.0 { -1.0 } else { 1.0 };
                    let expected = if j == l { gram[j] } else { 0.0 };
                    let got = crossing * value.re;
                    assert!(
                        (got - expected).abs() <= 1e-12 * gram[0].abs().max(gram[1].abs()),
                        "G[{j}][{l}] = {got}, expected {expected}"
                    );
                    assert!(value.im.abs() <= 1e-12 * gram[0].abs().max(gram[1].abs()));
                }
            }
            let w = class_weights(&k);
            assert_eq!(2.0 * (w[0] + w[1]), gram[0] + gram[1]);
        }
    }
}
