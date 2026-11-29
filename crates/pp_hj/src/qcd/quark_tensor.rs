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
//!
//! For the physical partons `p1`, `p2`, `p4` (MadGraph order, configuration `(l1, l2, l4)`
//! of [`crate::tensor::HelicityConfiguration`]) the class follows from the helicities
//! counted as incoming ([`helicity_class`], [`configuration_weights`]), and
//! [`helicity_structures`] gives the complex amplitudes `S_k` themselves with FeynKIT's
//! external states in MadGraph's phase conventions (chiral basis); the tests check that
//! they reproduce the Gram matrix and the classes. [`project`] inverts them: it returns
//! the coefficients `C_k` of an amplitude given by its eight helicity amplitudes.

use feynkit_kinematics::{FourMomentum, Helicity, WavefunctionKind};
use symbolica::domains::float::Complex;

use super::subprocess::{SlotInvariants, Subprocess};
use crate::tensor::HelicityConfiguration;
use crate::{Error, Result};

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

/// The role of a MadGraph leg (`p1`, `p2` or `p4`) of a quark subprocess.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Leg {
    /// The `psi` slot (slot 1): an incoming quark or an outgoing antiquark.
    Psi,
    /// The `psibar` slot (slot 2): an incoming antiquark or an outgoing quark.
    PsiBar,
    /// The gluon (slot 3).
    Gluon,
}

/// The roles of the legs `p1`, `p2`, `p4` of a quark subprocess (the slot table of
/// [`super::subprocess`]), or `None` for `g g > H g`.
fn legs(subprocess: Subprocess) -> Option<[Leg; 3]> {
    use Leg::{Gluon, Psi, PsiBar};
    Some(match subprocess {
        Subprocess::GgHg => return None,
        Subprocess::QQbarHg => [Psi, PsiBar, Gluon],
        Subprocess::QbarQHg => [PsiBar, Psi, Gluon],
        Subprocess::QgHq => [Psi, Gluon, PsiBar],
        Subprocess::GqHq => [Gluon, Psi, PsiBar],
        Subprocess::QbargHqbar => [PsiBar, Gluon, Psi],
        Subprocess::GqbarHqbar => [Gluon, PsiBar, Psi],
    })
}

/// The helicity class of a configuration `(l1, l2, l4)` (the helicities of the partons
/// `p1`, `p2`, `p4` in MadGraph order) of a quark subprocess: `None` for the four
/// configurations that violate helicity conservation along the massless quark line (and
/// for `g g > H g`).
///
/// With the helicities `lambda` counted as if every leg were incoming (an outgoing leg's
/// helicity flipped), the quark line conserves helicity when `lambda_psi = -lambda_psibar`,
/// and the configuration belongs to structure 1 when `lambda_gluon = lambda_psi`, to
/// structure 2 when `lambda_gluon = lambda_psibar` (checked against the explicit spinor
/// amplitudes of [`helicity_structures`]).
pub fn helicity_class(
    subprocess: Subprocess,
    configuration: HelicityConfiguration,
) -> Option<QuarkHelicityClass> {
    let legs = legs(subprocess)?;
    let physical = [configuration.l1(), configuration.l2(), configuration.l4()];
    let mut lambda = [0_i8; 3];
    for (index, (leg, helicity)) in legs.iter().zip(physical).enumerate() {
        let incoming = if index < 2 { helicity } else { -helicity };
        let slot = match leg {
            Leg::Psi => 0,
            Leg::PsiBar => 1,
            Leg::Gluon => 2,
        };
        lambda[slot] = incoming;
    }
    if lambda[0] != -lambda[1] {
        return None;
    }
    Some(if lambda[2] == lambda[0] {
        QuarkHelicityClass::First
    } else {
        QuarkHelicityClass::Second
    })
}

/// The polarisation-summed weight of one configuration: `|A|^2 = |C_k|^2 w_k` for a
/// configuration of class `k` ([`class_weights`]), zero for the others. The eight weights
/// add up to the Gram contraction.
pub fn configuration_weights(
    subprocess: Subprocess,
    configuration: HelicityConfiguration,
    k: &SlotInvariants,
) -> [f64; 2] {
    let w = class_weights(k);
    match helicity_class(subprocess, configuration) {
        Some(QuarkHelicityClass::First) => [w[0], 0.0],
        Some(QuarkHelicityClass::Second) => [0.0, w[1]],
        None => [0.0, 0.0],
    }
}

/// `slash(v)` for a complex four-vector with upper index `(E, x, y, z)` in the chiral
/// basis of FeynKIT and HELAS (`gamma^0` off-diagonal, `slash(p) = [[0, p0 - sigma.p],
/// [p0 + sigma.p, 0]]`).
fn slash(v: &[Complex<f64>; 4]) -> [[Complex<f64>; 4]; 4] {
    let zero = Complex::new(0.0, 0.0);
    let i = Complex::new(0.0, 1.0);
    let [v0, v1, v2, v3] = *v;
    let minus = v1 - i * v2;
    let plus = v1 + i * v2;
    [
        [zero, zero, v0 - v3, -minus],
        [zero, zero, -plus, v0 + v3],
        [v0 + v3, minus, zero, zero],
        [plus, v0 - v3, zero, zero],
    ]
}

/// The external state of a leg from FeynKIT (MadGraph's phase conventions).
fn state(momentum: &[f64; 4], kind: WavefunctionKind, helicity: i8) -> Result<[Complex<f64>; 4]> {
    let helicity = if helicity > 0 { Helicity::PLUS } else { Helicity::MINUS };
    let [e, x, y, z] = *momentum;
    let components = FourMomentum::from_args(e, x, y, z)
        .wavefunction(kind, helicity)
        .map_err(|error| Error::Kinematics(format!("external state: {error}")))?
        .into_components();
    <[Complex<f64>; 4]>::try_from(components)
        .map_err(|_| Error::Kinematics("FeynKIT returned a state with the wrong length".into()))
}

/// The helicity amplitudes of the two structures, `S_k = psibar Gamma_k^mu psi eps_mu`, of
/// a quark subprocess for the MadGraph momenta `[p1, p2, pH, p4]` (physical, positive
/// energies) and one configuration `(l1, l2, l4)` of the parton helicities, with
/// FeynKIT's external states in MadGraph's phase conventions: `u` (incoming quark), `vbar`
/// (incoming antiquark), `ubar` (outgoing quark), `v` (outgoing antiquark), `eps`
/// (incoming gluon) and `eps*` (outgoing gluon). The colour-stripped amplitude of a
/// contribution with coefficients `C_k` is `A = sum_k C_k S_k` (the colour factor
/// `T^a_ij` apart); `sum_hel S_j conj(S_k)` is the Gram matrix ([`gram_diagonal`]).
///
/// # Errors
/// [`Error::Unsupported`] for `g g > H g` (see [`crate::tensor`]); invalid momenta.
pub fn helicity_structures(
    subprocess: Subprocess,
    momenta: &[[f64; 4]; 4],
    configuration: HelicityConfiguration,
) -> Result<[Complex<f64>; 2]> {
    let (Some(legs), Some(slots)) = (legs(subprocess), subprocess.slot_momenta(momenta)) else {
        return Err(Error::Unsupported(
            "g g > H g has the helicity amplitudes of crate::tensor".into(),
        ));
    };
    let physical = [momenta[0], momenta[1], momenta[3]];
    let helicities = [configuration.l1(), configuration.l2(), configuration.l4()];
    let zero = Complex::new(0.0, 0.0);
    let (mut psi, mut psibar, mut eps) = ([zero; 4], [zero; 4], [zero; 4]);
    for (index, leg) in legs.iter().enumerate() {
        let incoming = index < 2;
        let (p, h) = (&physical[index], helicities[index]);
        match leg {
            Leg::Psi => {
                psi = state(p, if incoming { WavefunctionKind::U } else { WavefunctionKind::V }, h)?;
            }
            Leg::PsiBar => {
                psibar = state(
                    p,
                    if incoming { WavefunctionKind::VBar } else { WavefunctionKind::UBar },
                    h,
                )?;
            }
            Leg::Gluon => {
                eps = state(
                    p,
                    if incoming { WavefunctionKind::Epsilon } else { WavefunctionKind::EpsilonBar },
                    h,
                )?;
            }
        }
    }
    let sandwich = |matrix: &[[Complex<f64>; 4]; 4]| -> Complex<f64> {
        let mut sum = zero;
        for a in 0..4 {
            for b in 0..4 {
                sum = sum + psibar[a] * matrix[a][b] * psi[b];
            }
        }
        sum
    };
    let real = |v: &[f64; 4]| v.map(|x| Complex::new(x, 0.0));
    let dot = |a: &[Complex<f64>; 4], b: &[Complex<f64>; 4]| a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
    let [q1, q2, q3] = slots.map(|q| real(&q));
    let q3_slash = sandwich(&slash(&q3));
    let eps_slash = sandwich(&slash(&eps));
    let structure = |q: &[Complex<f64>; 4]| dot(q, &eps) * q3_slash - dot(q, &q3) * eps_slash;
    Ok([structure(&q1), structure(&q2)])
}

/// The coefficients `C_k` of the two structures from the helicity amplitudes `A(h)` of the
/// eight configurations (in [`HelicityConfiguration::ALL`] order) of a quark subprocess:
/// the projection `C_k = sum_h conj(S_k(h)) A(h) / G_kk` with the diagonal Gram matrix.
///
/// # Errors
/// As [`helicity_structures`].
pub fn project(
    subprocess: Subprocess,
    momenta: &[[f64; 4]; 4],
    amplitudes: &[Complex<f64>; 8],
    k: &SlotInvariants,
) -> Result<[Complex<f64>; 2]> {
    let g = gram_diagonal(k);
    let mut out = [Complex::new(0.0, 0.0); 2];
    for (configuration, amplitude) in HelicityConfiguration::ALL.iter().zip(amplitudes) {
        let s = helicity_structures(subprocess, momenta, *configuration)?;
        for j in 0..2 {
            out[j] = out[j] + s[j].conj() * *amplitude;
        }
    }
    Ok([
        Complex::new(out[0].re / g[0], out[0].im / g[0]),
        Complex::new(out[1].re / g[1], out[1].im / g[1]),
    ])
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

    /// The physical momenta of a `p p > H j` point in MadGraph order, from the
    /// validation point of the plugin rotated off the axes.
    fn madgraph_point() -> [[f64; 4]; 4] {
        [
            [500.0, 0.0, 0.0, 500.0],
            [500.0, 0.0, 0.0, -500.0],
            [5.0781249999999989e2, 1.0919109249939791e2, 4.3788030840236956e2, -1.9643491540070883e2],
            [4.9218750000000011e2, -1.0919109249939793e2, -4.3788030840236962e2, 1.9643491540070877e2],
        ]
    }

    #[test]
    fn spinor_helicity_amplitudes_give_the_gram_matrix_and_the_classes() {
        let momenta = madgraph_point();
        let dot = |a: &[f64; 4], b: &[f64; 4]| a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
        let (p1, p2, p4) = (momenta[0], momenta[1], momenta[3]);
        let sum = |a: &[f64; 4], b: &[f64; 4]| std::array::from_fn::<f64, 4, _>(|i| a[i] + b[i]);
        let diff = |a: &[f64; 4], b: &[f64; 4]| std::array::from_fn::<f64, 4, _>(|i| a[i] - b[i]);
        let s = dot(&sum(&p1, &p2), &sum(&p1, &p2));
        let t = dot(&diff(&p1, &p4), &diff(&p1, &p4));
        let u = dot(&diff(&p2, &p4), &diff(&p2, &p4));
        for subprocess in &Subprocess::ALL[1..] {
            let k = subprocess.slot_invariants(s, t, u).unwrap();
            let g = gram_diagonal(&k);
            let mut gram = [[c(0.0, 0.0); 2]; 2];
            let mut nonzero = 0;
            for configuration in HelicityConfiguration::ALL {
                let amplitudes = helicity_structures(*subprocess, &momenta, configuration).unwrap();
                let weights = configuration_weights(*subprocess, configuration, &k);
                for j in 0..2 {
                    let modulus = amplitudes[j].norm_squared();
                    assert!(
                        (modulus - weights[j]).abs() <= 1e-10 * g[j],
                        "{subprocess} {configuration} S{}: |S|^2 = {modulus}, weight {}",
                        j + 1,
                        weights[j]
                    );
                    for l in 0..2 {
                        gram[j][l] = gram[j][l] + amplitudes[j] * amplitudes[l].conj();
                    }
                }
                if weights.iter().any(|w| *w != 0.0) {
                    nonzero += 1;
                }
            }
            assert_eq!(nonzero, 4, "{subprocess}");
            for j in 0..2 {
                for l in 0..2 {
                    let expected = if j == l { g[j] } else { 0.0 };
                    assert!(
                        (gram[j][l].re - expected).abs() <= 1e-10 * g[0].max(g[1])
                            && gram[j][l].im.abs() <= 1e-10 * g[0].max(g[1]),
                        "{subprocess} G[{j}][{l}] = {:?}, expected {expected}",
                        gram[j][l]
                    );
                }
            }
            // The projection recovers the coefficients of an amplitude.
            let coefficients = [c(0.3, -1.2), c(-2.0, 0.7)];
            let amplitudes: [C; 8] = std::array::from_fn(|index| {
                let s = helicity_structures(*subprocess, &momenta, HelicityConfiguration::ALL[index]).unwrap();
                coefficients[0] * s[0] + coefficients[1] * s[1]
            });
            let projected = project(*subprocess, &momenta, &amplitudes, &k).unwrap();
            for j in 0..2 {
                let d = projected[j] - coefficients[j];
                assert!(d.norm_squared().sqrt() <= 1e-12, "{subprocess}: {projected:?}");
            }
        }
        assert!(helicity_structures(Subprocess::GgHg, &momenta, HelicityConfiguration::ALL[0]).is_err());
        assert!(helicity_class(Subprocess::GgHg, HelicityConfiguration::ALL[0]).is_none());
    }
}
