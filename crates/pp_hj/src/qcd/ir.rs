//! The infrared structure of the two-loop QCD amplitudes and their finite remainder.
//!
//! # The one-loop amplitude sets the poles
//!
//! The one-loop amplitudes (the leading order of every subprocess) are finite. The
//! renormalised two-loop amplitude of each Yukawa coupling has the poles of Catani's
//! operator acting on the full `d`-dimensional one-loop amplitude of the same coupling,
//! so that, in the form factors of [`super::one_loop`] (pp_hj's normalisation, the same
//! map at one and two loops; or the plugin's, which differs by that common map),
//!
//! ```text
//! F2(eps)|poles = 1/(8 pi^2) Ihat(eps) F1(eps),
//! Ihat(eps) = sum_i sum_(j != i) T_i.T_j / (2 T_i^2) [T_i^2 / eps^2 + gamma_i / eps] (-mu^2 / (s_ij + i0))^eps ,
//! ```
//!
//! with the three partons `p1, p2` (incoming) and `p4` (outgoing), `s_ij = 2 sigma_ij
//! p_i.p_j` (`sigma_ij = +1` if both are incoming or both outgoing, `-1` otherwise), so
//! `s_12 = s`, `s_14 = t`, `s_24 = u` in pp_hj's convention, and
//!
//! * `T_i^2 = C_A` for a gluon and `C_F` for a quark or antiquark; for three partons the
//!   colour correlators are numbers: `T_i.T_j = -C_A/2` for every pair with a gluon, and
//!   `T_q.T_qbar = C_A/2 - C_F` for the two ends of the quark line;
//! * `gamma_g = 11/6 C_A - 2/3 T_R nf = beta_0/2`, `gamma_q = 3/2 C_F`, with `nf` the
//!   light flavours of the options (the heavy quarks are decoupled);
//! * `(-mu^2/(s_ij + i0))^eps = exp(eps L_ij)`, `L_ij = ln(mu^2/|s_ij|) + i pi` for the
//!   pair of incoming partons and `ln(mu^2/|s_ij|)` for the others.
//!
//! The pieces that carry the poles are `ytqcd` (against the one-loop `top`) and `ybqcd`
//! (against `bottom`); the pieces with a closed heavy-quark loop (`ytmt`, `ytmb`, `ybmb`,
//! `ybmt`) are finite after UV renormalisation (the heavy quarks are decoupled), see
//! [`infrared_partner`].
//!
//! # The normalisation in `eps`
//!
//! The plugin's amplitude files write the one-loop amplitude with the per-loop factor
//! `(2 pi)^(-d) pi^(d/2) e^(-eps gammaE) = S_eps / (16 pi^2)`, `S_eps = (4 pi)^eps
//! e^(-eps gammaE)`, and the two-loop amplitude with `2^(-8+2 eps) e^(-2 eps gammaE)
//! pi^(-4+eps) Gamma(1 - eps)`, i.e. the square of the one-loop factor times
//! `(4 pi)^(-eps) Gamma(1 - eps)`; the master integrals are normalised with
//! `e^(eps gammaE)` per loop (the one-loop tadpole of the grid is
//! `e^(eps gammaE) Gamma(1 + eps)`, the two-loop one its square). Relative to the
//! one-loop amplitude, every extra loop therefore carries
//!
//! ```text
//! alpha_s/(4 pi) c(eps),   c(eps) = e^(-eps gammaE) Gamma(1 - eps) = 1 + zeta_2/2 eps^2 + O(eps^3)
//! ```
//!
//! beyond the MSbar convention with `S_eps` absorbed in the coupling and
//! `e^(eps gammaE)`-normalised loop integrals (it is the convention in which the coupling
//! absorbs `(4 pi)^eps / Gamma(1 - eps)` per loop). Catani's operator in that MSbar
//! convention is `I^(1)(eps) = e^(eps gammaE)/Gamma(1 - eps) Ihat(eps)`, so the prefactor
//! cancels: `c(eps) I^(1)(eps) = Ihat(eps)` exactly. The pole checks confirm `c` to `O(eps)`
//! (an `O(eps)` term would shift every `eps^-1` coefficient by itself times the `eps^-2`
//! one); its `eps^2` term, invisible in the poles, follows from the explicit factors of the
//! files.
//!
//! The sign of the imaginary part: Catani's paper writes the phase as `e^(-i lambda_ij
//! pi)`; with the plugin's amplitudes (Feynman's `+i0`, the master integrals of the grid)
//! the poles cancel with `e^(+i pi)` for the pair of incoming partons, which is the form
//! `(-mu^2/(s_ij + i0))^eps` above.
//!
//! # The finite remainder
//!
//! ```text
//! F^(2) = [F2(eps) - 1/(8 pi^2) Ihat(eps) F1(eps)]_(eps^0)
//!       = F2^(0) - 1/(8 pi^2) (Ihat_-2 F1^(2) + Ihat_-1 F1^(1) + Ihat_0 F1^(0)) ,
//! ```
//!
//! which needs the one-loop amplitude to `eps^2`. It is the Catani remainder of the
//! two-loop amplitude in the MSbar convention above (`S_eps = (4 pi)^eps e^(-eps gammaE)`
//! per loop, `I^(1)` with the prefactor `e^(eps gammaE)/Gamma(1 - eps)`): since the bracket
//! is finite, the factor `1/c(eps)` that converts the plugin's two-loop amplitude to that
//! convention does not change its `eps^0` coefficient. (Subtracting `I^(1)` itself from
//! the plugin's amplitude would differ by `zeta_2/2` times the `eps^-2` coefficient.) The
//! squared remainder of `2 Re(A2 conj A1)` is `2 Re(F^(2) conj A1^(0))`, which equals
//! `[2 Re <A1|A2>]_(eps^0) - [2 Re <A1|Ihat|A1>]_(eps^0) / (8 pi^2)` because `F^(2)` is
//! finite: the amplitude-level and squared definitions coincide. The bilinear form is the
//! four-dimensional one of the tensor structures (tHV); the remainder of `|A2|^2` is not
//! defined at this order.
//!
//! The remainder depends on the renormalisation scale through `alpha_s`, the MSbar masses
//! and Yukawa couplings (as the amplitude) and through `Ihat`; see
//! [`super::evaluator`] for the scale of the masses and Yukawa couplings.

use symbolica::domains::float::Complex;

use super::subprocess::Subprocess;
use crate::{Contribution, Error, Result};

type C = Complex<f64>;

/// One contribution at one order: form factors `F1..F4` (zeros beyond the quark channels'
/// two) and bounds on their absolute errors.
pub type Amplitude = ([C; 4], [f64; 4]);

/// `C_A = N`.
pub const CA: f64 = 3.0;
/// `C_F = (N^2 - 1)/(2 N)`.
pub const CF: f64 = 4.0 / 3.0;
/// `T_R`.
pub const TR: f64 = 0.5;
/// `zeta(2) = pi^2/6`.
pub const ZETA2: f64 = std::f64::consts::PI * std::f64::consts::PI / 6.0;

/// The factor of the infrared poles of the two-loop form factors: `1/(8 pi^2)`
/// (`g_s^2/(8 pi^2) = alpha_s/(2 pi)`, module documentation).
pub const IR_FACTOR: f64 = 1.0 / (8.0 * std::f64::consts::PI * std::f64::consts::PI);

/// The Taylor coefficients `eps^0, eps^1, eps^2` of `c(eps) = e^(-eps gammaE) Gamma(1 - eps)`,
/// the plugin's factor per extra loop beyond the MSbar convention with `S_eps =
/// (4 pi)^eps e^(-eps gammaE)` per loop (module documentation).
pub const PLUGIN_LOOP_FACTOR: [f64; 3] = [1.0, 0.0, 0.5 * ZETA2];

/// `beta_0 = 11/3 C_A - 4/3 T_R nf`.
pub fn beta0(nf: u8) -> f64 {
    11.0 / 3.0 * CA - 4.0 / 3.0 * TR * f64::from(nf)
}

/// A parton of the three: its colour Casimir and anomalous dimension.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Parton {
    Gluon,
    /// A quark or an antiquark.
    Quark,
}

impl Parton {
    /// `T_i^2`: `C_A` or `C_F`.
    pub fn casimir(self) -> f64 {
        match self {
            Parton::Gluon => CA,
            Parton::Quark => CF,
        }
    }

    /// `gamma_g = 11/6 C_A - 2/3 T_R nf`, `gamma_q = 3/2 C_F`.
    pub fn gamma(self, nf: u8) -> f64 {
        match self {
            Parton::Gluon => 11.0 / 6.0 * CA - 2.0 / 3.0 * TR * f64::from(nf),
            Parton::Quark => 1.5 * CF,
        }
    }
}

/// The partons `p1, p2, p4` of a subprocess (MadGraph order, module documentation of
/// [`super::subprocess`]).
pub fn partons(subprocess: Subprocess) -> [Parton; 3] {
    use Parton::{Gluon as G, Quark as Q};
    match subprocess {
        Subprocess::GgHg => [G, G, G],
        Subprocess::QQbarHg | Subprocess::QbarQHg => [Q, Q, G],
        Subprocess::QgHq | Subprocess::QbargHqbar => [Q, G, Q],
        Subprocess::GqHq | Subprocess::GqbarHqbar => [G, Q, Q],
    }
}

/// The colour correlator `T_i.T_j` of partons `i != j` (indices `0, 1, 2` for `p1, p2,
/// p4`): `-C_A/2` for a pair with a gluon, `C_A/2 - C_F` for the two ends of the quark line
/// (colour conservation, `T_i.T_j = (T_k^2 - T_i^2 - T_j^2)/2`).
pub fn colour_correlator(subprocess: Subprocess, i: usize, j: usize) -> f64 {
    assert!(i != j && i < 3 && j < 3, "two different partons of three");
    let p = partons(subprocess);
    let k = 3 - i - j;
    0.5 * (p[k].casimir() - p[i].casimir() - p[j].casimir())
}

/// The plugin's two-loop piece whose poles the one-loop piece `partner` sets: `ytqcd` and
/// `top`, `ybqcd` and `bottom`. The other two-loop pieces (a closed heavy-quark loop) are
/// finite; one-loop and HEFT pieces have no partner.
pub fn infrared_partner(contribution: Contribution) -> Option<Contribution> {
    match contribution {
        Contribution::TopTwoLoopQcd => Some(Contribution::TopLoop),
        Contribution::BottomTwoLoopQcd => Some(Contribution::BottomLoop),
        _ => None,
    }
}

/// The highest order of `Ihat` stored by [`CataniOperator`].
const HIGHEST: i8 = 2;

/// Laurent coefficients `eps^-2..eps^2` of `Ihat(eps) = c(eps) I^(1)(eps)` at one point
/// (module documentation).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CataniOperator {
    /// `coefficients[k]`: `eps^(k-2)`.
    pub coefficients: [C; 5],
}

impl CataniOperator {
    /// The operator of `subprocess` at the point `(s, t, u)` (pp_hj's convention, GeV^2)
    /// for the renormalisation scale `mu_r` (GeV) and `nf` light flavours.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] outside the physical region (`s > 0`, `t, u < 0`) or for a
    /// non-positive scale.
    pub fn new(subprocess: Subprocess, s: f64, t: f64, u: f64, mu_r: f64, nf: u8) -> Result<Self> {
        if !(s > 0.0 && t < 0.0 && u < 0.0) || !(mu_r > 0.0 && mu_r.is_finite()) {
            return Err(Error::InvalidInput(format!(
                "the infrared operator needs s > 0, t, u < 0 and a positive scale, got s = {s}, \
                 t = {t}, u = {u}, mu_r = {mu_r}"
            )));
        }
        let mu2 = mu_r * mu_r;
        let p = partons(subprocess);
        // L_ij for the pairs (p1, p2), (p1, p4), (p2, p4)
        let logs = |i: usize, j: usize| -> C {
            match (i.min(j), i.max(j)) {
                (0, 1) => C::new((mu2 / s).ln(), std::f64::consts::PI),
                (0, 2) => C::new((mu2 / -t).ln(), 0.0),
                _ => C::new((mu2 / -u).ln(), 0.0),
            }
        };
        let zero = C::new(0.0, 0.0);
        let mut coefficients = [zero; 5];
        for i in 0..3 {
            for j in 0..3 {
                if i == j {
                    continue;
                }
                let tt = colour_correlator(subprocess, i, j);
                let casimir = p[i].casimir();
                let gamma = p[i].gamma(nf);
                let l = logs(i, j);
                // exp(eps L) = sum_n (eps L)^n / n!
                let mut power = C::new(1.0, 0.0);
                let mut factorial = 1.0;
                let mut series = [zero; 5];
                for (n, slot) in series.iter_mut().enumerate() {
                    if n > 0 {
                        power = power * l;
                        factorial *= n as f64;
                    }
                    *slot = scale(power, 1.0 / factorial);
                }
                // (T_i.T_j / (2 T_i^2)) [T_i^2 eps^-2 + gamma_i eps^-1] exp(eps L)
                for (k, coefficient) in coefficients.iter_mut().enumerate() {
                    let mut term = scale(series[k], 0.5 * tt);
                    if k >= 1 {
                        term = term + scale(series[k - 1], 0.5 * tt * gamma / casimir);
                    }
                    *coefficient = *coefficient + term;
                }
            }
        }
        Ok(Self { coefficients })
    }

    /// The coefficient of `eps^order` (`-2..=2`; zero below).
    ///
    /// # Panics
    /// Above `eps^2`.
    pub fn at(&self, order: i8) -> C {
        assert!(order <= HIGHEST, "Ihat is stored to eps^{HIGHEST}");
        if order < -2 { C::new(0.0, 0.0) } else { self.coefficients[(order + 2) as usize] }
    }

    /// Catani's operator `I^(1)(eps) = e^(eps gammaE)/Gamma(1 - eps) Ihat(eps)` of the MSbar
    /// convention with `S_eps = (4 pi)^eps e^(-eps gammaE)` per loop, at `eps^-2..eps^0`.
    pub fn standard(&self) -> [C; 3] {
        // 1/c(eps) = 1 - zeta_2/2 eps^2 + O(eps^3)
        let [i2, i1, i0, _, _] = self.coefficients;
        [i2, i1, i0 - scale(i2, 0.5 * ZETA2)]
    }

    /// The poles `eps^-2, eps^-1` of the two-loop form factors predicted from the one-loop
    /// ones at `eps^0, eps^1` (module documentation), with bounds from the one-loop bounds.
    pub fn poles(&self, one_loop: &[Amplitude]) -> [Amplitude; 2] {
        let get = |k: usize| one_loop.get(k).copied().unwrap_or(([C::new(0.0, 0.0); 4], [0.0; 4]));
        let (a0, e0) = get(0);
        let (a1, e1) = get(1);
        let (m2, m1) = (self.at(-2), self.at(-1));
        let n = |z: C| z.re.hypot(z.im);
        let pole2 = (
            std::array::from_fn(|i| scale(m2 * a0[i], IR_FACTOR)),
            std::array::from_fn(|i| IR_FACTOR * n(m2) * e0[i] + rounding(n(m2) * n(a0[i]))),
        );
        let pole1 = (
            std::array::from_fn(|i| scale(m2 * a1[i] + m1 * a0[i], IR_FACTOR)),
            std::array::from_fn(|i| {
                IR_FACTOR * (n(m2) * e1[i] + n(m1) * e0[i]) + rounding(n(m2) * n(a1[i]) + n(m1) * n(a0[i]))
            }),
        );
        [pole2, pole1]
    }

    /// The `eps^0` coefficient of `Ihat(eps) F1(eps) / (8 pi^2)` from the one-loop form
    /// factors at `eps^0, eps^1, eps^2`, with a bound.
    pub fn finite_part(&self, one_loop: &[Amplitude]) -> Amplitude {
        let mut values = [C::new(0.0, 0.0); 4];
        let mut errors = [0.0; 4];
        for (k, (a, e)) in one_loop.iter().enumerate().take(3) {
            let m = self.at(-(k as i8));
            let size = m.re.hypot(m.im);
            for i in 0..4 {
                values[i] = values[i] + scale(m * a[i], IR_FACTOR);
                errors[i] += IR_FACTOR * size * e[i] + rounding(size * a[i].re.hypot(a[i].im));
            }
        }
        (values, errors)
    }
}

/// `z * x`.
fn scale(z: C, x: f64) -> C {
    C::new(z.re * x, z.im * x)
}

/// The rounding of a binary64 product-sum of size `size` (scaled by [`IR_FACTOR`]).
fn rounding(size: f64) -> f64 {
    16.0 * f64::EPSILON * IR_FACTOR * size
}

/// The finite remainder `F^(2)` of a two-loop piece (module documentation) from its form
/// factors at `eps^-2, eps^-1, eps^0` (only `eps^0` is used) and, for `ytqcd` and `ybqcd`,
/// the one-loop form factors of the partner ([`infrared_partner`]) at `eps^0..eps^2`
/// (`None` for the finite pieces), with error bounds.
///
/// # Errors
/// [`Error::InvalidInput`] if the two-loop list lacks `eps^0` or the one-loop list has
/// fewer than three orders.
pub fn finite_remainder(two_loop: &[Amplitude], one_loop: Option<&[Amplitude]>, operator: &CataniOperator) -> Result<Amplitude> {
    let Some(&(values, errors)) = two_loop.get(2) else {
        return Err(Error::InvalidInput(
            "the finite remainder needs the two-loop form factors at eps^-2..eps^0".into(),
        ));
    };
    let Some(one_loop) = one_loop else {
        return Ok((values, errors));
    };
    if one_loop.len() < 3 {
        return Err(Error::InvalidInput(
            "the finite remainder needs the one-loop form factors at eps^0..eps^2".into(),
        ));
    }
    let (subtraction, bounds) = operator.finite_part(one_loop);
    Ok((
        std::array::from_fn(|i| values[i] - subtraction[i]),
        std::array::from_fn(|i| errors[i] + bounds[i] + 4.0 * f64::EPSILON * values[i].re.hypot(values[i].im)),
    ))
}

/// How well the poles of a two-loop piece agree with the prediction: the largest
/// `|actual - predicted|` of the `eps^-2` and `eps^-1` coefficients over the form factors,
/// relative to the largest `eps^-2..eps^0` coefficient of the same form factor (the form
/// factor's scale), and the same relative to the combined error bounds (above 1: outside
/// the bounds).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PoleCheck {
    /// `[eps^-2, eps^-1]`: largest difference over the form factors, relative to the scale.
    pub relative: [f64; 2],
    /// `[eps^-2, eps^-1]`: largest difference relative to the sum of the bounds (0 when
    /// both vanish).
    pub against_bounds: [f64; 2],
}

/// Compare the poles of a two-loop piece (form factors at `eps^-2, eps^-1, eps^0`) with
/// those predicted from the one-loop partner at `eps^0, eps^1` (`None`: the piece is finite
/// and its poles must vanish).
pub fn check_poles(two_loop: &[Amplitude], one_loop: Option<&[Amplitude]>, operator: &CataniOperator) -> PoleCheck {
    let zero = ([C::new(0.0, 0.0); 4], [0.0; 4]);
    let predicted = match one_loop {
        Some(one_loop) => operator.poles(one_loop),
        None => [zero, zero],
    };
    let mut relative = [0.0f64; 2];
    let mut against_bounds = [0.0f64; 2];
    for i in 0..4 {
        let scale = two_loop.iter().take(3).map(|(v, _)| v[i].re.hypot(v[i].im)).fold(0.0, f64::max);
        for k in 0..2 {
            let (actual, bound) = two_loop.get(k).copied().unwrap_or(zero);
            let (expected, expected_bound) = predicted[k];
            let d = actual[i] - expected[i];
            let d = d.re.hypot(d.im);
            if scale > 0.0 {
                relative[k] = relative[k].max(d / scale);
            }
            let b = bound[i] + expected_bound[i];
            if d > 0.0 {
                against_bounds[k] = against_bounds[k].max(if b > 0.0 { d / b } else { f64::INFINITY });
            }
        }
    }
    PoleCheck { relative, against_bounds }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: C, b: C, tolerance: f64) -> bool {
        (a - b).re.hypot((a - b).im) <= tolerance * b.re.hypot(b.im).max(1.0)
    }

    #[test]
    fn colour_is_conserved_and_the_correlators_are_those_of_three_partons() {
        for subprocess in Subprocess::ALL {
            let p = partons(subprocess);
            for i in 0..3 {
                let sum: f64 = (0..3).filter(|&j| j != i).map(|j| colour_correlator(subprocess, i, j)).sum();
                assert!((sum + p[i].casimir()).abs() < 1e-15, "{subprocess:?} {i}");
            }
            let quarks = p.iter().filter(|x| **x == Parton::Quark).count();
            assert_eq!(quarks, if subprocess == Subprocess::GgHg { 0 } else { 2 });
        }
        assert_eq!(colour_correlator(Subprocess::GgHg, 0, 1), -1.5);
        assert!((colour_correlator(Subprocess::QQbarHg, 0, 1) - 1.0 / 6.0).abs() < 1e-15);
        assert!((colour_correlator(Subprocess::QgHq, 0, 2) - 1.0 / 6.0).abs() < 1e-15);
        assert!((colour_correlator(Subprocess::GqbarHqbar, 1, 2) - 1.0 / 6.0).abs() < 1e-15);
        assert_eq!(beta0(5), 23.0 / 3.0);
        assert!((Parton::Gluon.gamma(5) - beta0(5) / 2.0).abs() < 1e-15);
    }

    #[test]
    fn the_operator_is_the_expansion_of_its_closed_form() {
        let (s, t) = (1.0e6, -2.9575e5);
        let u = 15625.0 - s - t;
        for subprocess in Subprocess::ALL {
            for (mu, nf) in [(125.0, 5), (62.5, 4), (1000.0, 3)] {
                let op = CataniOperator::new(subprocess, s, t, u, mu, nf).unwrap();
                // Ihat(eps) at a few small eps, against the Laurent polynomial
                let p = partons(subprocess);
                let pairs = [(0, 1, s), (0, 2, t), (1, 2, u)];
                for eps in [1e-2, -2e-2, 3e-2] {
                    let mut exact = C::new(0.0, 0.0);
                    for &(a, b, x) in &pairs {
                        for (i, j) in [(a, b), (b, a)] {
                            let tt = colour_correlator(subprocess, i, j);
                            let ci = p[i].casimir();
                            let l = C::new((mu * mu / x.abs()).ln(), if x > 0.0 { std::f64::consts::PI } else { 0.0 });
                            let e = (l.re * eps).exp();
                            let phase = C::new((l.im * eps).cos() * e, (l.im * eps).sin() * e);
                            exact = exact + scale(phase, tt / (2.0 * ci) * (ci / (eps * eps) + p[i].gamma(nf) / eps));
                        }
                    }
                    let mut laurent = C::new(0.0, 0.0);
                    for k in -2..=2i8 {
                        laurent = laurent + scale(op.at(k), eps.powi(k as i32));
                    }
                    // the truncation is O(eps^3) relative to the eps^-2 term
                    assert!(close(laurent, exact, 50.0 * eps.abs().powi(5) * 1e3), "{subprocess:?} {mu} {eps}");
                }
                assert!((op.at(-2).re + 0.5 * p.iter().map(|x| x.casimir()).sum::<f64>()).abs() < 1e-14);
                assert_eq!(op.at(-2).im, 0.0);
            }
        }
    }

    #[test]
    fn crossing_the_beams_exchanges_t_and_u() {
        let (s, t) = (4.0e5, -1.0e5);
        let u = 15625.0 - s - t;
        for (a, b) in [
            (Subprocess::QQbarHg, Subprocess::QbarQHg),
            (Subprocess::QgHq, Subprocess::GqHq),
            (Subprocess::QbargHqbar, Subprocess::GqbarHqbar),
        ] {
            let x = CataniOperator::new(a, s, t, u, 125.0, 5).unwrap();
            let y = CataniOperator::new(b, s, u, t, 125.0, 5).unwrap();
            for k in -2..=2 {
                assert!(close(x.at(k), y.at(k), 1e-14), "{a:?} {k}");
            }
        }
        // q g > H q and q~ g > H q~ have the same colour structure
        let x = CataniOperator::new(Subprocess::QgHq, s, t, u, 125.0, 5).unwrap();
        let y = CataniOperator::new(Subprocess::QbargHqbar, s, t, u, 125.0, 5).unwrap();
        assert_eq!(x, y);
    }

    #[test]
    fn the_remainder_does_not_depend_on_the_convention() {
        // the plugin's amplitude with Ihat, or the MSbar amplitude (times 1/c) with I^(1)
        let (s, t) = (1.0e6, -2.9575e5);
        let u = 15625.0 - s - t;
        let op = CataniOperator::new(Subprocess::GgHg, s, t, u, 125.0, 5).unwrap();
        let one: Vec<Amplitude> = (0..3)
            .map(|k| ([C::new(1.0 + k as f64, -0.5), C::new(0.25, 2.0 - k as f64), C::new(-1.0, 0.1), C::new(0.0, 1.0)], [0.0; 4]))
            .collect();
        let finite = [C::new(0.3, -0.7); 4];
        // F2 = Ihat F1 / (8 pi^2) + finite + O(eps)
        let [p2, p1] = op.poles(&one);
        let (f0, _) = op.finite_part(&one);
        let two: Vec<Amplitude> = vec![p2, p1, (std::array::from_fn(|i| f0[i] + finite[i]), [0.0; 4])];
        let (remainder, _) = finite_remainder(&two, Some(&one), &op).unwrap();
        let standard = op.standard();
        for i in 0..4 {
            assert!(close(remainder[i], finite[i], 1e-14));
            // 1/c(eps) F2 at eps^0 minus I^(1) F1 / (8 pi^2) at eps^0
            let f2 = two[2].0[i] - scale(two[0].0[i], 0.5 * ZETA2);
            let sub = scale(standard[0] * one[2].0[i] + standard[1] * one[1].0[i] + standard[2] * one[0].0[i], IR_FACTOR);
            assert!(close(f2 - sub, finite[i], 1e-14));
        }
        let check = check_poles(&two, Some(&one), &op);
        assert!(check.relative[0] < 1e-15 && check.relative[1] < 1e-15);
        assert!(finite_remainder(&two[..2], Some(&one), &op).is_err());
        assert!(finite_remainder(&two, Some(&one[..2]), &op).is_err());
        assert!(CataniOperator::new(Subprocess::GgHg, s, -t, u, 125.0, 5).is_err());
        assert_eq!(infrared_partner(Contribution::TopTwoLoopQcd), Some(Contribution::TopLoop));
        assert_eq!(infrared_partner(Contribution::BottomTwoLoopTopBubble), None);
        assert!((PLUGIN_LOOP_FACTOR[2] - 0.8224670334241132).abs() < 1e-15);
    }
}
