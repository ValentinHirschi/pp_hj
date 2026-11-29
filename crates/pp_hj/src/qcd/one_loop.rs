//! One-loop QCD amplitudes with an exact heavy-quark loop (top or bottom) for every
//! subprocess, at the orders `eps^0, eps^1, eps^2` the plugin returned.
//!
//! # Plugin normalisation
//!
//! The plugin's one-loop form factor of channel `c` (its amplitude files
//! `Data/Amplitude/<set>-top.mx`, block `incytqcd`; the bottom block is the same with
//! `mt -> mb`, `yt -> yb`) is
//!
//! ```text
//! FF_raw = i (2 pi)^(-4+2eps) pi^(2-eps) e^(-eps gammaE) y (mu^2/m^2)^eps  sum_n eps^n P_n
//!        = i/(16 pi^2) y exp(eps lambda) sum_n eps^n P_n ,   lambda = ln(4 pi) - gammaE + ln(mu^2/m^2) ,
//! ```
//!
//! with `P_n` linear in the canonical one-loop masters, and the returned form factor is
//! `FF_raw` times the channel's factor ([`Channel::plugin_fudge_factor`]). The amplitude
//! coefficient of structure `k` is `i G^3 FF_k`. pp_hj's form factors of the same
//! contribution are `F = FF_raw / y` for the quark channels (prefactor `i (y/sqrt2) G^3`,
//! [`crate::params`]) and the map of [`super::gg_basis`] for `g g > H g`.
//!
//! # Quark channels
//!
//! For every quark channel `FF_1 = FF_2`, a function of the quark-line invariant
//! `x = S12` only ([`super::subprocess`]): with `xh = x/m^2`, `hh = mH^2/m^2`,
//!
//! ```text
//! sum_n eps^n P_n = 4/m^3 (Q0 + eps Q1 + eps^2 Q2) / (xh (xh - hh)^2) ,
//! Q0 = 2 (xh - hh) M1 + 2 xh (4 - xh) g2(xh) - 2 xh (4 - hh) g2(hh) + (4 - hh + xh) g8 ,
//! ```
//!
//! and `Q1`, `Q2` with shifted orders exactly as in the plugin's file (see the source).
//! The masters are the canonical tadpole `M1 = e^(eps gammaE) Gamma(1 + eps)`, the bubble
//! and triangle with their square-root prefactors removed (which makes every product of a
//! root in a coefficient with a root of a master branch-free):
//!
//! ```text
//! g2(z) = e^(eps gammaE) Gamma(1 + eps) [(1 - 2 eps) L(z) - 1] / (4 - z),
//!         L(z) = int_0^1 dw (1 - w (1 - w) z - i0)^(-eps)          (the plugin's M2 = sqrt(4 - z) sqrt(-z) g2),
//! g8    = -(eps/2) e^(eps gammaE) Gamma(1 + eps) [J(xh) - J(hh)],
//!         J(z) = int_0^1 dw [(1 - w (1 - w) z - i0)^(-eps) - 1] / (w (1 - w))   (the plugin's M8),
//! ```
//!
//! expanded with the one-scale integrals of [`super::integrals`]. At `eps^0` this is the
//! familiar triangle form factor
//! `2/(x (x - h)) + 2 (B(x) - B(h))/(x - h)^2 + (4 m^2 - h + x) C0(0, x, h)/(x (x - h))`.
//!
//! # `g g > H g`
//!
//! At `eps^0` the form factors are those of the finite-top one loop of [`crate::top_loop`]
//! evaluated with the mass of the loop (OneLoopMaster's `B0`, `C0`, `D0`), converted with
//! [`super::gg_basis`]. The `eps^1` and `eps^2` coefficients need the box master at higher
//! orders in `eps`, which comes with the transported one-loop masters (not yet available:
//! [`Error::Unsupported`]).
//!
//! # HEFT for the quark channels
//!
//! The heavy-top limit of the quark form factors is `F_k -> -i / (12 pi^2 m x)`, so with
//! HEFT's prefactor `-CHEFT G / 2` (the same as for `g g > H g`) the HEFT form factors of
//! a quark channel are `F_1 = F_2 = 2 / S12` ([`heft_quark_form_factors`]).

use symbolica::domains::float::Complex;

use super::gg_basis;
use super::integrals::{OneScale, cabs};
use super::subprocess::{Channel, Subprocess};
use crate::types::{HeavyQuark, Invariants};
use crate::{Contribution, Error, Result};

const EULER_GAMMA: f64 = 0.577_215_664_901_532_9;
const ZETA2: f64 = std::f64::consts::PI * std::f64::consts::PI / 6.0;
const ZETA3: f64 = 1.202_056_903_159_594_3;
const ZETA4: f64 = ZETA2 * ZETA2 * 0.4;

/// `e^(eps gammaE) Gamma(1 + eps)` to `eps^4`.
const TADPOLE: [f64; 5] = [1.0, 0.0, ZETA2 / 2.0, -ZETA3 / 3.0, 9.0 * ZETA4 / 16.0];

type C = Complex<f64>;

fn c(re: f64, im: f64) -> C {
    Complex::new(re, im)
}

fn scale(z: C, f: f64) -> C {
    Complex::new(z.re * f, z.im * f)
}

const FACTORIALS: [f64; 5] = [1.0, 1.0, 2.0, 6.0, 24.0];

/// The orders `eps^0..eps^3` of `g2(z)` (module documentation) and their errors.
fn bubble_orders(one: &OneScale, z: f64) -> ([C; 4], [f64; 4]) {
    let mut values = [c(0.0, 0.0); 4];
    let mut errors = [0.0; 4];
    let denominator = 4.0 - z;
    for n in 1..4 {
        for j in 1..=n {
            let a = n - j;
            let sign = if j % 2 == 0 { 1.0 } else { -1.0 };
            let term = scale(one.l[j], 1.0 / FACTORIALS[j]) + scale(one.l[j - 1], 2.0 / FACTORIALS[j - 1]);
            values[n] = values[n] + scale(term, TADPOLE[a] * sign / denominator);
            errors[n] += TADPOLE[a].abs()
                * (one.l_errors[j] / FACTORIALS[j] + 2.0 * one.l_errors[j - 1] / FACTORIALS[j - 1])
                / denominator.abs();
        }
    }
    (values, errors)
}

/// The orders `eps^0..eps^4` of `g8` (module documentation) and their errors.
fn triangle_orders(x: &OneScale, h: &OneScale) -> ([C; 5], [f64; 5]) {
    let mut values = [c(0.0, 0.0); 5];
    let mut errors = [0.0; 5];
    for n in 2..5 {
        for j in 1..n {
            let a = n - 1 - j;
            let sign = if j % 2 == 0 { 1.0 } else { -1.0 };
            let difference = x.j[j] - h.j[j];
            values[n] = values[n] + scale(difference, -0.5 * TADPOLE[a] * sign / FACTORIALS[j]);
            errors[n] += 0.5 * TADPOLE[a].abs() * (x.j_errors[j] + h.j_errors[j]) / FACTORIALS[j];
        }
    }
    (values, errors)
}

/// The quark-channel bracket `Q0 + eps Q1 + eps^2 Q2` divided by `xh (xh - hh)^2`
/// (module documentation), at the orders `eps^0..eps^2`, with absolute errors.
fn quark_brackets(xh: f64, hh: f64) -> ([C; 3], [f64; 3]) {
    let x_integrals = OneScale::new(xh);
    let h_integrals = OneScale::new(hh);
    let (gx, gx_err) = bubble_orders(&x_integrals, xh);
    let (gh, gh_err) = bubble_orders(&h_integrals, hh);
    let (g8, g8_err) = triangle_orders(&x_integrals, &h_integrals);
    let m1 = TADPOLE;
    let d = xh - hh;
    let bx = 2.0 * xh * (4.0 - xh);
    let bh = -2.0 * (4.0 - hh);
    let tri = 4.0 - hh + xh;
    // Q0
    let q0 = c(2.0 * d * m1[0], 0.0) + scale(gx[1], bx) + scale(gh[1], bh * xh) + scale(g8[2], tri);
    let e0 = bx.abs() * gx_err[1] + (bh * xh).abs() * gh_err[1] + tri.abs() * g8_err[2];
    // Q1
    let q1 = c(2.0 * d * (3.0 * m1[0] + m1[1]), 0.0)
        + scale(scale(gx[1], 3.0) + gx[2], bx)
        + scale(scale(gh[1], hh + 2.0 * xh) + scale(gh[2], xh), bh)
        + scale(g8[2], 4.0)
        + scale(g8[3], tri);
    let e1 = bx.abs() * (3.0 * gx_err[1] + gx_err[2])
        + bh.abs() * ((hh + 2.0 * xh).abs() * gh_err[1] + xh.abs() * gh_err[2])
        + 4.0 * g8_err[2]
        + tri.abs() * g8_err[3];
    // Q2
    let q2 = c(2.0 * d * (7.0 * m1[0] + 3.0 * m1[1] + m1[2]), 0.0)
        + scale(scale(gx[1], 7.0) + scale(gx[2], 3.0) + gx[3], bx)
        + scale(
            scale(gh[1], 3.0 * hh + 4.0 * xh) + scale(gh[2], hh + 2.0 * xh) + scale(gh[3], xh),
            bh,
        )
        + scale(g8[2] + g8[3], 4.0)
        + scale(g8[4], tri);
    let e2 = bx.abs() * (7.0 * gx_err[1] + 3.0 * gx_err[2] + gx_err[3])
        + bh.abs()
            * ((3.0 * hh + 4.0 * xh).abs() * gh_err[1]
                + (hh + 2.0 * xh).abs() * gh_err[2]
                + xh.abs() * gh_err[3])
        + 4.0 * (g8_err[2] + g8_err[3])
        + tri.abs() * g8_err[4];
    let norm = 1.0 / (xh * d * d);
    (
        [scale(q0, norm), scale(q1, norm), scale(q2, norm)],
        [e0 * norm.abs(), e1 * norm.abs(), e2 * norm.abs()],
    )
}

/// The masses, couplings and scale that the one-loop QCD amplitudes depend on.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OneLoopInputs {
    /// Squared Higgs mass in GeV^2.
    pub mh2: f64,
    /// Top-quark mass of the loop in GeV.
    pub mt: f64,
    /// Bottom-quark mass of the loop in GeV.
    pub mb: f64,
    /// Top Yukawa coupling `yt`.
    pub yt: f64,
    /// Bottom Yukawa coupling `yb`.
    pub yb: f64,
    /// Renormalisation scale in GeV (enters the `eps^1`, `eps^2` coefficients through
    /// `(mu^2/m^2)^eps`).
    pub mu_r: f64,
}

impl OneLoopInputs {
    /// The inputs from parameters and a renormalisation scale.
    pub fn new(parameters: &crate::params::Parameters, mu_r: f64) -> Self {
        let values = parameters.values();
        Self {
            mh2: parameters.mh2(),
            mt: values.mt,
            mb: values.mb,
            yt: values.yt,
            yb: values.yb,
            mu_r,
        }
    }

    /// The loop mass and Yukawa coupling of a one-loop contribution.
    pub fn loop_of(&self, contribution: Contribution) -> Result<(f64, f64)> {
        match contribution {
            Contribution::TopLoop => Ok((self.mt, self.yt)),
            Contribution::BottomLoop => Ok((self.mb, self.yb)),
            other => Err(Error::Unsupported(format!(
                "{other:?} is not a one-loop QCD contribution"
            ))),
        }
    }
}

/// One-loop form factors at one order in `eps`, with absolute error bounds, in the
/// normalisation of [`crate::types`] (pp_hj's prefactors) and in the plugin's.
#[derive(Clone, Debug, PartialEq)]
pub struct OneLoopFormFactors {
    /// pp_hj's form factors: `F1..F4` for `g g > H g`, `F1, F2` (and two zeros) for a
    /// quark channel.
    pub values: [C; 4],
    /// Bounds on the absolute errors of `values`.
    pub errors: [f64; 4],
}

/// The plugin's returned form factors (`FF_raw` times the channel factor, Yukawa
/// coupling included) from pp_hj's (module documentation).
pub fn to_plugin(
    subprocess: Subprocess,
    values: &[C; 4],
    s: f64,
    t: f64,
    u: f64,
    y: f64,
) -> [C; 4] {
    match subprocess.channel() {
        Channel::GgHg => gg_basis::to_plugin(values, s, t, u, y),
        channel => {
            let factor = y * channel.plugin_fudge_factor();
            [scale(values[0], factor), scale(values[1], factor), c(0.0, 0.0), c(0.0, 0.0)]
        }
    }
}

/// pp_hj's form factors from the plugin's returned ones (the inverse of [`to_plugin`]).
pub fn from_plugin(
    subprocess: Subprocess,
    values: &[C; 4],
    s: f64,
    t: f64,
    u: f64,
    y: f64,
) -> [C; 4] {
    match subprocess.channel() {
        Channel::GgHg => gg_basis::from_plugin(values, s, t, u, y),
        channel => {
            let factor = 1.0 / (y * channel.plugin_fudge_factor());
            [scale(values[0], factor), scale(values[1], factor), c(0.0, 0.0), c(0.0, 0.0)]
        }
    }
}

/// The one-loop form factors of `contribution` ([`Contribution::TopLoop`] or
/// [`Contribution::BottomLoop`]) for `subprocess` at the point `(s, t, u)`, at the order
/// `eps^order` (`0..=2`), in pp_hj's normalisation.
///
/// # Errors
/// [`Error::InvalidInput`] for an order outside `0..=2` or a contribution that is not a
/// one-loop QCD piece; [`Error::Unsupported`] for `g g > H g` at `eps^1`, `eps^2` (not yet
/// available); the errors of [`crate::top_loop`] for `g g > H g` at `eps^0`.
pub fn form_factors(
    contribution: Contribution,
    subprocess: Subprocess,
    s: f64,
    t: f64,
    u: f64,
    inputs: &OneLoopInputs,
    order: u8,
) -> Result<OneLoopFormFactors> {
    let all = form_factors_all_orders(contribution, subprocess, s, t, u, inputs, order)?;
    Ok(all.into_iter().nth(order as usize).expect("orders 0..=order"))
}

/// [`form_factors`] at every order `eps^0..eps^max_order`.
///
/// # Errors
/// As [`form_factors`].
pub fn form_factors_all_orders(
    contribution: Contribution,
    subprocess: Subprocess,
    s: f64,
    t: f64,
    u: f64,
    inputs: &OneLoopInputs,
    max_order: u8,
) -> Result<Vec<OneLoopFormFactors>> {
    if max_order > 2 {
        return Err(Error::InvalidInput(format!(
            "the one-loop QCD amplitudes are available at eps^0, eps^1 and eps^2, not eps^{max_order}"
        )));
    }
    let (m, _) = inputs.loop_of(contribution)?;
    let zero = c(0.0, 0.0);
    match subprocess.slot_invariants(s, t, u) {
        None => {
            if max_order > 0 {
                return Err(Error::Unsupported(format!(
                    "the eps^1 and eps^2 coefficients of the one-loop g g > H g amplitude \
                     ({}) are not yet available: they need the transported one-loop master \
                     integrals",
                    contribution.plugin_switch().unwrap_or("top")
                )));
            }
            let invariants = Invariants { s, t, mh2: inputs.mh2 };
            let mut evaluator = crate::top_loop::TopLoop::new()?;
            let evaluation = evaluator.evaluate(&invariants, m)?;
            let values = evaluation.form_factors.values;
            let errors = evaluation.form_factor_errors;
            Ok(vec![OneLoopFormFactors { values, errors }])
        }
        Some(slots) => {
            let m2 = m * m;
            let (brackets, errors) = quark_brackets(slots.s12 / m2, inputs.mh2 / m2);
            let lambda = (4.0 * std::f64::consts::PI).ln() - EULER_GAMMA + (inputs.mu_r * inputs.mu_r / m2).ln();
            // F = FF_raw / y = i/(16 pi^2) exp(eps lambda) (4/m^3) bracket.
            let overall = 4.0 / (16.0 * std::f64::consts::PI * std::f64::consts::PI * m2 * m);
            let mut out = Vec::new();
            for n in 0..=max_order as usize {
                let mut value = zero;
                let mut error = 0.0;
                for j in 0..=n {
                    let weight = lambda.powi(j as i32) / FACTORIALS[j];
                    value = value + scale(brackets[n - j], weight);
                    error += weight.abs() * errors[n - j];
                }
                // Multiply by i.
                let f = c(-value.im * overall, value.re * overall);
                let e = error * overall + 4.0 * f64::EPSILON * cabs(&f);
                out.push(OneLoopFormFactors {
                    values: [f, f, zero, zero],
                    errors: [e, e, 0.0, 0.0],
                });
            }
            Ok(out)
        }
    }
}

/// The HEFT form factors of a quark subprocess in pp_hj's normalisation (prefactor of
/// [`Contribution::Heft`]): `F_1 = F_2 = 2 / S12` (module documentation), or `None` for
/// `g g > H g` (see [`crate::heft`]).
pub fn heft_quark_form_factors(subprocess: Subprocess, s: f64, t: f64, u: f64) -> Option<[C; 4]> {
    let slots = subprocess.slot_invariants(s, t, u)?;
    let f = c(2.0 / slots.s12, 0.0);
    Some([f, f, c(0.0, 0.0), c(0.0, 0.0)])
}

/// The heavy quark of a one-loop contribution.
pub fn heavy_quark(contribution: Contribution) -> Option<HeavyQuark> {
    match contribution {
        Contribution::TopLoop | Contribution::BottomLoop => contribution.yukawa(),
        _ => None,
    }
}
