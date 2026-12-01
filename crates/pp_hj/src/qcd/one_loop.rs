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
//! ## Numerics
//!
//! The bubble enters only as `(4 - z) g2(z)` (its coefficients carry the factor `4 - z`),
//! so nothing is divided by the distance to the threshold; that distance
//! `tau = (4 m^2 - x)/(4 m^2)` and the distance `xh - hh = (x - mH^2)/m^2` to the soft
//! point are formed from the binary64 inputs before any rounding of `xh` (with the exact
//! rounding error of `m^2` in binary64). The error bound of a form factor adds to the
//! bounds of the integrals the rounding of every sum, measured by the sizes of its terms,
//! so that the cancellations of the soft limit `xh -> hh` (where the brackets vanish like
//! `(xh - hh)^2` and the triangle is a difference) show in the bound.
//!
//! [`QuarkLoop::form_factors`] escalates to double-double and MPFR (256, 512, 1024 bits)
//! until the bound meets the requested tolerance: in practice only next to the soft
//! limit, where binary64 loses about three digits per decade of `(x - mH^2)/mH^2`
//! (`1e-8` relative at `1e-2`, `1e-4` at `1e-4`).
//!
//! Next to the threshold `x = 4 m^2` the amplitudes vary like `sqrt(4 m^2 - x)`, so the
//! rounding of the input `x` itself matters (the evaluator closes every point as
//! `s = mH^2 - t - u`, which moves `s` by up to an ulp of `|t| + |u|`): within 1% of the
//! threshold the bound includes the change of the form factors when `x` moves by the
//! given uncertainty (two further binary64 evaluations), which no arithmetic removes
//! (about `1e-10` relative at `|x/(4 m^2) - 1| = 1e-12`). The uncertainty is the worst case
//! of that rounding (two ulps of `|s| + |t| + |u|`) and the change is counted 1.5 times, so
//! the term is conservative: at `1e-3` from the threshold it was measured 300 times above
//! the actual error, and targets of `1e-13` and below are reported as missed within about
//! 0.3% of the threshold (honestly; the default target is far above). A tighter term
//! would need the exact rounding of the point's closure, which the inputs do not carry.
//!
//! # `g g > H g`
//!
//! At `eps^0` the form factors are those of the finite-top one loop of [`crate::top_loop`]
//! evaluated with the mass of the loop (OneLoopMaster's `B0`, `C0`, `D0`; it escalates its
//! own arithmetic to the tolerance), converted with [`super::gg_basis`]. The `eps^1` and
//! `eps^2` coefficients need the box master at higher orders in `eps`, which comes with
//! the one-loop master integrals of the two-loop source
//! ([`super::provider::QcdFormFactorProvider::one_loop`],
//! [`super::grid_provider::GridProvider`]); the closed forms here refuse them
//! ([`Error::Unsupported`]).
//!
//! # A massless loop
//!
//! A loop of mass zero (`MB = 0`) gives no amplitude: the heavy-quark loop needs a mass
//! insertion (chirality flip), and the form factors vanish like `m log^2 m`. They are
//! returned as exact zeros.
//!
//! # HEFT for the quark channels
//!
//! The heavy-top limit of the quark form factors is `F_k -> -i / (12 pi^2 m x)`, so with
//! HEFT's prefactor `-CHEFT G / 2` (the same as for `g g > H g`) the HEFT form factors of
//! a quark channel are `F_1 = F_2 = 2 / S12` ([`heft_quark_form_factors`]).

use symbolica::domains::float::{Complex, DoubleFloat, Float};

use super::gg_basis;
use super::integrals::{Arithmetic, OneScale, cabs, size};
use super::subprocess::{Channel, Subprocess};
use crate::types::HeavyQuark;
use crate::{Contribution, Error, Result};

type C = Complex<f64>;

fn c(re: f64, im: f64) -> C {
    Complex::new(re, im)
}

fn scale(z: C, f: f64) -> C {
    Complex::new(z.re * f, z.im * f)
}

const FACTORIALS: [f64; 5] = [1.0, 1.0, 2.0, 6.0, 24.0];

/// The MPFR precisions of the escalation after double-double, in binary digits.
const MPFR_RUNGS: [u32; 3] = [256, 512, 1024];

/// The arithmetic in which a one-loop quark form factor was evaluated.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Precision {
    /// IEEE binary64.
    Double,
    /// Double-double (about 31 decimal digits).
    DoubleDouble,
    /// MPFR with the given number of binary digits.
    Multi(u32),
}

/// `zeta(3)` at the precision of `zero` (Apery's series, two bits per term).
fn zeta3<T: Arithmetic>(zero: &T) -> T {
    // zeta(3) = 5/2 sum_k (-1)^(k+1) / (k^3 binom(2k, k)); a_k / a_{k-1} = (k-1)^3 / (2 k^2 (2k - 1)).
    let bits = zero.get_precision().max(53) as usize;
    let mut term = zero.one() / &zero.from_i64(2);
    let mut sum = term.clone();
    for k in 2..(bits / 2 + 8) as i64 {
        let ratio = zero.from_i64((k - 1) * (k - 1) * (k - 1)) / &zero.from_i64(2 * k * k * (2 * k - 1));
        term = -(term * &ratio);
        sum += &term;
    }
    sum * &zero.from_i64(5) / &zero.from_i64(2)
}

/// `e^(eps gammaE) Gamma(1 + eps)` to `eps^4` at the precision of `zero`:
/// `1, 0, zeta2/2, -zeta3/3, 9 zeta4/16`.
fn tadpole<T: Arithmetic>(zero: &T) -> [T; 5] {
    let pi2 = zero.pi() * &zero.pi();
    let zeta2 = pi2.clone() / &zero.from_i64(6);
    let zeta4 = pi2.clone() * &pi2 / &zero.from_i64(90);
    [
        zero.one(),
        zero.zero(),
        zeta2 / &zero.from_i64(2),
        -(zeta3(zero) / &zero.from_i64(3)),
        zeta4 * &zero.from_i64(9) / &zero.from_i64(16),
    ]
}

/// A value and a bound on its absolute error.
#[derive(Clone)]
struct Bounded<T> {
    value: Complex<T>,
    error: f64,
}

fn cscale<T: Arithmetic>(z: &Complex<T>, f: &T) -> Complex<T> {
    Complex::new(z.re.clone() * f, z.im.clone() * f)
}

fn cadd<T: Arithmetic>(a: &Complex<T>, b: &Complex<T>) -> Complex<T> {
    Complex::new(a.re.clone() + &b.re, a.im.clone() + &b.im)
}

/// A sum `sum_i c_i v_i` of bounded values with real coefficients; `magnitudes[i]` bounds
/// `|c_i|` before cancellations in the coefficient itself (its rounding scale). The bound
/// adds `|c_i| error_i` and `8 u sum_i magnitude_i |v_i|` (the rounding of the products,
/// of the coefficients and of the sum).
fn combine<T: Arithmetic>(terms: &[(T, f64, &Bounded<T>)], unit: f64, zero: &T) -> Bounded<T> {
    let mut value = Complex::new(zero.zero(), zero.zero());
    let mut error = 0.0;
    let mut rounding = 0.0;
    for (coefficient, magnitude, v) in terms {
        value = cadd(&value, &cscale(&v.value, coefficient));
        error += coefficient.to_f64().abs() * v.error;
        rounding += magnitude.max(coefficient.to_f64().abs()) * size(&v.value);
    }
    Bounded {
        value,
        error: error + 8.0 * unit * rounding,
    }
}

/// The accurate inputs of the quark kernel at one point.
struct KernelPoint<T> {
    /// `x / m^2`.
    xh: T,
    /// `1 - xh/4`, from `4 m^2 - x`.
    tau_x: T,
    /// `mH^2 / m^2`.
    hh: T,
    /// `1 - hh/4`, from `4 m^2 - mH^2`.
    tau_h: T,
    /// `xh - hh`, from `x - mH^2`.
    d: T,
}

impl<T: Arithmetic> KernelPoint<T> {
    fn new(s12: f64, mh2: f64, m: f64, bits: u32) -> Self {
        let x = T::lift(s12, bits);
        let h = T::lift(mh2, bits);
        let mass = T::lift(m, bits);
        let m2 = mass.clone() * &mass;
        // The rounding error of m^2 (binary64 only): 4 m^2 - x = (4 fl(m^2) - x) + 4 err,
        // where the first difference is exact next to the threshold.
        let m2_error = T::product_error(m, m, bits);
        let four = x.from_i64(4);
        let four_m2 = four.clone() * &m2;
        let four_error = four * &m2_error;
        Self {
            xh: x.clone() / &m2,
            tau_x: ((four_m2.clone() - &x) + &four_error) / &four_m2,
            hh: h.clone() / &m2,
            tau_h: ((four_m2.clone() - &h) + &four_error) / &four_m2,
            d: (x - &h) / &m2,
        }
    }
}

/// `(4 - z) g2(z)` at the orders `eps^1..eps^3` (index 1..3; module documentation), from
/// the integrals at `z`.
fn bubble<T: Arithmetic>(one: &OneScale<T>, tadpole: &[T; 5], unit: f64, zero: &T) -> [Bounded<T>; 4] {
    let czero = Complex::new(zero.zero(), zero.zero());
    let mut out: [Bounded<T>; 4] = std::array::from_fn(|_| Bounded { value: czero.clone(), error: 0.0 });
    for (n, slot) in out.iter_mut().enumerate().skip(1) {
        let mut value = czero.clone();
        let mut error = 0.0;
        let mut rounding = 0.0;
        for j in 1..=n {
            let a = n - j;
            let sign = if j % 2 == 0 { 1 } else { -1 };
            let weight = tadpole[a].clone() * &zero.from_i64(sign);
            let term = cadd(
                &cscale(&one.l[j], &(zero.one() / &zero.from_i64(FACTORIALS[j] as i64))),
                &cscale(&one.l[j - 1], &(zero.from_i64(2) / &zero.from_i64(FACTORIALS[j - 1] as i64))),
            );
            value = cadd(&value, &cscale(&term, &weight));
            let w = weight.to_f64().abs();
            error += w * (one.l_errors[j] / FACTORIALS[j] + 2.0 * one.l_errors[j - 1] / FACTORIALS[j - 1]);
            rounding += w * (size(&one.l[j]) / FACTORIALS[j] + 2.0 * size(&one.l[j - 1]) / FACTORIALS[j - 1]);
        }
        *slot = Bounded {
            value,
            error: error + 8.0 * unit * rounding,
        };
    }
    out
}

/// `g8` at the orders `eps^2..eps^4` (index 2..4; module documentation).
fn triangle<T: Arithmetic>(
    x: &OneScale<T>,
    h: &OneScale<T>,
    tadpole: &[T; 5],
    unit: f64,
    zero: &T,
) -> [Bounded<T>; 5] {
    let czero = Complex::new(zero.zero(), zero.zero());
    let mut out: [Bounded<T>; 5] = std::array::from_fn(|_| Bounded { value: czero.clone(), error: 0.0 });
    for (n, slot) in out.iter_mut().enumerate().skip(2) {
        let mut value = czero.clone();
        let mut error = 0.0;
        let mut rounding = 0.0;
        for j in 1..n {
            let a = n - 1 - j;
            let sign = if j % 2 == 0 { 1 } else { -1 };
            let weight = tadpole[a].clone() * &zero.from_i64(sign)
                / &zero.from_i64(-2 * FACTORIALS[j] as i64);
            let difference = Complex::new(x.j[j].re.clone() - &h.j[j].re, x.j[j].im.clone() - &h.j[j].im);
            value = cadd(&value, &cscale(&difference, &weight));
            let w = weight.to_f64().abs();
            error += w * (x.j_errors[j] + h.j_errors[j]);
            rounding += w * (size(&x.j[j]) + size(&h.j[j]));
        }
        *slot = Bounded {
            value,
            error: error + 8.0 * unit * rounding,
        };
    }
    out
}

/// The quark-channel brackets `(Q0, Q1, Q2) / (xh (xh - hh)^2)` (module documentation),
/// bounded, from the integrals at `xh` and `hh`.
fn brackets<T: Arithmetic>(
    p: &KernelPoint<T>,
    x: &OneScale<T>,
    h: &OneScale<T>,
    unit: f64,
) -> [Bounded<T>; 3] {
    let zero = p.xh.zero();
    let m1 = tadpole(&zero);
    let gx = bubble(x, &m1, unit, &zero);
    let gh = bubble(h, &m1, unit, &zero);
    let g8 = triangle(x, h, &m1, unit, &zero);
    let n = |k: i64| zero.from_i64(k);
    let xh = p.xh.clone();
    let hh = p.hh.clone();
    let d = p.d.clone();
    let ax = xh.to_f64().abs();
    let ah = hh.to_f64().abs();
    let ad = d.to_f64().abs();
    // 4 - hh + xh = 4 tau_h + xh, rounding scale 4 |tau_h| + |xh|.
    let tri = n(4) * &p.tau_h + &xh;
    let atri = 4.0 * p.tau_h.to_f64().abs() + ax;
    let unit_value = |v: T| Bounded {
        value: Complex::new(v, zero.zero()),
        error: 0.0,
    };
    let one = unit_value(zero.one());
    let t1 = unit_value(n(3) * &m1[0] + &m1[1]);
    let t2 = unit_value(n(7) * &m1[0] + &(n(3) * &m1[1]) + &m1[2]);
    let two_d = n(2) * &d;
    let two_x = n(2) * &xh;
    // Q0 = 2 d M1 + 2 xh (4 - xh) g2(xh) - 2 xh (4 - hh) g2(hh) + tri g8 (g2 with the factor
    // 4 - z of `bubble`).
    let q0 = combine(
        &[
            (two_d.clone(), 2.0 * ad, &one),
            (two_x.clone(), 2.0 * ax, &gx[1]),
            (-two_x.clone(), 2.0 * ax, &gh[1]),
            (tri.clone(), atri, &g8[2]),
        ],
        unit,
        &zero,
    );
    let gx1 = combine(&[(n(3), 3.0, &gx[1]), (n(1), 1.0, &gx[2])], unit, &zero);
    let gh1 = combine(
        &[(hh.clone() + &two_x, ah + 2.0 * ax, &gh[1]), (xh.clone(), ax, &gh[2])],
        unit,
        &zero,
    );
    let q1 = combine(
        &[
            (two_d.clone(), 2.0 * ad, &t1),
            (two_x.clone(), 2.0 * ax, &gx1),
            (n(-2), 2.0, &gh1),
            (n(4), 4.0, &g8[2]),
            (tri.clone(), atri, &g8[3]),
        ],
        unit,
        &zero,
    );
    let gx2 = combine(&[(n(7), 7.0, &gx[1]), (n(3), 3.0, &gx[2]), (n(1), 1.0, &gx[3])], unit, &zero);
    let gh2 = combine(
        &[
            (n(3) * &hh + &(n(4) * &xh), 3.0 * ah + 4.0 * ax, &gh[1]),
            (hh.clone() + &two_x, ah + 2.0 * ax, &gh[2]),
            (xh.clone(), ax, &gh[3]),
        ],
        unit,
        &zero,
    );
    let g8_23 = combine(&[(n(1), 1.0, &g8[2]), (n(1), 1.0, &g8[3])], unit, &zero);
    let q2 = combine(
        &[
            (two_d, 2.0 * ad, &t2),
            (two_x, 2.0 * ax, &gx2),
            (n(-2), 2.0, &gh2),
            (n(4), 4.0, &g8_23),
            (tri, atri, &g8[4]),
        ],
        unit,
        &zero,
    );
    let norm = zero.one() / &(xh * &d * &d);
    let norm_f = norm.to_f64().abs();
    [q0, q1, q2].map(|q| Bounded {
        error: norm_f * (q.error + 4.0 * unit * size(&q.value)),
        value: cscale(&q.value, &norm),
    })
}

/// The brackets at one point in one arithmetic, with the integrals at `hh` given or
/// computed.
fn brackets_in<T: Arithmetic>(
    s12: f64,
    mh2: f64,
    m: f64,
    bits: u32,
    h: Option<&OneScale<T>>,
) -> [Bounded<T>; 3] {
    let p = KernelPoint::<T>::new(s12, mh2, m, bits);
    let unit = T::unit_roundoff(bits);
    let x = OneScale::new(&p.xh, &p.tau_x, bits);
    match h {
        Some(h) => brackets(&p, &x, h, unit),
        None => {
            let h = OneScale::new(&p.hh, &p.tau_h, bits);
            brackets(&p, &x, &h, unit)
        }
    }
}

/// The form factors `F^(n) = i/(16 pi^2) (4/m^3) sum_j lambda^j/j! B_(n-j)` at the orders
/// `0..=max_order` in binary64, with bounds (including the rounding to binary64).
fn mix<T: Arithmetic>(
    b: &[Bounded<T>; 3],
    m: f64,
    mu_r: f64,
    max_order: usize,
    bits: u32,
) -> Vec<(C, f64)> {
    let zero = b[0].value.re.zero();
    let unit = T::unit_roundoff(bits);
    let mass = T::lift(m, bits);
    let mu = T::lift(mu_r, bits);
    let lambda = (zero.from_i64(4) * &zero.pi()).log() - &zero.euler()
        + &(mu.clone() * &mu / &(mass.clone() * &mass)).log();
    let overall = zero.from_i64(4) / &(zero.from_i64(16) * &zero.pi() * &zero.pi() * &mass * &mass * &mass);
    let lambda_f = lambda.to_f64().abs();
    let overall_f = overall.to_f64().abs();
    let mut out = Vec::with_capacity(max_order + 1);
    for n in 0..=max_order {
        let mut value = Complex::new(zero.zero(), zero.zero());
        let mut error = 0.0;
        let mut rounding = 0.0;
        let mut power = zero.one();
        for j in 0..=n {
            if j > 0 {
                power = power * &lambda / &zero.from_i64(j as i64);
            }
            value = cadd(&value, &cscale(&b[n - j].value, &power));
            let weight = lambda_f.powi(j as i32) / FACTORIALS[j];
            error += weight * b[n - j].error;
            rounding += weight * size(&b[n - j].value);
        }
        // Multiply by i overall.
        let f = Complex::new(-(value.im.clone() * &overall), value.re.clone() * &overall);
        let tracked = T::tracked_error(&f.re) + T::tracked_error(&f.im);
        let f64_value = c(f.re.to_f64(), f.im.to_f64());
        let bound = overall_f * (error + 8.0 * unit * rounding) + tracked;
        // The rounding of the value to binary64.
        let output = if bits > 53 { f64::EPSILON * cabs(&f64_value) } else { 0.0 };
        out.push((f64_value, bound + output));
    }
    out
}

/// One heavy-quark loop in the quark channels at a fixed mass, Higgs mass and
/// renormalisation scale: the integrals at `mH^2/m^2` are computed once (binary64).
#[derive(Clone, Debug)]
pub struct QuarkLoop {
    m: f64,
    mh2: f64,
    h: Option<OneScale<f64>>,
}

impl QuarkLoop {
    /// The loop of mass `m` (GeV; zero for a massless loop, which gives no amplitude) for
    /// a Higgs mass squared `mh2` (GeV^2).
    pub fn new(m: f64, mh2: f64) -> Self {
        let h = (m > 0.0).then(|| {
            let p = KernelPoint::<f64>::new(mh2, mh2, m, 53);
            OneScale::new(&p.hh, &p.tau_h, 53)
        });
        Self { m, mh2, h }
    }

    /// pp_hj's form factor `F_1 = F_2` of the quark line `S12 = s12` at the orders
    /// `0..=max_order` (at most 2) for the renormalisation scale `mu_r`, with absolute error
    /// bounds, in the first arithmetic whose bounds are at most `tolerance` times the
    /// form factors (binary64, double-double, MPFR at 256, 512 and 1024 bits); the best
    /// evaluation if none is, and the arithmetic used. `s12_uncertainty` (GeV^2, zero for
    /// an exact input) is the rounding of `s12` itself, whose effect next to the threshold
    /// the bounds include (module documentation).
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for an order above 2 or non-finite input.
    pub fn form_factors(
        &self,
        s12: f64,
        s12_uncertainty: f64,
        mu_r: f64,
        max_order: u8,
        tolerance: f64,
    ) -> Result<(Vec<(C, f64)>, Precision)> {
        if max_order > 2 {
            return Err(Error::InvalidInput(format!(
                "the one-loop QCD amplitudes are available at eps^0, eps^1 and eps^2, not eps^{max_order}"
            )));
        }
        if !(s12.is_finite() && s12 != 0.0 && mu_r > 0.0 && mu_r.is_finite()) {
            return Err(Error::InvalidInput(format!(
                "the quark-line invariant must be finite and non-zero and the scale positive, got {s12} and {mu_r}"
            )));
        }
        let orders = max_order as usize;
        if !(self.m > 0.0) {
            return Ok((vec![(c(0.0, 0.0), 0.0); orders + 1], Precision::Double));
        }
        let relative = |list: &[(C, f64)]| {
            list.iter()
                .map(|(v, e)| if *e == 0.0 { 0.0 } else { e / cabs(v) })
                .fold(0.0, f64::max)
        };
        let usable = |list: &[(C, f64)]| list.iter().all(|(v, e)| v.re.is_finite() && v.im.is_finite() && e.is_finite());
        let evaluate = |x: f64| mix(&brackets_in::<f64>(x, self.mh2, self.m, 53, self.h.as_ref()), self.m, mu_r, orders, 53);
        let mut first = evaluate(s12);
        // The rounding of the input next to the threshold (module documentation).
        let threshold = 4.0 * self.m * self.m;
        let mut input = vec![0.0; orders + 1];
        if s12 > 0.0 && s12_uncertainty > 0.0 && ((s12 - threshold) / threshold).abs() < 1e-2 {
            let step = s12_uncertainty.max(s12 * f64::EPSILON);
            for neighbour in [evaluate(s12 + step), evaluate(s12 - step)] {
                for (n, (value, _)) in neighbour.iter().enumerate() {
                    input[n] = f64::max(input[n], 1.5 * cabs(&(*value - first[n].0)));
                }
            }
        }
        let with_input = |mut list: Vec<(C, f64)>| {
            for (entry, extra) in list.iter_mut().zip(&input) {
                entry.1 += extra;
            }
            list
        };
        first = with_input(first);
        if usable(&first) && relative(&first) <= tolerance {
            return Ok((first, Precision::Double));
        }
        // The rounding of the input alone misses the tolerance: no arithmetic helps.
        let input_relative = first
            .iter()
            .zip(&input)
            .map(|((value, _), extra)| if *extra == 0.0 { 0.0 } else { extra / cabs(value) })
            .fold(0.0, f64::max);
        if usable(&first) && input_relative > tolerance {
            return Ok((first, Precision::Double));
        }
        let mut best = (relative(&first), first, Precision::Double);
        let mut consider = |list: Vec<(C, f64)>, precision: Precision| -> bool {
            let list = with_input(list);
            let r = relative(&list);
            let ok = usable(&list);
            if ok && r < best.0 {
                best = (r, list, precision);
            }
            ok && r <= tolerance
        };
        let dd = mix(
            &brackets_in::<DoubleFloat>(s12, self.mh2, self.m, 106, None),
            self.m,
            mu_r,
            orders,
            106,
        );
        if consider(dd, Precision::DoubleDouble) {
            return Ok((best.1, best.2));
        }
        // More bits cannot remove the rounding of the output to binary64.
        if tolerance < 4.0 * f64::EPSILON {
            return Ok((best.1, best.2));
        }
        for bits in MPFR_RUNGS {
            let mp = mix(&brackets_in::<Float>(s12, self.mh2, self.m, bits, None), self.m, mu_r, orders, bits);
            if consider(mp, Precision::Multi(bits)) {
                break;
            }
        }
        Ok((best.1, best.2))
    }
}

/// The masses, couplings and scale that the one-loop QCD amplitudes depend on.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OneLoopInputs {
    /// Squared Higgs mass in GeV^2.
    pub mh2: f64,
    /// Top-quark mass of the loop in GeV.
    pub mt: f64,
    /// Bottom-quark mass of the loop in GeV (zero: no bottom loop).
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

/// pp_hj's form factors from the plugin's returned ones (the inverse of [`to_plugin`];
/// `y` must not vanish).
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
/// `eps^order` (`0..=2`), in pp_hj's normalisation, in binary64 (see
/// [`form_factors_to_tolerance`] for the escalation).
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

/// [`form_factors`] at every order `eps^0..eps^max_order`, in binary64.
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
    form_factors_to_tolerance(contribution, subprocess, s, t, u, inputs, max_order, f64::INFINITY)
        .map(|(list, _)| list)
}

/// [`form_factors_all_orders`] in the first arithmetic that brings every bound to at most
/// `tolerance` times its form factor (the quark channels escalate through double-double
/// and MPFR, [`QuarkLoop::form_factors`]; `g g > H g` through [`crate::top_loop::TopLoop`],
/// whose tolerance refers to the Gram norm of the amplitude), or the best evaluation, and
/// the arithmetic of the quark channels.
///
/// # Errors
/// As [`form_factors`].
#[allow(clippy::too_many_arguments)]
pub fn form_factors_to_tolerance(
    contribution: Contribution,
    subprocess: Subprocess,
    s: f64,
    t: f64,
    u: f64,
    inputs: &OneLoopInputs,
    max_order: u8,
    tolerance: f64,
) -> Result<(Vec<OneLoopFormFactors>, Precision)> {
    let (m, _) = inputs.loop_of(contribution)?;
    match subprocess.slot_invariants(s, t, u) {
        None => {
            let mut top_loop = crate::top_loop::TopLoop::new()?;
            let list = gg_form_factors(contribution, &mut top_loop, t, u, inputs.mh2, m, max_order, tolerance)?;
            Ok((list, Precision::Double))
        }
        Some(slots) => {
            let kernel = QuarkLoop::new(m, inputs.mh2);
            let (list, precision) = kernel.form_factors(slots.s12, 0.0, inputs.mu_r, max_order, tolerance)?;
            Ok((quark_list(&list), precision))
        }
    }
}

/// The quark-channel form factors `F_1 = F_2` as [`OneLoopFormFactors`].
pub(crate) fn quark_list(list: &[(C, f64)]) -> Vec<OneLoopFormFactors> {
    let zero = c(0.0, 0.0);
    list.iter()
        .map(|&(f, e)| OneLoopFormFactors {
            values: [f, f, zero, zero],
            errors: [e, e, 0.0, 0.0],
        })
        .collect()
}

/// The `g g > H g` one-loop form factors at `eps^0` with the evaluator `top_loop` (reused
/// across points) for a loop of mass `m` (zero: no amplitude), at the point `(mH^2, t, u)`
/// ([`crate::top_loop::Point::MassAndTransfers`], as the generic top-loop provider): both
/// transfers are taken as given, so a supplied `u` is not re-derived from `s` and `t`, which
/// cancels in the collinear limit `u -> 0`, and `s = mH^2 - t - u` is a sum of three
/// positive numbers.
///
/// # Errors
/// [`Error::Unsupported`] beyond `eps^0`; the errors of [`crate::top_loop::TopLoop`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn gg_form_factors(
    contribution: Contribution,
    top_loop: &mut crate::top_loop::TopLoop,
    t: f64,
    u: f64,
    mh2: f64,
    m: f64,
    max_order: u8,
    tolerance: f64,
) -> Result<Vec<OneLoopFormFactors>> {
    if max_order > 0 {
        return Err(Error::Unsupported(format!(
            "the eps^1 and eps^2 coefficients of the one-loop g g > H g amplitude \
             ({}) have no closed form here: they come from the one-loop master integrals \
             of the two-loop source (the QCD evaluator asks it for them)",
            contribution.plugin_switch().unwrap_or("top")
        )));
    }
    if !(m > 0.0) {
        return Ok(vec![OneLoopFormFactors {
            values: [c(0.0, 0.0); 4],
            errors: [0.0; 4],
        }]);
    }
    let point = crate::top_loop::Point::MassAndTransfers { mh2, t, u };
    let evaluation = if tolerance.is_finite() {
        top_loop.evaluate_with(point, m, tolerance)?
    } else {
        top_loop.evaluate(point, m)?
    };
    Ok(vec![OneLoopFormFactors {
        values: evaluation.form_factors.values,
        errors: evaluation.form_factor_errors,
    }])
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

#[cfg(test)]
mod tests {
    use super::*;
    use symbolica::domains::float::{RealLike, SingleFloat};

    #[test]
    fn zeta3_and_the_tadpole_constants() {
        let z = zeta3(&0.0_f64);
        assert!((z - 1.202_056_903_159_594_3).abs() < 4e-16, "{z}");
        // 60 digits of zeta(3) against the MPFR series.
        let mp = zeta3(&Float::with_val(300, 0.0));
        let text = "1.20205690315959428539973816151144999076498629234049888179227";
        let exact = crate::params::decimal(text).unwrap();
        let difference = (mp.clone() - &mp.from_rational(&exact)).to_f64().abs();
        assert!(difference < 1e-59, "{difference:e}");
        let dd = tadpole(&DoubleFloat::from(0.0));
        assert!((dd[4].to_f64() - 9.0 * std::f64::consts::PI.powi(4) / 1440.0).abs() < 1e-15);
    }

    #[test]
    fn a_massless_loop_gives_no_amplitude() {
        let kernel = QuarkLoop::new(0.0, 15625.0);
        let (list, _) = kernel.form_factors(-3.0e5, 0.0, 125.0, 2, 1e-10).unwrap();
        assert!(list.iter().all(|(v, e)| v.re == 0.0 && v.im == 0.0 && *e == 0.0));
    }
}
