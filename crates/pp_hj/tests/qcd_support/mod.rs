//! Helpers of the QCD tests: test data, exact numbers, the vacuum polarisation of a heavy
//! quark, and the old code's normalisation of the two-mass (He) masters, which pp_hj does
//! not offer and the tests use only to compare with the old worker.

#![allow(dead_code)]

use std::io::Read;

use pp_hj::qcd_amplitude::labels::{Family, MassLabel};
use pp_hj::qcd_amplitude::masters::{MasterValues, ORDERS, Series, multiply};
use pp_hj::symbolica::domains::float::{Complex, Float, FloatLike, Real, SingleFloat};
use pp_hj::symbolica::domains::rational::Rational;

/// A gzipped JSON file of `tests/qcd_data`.
pub fn read<T: serde::de::DeserializeOwned>(name: &str) -> T {
    let path = format!("{}/tests/qcd_data/{name}", env!("CARGO_MANIFEST_DIR"));
    let bytes = std::fs::read(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut text = String::new();
    flate2::read::GzDecoder::new(&bytes[..]).read_to_string(&mut text).unwrap();
    serde_json::from_str(&text).unwrap()
}

pub fn rational(text: &str) -> Rational {
    pp_hj::cache::parse_rational(text).unwrap()
}

/// The masters with the He masters in the old code's normalisation (since May 2022): the
/// point divided by the squared mass of the Higgs-coupled loop, i.e. the GeV-unit masters
/// times `(m^2)^(2 eps)`, `m = mt` for `topbottom` and `mb` for `bottomtop` (GeV). With
/// these masters the evaluation reproduces the old worker, including its unit-dependent
/// `ytmb` and `ybmt` in the quark channels.
pub fn old_code_he(masters: &MasterValues<Float>, mt2: &Rational, mb2: &Rational) -> MasterValues<Float> {
    let mut out = masters.clone();
    for (label, series) in out.values.iter_mut() {
        if label.family != Family::He {
            continue;
        }
        let m2 = if label.mass == MassLabel::TopBottom { mt2 } else { mb2 };
        let p = series[0].re.zero();
        let x = p.from_i64(2) * p.from_rational(m2).log();
        let mut factor: Vec<Complex<Float>> = Vec::with_capacity(ORDERS);
        let mut term = p.one();
        for k in 0..ORDERS {
            if k > 0 {
                term = term * &x / &p.from_i64(k as i64);
            }
            factor.push(Complex::new(term.clone(), p.zero()));
        }
        let factor: Series<Float> = factor.try_into().unwrap();
        *series = multiply(series, &factor);
    }
    out
}

/// `F(x) = 4 int_0^1 y (1-y) ln(1 - x y (1-y) - i0) dy`, the on-shell-subtracted one-loop
/// vacuum polarisation of a heavy quark (`T_F = 1/2`, units of `alpha_s/(4 pi)`, sign of
/// `-Pi`), for `x = q^2/m^2 < 0` or `x > 4`.
pub fn vacuum_polarisation(x: f64) -> (f64, f64) {
    assert!(x < 0.0 || x > 4.0, "x = {x} between 0 and 4");
    let beta = (1.0 - 4.0 / x).sqrt();
    let (yp, ym) = ((1.0 + beta) / 2.0, (1.0 - beta) / 2.0);
    // P(y) = y^2/2 - y^3/3; J(a) = int_0^1 y(1-y) ln|y - a| dy
    let p = |y: f64| y * y / 2.0 - y * y * y / 3.0;
    let j = |a: f64| (1.0 / 6.0 - p(a)) * (1.0 - a).abs().ln() + p(a) * a.abs().ln() - 5.0 / 36.0 - a / 3.0 + a * a / 3.0;
    let re = 4.0 * (x.abs().ln() / 6.0 + j(yp) + j(ym));
    let im = if x > 4.0 { -4.0 * std::f64::consts::PI * (p(yp) - p(ym)) } else { 0.0 };
    (re, im)
}
