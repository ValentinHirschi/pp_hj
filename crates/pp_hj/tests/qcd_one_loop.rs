//! One-loop QCD amplitudes against the old plugin: its one-loop form factors at exact grid
//! points (`tests/qcd_data/one_loop_reference.json`, all channels, `eps^0..eps^2`, top and
//! bottom loops, two scales), at the validation point off the grid
//! (`tests/qcd_data/validation_point_one_loop.json`, every subprocess, three scales, two top
//! masses) and its four one-loop validation numbers (`pphj_validation_results.txt`).

use pp_hj::Contribution;
use pp_hj::qcd::one_loop::{self, OneLoopInputs};
use pp_hj::qcd::subprocess::Subprocess;
use serde_json::Value;
use symbolica::domains::float::Complex;

const MH2: f64 = 15625.0;
const MT2: f64 = 359375.0 / 12.0;
const MB: f64 = 4.2;

fn rational(text: &str) -> f64 {
    match text.split_once('/') {
        Some((a, b)) => a.parse::<f64>().unwrap() / b.parse::<f64>().unwrap(),
        None => text.parse().unwrap(),
    }
}

fn number(text: &str) -> f64 {
    text.replace("*^", "e").parse().unwrap()
}

fn complex(value: &Value) -> Complex<f64> {
    let pair = value.as_array().unwrap();
    Complex::new(number(pair[0].as_str().unwrap()), number(pair[1].as_str().unwrap()))
}

fn reference() -> Vec<Value> {
    let text = include_str!("qcd_data/one_loop_reference.json");
    serde_json::from_str::<Value>(text).unwrap().as_array().unwrap().clone()
}

fn relative(a: Complex<f64>, b: Complex<f64>) -> f64 {
    let d = Complex::new(a.re - b.re, a.im - b.im);
    d.re.hypot(d.im) / b.re.hypot(b.im)
}

#[test]
fn one_loop_form_factors_match_the_plugin_at_grid_points() {
    let mut worst: f64 = 0.0;
    let mut compared = 0;
    for point in reference() {
        let s = rational(point["s"].as_str().unwrap());
        let t = rational(point["t"].as_str().unwrap());
        let u = MH2 - s - t;
        for (set, subprocess) in [
            ("qqhg1", Subprocess::QQbarHg),
            ("qqhg2", Subprocess::QgHq),
            ("qqhg3", Subprocess::QbargHqbar),
            ("gghg", Subprocess::GgHg),
        ] {
            for (file, part, contribution) in [
                ("top", "yt", Contribution::TopLoop),
                ("topbottom", "yt", Contribution::TopLoop),
                ("topbottom", "yb", Contribution::BottomLoop),
            ] {
                for mu in [125.0, 250.0] {
                    let inputs = OneLoopInputs {
                        mh2: MH2,
                        mt: MT2.sqrt(),
                        mb: MB,
                        yt: 1.0,
                        yb: 1.0,
                        mu_r: mu,
                    };
                    let max_order = if subprocess == Subprocess::GgHg { 0 } else { 2 };
                    let ours = one_loop::form_factors_all_orders(
                        contribution, subprocess, s, t, u, &inputs, max_order,
                    )
                    .unwrap();
                    for (order, form_factors) in ours.iter().enumerate() {
                        let key = format!("{set}|{file}|{part}|mu{mu}|eps{order}");
                        let expected = point[&key].as_array().unwrap_or_else(|| panic!("{key}"));
                        let plugin = one_loop::to_plugin(subprocess, &form_factors.values, s, t, u, 1.0);
                        for (i, value) in expected.iter().enumerate() {
                            let want = complex(value);
                            let error = relative(plugin[i], want);
                            worst = worst.max(error);
                            compared += 1;
                            assert!(
                                error < 1e-12,
                                "{key} FF{}: {:?} vs plugin {:?} (relative {error:.2e})",
                                i + 1,
                                plugin[i],
                                want
                            );
                        }
                    }
                }
            }
        }
    }
    println!("{compared} plugin form factors, largest relative difference {worst:.2e}");
}

/// A mass of the old worker's inputs: an exact rational or `125*Sqrt[23/12]`.
fn mass(text: &str) -> f64 {
    if text == "125*Sqrt[23/12]" { MT2.sqrt() } else { rational(text) }
}

#[test]
fn one_loop_form_factors_match_the_old_code_at_the_validation_point() {
    let text = include_str!("qcd_data/validation_point_one_loop.json");
    let data: Value = serde_json::from_str(text).unwrap();
    let mut worst: f64 = 0.0;
    let mut compared = 0;
    for configuration in data["configurations"].as_array().unwrap() {
        let field = |key: &str| configuration[key].as_str().unwrap();
        for entry in configuration["entries"].as_array().unwrap() {
            let subprocess = Subprocess::parse(entry["process"].as_str().unwrap()).unwrap();
            let order = entry["eps_order"].as_u64().unwrap() as u8;
            if subprocess == Subprocess::GgHg && order > 0 {
                continue;
            }
            let (contribution, y) = match entry["piece"].as_str().unwrap() {
                "yt" => (Contribution::TopLoop, number(field("yt"))),
                _ => (Contribution::BottomLoop, number(field("yb"))),
            };
            let inputs = OneLoopInputs {
                mh2: rational(field("mh")).powi(2),
                mt: mass(field("mt")),
                mb: mass(field("mb")),
                yt: 1.0,
                yb: 1.0,
                mu_r: rational(entry["mu"].as_str().unwrap()),
            };
            let s = rational(entry["s"].as_str().unwrap());
            let t = rational(entry["t"].as_str().unwrap());
            let u = inputs.mh2 - s - t;
            let ours = one_loop::form_factors(contribution, subprocess, s, t, u, &inputs, order).unwrap();
            let plugin = one_loop::to_plugin(subprocess, &ours.values, s, t, u, y);
            let expected: Vec<Complex<f64>> = entry["ff"]
                .as_array()
                .unwrap()
                .iter()
                .map(|pair| Complex::new(pair[0].as_f64().unwrap(), pair[1].as_f64().unwrap()))
                .collect();
            let scale = expected.iter().map(|z| z.re.hypot(z.im)).fold(0.0, f64::max);
            for (i, want) in expected.iter().enumerate() {
                let d = Complex::new(plugin[i].re - want.re, plugin[i].im - want.im);
                let error = d.re.hypot(d.im) / scale;
                worst = worst.max(error);
                compared += 1;
                assert!(error < 1e-12, "{entry}: FF{} {:?} vs {want:?} ({error:.2e})", i + 1, plugin[i]);
            }
        }
    }
    assert!(compared > 400, "{compared}");
    println!("{compared} form factors at the validation point, largest relative difference {worst:.2e}");
}

#[test]
fn heft_is_the_heavy_top_limit_of_the_quark_amplitudes() {
    let (s, t) = (1.0e4, -3.0e3);
    let u = MH2 - s - t;
    for subprocess in &Subprocess::ALL[1..] {
        let heft = one_loop::heft_quark_form_factors(*subprocess, s, t, u).unwrap();
        let mut previous = f64::INFINITY;
        for mt in [1.0e3, 1.0e4, 1.0e5] {
            let inputs = OneLoopInputs { mh2: MH2, mt, mb: MB, yt: 1.0, yb: 1.0, mu_r: 125.0 };
            let f = one_loop::form_factors(Contribution::TopLoop, *subprocess, s, t, u, &inputs, 0)
                .unwrap()
                .values;
            // HEFT prefactor -CHEFT G/2 = G^3/(24 pi^2 v); top: i (mt/v) G^3. So the top
            // form factor times 24 i pi^2 mt tends to the HEFT one.
            let scaled = Complex::new(-f[0].im * 24.0 * std::f64::consts::PI.powi(2) * mt, f[0].re * 24.0 * std::f64::consts::PI.powi(2) * mt);
            let error = relative(scaled, heft[0]);
            assert!(error < previous, "{subprocess} at mt = {mt}: {error}");
            previous = error;
        }
        assert!(previous < 1e-6, "{subprocess}: {previous}");
    }
}

/// The momenta of the plugin's `pphj_validation_results.txt` (MadGraph order).
const VALIDATION_MOMENTA: [f64; 16] = [
    0.50000000000000000E+03, 0.0, 0.0, 0.50000000000000000E+03,
    0.50000000000000000E+03, 0.0, 0.0, -0.50000000000000000E+03,
    0.50781249999999989E+03, 0.10919109249939791E+03, 0.43788030840236956E+03, -0.19643491540070883E+03,
    0.49218750000000011E+03, -0.10919109249939793E+03, -0.43788030840236962E+03, 0.19643491540070877E+03,
];

/// The parameters of the plugin's `restrict_validation.dat` with the top mass `mt` (as
/// `MT = ymt`).
fn validation_parameters(mt: &str) -> pp_hj::params::Parameters {
    let inputs = pp_hj::params::SmInputs::from_decimals([
        "132.2319", "1.16639e-5", "91.1876", "125", mt, mt, "0.118",
    ])
    .unwrap()
    .with_bottom("4.2", "4.2")
    .unwrap();
    pp_hj::params::Parameters::new(inputs).unwrap()
}

/// `pphj_validation_results.txt`, P50..P80 (`|top|^2` at the validation point).
const VALIDATION_ONE_LOOP: [(Subprocess, f64); 4] = [
    (Subprocess::GgHg, 1.1760899905579926E-003),
    (Subprocess::QQbarHg, 7.6556204223734661E-005),
    (Subprocess::QgHq, 2.9512722165391040E-004),
    (Subprocess::GqHq, 4.8478304668049021E-005),
];

/// `|top|^2` of the four validation subprocesses with `MT = ymt = mt`, with the relative
/// error estimates.
fn validation_one_loop(mt: &str) -> Vec<(Subprocess, f64, f64)> {
    use pp_hj::kinematics::MomentumBatch;
    use pp_hj::matrix_element::{AlphaS, HelicitySelection, Term};
    use pp_hj::qcd::{QcdEvaluator, QcdOptions};

    let parameters = validation_parameters(mt);
    let momenta = MomentumBatch::from_rows(&VALIDATION_MOMENTA).unwrap();
    let points = momenta.mandelstam(&parameters.mh2(), &1e-10).unwrap();
    let evaluator = QcdEvaluator::new(parameters, QcdOptions::default()).unwrap();
    let term = Term::squared(&[Contribution::TopLoop]).unwrap();
    VALIDATION_ONE_LOOP
        .iter()
        .map(|&(subprocess, _)| {
            let result = evaluator
                .evaluate(
                    subprocess,
                    std::slice::from_ref(&term),
                    &points,
                    AlphaS::Reference,
                    pp_hj::qcd::RenormalisationScale::Reference,
                    HelicitySelection::Summed,
                )
                .unwrap();
            let value = result.values[0][0];
            (subprocess, value, result.errors[0][0] / value)
        })
        .collect()
}

/// The plugin's four one-loop validation numbers. They were produced with
/// `MT = ymt = 173.0547` GeV, not with the `173.05466381079324` of the
/// `restrict_validation.dat` printed next to them (the old code's cached form factors at
/// that point carry `mt = 173.0547` too): at `173.0547` they are reproduced to rounding,
/// at the card's value they differ by `-2.6e-7`..`-5.4e-7`, the effect of the `2.1e-7`
/// relative shift of the top mass.
#[test]
fn one_loop_validation_numbers_of_the_plugin() {
    for ((subprocess, value, estimate), (_, reference)) in
        validation_one_loop("173.0547").into_iter().zip(VALIDATION_ONE_LOOP)
    {
        let difference = value / reference - 1.0;
        println!("{subprocess}: {value:.16e} vs {reference:.16e} ({difference:+.3e}), estimate {estimate:.1e}");
        assert!(difference.abs() < 1e-12, "{subprocess}: {value} vs {reference}");
        assert!(estimate < 1e-10, "{subprocess}: error estimate {estimate}");
    }
    for ((subprocess, value, _), (_, reference)) in
        validation_one_loop("173.05466381079324").into_iter().zip(VALIDATION_ONE_LOOP)
    {
        let difference = value / reference - 1.0;
        assert!((2e-7..6e-7).contains(&-difference), "{subprocess}: {difference:+.3e} at the card's MT");
    }
}

/// The quark form factors `F^(0..2)` (pp_hj's normalisation) at edge points, from a
/// 50-digit evaluation of the same formula with the one-scale integrals by mpmath
/// quadrature (`(label, s12, m, mu_r, [F0, F1, F2])`, `mH^2 = 15625`).
#[allow(clippy::type_complexity)]
const EDGE_REFERENCES: [(&str, f64, f64, f64, [(f64, f64); 3]); 8] = [
    ("soft, top", 15625.000156249998, 173.0, 125.0, [(0.0, -3.3955018361510868202e-9), (0.0, -4.7139005435459049608e-9), (0.0, -6.0680141281810772595e-9)]),
    ("soft, bottom", 15625.156250000002, 4.2, 125.0, [(1.3689701190296895094e-9, 2.5205051567679782264e-9), (4.0467691329197008301e-9, 1.6954858491353249799e-8), (4.6538227864311716802e-9, 5.5266836521118444918e-8)]),
    ("soft, top, mu 250", 15640.624999999998, 173.0, 250.0, [(0.0, -3.3922954065105546863e-9), (0.0, -9.4123594827824082806e-9), (0.0, -1.5851176735676580602e-8)]),
    ("below threshold", 119715.9999880284, 173.0, 125.0, [(0.0, -1.2778510699490623572e-9), (0.0, -4.3606993719226132997e-9), (0.0, -1.1185126076601839014e-8)]),
    ("above threshold", 119716.0000119716, 173.0, 62.5, [(2.2095347340358704195e-14, -1.2778731643806845821e-9), (5.2050264228185141874e-13, -2.5896727259741950176e-9), (6.1204429587112211539e-12, -6.3724021895753788977e-9)]),
    ("spacelike, bottom, large", -4000000000.0, 4.2, 125.0, [(-1.0003170512679767268e-19, 9.5786882733413529241e-19), (-6.615943946493877542e-19, 2.4136524204139621346e-18), (-2.2925850970527632893e-18, 1.2049025133378041826e-17)]),
    ("timelike, bottom, large", 5000000000.0, 4.2, 125.0, [(1.6943698519974584552e-19, 6.0851583318063598117e-19), (-4.3081458933013932312e-19, 1.7267469345728139966e-18), (1.7435896701785452162e-18, 7.1005376359808741414e-18)]),
    ("spacelike, top", -300000.0, 173.0, 125.0, [(0.0, 9.8547177695466635538e-11), (0.0, 8.5483538117446697591e-11), (0.0, 1.2423937222924846208e-10)]),
];

/// Next to the soft limit (where binary64 loses three digits per decade), at the threshold
/// `s12 = 4 m^2` (where the old form divided by `4 - z` and rounded `z` before forming the
/// distance) and at large `|s12|/m^2` the binary64 bounds hold, and the escalation through
/// double-double and MPFR reaches a tolerance of `1e-12`.
#[test]
fn quark_bounds_hold_and_escalation_reaches_the_tolerance() {
    use pp_hj::qcd::one_loop::{Precision, QuarkLoop};
    let mut escalated = std::collections::BTreeSet::new();
    for (label, s12, m, mu, reference) in EDGE_REFERENCES {
        let kernel = QuarkLoop::new(m, MH2);
        let scale = reference.iter().map(|(re, im)| re.hypot(*im)).fold(0.0, f64::max);
        for tolerance in [f64::INFINITY, 1e-12] {
            let (list, precision) = kernel.form_factors(s12, 0.0, mu, 2, tolerance).unwrap();
            for (n, ((value, bound), (re, im))) in list.iter().zip(reference).enumerate() {
                let want = Complex::new(re, im);
                let error = relative(*value, want) * want.re.hypot(want.im);
                assert!(
                    error <= *bound + 2e-16 * scale,
                    "{label} eps^{n} tolerance {tolerance:e} ({precision:?}): error {error:e} above the bound {bound:e}"
                );
                if tolerance.is_finite() {
                    assert!(*bound <= tolerance * want.re.hypot(want.im), "{label} eps^{n}: bound {bound:e} ({precision:?})");
                }
            }
            if tolerance.is_finite() {
                escalated.insert(precision);
            } else {
                assert_eq!(precision, Precision::Double);
            }
        }
    }
    // The soft points need double-double and MPFR.
    assert!(escalated.contains(&Precision::DoubleDouble) && escalated.iter().any(|p| matches!(p, Precision::Multi(_))), "{escalated:?}");
}

/// The rounding of the quark-line invariant next to the threshold is part of the bound.
#[test]
fn the_input_rounding_next_to_the_threshold_is_bounded() {
    use pp_hj::qcd::one_loop::QuarkLoop;
    let m = 173.0;
    let kernel = QuarkLoop::new(m, MH2);
    for distance in [1e-12, -1e-12, 1e-8, -1e-8] {
        let s12 = 4.0 * m * m * (1.0 + distance);
        let uncertainty = 4.0 * f64::EPSILON * s12;
        let (list, _) = kernel.form_factors(s12, uncertainty, 125.0, 2, f64::INFINITY).unwrap();
        for shifted in [s12 + uncertainty, s12 - uncertainty] {
            let (other, _) = kernel.form_factors(shifted, 0.0, 125.0, 2, f64::INFINITY).unwrap();
            for ((a, bound), (b, _)) in list.iter().zip(&other) {
                assert!(relative(*a, *b) * b.re.hypot(b.im) <= *bound, "distance {distance:e}");
            }
        }
    }
}
