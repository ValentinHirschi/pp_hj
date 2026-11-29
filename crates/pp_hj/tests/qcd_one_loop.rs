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
                .evaluate(subprocess, std::slice::from_ref(&term), &points, AlphaS::Reference, HelicitySelection::Summed)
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
