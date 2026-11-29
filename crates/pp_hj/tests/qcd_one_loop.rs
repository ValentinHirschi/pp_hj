//! One-loop QCD amplitudes against the old plugin: its one-loop form factors at exact grid
//! points (`tests/qcd_data/one_loop_reference.json`, all channels, `eps^0..eps^2`, top and
//! bottom loops, two scales) and its four one-loop validation numbers
//! (`pphj_validation_results.txt`).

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

/// The parameters of the plugin's `restrict_validation.dat`.
fn validation_parameters() -> pp_hj::params::Parameters {
    let inputs = pp_hj::params::SmInputs::from_decimals([
        "132.2319",
        "1.16639e-5",
        "91.1876",
        "125",
        "173.05466381079324",
        "173.05466381079324",
        "0.118",
    ])
    .unwrap()
    .with_bottom("4.2", "4.2")
    .unwrap();
    pp_hj::params::Parameters::new(inputs).unwrap()
}

#[test]
fn one_loop_validation_numbers_of_the_plugin() {
    use pp_hj::kinematics::MomentumBatch;
    use pp_hj::matrix_element::{AlphaS, Term};
    use pp_hj::qcd::{QcdEvaluator, QcdOptions};

    let parameters = validation_parameters();
    let momenta = MomentumBatch::from_rows(&VALIDATION_MOMENTA).unwrap();
    let points = momenta.mandelstam(&parameters.mh2(), &1e-10).unwrap();
    let evaluator = QcdEvaluator::new(parameters, QcdOptions::default()).unwrap();
    let term = Term::squared(&[Contribution::TopLoop]).unwrap();
    // pphj_validation_results.txt, P50..P80.
    let expected = [
        (Subprocess::GgHg, 1.1760899905579926E-003),
        (Subprocess::QQbarHg, 7.6556204223734661E-005),
        (Subprocess::QgHq, 2.9512722165391040E-004),
        (Subprocess::GqHq, 4.8478304668049021E-005),
    ];
    for (subprocess, value) in expected {
        let result = evaluator
            .evaluate(subprocess, std::slice::from_ref(&term), &points, AlphaS::Reference)
            .unwrap();
        let ours = result.values[0][0];
        let error = (ours / value - 1.0).abs();
        println!("{subprocess}: {ours:.16e} vs {value:.16e} ({:+.3e}), estimate {:.1e}", ours / value - 1.0, result.errors[0][0] / ours);
        assert!(error < 1e-6, "{subprocess}: {ours} vs {value}");
    }
}
