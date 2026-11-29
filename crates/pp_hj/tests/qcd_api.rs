//! The QCD pieces through the public API: subprocess routing, crossing and charge
//! conjugation of the one-loop amplitudes, the output modes, the grid masses, the term
//! names and the "not yet available" errors of the two-loop pieces.
//!
//! The tests pass with and without `SYMBOLICA_LICENSE`: without a licence only one
//! thread may use Symbolica (deriving the parameters of a calculator uses it), so every
//! test body then runs on one shared thread ([`symbolic`]).

use std::sync::OnceLock;
use std::sync::mpsc;

use pp_hj::calculator::{Calculator, NamedTerm, Points};
use pp_hj::matrix_element::{AlphaS, HelicitySelection};
use pp_hj::qcd::{QcdOptions, QcdOutput, Subprocess};
use pp_hj::{Contribution, Error};

type Job = Box<dyn FnOnce() + Send>;

/// Run a test body: directly with a Symbolica licence; without one on a single
/// long-lived thread that owns Symbolica's restricted state for all the tests of this
/// binary. Panics are passed on to the calling test.
fn symbolic<R: Send + 'static>(body: impl FnOnce() -> R + Send + 'static) -> R {
    if pp_hj::symbolic_guard::is_licensed() {
        return body();
    }
    static WORKER: OnceLock<mpsc::Sender<Job>> = OnceLock::new();
    let worker = WORKER.get_or_init(|| {
        let (sender, receiver) = mpsc::channel::<Job>();
        std::thread::Builder::new()
            .name("symbolica".into())
            .spawn(move || {
                for job in receiver {
                    job();
                }
            })
            .expect("the Symbolica thread of the tests");
        sender
    });
    let (sender, receiver) = mpsc::channel();
    worker
        .send(Box::new(move || {
            let _ = sender.send(std::panic::catch_unwind(std::panic::AssertUnwindSafe(body)));
        }))
        .expect("the Symbolica thread of the tests is running");
    match receiver.recv().expect("the test body reports back") {
        Ok(value) => value,
        Err(panic) => std::panic::resume_unwind(panic),
    }
}

fn calculator(output: QcdOutput) -> Calculator {
    Calculator::builder()
        .qcd_options(QcdOptions { output, ..QcdOptions::default() })
        .default_banks(false)
        .build()
        .unwrap()
}

fn points(calculator: &Calculator) -> Points {
    let s = vec![1.0e6, 9.0e4, 2.25e6, 3.0e4];
    let t = vec![-2.9575258459929121e5, -3.9e4, -3.3e5, -1.0e4];
    calculator.invariants(s, t).unwrap()
}

fn values(calculator: &Calculator, subprocess: Subprocess, term: &str, points: &Points) -> Vec<f64> {
    calculator
        .evaluate_subprocess(
            subprocess,
            &[NamedTerm::parse(term).unwrap()],
            points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap()
        .remove(0)
}

#[test]
fn defaults_use_the_grid_masses() {
    symbolic(defaults_use_the_grid_masses_body);
}

fn defaults_use_the_grid_masses_body() {
    let calculator = calculator(QcdOutput::default());
    let parameters = calculator.parameters();
    assert_eq!(parameters.mh(), 125.0);
    assert!((parameters.mt() * parameters.mt() / (parameters.mh2() * 23.0 / 12.0) - 1.0).abs() < 1e-15);
    assert_eq!(parameters.mb(), 4.2);
    // Without QCD options the pp_hj defaults are unchanged.
    let plain = Calculator::builder().default_banks(false).build().unwrap();
    assert_eq!(plain.parameters().mh(), 125.09);
}

#[test]
fn crossings_and_charge_conjugation_of_the_one_loop_amplitudes() {
    symbolic(crossings_and_charge_conjugation_of_the_one_loop_amplitudes_body);
}

fn crossings_and_charge_conjugation_of_the_one_loop_amplitudes_body() {
    let calculator = calculator(QcdOutput::default());
    let mh2 = calculator.parameters().mh2();
    let p = points(&calculator);
    let Points::Invariants(batch) = &p else { unreachable!() };
    // The same points with the beams exchanged: t <-> u.
    let swapped = calculator
        .invariants((0..batch.len()).map(|i| batch.get(i).s).collect(), (0..batch.len()).map(|i| mh2 - batch.get(i).s - batch.get(i).t).collect())
        .unwrap();
    for term in ["|qcd1l|^2", "|top|^2", "2Re(bottom top*)", "2Re(top HEFT*)", "|HEFT|^2"] {
        for (a, b) in [
            (Subprocess::QQbarHg, Subprocess::QbarQHg),
            (Subprocess::QgHq, Subprocess::GqHq),
            (Subprocess::QbargHqbar, Subprocess::GqbarHqbar),
        ] {
            let direct = values(&calculator, a, term, &p);
            let crossed = values(&calculator, b, term, &swapped);
            for (x, y) in direct.iter().zip(&crossed) {
                assert!((x / y - 1.0).abs() < 1e-13, "{term} {a} vs {b}: {x} vs {y}");
            }
        }
        // Charge conjugation: q g > H q and q~ g > H q~ agree.
        let quark = values(&calculator, Subprocess::QgHq, term, &p);
        let antiquark = values(&calculator, Subprocess::QbargHqbar, term, &p);
        for (x, y) in quark.iter().zip(&antiquark) {
            assert!((x / y - 1.0).abs() < 1e-13, "{term}: {x} vs {y}");
        }
    }
    // g g > H g: Bose symmetry t <-> u, and the generic and QCD routes agree.
    let gg = values(&calculator, Subprocess::GgHg, "|qcd1l|^2", &p);
    let gg_swapped = values(&calculator, Subprocess::GgHg, "|qcd1l|^2", &swapped);
    for (x, y) in gg.iter().zip(&gg_swapped) {
        assert!((x / y - 1.0).abs() < 1e-9, "{x} vs {y}");
    }
    let generic = calculator
        .evaluate(&[NamedTerm::parse("|top+bottom|^2").unwrap()], &p, AlphaS::Reference, HelicitySelection::Summed)
        .unwrap()
        .remove(0);
    let evaluator = calculator.qcd_evaluator().unwrap();
    let Points::Invariants(batch) = &p else { unreachable!() };
    let qcd = evaluator
        .evaluate(Subprocess::GgHg, &NamedTerm::parse("|qcd1l|^2").unwrap().terms().to_vec(), batch, AlphaS::Reference, HelicitySelection::Summed)
        .unwrap();
    for (x, y) in generic.iter().zip(&qcd.values[0]) {
        assert!((x / y - 1.0).abs() < 1e-9, "{x} vs {y}");
    }
}

#[test]
fn output_modes() {
    symbolic(output_modes_body);
}

fn output_modes_body() {
    let p = |c: &Calculator| points(c);
    let orders = |a: i8| calculator(QcdOutput::AmplitudeOrders { one_loop: a, two_loop: 0 });
    let laurent = |k: i8| calculator(QcdOutput::Laurent { order: k });
    let subprocess = Subprocess::QQbarHg;
    let a0 = values(&orders(0), subprocess, "|top|^2", &p(&orders(0)));
    let a1 = values(&orders(1), subprocess, "|top|^2", &p(&orders(1)));
    let l0 = values(&laurent(0), subprocess, "|top|^2", &p(&laurent(0)));
    let l1 = values(&laurent(1), subprocess, "|top|^2", &p(&laurent(1)));
    let l2 = values(&laurent(2), subprocess, "|top|^2", &p(&laurent(2)));
    let remainder = values(&calculator(QcdOutput::FiniteRemainder), subprocess, "|top|^2", &p(&laurent(0)));
    for i in 0..a0.len() {
        assert_eq!(a0[i], l0[i]);
        assert_eq!(a0[i], remainder[i]);
        // [|A|^2]_2 = 2 Re(A0 A2*) + |A1|^2 contains |A1|^2 = the plugin's eps^1 output.
        assert!(a1[i] > 0.0 && l1[i].is_finite() && l2[i].is_finite());
    }
    // g g > H g beyond eps^0 needs the transported masters; two-loop pieces are not yet
    // available in any mode.
    let gg = laurent(1).evaluate_subprocess(
        Subprocess::GgHg,
        &[NamedTerm::parse("|top|^2").unwrap()],
        &p(&laurent(1)),
        AlphaS::Reference,
        HelicitySelection::Summed,
    );
    assert!(matches!(gg, Err(Error::Unsupported(message)) if message.contains("not yet available")));
    for output in [QcdOutput::default(), QcdOutput::Laurent { order: 0 }, QcdOutput::FiniteRemainder] {
        let c = calculator(output);
        for subprocess in Subprocess::ALL {
            let result = c.evaluate_subprocess(
                subprocess,
                &[NamedTerm::parse("2Re(qcd2l qcd1l*)").unwrap()],
                &p(&c),
                AlphaS::Reference,
                HelicitySelection::Summed,
            );
            assert!(
                matches!(&result, Err(Error::Unsupported(message)) if message.contains("not yet available")),
                "{subprocess} {output:?}: {result:?}"
            );
        }
    }
}

#[test]
fn form_factors_and_prefactors() {
    symbolic(form_factors_and_prefactors_body);
}

fn form_factors_and_prefactors_body() {
    let calculator = calculator(QcdOutput::default());
    let p = points(&calculator);
    for subprocess in Subprocess::ALL {
        for contribution in [Contribution::TopLoop, Contribution::BottomLoop, Contribution::Heft] {
            let ours = calculator.qcd_form_factors(contribution, subprocess, &p, 0, false).unwrap();
            assert!(ours.failures.iter().all(Option::is_none), "{subprocess} {contribution:?}");
            if contribution != Contribution::Heft {
                let plugin = calculator.qcd_form_factors(contribution, subprocess, &p, 0, true).unwrap();
                assert!(plugin.values.iter().all(|row| row.iter().all(|z| z.re.is_finite())));
            }
        }
        let two_loop = calculator.qcd_form_factors(Contribution::TopTwoLoopQcd, subprocess, &p, 0, false);
        assert!(matches!(two_loop, Err(Error::Unsupported(_))));
    }
    // The two-loop pieces scale with aS^(5/2), the one-loop ones with aS^(3/2).
    let parameters = calculator.parameters();
    let ratio = parameters.prefactor_with_alpha_s(Contribution::BottomTwoLoopTopBubble, 0.2).im
        / parameters.prefactor_with_alpha_s(Contribution::BottomLoop, 0.2).im;
    assert!((ratio / (4.0 * std::f64::consts::PI * 0.2) - 1.0).abs() < 1e-14);
}

#[test]
fn helicity_configurations_add_up_to_the_sum() {
    symbolic(helicity_configurations_add_up_to_the_sum_body);
}

fn helicity_configurations_add_up_to_the_sum_body() {
    use pp_hj::tensor::HelicityConfiguration;
    let calculator = calculator(QcdOutput::Laurent { order: 1 });
    let p = points(&calculator);
    for subprocess in &Subprocess::ALL[1..] {
        for term in ["|qcd1l|^2", "2Re(top HEFT*)"] {
            let summed = values(&calculator, *subprocess, term, &p);
            let mut total = vec![0.0; summed.len()];
            let mut nonzero = 0;
            for configuration in HelicityConfiguration::ALL {
                let one = calculator
                    .evaluate_subprocess(
                        *subprocess,
                        &[NamedTerm::parse(term).unwrap()],
                        &p,
                        AlphaS::Reference,
                        HelicitySelection::Configuration(configuration),
                    )
                    .unwrap()
                    .remove(0);
                if one.iter().any(|x| *x != 0.0) {
                    nonzero += 1;
                }
                for (sum, x) in total.iter_mut().zip(&one) {
                    *sum += x;
                }
            }
            // Helicity conservation on the massless quark line: four configurations.
            assert_eq!(nonzero, 4, "{subprocess} {term}");
            for (x, y) in total.iter().zip(&summed) {
                assert!((x / y - 1.0).abs() < 1e-13, "{subprocess} {term}: {x} vs {y}");
            }
        }
    }
}
