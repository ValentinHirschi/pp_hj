//! The QCD pieces through the public API: subprocess routing, crossing and charge
//! conjugation of the one-loop amplitudes, the output modes, the one default parameter
//! set, the term names, the renormalisation scale per point, a massless bottom loop, the
//! flavour-counting warning, the kinds of per-point failures, the refusal of the
//! two-loop pieces off the stored nodes when transports are switched off, and what the
//! plain evaluations do with values that miss the precision target.
//!
//! The tests pass with and without `SYMBOLICA_LICENSE`: without a licence only one
//! thread may use Symbolica (deriving the parameters of a calculator uses it), so every
//! test body then runs on one shared thread ([`symbolic`]).

use std::sync::OnceLock;
use std::sync::mpsc;

use std::sync::Arc;

use pp_hj::calculator::{Calculator, MAX_SHORTFALL_WARNINGS, NamedTerm, Points, is_quick};
use pp_hj::kinematics::KinematicsBatch;
use pp_hj::matrix_element::{AlphaS, HelicitySelection};
use pp_hj::params::SmInputs;
use pp_hj::qcd::provider::{LaurentFormFactors, QcdFormFactorProvider, TwoLoopInputs};
use pp_hj::qcd::{QcdOptions, QcdOutput, RenormalisationScale, Subprocess};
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
        // the two-loop pieces (and g g > H g beyond eps^0) at the nodes of the QCD banks
        // only: the points below need transports, which these tests do not run
        .qcd_region(pp_hj::masters::engine::RegionPolicy::NodesOnly)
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
            RenormalisationScale::Reference,
            HelicitySelection::Summed,
        )
        .unwrap()
        .remove(0)
}

#[test]
fn one_default_parameter_set() {
    symbolic(one_default_parameter_set_body);
}

fn one_default_parameter_set_body() {
    // With or without QCD options: the grid masses of SmInputs::pp_hj_default.
    for calculator in [
        calculator(QcdOutput::default()),
        Calculator::builder().default_banks(false).build().unwrap(),
    ] {
        let parameters = calculator.parameters();
        assert_eq!(parameters.inputs(), &SmInputs::pp_hj_default());
        assert_eq!(parameters.mh(), 125.0);
        assert!((parameters.mt() * parameters.mt() / (parameters.mh2() * 23.0 / 12.0) - 1.0).abs() < 1e-15);
        assert_eq!((parameters.mb(), parameters.values().ymb), (4.2, 4.2));
        assert!(parameters.inputs().top_on_qcd_grid() && parameters.inputs().bottom_on_qcd_grid());
    }
    // One mass on top of the defaults changes that mass only.
    let one = Calculator::builder().mt("173").unwrap().default_banks(false).build().unwrap();
    let inputs = one.parameters().inputs();
    assert_eq!(inputs.mt, pp_hj::params::decimal("173").unwrap());
    let defaults = SmInputs::pp_hj_default();
    assert_eq!((&inputs.mh, &inputs.ymt, &inputs.mb, &inputs.ymb), (&defaults.mh, &defaults.ymt, &defaults.mb, &defaults.ymb));
    // A term's value does not depend on the other terms requested.
    let c = calculator(QcdOutput::default());
    let p = points(&c);
    for subprocess in [Subprocess::GgHg, Subprocess::QgHq] {
        let alone = values(&c, subprocess, "|top|^2", &p);
        let together = c
            .evaluate_subprocess(
                subprocess,
                &[NamedTerm::parse("|top|^2").unwrap(), NamedTerm::parse("|bottom|^2").unwrap()],
                &p,
                AlphaS::Reference,
                RenormalisationScale::Reference,
                HelicitySelection::Summed,
            )
            .unwrap();
        assert_eq!(alone, together[0], "{subprocess}");
    }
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
        .evaluate(
            Subprocess::GgHg,
            &NamedTerm::parse("|qcd1l|^2").unwrap().terms().to_vec(),
            batch,
            AlphaS::Reference,
            RenormalisationScale::Reference,
            HelicitySelection::Summed,
        )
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
    // g g > H g beyond eps^0 and the two-loop pieces need the masters at the points: not
    // stored nodes, and transports are switched off here, in every mode.
    let gg = laurent(1).evaluate_subprocess(
        Subprocess::GgHg,
        &[NamedTerm::parse("|top|^2").unwrap()],
        &p(&laurent(1)),
        AlphaS::Reference,
        RenormalisationScale::Reference,
        HelicitySelection::Summed,
    );
    assert!(matches!(gg, Err(Error::Unsupported(message)) if message.contains("not a stored node")));
    for output in [QcdOutput::default(), QcdOutput::Laurent { order: 0 }, QcdOutput::FiniteRemainder] {
        let c = calculator(output);
        for subprocess in Subprocess::ALL {
            let result = c.evaluate_subprocess(
                subprocess,
                &[NamedTerm::parse("2Re(qcd2l qcd1l*)").unwrap()],
                &p(&c),
                AlphaS::Reference,
                RenormalisationScale::Reference,
                HelicitySelection::Summed,
            );
            assert!(
                matches!(&result, Err(Error::Unsupported(message)) if message.contains("not a stored node")),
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
        // off the stored nodes, with transports switched off: every point fails, saying so
        let two_loop = calculator.qcd_form_factors(Contribution::TopTwoLoopQcd, subprocess, &p, 0, false).unwrap();
        assert!(
            two_loop.failures.iter().all(|f| f.as_ref().is_some_and(|m| m.contains("not a stored node"))),
            "{subprocess}: {:?}",
            two_loop.failures
        );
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
                        RenormalisationScale::Reference,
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

#[test]
fn renormalisation_scale_per_point() {
    symbolic(renormalisation_scale_per_point_body);
}

fn renormalisation_scale_per_point_body() {
    // eps^1 of the one-loop amplitudes depends on mu_R: a per-point scale gives the
    // values of a calculator whose QcdOptions carry that scale.
    let output = QcdOutput::AmplitudeOrders { one_loop: 1, two_loop: 0 };
    let base = calculator(output);
    let p = points(&base);
    let scales = [62.5, 125.0, 250.0, 500.0];
    let per_point = base
        .evaluate_subprocess(
            Subprocess::QQbarHg,
            &[NamedTerm::parse("|top|^2").unwrap()],
            &p,
            AlphaS::Reference,
            RenormalisationScale::PerPoint(&scales),
            HelicitySelection::Summed,
        )
        .unwrap()
        .remove(0);
    for (i, mu) in scales.iter().enumerate() {
        let fixed = Calculator::builder()
            .qcd_options(QcdOptions { output, mu_r: Some(*mu), ..QcdOptions::default() })
            .default_banks(false)
            .build()
            .unwrap();
        let value = values(&fixed, Subprocess::QQbarHg, "|top|^2", &p)[i];
        assert_eq!(per_point[i], value, "mu_r = {mu}");
    }
    // The scale matters at eps^1 (and not at eps^0).
    assert!((per_point[0] / values(&base, Subprocess::QQbarHg, "|top|^2", &p)[0] - 1.0).abs() > 1e-3);
    let eps0 = calculator(QcdOutput::default());
    let at_scales = eps0
        .evaluate_subprocess(
            Subprocess::QQbarHg,
            &[NamedTerm::parse("|top|^2").unwrap()],
            &p,
            AlphaS::Reference,
            RenormalisationScale::PerPoint(&scales),
            HelicitySelection::Summed,
        )
        .unwrap()
        .remove(0);
    assert_eq!(at_scales, values(&eps0, Subprocess::QQbarHg, "|top|^2", &p));
    // Wrong lengths and non-positive scales are refused.
    for bad in [&[125.0][..], &[125.0, 125.0, -1.0, 125.0][..]] {
        let result = base.evaluate_subprocess(
            Subprocess::QQbarHg,
            &[NamedTerm::parse("|top|^2").unwrap()],
            &p,
            AlphaS::Reference,
            RenormalisationScale::PerPoint(bad),
            HelicitySelection::Summed,
        );
        assert!(matches!(result, Err(Error::InvalidInput(_))), "{bad:?}");
    }
}

#[test]
fn massless_bottom_and_vanishing_bottom_yukawa() {
    symbolic(massless_bottom_and_vanishing_bottom_yukawa_body);
}

fn massless_bottom_and_vanishing_bottom_yukawa_body() {
    let reference = calculator(QcdOutput::default());
    let p = points(&reference);
    for (mb, ymb) in [("0", "4.2"), ("4.2", "0"), ("0", "0")] {
        let c = Calculator::builder()
            .mb(mb)
            .unwrap()
            .ymb(ymb)
            .unwrap()
            .default_banks(false)
            .build()
            .unwrap();
        for subprocess in [Subprocess::GgHg, Subprocess::QQbarHg, Subprocess::GqHq] {
            // The bottom pieces vanish, the top pieces are those of the defaults.
            assert!(values(&c, subprocess, "|bottom|^2", &p).iter().all(|x| *x == 0.0), "{subprocess} MB={mb} ymb={ymb}");
            assert_eq!(values(&c, subprocess, "|top|^2", &p), values(&reference, subprocess, "|top|^2", &p));
            assert_eq!(values(&c, subprocess, "|top+bottom|^2", &p), values(&reference, subprocess, "|top|^2", &p));
        }
    }
    // A two-loop piece with a massive bottom loop needs MB > 0, and says so.
    let massless = Calculator::builder().mb("0").unwrap().default_banks(false).build().unwrap();
    let result = massless.evaluate_subprocess(
        Subprocess::QgHq,
        &[NamedTerm::parse("2Re(ybqcd bottom*)").unwrap()],
        &p,
        AlphaS::Reference,
        RenormalisationScale::Reference,
        HelicitySelection::Summed,
    );
    assert!(matches!(&result, Err(Error::InvalidInput(m)) if m.contains("positive bottom mass")), "{result:?}");
}

/// Finite amplitudes whose squares leave the range of binary64 (here |t| = 1e-200 GeV^2,
/// unphysically close to the collinear limit): the point fails with the reason, at once.
#[test]
fn a_range_overflow_is_a_failure_with_its_reason() {
    symbolic(|| {
        let c = calculator(QcdOutput::default());
        let p = c.invariants(vec![1.0e6, 1.0e6], vec![-1.0e-150, -1.0e-200]).unwrap();
        let clock = std::time::Instant::now();
        let evaluation = c
            .evaluate_subprocess_detailed(
                Subprocess::QgHq,
                &[NamedTerm::parse("|top+bottom|^2").unwrap()],
                &p,
                AlphaS::Reference,
                RenormalisationScale::Reference,
                HelicitySelection::Summed,
            )
            .unwrap();
        assert!(clock.elapsed().as_secs_f64() < 5.0, "no escalation: {:?}", clock.elapsed());
        assert!(evaluation.values[0][0].is_finite() && evaluation.failures[0].is_none());
        let failure = evaluation.failures[1].as_deref().expect("a failure at the second point");
        assert!(failure.contains("overflows binary64"), "{failure}");
        assert!(!evaluation.met[1]);
    });
}

#[test]
fn bottom_pieces_at_nf_5_warn() {
    symbolic(bottom_pieces_at_nf_5_warn_body);
}

fn bottom_pieces_at_nf_5_warn_body() {
    let five = calculator(QcdOutput::default());
    let p = points(&five);
    values(&five, Subprocess::QgHq, "|top|^2", &p);
    assert!(five.warnings().iter().all(|w| !w.contains("nf = 5")));
    values(&five, Subprocess::QgHq, "|top+bottom|^2", &p);
    values(&five, Subprocess::GgHg, "2Re(bottom top*)", &p);
    let warnings: Vec<String> = five.warnings().into_iter().filter(|w| w.contains("nf = 5")).collect();
    assert_eq!(warnings.len(), 1, "{warnings:?}");
    assert!(warnings[0].contains("bottom") && warnings[0].contains("double counting"));
    let four = Calculator::builder()
        .qcd_options(QcdOptions { nf: 4, ..QcdOptions::default() })
        .default_banks(false)
        .build()
        .unwrap();
    values(&four, Subprocess::QgHq, "|top+bottom|^2", &p);
    assert!(four.warnings().iter().all(|w| !w.contains("nf = 5")));
    // A massless bottom quark (MB = 0) has no loop: nothing is counted twice.
    let massless = Calculator::builder().mb("0").unwrap().default_banks(false).build().unwrap();
    values(&massless, Subprocess::QgHq, "|top+bottom|^2", &p);
    values(&massless, Subprocess::GgHg, "2Re(bottom top*)", &p);
    assert!(massless.warnings().iter().all(|w| !w.contains("nf = 5")), "{:?}", massless.warnings());
}

/// A two-loop source that fails at the second point with a kinematics error.
#[derive(Debug)]
struct FailingProvider;

impl QcdFormFactorProvider for FailingProvider {
    fn two_loop(
        &self,
        _contribution: Contribution,
        _subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        _inputs: &TwoLoopInputs,
    ) -> pp_hj::Result<Vec<pp_hj::Result<LaurentFormFactors>>> {
        let zero = symbolica::domains::float::Complex::new(0.0, 0.0);
        Ok((0..points.len())
            .map(|i| {
                if i == 1 {
                    Err(Error::Kinematics("outside the grid".into()))
                } else {
                    Ok(LaurentFormFactors {
                        leading_order: -2,
                        coefficients: vec![[[zero; 4]; 3]; 3],
                        errors: vec![[[0.0; 4]; 3]; 3],
                    })
                }
            })
            .collect())
    }
}

#[test]
fn failures_at_points_keep_their_kind() {
    symbolic(failures_at_points_keep_their_kind_body);
}

fn failures_at_points_keep_their_kind_body() {
    let c = Calculator::builder()
        .qcd_two_loop(Arc::new(FailingProvider))
        .default_banks(false)
        .build()
        .unwrap();
    let p = points(&c);
    let term = [NamedTerm::parse("2Re(ytqcd top*)").unwrap()];
    let result = c.evaluate_subprocess(
        Subprocess::QgHq,
        &term,
        &p,
        AlphaS::Reference,
        RenormalisationScale::Reference,
        HelicitySelection::Summed,
    );
    assert!(matches!(&result, Err(Error::Kinematics(m)) if m.contains("point 1") && m.contains("outside the grid")), "{result:?}");
    let detailed = c
        .evaluate_subprocess_detailed(
            Subprocess::QgHq,
            &term,
            &p,
            AlphaS::Reference,
            RenormalisationScale::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    assert!(detailed.failures[1].is_some() && detailed.failures[0].is_none() && !detailed.met[1]);
}

/// A two-loop source with given values and error estimates at every point.
#[derive(Debug)]
struct GivenProvider {
    value: f64,
    error: f64,
}

impl QcdFormFactorProvider for GivenProvider {
    fn two_loop(
        &self,
        _contribution: Contribution,
        _subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        _inputs: &TwoLoopInputs,
    ) -> pp_hj::Result<Vec<pp_hj::Result<LaurentFormFactors>>> {
        let value = symbolica::domains::float::Complex::new(self.value, 0.0);
        Ok((0..points.len())
            .map(|_| {
                Ok(LaurentFormFactors {
                    leading_order: -2,
                    coefficients: vec![[[value; 4]; 3]; 3],
                    errors: vec![[[self.error; 4]; 3]; 3],
                })
            })
            .collect())
    }
}

fn given(value: f64, error: f64, terms: &[&str]) -> pp_hj::calculator::Evaluation {
    let c = Calculator::builder()
        .qcd_two_loop(Arc::new(GivenProvider { value, error }))
        .default_banks(false)
        .build()
        .unwrap();
    let p = c.invariants(vec![1.0e6], vec![-3.0e5]).unwrap();
    let terms: Vec<NamedTerm> = terms.iter().map(|t| NamedTerm::parse(t).unwrap()).collect();
    c.evaluate_subprocess_detailed(
        Subprocess::QgHq,
        &terms,
        &p,
        AlphaS::Reference,
        RenormalisationScale::Reference,
        HelicitySelection::Summed,
    )
    .unwrap()
}

/// The verifier's reproducer: finite two-loop values with infinite error estimates (no
/// estimate) are kept and miss the target; they are not an overflow, and the other terms
/// of the point keep their values.
#[test]
fn an_infinite_error_estimate_keeps_the_values() {
    symbolic(|| {
        for first in ["2Re(ytqcd top*)", "|top|^2"] {
            let r = given(1.0, f64::INFINITY, &[first, "top2"]);
            assert!(r.failures[0].is_none(), "{first}: {:?}", r.failures);
            assert!(r.values[0][0].is_finite() && r.values[1][0].is_finite(), "{first}: {:?}", r.values);
            assert!((r.values[1][0] / 2.8703e-4 - 1.0).abs() < 1e-4, "{first}: top2 = {}", r.values[1][0]);
            assert!(r.term_met[1][0], "top2 meets the target");
            if first.starts_with("2Re") {
                assert!(!r.errors[0][0].is_finite() && !r.term_met[0][0] && !r.met[0], "{first}: {:?}", r.errors);
            }
        }
    });
}

/// One term whose product leaves binary64 fails the point with that reason; the other
/// terms of the point keep their values.
#[test]
fn an_overflowing_term_does_not_take_the_others_with_it() {
    symbolic(|| {
        let r = given(1.0e300, 0.0, &["|ytqcd|^2", "top2"]);
        let failure = r.failures[0].as_deref().expect("the point fails");
        assert!(failure.contains("overflows binary64"), "{failure}");
        assert!(r.values[0][0].is_nan() && !r.term_met[0][0]);
        assert!((r.values[1][0] / 2.8703e-4 - 1.0).abs() < 1e-4 && r.term_met[1][0], "{:?}", r.values);
        assert!(!r.met[0]);
    });
}

/// A calculator whose two-loop source returns `value` with the error estimate `error` at
/// every point ([`GivenProvider`]).
fn given_calculator(value: f64, error: f64) -> Calculator {
    Calculator::builder()
        .qcd_two_loop(Arc::new(GivenProvider { value, error }))
        .default_banks(false)
        .build()
        .unwrap()
}

/// The plain evaluations return values that miss the precision target and record one
/// shortfall per call (a bounded number of them); a value without a significant digit
/// (relative error estimate 1 or more) raises `Error::Accuracy` naming the point. The
/// detailed evaluation returns both, flagged.
#[test]
fn plain_evaluations_report_misses_and_refuse_values_without_a_digit() {
    symbolic(|| {
        let term = "2Re(ytqcd top*)";
        let slight = given(1.0, 1e-3, &[term]);
        let rough = given(1.0, 1e3, &[term]);
        let target = slight.precision_target;
        assert!(slight.relative_errors[0][0] > target && slight.relative_errors[0][0] < 1.0, "{:?}", slight.relative_errors);
        assert!(!slight.term_met[0][0] && slight.failures[0].is_none());
        assert!(rough.relative_errors[0][0] >= 1.0 && rough.values[0][0].is_finite() && !rough.term_met[0][0], "{:?}", rough.relative_errors);

        let terms = [NamedTerm::parse(term).unwrap()];
        let plain = |c: &Calculator| {
            let p = c.invariants(vec![1.0e6], vec![-3.0e5]).unwrap();
            c.evaluate_subprocess(
                Subprocess::QgHq,
                &terms,
                &p,
                AlphaS::Reference,
                RenormalisationScale::Reference,
                HelicitySelection::Summed,
            )
        };
        let missed = |c: &Calculator| -> Vec<String> {
            c.warnings().into_iter().filter(|w| w.contains("missed the precision target")).collect()
        };

        // a slight miss: the value, and one warning naming the worst point
        let c = given_calculator(1.0, 1e-3);
        let values = plain(&c).unwrap();
        assert_eq!(values[0][0].to_bits(), slight.values[0][0].to_bits());
        let recorded = missed(&c);
        assert_eq!(recorded.len(), 1, "{recorded:?}");
        assert!(
            recorded[0].starts_with("1 of 1 point missed the precision target 1e-5")
                && recorded[0].contains("2Re(ytqcd top*) at point 0, sqrt(s) = 1000.000000 GeV, z = 0.304762"),
            "{}",
            recorded[0]
        );
        // returned instead of recorded
        let p = c.invariants(vec![1.0e6], vec![-3.0e5]).unwrap();
        let (again, shortfall) = c
            .evaluate_subprocess_with_shortfall(
                Subprocess::QgHq,
                &terms,
                &p,
                AlphaS::Reference,
                RenormalisationScale::Reference,
                HelicitySelection::Summed,
            )
            .unwrap();
        assert_eq!(again, values);
        let shortfall = shortfall.expect("the point missed the target");
        assert_eq!((shortfall.missed, shortfall.points, shortfall.point), (1, 1, 0));
        assert_eq!(shortfall.relative_error, slight.relative_errors[0][0]);
        assert_eq!(missed(&c).len(), 1);
        // the record is bounded
        for _ in 0..MAX_SHORTFALL_WARNINGS + 5 {
            plain(&c).unwrap();
        }
        let recorded = missed(&c);
        assert_eq!(recorded.len(), MAX_SHORTFALL_WARNINGS + 1);
        assert!(recorded.last().unwrap().contains("not recorded"), "{:?}", recorded.last());

        // no significant digit: an accuracy error naming the point and the estimate
        let error = plain(&given_calculator(1.0, 1e3)).unwrap_err();
        assert!(
            matches!(&error, Error::Accuracy(m) if m.contains("2Re(ytqcd top*) at point 0 (sqrt(s) = 1000.000000 GeV")
                && m.contains("no significant digit") && m.contains("relative error estimate")),
            "{error}"
        );
        // an infinite estimate (none could be formed) has no significant digit either
        assert!(matches!(plain(&given_calculator(1.0, f64::INFINITY)), Err(Error::Accuracy(_))));
        // a value that meets the target: no warning
        let exact = given_calculator(1.0, 0.0);
        plain(&exact).unwrap();
        assert!(missed(&exact).is_empty());
    });
}

/// Quick requests (no transport, no kernel, no electroweak amplitude, few points), which
/// hosts may run without a monitor.
#[test]
fn quick_requests_need_no_master_integrals() {
    use Contribution::*;
    assert!(is_quick(Subprocess::GgHg, [Heft, TopLoop, BottomLoop], true, 1));
    // g g > H g beyond eps^0 takes the one-loop masters from the two-loop source
    assert!(!is_quick(Subprocess::GgHg, [TopLoop], false, 1));
    // the quark channels have closed forms at every order
    assert!(is_quick(Subprocess::QgHq, [Heft, TopLoop], false, 64));
    assert!(!is_quick(Subprocess::QgHq, [TopLoop], false, 65));
    assert!(!is_quick(Subprocess::GgHg, [Heft, EwW], true, 1));
    assert!(!is_quick(Subprocess::QQbarHg, [TopTwoLoopQcd], true, 1));
}

/// The one-loop `g g > H g` form factors of the QCD evaluator keep a supplied `u`
/// (CLOSEOUT-FIX2, Astra's `bose.py`): they were evaluated at `(s, t, mH^2)`, i.e. at
/// `u = mH^2 - s - t`, which next to `u = 0` is not the supplied `u`. At `s = 1e6`,
/// `t = -984374.5`, `u = -0.50000000003` (individual roundings of a closed point) the two
/// orientations `t <-> u` differed in `F4` by 1.2e-14 against estimates of 4.5e-20; at
/// `u = -1e-12` the first failed with `u = 0`. Now both orientations agree within their
/// estimates, as the generic provider's, which also takes `(mH^2, t, u)`.
#[test]
fn one_loop_gluon_form_factors_keep_a_supplied_u() {
    symbolic(one_loop_gluon_form_factors_keep_a_supplied_u_body);
}

fn one_loop_gluon_form_factors_keep_a_supplied_u_body() {
    let calculator = calculator(QcdOutput::default());
    let mh2 = calculator.parameters().mh2();
    let s = 1.0e6;
    for u in [-0.50000000003, -0.000100000006, -1e-12] {
        let t = mh2 - s - u;
        let points = calculator.invariants_with_u(vec![s, s], vec![t, u], vec![u, t]).unwrap();
        for contribution in [Contribution::TopLoop, Contribution::BottomLoop] {
            let qcd = calculator.qcd_form_factors(contribution, Subprocess::GgHg, &points, 0, false).unwrap();
            assert!(qcd.failures.iter().all(Option::is_none), "{u} {contribution:?}: {:?}", qcd.failures);
            // F4 is Bose symmetric
            let (a, b) = (qcd.values[0][3], qcd.values[1][3]);
            let difference = (a.re - b.re).hypot(a.im - b.im);
            let allowed = qcd.errors[0][3] + qcd.errors[1][3];
            println!("u = {u:e}, {contribution:?}: F4 {a} vs {b}, difference {difference:.3e}, errors {allowed:.3e}");
            assert!(difference <= allowed, "u = {u:e}, {contribution:?}: {difference:e} > {allowed:e}");
            // the generic provider (which takes (mH^2, t, u) too) at a tight tolerance:
            // the QCD evaluator's bounds cover the difference
            let generic = calculator.form_factors(contribution, &points, Some(1e-15)).unwrap();
            assert!(generic.failures.iter().all(Option::is_none));
            for i in 0..2 {
                for j in 0..4 {
                    let (x, y) = (qcd.values[i][j], generic.values[i][j]);
                    let scale = x.re.hypot(x.im).max(y.re.hypot(y.im));
                    let difference = (x.re - y.re).hypot(x.im - y.im);
                    assert!(
                        difference <= qcd.errors[i][j] + 1e-14 * scale,
                        "u = {u:e}, {contribution:?}, point {i}, F{}: {x} vs {y} (bound {:e})",
                        j + 1,
                        qcd.errors[i][j]
                    );
                }
            }
        }
    }
}
