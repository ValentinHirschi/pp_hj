//! The `Calculator` facade against the old code's numbers: the four check_sa matrix
//! elements, the g g > H pieces, form factors, per-helicity sums, complex helicity
//! amplitudes, laziness of the electroweak engine, bank growth and error paths.
//!
//! The calculator evaluates at the masses of its parameters (here the old code's
//! parameter card, [`old_code::card`]). The old code evaluated the electroweak amplitudes
//! at its grid's mass ratio instead, which moves them by about `1e-7`; the old numbers
//! are reproduced to `1e-12` by the calculator's evaluator with the electroweak
//! contributions at those points ([`old_code::GridPointProvider`]).
//!
//! The tests pass with and without `SYMBOLICA_LICENSE`: without a licence only one
//! thread may use Symbolica, so every test body then runs on one shared thread
//! ([`symbolic`]) while libtest's threads wait for it.

use std::sync::mpsc;
use std::sync::{Arc, OnceLock};

use pp_hj::calculator::madgraph::check_point;
use pp_hj::calculator::{Calculator, GgHOptions, GgHPiece, NamedTerm, Points, licence_status};
use pp_hj::ggh::{EpsOrder, EwBosons, EwLoops, GgHHelicity};
use pp_hj::matrix_element::{AlphaS, HelicitySelection, MatrixElement};
use pp_hj::tensor::HelicityConfiguration;
use pp_hj::{Contribution, Error};

mod old_code;

const S: f64 = 1.0e6;
const T: f64 = -2.957_458_221_065_934_05e5;

/// The old code's check_sa numbers (its parameter card).
const TOP2: f64 = 1.1756452683972119e-3;
const EW2: f64 = 5.8687340870758073e-8;
const EW_HEFT: f64 = 2.1698252286841051e-5;
const HEFT2: f64 = 2.1754014903880943e-3;

/// Old-code form factors at check_sa: Re F1..F4, then Im F1..F4.
const FF_W: [f64; 8] = [
    1.4975814776786e-14,
    8.165537650467662e-15,
    -2.0295037707602994e-14,
    2.337502335716104e-14,
    -6.85770425950888e-14,
    -1.6960500322174485e-14,
    1.1779994961757748e-14,
    -7.28554176367769e-14,
];
const FF_Z: [f64; 8] = [
    1.107553335667165e-14,
    6.570171918902896e-15,
    -1.7432051915247007e-14,
    1.8130594574258646e-14,
    -5.4249905133056456e-14,
    -1.3455178068462075e-14,
    9.218301370850055e-15,
    -5.773206374516957e-14,
];
const FF_TOP: [f64; 8] = [
    6.930258529422464e-11,
    8.299256548667955e-12,
    2.7182273084235936e-12,
    6.534805368233681e-11,
    -2.272413226542911e-10,
    -7.694916211091591e-11,
    8.250173608946939e-11,
    -2.668725209909114e-10,
];

fn relative(value: f64, reference: f64) -> f64 {
    (value / reference - 1.0).abs()
}

type Job = Box<dyn FnOnce() + Send>;

/// Run a test body: directly with a Symbolica licence; without one on a single
/// long-lived thread, which then owns Symbolica's restricted state for all the tests of
/// this binary (libtest runs tests on threads of its own that exit after each test).
/// Panics are passed on to the calling test.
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

/// Largest relative change of an electroweak quantity at check_sa between the old code's
/// point (its grid's mass ratio) and the card's masses: the shift of the mass ratio is
/// `1.6e-7` relative; the amplitudes move by `8.6e-8` (W) and `1.3e-9` (Z).
const GRID_RATIO_SHIFT: f64 = 1e-6;

/// One calculator with the old code's parameter card per test binary (the electroweak
/// engine is built once).
fn old_card() -> &'static Calculator {
    static CALCULATOR: OnceLock<Calculator> = OnceLock::new();
    CALCULATOR.get_or_init(|| {
        Calculator::builder()
            .inputs(old_code::card())
            .precision_target(1e-12)
            .threads(4)
            .build()
            .unwrap()
    })
}

/// The calculator's evaluator with `EwW` and `EwZ` evaluated by its engine at the points
/// the old code evaluated ([`old_code::GridPointProvider`]).
fn at_old_points(calculator: &Calculator) -> MatrixElement {
    let engine = calculator.ew_provider().unwrap().engine().clone();
    let provider = Arc::new(old_code::GridPointProvider::new(
        engine,
        calculator.parameters(),
    ));
    calculator
        .matrix_element()
        .clone()
        .with_provider(Contribution::EwW, provider.clone())
        .with_provider(Contribution::EwZ, provider)
}

/// Named quantities through an evaluator: each the sum of its terms, at the first point.
fn named_values(evaluator: &MatrixElement, quantities: &[NamedTerm], points: &Points) -> Vec<f64> {
    let Points::Invariants(batch) = points else {
        panic!("invariants expected");
    };
    quantities
        .iter()
        .map(|quantity| {
            evaluator
                .evaluate(
                    quantity.terms(),
                    batch,
                    AlphaS::Reference,
                    HelicitySelection::Summed,
                )
                .unwrap()
                .iter()
                .map(|values| values[0])
                .sum()
        })
        .collect()
}

fn terms(names: &[&str]) -> Vec<NamedTerm> {
    names.iter().map(|n| NamedTerm::parse(n).unwrap()).collect()
}

#[test]
fn check_sa_matrix_elements_through_the_facade() {
    symbolic(|| {
        let calculator = old_card();
        let quantities = terms(&[
            "GGGHQCD^2==2",
            "GGGHEW^2==2",
            "GGGHEW^2==1 GGGHEFT^2==1",
            "GGGHEFT^2==2",
        ]);
        // Electroweak quantities move by the old code's shift of the mass ratio.
        let allowed = [1e-12, GRID_RATIO_SHIFT, GRID_RATIO_SHIFT, 1e-12];
        let points = calculator.invariants(vec![S], vec![T]).unwrap();
        let evaluation = calculator
            .evaluate_detailed(
                &quantities,
                &points,
                AlphaS::Reference,
                HelicitySelection::Summed,
            )
            .unwrap();
        let references = [TOP2, EW2, EW_HEFT, HEFT2];
        for (q, reference) in references.iter().enumerate() {
            let value = evaluation.values[q][0];
            println!(
                "{:<16} {value:.16e} (old {reference:.16e}), deviation {:.2e}, estimate {:.2e}",
                evaluation.names[q],
                relative(value, *reference),
                evaluation.relative_errors[q][0]
            );
            assert!(
                relative(value, *reference) < allowed[q],
                "{}",
                evaluation.names[q]
            );
            assert!(evaluation.relative_errors[q][0] <= 1e-12);
            assert!(evaluation.term_met[q][0]);
        }
        assert!(evaluation.all_met());
        assert_eq!(
            evaluation.names,
            ["|top|^2", "|EW|^2", "2Re(EW HEFT*)", "|HEFT|^2"]
        );
        // At the old code's electroweak points the old numbers are reproduced.
        let reproduced = named_values(&at_old_points(calculator), &quantities, &points);
        for (q, reference) in references.iter().enumerate() {
            println!(
                "{:<16} at the old code's point: deviation {:.2e}",
                evaluation.names[q],
                relative(reproduced[q], *reference)
            );
            assert!(
                relative(reproduced[q], *reference) < 1e-12,
                "{}",
                evaluation.names[q]
            );
        }
        // The values API gives the same numbers.
        let values = calculator
            .evaluate(
                &quantities,
                &points,
                AlphaS::Reference,
                HelicitySelection::Summed,
            )
            .unwrap();
        for q in 0..4 {
            assert!(relative(values[q][0], evaluation.values[q][0]) < 1e-14);
        }
        // MadGraph's check momenta (RAMBO, reproduced exactly) through the momentum path.
        let point = check_point(calculator.parameters().mh());
        let momenta = calculator.momenta(&point.momenta.concat()).unwrap();
        let from_momenta = calculator
            .evaluate(
                &quantities,
                &momenta,
                AlphaS::Reference,
                HelicitySelection::Summed,
            )
            .unwrap();
        for q in 0..4 {
            println!(
                "from momenta: {:<16} deviation {:.2e} from the old value, {:.2e} from the \
                 invariants",
                quantities[q].name(),
                relative(from_momenta[q][0], references[q]),
                relative(from_momenta[q][0], evaluation.values[q][0])
            );
            assert!(relative(from_momenta[q][0], references[q]) < allowed[q]);
            assert!(relative(from_momenta[q][0], evaluation.values[q][0]) < 1e-12);
        }
    });
}

#[test]
fn every_named_quantity_is_consistent() {
    symbolic(|| {
        let calculator = old_card();
        let points = calculator.invariants(vec![S], vec![T]).unwrap();
        let standard = NamedTerm::standard();
        let values = calculator
            .evaluate(
                &standard,
                &points,
                AlphaS::Reference,
                HelicitySelection::Summed,
            )
            .unwrap();
        let get = |name: &str| {
            let index = standard.iter().position(|q| q.name() == name).unwrap();
            values[index][0]
        };
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * a.abs().max(b.abs());
        assert!(close(
            get("|W|^2") + get("|Z|^2") + get("2Re(W Z*)"),
            get("|EW|^2")
        ));
        assert!(close(
            get("2Re(W HEFT*)") + get("2Re(Z HEFT*)"),
            get("2Re(EW HEFT*)")
        ));
        assert!(close(
            get("2Re(W top*)") + get("2Re(Z top*)"),
            get("2Re(EW top*)")
        ));
        assert!(close(
            get("|HEFT|^2") + get("|top|^2") + get("2Re(top HEFT*)"),
            get("|HEFT+top|^2")
        ));
        assert!(close(
            get("|top|^2") + get("|EW|^2") + get("2Re(EW top*)"),
            get("|top+EW|^2")
        ));
        let all = get("|HEFT|^2")
            + get("|top|^2")
            + get("|EW|^2")
            + get("2Re(top HEFT*)")
            + get("2Re(EW HEFT*)")
            + get("2Re(EW top*)");
        assert!(close(all, get("|HEFT+top+EW|^2")));
        // W-only and Z-only pieces of the old reference recomputation (core report): at
        // the card's masses within the old code's shift of the mass ratio, at its points
        // to 1e-12.
        let pieces = [
            ("|W|^2", 2.4205099393038633e-8),
            ("|Z|^2", 7.513705330459984e-9),
            ("2Re(W HEFT*)", 1.3928299283588819e-5),
            ("2Re(Z HEFT*)", 7.769953003252213e-6),
        ];
        let reproduced = named_values(
            &at_old_points(calculator),
            &terms(&pieces.map(|(name, _)| name)),
            &points,
        );
        for ((name, reference), at_old) in pieces.into_iter().zip(reproduced) {
            assert!(relative(get(name), reference) < GRID_RATIO_SHIFT, "{name}");
            assert!(relative(at_old, reference) < 1e-12, "{name}");
        }
        // A sum of names is evaluated as the sum.
        let sum = calculator
            .evaluate(
                &terms(&["|HEFT|^2 + |top|^2"]),
                &points,
                AlphaS::Reference,
                HelicitySelection::Summed,
            )
            .unwrap();
        assert!(close(sum[0][0], get("|HEFT|^2") + get("|top|^2")));
    });
}

#[test]
fn gg_to_h_pieces_through_the_facade() {
    symbolic(|| {
        let calculator = old_card();
        let options = GgHOptions::default();
        let cases = [
            (
                GgHPiece::HeftBorn,
                "GGHEFT^2==2 QCD^2==4",
                9.8921556514387915e-3,
            ),
            (
                GgHPiece::HeftVirtual,
                "GGHEFT^2==2 QCD^2==6",
                7.5442032032723176e-3,
            ),
            (
                GgHPiece::EwHeftBorn(EwBosons::Both),
                "GGHEFT^2==1 GGHEW^2==1 QCD^2==4",
                5.1508192663885107e-4,
            ),
            (
                GgHPiece::EwHeftVirtual(EwBosons::Both),
                "GGHEFT^2==1 GGHEW^2==1 QCD^2==6",
                3.6824078313995917e-4,
            ),
            (
                GgHPiece::EwHeftBorn(EwBosons::Z),
                "GGHEFT^2==1 GGHEW^2==1 QCD^2==4 ZZ^2==1",
                1.6048383476430626e-4,
            ),
            (
                GgHPiece::EwHeftVirtual(EwBosons::W),
                "GGHEFT^2==1 GGHEW^2==1 QCD^2==6 WW^2==1",
                2.5807066674117947e-4,
            ),
        ];
        for (piece, orders, reference) in cases {
            let value = calculator.ggh(piece, &options).unwrap();
            let from_orders = calculator.ggh_orders(orders, &options).unwrap();
            println!(
                "{orders:<42} {value:.16e} (old {reference:.16e}), deviation {:.2e}",
                relative(value, reference)
            );
            assert!(relative(value, reference) < 1e-12, "{orders}");
            assert!(relative(from_orders, value) < 1e-14, "{orders}");
        }
        // The old n_loops_EW and eps_order_HEFT switches.
        let two_only = GgHOptions {
            ew_loops: EwLoops::TwoLoop,
            ..options
        };
        let three_only = GgHOptions {
            ew_loops: EwLoops::ThreeLoop,
            ..options
        };
        let both = calculator
            .ggh(GgHPiece::EwHeftVirtual(EwBosons::Both), &options)
            .unwrap();
        let split = calculator
            .ggh(GgHPiece::EwHeftVirtual(EwBosons::Both), &two_only)
            .unwrap()
            + calculator
                .ggh(GgHPiece::EwHeftVirtual(EwBosons::Both), &three_only)
                .unwrap();
        assert!(relative(split, both) < 1e-14);
        let pole = GgHOptions {
            eps_order: EpsOrder::SinglePole,
            ..options
        };
        assert_eq!(calculator.ggh(GgHPiece::HeftVirtual, &pole).unwrap(), 0.0);
        // Another strong coupling: the born scales as aS^2.
        let other = GgHOptions {
            alpha_s: Some(0.236),
            ..options
        };
        let scaled = calculator.ggh(GgHPiece::HeftBorn, &other).unwrap();
        assert!(relative(scaled, 4.0 * 9.8921556514387915e-3) < 1e-12);
        // Outside the validity range of the old constants.
        let off_scale = GgHOptions {
            mu_r: Some(200.0),
            ..options
        };
        assert!(matches!(
            calculator.ggh(GgHPiece::EwHeftBorn(EwBosons::Both), &off_scale),
            Err(Error::Unsupported(_))
        ));
    });
}

#[test]
fn gg_to_h_heft_at_the_default_masses_and_detailed() {
    symbolic(|| {
        // The default MH = 125 is outside the electroweak constants' mass point, which the
        // HEFT pieces do not need: also through coupling orders (closeout review S1).
        let calculator = Calculator::builder().build().unwrap();
        let options = GgHOptions::default();
        for (piece, orders) in [
            (GgHPiece::HeftBorn, "GGHEFT^2==2 QCD^2==4"),
            (GgHPiece::HeftVirtual, "GGHEFT^2==2 QCD^2==6"),
        ] {
            let direct = calculator.ggh(piece, &options).unwrap();
            assert_eq!(calculator.ggh_orders(orders, &options).unwrap(), direct, "{orders}");
            // as for the old card, the orders give the direct piece
            let detailed = calculator.ggh_detailed(piece, &options, None).unwrap();
            assert_eq!(detailed.value, direct, "{orders}");
            assert!(detailed.met && detailed.relative_error > 0.0 && detailed.relative_error < 1e-13, "{detailed:?}");
            assert_eq!(calculator.ggh_orders_detailed(orders, &options, None).unwrap().value, direct);
            // Two gluon helicity configurations carry the value, half each; they add up.
            let parts: Vec<f64> = GgHHelicity::ALL
                .into_iter()
                .map(|h| calculator.ggh_detailed(piece, &options, Some(h)).unwrap().value)
                .collect();
            assert_eq!((parts[1], parts[2]), (0.0, 0.0), "{orders}");
            assert_eq!(parts[0], parts[3], "{orders}");
            assert_eq!(parts[0] + parts[3], direct, "{orders}");
            let plus = calculator.ggh_orders_detailed(orders, &options, Some(GgHHelicity::parse("++").unwrap())).unwrap();
            assert_eq!(plus.value, parts[3]);
            assert_eq!(plus.relative_error, detailed.relative_error);
        }
        assert_eq!(
            calculator.ggh(GgHPiece::HeftBorn, &options).unwrap(),
            9.863717450345926e-3
        );
        // The electroweak pieces still refuse the default masses, through either interface.
        for orders in ["GGHEFT^2==1 GGHEW^2==1 QCD^2==4", "GGHEFT^2==1 GGHEW^2==1 QCD^2==6"] {
            assert!(
                matches!(calculator.ggh_orders(orders, &options), Err(Error::Unsupported(m)) if m.contains("mH")),
                "{orders}"
            );
        }
        assert!(calculator.ggh_coefficients(&options).is_err());
        // The one-loop HEFT piece needs muR = mH, the tree does not.
        let off_scale = GgHOptions { mu_r: Some(200.0), ..options };
        assert!(calculator.ggh_orders("GGHEFT^2==2 QCD^2==4", &off_scale).is_ok());
        assert!(calculator.ggh_orders("GGHEFT^2==2 QCD^2==6", &off_scale).is_err());
        // A target below the rounding of the closed forms is missed, with the same value.
        let strict = Calculator::builder().precision_target(1e-30).build().unwrap();
        let missed = strict.ggh_detailed(GgHPiece::HeftVirtual, &options, None).unwrap();
        assert!(!missed.met && missed.precision_target == 1e-30);
        assert_eq!(missed.value, calculator.ggh(GgHPiece::HeftVirtual, &options).unwrap());
        // At the electroweak mass point every piece has a bound; a zero is exact.
        let old = old_card();
        for piece in [GgHPiece::EwHeftBorn(EwBosons::Both), GgHPiece::EwHeftVirtual(EwBosons::W)] {
            let detailed = old.ggh_detailed(piece, &options, None).unwrap();
            assert_eq!(detailed.value, old.ggh(piece, &options).unwrap());
            assert!(detailed.met && detailed.error > 0.0 && detailed.relative_error < 1e-13, "{detailed:?}");
        }
        let three_only = GgHOptions { ew_loops: EwLoops::ThreeLoop, ..options };
        let zero = old.ggh_detailed(GgHPiece::EwHeftBorn(EwBosons::Both), &three_only, None).unwrap();
        assert_eq!((zero.value, zero.error, zero.met), (0.0, 0.0, true));
    });
}

#[test]
fn form_factors_reproduce_the_old_scripts() {
    symbolic(|| {
        let calculator = old_card();
        let points = calculator.invariants(vec![S], vec![T]).unwrap();
        let worst_of = |values: &[symbolica::domains::float::Complex<f64>; 4],
                        reference: &[f64; 8]| {
            let scale = reference.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            (0..4)
                .flat_map(|i| {
                    [
                        (values[i].re - reference[i]).abs(),
                        (values[i].im - reference[i + 4]).abs(),
                    ]
                })
                .fold(0.0_f64, f64::max)
                / scale
        };
        let engine = calculator.ew_provider().unwrap().engine().clone();
        let parameters = calculator.parameters();
        for (contribution, reference) in [
            (Contribution::EwW, FF_W),
            (Contribution::EwZ, FF_Z),
            (Contribution::TopLoop, FF_TOP),
        ] {
            // At the card's masses.
            let evaluation = calculator
                .form_factors(contribution, &points, Some(1e-13))
                .unwrap();
            assert!(evaluation.failures[0].is_none());
            let worst = worst_of(&evaluation.values[0], &reference);
            println!(
                "{contribution:?}: largest deviation {worst:.2e} of the largest form factor, \
                 estimate {:.2e}",
                evaluation.relative_errors[0]
            );
            assert!(evaluation.relative_errors[0] <= 1e-13);
            if contribution == Contribution::TopLoop {
                assert!(worst < 1e-12, "{contribution:?}");
                continue;
            }
            assert!(worst < GRID_RATIO_SHIFT, "{contribution:?}");
            // At the old code's point: its numbers.
            let mv = if contribution == Contribution::EwW {
                parameters.mw()
            } else {
                parameters.mz()
            };
            let point = old_code::grid_point_f64(S, T, parameters.mh2(), mv * mv);
            let estimate = engine
                .evaluate(&[point], &[1e-13])
                .unwrap()
                .pop()
                .unwrap()
                .unwrap();
            let at_old = worst_of(&estimate.form_factors.values, &reference);
            println!("{contribution:?} at the old code's point: largest deviation {at_old:.2e}");
            assert!(at_old < 1e-12, "{contribution:?}");
            assert!(estimate.relative_error() <= 1e-13);
        }
        // HEFT: the closed form F1 = -4/t, F2 = 4/s, F3 = -4/s; its estimate is the bound
        // on its binary64 rounding (and that of the u completed from s and t).
        let heft = calculator
            .form_factors(Contribution::Heft, &points, None)
            .unwrap();
        assert!(heft.relative_errors[0] > 0.0 && heft.relative_errors[0] < 4e-15, "{}", heft.relative_errors[0]);
        assert!(relative(heft.values[0][0].re, -4.0 / T) < 1e-15);
        assert!(relative(heft.values[0][1].re, 4.0 / S) < 1e-15);
        assert!(relative(heft.values[0][2].re, -4.0 / S) < 1e-15);
    });
}

#[test]
fn helicity_configurations_add_up_to_the_sum() {
    symbolic(|| {
        let calculator = old_card();
        let point = check_point(calculator.parameters().mh());
        let points = calculator.momenta(&point.momenta.concat()).unwrap();
        let quantities = terms(&["heft2", "top2", "top_heft", "ew2", "ew_heft", "heft_top2"]);
        let summed = calculator
            .evaluate(
                &quantities,
                &points,
                AlphaS::Reference,
                HelicitySelection::Summed,
            )
            .unwrap();
        let mut sums = vec![0.0; quantities.len()];
        let mut per_configuration = Vec::new();
        for configuration in HelicityConfiguration::ALL {
            let values = calculator
                .evaluate(
                    &quantities,
                    &points,
                    AlphaS::Reference,
                    HelicitySelection::Configuration(configuration),
                )
                .unwrap();
            for (sum, value) in sums.iter_mut().zip(&values) {
                *sum += value[0];
            }
            per_configuration.push(values);
        }
        for (q, quantity) in quantities.iter().enumerate() {
            let deviation = (sums[q] - summed[q][0]).abs() / summed[q][0].abs();
            println!(
                "{:<16} sum over configurations: deviation {deviation:.2e}",
                quantity.name()
            );
            assert!(deviation < 1e-12, "{}", quantity.name());
        }
        // Parity-conjugate configurations give equal values.
        for configuration in HelicityConfiguration::ALL {
            let a = &per_configuration[configuration.index()];
            let b = &per_configuration[configuration.parity_conjugate().index()];
            for q in 0..quantities.len() {
                assert!((a[q][0] - b[q][0]).abs() <= 1e-12 * summed[q][0].abs());
            }
        }
        // Complex amplitudes of HEFT + top: (24/256) |A_h|^2 is the per-helicity |HEFT+top|^2.
        let amplitudes = calculator
            .helicity_amplitudes(
                &[Contribution::Heft, Contribution::TopLoop],
                &points,
                AlphaS::Reference,
            )
            .unwrap();
        let heft_top = 5;
        for configuration in HelicityConfiguration::ALL {
            let a = amplitudes[0][configuration.index()];
            let value = 24.0 / 256.0 * (a.re * a.re + a.im * a.im);
            let expected = per_configuration[configuration.index()][heft_top][0];
            assert!(
                (value - expected).abs() <= 1e-12 * summed[heft_top][0],
                "{configuration}: {value} vs {expected}"
            );
        }
    });
}

#[test]
fn heft_and_top_do_not_build_the_electroweak_engine() {
    symbolic(|| {
        let calculator = Calculator::builder().threads(2).build().unwrap();
        assert!(!calculator.ew_ready() && !calculator.bank_ready());
        let n = 200;
        let s: Vec<f64> = (0..n).map(|i| 2.0e5 + 1.0e4 * i as f64).collect();
        let t: Vec<f64> = s.iter().map(|s| -0.3 * s).collect();
        let points = calculator.invariants(s, t).unwrap();
        let evaluation = calculator
            .evaluate_detailed(
                &terms(&["heft2", "top2", "top_heft"]),
                &points,
                AlphaS::Constant(0.12),
                HelicitySelection::Summed,
            )
            .unwrap();
        assert!(evaluation.all_met());
        assert_eq!(evaluation.values[0].len(), n);
        calculator
            .form_factors(Contribution::TopLoop, &points, None)
            .unwrap();
        calculator
            .helicity_amplitudes(
                &[Contribution::Heft],
                &calculator
                    .momenta(&check_point(calculator.parameters().mh()).momenta.concat())
                    .unwrap(),
                AlphaS::Reference,
            )
            .unwrap();
        assert!(!calculator.ew_ready(), "HEFT and top built the EW engine");
        assert!(!calculator.bank_ready(), "HEFT and top loaded the bank");
        // The first electroweak quantity builds it.
        let one = calculator.invariants(vec![S], vec![T]).unwrap();
        calculator
            .evaluate(
                &terms(&["ew_heft"]),
                &one,
                AlphaS::Reference,
                HelicitySelection::Summed,
            )
            .unwrap();
        assert!(calculator.ew_ready() && calculator.bank_ready());
        // The default banks: at least the two shipped files.
        let sources = calculator.bank_sources().unwrap();
        assert!(sources.len() >= 2);
        let stats = calculator.bank_statistics().unwrap();
        assert!(stats.iter().all(|s| s.records >= 1177));
    });
}

#[test]
fn threads_give_identical_numbers() {
    symbolic(|| {
        let serial = Calculator::builder().build().unwrap();
        let parallel = Calculator::builder()
            .parameters(serial.parameters().clone())
            .threads(4)
            .build()
            .unwrap();
        let n = 1000;
        let s: Vec<f64> = (0..n).map(|i| 1.6e4 + 37.0 * i as f64 * i as f64).collect();
        let t: Vec<f64> = s
            .iter()
            .enumerate()
            .map(|(i, s)| -(s - 125.09_f64.powi(2)) * (0.01 + 0.98 * (i as f64 / n as f64)))
            .collect();
        let quantities = terms(&["heft2", "top2", "top_heft"]);
        let a = serial
            .evaluate(
                &quantities,
                &serial.invariants(s.clone(), t.clone()).unwrap(),
                AlphaS::Reference,
                HelicitySelection::Summed,
            )
            .unwrap();
        let b = parallel
            .evaluate(
                &quantities,
                &parallel.invariants(s, t).unwrap(),
                AlphaS::Reference,
                HelicitySelection::Summed,
            )
            .unwrap();
        assert_eq!(a, b);
        assert_eq!(parallel.threads(), 4);
        let status = licence_status();
        assert_eq!(status.licensed, parallel.licensed());
        assert_eq!(parallel.ew_threads(), if status.licensed { 4 } else { 1 });
    });
}

#[test]
fn grown_records_are_saved_and_served() {
    symbolic(|| {
        let directory = std::env::temp_dir().join(format!("pp_hj_api_grow_{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        // grow_bank is grow_grid under its earlier name; the grown layer is a scratch
        // directory (not the grid's own, which the tests leave untouched)
        let grower = Calculator::builder()
            .grow_bank(true)
            .grown_dir(directory.join("grown"))
            .precision_target(1e-6)
            .build()
            .unwrap();
        let (s, t) = (3.3e5, -1.1e5);
        let points = grower.invariants(vec![s], vec![t]).unwrap();
        let first = grower
            .evaluate(
                &terms(&["ew2"]),
                &points,
                AlphaS::Reference,
                HelicitySelection::Summed,
            )
            .unwrap();
        let grown = grower.grown_records().unwrap();
        println!("grown records (planar, non-planar): {grown:?}");
        assert!(grown[0] + grown[1] > 0);
        // written into the grown layer when the evaluation returned
        let layer: usize = ["planar", "nonplanar"]
            .iter()
            .map(|family| directory.join(format!("grown/grown_{family}.pphj")))
            .filter(|path| path.exists())
            .map(|path| pp_hj::calculator::verify_bank(&path, true).unwrap().live_records)
            .sum();
        assert_eq!(layer, grown[0] + grown[1]);
        assert_eq!(grower.save_grid().unwrap().electroweak.len(), 0, "nothing new to write");
        let saved = grower.save_grown(&directory, "job0").unwrap();
        assert_eq!(
            saved.iter().map(|(f, _)| f.records).sum::<usize>(),
            grown[0] + grown[1]
        );
        for (file, _) in &saved {
            pp_hj::calculator::verify_bank(&file.path, true).unwrap();
        }
        let appended = grower.append_grown(&directory, "shared").unwrap();
        assert_eq!(
            appended.iter().map(|(_, r)| r.appended).sum::<usize>(),
            grown[0] + grown[1]
        );
        // A second calculator on the saved records only serves the same point from them.
        let reader = Calculator::builder()
            .default_banks(false)
            .bank(directory.join("job0_planar.pphj"))
            .bank(directory.join("job0_nonplanar.pphj"))
            .precision_target(1e-6)
            .build()
            .unwrap();
        let again = reader
            .evaluate(
                &terms(&["ew2"]),
                &reader.invariants(vec![s], vec![t]).unwrap(),
                AlphaS::Reference,
                HelicitySelection::Summed,
            )
            .unwrap();
        assert!(relative(again[0][0], first[0][0]) < 1e-5);
        // Merging the job file with the shared file gives one file per family.
        let merged = pp_hj::calculator::merge_banks(
            &[
                directory.join("job0_planar.pphj"),
                directory.join("shared_planar.pphj"),
            ],
            &directory,
            "merged",
        )
        .unwrap();
        assert_eq!(merged.len(), 1);
        std::fs::remove_dir_all(&directory).unwrap();
    });
}

#[test]
fn errors_name_what_is_wrong() {
    symbolic(|| {
        let calculator = Calculator::new().unwrap();
        // Term texts.
        for text in ["|charm|^2", "GGGHFOO^2==2", "QCD^2==4", ""] {
            assert!(matches!(
                NamedTerm::parse(text),
                Err(Error::InvalidInput(_))
            ));
        }
        let heft = terms(&["heft2"]);
        // No quantity.
        let one = calculator.invariants(vec![S], vec![T]).unwrap();
        assert!(matches!(
            calculator.evaluate(&[], &one, AlphaS::Reference, HelicitySelection::Summed),
            Err(Error::InvalidInput(_))
        ));
        // Lengths.
        assert!(calculator.invariants(vec![S, S], vec![T]).is_err());
        assert!(calculator.momenta(&[1.0; 15]).is_err());
        // An unphysical point (t > 0) is named.
        let bad = calculator.invariants(vec![S, S], vec![T, 1.0e3]).unwrap();
        let error = calculator
            .evaluate(&heft, &bad, AlphaS::Reference, HelicitySelection::Summed)
            .unwrap_err();
        assert!(matches!(error, Error::Kinematics(_)));
        assert!(error.to_string().contains("point 1"), "{error}");
        // Wrong number of per-point couplings, and a non-positive coupling.
        assert!(matches!(
            calculator.evaluate(
                &heft,
                &one,
                AlphaS::PerPoint(&[0.1, 0.1]),
                HelicitySelection::Summed
            ),
            Err(Error::InvalidInput(_))
        ));
        assert!(matches!(
            calculator.evaluate(
                &heft,
                &one,
                AlphaS::Constant(-1.0),
                HelicitySelection::Summed
            ),
            Err(Error::InvalidInput(_))
        ));
        // Momenta that violate momentum conservation are named.
        let mut rows = check_point(125.09).momenta.concat();
        rows[8] += 1.0;
        let error = calculator
            .evaluate(
                &heft,
                &calculator.momenta(&rows).unwrap(),
                AlphaS::Reference,
                HelicitySelection::Summed,
            )
            .unwrap_err();
        assert!(matches!(error, Error::Kinematics(_)), "{error}");
        // Complex amplitudes need momenta.
        assert!(matches!(
            calculator.helicity_amplitudes(&[Contribution::Heft], &one, AlphaS::Reference),
            Err(Error::InvalidInput(_))
        ));
        // Builder checks.
        assert!(Calculator::builder().threads(0).build().is_err());
        assert!(
            Calculator::builder()
                .precision_target(-1.0)
                .build()
                .is_err()
        );
        assert!(Calculator::builder().alpha_s(f64::NAN).is_err());
        assert!(
            Calculator::builder()
                .momentum_tolerance(0.0)
                .build()
                .is_err()
        );
        // No bank at all: the electroweak quantities fail clearly, HEFT still works.
        let no_bank = Calculator::builder().default_banks(false).build().unwrap();
        assert!(matches!(
            no_bank.evaluate(
                &terms(&["ew2"]),
                &one,
                AlphaS::Reference,
                HelicitySelection::Summed
            ),
            Err(Error::InvalidInput(_))
        ));
        no_bank
            .evaluate(&heft, &one, AlphaS::Reference, HelicitySelection::Summed)
            .unwrap();
        // A missing bank file.
        let missing = Calculator::builder()
            .bank("/nonexistent/pp_hj/bank.pphj")
            .build()
            .unwrap();
        assert!(missing.bank().is_err());
        assert!(matches!(one, Points::Invariants(_)));
    });
}

/// The binary64 values of `form_factors` and their Bose image, compared exactly: the
/// reported errors must cover the difference (CLOSEOUT-FIX2, Astra's `ewbose.py`). At
/// `(s, t, u) = (640000, -280000, -344375)` the two orientations are exact binary64
/// points of one closed phase-space point, the estimates of the projection are about
/// `1e-22`, and the binary64 values agree with their Bose image only to about `5e-17`:
/// before the fix the reported errors left out the rounding to binary64 and the
/// difference was 5.4e5 (W) and 1.2e4 (Z) times their sum.
#[test]
fn public_electroweak_form_factors_include_their_binary64_rounding() {
    use pp_hj::symbolica::domains::rational::Rational;
    symbolic(|| {
        let calculator = Calculator::builder().threads(4).build().unwrap();
        let (s, t, u) = (640000.0, -280000.0, -344375.0);
        assert_eq!(s + t + u, calculator.parameters().mh2());
        let points = calculator
            .invariants_with_u(vec![s, s], vec![t, u], vec![u, t])
            .unwrap();
        let exact = |x: f64| Rational::try_from(x).unwrap();
        let (rs, rt, ru) = (exact(s), exact(t), exact(u));
        // the helicity coefficients (s/u) F1, ..., at (s, t, u), exactly
        let classes = |f: [Rational; 4]| -> [Rational; 4] {
            let x = &(&f[0] * &rs) / &ru;
            let y = &(&f[1] * &ru) / &rt;
            let z = &(&f[2] * &rt) / &ru;
            let outgoing = &(&(&x - &y) + &z) + &(&Rational::from(2) * &f[3]);
            [x, outgoing, y, z]
        };
        for contribution in [Contribution::EwW, Contribution::EwZ] {
            let evaluation = calculator.form_factors(contribution, &points, Some(1e-10)).unwrap();
            assert!(evaluation.failures.iter().all(Option::is_none));
            let (a, b) = (&evaluation.values[0], &evaluation.values[1]);
            let (ea, eb) = (evaluation.relative_errors[0], evaluation.relative_errors[1]);
            let (mut difference, mut norm_a, mut norm_b) = (Rational::zero(), Rational::zero(), Rational::zero());
            type Part = fn(&symbolica::domains::float::Complex<f64>) -> f64;
            let parts: [Part; 2] = [|z| z.re, |z| z.im];
            for part in parts {
                let fa: [Rational; 4] = std::array::from_fn(|i| exact(part(&a[i])));
                let fb: [Rational; 4] = std::array::from_fn(|i| exact(part(&b[i])));
                // Bose image of the exchanged orientation: C1 -> (u/t) C1, C2 <-> -C3, C4
                let image = [&(&fb[0] * &ru) / &rt, -fb[2].clone(), -fb[1].clone(), fb[3].clone()];
                let (ha, hb) = (classes(fa), classes(image));
                for (x, y) in ha.iter().zip(&hb) {
                    let d = x - y;
                    difference = &difference + &(&d * &d);
                    norm_a = &norm_a + &(x * x);
                    norm_b = &norm_b + &(y * y);
                }
            }
            let delta = (&difference / &norm_a).to_f64().sqrt();
            let combined = ea + eb * (&norm_b / &norm_a).to_f64().sqrt();
            println!(
                "{contribution:?}: Bose difference {delta:.3e}, reported errors {ea:.3e} + {eb:.3e}, \
                 ratio {:.3}",
                delta / combined
            );
            // the rounding to binary64 is part of the estimate (it was about 1e-22)
            assert!(ea > 1e-17 && eb > 1e-17, "{ea:e} {eb:e}");
            assert!(delta <= combined, "{contribution:?}: {delta:e} > {combined:e}");
        }
        // A tolerance below binary64 precision cannot be met by binary64 values, and the
        // engine says so; an ordinary one is met.
        let provider = calculator.ew_provider().unwrap();
        let Points::Invariants(batch) = &points else { unreachable!() };
        let one = batch.select(&[0]);
        let tight = provider.evaluate(Contribution::EwW, &one, &[1e-17]).unwrap().remove(0).unwrap();
        assert!(!tight.met);
        assert!(tight.conversion > 1e-17 && tight.relative_error() >= tight.conversion);
        assert!(tight.escalations.iter().any(|e| e.contains("cannot meet")), "{:?}", tight.escalations);
        let loose = provider.evaluate(Contribution::EwW, &one, &[1e-10]).unwrap().remove(0).unwrap();
        assert!(loose.met && loose.conversion < 1e-15);
        assert_eq!(loose.relative_error(), loose.projection.relative_error + loose.conversion);
    });
}

/// `heft2` from the two invariants `s`, `t` next to the collinear limit (CLOSEOUT-FIX2,
/// Astra's `collinear.py`): at `s = 1e6`, `t = -984351.4919` GeV^2 (MH = 125.09) the old
/// completion `u = MH^2 - s - t` in binary64 rounded `MH^2 - s` to the units of `s` and
/// lost about `2e-11` of `u ~ -1`: the value missed the closed form by 8,529 reported
/// errors while marked met at the target `1e-13`. `u` is now completed exactly from the
/// exact `MH^2` and the binary64 `s`, `t`, and its remaining rounding is propagated.
#[test]
fn two_invariant_input_completes_u_without_cancellation() {
    use pp_hj::symbolica::domains::float::{Float, RealLike, SingleFloat};
    use pp_hj::symbolica::domains::rational::Rational;
    symbolic(|| {
        let calculator = Calculator::builder()
            .inputs(pp_hj::params::SmInputs::electroweak_reference())
            .precision_target(1e-13)
            .build()
            .unwrap();
        let parameters = calculator.parameters().clone();
        let s = 1.0e6;
        let t = -984351.4919;
        let points = calculator.invariants(vec![s], vec![t]).unwrap();
        let Points::Invariants(batch) = &points else { unreachable!() };
        // u is the binary64 number nearest to MH^2 - s - t (MH^2 = 125.09^2 exactly)
        let mh2 = &parameters.inputs().mh * &parameters.inputs().mh;
        let exact_u = &(&mh2 - &Rational::try_from(s).unwrap()) - &Rational::try_from(t).unwrap();
        let below = Rational::try_from(batch.u[0]).unwrap();
        let ulp = Rational::try_from(f64::EPSILON * batch.u[0].abs()).unwrap();
        assert!((&exact_u - &below).abs() <= ulp, "u = {} vs {}", batch.u[0], exact_u.to_f64());
        let heft2 = [NamedTerm::parse("heft2").unwrap()];
        let detailed = calculator
            .evaluate_detailed(&heft2, &points, AlphaS::Reference, HelicitySelection::Summed)
            .unwrap();
        let (value, error) = (detailed.values[0][0], detailed.errors[0][0]);
        // the closed form at 200 bits from the exact point
        let bits = 200;
        let high = parameters.values_at(&Float::with_val(bits, 0)).unwrap();
        let float = |x: &Rational| Float::with_val(bits, 0).from_rational(x);
        let k = pp_hj::kinematics::Mandelstam {
            s: float(&Rational::try_from(s).unwrap()),
            t: float(&Rational::try_from(t).unwrap()),
            u: float(&exact_u),
            mh2: float(&mh2),
        };
        let alpha_s = float(&parameters.inputs().alpha_s);
        let reference = pp_hj::heft::squared_closed_form(&k, &alpha_s, &high.vev).to_f64();
        println!(
            "heft2 at u = {}: {value} (error {error:.3e}, met {}), closed form {reference}, \
             {:.3} errors",
            batch.u[0],
            detailed.met[0],
            (value - reference).abs() / error
        );
        assert!((value - reference).abs() <= error, "{value} vs {reference} (error {error:e})");
        assert!(detailed.met[0]);
        // the same with the completed u given explicitly: the same point and value
        let explicit = calculator.invariants_with_u(vec![s], vec![t], vec![batch.u[0]]).unwrap();
        let again = calculator
            .evaluate_detailed(&heft2, &explicit, AlphaS::Reference, HelicitySelection::Summed)
            .unwrap();
        assert_eq!(again.values[0][0], value);
        // the rounding of the completed u is part of the estimate
        let plain = calculator
            .invariants_with_u(vec![s], vec![t], vec![batch.u[0] * (1.0 + f64::EPSILON)])
            .unwrap();
        let shifted = calculator
            .evaluate_detailed(&heft2, &plain, AlphaS::Reference, HelicitySelection::Summed)
            .unwrap();
        assert!(error > shifted.errors[0][0], "{error:e} vs {:e}", shifted.errors[0][0]);
    });
}

/// `form_factors` evaluates HEFT and the top loop at the closed point `(mh2, t, u)`, as
/// every other route does: a redundant `s` within the closure tolerance changes nothing,
/// and one outside it is refused (close-out confirmation, Astra's `offclosure.py`). Before
/// the fix the HEFT closed form took the given `s`: at `s = 250000.01` with `t = -90000`,
/// `u = -144375` (the closed `s` is exactly 250000) its values were off by 3.6e-8, which
/// is 5.65e7 times the reported error, and `s = 250001` was accepted.
#[test]
fn form_factors_are_evaluated_at_the_closed_point() {
    symbolic(|| {
        let calculator = Calculator::builder().build().unwrap();
        let (s, t, u) = (250000.0, -90000.0, -144375.0);
        assert_eq!(s + t + u, calculator.parameters().mh2());
        let at = |s: f64, contribution: Contribution| {
            let points = calculator.invariants_with_u(vec![s], vec![t], vec![u]).unwrap();
            calculator.form_factors(contribution, &points, Some(1e-13))
        };
        for contribution in [Contribution::Heft, Contribution::TopLoop] {
            let closed = at(s, contribution).unwrap();
            assert!(closed.failures[0].is_none(), "{contribution:?}");
            assert!(closed.relative_errors[0] > 0.0 && closed.relative_errors[0] <= 1e-13, "{contribution:?}");
            // inside the closure tolerance 1e-6 s = 0.25: the same values, bit for bit
            for raw in [s + 0.01, s + 0.24, s - 0.24] {
                let open = at(raw, contribution).unwrap();
                assert!(open.failures[0].is_none(), "{contribution:?} at s = {raw}");
                for (a, b) in open.values[0].iter().zip(&closed.values[0]) {
                    assert_eq!((a.re, a.im), (b.re, b.im), "{contribution:?} at s = {raw}");
                }
                // (the exactly closed input also carries the rounding of a completed u)
                assert!(
                    open.relative_errors[0] > 0.0 && open.relative_errors[0] <= closed.relative_errors[0],
                    "{contribution:?} at s = {raw}: {:e} vs {:e}",
                    open.relative_errors[0],
                    closed.relative_errors[0]
                );
            }
            // outside it: refused, with the point named
            for raw in [s + 1.0, s - 1.0] {
                let error = at(raw, contribution).unwrap_err().to_string();
                assert!(error.contains("point 0") && error.contains("s + t + u"), "{contribution:?} at s = {raw}: {error}");
            }
        }
        // the closed form at the closed point: F1 = -4/t, F2 = -F3 = 4/s
        let heft = at(s + 0.01, Contribution::Heft).unwrap();
        assert_eq!(heft.values[0][0].re, -4.0 / t);
        assert_eq!(heft.values[0][1].re, 4.0 / s);
        assert_eq!(heft.values[0][2].re, -4.0 / s);
        assert_eq!(heft.values[0][3].re, -4.0 * ((1.0 / s + 1.0 / t) + 1.0 / u));
    });
}
