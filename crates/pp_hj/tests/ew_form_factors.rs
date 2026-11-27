//! Two-loop electroweak form factors against the old Mathematica chain and RustFlow's
//! own validated destination.
//!
//! The quick tests run by default. The tests that transport all seven vectors of masters
//! are `#[ignore]`d; run them with a Symbolica licence in the environment:
//!
//! ```text
//! cargo test --release -p pp_hj -j 16 --test ew_form_factors -- --ignored --test-threads 1 --nocapture
//! ```
//!
//! `PP_HJ_EW_THREADS` (default 14) sets the worker threads of those tests.

use std::sync::Arc;

use pp_hj::Error;
use pp_hj::ew::germ::physical_root_sheets;
use pp_hj::ew::seeds::{MemoryBoundarySource, load_seeds, parse_rational};
use pp_hj::ew::transport::{
    EwEvaluator, EwOptions, EwPoint, EwResult, KinematicsPolicy, MassRatio, crossings,
};
use pp_hj::ew::{BoundarySource, Family};
use pp_hj::types::Invariants;
use symbolica::domains::float::{Float, RealLike};
use symbolica::domains::rational::Rational;

const MH: f64 = 125.09;
/// W mass of the legacy parameter card (aEWM1 = 132.2319, Gf = 1.16639e-5, MZ = 91.1876).
const MW: f64 = 80.38499404477372;
const MZ: f64 = 91.1876;

/// One old-code result: `s`, `t` in GeV^2, then four real and four imaginary parts for
/// the W and for the Z, as printed by the original `expew.wls`.
struct OldCode {
    s: f64,
    t: f64,
    w: [&'static str; 8],
    z: [&'static str; 8],
}

/// The "check_sa" point of the user's description of the old workflow. W numbers from
/// that description and reproduced with the old code on this host; Z numbers produced
/// with the old code on this host.
const CHECK_SA: OldCode = OldCode {
    s: 1.0e6,
    t: -2.957_458_221_065_934e5,
    w: [
        "1.4975814776786e-14",
        "8.165537650467662e-15",
        "-2.0295037707602994e-14",
        "2.337502335716104e-14",
        "-6.85770425950888e-14",
        "-1.6960500322174485e-14",
        "1.1779994961757748e-14",
        "-7.28554176367769e-14",
    ],
    z: [
        "1.107553335667165e-14",
        "6.570171918902896e-15",
        "-1.7432051915247007e-14",
        "1.8130594574258646e-14",
        "-5.4249905133056456e-14",
        "-1.3455178068462075e-14",
        "9.218301370850055e-15",
        "-5.773206374516957e-14",
    ],
};

fn threads() -> usize {
    std::env::var("PP_HJ_EW_THREADS")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(14)
}

fn parallel_options() -> EwOptions {
    EwOptions {
        threads: threads(),
        ..EwOptions::default()
    }
}

/// `|value / reference - 1|`, evaluated in multi-precision arithmetic.
fn deviation(value: &Float, reference: &str) -> f64 {
    let reference = Float::parse(reference, Some(256)).unwrap();
    ((value.clone() - &reference) / &reference).to_f64().abs()
}

/// Largest relative deviation of the eight components from the reference.
fn worst_deviation(result: &EwResult, reference: &[&str; 8]) -> f64 {
    let mut worst: f64 = 0.0;
    for index in 0..4 {
        let value = &result.form_factors.values[index];
        worst = worst
            .max(deviation(&value.re, reference[index]))
            .max(deviation(&value.im, reference[index + 4]));
    }
    worst
}

fn assert_matches_old_code(
    evaluator: &EwEvaluator,
    points: &[&OldCode],
    tolerance: f64,
) -> Vec<[EwResult; 2]> {
    let invariants: Vec<_> = points
        .iter()
        .map(|point| Invariants {
            s: point.s,
            t: point.t,
            mh2: MH * MH,
        })
        .collect();
    let results = evaluator.evaluate_bosons(&invariants, MW * MW, MZ * MZ);
    let mut failures = Vec::new();
    for (point, pair) in points.iter().zip(&results) {
        for (boson, result, reference) in [("W", &pair[0], &point.w), ("Z", &pair[1], &point.z)] {
            let result = result
                .as_ref()
                .unwrap_or_else(|e| panic!("s={} t={} {boson}: {e}", point.s, point.t));
            let worst = worst_deviation(result, reference);
            let estimate = result
                .relative_errors()
                .iter()
                .fold(0.0f64, |a, &b| a.max(b));
            let steps: Vec<_> = result.transports.iter().map(|t| t.steps).collect();
            eprintln!(
                "s={:e} t={:e} {boson}: max |value/old - 1| = {worst:.2e}; estimated relative error {estimate:.1e}; steps {steps:?}",
                point.s, point.t
            );
            if !(worst <= tolerance) {
                failures.push(format!("s={} t={} {boson}: {worst:.2e}", point.s, point.t));
            }
        }
    }
    assert!(failures.is_empty(), "beyond {tolerance:e}: {failures:?}");
    results
        .into_iter()
        .map(|pair| pair.map(|result| result.expect("checked above")))
        .collect()
}

#[test]
fn seeds_round_trip_through_rustflow_boundaries() {
    let evaluator = EwEvaluator::with_seeds(EwOptions::default()).unwrap();
    let records = load_seeds(
        evaluator.system(Family::Planar),
        evaluator.system(Family::Nonplanar),
    )
    .unwrap();
    assert_eq!(records.len(), 16);
    assert_eq!(evaluator.source().len(Family::Planar), 8);
    assert_eq!(evaluator.source().len(Family::Nonplanar), 8);
    for record in &records {
        // RustFlow validates the point, the germ and the claimed accuracy.
        let boundary = evaluator.to_cached_boundary(record).unwrap();
        assert_eq!(boundary.accuracy.verified_digits(), 40);
        assert_eq!(boundary.accuracy.working_bits(), 415);
        let back = evaluator.to_record(record.family, &boundary).unwrap();
        assert_eq!(back.family, record.family);
        assert_eq!(back.point, record.point);
        assert_eq!(back.root_sheets, record.root_sheets);
        assert_eq!(back.coefficients, record.coefficients);
        assert_eq!(back.errors, record.errors);
        assert_eq!(back.verified_digits, record.verified_digits);
        assert_eq!(back.provenance, record.provenance);
    }
    // A record whose values contradict its claimed accuracy is refused by RustFlow.
    let mut inflated = records[0].clone();
    inflated.errors[0][0] = Float::parse("1e-30", Some(64)).unwrap();
    assert!(matches!(
        evaluator.to_cached_boundary(&inflated),
        Err(Error::RustFlow(_))
    ));
}

/// RustFlow's sixteen validated configurations are the four crossings of one physical
/// point for each boson, with the root germs of the physical rule.
#[test]
fn physical_configurations_follow_the_crossing_and_germ_rules() {
    let document: serde_json::Value = serde_json::from_str(include_str!(
        "../../../data/gg_hg/physical-configurations.json"
    ))
    .unwrap();
    // Common physical point in units mH^2 = 1 and the two vector-boson masses squared.
    let s = parse_rational("7173070292440521/111284741846000").unwrap();
    let t = parse_rational("-12058167788971/339319588980").unwrap();
    let cases = document["cases"].as_array().unwrap();
    assert_eq!(cases.len(), 16);
    for case in cases {
        let ratio = match case["mass"].as_str().unwrap() {
            "W" => MassRatio::W,
            "Z" => MassRatio::Z,
            other => panic!("unknown mass {other}"),
        };
        let family = match case["family"].as_str().unwrap() {
            "Planar_EW1" => Family::Planar,
            "NP_EW1" => Family::Nonplanar,
            other => panic!("unknown family {other}"),
        };
        let mv2 = Rational::from(1) / &ratio.value();
        let point =
            EwPoint::from_rationals(s.clone(), t.clone(), Rational::from(1), mv2, 1e-6).unwrap();
        assert_eq!(point.snapped, Some(ratio));
        let permutation = case["permutation"].as_u64().unwrap() as usize;
        let coordinates = |key: &str| -> [Rational; 3] {
            let values: Vec<_> = case[key]
                .as_array()
                .unwrap()
                .iter()
                .map(|value| parse_rational(value.as_str().unwrap()).unwrap())
                .collect();
            values.try_into().unwrap()
        };
        let destination = coordinates("destination");
        assert_eq!(
            point.crossings()[permutation - 1],
            destination,
            "{}",
            case["label"]
        );
        let germs: Vec<bool> = case["source_root_germs"]
            .as_array()
            .unwrap()
            .iter()
            .map(|germ| match germ.as_str().unwrap() {
                "principal" => false,
                "opposite_principal" => true,
                other => panic!("unknown germ {other}"),
            })
            .collect();
        for point in [coordinates("start"), destination] {
            assert_eq!(
                physical_root_sheets(family, &point).unwrap(),
                germs,
                "{}",
                case["label"]
            );
        }
    }
}

/// A point with |t| below (4 - b) mV^2 lies across the non-planar branch surface from
/// every shipped seed: the evaluation fails with a cache error before anything is
/// transported.
#[test]
fn unreachable_chamber_is_a_cache_error() {
    let evaluator = EwEvaluator::with_seeds(EwOptions::default()).unwrap();
    let started = std::time::Instant::now();
    // (4 - b) mW^2 = (101 GeV)^2 = 10199 GeV^2.
    let error = evaluator
        .evaluate_f64(1.0e6, -5.0e3, MH * MH, MW * MW)
        .unwrap_err();
    assert!(
        started.elapsed().as_secs_f64() < 5.0,
        "the failure must be detected before transporting"
    );
    let Error::Cache(message) = &error else {
        panic!("expected a cache error, got {error}");
    };
    assert!(message.contains("Nonplanar"), "{message}");
    assert!(message.contains("4 - b + s > 0"), "{message}");
    assert!(message.contains("(4-b+s)+"), "{message}");
    // Nothing was written back, and the planar targets of the point were not transported.
    assert_eq!(evaluator.source().len(Family::Planar), 8);
    assert_eq!(evaluator.source().len(Family::Nonplanar), 8);
    // The same holds for small |u|, and per target through `masters`.
    let u_small = 15_647.5081 - 1.0e6 + 5.0e3;
    assert!(matches!(
        evaluator.evaluate_f64(1.0e6, u_small, MH * MH, MW * MW),
        Err(Error::Cache(_))
    ));
    let point = EwPoint::from_f64(
        1.0e6,
        -5.0e3,
        MH * MH,
        MW * MW,
        &KinematicsPolicy::default(),
    )
    .unwrap();
    let crossed = point.crossings();
    assert!(matches!(
        evaluator.masters(Family::Nonplanar, &crossed[3]),
        Err(Error::Cache(_))
    ));
    // An empty source gives the same kind of error.
    let empty =
        EwEvaluator::new(Arc::new(MemoryBoundarySource::new()), EwOptions::default()).unwrap();
    let error = empty
        .evaluate_f64(1.0e6, -2.9e5, MH * MH, MW * MW)
        .unwrap_err();
    assert!(
        matches!(&error, Error::Cache(m) if m.contains("0 record(s)")),
        "{error}"
    );
    // In a batch only the unreachable point fails.
    let results = evaluator.evaluate_bosons(
        &[Invariants {
            s: 1.0e6,
            t: -5.0e3,
            mh2: MH * MH,
        }],
        MW * MW,
        -1.0,
    );
    assert!(matches!(results[0][0], Err(Error::Cache(_))));
    assert!(matches!(results[0][1], Err(Error::InvalidInput(_))));
}

/// Writing a result back makes an immediate repeat a pure look-up: no transport, the
/// stored values returned bit for bit. One planar transport over the short distance of
/// RustFlow's validated destination keeps this test quick.
#[test]
fn repeated_masters_are_a_cache_hit() {
    let evaluator = EwEvaluator::with_seeds(EwOptions::default()).unwrap();
    let target = [
        parse_rational("3985777158237/25535737000").unwrap(),
        parse_rational("-2233407629/25953770").unwrap(),
        MassRatio::W.value(),
    ];
    let first = evaluator.masters(Family::Planar, &target).unwrap();
    assert!(!first.report.cache_hit);
    assert!(first.report.steps >= 1);
    assert_eq!(first.report.inserted, 1);
    assert_eq!(
        first.report.source[0],
        parse_rational("7971503245/51071474").unwrap()
    );
    assert!(first.record.verified_digits >= 16);
    assert_eq!(evaluator.source().len(Family::Planar), 9);
    let second = evaluator.masters(Family::Planar, &target).unwrap();
    assert!(second.report.cache_hit);
    assert_eq!(second.report.steps, 0);
    assert_eq!(second.report.inserted, 0);
    assert_eq!(second.report.transport.wall, std::time::Duration::ZERO);
    assert_eq!(second.record.coefficients, first.record.coefficients);
    assert_eq!(second.record.errors, first.record.errors);
    assert_eq!(evaluator.source().len(Family::Planar), 9);
    // Without write-back the source does not grow and the repeat transports again.
    let frozen = EwEvaluator::with_seeds(EwOptions {
        insert_results: false,
        ..EwOptions::default()
    })
    .unwrap();
    let result = frozen.masters(Family::Planar, &target).unwrap();
    assert_eq!(result.report.inserted, 0);
    assert_eq!(frozen.source().len(Family::Planar), 8);
    assert_eq!(result.record.coefficients, first.record.coefficients);
}

/// The sixteen reference numbers at the check_sa point, with mass-ratio snapping, and
/// the pure cache hit of an immediate repeat of the full evaluation.
#[test]
#[ignore = "fourteen transports from the shipped seeds: about 5 CPU-minutes"]
fn check_sa_point_matches_the_old_code() {
    let evaluator = EwEvaluator::with_seeds(parallel_options()).unwrap();
    let first = assert_matches_old_code(&evaluator, &[&CHECK_SA], 1e-11);
    assert_eq!(evaluator.source().len(Family::Planar), 16);
    assert_eq!(evaluator.source().len(Family::Nonplanar), 14);
    let invariants = [Invariants {
        s: CHECK_SA.s,
        t: CHECK_SA.t,
        mh2: MH * MH,
    }];
    let started = std::time::Instant::now();
    let second = evaluator.evaluate_bosons(&invariants, MW * MW, MZ * MZ);
    eprintln!(
        "repeat of W and Z as cache hits: {:.2}s",
        started.elapsed().as_secs_f64()
    );
    for ((a, b), ratio) in first[0].iter().zip(&second[0]).zip(MassRatio::ALL) {
        let b = b.as_ref().unwrap();
        assert!(!a.is_cache_hit());
        assert!(a.transports.iter().all(|t| t.steps >= 1 && t.inserted == 1));
        assert!(b.is_cache_hit());
        assert!(b.transports.iter().all(|t| t.steps == 0 && t.inserted == 0));
        assert_eq!(a.form_factors, b.form_factors);
        assert_eq!(a.absolute_errors, b.absolute_errors);
        assert_eq!(a.point.snapped, Some(ratio));
    }
    assert_eq!(evaluator.source().len(Family::Planar), 16);
    assert_eq!(evaluator.source().len(Family::Nonplanar), 14);
}

/// RustFlow's validated destination (`data/gg_hg/physical-configurations.json`): the
/// form factors RustFlow archived for it (`fixtures/gg-hg/amplitude-validation.json` of
/// the pinned revision, units mH^2 = 1) are reproduced from the shipped seeds.
#[test]
#[ignore = "fourteen short transports from the shipped seeds: about 2 CPU-minutes"]
fn rustflow_validated_destination_reproduces() {
    const W: [&str; 8] = [
        "1.9612223861835424418722675155229221041966e-6",
        "3.1187728594511600408311203059457110044353e-6",
        "-2.4251380078288314749457218118479121037331e-6",
        "4.7211241526797433551875806262233637881174e-6",
        "-8.0900707618299849299769409533072264706130e-6",
        "-3.1963061760396123059510481931197029297023e-6",
        "3.4879035816900030850331960591365914054213e-6",
        "-1.2988012312661704122700040714131281536074e-5",
    ];
    const Z: [&str; 8] = [
        "1.4958451952761478693102223896958185298425e-6",
        "2.6422078939182674991350861057670741861696e-6",
        "-2.0190173325262138768701608763057010013148e-6",
        "3.7513248564004333595535011236847156214350e-6",
        "-6.4582054391670170571558111288924680691868e-6",
        "-2.5502420496158466789248852741352776229882e-6",
        "2.7901495145522628138588447245351920746258e-6",
        "-1.0386977695870884449671090777376101956513e-5",
    ];
    let evaluator = EwEvaluator::with_seeds(parallel_options()).unwrap();
    let s = parse_rational("7173070292440521/111284741846000").unwrap();
    let t = parse_rational("-12058167788971/339319588980").unwrap();
    let points: Vec<_> = MassRatio::ALL
        .into_iter()
        .map(|ratio| {
            EwPoint::from_rationals(
                s.clone(),
                t.clone(),
                Rational::from(1),
                Rational::from(1) / &ratio.value(),
                1e-6,
            )
            .unwrap()
        })
        .collect();
    let results = evaluator.evaluate_batch(&points);
    for ((boson, reference), result) in [("W", &W), ("Z", &Z)].into_iter().zip(&results) {
        let result = result.as_ref().unwrap();
        let worst = worst_deviation(result, reference);
        let steps: Vec<_> = result.transports.iter().map(|t| t.steps).collect();
        eprintln!(
            "{boson}: max |value/archived - 1| = {worst:.2e}; estimated relative errors {:?}; steps {steps:?}",
            result.relative_errors()
        );
        // The archived values carry absolute errors of 2e-26 to 6e-25 on numbers of
        // order 1e-6; the masters are requested to sixteen digits here.
        assert!(worst < 1e-15, "{boson}: {worst:e}");
        assert!(
            result
                .transports
                .iter()
                .all(|t| !t.cache_hit && t.steps >= 1)
        );
        assert!(
            result
                .verified_relative_digits
                .iter()
                .all(|digits| digits.is_some_and(|d| d >= 12))
        );
    }
}

/// The mass ratio is a coordinate of the canonical systems: with only the W seeds in the
/// source, the Z form factors at the check_sa point are obtained by transporting in `b`
/// from 13074/5399 to 14631/7775, and agree with the old code.
#[test]
#[ignore = "seven transports in the mass ratio: several CPU-minutes"]
fn z_form_factors_from_w_seeds_transport_in_the_mass_ratio() {
    let source = Arc::new(MemoryBoundarySource::new());
    let evaluator = EwEvaluator::new(source.clone(), parallel_options()).unwrap();
    let records = load_seeds(
        evaluator.system(Family::Planar),
        evaluator.system(Family::Nonplanar),
    )
    .unwrap();
    for record in records {
        if record.point[2] == MassRatio::W.value() {
            source.insert(record).unwrap();
        }
    }
    assert_eq!(source.len(Family::Planar), 4);
    assert_eq!(source.len(Family::Nonplanar), 4);
    let result = evaluator
        .evaluate_f64(CHECK_SA.s, CHECK_SA.t, MH * MH, MZ * MZ)
        .unwrap();
    assert_eq!(result.point.snapped, Some(MassRatio::Z));
    for transport in &result.transports {
        assert_eq!(transport.source[2], MassRatio::W.value());
        assert_eq!(transport.target[2], MassRatio::Z.value());
    }
    let worst = worst_deviation(&result, &CHECK_SA.z);
    let steps: Vec<_> = result.transports.iter().map(|t| t.steps).collect();
    eprintln!("Z from W seeds: max |value/old - 1| = {worst:.2e}; steps {steps:?}");
    assert!(worst < 1e-11, "{worst:e}");
    // The four crossings of the evaluated point are those of the stored convention.
    assert_eq!(
        crossings(&result.point.point)[1],
        result.transports[1].target
    );
}
