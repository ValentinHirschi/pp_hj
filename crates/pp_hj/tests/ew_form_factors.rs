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
//! `PP_HJ_EW_THREADS` (default 14) sets the worker threads of those tests; with 14 threads
//! the five of them take about 25 minutes of wall time.

use std::sync::Arc;

use pp_hj::Error;
use pp_hj::ew::germ::physical_root_sheets;
use pp_hj::ew::seeds::{MemoryBoundarySource, load_seeds, parse_rational};
use pp_hj::ew::transport::{
    EwEvaluator, EwOptions, EwPoint, EwResult, KinematicsPolicy, MassRatio, Verification, crossings,
};
use pp_hj::ew::{BoundarySource, Family};
use pp_hj::types::Invariants;
use symbolica::domains::float::{Float, RealLike};
use symbolica::domains::rational::Rational;

mod old_code;

const MH: f64 = 125.09;
/// W mass of the old code's parameter card (aEWM1 = 132.2319, Gf = 1.16639e-5,
/// MZ = 91.1876).
const MW: f64 = old_code::MW;
const MZ: f64 = 91.1876;

/// The W and Z results of the evaluator at the points the old code evaluated for
/// `invariants` ([`old_code::grid_point_rationalised`]), one pair per point.
fn evaluate_old_points(
    evaluator: &EwEvaluator,
    invariants: &[Invariants<f64>],
) -> Vec<[pp_hj::Result<EwResult>; 2]> {
    let points: Vec<EwPoint> = invariants
        .iter()
        .flat_map(|k| {
            [MW, MZ].map(|mv| old_code::grid_point_rationalised(k.s, k.t, k.mh2, mv * mv))
        })
        .collect();
    let mut results = evaluator.evaluate_batch(&points).into_iter();
    invariants
        .iter()
        .map(|_| [results.next().unwrap(), results.next().unwrap()])
        .collect()
}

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
    let results = evaluate_old_points(evaluator, &invariants);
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
            let rejected: Vec<_> = result.transports.iter().map(|t| t.rejected_steps).collect();
            let cpu: Vec<_> = result
                .transports
                .iter()
                .map(|t| {
                    t.transport
                        .cpu
                        .map_or(f64::NAN, |cpu| cpu.as_secs_f64().round())
                })
                .collect();
            let distance: Vec<_> = result
                .transports
                .iter()
                .map(|t| (t.distance * 100.0).round() / 100.0)
                .collect();
            eprintln!(
                "s={:e} t={:e} {boson}: max |value/old - 1| = {worst:.2e}; estimated relative error {estimate:.1e}; steps {steps:?}; rejected {rejected:?}; distance {distance:?}; transport cpu seconds {cpu:?} (sum {:.0}); projection {:.2}s",
                point.s,
                point.t,
                cpu.iter().sum::<f64>(),
                result.projection.wall.as_secs_f64()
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
        let point = EwPoint::from_rationals(s.clone(), t.clone(), Rational::from(1), mv2).unwrap();
        assert_eq!(point.mass_ratio(), &ratio.value());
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
    // (4 - b) mW^2 = (101 GeV)^2 = 10199 GeV^2. With |t| = 5000 GeV^2 the planar crossings
    // are also far beyond the transport distance of the seeds; either refusal must come
    // before anything is transported.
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
    assert!(
        message.contains("beyond the transport distance") || message.contains("4 - b + s > 0"),
        "{message}"
    );
    // Nothing was written back, and no target of the point was transported.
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
    let error = evaluator
        .masters(Family::Nonplanar, &crossed[3])
        .unwrap_err();
    let Error::Cache(message) = &error else {
        panic!("expected a cache error, got {error}");
    };
    assert!(message.contains("Nonplanar"), "{message}");
    assert!(message.contains("4 - b + s > 0"), "{message}");
    assert!(message.contains("(4-b+s)+"), "{message}");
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

/// The sixteen reference numbers at the check_sa point (at the old code's points, its
/// grid's mass ratio), and the pure cache hit of an immediate repeat of the full
/// evaluation.
#[test]
#[ignore = "fourteen transports from the shipped seeds: about 7 CPU-minutes"]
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
    let second = evaluate_old_points(&evaluator, &invariants);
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
        assert_eq!(a.point.mass_ratio(), &ratio.value());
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
///
/// That move lies at `transport_distance` 25.2 (the `b` term carries the weight
/// `MASS_RATIO_WEIGHT` = 100), ten times the default reach
/// `EwOptions::max_transport_distance` = 2.5. With default options the evaluator
/// therefore refuses it at once, as documented (checked first). The transport itself
/// is requested with a reach that admits it.
#[test]
#[ignore = "seven long transports in the mass ratio: about 25 CPU-minutes"]
fn z_form_factors_from_w_seeds_transport_in_the_mass_ratio() {
    /// Reach that admits the move from the W seeds to the Z point (distance 25.2).
    const MASS_RATIO_REACH: f64 = 30.0;
    let source = Arc::new(MemoryBoundarySource::new());
    let evaluator = EwEvaluator::new(
        source.clone(),
        EwOptions {
            max_transport_distance: MASS_RATIO_REACH,
            ..parallel_options()
        },
    )
    .unwrap();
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
    let point = old_code::grid_point_rationalised(CHECK_SA.s, CHECK_SA.t, MH * MH, MZ * MZ);
    // The default reach refuses the move before anything is transported.
    let default_reach = EwOptions::default().max_transport_distance;
    let refusing = EwEvaluator::new(source.clone(), EwOptions::default()).unwrap();
    for refusal in [
        refusing.reachable(&point),
        refusing.evaluate(&point).map(|_| ()),
    ] {
        let Err(Error::Cache(message)) = refusal else {
            panic!("expected a cache error, got {refusal:?}");
        };
        assert!(
            message.contains(&format!("beyond the transport distance {default_reach}")),
            "{message}"
        );
    }
    assert_eq!(source.len(Family::Planar), 4);
    assert_eq!(source.len(Family::Nonplanar), 4);
    let result = evaluator.evaluate(&point).unwrap();
    assert_eq!(result.point.mass_ratio(), &MassRatio::Z.value());
    for transport in &result.transports {
        assert_eq!(transport.source[2], MassRatio::W.value());
        assert_eq!(transport.target[2], MassRatio::Z.value());
        assert!(
            transport.distance > default_reach && transport.distance < MASS_RATIO_REACH,
            "distance {}",
            transport.distance
        );
    }
    let worst = worst_deviation(&result, &CHECK_SA.z);
    let steps: Vec<_> = result.transports.iter().map(|t| t.steps).collect();
    let rejected: Vec<_> = result.transports.iter().map(|t| t.rejected_steps).collect();
    let distance: Vec<_> = result.transports.iter().map(|t| t.distance).collect();
    eprintln!(
        "Z from W seeds: max |value/old - 1| = {worst:.2e}; steps {steps:?}; rejected {rejected:?}; distance {distance:.2?}"
    );
    assert!(worst < 1e-11, "{worst:e}");
    // The four crossings of the evaluated point are those of the stored convention.
    assert_eq!(
        crossings(result.point.point())[1],
        result.transports[1].target
    );
}

/// Five further points at moderate distance from the shipped seeds (sqrt(s) from 800 to
/// 2000 GeV, central, forward and backward scattering), evaluated with the original
/// `expew.wls` on this host (Mathematica 15, its parameter card, 2026-11-27).
const ORACLE: [OldCode; 5] = [
    OldCode {
        s: 6.4e5,
        t: -2.8e5,
        w: [
            "2.1676752515588488e-14",
            "2.1879675473137266e-14",
            "-2.7270340238726866e-14",
            "4.172202579556124e-14",
            "-8.452137165209385e-14",
            "-2.911897145740386e-14",
            "2.7070319426684534e-14",
            "-1.0888461360408573e-13",
        ],
        z: [
            "1.602066212463359e-14",
            "1.7839579121445628e-14",
            "-2.2612624027219982e-14",
            "3.2255720366973777e-14",
            "-6.625678053224386e-14",
            "-2.3095471859952623e-14",
            "2.1488358401101134e-14",
            "-8.572477906094304e-14",
        ],
    },
    OldCode {
        s: 1.69e6,
        t: -7.5e5,
        w: [
            "4.129599043288172e-15",
            "4.098133122551112e-15",
            "-5.071330523033796e-15",
            "7.880634729365282e-15",
            "-1.8027554114432786e-14",
            "-6.188207420922752e-15",
            "5.7432235239435634e-15",
            "-2.292258378663228e-14",
        ],
        z: [
            "3.2522677894559328e-15",
            "3.4880866247690413e-15",
            "-4.373659505790894e-15",
            "6.433866437233238e-15",
            "-1.4671045788615838e-14",
            "-5.00880794817723e-15",
            "4.629124186533542e-15",
            "-1.865095507247199e-14",
        ],
    },
    OldCode {
        s: 4.0e6,
        t: -2.0e6,
        w: [
            "8.222555505524181e-16",
            "9.849514738772276e-16",
            "-9.77366762942186e-16",
            "1.7197681503850624e-15",
            "-3.909979978476764e-15",
            "-1.4642396398759739e-15",
            "1.4680649472810804e-15",
            "-5.470560313012811e-15",
        ],
        z: [
            "6.764170555601365e-16",
            "8.661095029721174e-16",
            "-8.59100633577659e-16",
            "1.455727935803519e-15",
            "-3.2721500663232575e-15",
            "-1.2083370732653712e-15",
            "1.2117285691064132e-15",
            "-4.5684751167660644e-15",
        ],
    },
    OldCode {
        s: 1.0e6,
        t: -1.2e5,
        w: [
            "3.815779465625697e-14",
            "6.807747959919413e-15",
            "-6.620884612409853e-14",
            "4.951624656901974e-14",
            "-2.410444925414771e-13",
            "-2.6055906144394766e-14",
            "-2.525264579056159e-15",
            "-2.341711545285771e-13",
        ],
        z: [
            "2.3875414155837222e-14",
            "4.80660551334085e-15",
            "-5.74548467929951e-14",
            "3.352600124259993e-14",
            "-1.842232139899627e-13",
            "-1.9948588996487683e-14",
            "-3.035061701102145e-15",
            "-1.7914419320133642e-13",
        ],
    },
    OldCode {
        s: 1.0e6,
        t: -8.6e5,
        w: [
            "5.3012162838822705e-15",
            "6.316080242457121e-14",
            "-6.825829723571995e-15",
            "4.782796637279423e-14",
            "-3.314078854734291e-14",
            "1.3216284600993756e-15",
            "2.5619745010419932e-14",
            "-2.2280633958735329e-13",
        ],
        z: [
            "3.3463523388864684e-15",
            "5.480396608767154e-14",
            "-4.8529772857458395e-15",
            "3.262665536161729e-14",
            "-2.536636846526238e-14",
            "2.034440365909018e-15",
            "1.9644736865590876e-14",
            "-1.7070891096585483e-13",
        ],
    },
];

/// Five points evaluated with the original `expew.wls` on this host that lie in the
/// chambers of the shipped seeds but far from them (sqrt(s) = 300 GeV; sqrt(s) = 500 GeV
/// forward; |t| close to the non-planar branch surface; sqrt(s) = 4 TeV; |u| small at
/// 1.5 TeV). RustFlow's straight transports from the sixteen seeds are long there (a
/// single planar transport to sqrt(s) = 500 or 4000 GeV takes 60 to 70 accepted steps)
/// and exhaust the step budget at sqrt(s) = 300 GeV, so these numbers are reference
/// data for a denser boundary bank. The old code took 28 to 277 s per boson at them.
const ORACLE_FAR: [OldCode; 5] = [
    OldCode {
        s: 9.0e4,
        t: -3.5e4,
        w: [
            "5.544964460363955e-13",
            "5.315926696529754e-13",
            "-6.110542045009386e-13",
            "1.102540527702784e-12",
            "-1.751691550888825e-12",
            "-6.241486675394795e-13",
            "6.198931100175994e-13",
            "-2.554098081728744e-12",
        ],
        z: [
            "3.3257606358223924e-13",
            "3.6177423691981086e-13",
            "-4.2150064784939406e-13",
            "6.9564833714184e-13",
            "-1.2599245219083508e-12",
            "-4.907351011893981e-13",
            "4.947125954788123e-13",
            "-1.8754814744874247e-12",
        ],
    },
    OldCode {
        s: 2.5e5,
        t: -3.0e4,
        w: [
            "3.6467925630498337e-13",
            "6.412131793773281e-14",
            "-6.253554926545103e-13",
            "4.673134971960295e-13",
            "-1.7519058582651555e-12",
            "-1.9271142720234123e-13",
            "2.394967233959527e-14",
            "-1.731512220583525e-12",
        ],
        z: [
            "1.9947329393944651e-13",
            "4.0262469373584684e-14",
            "-5.026442823377442e-13",
            "2.7871017577075485e-13",
            "-1.2631185828005139e-12",
            "-1.4184722295102517e-13",
            "3.971770245882659e-14",
            "-1.2597958579670347e-12",
        ],
    },
    OldCode {
        s: 1.0e6,
        t: -2.0e4,
        w: [
            "3.7776311367606153e-13",
            "8.385013867250543e-15",
            "-6.071588008666451e-13",
            "4.0194729776175667e-13",
            "-2.7964765993886027e-12",
            "-5.397558697823103e-14",
            "-3.2881096409780017e-13",
            "-2.749225576201441e-12",
        ],
        z: [
            "1.4099077092182e-13",
            "3.5682024526983195e-15",
            "-5.24230612699031e-13",
            "1.6240238990042945e-13",
            "-1.9858273509324946e-12",
            "-3.8372961332322167e-14",
            "-2.5923955987167163e-13",
            "-1.9533376723245325e-12",
        ],
    },
    OldCode {
        s: 1.6e7,
        t: -1.0e6,
        w: [
            "6.286507834876226e-16",
            "5.17475830955269e-17",
            "-1.1607635227993352e-15",
            "7.523069628671746e-16",
            "-8.47175961851811e-15",
            "-4.97418984753429e-16",
            "-2.907106558164317e-16",
            "-8.250302956525333e-15",
        ],
        z: [
            "4.2445069204134695e-16",
            "3.811303266508828e-17",
            "-1.073995602252965e-15",
            "5.383404615500471e-16",
            "-6.986935193798683e-15",
            "-4.0832583958766184e-16",
            "-3.060618884856387e-16",
            "-6.7892691594741076e-15",
        ],
    },
    OldCode {
        s: 2.25e6,
        t: -2.2e6,
        w: [
            "2.3613941838511593e-15",
            "2.1571872596182365e-13",
            "-2.498977574018208e-15",
            "1.5847497476881766e-13",
            "-2.0925063203142656e-14",
            "1.4421973857244077e-13",
            "1.9887797220707832e-14",
            "-1.3214908914003213e-12",
        ],
        z: [
            "8.653052873240795e-16",
            "1.9141745370745784e-13",
            "-1.0201465303651293e-15",
            "6.196752282094012e-14",
            "-1.5166025962984547e-14",
            "1.2145063004086863e-13",
            "1.4401502897494652e-14",
            "-9.573440899797257e-13",
        ],
    },
];

/// Agreement with the old code away from the check_sa point.
///
/// The transports to `sqrt(s) = 2 TeV` (`s = 4e6`, distance 2.41 from the seeds, just
/// inside the default reach) are the longest from the seeds. The non-planar ones take 78
/// accepted and 294 to 300 rejected steps, beyond the default `EwOptions::max_steps` of
/// 300 proposals (also the production engine's checked rung). The test gives them the
/// budget of 1,000 proposals they were first measured with.
#[test]
#[ignore = "seventy long transports from the shipped seeds: about 3 CPU-hours"]
fn further_points_match_the_old_code() {
    let evaluator = EwEvaluator::with_seeds(EwOptions {
        max_steps: 1000,
        ..parallel_options()
    })
    .unwrap();
    let points: Vec<&OldCode> = ORACLE.iter().collect();
    assert_matches_old_code(&evaluator, &points, 1e-11);
}

const VERIFIER_V1_Z: [&str; 8] = [
    "6.7793128039616386e-15",
    "5.3424361615352495e-15",
    "-9.765071231253399e-15",
    "1.197920827938261e-14",
    "-3.1192379011377165e-14",
    "-9.180000033376904e-15",
    "7.395885095461448e-15",
    "-3.553382198873121e-14",
];
const VERIFIER_V2_W: [&str; 8] = [
    "9.883899506045042e-15",
    "2.464184166825041e-14",
    "-1.2416739475510882e-14",
    "3.0886085260264366e-14",
    "-4.205799387180381e-14",
    "-1.7275977993973006e-14",
    "2.2234867105558785e-14",
    "-8.876891698539051e-14",
];
const VERIFIER_V2_Z: [&str; 8] = [
    "7.303341574922784e-15",
    "2.0904925407778952e-14",
    "-1.0013566763470308e-14",
    "2.391089094445671e-14",
    "-3.312175264213984e-14",
    "-1.3634636504204514e-14",
    "1.7618677426579898e-14",
    "-7.010609510340302e-14",
];

/// Two further points evaluated with the original `expew.wls` by the round-1 verifier
/// (`work/verify-ew/oracle/v1_*.tmp`, `v2_*.tmp`).
const ORACLE_VERIFIER: [OldCode; 2] = [
    OldCode {
        s: 1.21e6,
        t: -4.4e5,
        w: [
            "8.873653824001165e-15",
            "6.455693649853407e-15",
            "-1.1359455139381092e-14",
            "1.504350511944341e-14",
            "-3.892413770904291e-14",
            "-1.1454816351234328e-14",
            "9.31356951829e-15",
            "-4.429900476593199e-14",
        ],
        z: VERIFIER_V1_Z,
    },
    OldCode {
        s: 8.1e5,
        t: -5.2e5,
        w: VERIFIER_V2_W,
        z: VERIFIER_V2_Z,
    },
];

/// The round-1 reference points through the production engine with the full grid as
/// sources (the old code's kinematics: `s`, `t` rationalised like `Rationalize`, its
/// grid's mass ratio, [`old_code::grid_point_rationalised`]): every point is now
/// reachable, including the five far ones that the sixteen seeds could not serve.
#[test]
#[ignore = "needs PPHJ_FULL_GRID (directory of planar-full.pphj and nonplanar-full.pphj)"]
fn full_grid_reproduces_every_old_code_reference_point() {
    use pp_hj::cache::PointBank;
    use pp_hj::ew::engine::{EngineOptions, EwEngine};
    let directory = std::env::var("PPHJ_FULL_GRID").expect("PPHJ_FULL_GRID");
    let bank = PointBank::new();
    for file in ["planar-full.pphj", "nonplanar-full.pphj"] {
        bank.load(format!("{directory}/{file}")).unwrap();
    }
    let engine = EwEngine::new(
        Arc::new(bank),
        EngineOptions {
            threads: threads(),
            ..EngineOptions::default()
        },
    )
    .unwrap();
    let mut failures = Vec::new();
    for point in ORACLE
        .iter()
        .chain(&ORACLE_FAR)
        .chain(&ORACLE_VERIFIER)
        .chain([&CHECK_SA])
    {
        for (boson, mv, reference) in [("W", MW, &point.w), ("Z", MZ, &point.z)] {
            let exact = old_code::grid_point_rationalised(point.s, point.t, MH * MH, mv * mv);
            let estimate = engine
                .evaluate(std::slice::from_ref(&exact), &[1e-13])
                .unwrap()
                .pop()
                .unwrap()
                .unwrap_or_else(|e| panic!("s={} t={} {boson}: {e}", point.s, point.t));
            let mut worst: f64 = 0.0;
            for index in 0..4 {
                let value = &estimate.projection.values[index];
                worst = worst
                    .max(deviation(&value.re, reference[index]))
                    .max(deviation(&value.im, reference[index + 4]));
            }
            eprintln!(
                "s={:e} t={:e} {boson}: max |value/old - 1| = {worst:.2e}; estimate {:.1e}; {:.3} CPU-s; rung {:?}",
                point.s,
                point.t,
                estimate.relative_error(),
                estimate.cpu_seconds(),
                estimate.rung
            );
            if !(worst <= 1e-11) || !estimate.met {
                failures.push(format!("s={} t={} {boson}: {worst:.2e}", point.s, point.t));
            }
        }
    }
    assert!(failures.is_empty(), "{failures:?}");
}

/// The far reference points (at the old code's points) are physical and each of their
/// fourteen targets has a seed in its chamber; the transport distance cap rejects the far
/// ones at once (among them `sqrt(s) = 300 GeV`, whose transport from the seeds exhausted
/// the step budget in round 1), while the near reference points stay reachable.
#[test]
fn far_reference_points_lie_in_the_seed_chambers() {
    let evaluator = EwEvaluator::with_seeds(EwOptions::default()).unwrap();
    let policy = KinematicsPolicy::default();
    let mut beyond = 0;
    for (far, point) in ORACLE_FAR
        .iter()
        .map(|p| (true, p))
        .chain(ORACLE.iter().chain([&CHECK_SA]).map(|p| (false, p)))
    {
        for (mv, ratio, reference) in [(MW, MassRatio::W, &point.w), (MZ, MassRatio::Z, &point.z)] {
            let exact = old_code::grid_point_rationalised(point.s, point.t, MH * MH, mv * mv);
            assert_eq!(exact.mass_ratio(), &ratio.value());
            match evaluator.reachable(&exact) {
                Ok(()) => {}
                Err(Error::Cache(message)) if message.contains("beyond the transport distance") => {
                    beyond += 1;
                    assert!(far, "a near reference point is out of reach: {message}");
                }
                Err(error) => panic!("{error}"),
            }
            assert!(
                reference
                    .iter()
                    .all(|number| Float::parse(number, Some(64)).is_ok())
            );
        }
    }
    // sqrt(s) = 300 GeV for both bosons at least.
    assert!(beyond >= 2);
    let low_energy = EwPoint::from_f64(9.0e4, -3.5e4, MH * MH, MW * MW, &policy).unwrap();
    assert!(evaluator.reachable(&low_energy).is_err());
    // The pre-check agrees with the evaluation on an unreachable point.
    let low = EwPoint::from_f64(1.0e6, -5.0e3, MH * MH, MW * MW, &policy).unwrap();
    assert!(matches!(evaluator.reachable(&low), Err(Error::Cache(_))));
}

fn single_pass_options() -> EwOptions {
    EwOptions {
        verification: Verification::SinglePass,
        ..parallel_options()
    }
}

/// One RustFlow continuation without recomputation gives the same masters as the
/// checked transport, flags its accuracy as nominal and writes nothing back.
#[test]
fn single_pass_agrees_with_the_checked_transport() {
    let target = [
        parse_rational("3985777158237/25535737000").unwrap(),
        parse_rational("-2233407629/25953770").unwrap(),
        MassRatio::W.value(),
    ];
    let checked = EwEvaluator::with_seeds(EwOptions::default())
        .unwrap()
        .masters(Family::Planar, &target)
        .unwrap();
    let evaluator = EwEvaluator::with_seeds(EwOptions {
        verification: Verification::SinglePass,
        ..EwOptions::default()
    })
    .unwrap();
    let single = evaluator.masters(Family::Planar, &target).unwrap();
    assert!(checked.report.verified);
    assert!(!single.report.verified);
    assert_eq!(single.report.inserted, 0);
    assert_eq!(single.report.verified_digits, 16);
    assert!(single.record.provenance.contains("nominal accuracy"));
    assert_eq!(evaluator.source().len(Family::Planar), 8);
    assert_eq!(single.record.root_sheets, checked.record.root_sheets);
    let mut worst: f64 = 0.0;
    for (a, b) in single
        .record
        .coefficients
        .iter()
        .flatten()
        .zip(checked.record.coefficients.iter().flatten())
    {
        for (x, y) in [(&a.re, &b.re), (&a.im, &b.im)] {
            let scale = y.to_f64().abs().max(1.0);
            worst = worst.max((x.clone() - y).to_f64().abs() / scale);
        }
    }
    eprintln!("single pass against checked masters: {worst:.2e}");
    assert!(worst < 1e-20, "{worst:e}");
    // The second request transports again: nothing was stored.
    assert!(
        !evaluator
            .masters(Family::Planar, &target)
            .unwrap()
            .report
            .cache_hit
    );
}

/// The single-pass mode at the check_sa point, against the old code.
#[test]
#[ignore = "fourteen single-pass transports from the shipped seeds: about 2 CPU-minutes"]
fn single_pass_matches_the_old_code_at_check_sa() {
    let evaluator = EwEvaluator::with_seeds(single_pass_options()).unwrap();
    let results = assert_matches_old_code(&evaluator, &[&CHECK_SA], 1e-11);
    for result in &results[0] {
        assert!(
            result
                .transports
                .iter()
                .all(|t| !t.verified && t.inserted == 0)
        );
        // Nominal errors: sixteen digits on the masters leave eleven or more on the
        // form factors at this point.
        assert!(result.relative_errors().iter().all(|&error| error < 1e-10));
    }
    assert_eq!(evaluator.source().len(Family::Planar), 8);
    assert_eq!(evaluator.source().len(Family::Nonplanar), 8);
}

/// With `insert_checkpoints` the verified intermediate endpoints of a multi-step
/// transport are stored as well: they lie on the straight segment, carry the physical
/// root sheets and are valid starting points. The point is the old code's check_sa point,
/// at the seeds' W ratio, so that the transport moves in `s` and `t` only.
#[test]
fn checkpoints_of_a_multi_step_transport_are_stored() {
    let evaluator = EwEvaluator::with_seeds(EwOptions {
        insert_checkpoints: true,
        ..EwOptions::default()
    })
    .unwrap();
    let point = old_code::grid_point_rationalised(CHECK_SA.s, CHECK_SA.t, MH * MH, MW * MW);
    // Planar crossing (s, u, b): two accepted steps from the seed.
    let target = point.crossings()[0].clone();
    let masters = evaluator.masters(Family::Planar, &target).unwrap();
    assert!(masters.report.steps >= 2);
    let stored = evaluator.source().len(Family::Planar) - 8;
    assert_eq!(stored, masters.report.inserted);
    assert!(
        stored >= 2,
        "destination and at least one checkpoint, got {stored}"
    );
    let source = &masters.report.source;
    let records = evaluator
        .source()
        .nearest(Family::Planar, &target, 64)
        .unwrap();
    let mut checkpoints = 0;
    for record in &records {
        if record.point == *source || record.point == target || record.point[0] == source[0] {
            continue;
        }
        // On the segment: the same affine parameter in s and in t, strictly inside (0, 1).
        let fraction = |index: usize| {
            (&record.point[index] - &source[index]) / &(&target[index] - &source[index])
        };
        if fraction(0) != fraction(1) {
            continue;
        }
        checkpoints += 1;
        assert!(fraction(0) > Rational::from(0) && fraction(0) < Rational::from(1));
        assert_eq!(record.point[2], target[2]);
        assert_eq!(
            record.root_sheets,
            physical_root_sheets(Family::Planar, &record.point).unwrap()
        );
        assert!(record.verified_digits >= 16);
        evaluator.to_cached_boundary(record).unwrap();
    }
    assert_eq!(checkpoints, stored - 1);
}
