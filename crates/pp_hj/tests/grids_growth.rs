//! Growth of the QCD grid (`pp_hj::masters::grow`): a transported two-loop vector kept as
//! a record of the grown layer is the source of a later transport nearby, whose value
//! agrees with the one without growth within the errors; grown records below the grid's
//! standard of accuracy are ignored; growth off keeps nothing.

use std::path::PathBuf;
use std::sync::Arc;

use pp_hj::cache::v2::BankFile;
use pp_hj::grids;
use pp_hj::masters::System;
use pp_hj::masters::banks::{Mass, grid_mh2};
use pp_hj::masters::engine::{EngineOptions, MasterEngine, VectorOrigin, VectorRequest};
use pp_hj::masters::grow::{GrowthOptions, GrowthRule};
use pp_hj::masters::kernel::KernelTransport;
use pp_hj::masters::release::{grid_point, write_subset};
use symbolica::domains::float::RealLike;
use symbolica::domains::rational::Rational;

fn scratch(name: &str) -> PathBuf {
    let directory = std::env::temp_dir().join(format!("pp_hj_grids_growth_{}_{name}", std::process::id()));
    if directory.exists() {
        std::fs::remove_dir_all(&directory).unwrap();
    }
    std::fs::create_dir_all(&directory).unwrap();
    directory
}

/// A bank of the two-loop top system with the one record at (999 GeV, m = 6).
fn one_record_bank(directory: &std::path::Path) -> PathBuf {
    one_record_bank_of(directory, Mass::Top)
}

/// A bank of the two-loop system of `mass` with the one record at (999 GeV, m = 6).
fn one_record_bank_of(directory: &std::path::Path, mass: Mass) -> PathBuf {
    let name = format!("qcd-2l-{}.pphj", mass.name());
    let source = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/cache/qcd").join(&name);
    let bank = BankFile::open(&source).unwrap();
    let output = directory.join("official").join(&name);
    std::fs::create_dir_all(output.parent().unwrap()).unwrap();
    assert_eq!(write_subset(&bank, &[grid_point(mass, 999, 6)], &output).unwrap(), 1);
    output
}

/// The target at `sqrt(s)` (a decimal, GeV) and the angle of index `m`.
fn target(sqrt_s: (i64, i64), m: i64) -> VectorRequest {
    target_of(Mass::Top, sqrt_s, m)
}

/// [`target`] for the loop mass `mass`.
fn target_of(mass: Mass, sqrt_s: (i64, i64), m: i64) -> VectorRequest {
    let root = Rational::from(sqrt_s);
    let s = &root * &root;
    let z = Rational::from((7 + 66 * m, 1400));
    let t = -(&z * &(&s - &grid_mh2()));
    let m2 = mass.mass_squared();
    VectorRequest { system: System::TwoLoop, mass, point: [mass.pp4(), &s / &m2, &t / &m2] }
}

fn engine(bank: &std::path::Path, grown: Vec<PathBuf>, growth: Option<GrowthOptions>) -> MasterEngine {
    MasterEngine::new(
        EngineOptions { directories: Vec::new(), files: vec![bank.to_path_buf()], grown, growth, ..EngineOptions::default() },
        Arc::new(KernelTransport::default()),
    )
}

#[test]
fn a_grown_record_serves_later_targets_within_the_errors() {
    let root = scratch("serve");
    let bank = one_record_bank(&root);
    let layer = root.join("grown");
    // growth on (every transport kept, to test the mechanism): the node at (1002, 6)
    let grower = engine(
        &bank,
        vec![layer.clone()],
        Some(GrowthOptions { layer: layer.clone(), rule: GrowthRule { min_charts: 1, ..GrowthRule::default() } }),
    );
    let first = grower.vector(&target((1002, 1), 6)).unwrap();
    assert!(first.origin.is_transported());
    assert_eq!(grower.growth_pending(), 1, "{:?}", grower.growth_statistics());
    let written = grower.flush_growth().unwrap();
    assert_eq!(written.len(), 1);
    assert_eq!(written[0].2.added, 1);
    let file = BankFile::open(&grids::grown::qcd_path(&layer, System::TwoLoop, Mass::Top)).unwrap();
    assert_eq!(file.len(), 1);
    let record = file.record(0).unwrap();
    assert!(record.provenance.starts_with("grown by pp_hj"), "{}", record.provenance);
    assert!(record.provenance.contains("transport from record 0 of qcd-2l-top.pphj"), "{}", record.provenance);
    assert!(record.verified_digits >= grids::qcd_standard(System::TwoLoop, Mass::Top), "{}", record.verified_digits);
    file.verify().unwrap();
    println!("grown record: {} verified digits; {}", record.verified_digits, record.provenance);

    // a new engine reads the grown layer: a target next to (1002, 6) starts there
    let near = target((10025, 10), 6);
    let reader = engine(&bank, vec![layer.clone()], None);
    let plan = reader.plan(&near).unwrap();
    assert!(plan.bank.contains("grown"), "{plan:?}");
    let grown = reader.vector(&near).unwrap();
    // the same target without the grown layer, from (999, 6)
    let plain = engine(&bank, Vec::new(), None);
    let alone = plain.vector(&near).unwrap();
    match (&grown.origin, &alone.origin) {
        (VectorOrigin::Transported { charts: a, .. }, VectorOrigin::Transported { charts: b, .. }) => {
            println!("charts from the grown record {}, from the official record {}", a.charts, b.charts);
            assert!(a.charts <= b.charts);
        }
        other => panic!("{other:?}"),
    }
    let mut worst = 0f64;
    for (i, (x, y)) in grown.vector.values.iter().zip(&alone.vector.values).enumerate() {
        for k in 0..x.len() {
            let difference = (x[k].re.to_f64() - y[k].re.to_f64()).hypot(x[k].im.to_f64() - y[k].im.to_f64());
            let allowed = grown.vector.errors[i][k] + alone.vector.errors[i][k];
            assert!(difference <= allowed, "master {i}, order {k}: {difference:e} > {allowed:e}");
            if allowed > 0.0 {
                worst = worst.max(difference / allowed);
            }
        }
    }
    println!("largest difference / (sum of the errors) = {worst:.2e}");
    std::fs::remove_dir_all(&root).ok();
}

#[test]
fn growth_keeps_only_useful_and_accurate_records() {
    let root = scratch("rules");
    let bank = one_record_bank(&root);
    let layer = root.join("grown");
    // the default rule: a neighbouring node is one or two charts away, not kept
    let grower = engine(&bank, vec![layer.clone()], Some(GrowthOptions { layer: layer.clone(), rule: GrowthRule::default() }));
    grower.vector(&target((1002, 1), 6)).unwrap();
    let statistics = grower.growth_statistics().unwrap();
    assert_eq!((statistics.offered, statistics.kept, statistics.short), (1, 0, 1), "{statistics:?}");
    assert!(grower.flush_growth().unwrap().is_empty());
    assert!(!grids::grown::qcd_path(&layer, System::TwoLoop, Mass::Top).exists());
    // growth off: nothing offered, nothing written
    let off = engine(&bank, vec![layer.clone()], None);
    off.vector(&target((1002, 1), 6)).unwrap();
    assert!(off.growth_statistics().is_none());
    assert!(off.flush_growth().unwrap().is_empty());
    // a grown record below the grid's standard is ignored when read: the record of the
    // official bank at (999, 6) moved to (1002, 6) is not admissible, so claim fewer digits
    let official = BankFile::open(&bank).unwrap();
    let mut record = official.record(0).unwrap();
    record.verified_digits = grids::qcd_standard(System::TwoLoop, Mass::Top) - 1;
    let weak = root.join("weak");
    grids::grown::merge_qcd(&weak, System::TwoLoop, Mass::Top, &[record]).unwrap();
    // an engine with no official bank but the weak grown record has no source
    let empty = root.join("empty.pphj");
    write_subset(&official, &[], &empty).unwrap();
    let reader = engine(&empty, vec![weak.clone()], None);
    assert!(reader.plan(&target((1000, 1), 6)).is_err());
    std::fs::remove_dir_all(&root).ok();
}

/// A transport outcome with every coefficient `value` and every error `error`.
fn outcome(system: System, value: f64, error: f64, bits: u32, charts: usize) -> pp_hj::masters::engine::TransportOutcome {
    use symbolica::domains::float::{Complex, Float};
    let masters = system.dimension();
    let orders = 6;
    let c = || Complex::new(Float::with_val(bits, value), Float::with_val(bits, 0.0));
    pp_hj::masters::engine::TransportOutcome {
        values: (0..orders).map(|_| (0..masters).map(|_| c()).collect()).collect(),
        errors: (0..orders).map(|_| vec![error; masters]).collect(),
        relative_error: 0.0,
        digits: 16,
        target_met: true,
        seconds: Default::default(),
        route_seconds: 0.0,
        bits,
        charts: pp_hj::masters::transport::ChartCounts { charts, ..Default::default() },
        notes: Vec::new(),
    }
}

#[test]
fn grown_records_take_zero_errors_and_refuse_negative_ones() {
    let point = grid_point(Mass::Top, 1002, 6);
    // zero errors at a precision whose rounding underflows binary64 (once a SIGFPE)
    let record = pp_hj::masters::grow::grown_record(System::OneLoop, &point, &outcome(System::OneLoop, 1.0, 0.0, 1100, 5), "zero".into()).unwrap();
    pp_hj::cache::v2::validate_accuracy(&record).unwrap();
    assert!(record.errors.iter().flatten().all(|e| e.to_f64() > 0.0));
    assert!(pp_hj::masters::grow::grown_record(System::OneLoop, &point, &outcome(System::OneLoop, 1.0, -1e-30, 128, 5), "negative".into()).is_err());
}

#[test]
fn growth_admission_keeps_its_limits_under_contention() {
    let root = scratch("contention");
    let growth = pp_hj::masters::grow::Growth::new(GrowthOptions {
        layer: root.join("grown"),
        rule: GrowthRule { max_records: 1, ..GrowthRule::default() },
    });
    let point = grid_point(Mass::Top, 1002, 6);
    let good = outcome(System::TwoLoop, 1.0, 1e-30, 128, 5);
    std::thread::scope(|scope| {
        for _ in 0..8 {
            scope.spawn(|| growth.offer(System::TwoLoop, &point, &good, 1e-16, false, || "contention".into()));
        }
    });
    let statistics = growth.statistics();
    assert_eq!(statistics.offered, 8);
    assert_eq!(statistics.kept, 1, "{statistics:?}");
    assert_eq!(statistics.limit, 7, "{statistics:?}");
    assert_eq!(growth.pending(), 1);
    // a looser transport target, or errors far beyond the official accuracy of a master,
    // are not kept
    let other = pp_hj::masters::grow::Growth::new(GrowthOptions { layer: root.join("other"), rule: GrowthRule::default() });
    other.offer(System::TwoLoop, &point, &good, 1e-12, false, || "loose".into());
    other.offer(System::TwoLoop, &point, &outcome(System::TwoLoop, 1.0, 1e-15, 128, 5), 1e-16, false, || "noisy".into());
    let statistics = other.statistics();
    assert_eq!((statistics.kept, statistics.inaccurate), (0, 2), "{statistics:?}");
    // nor a vector next to a singular locus (here z = 0.499, next to t = u)
    let root_s = Rational::from(1002);
    let s = &root_s * &root_s;
    let t = -(&Rational::from((499, 1000)) * &(&s - &grid_mh2()));
    let m2 = Mass::Top.mass_squared();
    let near = [Mass::Top.pp4(), &s / &m2, &t / &m2];
    other.offer(System::TwoLoop, &near, &good, 1e-16, false, || "near the locus".into());
    let statistics = other.statistics();
    assert_eq!((statistics.kept, statistics.near_locus), (0, 1), "{statistics:?}");
    // a vector served through complex kinematics is not held to the official accuracy
    let noisy = outcome(System::TwoLoop, 1.0, 1e-18, 128, 5);
    other.offer(System::TwoLoop, &point, &noisy, 1e-16, true, || "through complex kinematics".into());
    assert_eq!(other.statistics().kept, 1, "{:?}", other.statistics());
    std::fs::remove_dir_all(&root).ok();
}

/// The guarantee of growth: a grown record that would make a value miss the precision target
/// (here an honest two-loop bottom record whose errors were made larger, its claim lowered to
/// match and still at the grid's standard) is overruled by the official banks, and the
/// calculator returns the official value bit for bit.
#[test]
fn the_official_banks_overrule_a_grown_record_that_misses_the_target() {
    use pp_hj::calculator::{Calculator, NamedTerm};
    use pp_hj::matrix_element::{AlphaS, HelicitySelection};
    use pp_hj::qcd::{QcdOptions, RenormalisationScale, Subprocess};
    let root = scratch("fallback");
    let mass = Mass::Bottom;
    let bank = one_record_bank_of(&root, mass);
    // an honest grown record at (1002 GeV, m = 6), transported from (999, 6)
    // (the default rule would not keep it: its masters' errors exceed the official accuracy
    // by more than the rule allows; the test is about what reads it)
    let layer = root.join("honest");
    let rule = GrowthRule { min_charts: 1, max_excess: f64::INFINITY, ..GrowthRule::default() };
    let grower = engine(&bank, vec![layer.clone()], Some(GrowthOptions { layer: layer.clone(), rule }));
    grower.vector(&target_of(mass, (1002, 1), 6)).unwrap();
    assert_eq!(grower.flush_growth().unwrap().len(), 1, "{:?}", grower.growth_statistics());
    let honest = BankFile::open(&grids::grown::qcd_path(&layer, System::TwoLoop, mass)).unwrap().record(0).unwrap();
    // its errors as much larger as the grid's standard allows, its claim lowered to match
    let standard = grids::qcd_standard(System::TwoLoop, mass);
    let mut factor = 1u64 << 40;
    let record = loop {
        let mut record = honest.clone();
        for error in record.errors.iter_mut().flatten() {
            *error = error.clone() * symbolica::domains::float::Float::with_val(error.prec(), factor as f64);
        }
        while record.verified_digits > 0 && pp_hj::cache::v2::validate_accuracy(&record).is_err() {
            record.verified_digits -= 1;
        }
        if record.verified_digits >= standard {
            break record;
        }
        factor >>= 2;
    };
    println!("errors x{factor}: {} verified digits (standard {standard}, honest {})", record.verified_digits, honest.verified_digits);
    let degraded = root.join("degraded");
    grids::grown::merge_qcd(&degraded, System::TwoLoop, mass, &[record]).unwrap();
    let (s, z) = (1002.0f64 * 1002.0, (7.0 + 66.0 * 6.0) / 1400.0);
    let t = -z * (s - 125.0 * 125.0);
    let terms = [NamedTerm::parse("2Re(ybqcd bottom*)").unwrap()];
    let evaluate = |grown: Option<&std::path::Path>, precision: f64| {
        let mut builder = Calculator::builder()
            .qcd_options(QcdOptions { nf: 4, ..QcdOptions::default() })
            .qcd_bank(&bank)
            .precision_target(precision);
        if let Some(grown) = grown {
            builder = builder.grown_dir(grown);
        }
        let calculator = builder.build().unwrap();
        let points = calculator.invariants(vec![s], vec![t]).unwrap();
        calculator
            .evaluate_subprocess_detailed(Subprocess::GgHg, &terms, &points, AlphaS::Reference, RenormalisationScale::Reference, HelicitySelection::Summed)
            .unwrap()
    };
    let official = evaluate(None, 1.0);
    let loose = evaluate(Some(&degraded), 1.0);
    let (e_official, e_grown) = (official.relative_errors[0][0], loose.relative_errors[0][0]);
    println!("relative errors: official {e_official:.3e}, from the degraded grown record {e_grown:.3e}");
    assert!(e_grown > 10.0 * e_official, "the degraded record must be visibly worse");
    // a target between the two: the grown record would miss it, the official banks meet it
    let precision = (e_official * e_grown).sqrt();
    let strict = evaluate(Some(&degraded), precision);
    assert!(strict.met[0], "{:?}", strict.relative_errors);
    // the official banks' result at that target, bit for bit
    let alone = evaluate(None, precision);
    assert_eq!(strict.values[0][0].to_bits(), alone.values[0][0].to_bits());
    assert_eq!(strict.errors[0][0].to_bits(), alone.errors[0][0].to_bits());

    // the form factors, the finite remainder and the pole check of the piece keep the same
    // guarantee, form factor by form factor and pole by pole
    use pp_hj::Contribution;
    use pp_hj::calculator::QcdFormFactorEvaluation;
    let build = |grown: Option<&std::path::Path>| {
        let mut builder =
            Calculator::builder().qcd_options(QcdOptions { nf: 4, ..QcdOptions::default() }).qcd_bank(&bank).precision_target(1.0);
        if let Some(grown) = grown {
            builder = builder.grown_dir(grown);
        }
        builder.build().unwrap()
    };
    let (alone, mut served) = (build(None), build(Some(&degraded)));
    let piece = Contribution::BottomTwoLoopQcd;
    let amplitudes = |calculator: &Calculator, remainder: bool| {
        let points = calculator.invariants(vec![s], vec![t]).unwrap();
        let evaluation = if remainder {
            calculator.qcd_finite_remainder(piece, Subprocess::GgHg, &points, false)
        } else {
            calculator.qcd_form_factors(piece, Subprocess::GgHg, &points, 0, false)
        };
        evaluation.unwrap()
    };
    let poles = |calculator: &Calculator| {
        let points = calculator.invariants(vec![s], vec![t]).unwrap();
        calculator.qcd_pole_check(piece, Subprocess::GgHg, &points).unwrap().relative[0]
    };
    // the largest error of the form factors relative to the largest form factor
    let worst = |e: &QcdFormFactorEvaluation| {
        assert!(e.failures[0].is_none(), "{:?}", e.failures);
        let scale = e.values[0].iter().map(|v| v.re.hypot(v.im)).fold(0.0, f64::max);
        e.errors[0].iter().fold(0.0f64, |m, &x| m.max(x / scale))
    };
    for remainder in [false, true] {
        let what = if remainder { "finite remainder" } else { "form factors" };
        served.set_precision_target(1.0).unwrap();
        let (official, loose) = (amplitudes(&alone, remainder), amplitudes(&served, remainder));
        let (a, g) = (worst(&official), worst(&loose));
        println!("{what}: official {a:.3e}, from the degraded grown record {g:.3e}");
        assert!(g > 10.0 * a, "{what}: the degraded record must be visibly worse");
        let precision = (a * g).sqrt();
        served.set_precision_target(precision).unwrap();
        let strict = amplitudes(&served, remainder);
        assert!(worst(&strict) <= precision, "{what}: {:e} > {precision:e}", worst(&strict));
    }
    served.set_precision_target(1.0).unwrap();
    let (official, loose) = (poles(&alone), poles(&served));
    let (a, g) = (official[0].max(official[1]), loose[0].max(loose[1]));
    println!("pole check: official {official:?}, from the degraded grown record {loose:?}");
    if g > 10.0 * a {
        let precision = (a * g).sqrt();
        served.set_precision_target(precision).unwrap();
        let strict = poles(&served);
        assert!(strict[0].max(strict[1]) <= precision, "pole check: {strict:?} against {precision:e}");
    }
    std::fs::remove_dir_all(&root).ok();
}

/// Growth through complex kinematics: the two-loop top masters at (346.5 GeV, z = 0.0051), in
/// the sliver next to the top threshold that no record of the grid shares, are transported
/// through complex kinematics and kept (their errors, about 3e7 times the official accuracy
/// after the threshold, are not held to the excess cap: the official banks' alternative in
/// that cell goes through complex kinematics too), with a provenance naming the bridge; a
/// later target of that cell, (346.4 GeV, z = 0.0049), then starts from the grown record on a
/// real path (5 charts instead of 28) and agrees with the official banks' value (through
/// complex kinematics) within the errors.
#[test]
#[ignore = "needs the full QCD grid ($PP_HJ_CACHE_DIR/qcd); a few minutes"]
fn growth_keeps_vectors_served_through_complex_kinematics() {
    let root = scratch("complex");
    let request = |root_s: (i64, i64), z: (i64, i64)| {
        let root_s = Rational::from(root_s);
        let s = &root_s * &root_s;
        let t = -(&Rational::from(z) * &(&s - &grid_mh2()));
        let m2 = Mass::Top.mass_squared();
        VectorRequest { system: System::TwoLoop, mass: Mass::Top, point: [Mass::Top.pp4(), &s / &m2, &t / &m2] }
    };
    let (first, second) = (request((3465, 10), (51, 10000)), request((3464, 10), (49, 10000)));
    let grower = |layer: &PathBuf, rule: GrowthRule| {
        MasterEngine::new(
            EngineOptions {
                grown: vec![layer.clone()],
                growth: Some(GrowthOptions { layer: layer.clone(), rule }),
                ..EngineOptions::default()
            },
            Arc::new(KernelTransport::default()),
        )
    };
    let layer = root.join("grown");
    let engine = grower(&layer, GrowthRule::default());
    let served = engine.vector(&first).unwrap();
    let VectorOrigin::Transported { complex, charts, .. } = &served.origin else { panic!("{:?}", served.origin) };
    let statistics = engine.growth_statistics().unwrap();
    println!("first: {} charts through {complex:?}; growth {statistics:?}", charts.charts);
    assert!(!complex.is_empty(), "the target lies in a cell without a record");
    assert_eq!((statistics.offered, statistics.kept), (1, 1), "{statistics:?}");
    engine.flush_growth().unwrap();
    let record = BankFile::open(&grids::grown::qcd_path(&layer, System::TwoLoop, Mass::Top)).unwrap().record(0).unwrap();
    assert!(record.provenance.contains("through complex kinematics around s - 4 = 0"), "{}", record.provenance);
    let reader = MasterEngine::new(EngineOptions { grown: vec![layer.clone()], ..EngineOptions::default() }, Arc::new(KernelTransport::default()));
    let near = reader.vector(&second).unwrap();
    let VectorOrigin::Transported { complex, charts, .. } = &near.origin else { panic!("{:?}", near.origin) };
    println!("second: {} charts, from a grown record: {}, through {complex:?}", charts.charts, near.grown);
    assert!(near.grown && complex.is_empty());
    let official = reader.vector_official(&second).unwrap();
    let VectorOrigin::Transported { complex, charts, .. } = &official.origin else { panic!("{:?}", official.origin) };
    println!("second, official banks only: {} charts through {complex:?}", charts.charts);
    assert!(!complex.is_empty());
    let mut worst = 0f64;
    for (i, (a, b)) in near.vector.values.iter().zip(&official.vector.values).enumerate() {
        for k in 0..a.len() {
            let difference = (a[k].re.to_f64() - b[k].re.to_f64()).hypot(a[k].im.to_f64() - b[k].im.to_f64());
            let bound = near.vector.errors[i][k] + official.vector.errors[i][k];
            let scale = a[k].re.to_f64().hypot(a[k].im.to_f64()).max(1e-300);
            assert!(difference <= bound + 4.0 * f64::EPSILON * scale, "master {i}, order {k}: {difference:e} > {bound:e}");
            worst = worst.max(difference / bound.max(f64::MIN_POSITIVE));
        }
    }
    println!("largest difference / error bound: {worst:.2e}");
    std::fs::remove_dir_all(&root).ok();
}

/// Gemini's cases of the guarantee on the full grid: a grown top record at (2959.57 GeV,
/// z = 0.068417), and targets 5e-14 away in `s`, which snap onto it.
/// 1. `2Re(qcd2lt top*)` and `2Re(ybqcd bottom*)` in one call at 1e-11 and 1e-14: the top
///    term is served the official value (met), although the bottom term misses either way.
/// 2. The form factors and the finite remainder of `ytqcd` at 1e-13 and its pole check at
///    1e-15 keep the requested precision (from the grown record they missed it by up to
///    5e5 times).
#[test]
#[ignore = "needs the full QCD grid ($PP_HJ_CACHE_DIR/qcd); a few minutes"]
fn the_guarantee_holds_term_by_term_and_for_form_factors() {
    use pp_hj::Contribution;
    use pp_hj::calculator::{Calculator, NamedTerm, QcdFormFactorEvaluation};
    use pp_hj::matrix_element::{AlphaS, HelicitySelection};
    use pp_hj::qcd::{QcdOptions, RenormalisationScale, Subprocess};
    let root = scratch("guarantee");
    let layer = root.join("grown");
    let (s0, t) = (8759065.305603493f64, -598197.1319155149f64);
    let nf4 = || QcdOptions { nf: 4, ..QcdOptions::default() };
    let top = [NamedTerm::parse("2Re(qcd2lt top*)").unwrap()];
    let evaluate = |calculator: &Calculator, s: f64, terms: &[NamedTerm]| {
        let points = calculator.invariants(vec![s], vec![t]).unwrap();
        calculator
            .evaluate_subprocess_detailed(Subprocess::GgHg, terms, &points, AlphaS::Reference, RenormalisationScale::Reference, HelicitySelection::Summed)
            .unwrap()
    };
    // the grown record
    let grower = Calculator::builder().qcd_options(nf4()).grown_dir(&layer).grow_grid(true).threads(8).build().unwrap();
    evaluate(&grower, s0, &top);
    let saved = grower.save_grid().unwrap();
    assert!(saved.growth.as_ref().is_some_and(|g| g.kept >= 1), "{:?}", saved.growth);
    let build = |grown: bool, precision: f64| {
        let mut builder = Calculator::builder().qcd_options(nf4()).precision_target(precision).threads(8);
        if grown {
            builder = builder.grown_dir(&layer);
        }
        builder.build().unwrap()
    };
    let s = s0 * (1.0 + 5e-14);
    // 1. term by term
    let both = [top[0].clone(), NamedTerm::parse("2Re(ybqcd bottom*)").unwrap()];
    for precision in [1e-11, 1e-14] {
        let official = evaluate(&build(false, precision), s, &both);
        let served = evaluate(&build(true, precision), s, &both);
        println!(
            "{precision:e}: top {:.3e} (official {:.3e}), bottom {:.3e} (official {:.3e})",
            served.relative_errors[0][0], official.relative_errors[0][0], served.relative_errors[1][0], official.relative_errors[1][0]
        );
        assert!(official.term_met[0][0] && served.term_met[0][0], "{:?}", served.relative_errors);
        assert_eq!(served.values[0][0].to_bits(), official.values[0][0].to_bits());
        assert!(served.relative_errors[1][0] <= official.relative_errors[1][0].max(precision));
    }
    // 2. form factors, finite remainder, pole check
    let piece = Contribution::TopTwoLoopQcd;
    let worst = |e: &QcdFormFactorEvaluation| {
        assert!(e.failures[0].is_none(), "{:?}", e.failures);
        let scale = e.values[0].iter().map(|v| v.re.hypot(v.im)).fold(0.0, f64::max);
        e.errors[0].iter().fold(0.0f64, |m, &x| m.max(x / scale))
    };
    let precision = 1e-13;
    let served = build(true, precision);
    let points = served.invariants(vec![s], vec![t]).unwrap();
    let form_factors = served.qcd_form_factors(piece, Subprocess::GgHg, &points, 0, false).unwrap();
    let remainder = served.qcd_finite_remainder(piece, Subprocess::GgHg, &points, false).unwrap();
    println!("form factors {:.3e}, finite remainder {:.3e} at {precision:e}", worst(&form_factors), worst(&remainder));
    assert!(worst(&form_factors) <= precision && worst(&remainder) <= precision);
    let served = build(true, 1e-15);
    let points = served.invariants(vec![s], vec![t]).unwrap();
    let poles = served.qcd_pole_check(piece, Subprocess::GgHg, &points).unwrap().relative[0];
    println!("pole check {poles:?} at 1e-15");
    assert!(poles[0] <= 1e-15 && poles[1] <= 1e-15);
    std::fs::remove_dir_all(&root).ok();
}
