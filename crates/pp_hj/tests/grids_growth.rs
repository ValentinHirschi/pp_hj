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
    let source = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/cache/qcd/qcd-2l-top.pphj");
    let bank = BankFile::open(&source).unwrap();
    let output = directory.join("official").join("qcd-2l-top.pphj");
    std::fs::create_dir_all(output.parent().unwrap()).unwrap();
    assert_eq!(write_subset(&bank, &[grid_point(Mass::Top, 999, 6)], &output).unwrap(), 1);
    output
}

/// The target at `sqrt(s)` (a decimal, GeV) and the angle of index `m`.
fn target(sqrt_s: (i64, i64), m: i64) -> VectorRequest {
    let mass = Mass::Top;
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
