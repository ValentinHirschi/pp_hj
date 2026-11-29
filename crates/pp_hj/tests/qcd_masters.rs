//! Evaluator #1 against the old code's processed master values (check C3).

use std::io::Read;

use pp_hj::qcd_amplitude::data::{DiffExpVectorRecord, MasterValuesRecord};
use pp_hj::qcd_amplitude::labels::MassLabel;
use pp_hj::qcd_amplitude::masters::{DiffExpVector, MasterRules, parse_ms};
use pp_hj::qcd_amplitude::numeric::QcdReal;
use pp_hj::symbolica::domains::float::{Complex, Float, RealLike};

fn read<T: serde::de::DeserializeOwned>(name: &str) -> T {
    let path = format!("{}/tests/qcd_data/{name}", env!("CARGO_MANIFEST_DIR"));
    let bytes = std::fs::read(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut text = String::new();
    flate2::read::GzDecoder::new(&bytes[..]).read_to_string(&mut text).unwrap();
    serde_json::from_str(&text).unwrap()
}

fn compare(processed: &str, one: &str, two: Option<&str>) -> (f64, usize) {
    let rules = MasterRules::shared().expect("rules");
    let p = Float::new(256);
    let v1: DiffExpVectorRecord = read(one);
    let mut ours = rules.one_loop(&DiffExpVector::from_record(&v1, &p).unwrap(), MassLabel::Top).unwrap();
    if let Some(two) = two {
        let v2: DiffExpVectorRecord = read(two);
        ours.extend(rules.two_loop(&DiffExpVector::from_record(&v2, &p).unwrap(), MassLabel::Top).unwrap());
    }
    let reference: MasterValuesRecord = read(processed);
    let mut worst = 0.0f64;
    let mut count = 0;
    for (label, re, im) in &reference.values {
        let (l, k) = parse_ms(label).unwrap();
        let value = ours.get(&l, k).unwrap_or_else(|| panic!("missing {label}"));
        let r = Complex::new(Float::parse_decimal(&p, re).unwrap(), Float::parse_decimal(&p, im).unwrap());
        let diff = value.clone() - r.clone();
        let d = diff.re.to_f64().hypot(diff.im.to_f64());
        let scale = r.re.to_f64().hypot(r.im.to_f64()).max(1e-30);
        // absolute agreement relative to the size of the value (exact zeros: absolute)
        let rel = d / scale.max(1.0);
        if rel > 1e-30 {
            eprintln!("{label}: ours {:?} reference {re} {im} rel {rel:e}", (value.re.to_f64(), value.im.to_f64()));
        }
        worst = worst.max(rel);
        count += 1;
    }
    (worst, count)
}

#[test]
fn one_loop_masters_reproduce_the_old_processing() {
    let (worst, n) = compare("o2_processed_eaa4_1l.json.gz", "o2_1L_c2806cc1.json.gz", None);
    eprintln!("one loop: {n} values, worst {worst:e}");
    assert!(n == 324);
    assert!(worst < 1e-40, "{worst}");
}

#[test]
fn two_loop_masters_reproduce_the_old_processing() {
    for (processed, one, two) in [
        ("o2_processed_84da.json.gz", "o2_1L_63632776.json.gz", "o2_2L_63632776.json.gz"),
        ("o2_processed_eaa4_2l.json.gz", "o2_1L_c2806cc1.json.gz", "o2_2L_c2806cc1.json.gz"),
    ] {
        let (worst, n) = compare(processed, one, Some(two));
        eprintln!("{processed}: {n} values, worst {worst:e}");
        assert!(worst < 1e-30, "{worst}");
    }
}

/// Evaluator #1 against the old processing code run as an oracle on boundary-grid records
/// (MS values at 45 digits): the top normalisation above the 2 mt threshold and the
/// bottom normalisation (all thresholds open) are shipped; with
/// `PP_HJ_QCD_ORACLE_DIR` set to a directory of converted oracle records
/// (`grid_{1L,2L}_<tag>.json`, `ms_<tag>.json`), every record there is checked too.
#[test]
fn masters_reproduce_the_old_processing_on_grid_records() {
    let mut cases: Vec<(String, Box<dyn Fn(&str) -> String>)> = Vec::new();
    for tag in ["top_1002_0", "bottom_129_0"] {
        cases.push((tag.to_string(), Box::new(|k: &str| format!("oracle_{k}.json.gz"))));
    }
    let external = std::env::var("PP_HJ_QCD_ORACLE_DIR").ok();
    if let Some(dir) = &external {
        for entry in std::fs::read_dir(dir).unwrap() {
            let name = entry.unwrap().file_name().into_string().unwrap();
            if let Some(tag) = name.strip_prefix("ms_").and_then(|n| n.strip_suffix(".json")) {
                let dir = dir.clone();
                cases.push((format!("{tag} (external)"), Box::new(move |k: &str| format!("{dir}/{k}.json"))));
            }
        }
    }
    let rules = MasterRules::shared().unwrap();
    let p = Float::new(256);
    for (tag, path) in &cases {
        let t = tag.trim_end_matches(" (external)");
        let load = |k: &str| -> String {
            let name = path(&format!("{k}_{t}"));
            if name.starts_with('/') {
                std::fs::read_to_string(&name).unwrap()
            } else {
                let bytes = std::fs::read(format!("{}/tests/qcd_data/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap();
                let mut text = String::new();
                flate2::read::GzDecoder::new(&bytes[..]).read_to_string(&mut text).unwrap();
                text
            }
        };
        let mass = if t.starts_with("top") { MassLabel::Top } else { MassLabel::Bottom };
        let v1: DiffExpVectorRecord = serde_json::from_str(&load("grid_1L")).unwrap();
        let v2: DiffExpVectorRecord = serde_json::from_str(&load("grid_2L")).unwrap();
        let mut ours = rules.one_loop(&DiffExpVector::from_record(&v1, &p).unwrap(), mass).unwrap();
        ours.extend(rules.two_loop(&DiffExpVector::from_record(&v2, &p).unwrap(), mass).unwrap());
        let reference: MasterValuesRecord = serde_json::from_str(&load("ms")).unwrap();
        let mut worst = 0.0f64;
        for (label, re, im) in &reference.values {
            let (l, k) = parse_ms(label).unwrap();
            let value = ours.get(&l, k).unwrap_or_else(|| panic!("missing {label}"));
            let r = Complex::new(Float::parse_decimal(&p, re).unwrap(), Float::parse_decimal(&p, im).unwrap());
            let diff = value.clone() - r.clone();
            let d = diff.re.to_f64().hypot(diff.im.to_f64());
            let scale = r.re.to_f64().hypot(r.im.to_f64()).max(1.0);
            worst = worst.max(d / scale);
        }
        eprintln!("{tag}: {} values, worst {worst:e}", reference.values.len());
        assert!(worst < 1e-40, "{tag}: {worst}");
    }
}

/// The grid is symmetric in the angle (`z -> 1 - z` exchanges t and u): the masters of the
/// record at u, relabelled, equal those of the record at t (to the accuracy of the grid).
#[test]
fn grid_angle_pairs_are_related_by_relabelling() {
    let rules = MasterRules::shared().unwrap();
    let p = Float::new(256);
    let mut pairs: Vec<(String, String)> = vec![(
        format!("{}/tests/qcd_data/oracle_grid_1L_top_1002_3.json.gz", env!("CARGO_MANIFEST_DIR")),
        format!("{}/tests/qcd_data/oracle_grid_1L_top_1002_18.json.gz", env!("CARGO_MANIFEST_DIR")),
    )];
    if let Ok(dir) = std::env::var("PP_HJ_QCD_ORACLE_DIR") {
        pairs.push((format!("{dir}/grid_2L_top_1002_3.json"), format!("{dir}/grid_2L_top_1002_18.json")));
    }
    for (a, b) in pairs {
        let load = |name: &str| -> DiffExpVectorRecord {
            let bytes = std::fs::read(name).unwrap();
            let text = if name.ends_with(".gz") {
                let mut t = String::new();
                flate2::read::GzDecoder::new(&bytes[..]).read_to_string(&mut t).unwrap();
                t
            } else {
                String::from_utf8(bytes).unwrap()
            };
            serde_json::from_str(&text).unwrap()
        };
        let (ra, rb) = (load(&a), load(&b));
        let (va, vb) = (DiffExpVector::from_record(&ra, &p).unwrap(), DiffExpVector::from_record(&rb, &p).unwrap());
        // the second point is the first with t and u exchanged
        assert_eq!(&(&va.point[2] - &va.point[0]) - &va.point[1], vb.point[1]);
        let (ma, mb) = if va.values.len() == 14 {
            (rules.one_loop(&va, MassLabel::Top).unwrap(), rules.one_loop(&vb, MassLabel::Top).unwrap())
        } else {
            (rules.two_loop(&va, MassLabel::Top).unwrap(), rules.two_loop(&vb, MassLabel::Top).unwrap())
        };
        let swapped = ma.swap_tu();
        let mut worst = 0.0f64;
        for (label, series) in &mb.values {
            let other = &swapped.values[label];
            for k in 0..6 {
                let d = series[k].clone() - other[k].clone();
                let scale = series[k].re.to_f64().hypot(series[k].im.to_f64()).max(1.0);
                worst = worst.max(d.re.to_f64().hypot(d.im.to_f64()) / scale);
            }
        }
        eprintln!("{} masters: worst {worst:e}", mb.values.len());
        assert!(worst < 1e-20, "{worst}");
    }
}
