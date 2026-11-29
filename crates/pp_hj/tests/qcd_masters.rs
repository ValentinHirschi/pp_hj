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
