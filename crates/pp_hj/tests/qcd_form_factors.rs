//! The form-factor interface: precision ladder against an MPFR reference, honest error
//! estimates, pole structure of the two-loop pieces, and the plugin's returned values
//! against the old worker at the validation point.

use std::collections::HashMap;
use std::io::Read;

use pp_hj::qcd_amplitude::coefficients::{AmplitudeSet, CompiledAmplitude, CounterTermSettings, QcdPiece, QcdPoint};
use pp_hj::qcd_amplitude::data::DiffExpVectorRecord;
use pp_hj::qcd_amplitude::form_factors::{QcdFormFactorEvaluator, QcdFormFactors, QcdRequest};
use pp_hj::qcd_amplitude::labels::MassLabel;
use pp_hj::qcd_amplitude::masters::{DiffExpVector, MasterRules, MasterValues};
use pp_hj::symbolica::domains::float::{Float, RealLike, SingleFloat};
use pp_hj::symbolica::domains::rational::Rational;

fn read<T: serde::de::DeserializeOwned>(name: &str) -> T {
    let path = format!("{}/tests/qcd_data/{name}", env!("CARGO_MANIFEST_DIR"));
    let bytes = std::fs::read(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut text = String::new();
    flate2::read::GzDecoder::new(&bytes[..]).read_to_string(&mut text).unwrap();
    serde_json::from_str(&text).unwrap()
}

fn rational(text: &str) -> Rational {
    pp_hj::cache::parse_rational(text).unwrap()
}

const T_VALIDATION: &str = "-14787629229964563/50000000000";
const MT: &str = "17305469999999999/100000000000000";
const MB: &str = "42000000000000001/10000000000000000";

/// Masters of the validation point (top and bottom, He) in MPFR.
fn validation_masters(bits: u32) -> (MasterValues<Float>, QcdPoint) {
    let p = Float::new(bits);
    let rules = MasterRules::shared().unwrap();
    let load = |name: &str| DiffExpVector::from_record(&read::<DiffExpVectorRecord>(name), &p).unwrap();
    let mut top = rules.one_loop(&load("cache_1L_423f.json.gz"), MassLabel::Top).unwrap();
    top.extend(rules.two_loop(&load("cache_2L_423f.json.gz"), MassLabel::Top).unwrap());
    let mut bottom = rules.one_loop(&load("cache_1L_2d6b.json.gz"), MassLabel::Bottom).unwrap();
    bottom.extend(rules.two_loop(&load("cache_2L_2d6b.json.gz"), MassLabel::Bottom).unwrap());
    let (mt, mb) = (rational(MT), rational(MB));
    let point = QcdPoint {
        s: rational("1000000"),
        t: rational(T_VALIDATION),
        mh2: rational("15625"),
        mt2: &mt * &mt,
        mb2: &mb * &mb,
    };
    let he = MasterValues::he(&top, &bottom, &point.mt2, &point.mb2, rules.he_factors()).unwrap();
    let mut all = top;
    all.extend(bottom);
    all.extend(he);
    (all, point)
}

fn scale(f: &QcdFormFactors, ff: usize) -> f64 {
    let mut s = 0.0f64;
    for rows in &f.coefficients {
        for row in rows {
            s = s.max(row[ff].re.hypot(row[ff].im));
        }
    }
    s
}

#[test]
fn ladder_meets_the_target_and_its_errors_cover_the_mpfr_reference() {
    let (masters, point) = validation_masters(400);
    let evaluator = QcdFormFactorEvaluator;
    let request = QcdRequest {
        target: 1e-12,
        ..QcdRequest::default()
    };
    for set in AmplitudeSet::ALL {
        for piece in QcdPiece::ALL {
            let f = evaluator.evaluate(set, piece, &point, &masters, &request).unwrap();
            // reference: the same chain at 400 bits, without the ladder
            let amp = CompiledAmplitude::shared(set, piece.loops()).unwrap();
            let p = Float::new(400);
            let r = amp.evaluate(piece, &point, &masters, &CounterTermSettings::default(), &p).unwrap();
            let shift = pp_hj::symbolica::domains::float::Real::log(&p.from_rational(&point.mh2));
            let mut worst_ratio = 0.0f64;
            let mut worst_rel = 0.0f64;
            for (i, series) in r.values.iter().enumerate() {
                let shifted = series.shift_log(&shift);
                let s = scale(&f, i);
                for (k, rows) in f.coefficients.iter().enumerate() {
                    let order = f.leading_order + k as i32;
                    for (n, row) in rows.iter().enumerate() {
                        let (zr, zi) = shifted.get(order, n).map_or((0.0, 0.0), |z| (z.re.to_f64(), z.im.to_f64()));
                        let d = (row[i].re - zr).hypot(row[i].im - zi);
                        // rounding part of the error estimate must cover the difference
                        let rounding = f.errors[k][n][i] - f.master_errors[k][n][i];
                        if d > 1e-300 {
                            worst_ratio = worst_ratio.max(d / rounding.max(1e-300).max(1e-17 * s));
                        }
                        if s > 0.0 {
                            worst_rel = worst_rel.max(d / s);
                        }
                    }
                }
            }
            eprintln!(
                "{set:?} {}: {:?}, difference/scale {worst_rel:.1e}, difference/estimate {worst_ratio:.2}, master-error/scale {:.1e}",
                piece.plugin_name(),
                f.arithmetic,
                f.relative_error()
            );
            assert!(worst_rel < 1e-12, "{set:?} {piece:?}: {worst_rel}");
            assert!(worst_ratio <= 1.0, "{set:?} {piece:?}: error estimate too small ({worst_ratio})");
        }
    }
}

#[test]
fn two_loop_poles_have_the_expected_structure() {
    let (masters, point) = validation_masters(400);
    let evaluator = QcdFormFactorEvaluator;
    let request = QcdRequest::default();
    for set in AmplitudeSet::ALL {
        for piece in [
            QcdPiece::TopQcd,
            QcdPiece::TopTopBubble,
            QcdPiece::TopBottomBubble,
            QcdPiece::BottomQcd,
            QcdPiece::BottomBottomBubble,
            QcdPiece::BottomTopBubble,
        ] {
            let f = evaluator.evaluate(set, piece, &point, &masters, &request).unwrap();
            assert_eq!(f.leading_order, -3);
            for i in 0..set.form_factors() {
                let s = scale(&f, i);
                // eps^-3 vanishes for every piece; the bubble pieces have no poles at all
                let mut max_pole = 0.0f64;
                let last_pole = if matches!(piece, QcdPiece::TopQcd | QcdPiece::BottomQcd) { -3 } else { -1 };
                for order in -3..=last_pole {
                    let k = (order - f.leading_order) as usize;
                    for row in &f.coefficients[k] {
                        max_pole = max_pole.max(row[i].re.hypot(row[i].im));
                    }
                }
                eprintln!("{set:?} {} FF{}: poles up to eps^{last_pole} / scale {:.1e}", piece.plugin_name(), i + 1, max_pole / s.max(1e-300));
                assert!(max_pole <= 1e-15 * s, "{set:?} {piece:?} FF{}: {max_pole} vs {s}", i + 1);
            }
        }
    }
}

#[derive(serde::Deserialize)]
struct OracleProcess {
    amplitude: String,
    s: String,
    t: String,
    form_factors: HashMap<String, HashMap<String, HashMap<String, Vec<[f64; 2]>>>>,
}

#[derive(serde::Deserialize)]
struct OracleFixture {
    inputs: HashMap<String, String>,
    processes: Vec<OracleProcess>,
}

#[test]
fn plugin_values_match_the_old_worker() {
    let (masters, base) = validation_masters(256);
    let fixture: OracleFixture = read("oracle_validation_topbottom.json.gz");
    let yt: f64 = fixture.inputs["yt"].parse().unwrap();
    let yb: f64 = fixture.inputs["yb"].parse().unwrap();
    let evaluator = QcdFormFactorEvaluator;
    let mut worst = 0.0f64;
    for proc in &fixture.processes {
        let set = match proc.amplitude.as_str() {
            "gghg" => AmplitudeSet::Gghg,
            "qqhg1" => AmplitudeSet::Qqhg1,
            _ => AmplitudeSet::Qqhg2,
        };
        let point = QcdPoint {
            s: rational(&proc.s),
            t: rational(&proc.t),
            ..base.clone()
        };
        let m = if point.t != base.t { masters.swap_tu() } else { masters.clone() };
        for piece in QcdPiece::ALL {
            let f = evaluator.evaluate(set, piece, &point, &m, &QcdRequest::default()).unwrap();
            let name = piece.plugin_name();
            let reference = &proc.form_factors[if piece.loops() == 1 { "one_loop" } else { "two_loop" }][name];
            let y = if name.starts_with("yt") { yt } else { yb };
            let mut s = 0.0f64;
            for v in reference.values() {
                for z in v {
                    s = s.max(z[0].hypot(z[1]));
                }
            }
            for (order, values) in reference {
                let ours = f.plugin_values(order.parse().unwrap(), 125.0, 15625.0, y).unwrap();
                for (z, r) in ours.iter().zip(values) {
                    worst = worst.max((z.re - r[0]).hypot(z.im - r[1]) / s.max(1e-300));
                }
            }
        }
    }
    eprintln!("plugin values against the old worker: worst |difference|/scale {worst:.1e}");
    assert!(worst < 1e-11, "{worst}");
}
