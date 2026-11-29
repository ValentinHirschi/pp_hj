//! The form-factor interface: precision ladder against an MPFR reference, honest error
//! estimates, pole structure of the two-loop pieces, and the plugin's returned values
//! against the old worker at the validation point.

use std::collections::HashMap;
use std::io::Read;

use pp_hj::qcd_amplitude::coefficients::{AmplitudeSet, CompiledAmplitude, CounterTermSettings, QcdPiece, QcdPoint};
use pp_hj::qcd_amplitude::data::DiffExpVectorRecord;
use pp_hj::qcd_amplitude::form_factors::{QcdFormFactorEvaluator, QcdFormFactors, QcdRequest, masters_from_vectors};
use pp_hj::qcd_amplitude::masters::{DiffExpVector, MasterRules, MasterValues};
use pp_hj::symbolica::domains::float::{Float, RealLike, SingleFloat};
use pp_hj::symbolica::domains::rational::Rational;
use pp_hj::symbolica::domains::float::FloatLike;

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
    let (t1, t2) = (load("cache_1L_423f.json.gz"), load("cache_2L_423f.json.gz"));
    let (b1, b2) = (load("cache_1L_2d6b.json.gz"), load("cache_2L_2d6b.json.gz"));
    let (mt, mb) = (rational(MT), rational(MB));
    let point = QcdPoint {
        s: rational("1000000"),
        t: rational(T_VALIDATION),
        mh2: rational("15625"),
        mt2: &mt * &mt,
        mb2: &mb * &mb,
    };
    let all = masters_from_vectors(&rules, (Some(&t1), Some(&t2)), (Some(&b1), Some(&b2)), &point.mt2, &point.mb2).unwrap();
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
            // what a consumer of eps^-2..eps^0 and L^0..L^2 drops vanishes
            assert!(f.dropped(-2, 2) < 1e-25, "{set:?} {piece:?}: dropped {}", f.dropped(-2, 2));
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

/// Dimensional analysis: scaling every dimensionful input by `lambda` (masses and `mu` by
/// `lambda`, invariants by `lambda^2`) must scale each form factor by `lambda^d` at fixed
/// `ln(mu^2)` shifted by `ln lambda^2`. The two-mass pieces `ytmb`, `ybmt` of the old code
/// (He masters normalised by the Higgs-coupled loop mass, amplitude written with
/// `(mu^2)^(2 eps)` in GeV) fail this by `2 P ln lambda^2`, `P` the `1/eps` pole of the He
/// block; with He masters in GeV units, `He_GeV = He * (m^2)^(-2 eps)`, they pass. The
/// plugin-equivalent output reproduces the old code (see the chain tests); this test
/// records the finding.
#[test]
fn dimensional_analysis_of_the_pieces() {
    let (masters, point) = validation_masters(256);
    let lambda2 = Rational::from(4); // lambda = 2
    let scaled = QcdPoint {
        s: &point.s * &lambda2,
        t: &point.t * &lambda2,
        mh2: &point.mh2 * &lambda2,
        mt2: &point.mt2 * &lambda2,
        mb2: &point.mb2 * &lambda2,
    };
    let p = Float::new(256);
    let ln4 = pp_hj::symbolica::domains::float::Real::log(&p.from_i64(4));
    // He masters in GeV units (HeNormalisation::Absolute) at a point
    let rules = MasterRules::shared().unwrap();
    let gev = |m: &MasterValues<Float>, pt: &QcdPoint| -> MasterValues<Float> {
        let mut out = m.clone();
        out.extend(
            MasterValues::he_with(m, m, &pt.mt2, &pt.mb2, rules.he_factors(), pp_hj::qcd_amplitude::masters::HeNormalisation::Absolute)
                .unwrap(),
        );
        out
    };
    let settings = CounterTermSettings::default();
    let mut results = Vec::new();
    for set in AmplitudeSet::ALL {
        let amp1 = CompiledAmplitude::shared(set, 1).unwrap();
        // the dimension of the form factors from the one-loop piece
        let a = amp1.evaluate(QcdPiece::Top, &point, &masters, &settings, &p).unwrap();
        let b = amp1.evaluate(QcdPiece::Top, &scaled, &masters, &settings, &p).unwrap();
        for piece in QcdPiece::ALL {
            let amp = CompiledAmplitude::shared(set, piece.loops()).unwrap();
            for (convention, m0, m1) in [
                ("as the old code", masters.clone(), masters.clone()),
                ("He in GeV units", gev(&masters, &point), gev(&masters, &scaled)),
            ] {
                if convention == "He in GeV units" && !matches!(piece, QcdPiece::TopBottomBubble | QcdPiece::BottomTopBubble) {
                    continue;
                }
                let f0 = amp.evaluate(piece, &point, &m0, &settings, &p).unwrap();
                let f1 = amp.evaluate(piece, &scaled, &m1, &settings, &p).unwrap();
                let mut worst = 0.0f64;
                for i in 0..set.form_factors() {
                    // dimension: ratio of the one-loop eps^0 coefficients
                    let r = {
                        let x = a.values[i].get(0, 0).unwrap();
                        let y = b.values[i].get(0, 0).unwrap();
                        (y.re.to_f64().hypot(y.im.to_f64())) / (x.re.to_f64().hypot(x.im.to_f64()))
                    };
                    let shifted = f1.values[i].shift_log(&ln4);
                    let mut scale = 0.0f64;
                    let mut diff = 0.0f64;
                    for k in 0..f0.values[i].c.len() {
                        for n in 0..f0.values[i].c[k].len() {
                            let order = f0.values[i].lo + k as i32;
                            let x = f0.values[i].get(order, n).unwrap();
                            let (yr, yi) = shifted.get(order, n).map_or((0.0, 0.0), |y| (y.re.to_f64(), y.im.to_f64()));
                            let (xr, xi) = (x.re.to_f64() * r, x.im.to_f64() * r);
                            scale = scale.max(xr.hypot(xi));
                            diff = diff.max((yr - xr).hypot(yi - xi));
                        }
                    }
                    if scale > 0.0 {
                        worst = worst.max(diff / scale);
                    }
                }
                eprintln!("{set:?} {} ({convention}): scaling violation {worst:.1e}", piece.plugin_name());
                if convention == "He in GeV units" {
                    // size of the change of normalisation at the point itself (eps^0, mu = mH)
                    let old = amp.evaluate(piece, &point, &masters, &settings, &p).unwrap();
                    let mut change = 0.0f64;
                    for i in 0..set.form_factors() {
                        let l = pp_hj::symbolica::domains::float::Real::log(&p.from_rational(&point.mh2));
                        let (a, b) = (old.values[i].shift_log(&l), f0.values[i].shift_log(&l));
                        let x = a.get(0, 0).unwrap();
                        let y = b.get(0, 0).unwrap();
                        let d = (x.re.to_f64() - y.re.to_f64()).hypot(x.im.to_f64() - y.im.to_f64());
                        change = change.max(d / x.re.to_f64().hypot(x.im.to_f64()).max(1e-300));
                    }
                    eprintln!("  eps^0 at mu = mH: |absolute - old| / |old| = {change:.2e}");
                }
                results.push((set, piece, convention, worst));
            }
        }
    }
    for (set, piece, convention, worst) in results {
        let expected_to_fail = convention == "as the old code"
            && matches!(piece, QcdPiece::TopBottomBubble | QcdPiece::BottomTopBubble)
            && set != AmplitudeSet::Gghg;
        if !expected_to_fail {
            assert!(worst < 1e-20, "{set:?} {piece:?} {convention}: {worst}");
        }
    }
}
