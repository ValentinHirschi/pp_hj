//! The form-factor interface at the validation point: precision ladder against an MPFR
//! reference with honest error estimates, pole structure of the two-loop pieces, the
//! plugin's returned values against the old worker, independence of the evaluation units,
//! dimensional analysis, and the two-mass pieces against the vacuum polarisation.

mod qcd_support;

use std::collections::HashMap;

use pp_hj::qcd_amplitude::coefficients::{AmplitudeSet, CompiledAmplitude, CounterTermSettings, QcdPiece, QcdPoint};
use pp_hj::qcd_amplitude::data::DiffExpVectorRecord;
use pp_hj::qcd_amplitude::form_factors::{Arithmetic, QcdFormFactorEvaluator, QcdFormFactors, QcdRequest, masters_from_vectors};
use pp_hj::qcd_amplitude::masters::{DiffExpVector, MasterRules, MasterValues};
use pp_hj::symbolica::domains::float::{Float, RealLike, SingleFloat};
use pp_hj::symbolica::domains::rational::Rational;
use qcd_support::{old_code_he, rational, read, vacuum_polarisation};

const T_VALIDATION: &str = "-14787629229964563/50000000000";
const MT: &str = "17305469999999999/100000000000000";
const MB: &str = "42000000000000001/10000000000000000";

/// Masters of the validation point (top and bottom, He in GeV units) in MPFR.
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
            let mut worst_ratio = 0.0f64;
            let mut worst_rel = 0.0f64;
            for (i, series) in r.values.iter().enumerate() {
                let s = scale(&f, i);
                for (k, rows) in f.coefficients.iter().enumerate() {
                    let order = f.leading_order + k as i32;
                    for (n, row) in rows.iter().enumerate() {
                        let (zr, zi) = series.get(order, n).map_or((0.0, 0.0), |z| (z.re.to_f64(), z.im.to_f64()));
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
                "{set:?} {}: {:?}, difference/scale {worst_rel:.1e}, difference/estimate {worst_ratio:.2}, error/scale {:.1e}, target met {}",
                piece.plugin_name(),
                f.arithmetic,
                f.relative_error(),
                f.target_met
            );
            assert!(worst_rel < 1e-12, "{set:?} {piece:?}: {worst_rel}");
            assert!(worst_ratio <= 1.0, "{set:?} {piece:?}: error estimate too small ({worst_ratio})");
            assert!(f.target_met && f.relative_error() <= request.target, "{set:?} {piece:?}");
        }
    }
}

/// A ladder capped below what the target needs says so: `target_met = false`, with the
/// best values and an honest estimate.
#[test]
fn a_capped_ladder_reports_the_missed_target() {
    let (masters, point) = validation_masters(400);
    let piece = QcdPiece::TopQcd;
    let set = AmplitudeSet::Qqhg1;
    let amp = CompiledAmplitude::shared(set, 2).unwrap();
    let p = Float::new(400);
    let r = amp.evaluate(piece, &point, &masters, &CounterTermSettings::default(), &p).unwrap();
    // Targets below the rounding of the returned binary64 values (`OUTPUT_FLOOR`) are never
    // met, and the ladder does not escalate past double-double to chase them (as the top
    // loop's precision control); the capped escalation itself is tested at grid points
    // that need MPFR (qcd_grid_points.rs).
    for (request, arithmetic) in [
        (QcdRequest { target: 1e-40, max_bits: 106, ..QcdRequest::default() }, Arithmetic::DoubleDouble),
        (QcdRequest { target: 1e-80, max_bits: 212, ..QcdRequest::default() }, Arithmetic::DoubleDouble),
    ] {
        let f = QcdFormFactorEvaluator.evaluate(set, piece, &point, &masters, &request).unwrap();
        assert_eq!(f.arithmetic, arithmetic);
        assert!(!f.target_met, "{request:?}");
        assert!(f.relative_error() > request.target);
        assert!(f.relative_error() >= pp_hj::qcd_amplitude::form_factors::OUTPUT_FLOOR);
        // the estimate still covers the actual error
        for (i, series) in r.values.iter().enumerate() {
            for (k, rows) in f.coefficients.iter().enumerate() {
                for (n, row) in rows.iter().enumerate() {
                    let z = series.get(f.leading_order + k as i32, n).unwrap();
                    let d = (row[i].re - z.re.to_f64()).hypot(row[i].im - z.im.to_f64());
                    // (the coefficients are rounded to binary64)
                    assert!(d <= f.errors[k][n][i].max(1e-15 * scale(&f, i)), "{request:?}: {d} > {}", f.errors[k][n][i]);
                }
            }
        }
    }
    // the default request meets its target
    let f = QcdFormFactorEvaluator.evaluate(set, piece, &point, &masters, &QcdRequest::default()).unwrap();
    assert!(f.target_met);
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
    process: String,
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

/// The plugin's returned values against the old worker (top-bottom mode, mu_R = mH), with
/// the He masters in the old code's normalisation (test-only, [`old_code_he`]).
#[test]
fn plugin_values_match_the_old_worker() {
    let (masters, base) = validation_masters(256);
    let masters = old_code_he(&masters, &base.mt2, &base.mb2);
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
            let mut piece_worst = 0.0f64;
            for (order, values) in reference {
                let ours = f.plugin_values(order.parse().unwrap(), 125.0, 15625.0, y).unwrap();
                for (z, r) in ours.iter().zip(values) {
                    piece_worst = piece_worst.max((z.re - r[0]).hypot(z.im - r[1]) / s.max(1e-300));
                }
            }
            if piece_worst > 1e-13 {
                eprintln!("{} {name}: {piece_worst:.1e}", proc.process);
            }
            worst = worst.max(piece_worst);
        }
    }
    eprintln!("plugin values against the old worker: worst |difference|/scale {worst:.1e}");
    assert!(worst < 1e-11, "{worst}");
}

/// The largest difference of `b` and `factor * a` on each form factor's scale.
fn difference(
    a: &pp_hj::qcd_amplitude::coefficients::PieceFormFactors<Float>,
    b: &pp_hj::qcd_amplitude::coefficients::PieceFormFactors<Float>,
    factor: &Rational,
) -> f64 {
    let mut worst = 0.0f64;
    for (x, y) in a.values.iter().zip(&b.values) {
        assert_eq!((x.lo, x.c.len()), (y.lo, y.c.len()));
        let mut scale = 0.0f64;
        let mut diff = 0.0f64;
        for (rx, ry) in x.c.iter().zip(&y.c) {
            for (zx, zy) in rx.iter().zip(ry) {
                let f = zx.re.from_rational(factor);
                let (xr, xi) = (zx.re.clone() * &f, zx.im.clone() * &f);
                scale = scale.max(xr.to_f64().hypot(xi.to_f64()));
                let d = (zy.re.clone() - xr).to_f64();
                let e = (zy.im.clone() - xi).to_f64();
                diff = diff.max(d.hypot(e));
            }
        }
        if scale > 0.0 {
            worst = worst.max(diff / scale);
        }
    }
    worst
}

/// The coefficients evaluated in GeV, in units of mH^2 (the default), mt^2 or 4 GeV^2 give
/// the same form factors (exact homogeneity of the expressions and of the He conversion;
/// the mass dimension -3 of every form factor).
#[test]
fn evaluation_units_do_not_matter() {
    let (masters, point) = validation_masters(320);
    let p = Float::new(320);
    let settings = CounterTermSettings::default();
    for set in AmplitudeSet::ALL {
        for piece in QcdPiece::ALL {
            let amp = CompiledAmplitude::shared(set, piece.loops()).unwrap();
            let reference = amp.evaluate(piece, &point, &masters, &settings, &p).unwrap();
            for unit2 in [Rational::from(1), point.mt2.clone(), Rational::from(4)] {
                let other = amp.evaluate_in_units(piece, &point, &masters, &settings, &p, &unit2).unwrap();
                let d = difference(&reference, &other, &Rational::from(1));
                assert!(d < 1e-60, "{set:?} {piece:?} unit {unit2}: {d:e}");
            }
        }
    }
}

/// Dimensional analysis: scaling every dimensionful input by `lambda` (masses and `mu` by
/// `lambda`, invariants by `lambda^2`) scales each form factor by `lambda^-3` at fixed
/// `L = ln(mu^2/mH^2)`. The He masters are those of the dimensionful integrals, so they are
/// rebuilt at the scaled masses. With the old code's He normalisation the two-mass pieces
/// `ytmb`, `ybmt` of the quark channels fail this (by `2 P ln lambda^2`, `P` the `1/eps`
/// pole of the He block); `g g > H g` is the same in both.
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
    let rules = MasterRules::shared().unwrap();
    let rebuilt = |pt: &QcdPoint| -> MasterValues<Float> {
        let mut out = masters.clone();
        out.extend(MasterValues::he(&masters, &masters, &pt.mt2, &pt.mb2, rules.he_factors()).unwrap());
        out
    };
    let p = Float::new(256);
    let settings = CounterTermSettings::default();
    for set in AmplitudeSet::ALL {
        for piece in QcdPiece::ALL {
            let amp = CompiledAmplitude::shared(set, piece.loops()).unwrap();
            for convention in ["He in GeV units", "old code"] {
                let (m0, m1) = if convention == "old code" {
                    (old_code_he(&masters, &point.mt2, &point.mb2), old_code_he(&rebuilt(&scaled), &scaled.mt2, &scaled.mb2))
                } else {
                    (masters.clone(), rebuilt(&scaled))
                };
                let f0 = amp.evaluate(piece, &point, &m0, &settings, &p).unwrap();
                let f1 = amp.evaluate(piece, &scaled, &m1, &settings, &p).unwrap();
                // f1 = lambda^-3 f0
                let violation = difference(&f0, &f1, &Rational::new(1, 8));
                let expected_to_fail = convention == "old code"
                    && matches!(piece, QcdPiece::TopBottomBubble | QcdPiece::BottomTopBubble)
                    && set != AmplitudeSet::Gghg;
                eprintln!("{set:?} {} ({convention}): scaling violation {violation:.1e}", piece.plugin_name());
                if expected_to_fail {
                    assert!(violation > 0.1, "{set:?} {piece:?}: {violation}");
                } else {
                    assert!(violation < 1e-40, "{set:?} {piece:?} {convention}: {violation}");
                }
            }
        }
    }
}

/// The closed-loop pieces of the quark channels are the one-loop amplitude times the
/// on-shell-subtracted vacuum polarisation `F(q^2/m^2)` of the loop quark (gluon
/// virtuality `q^2 = s` in `q q~ > H g`, `t` in `q g > H q`), in units of `1/(16 pi^2)`.
/// With He in GeV units, `ytmb` and `ybmt` are exactly that, like `ytmt` and `ybmb`; with
/// the old code's normalisation they are off by `-(4/3) ln(m^2/GeV^2)`, `m` the mass of the
/// Higgs-coupled loop.
#[test]
fn two_mass_pieces_are_the_vacuum_polarisation() {
    let (masters, base) = validation_masters(256);
    let old = old_code_he(&masters, &base.mt2, &base.mb2);
    let request = QcdRequest::default();
    let sixteen_pi2 = 16.0 * std::f64::consts::PI.powi(2);
    // large-x check of F: (2/3)(ln x - 5/3) - 2 i pi/3 + O(1/x)
    let x = 1e8;
    let (re, im) = vacuum_polarisation(x);
    assert!((re - 2.0 / 3.0 * (x.ln() - 5.0 / 3.0)).abs() < 1e-6 && (im + 2.0 * std::f64::consts::PI / 3.0).abs() < 1e-6);
    let mut worst = [0.0f64; 2];
    for (set, crossed) in [(AmplitudeSet::Qqhg1, false), (AmplitudeSet::Qqhg2, false), (AmplitudeSet::Qqhg2, true)] {
        let point = if crossed { QcdPoint { t: base.u(), ..base.clone() } } else { base.clone() };
        let q2 = if set == AmplitudeSet::Qqhg1 { point.s.to_f64() } else { point.t.to_f64() };
        for (one_loop, pieces) in [
            (QcdPiece::Top, [(QcdPiece::TopTopBubble, &base.mt2, None), (QcdPiece::TopBottomBubble, &base.mb2, Some(&base.mt2))]),
            (QcdPiece::Bottom, [(QcdPiece::BottomBottomBubble, &base.mb2, None), (QcdPiece::BottomTopBubble, &base.mt2, Some(&base.mb2))]),
        ] {
            let m = if crossed { masters.swap_tu() } else { masters.clone() };
            let a1 = QcdFormFactorEvaluator.evaluate(set, one_loop, &point, &m, &request).unwrap();
            let (a1, _) = a1.at(0, 0.0).unwrap();
            for (piece, loop_mass2, higgs_mass2) in pieces {
                let (fr, fi) = vacuum_polarisation(q2 / loop_mass2.to_f64());
                for (k, masters) in [&masters, &old].into_iter().enumerate() {
                    if k == 1 && higgs_mass2.is_none() {
                        continue;
                    }
                    let m = if crossed { masters.swap_tu() } else { masters.clone() };
                    let a2 = QcdFormFactorEvaluator.evaluate(set, piece, &point, &m, &request).unwrap();
                    let (a2, _) = a2.at(0, 0.0).unwrap();
                    // expected ratio a2/a1 * 16 pi^2
                    let offset = if k == 1 { -(4.0 / 3.0) * higgs_mass2.unwrap().to_f64().ln() } else { 0.0 };
                    for (x1, x2) in a1.iter().zip(&a2) {
                        let ratio = x2.clone() / x1.clone();
                        let d = (ratio.re * sixteen_pi2 - fr - offset).hypot(ratio.im * sixteen_pi2 - fi);
                        worst[k] = worst[k].max(d);
                        assert!(d < 1e-9, "{set:?} crossed {crossed} {piece:?} ({}): {d:e}", if k == 0 { "GeV units" } else { "old code" });
                    }
                }
            }
        }
    }
    eprintln!("closed-loop pieces against the vacuum polarisation: worst {:.1e} (He in GeV units), {:.1e} (old code with its offset)", worst[0], worst[1]);
}
