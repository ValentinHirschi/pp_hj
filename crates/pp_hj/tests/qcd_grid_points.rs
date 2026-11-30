//! The form factors at boundary-grid points above 1 TeV, where the two-loop `g g > H g`
//! coefficients leave the exponent range of binary64 and double-double when evaluated in
//! GeV: sqrt(s) = 1002, 1500, 3000 and 30099 GeV, z = 0.005 to 0.995 (masters from the grid,
//! 40 digits, no error estimates). For every set and piece the precision ladder is checked
//! against an 800-bit evaluation of the same chain, with the default and with a capped
//! request.

mod qcd_support;

use pp_hj::qcd_amplitude::coefficients::{AmplitudeSet, CompiledAmplitude, CounterTermSettings, PieceFormFactors, QcdPiece, QcdPoint};
use pp_hj::qcd_amplitude::data::DiffExpVectorRecord;
use pp_hj::qcd_amplitude::form_factors::{QcdFormFactorEvaluator, QcdFormFactors, QcdRequest, masters_from_vectors};
use pp_hj::qcd_amplitude::masters::{DEFAULT_MASTER_RELATIVE_ERROR, DiffExpVector, MasterRules, MasterValues};
use pp_hj::symbolica::domains::float::{DoubleFloat, Float, RealLike};
use pp_hj::symbolica::domains::rational::Rational;
use qcd_support::{rational, read};

/// `<sqrt s>_<angle index>` of the shipped grid records (`grid_<tag>_{top,bottom}{1,2}`).
const POINTS: [&str; 5] = ["1002_0", "1500_17", "3000_11", "30099_0", "30099_21"];

fn node(tag: &str, bits: u32) -> (QcdPoint, MasterValues<Float>) {
    let p = Float::new(bits);
    let load = |k: &str| DiffExpVector::from_record(&read::<DiffExpVectorRecord>(&format!("grid_{tag}_{k}.json.gz")), &p).unwrap();
    let (t1, t2, b1, b2) = (load("top1"), load("top2"), load("bottom1"), load("bottom2"));
    let (mt2, mb2, mh2) = (rational("359375/12"), rational("441/25"), rational("15625"));
    let point = QcdPoint {
        s: &t1.point[0] * &mt2,
        t: &t1.point[1] * &mt2,
        mh2: mh2.clone(),
        mt2: mt2.clone(),
        mb2: mb2.clone(),
    };
    // the records belong to the point
    assert_eq!(&t1.point[2] * &mt2, mh2);
    assert_eq!(b1.point, point.master_point(&mb2));
    assert_eq!(t2.point, t1.point);
    let rules = MasterRules::shared().unwrap();
    let masters = masters_from_vectors(&rules, (Some(&t1), Some(&t2)), (Some(&b1), Some(&b2)), &mt2, &mb2).unwrap();
    (point, masters)
}

/// Non-finite coefficients of a piece evaluation.
fn non_finite<T: pp_hj::qcd_amplitude::numeric::QcdReal>(r: &PieceFormFactors<T>) -> usize {
    r.values
        .iter()
        .flat_map(|s| s.c.iter().flatten())
        .filter(|z| !(z.re.to_f64().is_finite() && z.im.to_f64().is_finite()))
        .count()
}

/// The ladder result against the reference: (largest |difference| / scale, largest
/// |difference| / rounding estimate). The estimates include the binary64 rounding of the
/// returned values, so they are checked far below binary64 resolution: the floor is
/// `1e-32` of the scale (only to avoid dividing by zero where both vanish).
fn compare(f: &QcdFormFactors, reference: &PieceFormFactors<Float>) -> (f64, f64) {
    let (mut worst_rel, mut worst_ratio) = (0.0f64, 0.0f64);
    for (i, series) in reference.values.iter().enumerate() {
        let mut scale = 0.0f64;
        for rows in &f.coefficients {
            for row in rows {
                scale = scale.max(row[i].re.hypot(row[i].im));
            }
        }
        for (k, rows) in f.coefficients.iter().enumerate() {
            let order = f.leading_order + k as i32;
            for (n, row) in rows.iter().enumerate() {
                assert!(row[i].re.is_finite() && row[i].im.is_finite());
                let (zr, zi) = series.get(order, n).map_or((0.0, 0.0), |z| (z.re.to_f64(), z.im.to_f64()));
                let d = (row[i].re - zr).hypot(row[i].im - zi);
                let rounding = f.errors[k][n][i] - f.master_errors[k][n][i];
                if scale > 0.0 {
                    worst_rel = worst_rel.max(d / scale);
                }
                if d > 0.0 {
                    worst_ratio = worst_ratio.max(d / rounding.max(1e-32 * scale).max(1e-300));
                }
            }
        }
    }
    (worst_rel, worst_ratio)
}

#[test]
fn ladder_at_grid_points_above_1_tev() {
    // build on this thread (Symbolica's kernel); evaluation runs on any thread
    MasterRules::shared().unwrap();
    for set in AmplitudeSet::ALL {
        for loops in [1, 2] {
            CompiledAmplitude::shared(set, loops).unwrap();
        }
    }
    let results = std::thread::scope(|scope| {
        let handles: Vec<_> = POINTS
            .iter()
            .map(|tag| {
                scope.spawn(move || {
                    let (point, masters) = node(tag, 800);
                    let mut lines = Vec::new();
                    let mut failures = Vec::new();
                    for set in AmplitudeSet::ALL {
                        for piece in QcdPiece::ALL {
                            let amp = CompiledAmplitude::shared(set, piece.loops()).unwrap();
                            let p = Float::new(800);
                            let reference = amp.evaluate(piece, &point, &masters, &CounterTermSettings::default(), &p).unwrap();
                            assert_eq!(non_finite(&reference), 0);
                            for (name, request) in [
                                ("default", QcdRequest::default()),
                                ("capped", QcdRequest { max_bits: 106, ..QcdRequest::default() }),
                            ] {
                                let f = QcdFormFactorEvaluator.evaluate(set, piece, &point, &masters, &request).unwrap();
                                let (rel, ratio) = compare(&f, &reference);
                                let error = f.relative_error();
                                let master = f.master_relative_error();
                                lines.push(format!(
                                    "{tag} {} {} [{name}]: {:?}, |diff|/scale {rel:.1e}, diff/estimate {ratio:.2}, error/scale {error:.1e} (masters {master:.1e}), target met {}",
                                    set.name(),
                                    piece.plugin_name(),
                                    f.arithmetic,
                                    f.target_met
                                ));
                                // the estimate covers the actual error, and the flag is honest
                                if ratio > 1.0 || (f.target_met && rel > request.target) || (f.target_met != (error <= request.target)) {
                                    failures.push(lines.last().unwrap().clone());
                                }
                                // grid records carry no estimates: the default relative error is
                                // propagated (amplified by the cancellations, at most 15 digits)
                                if !(master > 0.0 && master < DEFAULT_MASTER_RELATIVE_ERROR * 1e15) {
                                    failures.push(format!("{} master error", lines.last().unwrap()));
                                }
                                if name == "default" && !f.target_met {
                                    failures.push(format!("{} (target missed)", lines.last().unwrap()));
                                }
                            }
                        }
                    }
                    (lines, failures)
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect::<Vec<_>>()
    });
    let mut failures = Vec::new();
    for (lines, f) in results {
        for l in lines {
            eprintln!("{l}");
        }
        failures.extend(f);
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

/// The cause of the failures this evaluation avoids: in GeV the two-loop `g g > H g`
/// coefficients overflow double-double (binary64's exponent range) at 1.5 TeV, while in
/// units of mH^2 (the default) they are finite.
#[test]
fn gev_units_leave_the_exponent_range_of_double_double() {
    let (point, masters) = node("1500_17", 256);
    let amp = CompiledAmplitude::shared(AmplitudeSet::Gghg, 2).unwrap();
    let pdd = DoubleFloat::from(0.0);
    let mdd = masters.convert(&pdd);
    let settings = CounterTermSettings::default();
    for piece in [QcdPiece::TopQcd, QcdPiece::BottomQcd] {
        let gev = amp.evaluate_in_units(piece, &point, &mdd, &settings, &pdd, &Rational::from(1)).unwrap();
        let dimensionless = amp.evaluate(piece, &point, &mdd, &settings, &pdd).unwrap();
        eprintln!("{piece:?}: non-finite coefficients in GeV {}, in units of mH^2 {}", non_finite(&gev), non_finite(&dimensionless));
        assert!(non_finite(&gev) > 0);
        assert_eq!(non_finite(&dimensionless), 0);
        let m64 = masters.convert(&0.0f64);
        assert_eq!(non_finite(&amp.evaluate(piece, &point, &m64, &settings, &0.0f64).unwrap()), 0);
    }
}

/// Beyond the grid: the coefficients stay finite in binary64 and double-double from
/// sqrt(s) = 130 GeV to 100 TeV and z = 1e-4 to 1 - 1e-4, for every set and piece (the
/// masters of the 1.002 TeV record stand in at the other points: only the size of the
/// coefficients matters here). The one exception is the surface `t = u` (z = 1/2), a
/// spurious singularity of the two-loop `g g > H g` and `q q~ > H g` coefficients (`ytqcd`,
/// `ybqcd`), infinite in every arithmetic; the ladder then reports an accuracy error rather
/// than non-finite values. The grid has no point on it.
#[test]
fn coefficients_stay_finite_beyond_the_grid() {
    let (base, masters) = node("1002_0", 128);
    let settings = CounterTermSettings::default();
    let (m64, pdd) = (masters.convert(&0.0f64), DoubleFloat::from(0.0));
    let mdd = masters.convert(&pdd);
    let (mut finite, mut singular) = (0, 0);
    for rs in [130i64, 1000, 10_000, 30_000, 100_000] {
        for z in [
            Rational::new(1, 10_000),
            Rational::new(1, 200),
            Rational::new(1, 3),
            Rational::new(1, 2),
            Rational::new(199, 200),
            Rational::new(9_999, 10_000),
        ] {
            let s = Rational::from(rs * rs);
            let t = -(&(&s - &base.mh2) * &z);
            let point = QcdPoint { s, t, ..base.clone() };
            for set in AmplitudeSet::ALL {
                for piece in QcdPiece::ALL {
                    let amp = CompiledAmplitude::shared(set, piece.loops()).unwrap();
                    let a = non_finite(&amp.evaluate(piece, &point, &m64, &settings, &0.0f64).unwrap());
                    let b = non_finite(&amp.evaluate(piece, &point, &mdd, &settings, &pdd).unwrap());
                    let on_surface = z == Rational::new(1, 2)
                        && set != AmplitudeSet::Qqhg2
                        && matches!(piece, QcdPiece::TopQcd | QcdPiece::BottomQcd);
                    if (a, b) != (0, 0) {
                        // only on the surface, and there in every arithmetic
                        assert!(on_surface, "sqrt(s) = {rs} GeV, z = {z}: {set:?} {piece:?}: {a} {b}");
                        let p = Float::new(512);
                        let c = non_finite(&amp.evaluate(piece, &point, &masters.convert(&p), &settings, &p).unwrap());
                        assert!(a > 0 && b > 0 && c > 0, "sqrt(s) = {rs} GeV: {set:?} {piece:?} at t = u: {a} {b} {c}");
                        let ladder = QcdFormFactorEvaluator.evaluate(set, piece, &point, &masters, &QcdRequest::default());
                        assert!(matches!(ladder, Err(pp_hj::Error::Accuracy(_))), "{ladder:?}");
                        singular += 1;
                    } else {
                        finite += 1;
                    }
                }
            }
        }
    }
    eprintln!("{finite} evaluations finite in binary64 and double-double; {singular} on the surface t = u");
}
