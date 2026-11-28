//! The production electroweak engine on RustFlow's canonical kernel: reference numbers
//! of the old code, the compiled projection against RustFlow's projector, exact Bose
//! relations, threads and the Symbolica licence, and growth of the bank.
//!
//! The default tests use the bank shipped in `data/cache` (or the 16 native seeds) and
//! need `SYMBOLICA_LICENSE` only for the multi-threaded checks. They share one engine
//! per process; the compiled projection is built once (about 7 s).

use std::sync::{Arc, OnceLock};

use symbolica::domains::float::{Complex, Float, RealLike};
use symbolica::domains::rational::Rational;
use symbolica::license::LicenseManager;
use symbolica_amflow::Precision;
use symbolica_amflow::gg_hg::{HiggsJetFormFactors, HiggsJetIntegralSystem};
use symbolica_amflow::transport_cache::{
    BoundaryAccuracy, CachedBoundary, CachedPoint, EpsilonRange, PointKind,
};

use pp_hj::cache::{PointBank, default_bank_dir};
use pp_hj::ew::Family;
use pp_hj::ew::engine::{EngineOptions, EwEngine, EwEstimate, Rung, SnapConvention, WriteBack};
use pp_hj::ew::germ::{physical_root_sheets, plugin_kind, root_germ};
use pp_hj::ew::projection::{Arithmetic, MasterValues, Projection};
use pp_hj::ew::provider::EwProvider;
use pp_hj::ew::seeds::load_seeds;
use pp_hj::ew::transport::{EwPoint, NAMESPACE, crossings};
use pp_hj::kinematics::KinematicsBatch;
use pp_hj::matrix_element::{AlphaS, FormFactorProvider, HelicitySelection, MatrixElement, Term};
use pp_hj::params::Parameters;
use pp_hj::{Contribution, Error};

const MH: f64 = 125.09;
/// W mass of the legacy parameter card (aEWM1 = 132.2319).
const MW_LEGACY: f64 = 80.38499404477372;
const MZ: f64 = 91.1876;
const CHECK_SA_S: f64 = 1.0e6;
const CHECK_SA_T: f64 = -2.957_458_221_065_934e5;

/// Old-code form factors at check_sa: four real parts, then four imaginary parts.
const CHECK_SA_W: [f64; 8] = [
    1.4975814776786e-14,
    8.165537650467662e-15,
    -2.0295037707602994e-14,
    2.337502335716104e-14,
    -6.85770425950888e-14,
    -1.6960500322174485e-14,
    1.1779994961757748e-14,
    -7.28554176367769e-14,
];
const CHECK_SA_Z: [f64; 8] = [
    1.107553335667165e-14,
    6.570171918902896e-15,
    -1.7432051915247007e-14,
    1.8130594574258646e-14,
    -5.4249905133056456e-14,
    -1.3455178068462075e-14,
    9.218301370850055e-15,
    -5.773206374516957e-14,
];

fn threads() -> usize {
    std::env::var("PP_HJ_EW_THREADS")
        .ok()
        .map_or(4, |v| v.parse().unwrap())
}

fn rational(x: f64) -> Rational {
    Rational::try_from(x).unwrap()
}

/// The check_sa point as the old code built it: exact `s` and `t`, the mass ratio
/// snapped to the stored one.
fn check_sa(mv: f64) -> EwPoint {
    EwPoint::from_rationals(
        Rational::from(1_000_000),
        Rational::from((-295_745_822_106_593_405i64, 1_000_000_000_000i64)),
        &rational(MH) * &rational(MH),
        &rational(mv) * &rational(mv),
        1e-6,
    )
    .unwrap()
}

fn shipped_bank() -> PointBank {
    let bank = PointBank::new();
    bank.load_dir(default_bank_dir()).unwrap();
    bank
}

fn shipped_engine() -> Arc<EwEngine> {
    static ENGINE: OnceLock<Arc<EwEngine>> = OnceLock::new();
    ENGINE
        .get_or_init(|| {
            Arc::new(
                EwEngine::new(
                    Arc::new(shipped_bank()),
                    EngineOptions {
                        threads: threads(),
                        ..EngineOptions::default()
                    },
                )
                .unwrap(),
            )
        })
        .clone()
}

fn evaluate(engine: &EwEngine, point: &EwPoint, tolerance: f64) -> EwEstimate {
    engine
        .evaluate(std::slice::from_ref(point), &[tolerance])
        .unwrap()
        .pop()
        .unwrap()
        .unwrap()
}

/// Largest `|value / reference - 1|` over the eight real and imaginary parts.
fn worst(estimate: &EwEstimate, reference: &[f64; 8]) -> f64 {
    (0..4)
        .flat_map(|i| {
            let value = &estimate.form_factors.values[i];
            [
                (value.re / reference[i] - 1.0).abs(),
                (value.im / reference[i + 4] - 1.0).abs(),
            ]
        })
        .fold(0.0, f64::max)
}

#[test]
fn check_sa_from_the_shipped_bank() {
    let engine = shipped_engine();
    for (mv, reference) in [(MW_LEGACY, &CHECK_SA_W), (MZ, &CHECK_SA_Z)] {
        let estimate = evaluate(&engine, &check_sa(mv), 1e-13);
        let deviation = worst(&estimate, reference);
        println!(
            "check_sa mV = {mv}: deviation {deviation:.2e}, estimate {:.2e}, rung {:?}, {:.3} CPU-s",
            estimate.relative_error(),
            estimate.rung,
            estimate.cpu_seconds()
        );
        assert!(deviation < 1e-12, "{deviation}");
        assert!(estimate.met && estimate.relative_error() <= 1e-13);
        assert!(estimate.rung <= Rung::KernelEscalated);
    }
}

#[test]
fn check_sa_from_the_native_seeds_only() {
    pp_hj::data::install();
    let planar = HiggsJetIntegralSystem::load(plugin_kind(Family::Planar), NAMESPACE).unwrap();
    let nonplanar =
        HiggsJetIntegralSystem::load(plugin_kind(Family::Nonplanar), NAMESPACE).unwrap();
    let bank = PointBank::new();
    for record in load_seeds(&planar, &nonplanar).unwrap() {
        bank.insert_record(&record).unwrap();
    }
    assert_eq!(bank.total_len(), 16);
    let engine = EwEngine::new(
        Arc::new(bank),
        EngineOptions {
            threads: threads(),
            checked_fallback: false,
            ..EngineOptions::default()
        },
    )
    .unwrap();
    for (mv, reference) in [(MW_LEGACY, &CHECK_SA_W), (MZ, &CHECK_SA_Z)] {
        let estimate = evaluate(&engine, &check_sa(mv), 1e-13);
        let deviation = worst(&estimate, reference);
        println!(
            "check_sa from the seeds, mV = {mv}: deviation {deviation:.2e}, estimate {:.2e}, steps {:?}",
            estimate.relative_error(),
            estimate
                .transports
                .iter()
                .map(|t| t.steps)
                .collect::<Vec<_>>()
        );
        assert!(deviation < 1e-12, "{deviation}");
        assert!(estimate.met);
        // Every vector came from a 40-digit native seed.
        assert!(
            estimate
                .transports
                .iter()
                .all(|t| t.source_verified_digits >= 39)
        );
    }
}

/// `|EW|^2` and `2 Re(EW HEFT^*)` at check_sa through `MatrixElement` with the provider,
/// against the old code's squared matrix elements (legacy card).
#[test]
fn check_sa_squared_matrix_elements_through_the_provider() {
    let parameters = Parameters::legacy_param_card();
    let provider = Arc::new(EwProvider::with_engine(&parameters, shipped_engine()));
    // The plain form_factors uses the engine's default tolerance (1e-6) with the
    // provider's default convention; the old code's numbers need its convention, so
    // use a dedicated engine view through form_factors_estimated below.
    let points = KinematicsBatch::from_s_t(vec![CHECK_SA_S], vec![CHECK_SA_T], MH * MH).unwrap();
    let estimated = provider
        .form_factors_estimated(Contribution::EwW, &points, &[1e-12])
        .unwrap();
    assert!(estimated[0].relative_error <= 1e-12);
    let legacy = EwEngine::new(
        Arc::new(shipped_bank()),
        EngineOptions {
            snap_convention: SnapConvention::KeepST,
            threads: threads(),
            tolerance: 1e-13,
            ..EngineOptions::default()
        },
    )
    .unwrap();
    let provider = Arc::new(EwProvider::with_engine(&parameters, Arc::new(legacy)));
    let engine = MatrixElement::new(parameters)
        .with_provider(Contribution::EwW, provider.clone())
        .with_provider(Contribution::EwZ, provider);
    let values = engine
        .evaluate(
            &[Term::ew_squared(), Term::ew_heft_interference()],
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    let ew2 = values[0][0];
    let interference = values[1][0];
    println!("|EW|^2 = {ew2:.17e}, 2 Re(EW HEFT^*) = {interference:.17e}");
    assert!((ew2 / 5.8687340870758073e-8 - 1.0).abs() < 1e-12);
    assert!((interference / 2.1698252286841051e-5 - 1.0).abs() < 1e-12);
}

/// Deterministic pseudo-random complex values in `[-1, 1]^2`.
struct Values(u64);

impl Values {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }
}

/// A boundary at the physical root sheets of `point` with given values and no error.
fn synthetic(
    system: &HiggsJetIntegralSystem,
    family: Family,
    point: &[Rational; 3],
    values: &mut Values,
    bits: u32,
) -> CachedBoundary {
    let n = family.dimension();
    let coefficients: Vec<Vec<Complex<Float>>> = (0..5)
        .map(|_| {
            (0..n)
                .map(|_| {
                    Complex::new(
                        Float::with_val(bits, values.next()),
                        Float::with_val(bits, values.next()),
                    )
                })
                .collect()
        })
        .collect();
    let boundary = CachedBoundary {
        identity: system.transport().identity().clone(),
        point: CachedPoint::Exact(pp_hj::ew::transport::coordinates(system, point))
            .with_root_germ(
                root_germ(system, &physical_root_sheets(family, point).unwrap()).unwrap(),
            )
            .unwrap(),
        kind: PointKind::Physical,
        range: EpsilonRange::new(0, 4).unwrap(),
        coefficients,
        accuracy: BoundaryAccuracy::supplied(
            60,
            bits,
            vec![vec![Float::with_val(bits, 0); n]; 5],
            "synthetic values for the projection test",
        )
        .unwrap(),
    };
    boundary.validate().unwrap();
    boundary
}

/// Relative difference of two sets of form factors in the helicity-summed Gram norm.
fn gram_difference(a: &[Complex<Float>; 4], b: &[Complex<Float>; 4], point: &[Rational; 3]) -> f64 {
    let [s, t, b_ratio] = point;
    let u = &(b_ratio - s) - t;
    let weights = pp_hj::tensor::helicity_weights(&pp_hj::kinematics::Mandelstam {
        s: s.to_f64(),
        t: t.to_f64(),
        u: u.to_f64(),
        mh2: b_ratio.to_f64(),
    });
    let (mut difference, mut norm) = (0.0, 0.0);
    for class in &weights {
        let (mut dr, mut di, mut nr, mut ni) = (0.0, 0.0, 0.0, 0.0);
        for i in 0..4 {
            let delta_re = (a[i].re.clone() - &b[i].re).to_f64();
            let delta_im = (a[i].im.clone() - &b[i].im).to_f64();
            dr += class[i] * delta_re;
            di += class[i] * delta_im;
            nr += class[i] * b[i].re.to_f64();
            ni += class[i] * b[i].im.to_f64();
        }
        difference += dr * dr + di * di;
        norm += nr * nr + ni * ni;
    }
    (difference / norm).sqrt()
}

/// The compiled projection against RustFlow's projector at full precision, on
/// synthetic master values (the projection is linear in them) at kinematics that
/// include the soft and collinear limits, the root-6 chamber and both bosons; and the
/// double-double projection within its own rounding estimate.
#[test]
fn projection_matches_rustflow_projector() {
    pp_hj::data::install();
    let projection = Projection::shared().unwrap();
    assert_eq!(projection.len(), 2470);
    let projector = HiggsJetFormFactors::load(NAMESPACE).unwrap();
    let systems = [
        HiggsJetIntegralSystem::load(plugin_kind(Family::Planar), NAMESPACE).unwrap(),
        HiggsJetIntegralSystem::load(plugin_kind(Family::Nonplanar), NAMESPACE).unwrap(),
    ];
    let mh2 = MH * MH;
    let cases: Vec<(&str, f64, f64, f64)> = vec![
        ("check_sa W", CHECK_SA_S, CHECK_SA_T, MW_LEGACY),
        ("check_sa Z", CHECK_SA_S, CHECK_SA_T, MZ),
        ("collinear t", 1.0e6, -1.0e2, MW_LEGACY),
        ("collinear u", 1.0e6, -(1.0e6 - mh2 - 1.0e2), MZ),
        ("near threshold", mh2 * (1.0 + 1e-3), -5.0, MW_LEGACY),
        ("root-6 chamber", 1.0e6, -5.0e3, MW_LEGACY),
        ("unsnapped mass ratio", 4.0e5, -1.5e5, 85.0),
        ("multi-TeV", 1.6e7, -6.0e6, MZ),
    ];
    let bits = 320;
    for (label, s, t, mv) in cases {
        let point = EwPoint::from_rationals(
            rational(s),
            rational(t),
            rational(mh2),
            &rational(mv) * &rational(mv),
            1e-6,
        )
        .unwrap();
        let crossed = crossings(point.point());
        let mut values = Values(label.len() as u64 * 7919);
        let planar: Vec<CachedBoundary> = crossed
            .iter()
            .map(|c| synthetic(&systems[0], Family::Planar, c, &mut values, bits))
            .collect();
        let nonplanar: Vec<CachedBoundary> = crossed
            .iter()
            .map(|c| synthetic(&systems[1], Family::Nonplanar, c, &mut values, bits))
            .collect();
        let masters: [MasterValues<'_>; 7] = std::array::from_fn(|slot| {
            let boundary = if slot < 4 {
                &planar[slot]
            } else {
                &nonplanar[slot - 3]
            };
            MasterValues {
                coefficients: &boundary.coefficients,
                errors: boundary.accuracy.comparison_errors(),
            }
        });
        let [ps, pt, pb] = point.point().clone();
        let mv2 = point.mv2().clone();
        let reference = projector
            .evaluate(
                &symbolica::atom::Atom::num(&ps * &mv2),
                &symbolica::atom::Atom::num(&pt * &mv2),
                &symbolica::atom::Atom::num(&pb * &mv2),
                &symbolica::atom::Atom::num(mv2.clone()),
                &planar,
                &nonplanar,
                Precision::decimal(90).unwrap(),
            )
            .unwrap();
        let high = projection
            .evaluate(point.point(), &mv2, &masters, Arithmetic::Multiple(bits))
            .unwrap();
        let double = projection
            .evaluate(point.point(), &mv2, &masters, Arithmetic::Double)
            .unwrap();
        let against_rustflow = gram_difference(&high.values, &reference.values, point.point());
        let double_error = gram_difference(&double.values, &high.values, point.point());
        println!(
            "{label}: MPFR vs RustFlow {against_rustflow:.2e}; double-double error {double_error:.2e}, \
             estimated {:.2e} (ill-conditioned: {}); MPFR estimate {:.2e}",
            double.rounding_relative_error, double.ill_conditioned, high.rounding_relative_error
        );
        assert!(against_rustflow < 1e-60, "{label}");
        assert!(high.rounding_relative_error < 1e-50, "{label}");
        assert!(
            double_error <= double.rounding_relative_error,
            "{label}: the double-double rounding estimate is too small"
        );
    }
}

/// `F1(s,t,u) = (u/t) F1(s,u,t)`, `F2(s,t,u) = -F3(s,u,t)`, `F4(s,t,u) = F4(s,u,t)` hold
/// to the combined error estimates, where the masters of the two points come from
/// different transports; at points on both sides of `4 - b + s = 0` for the crossed
/// non-planar vectors.
#[test]
fn bose_mirror_relations_hold() {
    let engine = shipped_engine();
    let cases = [
        (CHECK_SA_S, CHECK_SA_T, MW_LEGACY),
        (1.0e6, -5.0e3, MW_LEGACY),
        (1.0e6, -2.0e4, MW_LEGACY),
        (1.0e6, -1.5e4, MZ),
        (2.5e4, -1.0e3, MZ),
    ];
    for (s, t, mv) in cases {
        let u = MH * MH - s - t;
        let point = EwPoint::from_invariants(s, t, u, MH * MH, mv * mv, 1e-6).unwrap();
        let mirror = point.mirrored();
        let results = engine
            .evaluate(&[point.clone(), mirror], &[1e-12, 1e-12])
            .unwrap();
        let a = results[0].as_ref().unwrap();
        let b = results[1].as_ref().unwrap();
        let [_, t_exact, _] = point.point().clone();
        let u_exact = point.u();
        let ratio = (&u_exact / &t_exact).to_f64();
        let relations = [
            (0usize, 0usize, ratio),
            (1, 2, -1.0),
            (2, 1, -1.0),
            (3, 3, 1.0),
        ];
        let mut worst: f64 = 0.0;
        for (i, j, factor) in relations {
            let lhs = &a.projection.values[i];
            let rhs = &b.projection.values[j];
            let difference = (lhs.re.to_f64() - factor * rhs.re.to_f64())
                .hypot(lhs.im.to_f64() - factor * rhs.im.to_f64());
            let allowed = a.projection.absolute_errors[i]
                + factor.abs() * b.projection.absolute_errors[j]
                + 4.0 * f64::EPSILON * lhs.re.to_f64().hypot(lhs.im.to_f64());
            let scale = lhs.re.to_f64().hypot(lhs.im.to_f64());
            worst = worst.max(difference / scale);
            assert!(
                difference <= allowed,
                "({s}, {t}, {mv}) relation {i}-{j}: {difference:e} > {allowed:e}"
            );
        }
        println!(
            "({s:.3e}, {t:.3e}) mV = {mv}: largest relative residual {worst:.2e}, estimates {:.2e} / {:.2e}",
            a.relative_error(),
            b.relative_error()
        );
    }
}

#[test]
fn licensed_threads_give_identical_numbers() {
    let points: Vec<EwPoint> = [(4.0e5, -1.0e5), (9.0e5, -6.0e5), (2.0e5, -2.0e3)]
        .iter()
        .flat_map(|&(s, t)| {
            [MW_LEGACY, MZ].map(|mv| {
                EwPoint::from_invariants(s, t, MH * MH - s - t, MH * MH, mv * mv, 1e-6).unwrap()
            })
        })
        .collect();
    let tolerances = vec![1e-8; points.len()];
    let one = EwEngine::new(
        Arc::new(shipped_bank()),
        EngineOptions {
            threads: 1,
            ..EngineOptions::default()
        },
    )
    .unwrap();
    let many = EwEngine::new(
        Arc::new(shipped_bank()),
        EngineOptions {
            threads: 16,
            ..EngineOptions::default()
        },
    )
    .unwrap();
    if LicenseManager::is_licensed() {
        assert_eq!(many.threads(), 16);
        assert!(many.warnings().is_empty());
    }
    let a = one.evaluate(&points, &tolerances).unwrap();
    let b = many.evaluate(&points, &tolerances).unwrap();
    for (x, y) in a.iter().zip(&b) {
        let (x, y) = (x.as_ref().unwrap(), y.as_ref().unwrap());
        assert_eq!(x.form_factors, y.form_factors);
        assert_eq!(x.relative_error(), y.relative_error());
        for (p, q) in x.projection.values.iter().zip(&y.projection.values) {
            assert_eq!(p.re, q.re);
            assert_eq!(p.im, q.im);
        }
    }
}

/// Runs in a child process without `SYMBOLICA_LICENSE` (see
/// `unlicensed_symbolica_is_clamped_to_one_thread`); skipped otherwise.
#[test]
#[ignore = "child of unlicensed_symbolica_is_clamped_to_one_thread"]
fn unlicensed_child() {
    if std::env::var("PPHJ_UNLICENSED_CHILD").is_err() {
        return;
    }
    assert!(!LicenseManager::is_licensed());
    // More threads than the restricted instance allows: clamped, with a warning.
    let engine = EwEngine::new(
        Arc::new(shipped_bank()),
        EngineOptions {
            threads: 4,
            ..EngineOptions::default()
        },
    )
    .unwrap();
    assert_eq!(engine.threads(), 1);
    assert_eq!(engine.warnings().len(), 1);
    let points = [check_sa(MW_LEGACY), check_sa(MZ)];
    let results = engine.evaluate(&points, &[1e-13, 1e-13]).unwrap();
    for (result, reference) in results.iter().zip([&CHECK_SA_W, &CHECK_SA_Z]) {
        assert!(worst(result.as_ref().unwrap(), reference) < 1e-12);
    }
    // One thread as requested.
    let single = EwEngine::new(
        Arc::new(shipped_bank()),
        EngineOptions {
            threads: 1,
            ..EngineOptions::default()
        },
    )
    .unwrap();
    assert!(single.warnings().is_empty());
    let again = single.evaluate(&points[..1], &[1e-13]).unwrap();
    assert!(worst(again[0].as_ref().unwrap(), &CHECK_SA_W) < 1e-12);
    println!("unlicensed child: clamped to one thread and reproduced check_sa");
}

/// Without a Symbolica licence the engine must neither abort the process (an
/// unlicensed Symbolica aborts when a second thread uses it) nor fail: it clamps to
/// one thread. Tested in a child process of this test binary.
#[test]
fn unlicensed_symbolica_is_clamped_to_one_thread() {
    let output = std::process::Command::new(std::env::current_exe().unwrap())
        .args([
            "--exact",
            "unlicensed_child",
            "--ignored",
            "--nocapture",
            "--test-threads",
            "1",
        ])
        .env_remove("SYMBOLICA_LICENSE")
        .env("PPHJ_UNLICENSED_CHILD", "1")
        .env("SYMBOLICA_HIDE_BANNER", "1")
        .output()
        .unwrap();
    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success() && stdout.contains("unlicensed child: clamped to one thread"),
        "child failed ({:?}):\n{stdout}\n{stderr}",
        output.status
    );
    assert!(stderr.contains("Symbolica is not licensed"), "{stderr}");
}

/// Results written back into the bank, saved and reloaded, serve later evaluations as
/// nearer sources.
#[test]
fn grown_bank_serves_later_evaluations() {
    let directory = std::env::temp_dir().join(format!("pp_hj_ew_growth_{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    let growing = Arc::new(shipped_bank());
    let before = growing.total_len();
    let writer = EwEngine::new(
        growing.clone(),
        EngineOptions {
            write_back: Some(WriteBack::default()),
            threads: threads(),
            ..EngineOptions::default()
        },
    )
    .unwrap();
    let (s, t) = (3.3e5, -1.1e5);
    let first =
        EwPoint::from_invariants(s, t, MH * MH - s - t, MH * MH, MW_LEGACY * MW_LEGACY, 1e-6)
            .unwrap();
    let written = evaluate(&writer, &first, 1e-8);
    let inserted = written.transports.iter().filter(|t| t.inserted).count();
    assert_eq!(
        inserted,
        7,
        "{:?}",
        written
            .transports
            .iter()
            .map(|t| &t.write_back_error)
            .collect::<Vec<_>>()
    );
    assert_eq!(growing.total_len(), before + 7);
    // The same point again: hits, nothing inserted.
    let again = evaluate(&writer, &first, 1e-8);
    assert!(
        again
            .transports
            .iter()
            .all(|t| t.rung == Rung::Hit && !t.inserted)
    );
    assert_eq!(again.form_factors, written.form_factors);
    for family in [Family::Planar, Family::Nonplanar] {
        growing
            .save(family, directory.join(format!("{family:?}.pphj")))
            .unwrap();
    }
    // A fresh process view: reload, and evaluate a neighbour.
    let reloaded = PointBank::new();
    reloaded.load_dir(&directory).unwrap();
    assert_eq!(reloaded.total_len(), before + 7);
    let reader = EwEngine::new(Arc::new(reloaded), EngineOptions::default()).unwrap();
    let original = EwEngine::new(Arc::new(shipped_bank()), EngineOptions::default()).unwrap();
    let (s2, t2) = (s * 1.01, t * 1.03);
    let neighbour = EwPoint::from_invariants(
        s2,
        t2,
        MH * MH - s2 - t2,
        MH * MH,
        MW_LEGACY * MW_LEGACY,
        1e-6,
    )
    .unwrap();
    let grown = evaluate(&reader, &neighbour, 1e-8);
    let plain = evaluate(&original, &neighbour, 1e-8);
    let crossed = crossings(first.point());
    for (report, (family, crossing)) in grown.transports.iter().zip(pp_hj::ew::transport::NEEDED) {
        assert_eq!(report.source, crossed[crossing], "{family:?} {crossing}");
        assert!(
            report
                .source_provenance
                .contains("estimated by RustFlow's canonical kernel")
        );
    }
    let cost = |e: &EwEstimate| e.transports.iter().map(|t| t.cost).sum::<f64>();
    println!(
        "neighbour: summed source cost {:.3} (grown bank) against {:.3} (shipped), CPU {:.3} s against {:.3} s",
        cost(&grown),
        cost(&plain),
        grown.cpu_seconds(),
        plain.cpu_seconds()
    );
    assert!(cost(&grown) < cost(&plain));
    for i in 0..4 {
        let (x, y) = (&grown.projection.values[i], &plain.projection.values[i]);
        let difference = (x.re.to_f64() - y.re.to_f64()).hypot(x.im.to_f64() - y.im.to_f64());
        assert!(
            difference <= grown.projection.absolute_errors[i] + plain.projection.absolute_errors[i]
        );
    }
    std::fs::remove_dir_all(&directory).unwrap();
}

#[test]
fn unservable_points_fail_fast_with_clear_errors() {
    let empty = EwEngine::new(Arc::new(PointBank::new()), EngineOptions::default()).unwrap();
    let started = std::time::Instant::now();
    let result = empty
        .evaluate(&[check_sa(MW_LEGACY)], &[1e-6])
        .unwrap()
        .pop()
        .unwrap();
    let Err(Error::Cache(message)) = result else {
        panic!("expected a cache error");
    };
    assert!(message.contains("no stored boundary"), "{message}");
    assert!(started.elapsed().as_secs_f64() < 2.0);
    // Invalid tolerances and mismatched lengths.
    let engine = shipped_engine();
    assert!(matches!(
        engine.evaluate(&[check_sa(MZ)], &[0.0]).unwrap()[0],
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        engine.evaluate(&[check_sa(MZ)], &[]),
        Err(Error::InvalidInput(_))
    ));
    // A provider refuses contributions other than EwW and EwZ.
    let provider = EwProvider::with_engine(&Parameters::default(), engine);
    let points = KinematicsBatch::from_s_t(vec![CHECK_SA_S], vec![CHECK_SA_T], MH * MH).unwrap();
    assert!(matches!(
        provider.form_factors(Contribution::Heft, &points),
        Err(Error::Unsupported(_))
    ));
}
