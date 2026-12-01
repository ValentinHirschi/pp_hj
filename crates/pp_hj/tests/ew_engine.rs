//! The production electroweak engine on RustFlow's canonical kernel: reference numbers
//! of the old code, the compiled projection against RustFlow's projector, exact Bose
//! relations, threads and the Symbolica licence, and growth of the bank.
//!
//! The default tests use the bank shipped in `data/cache` (or the 16 native seeds) and
//! need `SYMBOLICA_LICENSE` only for the multi-threaded checks. They share one engine
//! per process; the compiled projection is built once (about 7 s) or loaded from the
//! evaluator cache. Each test takes as many units of a 16-thread budget as its engines
//! have threads (`PP_HJ_EW_THREADS`, default 4), so libtest's parallelism cannot exceed
//! 16 worker threads.

use std::sync::{Arc, OnceLock};

use symbolica::domains::float::{Complex, Float, RealLike};
use symbolica::domains::rational::Rational;
use symbolica::license::LicenseManager;
use symbolica_amflow::Precision;
use symbolica_amflow::gg_hg::{HiggsJetFormFactors, HiggsJetIntegralSystem};
use symbolica_amflow::transport_cache::{
    BoundaryAccuracy, CachedBoundary, CachedPoint, EpsilonRange, PointKind,
};

use pp_hj::cache::PointBank;
use pp_hj::ew::Family;
use pp_hj::ew::engine::{EngineOptions, EwEngine, EwEstimate, Rung, WriteBack};
use pp_hj::ew::germ::{physical_root_sheets, plugin_kind, root_germ};
use pp_hj::ew::projection::{Arithmetic, MasterValues, Projection};
use pp_hj::ew::provider::EwProvider;
use pp_hj::ew::seeds::load_seeds;
use pp_hj::ew::transport::{EwPoint, NAMESPACE, crossings};
use pp_hj::kinematics::KinematicsBatch;
use pp_hj::matrix_element::{AlphaS, FormFactorProvider, HelicitySelection, MatrixElement, Term};
use pp_hj::params::Parameters;
use pp_hj::{Contribution, Error};

mod old_code;

const MH: f64 = 125.09;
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

/// Worker threads the tests of this file may use at once: each test takes as many units
/// as its engines have threads before it starts, so that libtest's parallelism (by
/// default one test per hardware thread) cannot exceed the host's 16-thread budget.
const THREAD_BUDGET: usize = 16;

struct Threads(usize);

impl Drop for Threads {
    fn drop(&mut self) {
        let (lock, signal) = &*thread_budget();
        *lock.lock().unwrap() += self.0;
        signal.notify_all();
    }
}

fn thread_budget() -> &'static (std::sync::Mutex<usize>, std::sync::Condvar) {
    static BUDGET: OnceLock<(std::sync::Mutex<usize>, std::sync::Condvar)> = OnceLock::new();
    BUDGET.get_or_init(|| {
        (
            std::sync::Mutex::new(THREAD_BUDGET),
            std::sync::Condvar::new(),
        )
    })
}

/// Take `units` of the thread budget (released when the guard drops).
fn take_threads(units: usize) -> Threads {
    let units = units.min(THREAD_BUDGET);
    let (lock, signal) = &*thread_budget();
    let mut free = lock.lock().unwrap();
    while *free < units {
        free = signal.wait(free).unwrap();
    }
    *free -= units;
    Threads(units)
}

fn rational(x: f64) -> Rational {
    Rational::try_from(x).unwrap()
}

/// The check_sa point as the old code built it: exact `s` and `t`, the mass ratio of its
/// grid ([`old_code::grid_point`]).
fn check_sa(mv: f64) -> EwPoint {
    old_code::grid_point(
        Rational::from(1_000_000),
        Rational::from((-295_745_822_106_593_405i64, 1_000_000_000_000i64)),
        &rational(MH) * &rational(MH),
        &rational(mv) * &rational(mv),
    )
}

/// The shipped bank of the source tree (not the user's grid).
fn shipped_bank() -> PointBank {
    let bank = PointBank::new();
    bank.load_dir(std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/cache")).unwrap();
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
    let _threads = take_threads(threads());
    let engine = shipped_engine();
    for (mv, reference) in [(old_code::MW, &CHECK_SA_W), (MZ, &CHECK_SA_Z)] {
        let estimate = evaluate(&engine, &check_sa(mv), 1e-13);
        let deviation = worst(&estimate, reference);
        println!(
            "check_sa mV = {mv}: deviation {deviation:.2e}, estimate {:.2e}, rung {:?}, {:.3} CPU-s",
            estimate.relative_error(),
            estimate.rung,
            estimate.cpu_seconds()
        );
        assert!(deviation < 1e-12, "{deviation}");
        // The old code's point is an exact point: the estimate is the evaluation's and
        // the rounding of the binary64 values.
        assert!(estimate.projection.relative_error <= 1e-13);
        assert_eq!(estimate.displacement, Default::default());
        assert!(estimate.conversion > 0.0 && estimate.conversion < 1e-15);
        assert_eq!(
            estimate.relative_error(),
            estimate.projection.relative_error + estimate.conversion
        );
        assert!(estimate.met);
        assert!(estimate.rung <= Rung::KernelEscalated);
    }
}

#[test]
fn check_sa_from_the_native_seeds_only() {
    let _threads = take_threads(threads());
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
    for (mv, reference) in [(old_code::MW, &CHECK_SA_W), (MZ, &CHECK_SA_Z)] {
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
        assert!(estimate.projection.relative_error <= 1e-13);
        // Every vector came from a 40-digit native seed.
        assert!(
            estimate
                .transports
                .iter()
                .all(|t| t.source_verified_digits >= 39)
        );
    }
}

/// `|EW|^2` and `2 Re(EW HEFT^*)` at check_sa through `MatrixElement`, against the old
/// code's squared matrix elements (its parameter card): with the provider at the
/// requested masses, and with the engine at the points the old code evaluated
/// ([`old_code::GridPointProvider`]), which reproduces the old numbers.
#[test]
fn check_sa_squared_matrix_elements_through_the_provider() {
    let _threads = take_threads(threads());
    let parameters = old_code::parameters();
    let points = KinematicsBatch::from_s_t(vec![CHECK_SA_S], vec![CHECK_SA_T], MH * MH).unwrap();
    let terms = [Term::ew_squared(), Term::ew_heft_interference()];
    let old = [5.8687340870758073e-8, 2.1698252286841051e-5];
    let tight = Arc::new(
        EwEngine::new(
            Arc::new(shipped_bank()),
            EngineOptions {
                threads: threads(),
                tolerance: 1e-13,
                ..EngineOptions::default()
            },
        )
        .unwrap(),
    );
    // The provider: the requested masses exactly.
    let provider = Arc::new(EwProvider::with_engine(&parameters, tight.clone()));
    let estimated = provider
        .form_factors_estimated(Contribution::EwW, &points, &[1e-12])
        .unwrap();
    assert!(estimated[0].relative_error <= 1e-12);
    let exact = MatrixElement::new(parameters.clone())
        .with_provider(Contribution::EwW, provider.clone())
        .with_provider(Contribution::EwZ, provider)
        .evaluate(
            &terms,
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    // The old code's points: its grid's mass ratio with s and t kept.
    let grid = Arc::new(old_code::GridPointProvider::new(tight, &parameters));
    let reproduced = MatrixElement::new(parameters)
        .with_provider(Contribution::EwW, grid.clone())
        .with_provider(Contribution::EwZ, grid)
        .evaluate(
            &terms,
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    for (q, name) in ["|EW|^2", "2 Re(EW HEFT^*)"].iter().enumerate() {
        let (at_exact, at_old) = (exact[q][0], reproduced[q][0]);
        let shift = (at_exact / at_old - 1.0).abs();
        println!(
            "{name}: {at_old:.17e} at the old code's point (old {:.17e}), {at_exact:.17e} at the \
             requested masses ({shift:.2e} apart)",
            old[q]
        );
        assert!((at_old / old[q] - 1.0).abs() < 1e-12);
        // The old code's shift of the mass ratio (1.6e-7 relative in b with its card).
        assert!(shift > 1e-10 && shift < 1e-6, "{name}: {shift:e}");
    }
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
    let _threads = take_threads(1);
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
        ("check_sa W", CHECK_SA_S, CHECK_SA_T, old_code::MW),
        ("check_sa Z", CHECK_SA_S, CHECK_SA_T, MZ),
        ("collinear t", 1.0e6, -1.0e2, old_code::MW),
        ("collinear u", 1.0e6, -(1.0e6 - mh2 - 1.0e2), MZ),
        ("near threshold", mh2 * (1.0 + 1e-3), -5.0, old_code::MW),
        ("root-6 chamber", 1.0e6, -5.0e3, old_code::MW),
        ("mass ratio off the grid", 4.0e5, -1.5e5, 85.0),
        ("multi-TeV", 1.6e7, -6.0e6, MZ),
    ];
    let bits = 320;
    for (label, s, t, mv) in cases {
        // At the grid's mass ratio where it is near, as the old code evaluated.
        let point = old_code::grid_point(
            rational(s),
            rational(t),
            rational(mh2),
            &rational(mv) * &rational(mv),
        );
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
    let _threads = take_threads(threads());
    let engine = shipped_engine();
    let cases = [
        (CHECK_SA_S, CHECK_SA_T, old_code::MW),
        (1.0e6, -5.0e3, old_code::MW),
        (1.0e6, -2.0e4, old_code::MW),
        (1.0e6, -1.5e4, MZ),
        (2.5e4, -1.0e3, MZ),
    ];
    for (s, t, mv) in cases {
        let u = MH * MH - s - t;
        let point = EwPoint::from_invariants(s, t, u, MH * MH, mv * mv).unwrap();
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
    let _threads = take_threads(16);
    let points: Vec<EwPoint> = [(4.0e5, -1.0e5), (9.0e5, -6.0e5), (2.0e5, -2.0e3)]
        .iter()
        .flat_map(|&(s, t)| {
            [old_code::MW, MZ].map(|mv| {
                EwPoint::from_invariants(s, t, MH * MH - s - t, MH * MH, mv * mv).unwrap()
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
/// `unlicensed_symbolica_runs_on_one_thread`); skipped otherwise.
#[test]
#[ignore = "child of unlicensed_symbolica_runs_on_one_thread"]
fn unlicensed_child() {
    if std::env::var("PPHJ_UNLICENSED_CHILD").is_err() {
        return;
    }
    assert!(!LicenseManager::is_licensed());
    // More threads than the restricted instance allows: clamped, with a warning, and
    // the calling thread owns the engine.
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
    assert_eq!(engine.owner_thread(), Some(std::thread::current().id()));
    assert!(engine.usable_here());
    let points = [check_sa(old_code::MW), check_sa(MZ)];
    let results = engine.evaluate(&points, &[1e-13, 1e-13]).unwrap();
    for (result, reference) in results.iter().zip([&CHECK_SA_W, &CHECK_SA_Z]) {
        assert!(worst(result.as_ref().unwrap(), reference) < 1e-12);
    }
    // One thread as requested: no warning.
    let single = Arc::new(
        EwEngine::new(
            Arc::new(shipped_bank()),
            EngineOptions {
                threads: 1,
                ..EngineOptions::default()
            },
        )
        .unwrap(),
    );
    assert!(single.warnings().is_empty());
    let again = single.evaluate(&points[..1], &[1e-13]).unwrap();
    assert!(worst(again[0].as_ref().unwrap(), &CHECK_SA_W) < 1e-12);
    println!("unlicensed child: clamped to one thread and reproduced check_sa");

    // Another thread: every evaluating entry point returns Error::Unsupported instead
    // of touching Symbolica (which would abort the process), and so do building a
    // second engine and deriving parameters there.
    let shared = single.clone();
    let point = check_sa(MZ);
    // Parameters are derived symbolically: build them on this thread.
    let parameters = old_code::parameters();
    let provider = Arc::new(EwProvider::with_engine(&parameters, single.clone()));
    let worker_provider = provider.clone();
    let worker_parameters = parameters.clone();
    let refused = std::thread::spawn(move || {
        let provider = worker_provider;
        assert!(!shared.usable_here());
        let evaluate = shared.evaluate(std::slice::from_ref(&point), &[1e-6]);
        let fixed = shared.evaluate_fixed(
            std::slice::from_ref(&point),
            shared.options().kernel,
            Arithmetic::Double,
        );
        let study = shared.cost_study(&point, shared.options().kernel);
        let another = EwEngine::new(Arc::new(PointBank::new()), EngineOptions::default());
        assert_eq!(provider.thread_affinity(), shared.owner_thread());
        let points =
            KinematicsBatch::from_s_t(vec![CHECK_SA_S], vec![CHECK_SA_T], MH * MH).unwrap();
        let per_point =
            provider.form_factors_estimated_per_point(Contribution::EwW, &points, &[1e-6]);
        let derived = Parameters::new(worker_parameters.inputs().clone());
        let from_bank = EwProvider::from_bank(
            &worker_parameters,
            Arc::new(PointBank::new()),
            EngineOptions::default(),
        );
        let messages: Vec<String> = [
            evaluate.map(|_| ()),
            fixed.map(|_| ()),
            study.map(|_| ()),
            another.map(|_| ()),
            per_point.map(|_| ()),
            derived.map(|_| ()),
            from_bank.map(|_| ()),
        ]
        .into_iter()
        .map(|result| match result {
            Err(error @ Error::Unsupported(_))
                if pp_hj::symbolic_guard::is_licence_error(&error) =>
            {
                error.to_string()
            }
            other => panic!("expected the licence error, got {other:?}"),
        })
        .collect();
        // HEFT and the top loop need no Symbolica: a matrix element built from the
        // derived parameters works here.
        let heft = MatrixElement::new(worker_parameters)
            .evaluate(
                &[Term::heft_squared()],
                &points,
                AlphaS::Reference,
                HelicitySelection::Summed,
            )
            .expect("HEFT on another thread");
        assert!(heft[0][0] > 0.0);
        messages
    })
    .join()
    .expect("the other thread returns errors instead of aborting");
    for message in &refused {
        assert!(
            message.contains("SYMBOLICA_LICENSE") && message.contains("one thread"),
            "{message}"
        );
    }
    println!(
        "unlicensed child: another thread got {} errors",
        refused.len()
    );

    // MatrixElement with a private pool (2 threads, a batch large enough for the pool):
    // the electroweak provider claims the calling thread (the owner), so the whole batch
    // runs there; from another thread it is refused.
    let pooled = Arc::new(
        MatrixElement::new(parameters.clone())
            .with_provider(Contribution::EwW, provider.clone())
            .with_provider(Contribution::EwZ, provider.clone())
            .with_threads(2)
            .unwrap(),
    );
    let n = pp_hj::matrix_element::MIN_PARALLEL_BATCH;
    let s: Vec<f64> = (0..n).map(|i| 4.0e5 + 1.0e3 * i as f64).collect();
    let t: Vec<f64> = s.iter().map(|s| -0.3 * s).collect();
    let batch = KinematicsBatch::from_s_t(s, t, MH * MH).unwrap();
    let values = pooled
        .evaluate(
            &[Term::ew_squared()],
            &batch,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .expect("MatrixElement with 2 threads on the owner thread");
    assert!(values[0].iter().all(|v| v.is_finite() && *v > 0.0));
    let elsewhere = {
        let pooled = pooled.clone();
        let batch = batch.clone();
        std::thread::spawn(move || {
            pooled.evaluate(
                &[Term::ew_squared()],
                &batch,
                AlphaS::Reference,
                HelicitySelection::Summed,
            )
        })
        .join()
        .expect("no abort")
    };
    assert!(
        matches!(&elsewhere, Err(error) if pp_hj::symbolic_guard::is_licence_error(error)),
        "{elsewhere:?}"
    );
    println!(
        "unlicensed child: MatrixElement with 2 threads evaluated {n} points on the owner \
         thread and was refused elsewhere"
    );
    println!("unlicensed child: no abort");
}

/// Without a Symbolica licence the engine must never abort the process (an unlicensed
/// Symbolica aborts when a second thread uses it): it clamps to one thread, evaluates on
/// the thread that built it, and returns `Error::Unsupported` on any other thread.
/// Tested in a child process of this test binary with a private Symbolica lock
/// directory, so that unlicensed processes of other users of the account do not
/// interfere.
#[test]
fn unlicensed_symbolica_runs_on_one_thread() {
    let _threads = take_threads(1);
    let locks = std::env::temp_dir().join(format!("pp_hj_ew_locks_{}", std::process::id()));
    std::fs::create_dir_all(&locks).unwrap();
    // Symbolica accepts a lock directory only if no one else can access it.
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        std::fs::set_permissions(&locks, std::fs::Permissions::from_mode(0o700)).unwrap();
    }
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
        .env("SYMBOLICA_LOCK_DIR", &locks)
        .output()
        .unwrap();
    let _ = std::fs::remove_dir_all(&locks);
    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    println!("{stdout}");
    assert!(
        output.status.success()
            && stdout.contains("unlicensed child: clamped to one thread")
            && stdout.contains("another thread got 7 errors")
            && stdout.contains("MatrixElement with 2 threads evaluated 64 points")
            && stdout.contains("unlicensed child: no abort"),
        "child failed ({:?}):\n{stdout}\n{stderr}",
        output.status
    );
    assert!(stderr.contains("Symbolica is not licensed"), "{stderr}");
}

/// Results written back into the bank, saved and reloaded, serve later evaluations as
/// nearer sources.
#[test]
fn grown_bank_serves_later_evaluations() {
    let _threads = take_threads(threads());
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
        EwPoint::from_invariants(s, t, MH * MH - s - t, MH * MH, old_code::MW * old_code::MW)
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
        old_code::MW * old_code::MW,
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
    let _threads = take_threads(threads());
    let empty = EwEngine::new(Arc::new(PointBank::new()), EngineOptions::default()).unwrap();
    let started = std::time::Instant::now();
    let result = empty
        .evaluate(&[check_sa(old_code::MW)], &[1e-6])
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
    let provider = EwProvider::with_engine(&Parameters::new(pp_hj::params::SmInputs::electroweak_reference()).unwrap(), engine);
    let points = KinematicsBatch::from_s_t(vec![CHECK_SA_S], vec![CHECK_SA_T], MH * MH).unwrap();
    assert!(matches!(
        provider.form_factors(Contribution::Heft, &points),
        Err(Error::Unsupported(_))
    ));
}

/// The point exactly as the old `expew.wls` built it: decimal `s`, `t` and `mV` as given
/// on its command line (here the shortest decimals of the `f64` values), `mH` the `f64`
/// 125.09, `s / mV^2` and `t / mV^2` rationalised within an absolute `1e-16`
/// (`Rationalize[x, 10^-16]`), the mass ratio of its grid ([`old_code::grid_point`]). Near
/// `u = 0` the choice of these roundings moves `u / mV^2` by up to `|s| / mV^2 1e-16`.
fn old_code_point(s: f64, t: f64, boson: &str) -> EwPoint {
    use pp_hj::params::{decimal, decimal_from_f64};
    let mv = decimal(if boson == "W" {
        "80.38499404477372"
    } else {
        "91.1876"
    })
    .unwrap();
    let mv2 = &mv * &mv;
    let rationalize = |x: Rational| {
        let tolerance = &Rational::from((1, 10_000_000_000_000_000i64)) / &x.abs();
        x.round(&tolerance)
    };
    let s_over = rationalize(&decimal_from_f64(s).unwrap() / &mv2);
    let t_over = rationalize(&decimal_from_f64(t).unwrap() / &mv2);
    let mh = Rational::try_from(MH).unwrap();
    old_code::grid_point(&s_over * &mv2, &t_over * &mv2, &mh * &mh, mv2)
}

fn reference_of<'a>(
    w: &'a [&'static str; 8],
    z: &'a [&'static str; 8],
    boson: &str,
) -> &'a [&'static str; 8] {
    if boson == "W" { w } else { z }
}

fn reference_text(numbers: &[&'static str; 8], index: usize) -> &'static str {
    numbers[index]
}

/// One old-code result: `s`, `t` in GeV^2 and the four real then four imaginary parts of
/// the W and of the Z form factors printed by the original `expew.wls` (its parameter
/// card).
struct OldCode {
    s: f64,
    t: f64,
    w: [&'static str; 8],
    z: [&'static str; 8],
}

/// Old-code results (original `expew.wls`, Mathematica 15 on this host, its card,
/// 2026-11-28; raw outputs in `SCRATCHPAD/work/ew2/oracle/`) at nine new points.
const ORACLE_ROOT6: [OldCode; 9] = [
    OldCode {
        // old code: W 248.36 s, Z 266.22 s
        s: 1000000.0,
        t: -5000.0,
        w: [
            "2.3811901474022195e-12",
            "1.2148548486052961e-14",
            "-2.768597895644186e-12",
            "2.4095310830657864e-12",
            "-1.5749998677950363e-11",
            "-7.766045377792658e-14",
            "-1.8871951569774275e-12",
            "-1.5641777526251584e-11",
        ],
        z: [
            "6.824764721204843e-13",
            "3.687315508685702e-15",
            "-2.3738810696406526e-12",
            "7.13132360497295e-13",
            "-1.0657769021292172e-11",
            "-5.259310627931097e-14",
            "-1.4419546533371239e-12",
            "-1.0588576101327582e-11",
        ],
    },
    OldCode {
        // old code: W 187.24 s, Z 183.74 s
        s: 1000000.0,
        t: -12000.0,
        w: [
            "7.516467954867665e-13",
            "9.583086048299684e-15",
            "-1.0783040549782034e-12",
            "7.788576956658774e-13",
            "-5.383942998271413e-12",
            "-6.298791684809234e-14",
            "-6.566995114430352e-13",
            "-5.317587353547641e-12",
        ],
        z: [
            "2.4936884077504146e-13",
            "3.525267970783574e-15",
            "-9.284669297374882e-13",
            "2.7450017195537853e-13",
            "-3.751572949281244e-12",
            "-4.393710708127868e-14",
            "-5.104410832033818e-13",
            "-3.707215228074572e-12",
        ],
    },
    OldCode {
        // old code: W 49.53 s, Z 49.05 s
        s: 250000.0,
        t: -2000.0,
        w: [
            "8.277471210591429e-12",
            "6.8523476457602e-14",
            "-1.3436380571496308e-11",
            "8.444878838396424e-12",
            "-4.600683372867869e-11",
            "-3.609121490153428e-13",
            "-4.773351618363093e-12",
            "-4.559631953942715e-11",
        ],
        z: [
            "2.413011041774484e-12",
            "2.1899149067386e-14",
            "-1.0637412008359127e-11",
            "2.5892287952932167e-12",
            "-3.0395296368594775e-11",
            "-2.394895603935003e-13",
            "-2.7331847540252125e-12",
            "-3.018789459429164e-11",
        ],
    },
    OldCode {
        // old code: W 21.08 s, Z 27.81 s
        s: 40000.0,
        t: -8000.0,
        w: [
            "3.1927213771040217e-12",
            "1.1643950730855664e-12",
            "-2.8142308398819008e-12",
            "4.99677839987815e-12",
            "-1.0873209997871086e-11",
            "-2.164701341789248e-12",
            "2.5619085396627844e-12",
            "-1.3683253311502755e-11",
        ],
        z: [
            "1.5034326026596113e-12",
            "6.212422585991209e-13",
            "-1.6207225120372547e-12",
            "2.5370148548317682e-12",
            "-7.495995905981427e-12",
            "-1.596579296277482e-12",
            "2.0628225474023368e-12",
            "-9.639107516926964e-12",
        ],
    },
    OldCode {
        // old code: W 19.5 s, Z 18.8 s
        s: 16000.0,
        t: -150.0,
        w: [
            "1.575268461392522e-10",
            "2.872191317214311e-12",
            "-4.009103641368011e-12",
            "2.792767851198803e-10",
            "-7.320698272701936e-10",
            "-8.359913774662393e-12",
            "9.641565525690093e-12",
            "-1.2570525950051974e-9",
        ],
        z: [
            "3.967598938988012e-11",
            "8.27681370555565e-13",
            "-1.1877684415256162e-12",
            "7.445539428482009e-11",
            "-4.701726046646218e-10",
            "-5.306177368973333e-12",
            "6.057880933771531e-12",
            "-8.123156136075666e-10",
        ],
    },
    OldCode {
        // old code: W 366.14 s, Z 427.33 s
        s: 1000000.0,
        t: -10.0,
        w: [
            "2.337639689507821e-9",
            "2.3373570633089055e-14",
            "-1.4703897053397849e-9",
            "2.3375030609360986e-9",
            "-1.0954772928257226e-8",
            "-1.0953598568419358e-13",
            "-1.0990865463475982e-9",
            "-1.0954190107265737e-8",
        ],
        z: [
            "5.863130259301178e-10",
            "5.863509898770425e-15",
            "-1.253452319539406e-9",
            "5.863349208045904e-10",
            "-7.035532017596874e-9",
            "-7.034840886091978e-14",
            "-8.243950393502149e-10",
            "-7.035188783897475e-9",
        ],
    },
    OldCode {
        // old code: W 378.9 s, Z 420.41 s
        s: 4000000.0,
        t: -3984302.4919,
        w: [
            "5.7054811608303514e-15",
            "1.2815451271620054e-10",
            "-5.682288477642225e-15",
            "4.545947739727079e-10",
            "-2.7258358988129626e-14",
            "1.3599817906615187e-10",
            "2.714824325823957e-14",
            "-2.1718849116633948e-9",
        ],
        z: [
            "1.4246305977779279e-15",
            "1.1391431891885667e-10",
            "-1.4189913296571448e-15",
            "1.1352158652964127e-10",
            "-1.752313188845709e-14",
            "1.1152940960991595e-10",
            "1.7452408457322647e-14",
            "-1.3962693611845731e-9",
        ],
    },
    OldCode {
        // old code: W 26.59 s, Z 25.36 s
        s: 90000.0,
        t: -3000.0,
        w: [
            "6.182811586199388e-12",
            "2.349379605599457e-13",
            "-1.0737589266768534e-11",
            "6.680418044014586e-12",
            "-2.991407378653002e-11",
            "-9.607583928248794e-13",
            "2.347213202503222e-13",
            "-2.9651799211092e-11",
        ],
        z: [
            "2.2387767955782685e-12",
            "9.81582388896189e-14",
            "-7.587682321719581e-12",
            "2.620010083102829e-12",
            "-1.9937042793936504e-11",
            "-6.521715391556758e-13",
            "1.1722830080649908e-12",
            "-1.9922414699955043e-11",
        ],
    },
    OldCode {
        // old code: W 18.71 s, Z 19.67 s
        s: 20000.0,
        t: -2000.0,
        w: [
            "1.2488929938585251e-11",
            "2.8963501010471496e-12",
            "-3.5098540994917092e-12",
            "2.5071025584990033e-11",
            "-5.335191222469e-11",
            "-6.282796323566174e-12",
            "6.745285430087057e-12",
            "-9.072866052436732e-11",
        ],
        z: [
            "3.687000616463439e-12",
            "1.079596391441765e-12",
            "-1.3276554169023326e-12",
            "8.812532991814217e-12",
            "-3.485278649228209e-11",
            "-4.259707703153778e-12",
            "4.586777802113117e-12",
            "-6.073493136884251e-11",
        ],
    },
];

/// The old code at new points where a crossed non-planar vector lies on the side
/// `4 - b + s > 0` (`|t|` or `|u|` below `(4 - b) mV^2`, (101 GeV)^2 for the W and
/// (133 GeV)^2 for the Z), which the seeds cannot reach and round 1 never validated:
/// central, soft and collinear points for both bosons, and one point that lies on the
/// other side for the W only. The engine uses the shipped bank, or the full grid when
/// `PPHJ_FULL_GRID` is set; points are built as the old code built them.
#[test]
fn old_code_in_the_root6_chamber() {
    let _threads = take_threads(threads());
    compare_with_old_code_in_the_root6_chamber(false);
}

/// [`old_code_in_the_root6_chamber`], and where the old code differs from pp_hj by more
/// than ten times pp_hj's estimate (soft and collinear points), a much more precise
/// pp_hj evaluation decides: pp_hj must agree with it within its estimate in the Gram
/// norm and within its absolute bound per form factor.
#[test]
#[ignore = "precise references at the soft and collinear points: about 20 CPU-minutes"]
fn old_code_root6_disagreements_are_decided() {
    let _threads = take_threads(threads());
    compare_with_old_code_in_the_root6_chamber(true);
}

fn compare_with_old_code_in_the_root6_chamber(decide: bool) {
    let engine = match std::env::var("PPHJ_FULL_GRID") {
        Ok(directory) => {
            let bank = PointBank::new();
            for file in ["planar-full.pphj", "nonplanar-full.pphj"] {
                bank.load(format!("{directory}/{file}")).unwrap();
            }
            Arc::new(
                EwEngine::new(
                    Arc::new(bank),
                    EngineOptions {
                        threads: threads(),
                        ..EngineOptions::default()
                    },
                )
                .unwrap(),
            )
        }
        Err(_) => shipped_engine(),
    };
    let mut failures = Vec::new();
    let mut root6 = 0;
    for point in &ORACLE_ROOT6 {
        for (boson, mv, reference) in [("W", old_code::MW, &point.w), ("Z", MZ, &point.z)] {
            let exact = old_code_point(point.s, point.t, boson);
            let u = MH * MH - point.s - point.t;
            let limit = (4.0 - MH * MH / (mv * mv)) * mv * mv;
            if point.t.abs() < limit || u.abs() < limit {
                root6 += 1;
            }
            let estimate = evaluate(&engine, &exact, 1e-12);
            let mut worst: f64 = 0.0;
            for i in 0..4 {
                let value = &estimate.projection.values[i];
                for (part, text) in [(&value.re, reference[i]), (&value.im, reference[i + 4])] {
                    let old = Float::parse(text, Some(128)).unwrap();
                    worst = worst.max(((part.clone() - &old) / &old).to_f64().abs());
                }
            }
            println!(
                "s={:e} t={:e} {boson}: max |value/old - 1| = {worst:.2e}; estimate {:.1e}; {:.3} CPU-s; rung {:?}",
                point.s,
                point.t,
                estimate.projection.relative_error,
                estimate.cpu_seconds(),
                estimate.rung
            );
            // Where the old code differs by more than ten times the estimate (and beyond the
            // digits it prints), decide with a much more precise evaluation of pp_hj
            // (MPFR kernel at 24 digits, or 22/20 where the sources do not allow 24,
            // 320-bit projection): pp_hj must agree with it within its estimate.
            if decide && worst > (10.0 * estimate.projection.relative_error).max(1e-14) {
                let mut reference = None;
                for digits in [24, 22, 20] {
                    let attempt = engine
                        .evaluate_fixed(
                            std::slice::from_ref(&exact),
                            pp_hj::ew::engine::KernelSettings {
                                digits,
                                guard_digits: 16,
                                series_order: 80,
                                max_steps: 800,
                            },
                            Arithmetic::Multiple(320),
                        )
                        .unwrap()
                        .pop()
                        .unwrap();
                    if let Ok(result) = attempt {
                        reference = Some(result);
                        break;
                    }
                }
                let reference = reference.expect("a precise reference at 20 digits or more");
                let (mut ours, mut old_vs_reference) = (0.0f64, 0.0f64);
                for i in 0..4 {
                    let value = &estimate.projection.values[i];
                    let precise = &reference.projection.values[i];
                    for (part, exact_part, text) in [
                        (
                            &value.re,
                            &precise.re,
                            reference_text(reference_of(&point.w, &point.z, boson), i),
                        ),
                        (
                            &value.im,
                            &precise.im,
                            reference_text(reference_of(&point.w, &point.z, boson), i + 4),
                        ),
                    ] {
                        let old = Float::parse(text, Some(128)).unwrap();
                        ours = ours.max(((part.clone() - exact_part) / exact_part).to_f64().abs());
                        old_vs_reference = old_vs_reference
                            .max(((exact_part.clone() - &old) / &old).to_f64().abs());
                    }
                }
                // The estimate is defined in the helicity-summed Gram norm; a small
                // component can carry a larger relative error.
                let gram = gram_difference(
                    &estimate.projection.values,
                    &reference.projection.values,
                    exact.point(),
                );
                println!(
                    "    precise pp_hj (estimate {:.1e}): pp_hj vs precise: Gram norm {gram:.2e}, \
                     largest component {ours:.2e}; old code vs precise: largest component {old_vs_reference:.2e}",
                    reference.relative_error()
                );
                assert!(gram <= estimate.projection.relative_error + reference.relative_error());
                // Per form factor, the absolute bounds hold as well.
                for i in 0..4 {
                    let value = &estimate.projection.values[i];
                    let precise = &reference.projection.values[i];
                    let difference = (value.re.clone() - &precise.re)
                        .to_f64()
                        .hypot((value.im.clone() - &precise.im).to_f64());
                    let bound = estimate.projection.absolute_errors[i]
                        + reference.projection.absolute_errors[i];
                    println!(
                        "    F{}: |difference| {difference:.2e}, bound {bound:.2e}",
                        i + 1
                    );
                    assert!(difference <= bound, "F{}", i + 1);
                }
            }
            if !(worst <= 1e-10) {
                failures.push(format!("s={} t={} {boson}: {worst:.2e}", point.s, point.t));
            }
        }
    }
    assert!(root6 >= 16, "{root6} evaluations in the root-6 chamber");
    assert!(failures.is_empty(), "{failures:?}");
}

/// W mass of the default parameter card.
const MW_DEFAULT: f64 = 80.385;

/// The verifier's hard points: outside the supported region they fail at once; with the
/// region check off, and at an absurd tolerance, a point stops at its work budget (and
/// at the wall-time cap when that is the tighter limit); next to the root-6 branch
/// surface, where no source lies within reach, the higher rungs are skipped instead of
/// burning minutes.
#[test]
fn hard_points_return_within_the_budget() {
    let _threads = take_threads(threads());
    use std::time::{Duration, Instant};
    let mh2 = MH * MH;
    let mw2 = MW_DEFAULT * MW_DEFAULT;
    let budget = Duration::from_secs(10);
    // Slack for the last kernel chart (MPFR charts take up to a few seconds) and the
    // final projection on a loaded host.
    let slack = Duration::from_secs(20);
    // A work budget of 500 units (about 5 CPU-s per vector).
    let work = 500;
    let unchecked = EwEngine::new(
        Arc::new(shipped_bank()),
        EngineOptions {
            threads: threads(),
            work_budget: work,
            supported_region: None,
            ..EngineOptions::default()
        },
    )
    .unwrap();
    // Collinear u = -1e-4 GeV^2 at s = 4e6 GeV^2 (556-662 s in round 2).
    let (s, u) = (4.0e6, -1.0e-4);
    let collinear = EwPoint::from_invariants(s, mh2 - s - u, u, mh2, mw2).unwrap();
    // Built before the stopwatch starts (the first use builds the shared engine), so that
    // the timing does not depend on the order of the tests.
    let engine = shipped_engine();
    let started = Instant::now();
    let refused = engine
        .evaluate(std::slice::from_ref(&collinear), &[1e-6])
        .unwrap()
        .pop()
        .unwrap();
    let elapsed = started.elapsed();
    assert!(
        matches!(&refused, Err(Error::Kinematics(m)) if m.contains("collinear")),
        "{refused:?}"
    );
    assert!(elapsed < Duration::from_millis(200), "{elapsed:?}");
    let started = Instant::now();
    let outcome = unchecked
        .evaluate_outcomes(std::slice::from_ref(&collinear), &[1e-6])
        .unwrap()
        .pop()
        .unwrap();
    let elapsed = started.elapsed();
    println!(
        "collinear u = -1e-4 at s = 4e6 without the region check, work budget {work}: {:.1} s \
         wall, {:.1} CPU-s, {} work units, {}",
        elapsed.as_secs_f64(),
        outcome.cpu_seconds(),
        outcome.work,
        match &outcome.result {
            Ok(e) => format!(
                "value with estimate {:.2e}, met {}",
                e.relative_error(),
                e.met
            ),
            Err(error) => format!(
                "error: {}",
                &error.to_string()[..200.min(error.to_string().len())]
            ),
        }
    );
    // Each vector's first round may use the whole budget; one attempt may end above it.
    assert!(outcome.work <= 8 * work, "{}", outcome.work);
    assert!(outcome.cpu_seconds() > 0.0);
    if let Err(error) = &outcome.result {
        assert!(
            matches!(error, Error::Cache(m) if m.contains("budget")),
            "{error}"
        );
    }
    // The wall-time cap still bounds a point whose work budget is far away.
    let capped = EwEngine::new(
        Arc::new(shipped_bank()),
        EngineOptions {
            threads: threads(),
            work_budget: u64::MAX,
            escalation_budget: budget,
            supported_region: None,
            ..EngineOptions::default()
        },
    )
    .unwrap();
    let started = Instant::now();
    let outcome = capped
        .evaluate(std::slice::from_ref(&collinear), &[1e-6])
        .unwrap()
        .pop()
        .unwrap();
    let elapsed = started.elapsed();
    println!(
        "the same point with a {budget:?} wall-time cap and no work budget: {:.1} s wall",
        elapsed.as_secs_f64()
    );
    assert!(elapsed <= budget + slack, "{elapsed:?}");
    if let Err(error) = &outcome {
        assert!(
            matches!(error, Error::Cache(m) if m.contains("budget")),
            "{error}"
        );
    }
    // Within 1e-12 of the root-6 branch surface |t| = (4 - b) mV^2 at s = 1e6 GeV^2
    // (72-79 s to an error in round 2, all of it in the checked rung).
    let b = mh2 / mw2;
    for side in [1.0 + 1e-12, 1.0 - 1e-12] {
        let s = 1.0e6;
        let t = -(4.0 - b) * mw2 * side;
        let point = EwPoint::from_invariants(s, t, mh2 - s - t, mh2, mw2).unwrap();
        let started = Instant::now();
        let outcome = shipped_engine()
            .evaluate(std::slice::from_ref(&point), &[1e-6])
            .unwrap()
            .pop()
            .unwrap();
        let elapsed = started.elapsed();
        println!(
            "root-6 surface (1 {:+.0e}): {:.2} s wall, {}",
            side - 1.0,
            elapsed.as_secs_f64(),
            match &outcome {
                Ok(e) => format!("value with estimate {:.2e}", e.relative_error()),
                Err(error) => format!(
                    "error: {}",
                    &error.to_string()[..160.min(error.to_string().len())]
                ),
            }
        );
        assert!(elapsed < Duration::from_secs(15), "{elapsed:?}");
        if let Err(error) = &outcome {
            let message = error.to_string();
            assert!(
                message.contains("Checked skipped") || message.contains("skipped"),
                "{message}"
            );
        }
    }
    // An absurd tolerance at check_sa (131 s in round 2): the best value, not an error.
    let tight = EwEngine::new(
        Arc::new(shipped_bank()),
        EngineOptions {
            threads: threads(),
            work_budget: work,
            ..EngineOptions::default()
        },
    )
    .unwrap();
    let point = EwPoint::from_invariants(
        CHECK_SA_S,
        CHECK_SA_T,
        mh2 - CHECK_SA_S - CHECK_SA_T,
        mh2,
        mw2,
    )
    .unwrap();
    for tolerance in [1e-300, 1e-40] {
        let started = Instant::now();
        let estimate = evaluate(&tight, &point, tolerance);
        let elapsed = started.elapsed();
        println!(
            "check_sa at tolerance {tolerance:e}: {:.1} s wall, estimate {:.2e}, met {}, {} escalations, \
             {:.1} CPU-s ({:.1} discarded), {} work units",
            elapsed.as_secs_f64(),
            estimate.relative_error(),
            estimate.met,
            estimate.escalations.len(),
            estimate.cpu_seconds(),
            estimate.discarded.cpu_seconds(),
            estimate.work
        );
        assert!(!estimate.met);
        assert!(estimate.relative_error() < 1e-12);
        assert!(estimate.work <= 8 * work, "{}", estimate.work);
        assert!(elapsed <= budget + slack, "{elapsed:?}");
    }
}

/// The work budget makes the outcome at hard points independent of the host's load and
/// of the number of threads: the same point with the same budget gives bit-identical
/// values, estimates and work on 1 and on several threads, and twice in a row.
#[test]
fn work_budget_makes_hard_points_reproducible() {
    let _threads = take_threads(threads());
    let mh2 = MH * MH;
    let mw2 = MW_DEFAULT * MW_DEFAULT;
    let engine = |threads: usize| {
        EwEngine::new(
            Arc::new(shipped_bank()),
            EngineOptions {
                threads,
                work_budget: 400,
                ..EngineOptions::default()
            },
        )
        .unwrap()
    };
    let (one, several) = (engine(1), engine(threads()));
    let check = EwPoint::from_invariants(
        CHECK_SA_S,
        CHECK_SA_T,
        mh2 - CHECK_SA_S - CHECK_SA_T,
        mh2,
        mw2,
    )
    .unwrap();
    let soft_s = mh2 * (1.0 + 3e-6);
    let soft_t = -(soft_s - mh2) / 3.0;
    let soft = EwPoint::from_invariants(soft_s, soft_t, mh2 - soft_s - soft_t, mh2, mw2).unwrap();
    let points = [check, soft];
    let tolerances = [1e-40, 1e-6];
    let describe = |outcome: &pp_hj::ew::engine::PointOutcome| match &outcome.result {
        Ok(e) => format!(
            "work {} values {:?} estimate {:e} met {} escalations {:?}",
            outcome.work,
            e.form_factors
                .values
                .iter()
                .map(|v| (v.re.to_bits(), v.im.to_bits()))
                .collect::<Vec<_>>(),
            e.relative_error(),
            e.met,
            e.escalations
        ),
        Err(error) => format!("work {} error {error}", outcome.work),
    };
    let started = std::time::Instant::now();
    let outcomes = several.evaluate_outcomes(&points, &tolerances).unwrap();
    println!(
        "{:.1} s wall; CPU per point {:?}",
        started.elapsed().as_secs_f64(),
        outcomes.iter().map(|o| o.cpu_seconds()).collect::<Vec<_>>()
    );
    let first: Vec<String> = outcomes.iter().map(describe).collect();
    let again: Vec<String> = several
        .evaluate_outcomes(&points, &tolerances)
        .unwrap()
        .iter()
        .map(describe)
        .collect();
    let single: Vec<String> = points
        .iter()
        .zip(tolerances)
        .map(|(point, tolerance)| {
            describe(
                &one.evaluate_outcomes(std::slice::from_ref(point), &[tolerance])
                    .unwrap()[0],
            )
        })
        .collect();
    for line in &first {
        println!("{}", &line[..line.len().min(300)]);
    }
    assert_eq!(first, again);
    assert_eq!(first, single);
}

/// A transport whose steps were cut by the point's remaining work and that reaches that
/// cut is a step-limit failure, not the end of the budget: the rung goes on with nearer
/// sources and then escalates while work remains (it used to stop the vector at once,
/// skipping the higher rungs with most of the budget left).
#[test]
fn capped_steps_do_not_end_the_rung() {
    let _threads = take_threads(threads());
    let mh2 = MH * MH;
    let mw2 = MW_DEFAULT * MW_DEFAULT;
    let budget = 1500;
    let engine = EwEngine::new(
        Arc::new(shipped_bank()),
        EngineOptions {
            threads: threads(),
            work_budget: budget,
            supported_region: None,
            ..EngineOptions::default()
        },
    )
    .unwrap();
    // Collinear, y = 2e-10 at s = 1e8 GeV^2: the production rung's transports need more
    // than the 33 steps a budget of 1,500 units pays for at RustFlow's MPFR fallback.
    let (s, t) = (1.0e8, -1.999687049838e-2);
    let point = EwPoint::from_invariants(s, t, mh2 - s - t, mh2, mw2).unwrap();
    let outcome = engine
        .evaluate_outcomes(std::slice::from_ref(&point), &[1e-6])
        .unwrap()
        .pop()
        .unwrap();
    let history = match &outcome.result {
        Ok(estimate) => estimate.escalations.join("; "),
        Err(error) => error.to_string(),
    };
    println!("work {} of {budget} per phase: {history}", outcome.work);
    assert!(history.contains("all that the point's remaining work allowed"));
    assert!(!history.contains("the end of the point's"), "{history}");
    // The higher rung was tried.
    assert!(history.contains("KernelEscalated"), "{history}");
    assert!(outcome.work <= 7 * budget, "{}", outcome.work);
}

/// A point that fails still reports the time and work it took, and a served point
/// reports the same through [`EwEngine::evaluate_outcomes`] as through its estimate.
#[test]
fn failed_points_report_their_cost() {
    let _threads = take_threads(threads());
    let mh2 = MH * MH;
    let mw2 = MW_DEFAULT * MW_DEFAULT;
    let (s, t) = (5.1e5, -1.7e5);
    let point = EwPoint::from_invariants(s, t, mh2 - s - t, mh2, mw2).unwrap();
    // Fifty work units: one chart per transport (the allowance is priced at RustFlow's
    // MPFR fallback, 45 units a chart), not enough for this point.
    let starved = EwEngine::new(
        Arc::new(shipped_bank()),
        EngineOptions {
            threads: threads(),
            work_budget: 50,
            ..EngineOptions::default()
        },
    )
    .unwrap();
    let outcome = starved
        .evaluate_outcomes(std::slice::from_ref(&point), &[1e-6])
        .unwrap()
        .pop()
        .unwrap();
    println!(
        "work budget 50: {:.3} CPU-s, {} work units, {:?}",
        outcome.cpu_seconds(),
        outcome.work,
        outcome.result.as_ref().map(|e| e.relative_error())
    );
    assert!(
        matches!(&outcome.result, Err(Error::Cache(m)) if m.contains("budget")),
        "{:?}",
        outcome.result.as_ref().map(|e| e.relative_error())
    );
    assert!(outcome.cpu_seconds() > 0.0);
    assert!(outcome.work > 0);
    let served = shipped_engine()
        .evaluate_outcomes(std::slice::from_ref(&point), &[1e-6])
        .unwrap()
        .pop()
        .unwrap();
    let estimate = served.result.as_ref().unwrap();
    assert!(estimate.met);
    assert_eq!(served.cpu_seconds(), estimate.cpu_seconds());
    assert_eq!(served.work, estimate.work);
    // The vectors and one double-double projection.
    assert_eq!(
        estimate.work,
        estimate.transports.iter().map(|r| r.work).sum::<u64>() + 1
    );
}

/// One unservable point in a batch fails alone: the per-point method evaluates the
/// batch once and returns one result per point.
#[test]
fn per_point_results_keep_the_servable_points() {
    let _threads = take_threads(threads());
    let mh2 = MH * MH;
    let provider = EwProvider::with_engine(&Parameters::new(pp_hj::params::SmInputs::electroweak_reference()).unwrap(), shipped_engine());
    let s = vec![4.0e5, 1.0e6, 4.0e6, 9.0e5];
    let mut t = vec![-1.0e5, -3.0e5, 0.0, -4.0e5];
    t[2] = mh2 - s[2] + 1.0e-4; // u = -1e-4: outside the supported region
    let u: Vec<f64> = s.iter().zip(&t).map(|(s, t)| mh2 - s - t).collect();
    let batch = KinematicsBatch::from_s_t_u(s, t, u, mh2).unwrap();
    let tolerance = vec![1e-6; 4];
    let started = std::time::Instant::now();
    let results = provider
        .form_factors_estimated_per_point(Contribution::EwW, &batch, &tolerance)
        .unwrap();
    println!(
        "per-point batch of 4 with one unservable point: {:.2} s",
        started.elapsed().as_secs_f64()
    );
    assert_eq!(results.len(), 4);
    for (index, result) in results.iter().enumerate() {
        match (index, result) {
            (2, Err(Error::Kinematics(message))) => assert!(message.contains("collinear")),
            (2, other) => panic!("point 2 should fail: {other:?}"),
            (_, Ok(estimate)) => assert!(estimate.relative_error <= 1e-6),
            (_, Err(error)) => panic!("point {index}: {error}"),
        }
    }
    // The whole-batch method fails naming the point.
    let error = provider
        .form_factors_estimated(Contribution::EwW, &batch, &tolerance)
        .unwrap_err();
    assert!(error.to_string().contains("point 2"), "{error}");
    // Outer errors only for the whole call.
    assert!(matches!(
        provider.form_factors_estimated_per_point(Contribution::EwW, &batch, &tolerance[..3]),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        provider.form_factors_estimated_per_point(Contribution::Heft, &batch, &tolerance),
        Err(Error::Unsupported(_))
    ));
}

/// Every point is evaluated at its exact mass ratio, from sources at the stored ratio. A
/// shift of the mass ratio to the stored one (as the old code made: `s` and `t` kept, `u`
/// absorbing it; or `t` and `u` kept; and the Bose mirror of the first) changes the
/// amplitude by no more than the displacement bound (`DISPLACEMENT_SENSITIVITY` times
/// the transport cost between the two points, what the engine adds to its estimate for an
/// inconsistent closure) plus the two evaluations' own estimates.
#[test]
fn a_shift_of_the_mass_ratio_stays_within_the_displacement_bound() {
    use pp_hj::ew::engine::DISPLACEMENT_SENSITIVITY;
    let _threads = take_threads(threads());
    let mh2 = MH * MH;
    let engine = shipped_engine();
    let mut largest_ratio: f64 = 0.0;
    for (card, mv) in [
        ("old card W", old_code::MW),
        ("default W", MW_DEFAULT),
        ("Z", MZ),
    ] {
        for (s, t) in [(1.0e6, -2.0e5), (2.0e4, -1.0e2), (1.6e4, -0.5)] {
            let u = mh2 - s - t;
            let mv2 = mv * mv;
            let exact = EwPoint::from_invariants(s, t, u, mh2, mv2).unwrap();
            let exact_estimate = evaluate(&engine, &exact, 1e-8);
            assert_eq!(exact_estimate.displacement, Default::default());
            assert!(exact_estimate.met);
            // Sources at the stored ratio serve the exact point.
            assert!(
                exact_estimate.transports.iter().all(|r| r.same_mass_ratio),
                "{card} ({s}, {t})"
            );
            // Shifted points at the stored ratio and the points at the requested masses
            // they shift.
            let keeping_s_t = old_code::grid_point_f64(s, t, mh2, mv2);
            let at_masses =
                EwPoint::from_rationals(rational(s), rational(t), rational(mh2), rational(mv2))
                    .unwrap();
            let cases = [
                (
                    "t and u kept",
                    old_code::grid_point_keeping_t_u(t, u, mh2, mv2),
                    exact.clone(),
                ),
                ("s and t kept", keeping_s_t.clone(), at_masses.clone()),
                (
                    "s and t kept, mirrored",
                    keeping_s_t.mirrored(),
                    at_masses.mirrored(),
                ),
            ];
            for (name, shifted, requested) in cases {
                let truth = evaluate(&engine, &requested, 1e-12);
                let cost = engine.displacement_cost(&shifted, &requested);
                assert!(cost > 0.0 && cost.is_finite(), "{card} {name}");
                for tolerance in [1e-8, 1e-6] {
                    let estimate = evaluate(&engine, &shifted, tolerance);
                    assert_eq!(estimate.displacement, Default::default());
                    let difference = gram_difference(
                        &estimate.projection.values,
                        &truth.projection.values,
                        requested.point(),
                    );
                    let ratio = difference / cost;
                    largest_ratio = largest_ratio.max(ratio);
                    println!(
                        "{card} ({s:.1e}, {t:.1e}) {name} at {tolerance:.0e}: difference \
                         {difference:.2e}, cost {cost:.2e}, ratio to cost {ratio:.2}"
                    );
                    assert!(
                        difference
                            <= DISPLACEMENT_SENSITIVITY * cost
                                + estimate.relative_error()
                                + truth.relative_error(),
                        "{card} {name} {tolerance}"
                    );
                }
            }
        }
    }
    println!("largest difference / cost: {largest_ratio:.2}");
    assert!(largest_ratio * 2.0 <= pp_hj::ew::engine::DISPLACEMENT_SENSITIVITY);
}

/// Points outside the supported region fail in milliseconds with a clear error; points
/// just inside are evaluated.
#[test]
fn points_outside_the_supported_region_fail_at_once() {
    let _threads = take_threads(threads());
    let mh2 = MH * MH;
    let mw2 = MW_DEFAULT * MW_DEFAULT;
    let engine = shipped_engine();
    let soft_s = mh2 * (1.0 + 1e-7);
    // Row 6634 of the old table: soft, small u, beyond what any budget serves.
    let row_6634_s = mh2 / (1.0 - 2.95e-6);
    let row_6634_u = -2.73e-5 * (row_6634_s - mh2);
    let outside = [
        (soft_s, -(soft_s - mh2) / 2.0, "soft"),
        // Small t: y = 1e-12 (the bound is 1e-10 at high energies).
        (1.0e6, -1.0e-6, "collinear"),
        // Small u: y = 2.5e-11 and 1e-8 (the bound is 1e-7 at high energies).
        (4.0e6, mh2 - 4.0e6 + 1.0e-4, "collinear"),
        (1.0e6, mh2 - 1.0e6 + 1.0e-2, "collinear"),
        (row_6634_s, mh2 - row_6634_s - row_6634_u, "collinear"),
    ];
    let points: Vec<EwPoint> = outside
        .iter()
        .map(|&(s, t, _)| EwPoint::from_invariants(s, t, mh2 - s - t, mh2, mw2).unwrap())
        .collect();
    let started = std::time::Instant::now();
    let results = engine.evaluate(&points, &vec![1e-6; points.len()]).unwrap();
    let elapsed = started.elapsed();
    for (result, (s, t, kind)) in results.iter().zip(outside) {
        assert!(
            matches!(result, Err(Error::Kinematics(m)) if m.contains(kind) && m.contains("SupportedRegion")),
            "({s}, {t}): {result:?}"
        );
    }
    assert!(elapsed.as_secs_f64() < 0.2, "{elapsed:?}");
    // Just inside: small t = -1e-2 at s = 1e6 (y = 1e-8).
    let inside = EwPoint::from_invariants(1.0e6, -1.0e-2, mh2 - 1.0e6 + 1.0e-2, mh2, mw2).unwrap();
    let estimate = evaluate(&engine, &inside, 1e-6);
    assert!(estimate.met, "{:?}", estimate.relative_error());
}

/// An `s + t + u` closure off by more than rounding is absorbed into `s` and its effect
/// is reported; a consistent point carries no displacement.
#[test]
fn inconsistent_closure_is_reported() {
    let _threads = take_threads(threads());
    let mh2 = MH * MH;
    let mw2 = MW_DEFAULT * MW_DEFAULT;
    let engine = shipped_engine();
    let (s, t) = (6.0e5, -2.0e5);
    let u = mh2 - s - t;
    let consistent = EwPoint::from_invariants(s, t, u, mh2, mw2).unwrap();
    let off = EwPoint::from_invariants(s * (1.0 + 1e-8), t, u, mh2, mw2).unwrap();
    // The mirrored inconsistency is an input defect too.
    let points = [consistent, off.clone(), off.mirrored()];
    let results = engine.evaluate(&points, &[1e-6; 3]).unwrap();
    let (a, b) = (results[0].as_ref().unwrap(), results[1].as_ref().unwrap());
    assert_eq!(a.displacement, Default::default());
    assert!(b.displacement.cost > 0.0 && b.displacement.relative > 0.0);
    assert_eq!(a.form_factors, b.form_factors);
    for (index, result) in results.iter().enumerate().skip(1) {
        let estimate = result.as_ref().unwrap();
        assert!(estimate.displacement.cost > 0.0, "point {index}");
        assert_eq!(
            estimate.relative_error(),
            estimate.projection.relative_error + estimate.displacement.relative + estimate.conversion,
            "point {index}"
        );
    }
    println!(
        "closure off by 1e-8 s: displacement {:.2e} ({}), cost {:.2e}",
        b.displacement.relative,
        if b.displacement.evaluated {
            "evaluated"
        } else {
            "bound"
        },
        b.displacement.cost
    );
}

/// The compiled evaluator is stored in the cache directory, loaded by later
/// constructions with bit-identical results, and rebuilt when the file is damaged.
#[test]
fn compiled_projection_is_cached_on_disk() {
    let _threads = take_threads(1);
    use pp_hj::ew::projection::{EvaluatorOrigin, HORNER_ITERATIONS};
    let directory = std::env::temp_dir().join(format!("pp_hj_ew_cache_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&directory);
    let built = Projection::with_cache(HORNER_ITERATIONS, Some(&directory)).unwrap();
    let EvaluatorOrigin::Built {
        stored: Some(file), ..
    } = built.origin().clone()
    else {
        panic!("expected a stored build, got {:?}", built.origin());
    };
    let loaded = Projection::with_cache(HORNER_ITERATIONS, Some(&directory)).unwrap();
    assert_eq!(loaded.origin(), &EvaluatorOrigin::Loaded(file.clone()));
    println!(
        "projection: built in {:.2} s, loaded in {:.3} s ({} bytes)",
        built.build_time().as_secs_f64(),
        loaded.build_time().as_secs_f64(),
        std::fs::metadata(&file).unwrap().len()
    );
    assert_eq!(loaded.operations(), built.operations());
    // Same numbers from both, in double-double and MPFR.
    pp_hj::data::install();
    let systems = [
        HiggsJetIntegralSystem::load(plugin_kind(Family::Planar), NAMESPACE).unwrap(),
        HiggsJetIntegralSystem::load(plugin_kind(Family::Nonplanar), NAMESPACE).unwrap(),
    ];
    let point = check_sa(old_code::MW);
    let crossed = crossings(point.point());
    let mut values = Values(17);
    let planar: Vec<CachedBoundary> = crossed
        .iter()
        .map(|c| synthetic(&systems[0], Family::Planar, c, &mut values, 320))
        .collect();
    let nonplanar: Vec<CachedBoundary> = crossed
        .iter()
        .map(|c| synthetic(&systems[1], Family::Nonplanar, c, &mut values, 320))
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
    for arithmetic in [Arithmetic::Double, Arithmetic::Multiple(256)] {
        let a = built
            .evaluate(point.point(), point.mv2(), &masters, arithmetic)
            .unwrap();
        let b = loaded
            .evaluate(point.point(), point.mv2(), &masters, arithmetic)
            .unwrap();
        for (x, y) in a.values.iter().zip(&b.values) {
            assert_eq!(x.re, y.re);
            assert_eq!(x.im, y.im);
        }
        assert_eq!(a.relative_error, b.relative_error);
    }
    // A damaged file is detected and replaced.
    let mut bytes = std::fs::read(&file).unwrap();
    let middle = bytes.len() / 2;
    bytes[middle] ^= 0x10;
    std::fs::write(&file, &bytes).unwrap();
    let rebuilt = Projection::with_cache(HORNER_ITERATIONS, Some(&directory)).unwrap();
    match rebuilt.origin() {
        EvaluatorOrigin::Built {
            stored: Some(_),
            note: Some(note),
        } => assert!(note.contains("digest"), "{note}"),
        other => panic!("expected a rebuild, got {other:?}"),
    }
    assert!(matches!(
        Projection::with_cache(HORNER_ITERATIONS, Some(&directory))
            .unwrap()
            .origin(),
        EvaluatorOrigin::Loaded(_)
    ));
    std::fs::remove_dir_all(&directory).unwrap();
}

/// Write-back stops at its record limit and says so; stored records are trusted at most
/// four digits beyond their claim.
#[test]
fn write_back_limits_and_trust_cap() {
    let _threads = take_threads(threads());
    let bank = Arc::new(shipped_bank());
    let before = bank.total_len();
    let engine = EwEngine::new(
        bank.clone(),
        EngineOptions {
            threads: threads(),
            write_back: Some(WriteBack {
                max_records: 3,
                ..WriteBack::default()
            }),
            ..EngineOptions::default()
        },
    )
    .unwrap();
    let mh2 = MH * MH;
    let (s, t) = (5.1e5, -1.7e5);
    let point = EwPoint::from_invariants(s, t, mh2 - s - t, mh2, MW_DEFAULT * MW_DEFAULT).unwrap();
    let estimate = evaluate(&engine, &point, 1e-8);
    let inserted = estimate.transports.iter().filter(|r| r.inserted).count();
    assert_eq!(inserted, 3);
    assert_eq!(bank.total_len(), before + 3);
    assert!(
        estimate.transports.iter().filter(|r| !r.inserted).all(|r| r
            .write_back_error
            .as_deref()
            .is_some_and(|m| m.contains("limit"))),
        "{:?}",
        estimate
            .transports
            .iter()
            .map(|r| &r.write_back_error)
            .collect::<Vec<_>>()
    );
    // The native seeds claim 40 digits; their stored errors support more, but the lift
    // is capped at the claim plus STORED_ERROR_LIFT_MARGIN.
    pp_hj::data::install();
    let planar = HiggsJetIntegralSystem::load(plugin_kind(Family::Planar), NAMESPACE).unwrap();
    let nonplanar =
        HiggsJetIntegralSystem::load(plugin_kind(Family::Nonplanar), NAMESPACE).unwrap();
    let seeds = PointBank::new();
    for record in load_seeds(&planar, &nonplanar).unwrap() {
        seeds.insert_record(&record).unwrap();
    }
    let seeded = EwEngine::new(Arc::new(seeds), EngineOptions::default()).unwrap();
    for family in [Family::Planar, Family::Nonplanar] {
        for info in seeded.bank().infos(family) {
            let digits = seeded.effective_digits(&info);
            assert!(
                digits <= info.verified_digits + pp_hj::ew::engine::STORED_ERROR_LIFT_MARGIN,
                "{digits}"
            );
            assert!(digits >= info.verified_digits);
        }
    }
}

/// At a soft point an absurd tolerance returns the best value with its estimate within
/// the work budget (round 2: an `Error::Cache` after 335 s at `1e-40`).
#[test]
#[ignore = "soft point at tolerance 1e-40: up to a 6,000-unit work budget on 4 threads"]
fn tight_tolerance_at_a_soft_point_returns_the_best_value() {
    let _threads = take_threads(threads());
    use std::time::{Duration, Instant};
    let mh2 = MH * MH;
    let mw2 = MW_DEFAULT * MW_DEFAULT;
    let budget = Duration::from_secs(600);
    let engine = EwEngine::new(
        Arc::new(shipped_bank()),
        EngineOptions {
            threads: threads(),
            work_budget: 6_000,
            escalation_budget: budget,
            ..EngineOptions::default()
        },
    )
    .unwrap();
    let s = mh2 * (1.0 + 3e-6);
    let t = -(s - mh2) / 3.0;
    let point = EwPoint::from_invariants(s, t, mh2 - s - t, mh2, mw2).unwrap();
    for tolerance in [1e-6, 1e-40] {
        let started = Instant::now();
        let estimate = evaluate(&engine, &point, tolerance);
        let elapsed = started.elapsed();
        println!(
            "soft point (s - mH^2)/mH^2 = 3e-6 at {tolerance:e}: {:.1} s wall, estimate {:.2e}, met {}, \
             {:.1} CPU-s ({:.1} discarded), {} work units, escalations: {}",
            elapsed.as_secs_f64(),
            estimate.relative_error(),
            estimate.met,
            estimate.cpu_seconds(),
            estimate.discarded.cpu_seconds(),
            estimate.work,
            estimate.escalations.join(" | ")
        );
        assert!(estimate.work <= 8 * 6_000, "{}", estimate.work);
        assert!(elapsed <= budget + Duration::from_secs(30), "{elapsed:?}");
    }
}

/// The edges of the default supported region: for both bosons and both orientations
/// (small `t`, small `u`), at energies from the soft edge to `1e8` GeV^2, a point a
/// factor 2 inside the collinear bound meets the tolerance `1e-6` within the default work
/// budget, and a point a factor 2 outside is refused at once. With the shipped bank, or
/// the full grid with `PPHJ_FULL_GRID`.
#[test]
#[ignore = "points at the supported region's edges: up to the work budget each"]
fn supported_region_edges() {
    let _threads = take_threads(threads());
    use pp_hj::ew::engine::SupportedRegion;
    let mh2 = MH * MH;
    let bank = match std::env::var("PPHJ_FULL_GRID") {
        Ok(directory) => {
            let bank = PointBank::new();
            for file in ["planar-full.pphj", "nonplanar-full.pphj"] {
                bank.load(std::path::Path::new(&directory).join(file))
                    .unwrap();
            }
            bank
        }
        Err(_) => shipped_bank(),
    };
    let engine = EwEngine::new(
        Arc::new(bank),
        EngineOptions {
            threads: threads(),
            ..EngineOptions::default()
        },
    )
    .unwrap();
    let region = SupportedRegion::default();
    let mut inside = Vec::new();
    let mut outside = Vec::new();
    let mut labels = Vec::new();
    for x in [2e-6, 1e-5, 1e-4, 1e-3] {
        let s = mh2 / (1.0 - x);
        labels.push(s);
    }
    labels.extend([2.0e4, 1.0e5, 1.0e6, 1.0e7, 1.0e8]);
    for &s in &labels {
        let e = s - mh2;
        for small_t in [true, false] {
            let bound = region.min_collinearity(e, small_t);
            for (factor, list) in [(2.0, &mut inside), (0.5, &mut outside)] {
                let y = (bound * factor).min(0.5);
                let small = y * e;
                let t = if small_t { -small } else { -(e - small) };
                for mv in [MW_DEFAULT, MZ] {
                    list.push(EwPoint::from_invariants(s, t, mh2 - s - t, mh2, mv * mv).unwrap());
                }
            }
        }
    }
    let started = std::time::Instant::now();
    let refused = engine
        .evaluate(&outside, &vec![1e-6; outside.len()])
        .unwrap();
    let elapsed = started.elapsed();
    assert!(elapsed.as_secs_f64() < 0.5, "{elapsed:?}");
    for (point, result) in outside.iter().zip(&refused) {
        assert!(
            matches!(result, Err(Error::Kinematics(m)) if m.contains("SupportedRegion")),
            "{:?}: {result:?}",
            point.point()
        );
    }
    let outcomes = engine
        .evaluate_outcomes(&inside, &vec![1e-6; inside.len()])
        .unwrap();
    let mut failures = Vec::new();
    for (point, outcome) in inside.iter().zip(&outcomes) {
        let [s, t, b] = point.point();
        let (s, t, b) = (s.to_f64(), t.to_f64(), b.to_f64());
        let u = b - s - t;
        let line = format!(
            "e {:.3e} GeV^2, y {:.2e} (small {}), mV^2 {:.0}: {:.1} CPU-s, {} work units, {}",
            (s - b) * point.mv2().to_f64(),
            t.abs().min(u.abs()) / (s - b),
            if t.abs() <= u.abs() { "t" } else { "u" },
            point.mv2().to_f64(),
            outcome.cpu_seconds(),
            outcome.work,
            match &outcome.result {
                Ok(e) => format!("estimate {:.2e}, met {}", e.relative_error(), e.met),
                Err(error) => format!(
                    "error {}",
                    &error.to_string()[..120.min(error.to_string().len())]
                ),
            }
        );
        println!("{line}");
        if !outcome.result.as_ref().is_ok_and(|e| e.met) {
            failures.push(line);
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}
