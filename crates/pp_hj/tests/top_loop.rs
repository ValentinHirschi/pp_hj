//! Validation of the finite-top one-loop form factors against the old plugin.

use pp_hj::symbolica::domains::float::{Complex, RealLike};
use pp_hj::top_loop::{self, Options, Point, Precision, TopLoop, gram_contraction};
use pp_hj::{Error, Invariants};

const PI: f64 = std::f64::consts::PI;
const MT: f64 = 173.0;
const MH: f64 = 125.09;

/// `label s t mH mt Re(FF1..4) Im(FF1..4)` from the old `exphj1l.wls` (see
/// `data/top_loop/README.md`).
const REFERENCE: &str = include_str!("../../../data/top_loop/exphj1l_reference.txt");

struct ReferencePoint {
    label: String,
    invariants: Invariants<f64>,
    mt: f64,
    form_factors: [Complex<f64>; 4],
}

fn reference_points() -> Vec<ReferencePoint> {
    REFERENCE
        .lines()
        .filter(|line| !line.starts_with('#') && !line.trim().is_empty())
        .map(|line| {
            let f: Vec<&str> = line.split_whitespace().collect();
            assert_eq!(f.len(), 13, "malformed reference row: {line}");
            let x: Vec<f64> = f[1..].iter().map(|v| v.parse().unwrap()).collect();
            ReferencePoint {
                label: f[0].to_owned(),
                invariants: Invariants {
                    s: x[0],
                    t: x[1],
                    mh2: x[2] * x[2],
                },
                mt: x[3],
                form_factors: std::array::from_fn(|i| Complex::new(x[4 + i], x[8 + i])),
            }
        })
        .collect()
}

/// The old plugin's helicity- and colour-averaged squared matrix element of the top loop:
/// `(24/256) sum_ij C_i conj(C_j) G_ij` with `C_i = i (yt/sqrt2) gs^3 FF_i`.
fn squared_matrix_element(
    form_factors: &[Complex<f64>; 4],
    k: &Invariants<f64>,
    mt: f64,
    alpha_s: f64,
    gf: f64,
) -> f64 {
    let gs2 = 4.0 * PI * alpha_s;
    let v2 = 1.0 / (2f64.sqrt() * gf);
    // |i (mt / v) gs^3|^2
    let coupling2 = mt * mt / v2 * gs2 * gs2 * gs2;
    24.0 / 256.0 * coupling2 * gram_contraction(form_factors, k.s, k.t, k.mh2 - k.s - k.t)
}

/// Relative distance of two sets of form factors in the Gram norm of the tensor structures.
fn gram_distance(a: &[Complex<f64>; 4], b: &[Complex<f64>; 4], k: &Invariants<f64>) -> f64 {
    let difference: [Complex<f64>; 4] = std::array::from_fn(|i| a[i] - b[i]);
    let u = k.mh2 - k.s - k.t;
    (gram_contraction(&difference, k.s, k.t, u) / gram_contraction(b, k.s, k.t, u)).sqrt()
}

fn check_sa_point() -> Invariants<f64> {
    Invariants {
        s: 1.0e6,
        t: -2.957_458_221_065_934e5,
        mh2: MH * MH,
    }
}

/// Validation (1): the squared matrix element at the check_sa point with the legacy
/// parameter card (aS = 0.118, Gf = 1.16639e-5, MT = ymt = 173).
#[test]
fn check_sa_squared_matrix_element() {
    let k = check_sa_point();
    let evaluation = TopLoop::new().unwrap().evaluate(&k, MT).unwrap();
    assert_eq!(evaluation.precision, Precision::Double);
    let value = squared_matrix_element(&evaluation.form_factors.values, &k, MT, 0.118, 1.16639e-5);
    let reference = 1.175_645_268_397_211_9e-3;
    println!(
        "check_sa |top loop|^2 = {value:.16e} (old: {reference:.16e}), estimated error {:.2e}",
        evaluation.relative_error
    );
    assert!(
        (value / reference - 1.0).abs() < 1e-12,
        "{value:e} vs {reference:e}"
    );
}

/// Validation (2): form factors against the old Mathematica chain on 44 physical points:
/// below and above `s = 4 mt^2`, next to it, soft, low transverse momentum, multi-TeV,
/// other masses including `mH > 2 mt`.
#[test]
fn form_factors_match_the_old_code() {
    let points = reference_points();
    assert!(points.len() >= 40, "only {} reference points", points.len());
    let mut evaluator = TopLoop::new().unwrap();
    // Largest deviation of a single form factor, relative to the largest of the four.
    let component = |a: &[Complex<f64>; 4], b: &[Complex<f64>; 4]| {
        let scale = b.iter().map(|z| z.re.hypot(z.im)).fold(0.0, f64::max);
        (0..4)
            .map(|i| (a[i] - b[i]).norm_squared().sqrt() / scale)
            .fold(0.0, f64::max)
    };
    let (mut worst, mut worst_component, mut worst_component_exact) = (0f64, 0f64, 0f64);
    for p in &points {
        let evaluation = evaluator.evaluate(&p.invariants, p.mt).unwrap();
        let ours = &evaluation.form_factors.values;
        // The same in double-double arithmetic, to tell our rounding from the old code's.
        let (dd, _) = evaluator
            .evaluate_double_double(&p.invariants, p.mt)
            .unwrap();
        let exact: [Complex<f64>; 4] = std::array::from_fn(|i| {
            Complex::new(dd.values[i].re.to_f64(), dd.values[i].im.to_f64())
        });
        let distance = gram_distance(ours, &p.form_factors, &p.invariants);
        let (to_old, old_to_exact, to_exact) = (
            component(ours, &p.form_factors),
            component(&p.form_factors, &exact),
            component(ours, &exact),
        );
        println!(
            "{:15} sqrt(s) = {:10.3} t = {:14.6e} mH = {:6.2} mt = {:7.2}: Gram distance {:.2e}; components: \
             ours-old {:.2e}, old-exact {:.2e}, ours-exact {:.2e}; {:?}, estimate {:.1e}",
            p.label,
            p.invariants.s.sqrt(),
            p.invariants.t,
            p.invariants.mh2.sqrt(),
            p.mt,
            distance,
            to_old,
            old_to_exact,
            to_exact,
            evaluation.precision,
            evaluation.relative_error
        );
        worst = worst.max(distance);
        worst_component = worst_component.max(to_old);
        worst_component_exact = worst_component_exact.max(to_exact);
        assert!(
            distance < 1e-10,
            "{}: Gram distance {distance:e} to the old code",
            p.label
        );
        assert!(
            gram_distance(&exact, &p.form_factors, &p.invariants) < 1e-10,
            "{}: double-double evaluation away from the old code",
            p.label
        );
        // A single form factor may be far less accurate than the amplitude where its tensor
        // structure is suppressed (soft and collinear points), in the old code as in binary64.
        assert!(
            to_exact < 1e-9,
            "{}: a form factor is off by {to_exact:e}",
            p.label
        );
    }
    println!(
        "worst Gram distance to the old code: {worst:e}; worst single form factor: {worst_component:e} against the \
         old code, {worst_component_exact:e} against double-double"
    );
}

fn heft(k: &Invariants<f64>) -> [f64; 4] {
    let (s, t, mh2) = (k.s, k.t, k.mh2);
    [
        -4.0 / t,
        4.0 / s,
        -4.0 / s,
        -4.0 * (s * s + s * t + t * t - mh2 * (s + t)) / (s * t * (s + t - mh2)),
    ]
}

/// Validation (3): `mt FF_i -> -i F_i^HEFT / (24 pi^2)` for a heavy top, with a correction
/// that decreases like `1/mt^2`.
#[test]
fn heavy_top_limit_is_the_effective_theory() {
    let mut evaluator = TopLoop::new().unwrap();
    let k = Invariants {
        s: 250.0f64.powi(2),
        t: -1.7e4,
        mh2: MH * MH,
    };
    let expected = heft(&k);
    let mut previous = f64::INFINITY;
    for mt in [1.0e3, 1.0e4, 1.0e5, 1.0e6] {
        let evaluation = evaluator.evaluate(&k, mt).unwrap();
        let mut deviation = 0f64;
        for i in 0..4 {
            let limit = Complex::new(0.0, -expected[i] / (24.0 * PI * PI));
            let scaled = evaluation.form_factors.values[i] * Complex::new(mt, 0.0);
            deviation = deviation.max((scaled - limit).norm_squared().sqrt() / limit.im.abs());
        }
        println!(
            "mt = {mt:e}: deviation from the effective theory {deviation:.3e} ({:?})",
            evaluation.precision
        );
        // The first correction is of order s / mt^2 (7/120 s/mt^2 for the total rate).
        assert!(
            deviation < 0.5 * k.s / (mt * mt),
            "mt = {mt}: deviation {deviation:e}"
        );
        assert!(
            deviation < previous / 50.0,
            "the deviation does not fall like 1/mt^2"
        );
        previous = deviation;
    }
}

/// Validation (4): Bose symmetry under the exchange of the incoming gluons,
/// `t F1(s,t) = u F1(s,u)`, `F2(s,t) = -F3(s,u)`, `F4(s,t) = F4(s,u)`.
#[test]
fn bose_symmetry_in_the_physical_region() {
    let mut evaluator = TopLoop::new().unwrap();
    for (rs, fraction) in [
        (130.0, 0.3),
        (200.0, 0.7),
        (345.0, 0.15),
        (347.0, 0.9),
        (1000.0, 0.295),
        (13000.0, 0.02),
    ] {
        let s: f64 = rs * rs;
        let mh2 = MH * MH;
        let t = -(s - mh2) * fraction;
        let u = mh2 - s - t;
        let a = evaluator
            .evaluate(&Invariants { s, t, mh2 }, MT)
            .unwrap()
            .form_factors
            .values;
        let b = evaluator
            .evaluate(&Invariants { s, t: u, mh2 }, MT)
            .unwrap()
            .form_factors
            .values;
        let scale = a
            .iter()
            .map(|z| z.norm_squared().sqrt())
            .fold(0.0, f64::max);
        let close = |x: Complex<f64>, y: Complex<f64>, what: &str| {
            let d = (x - y).norm_squared().sqrt() / scale;
            assert!(d < 1e-9, "sqrt(s) = {rs}, {what}: {x} vs {y}");
        };
        close(a[0] * Complex::new(t / u, 0.0), b[0], "t F1 / u");
        close(a[1], -b[2], "F2 = -F3");
        close(a[2], -b[1], "F3 = -F2");
        close(a[3], b[3], "F4");
    }
}

/// The two entry points agree, and the batch entry point reproduces the per-point one.
#[test]
fn entry_points_agree() {
    let mut evaluator = TopLoop::new().unwrap();
    let mh2 = MH * MH;
    let points: Vec<Invariants<f64>> = (0..300)
        .map(|n| {
            let s = mh2 * (1.0 + 0.004 * 1.03f64.powi(n) * (n + 1) as f64);
            let t = -(s - mh2) * (0.02 + 0.96 * (n as f64 * 0.618_033_988_75).fract());
            Invariants { s, t, mh2 }
        })
        .collect();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(8)
        .build()
        .unwrap();
    let batch = pool.install(|| evaluator.evaluate_batch(&points, MT));
    let plain = pool
        .install(|| top_loop::form_factors_batch(&points, MT))
        .unwrap();
    assert_eq!(batch.len(), points.len());
    for ((p, b), q) in points.iter().zip(&batch).zip(&plain) {
        let single = evaluator.evaluate(p, MT).unwrap();
        let b = b.as_ref().unwrap();
        assert_eq!(&single, b);
        assert_eq!(&single.form_factors, q);
        assert_eq!(top_loop::form_factors(p, MT).unwrap(), single.form_factors);
        let u = p.mh2 - p.s - p.t;
        let explicit = evaluator
            .evaluate(Point::Mandelstam { s: p.s, t: p.t, u }, MT)
            .unwrap();
        let distance = gram_distance(
            &explicit.form_factors.values,
            &single.form_factors.values,
            p,
        );
        assert!(
            distance < 1e-9,
            "s = {}, t = {}: entry points differ by {distance:e}",
            p.s,
            p.t
        );
    }
}

/// Points that binary64 cannot do are rescued at higher precision, and all precisions agree.
#[test]
fn rescue_at_higher_precision() {
    let mh2 = MH * MH;
    let mut evaluator = TopLoop::new().unwrap();
    let mut reference = TopLoop::with_options(Options {
        start: Precision::Multi(512),
        ..Options::default()
    })
    .unwrap();
    let mut rescued = 0;
    for (s, t) in [
        (mh2 * (1.0 + 1e-6), -mh2 * 4e-7),
        (mh2 * (1.0 + 1e-9), -mh2 * 3e-10),
        (250_000.0, -1e-7),
        (9.0e6, -(9.0e6 - mh2) + 1e-5),
        (1.6e8, -1e-3),
        (120_000.0, -5.0e4),
    ] {
        let k = Invariants { s, t, mh2 };
        let got = evaluator.evaluate(&k, MT).unwrap();
        let exact = reference.evaluate(&k, MT).unwrap();
        assert_eq!(exact.precision, Precision::Multi(512));
        let distance = gram_distance(&got.form_factors.values, &exact.form_factors.values, &k);
        println!(
            "s = {s:e}, t = {t:e}: {:?}, estimate {:.2e}, distance to 512 bits {distance:.2e}",
            got.precision, got.relative_error
        );
        assert!(distance < 1e-10, "s = {s}, t = {t}: {distance:e}");
        assert!(got.relative_error <= evaluator.options().tolerance);
        rescued += usize::from(got.precision != Precision::Double);
        // The fixed-precision entry points give the same numbers.
        let (dd, dd_error) = evaluator.evaluate_double_double(&k, MT).unwrap();
        let (mp, mp_error) = evaluator.evaluate_multi(&k, MT, 512).unwrap();
        let dd: [Complex<f64>; 4] = std::array::from_fn(|i| {
            Complex::new(dd.values[i].re.to_f64(), dd.values[i].im.to_f64())
        });
        let mp: [Complex<f64>; 4] = std::array::from_fn(|i| {
            Complex::new(mp.values[i].re.to_f64(), mp.values[i].im.to_f64())
        });
        assert_eq!(mp, exact.form_factors.values);
        // The binary64 result also carries the rounding of its four components to binary64
        // (about 1e-16 times the condition of the decomposition), which the MPFR values
        // returned by evaluate_multi do not have.
        assert!(
            exact.relative_error >= mp_error && exact.relative_error <= mp_error + 1e-13,
            "{} vs {mp_error}",
            exact.relative_error
        );
        assert!(
            gram_distance(&dd, &mp, &k) <= dd_error.max(1e-15),
            "s = {s}, t = {t}: double-double off"
        );
    }
    assert!(
        rescued >= 4,
        "only {rescued} of the hard points left binary64"
    );
}

/// Unphysical input is reported, not evaluated.
#[test]
fn unphysical_input_is_rejected() {
    let mut evaluator = TopLoop::new().unwrap();
    let mh2 = MH * MH;
    let kinematics = |s: f64, t: f64, mh2: f64| Invariants { s, t, mh2 };
    for (k, mt) in [
        (kinematics(1.0e6, 1.0, mh2), MT),     // t > 0
        (kinematics(1.0e6, -1.0e6, mh2), MT),  // u > 0
        (kinematics(1.0e6, 0.0, mh2), MT),     // t = 0
        (kinematics(mh2, -1.0, mh2), MT),      // s = mH^2 with t < 0: u > 0
        (kinematics(1.0e4, -1.0, mh2), MT),    // s < mH^2
        (kinematics(-1.0e6, -1.0, mh2), MT),   // s < 0
        (kinematics(1.0e6, -3.0e5, -mh2), MT), // mH^2 < 0
        (kinematics(1.0e6, -3.0e5, 0.0), MT),  // mH^2 = 0
    ] {
        match evaluator.evaluate(&k, mt) {
            Err(Error::Kinematics(_)) => {}
            other => panic!("{k:?}: expected a kinematics error, got {other:?}"),
        }
    }
    for (k, mt) in [
        (kinematics(f64::NAN, -3.0e5, mh2), MT),
        (kinematics(1.0e6, f64::INFINITY, mh2), MT),
        (kinematics(1.0e6, -3.0e5, mh2), f64::NAN),
        (kinematics(1.0e6, -3.0e5, mh2), 0.0),
        (kinematics(1.0e6, -3.0e5, mh2), -173.0),
    ] {
        match evaluator.evaluate(&k, mt) {
            Err(Error::InvalidInput(_)) => {}
            other => panic!("{k:?}, mt = {mt}: expected an input error, got {other:?}"),
        }
    }
    assert!(matches!(
        evaluator.evaluate(
            Point::Mandelstam {
                s: 1.0e6,
                t: -3.0e5,
                u: 1.0
            },
            MT
        ),
        Err(Error::Kinematics(_))
    ));
    assert!(matches!(
        evaluator.evaluate_multi(&check_sa_point(), MT, 32),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        TopLoop::with_options(Options {
            tolerance: 0.0,
            ..Options::default()
        }),
        Err(Error::InvalidInput(_))
    ));
    // A tolerance that no supported precision reaches is an accuracy error, not a wrong number.
    let mut strict = TopLoop::with_options(Options {
        tolerance: 1e-300,
        max_bits: 256,
        ..Options::default()
    })
    .unwrap();
    assert!(matches!(
        strict.evaluate(&check_sa_point(), MT),
        Err(Error::Accuracy(_))
    ));
    // One bad point does not spoil a batch.
    let batch = evaluator.evaluate_batch(&[check_sa_point(), kinematics(1.0e6, 1.0, mh2)], MT);
    assert!(batch[0].is_ok() && matches!(batch[1], Err(Error::Kinematics(_))));
    assert!(matches!(
        top_loop::form_factors_batch(&[kinematics(1.0e6, 1.0, mh2)], MT),
        Err(Error::Kinematics(_))
    ));
}
