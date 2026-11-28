//! Regression tests for the defects the independent verification of the top loop found:
//! per-form-factor bounds, best value when the precision is exhausted, bounded MPFR
//! precision, input range, one Gram matrix, cheap small batches, and (CORE2 verification)
//! no MPFR escalation towards tolerances below the binary64 output floor.

use std::time::{Duration, Instant};

use pp_hj::kinematics::Mandelstam;
use pp_hj::matrix_element::product_from_gram;
use pp_hj::symbolica::domains::float::{Complex, RealLike};
use pp_hj::tensor::gram_matrix;
use pp_hj::top_loop::{self, MAX_MULTI_BITS, Options, Point, Precision, TopLoop, gram_contraction};
use pp_hj::{Error, Invariants};

const MT: f64 = 173.0;
const MH2: f64 = 125.09 * 125.09;

/// The form factors at 1024 bits, rounded to binary64.
fn reference(point: Point) -> [Complex<f64>; 4] {
    let (values, estimate) = TopLoop::new()
        .unwrap()
        .evaluate_multi(point, MT, 1024)
        .unwrap();
    assert!(estimate < 1e-200, "{estimate}");
    values
        .values
        .map(|z| Complex::new(z.re.to_f64(), z.im.to_f64()))
}

fn size(z: &Complex<f64>) -> f64 {
    z.re.hypot(z.im)
}

/// Verifier defect: suppressed form factors came back with an unbounded error of their
/// own and nothing in the API showed it. `form_factor_errors` bounds each one.
#[test]
fn per_form_factor_bounds_cover_suppressed_form_factors() {
    let points = [
        // (a) of the verification: F3 off by about 4 |F1| in double-double, true |F3| ~ 6e-11.
        Point::Invariants {
            s: 2934279.33,
            t: -7.83e-10,
            mh2: 15647.5,
        },
        // (b): the related Mandelstam point.
        Point::Mandelstam {
            s: 2934279.33,
            t: -7.83e-10,
            u: -2189.1,
        },
        // (c): 30 TeV, t = -1e-3.
        Point::Invariants {
            s: 9.0e8,
            t: -1e-3,
            mh2: MH2,
        },
        // Bulk and soft points.
        Point::Invariants {
            s: 1.0e6,
            t: -2.957_458_221_065_934e5,
            mh2: MH2,
        },
        Point::MassAndTransfers {
            mh2: MH2,
            t: -1e-3,
            u: -2.0,
        },
    ];
    let mut evaluator = TopLoop::new().unwrap();
    for (n, point) in points.iter().enumerate() {
        let evaluation = evaluator.evaluate(*point, MT).unwrap();
        let exact = reference(*point);
        let relative = evaluation.form_factor_relative_errors();
        for i in 0..4 {
            let error = size(&(evaluation.form_factors.values[i] - exact[i]));
            assert!(
                error <= evaluation.form_factor_errors[i],
                "point {n}, F{}: error {error:e} above the bound {:e}",
                i + 1,
                evaluation.form_factor_errors[i]
            );
        }
        println!(
            "point {n}: {:?}, Gram-norm estimate {:.2e}, per-form-factor relative bounds {relative:?}",
            evaluation.precision, evaluation.relative_error
        );
        if n == 0 {
            // The suppressed F3 is wrong by far more than its size, and the bound says so.
            let wrong = size(&(evaluation.form_factors.values[2] - exact[2]));
            assert!(wrong > 1e3 * size(&exact[2]), "{wrong:e}");
            assert!(relative[2] > 1.0);
            assert!(evaluation.relative_error <= 1e-10);
        }
    }
}

/// The same on random points from several regions (soft, collinear, threshold, heavy top).
#[test]
fn per_form_factor_bounds_hold_on_random_points() {
    let mut state = 0x853C49E6748FEA9B_u64;
    let mut uniform = move || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut evaluator = TopLoop::new().unwrap();
    let mut worst = 0f64;
    // PP_HJ_DEFECT_POINTS overrides the number of points (120).
    let count: usize = std::env::var("PP_HJ_DEFECT_POINTS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(120);
    for n in 0..count {
        let rs = (MH2.sqrt()) * (1.0 + 10f64.powf(-6.0 + 8.0 * uniform()));
        let fraction = 10f64.powf(-12.0 * uniform());
        let total = rs * rs - MH2;
        let point = Point::MassAndTransfers {
            mh2: MH2,
            t: -total * fraction,
            u: -total * (1.0 - fraction),
        };
        let evaluation = evaluator.evaluate(point, MT).unwrap();
        let exact = reference(point);
        for i in 0..4 {
            let error = size(&(evaluation.form_factors.values[i] - exact[i]));
            worst = worst.max(error / evaluation.form_factor_errors[i]);
            assert!(
                error <= evaluation.form_factor_errors[i],
                "point {n} ({point:?}), F{}: {error:e} above {:e}",
                i + 1,
                evaluation.form_factor_errors[i]
            );
        }
    }
    println!("per-form-factor bounds: largest error / bound {worst:.3}");
}

/// Verifier defect: at the end of the escalation the strict path discarded the best value.
/// `evaluate_with` returns it with its (larger) estimate; `evaluate` keeps the error.
#[test]
fn exhausted_precision_returns_the_best_value() {
    let options = Options {
        max_bits: 256,
        ..Options::default()
    };
    let point = Invariants {
        s: 1.0e6,
        t: -2.957_458_221_065_934e5,
        mh2: MH2,
    };
    let mut evaluator = TopLoop::with_options(options).unwrap();
    // Binary64 output limits any estimate to about 1e-16: 1e-200 is unreachable.
    let best = evaluator.evaluate_with(&point, MT, 1e-200).unwrap();
    assert!(best.relative_error > 1e-200 && best.relative_error < 1e-14);
    assert!(matches!(
        best.precision,
        Precision::DoubleDouble | Precision::Multi(256)
    ));
    let exact = reference(Point::from(&point));
    for i in 0..4 {
        assert!(size(&(best.form_factors.values[i] - exact[i])) <= best.form_factor_errors[i]);
    }
    let mut strict = TopLoop::with_options(Options {
        tolerance: 1e-200,
        ..options
    })
    .unwrap();
    assert!(matches!(
        strict.evaluate(&point, MT),
        Err(Error::Accuracy(_))
    ));
    // A reachable tolerance returns the first sufficient arithmetic, as before.
    let quick = evaluator.evaluate_with(&point, MT, 1e-10).unwrap();
    assert_eq!(quick.precision, Precision::Double);
    assert!(evaluator.evaluate_with(&point, MT, 0.0).is_err());
    assert!(evaluator.evaluate_with(&point, MT, f64::NAN).is_err());
    // An infinite tolerance accepts the first finite value.
    let any = evaluator.evaluate_with(&point, MT, f64::INFINITY).unwrap();
    assert_eq!(any.precision, Precision::Double);
}

/// Verifier defect: MPFR precision had no upper bound (evaluate_multi at 100000 bits did
/// not finish in 300 s; u32::MAX hung).
#[test]
fn mpfr_precision_is_bounded() {
    let point = Invariants {
        s: 1.0e6,
        t: -3.0e5,
        mh2: MH2,
    };
    let mut evaluator = TopLoop::new().unwrap();
    let start = Instant::now();
    for bits in [MAX_MULTI_BITS + 1, 100_000, u32::MAX] {
        assert!(matches!(
            evaluator.evaluate_multi(&point, MT, bits),
            Err(Error::InvalidInput(m)) if m.contains("MPFR")
        ));
    }
    assert!(start.elapsed() < Duration::from_secs(1));
    assert!(matches!(
        TopLoop::with_options(Options {
            max_bits: MAX_MULTI_BITS + 1,
            ..Options::default()
        }),
        Err(Error::InvalidInput(m)) if m.contains("max_bits")
    ));
    assert!(
        TopLoop::with_options(Options {
            max_bits: MAX_MULTI_BITS,
            ..Options::default()
        })
        .is_ok()
    );
    assert!(evaluator.evaluate_multi(&point, MT, 63).is_err());
}

/// Verifier defect: mt = 1e-310 overflowed the scaled input and came back as a
/// kinematics error from OneLoopMaster. Inputs that binary64 cannot represent in units of
/// mt^2 are invalid input now; physical points with ordinary masses are unaffected.
#[test]
fn unrepresentable_scaled_input_is_invalid_input() {
    let point = Invariants {
        s: 1.0e6,
        t: -3.0e5,
        mh2: MH2,
    };
    let mut evaluator = TopLoop::new().unwrap();
    for mt in [1e-310, 1e-110, 1e200, 1e300] {
        assert!(
            matches!(evaluator.evaluate(&point, mt), Err(Error::InvalidInput(m)) if m.contains("mt")),
            "mt = {mt}"
        );
    }
    // Scaled invariants that underflow to zero.
    assert!(matches!(
        evaluator.evaluate(
            Point::MassAndTransfers {
                mh2: MH2,
                t: -1e-305,
                u: -1.0e5
            },
            1e10
        ),
        Err(Error::InvalidInput(m)) if m.contains("t/mt^2")
    ));
    assert!(evaluator.evaluate(&point, 1e-3).is_ok());
    assert!(evaluator.evaluate(&point, 1e4).is_ok());
}

/// Verifier defect: two public definitions of the Gram matrix. `gram_contraction` is now
/// built on `tensor::gram_matrix`.
#[test]
fn one_gram_matrix() {
    let f: [Complex<f64>; 4] =
        std::array::from_fn(|i| Complex::new(1.0 + i as f64, 0.3 - 0.7 * i as f64));
    for (s, t, u) in [
        (1.0e6, -3.0e5, MH2 - 1.0e6 + 3.0e5),
        (4.0, -1.5, -2.0),
        (-3.0, 5.0, -1.0),
    ] {
        let k = Mandelstam {
            s,
            t,
            u,
            mh2: s + t + u,
        };
        let g = gram_matrix(&k);
        let mut expected = 0.0;
        for i in 0..4 {
            for j in 0..4 {
                expected += (f[i].re * f[j].re + f[i].im * f[j].im) * g[i][j];
            }
        }
        assert_eq!(gram_contraction(&f, s, t, u), expected);
        let via_assembly = product_from_gram(&f, &f, &k) * 256.0 / 24.0;
        assert!((via_assembly / expected - 1.0).abs() < 1e-14);
    }
}

/// Verifier defect: `form_factors_batch` built a new evaluator (about 0.5 ms) per call.
/// It clones one built once per process now; the result is unchanged.
#[test]
fn small_batches_reuse_one_evaluator() {
    let point = Invariants {
        s: 1.0e6,
        t: -2.957_458_221_065_934e5,
        mh2: MH2,
    };
    let reference = TopLoop::new().unwrap().evaluate(&point, MT).unwrap();
    let first = top_loop::form_factors_batch(std::slice::from_ref(&point), MT).unwrap();
    assert_eq!(first[0], reference.form_factors);
    let calls = 200;
    let start = Instant::now();
    for _ in 0..calls {
        let values = top_loop::form_factors_batch(std::slice::from_ref(&point), MT).unwrap();
        assert_eq!(values[0], reference.form_factors);
    }
    let per_call = start.elapsed() / calls;
    let start = Instant::now();
    for _ in 0..20 {
        std::hint::black_box(TopLoop::new().unwrap());
    }
    let construction = start.elapsed() / 20;
    println!("one-point form_factors_batch: {per_call:?} per call; TopLoop::new: {construction:?}");
    if std::env::var("PP_HJ_ASSERT_TIMINGS").is_ok_and(|v| v == "1") {
        assert!(per_call < construction, "{per_call:?} vs {construction:?}");
    }
}

/// CORE2 verifier: a tolerance below the binary64 output floor (about 4e-16, the rounding
/// of the returned form factors) escalated double-double -> MPFR 256 -> 512 -> 1024 bits
/// without improving the estimate, 60-110 ms per point instead of under 2 ms.
#[test]
fn tolerances_below_the_output_floor_stop_without_mpfr() {
    let mut evaluator = TopLoop::new().unwrap();
    let mut strict = TopLoop::with_options(Options {
        tolerance: 1e-16,
        ..Options::default()
    })
    .unwrap();
    // The verifier's points: (sqrt(s), t/s).
    for (rs, fraction) in [
        (1000.0, 0.3),
        (13000.0, 1e-6),
        (40000.0, 1e-9),
        (125.1, 0.5),
        (300.0, 1e-10),
        (50000.0, 0.5),
    ] {
        let s: f64 = rs * rs;
        let total = s - MH2;
        let point = Point::MassAndTransfers {
            mh2: MH2,
            t: -total * fraction,
            u: -total * (1.0 - fraction),
        };
        let reachable = evaluator.evaluate_with(point, MT, 1e-15).unwrap();
        let exact = reference(point);
        for tolerance in [3e-16, 1e-16, 1e-30] {
            let start = Instant::now();
            let best = evaluator.evaluate_with(point, MT, tolerance).unwrap();
            let elapsed = start.elapsed();
            println!(
                "sqrt(s) = {rs}, t/s = {fraction:e}, tolerance {tolerance:e}: {:?}, estimate {:.3e} (at 1e-15: {:?}, {:.3e}), {:.2} ms",
                best.precision,
                best.relative_error,
                reachable.precision,
                reachable.relative_error,
                elapsed.as_secs_f64() * 1e3
            );
            if best.relative_error > tolerance {
                // Unreachable: no MPFR, and the estimate is that of the cheaper
                // arithmetic up to the rounding floor.
                assert!(
                    !matches!(best.precision, Precision::Multi(_)),
                    "{:?}",
                    best.precision
                );
                assert!(best.relative_error <= 2.0 * reachable.relative_error);
            }
            // The returned value is as good as its bounds say.
            for i in 0..4 {
                assert!(
                    size(&(best.form_factors.values[i] - exact[i])) <= best.form_factor_errors[i]
                );
            }
        }
        // The strict path reports the unreachable tolerance as an accuracy failure
        // naming the output rounding, without trying MPFR first.
        match strict.evaluate(point, MT) {
            Ok(evaluation) => assert!(evaluation.relative_error <= 1e-16),
            Err(Error::Accuracy(m)) => {
                assert!(m.contains("binary64") && !m.contains("Multi"), "{m}");
            }
            Err(other) => panic!("{other}"),
        }
    }
}
