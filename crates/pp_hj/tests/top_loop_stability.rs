//! Numerical stability and speed of the finite-top form factors on Monte Carlo points.
//!
//! The points are real-emission phase-space points of the old NLO computation (see
//! `data/top_loop/README.md`), which reach deep into the soft and collinear regions. Set
//! `PPHJ_TOPLOOP_POINTS` to a file with `s t u` per line to use another sample.

use std::time::Instant;

use pp_hj::symbolica::domains::float::{Complex, RealLike};
use pp_hj::top_loop::{Evaluation, Options, Point, Precision, TopLoop, gram_contraction};
use rayon::prelude::*;

const MT: f64 = 173.0;
const SAMPLE: &str = include_str!("../../../data/top_loop/sampling_points.txt");

fn sample() -> Vec<[f64; 3]> {
    let text = match std::env::var("PPHJ_TOPLOOP_POINTS") {
        Ok(path) => {
            std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("cannot read {path}: {e}"))
        }
        Err(_) => SAMPLE.to_owned(),
    };
    text.lines()
        .filter(|line| !line.starts_with('#') && !line.trim().is_empty())
        .map(|line| {
            let v: Vec<f64> = line
                .split_whitespace()
                .map(|x| x.parse().unwrap())
                .collect();
            [v[0], v[1], v[2]]
        })
        .collect()
}

fn gram_distance(a: &Evaluation, b: &Evaluation, p: &[f64; 3]) -> f64 {
    let (a, b) = (&a.form_factors.values, &b.form_factors.values);
    let difference: [Complex<f64>; 4] = std::array::from_fn(|i| a[i] - b[i]);
    (gram_contraction(&difference, p[0], p[1], p[2]) / gram_contraction(b, p[0], p[1], p[2])).sqrt()
}

fn point(p: &[f64; 3]) -> Point {
    Point::Mandelstam {
        s: p[0],
        t: p[1],
        u: p[2],
    }
}

fn evaluator(start: Precision, tolerance: f64) -> TopLoop {
    TopLoop::with_options(Options {
        start,
        tolerance,
        ..Options::default()
    })
    .unwrap()
}

fn run(points: &[[f64; 3]], start: Precision, tolerance: f64) -> Vec<Evaluation> {
    points
        .par_iter()
        .map_init(
            || evaluator(start, tolerance),
            |e, p| {
                e.evaluate(point(p), MT)
                    .unwrap_or_else(|err| panic!("{p:?}: {err}"))
            },
        )
        .collect()
}

/// Largest and median value of a list.
fn summary(mut values: Vec<f64>) -> (f64, f64) {
    values.sort_by(|a, b| a.partial_cmp(b).unwrap());
    (values[values.len() / 2], *values.last().unwrap())
}

/// Accuracy: plain binary64 and plain double-double against 512-bit MPFR, the quality of the
/// error estimate, and the result of the default (rescued) evaluation.
#[test]
fn accuracy_on_monte_carlo_points() {
    let points = sample();
    assert!(points.len() >= 4000);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(16)
        .build()
        .unwrap();
    let (exact, checked, double, double_double, default) = pool.install(|| {
        (
            run(&points, Precision::Multi(512), f64::INFINITY),
            run(&points, Precision::Multi(1024), f64::INFINITY),
            run(&points, Precision::Double, f64::INFINITY),
            run(&points, Precision::DoubleDouble, f64::INFINITY),
            run(&points, Precision::Double, Options::default().tolerance),
        )
    });
    let tolerance = Options::default().tolerance;

    // The reference itself: 512 against 1024 bits.
    let reference_error = points
        .iter()
        .enumerate()
        .map(|(n, p)| gram_distance(&exact[n], &checked[n], p))
        .fold(0.0, f64::max);
    println!("512-bit against 1024-bit evaluation: largest Gram distance {reference_error:.2e}");
    assert!(reference_error < 1e-14);

    // Plain binary64 and double-double: true error and the estimate's safety margin.
    for (name, plain) in [("binary64", &double), ("double-double", &double_double)] {
        let errors: Vec<f64> = points
            .iter()
            .enumerate()
            .map(|(n, p)| gram_distance(&plain[n], &exact[n], p))
            .collect();
        // Distances below 1e-15 are limited by the binary64 output, not by the arithmetic.
        let ratios: Vec<f64> = errors
            .iter()
            .zip(plain.iter())
            .map(|(e, v)| e.max(0.0) / v.relative_error.max(1e-15))
            .collect();
        let underestimated = errors
            .iter()
            .zip(plain.iter())
            .filter(|(e, v)| **e > v.relative_error.max(1e-15))
            .count();
        let (median, largest) = summary(errors.clone());
        let (ratio_median, ratio_largest) = summary(ratios);
        println!(
            "{name}: true error median {median:.2e}, largest {largest:.2e}; true/estimated median {ratio_median:.2e}, \
             largest {ratio_largest:.2e}; estimate too small at {underestimated} of {} points",
            points.len()
        );
        assert_eq!(
            underestimated, 0,
            "{name}: the error estimate is not a bound"
        );
    }

    // Double-double resolved beyond the binary64 output: the difference to MPFR is formed
    // in double-double arithmetic.
    let resolved: Vec<(f64, f64)> = pool.install(|| {
        points
            .par_iter()
            .map_init(
                || TopLoop::new().unwrap(),
                |e, p| {
                    let (dd, estimate) = e.evaluate_double_double(point(p), MT).unwrap();
                    let (mp, _) = e.evaluate_multi(point(p), MT, 512).unwrap();
                    let difference: [Complex<f64>; 4] = std::array::from_fn(|i| {
                        let (a, b) = (&dd.values[i], &mp.values[i]);
                        Complex::new(
                            (a.re - b.re.to_double_float()).to_f64(),
                            (a.im - b.im.to_double_float()).to_f64(),
                        )
                    });
                    let reference: [Complex<f64>; 4] = std::array::from_fn(|i| {
                        Complex::new(mp.values[i].re.to_f64(), mp.values[i].im.to_f64())
                    });
                    let error = (gram_contraction(&difference, p[0], p[1], p[2])
                        / gram_contraction(&reference, p[0], p[1], p[2]))
                    .sqrt();
                    (error, estimate)
                },
            )
            .collect()
    });
    let (median, largest) = summary(resolved.iter().map(|r| r.0).collect());
    let (ratio_median, ratio_largest) = summary(resolved.iter().map(|r| r.0 / r.1).collect());
    println!(
        "double-double against 512 bits, resolved: true error median {median:.2e}, largest {largest:.2e}; \
         true/estimated median {ratio_median:.2e}, largest {ratio_largest:.2e}"
    );
    assert!(
        ratio_largest <= 1.0,
        "double-double: the error estimate is not a bound"
    );

    // Accuracy of plain binary64 as a function of the kinematics.
    println!("binary64 true error by transverse momentum (pT^2 = t u / s):");
    println!("  log10(pT/GeV)   points   median      largest     rescued by default");
    for decade in -6..4 {
        let members: Vec<usize> = (0..points.len())
            .filter(|&n| {
                let [s, t, u] = points[n];
                (0.5 * (t * u / s).log10()).floor() as i32 == decade
            })
            .collect();
        if members.is_empty() {
            continue;
        }
        let errors: Vec<f64> = members
            .iter()
            .map(|&n| gram_distance(&double[n], &exact[n], &points[n]))
            .collect();
        let rescued = members
            .iter()
            .filter(|&&n| default[n].precision != Precision::Double)
            .count();
        let (median, largest) = summary(errors);
        println!(
            "  [{decade:3}, {:3})     {:6}   {median:.2e}    {largest:.2e}    {rescued}",
            decade + 1,
            members.len()
        );
    }
    println!("binary64 true error by distance from the soft limit, (s - mH^2)/s:");
    for decade in -7..1 {
        let members: Vec<usize> = (0..points.len())
            .filter(|&n| {
                let [s, t, u] = points[n];
                ((-t - u) / s).log10().floor() as i32 == decade
            })
            .collect();
        if members.is_empty() {
            continue;
        }
        let errors: Vec<f64> = members
            .iter()
            .map(|&n| gram_distance(&double[n], &exact[n], &points[n]))
            .collect();
        let rescued = members
            .iter()
            .filter(|&&n| default[n].precision != Precision::Double)
            .count();
        let (median, largest) = summary(errors);
        println!(
            "  [1e{decade}, 1e{})   {:6}   {median:.2e}    {largest:.2e}    {rescued}",
            decade + 1,
            members.len()
        );
    }

    // The default evaluation: everything within the tolerance.
    let errors: Vec<f64> = points
        .iter()
        .enumerate()
        .map(|(n, p)| gram_distance(&default[n], &exact[n], p))
        .collect();
    let (median, largest) = summary(errors);
    let count = |precision: fn(&Precision) -> bool| {
        default.iter().filter(|e| precision(&e.precision)).count()
    };
    println!(
        "default options (tolerance {tolerance:e}): true error median {median:.2e}, largest {largest:.2e}; \
         binary64 {} points, double-double {}, MPFR {}",
        count(|p| *p == Precision::Double),
        count(|p| *p == Precision::DoubleDouble),
        count(|p| matches!(p, Precision::Multi(_)))
    );
    assert!(
        largest <= tolerance,
        "a default evaluation is off by {largest:e}"
    );
}

/// Speed: time per point of each arithmetic and of the default evaluation, single-threaded
/// and through the batch entry point.
#[test]
fn speed_on_monte_carlo_points() {
    let points = sample();
    let time = |start: Precision, tolerance: f64, subset: &[[f64; 3]]| {
        let mut e = evaluator(start, tolerance);
        let clock = Instant::now();
        let mut checksum = 0.0;
        for p in subset {
            checksum += e.evaluate(point(p), MT).unwrap().form_factors.values[3].im;
        }
        assert!(checksum.is_finite());
        clock.elapsed().as_secs_f64() / subset.len() as f64
    };
    // Warm up, then measure.
    time(Precision::Double, f64::INFINITY, &points[..200]);
    let double = time(Precision::Double, f64::INFINITY, &points);
    let double_double = time(Precision::DoubleDouble, f64::INFINITY, &points[..2000]);
    let multi = time(Precision::Multi(256), f64::INFINITY, &points[..300]);
    let default = time(Precision::Double, Options::default().tolerance, &points);
    println!(
        "time per point, one thread: binary64 {:.2} us, double-double {:.1} us, MPFR 256 bits {:.1} us",
        double * 1e6,
        double_double * 1e6,
        multi * 1e6
    );
    println!(
        "time per point, one thread, default options with rescue: {:.2} us",
        default * 1e6
    );

    let invariants: Vec<pp_hj::Invariants<f64>> = points
        .iter()
        .map(|p| pp_hj::Invariants {
            s: p[0],
            t: p[1],
            mh2: p[0] + p[1] + p[2],
        })
        .collect();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(16)
        .build()
        .unwrap();
    let e = TopLoop::new().unwrap();
    let clock = Instant::now();
    let results = pool.install(|| e.evaluate_batch(&invariants, MT));
    let batch = clock.elapsed().as_secs_f64() / points.len() as f64;
    assert!(results.iter().all(Result::is_ok));
    println!(
        "batch entry point, 16 threads, default options: {:.2} us per point (wall)",
        batch * 1e6
    );
    // The target of the work package: well below a millisecond per point in binary64 (the
    // margin allows for a loaded host).
    assert!(
        double < 5e-4,
        "binary64 evaluation takes {double:e} s per point"
    );
}
