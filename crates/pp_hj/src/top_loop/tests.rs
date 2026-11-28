//! Unit tests of the internals: the identification of the old canonical masters with scalar
//! integrals, and the crossing relations of the dimensionless form factors.

use symbolica::domains::float::{Complex, DoubleFloat, Float, FloatLike, Real, RealLike};

use super::combine;
use super::integrals::{Carrier, Scalars};

/// The old plugin's stored values of the canonical masters (see
/// `data/top_loop/README.md` for the columns).
const BOUNDARY_VALUES: &str = include_str!("../../../../data/top_loop/hj1l_boundary_values.txt");
const BITS: u32 = 256;

fn float(text: &str) -> Float {
    match text.split_once('/') {
        Some((n, d)) => Float::parse(n, Some(BITS)).unwrap() / Float::parse(d, Some(BITS)).unwrap(),
        None => Float::parse(text, Some(BITS)).unwrap(),
    }
}

fn complex(re: Float, im: Float) -> Complex<Float> {
    Complex::new(re, im)
}

/// Principal square root of a real number; `below` takes the value just below the cut,
/// which is what `Sqrt[x - ieps0]` of the old code gives for negative `x`.
fn sqrt_real(x: &Float, below: bool) -> Complex<Float> {
    let zero = x.zero();
    if *x >= zero {
        complex(x.sqrt(), zero)
    } else if below {
        complex(zero, -(-x.clone()).sqrt())
    } else {
        complex(zero, (-x.clone()).sqrt())
    }
}

fn distance(a: &Complex<Float>, b: &Complex<Float>) -> f64 {
    let (re, im) = (
        (a.re.clone() - &b.re).to_f64(),
        (a.im.clone() - &b.im).to_f64(),
    );
    re.hypot(im) / (1.0 + b.re.to_f64().hypot(b.im.to_f64()))
}

struct BoundaryRow {
    s: Float,
    t: Float,
    b: Float,
    delta: f64,
    /// canMI[2,1], [3,1], [4,1], [5,2], [6,2], [7,2], [8,2], [9,2].
    masters: Vec<Complex<Float>>,
}

fn boundary_rows() -> Vec<BoundaryRow> {
    BOUNDARY_VALUES
        .lines()
        .map(|line| {
            let f: Vec<&str> = line.split_whitespace().collect();
            assert_eq!(f.len(), 22, "malformed boundary row: {line}");
            BoundaryRow {
                s: float(f[0]),
                t: float(f[1]),
                b: float(f[2]),
                delta: f[3].parse().unwrap(),
                masters: (0..8)
                    .map(|k| complex(float(f[4 + 2 * k]), float(f[5 + 2 * k])))
                    .collect(),
            }
        })
        .collect()
}

/// What the scalar functions must equal according to the old boundary values:
/// `[s (B(s) - 2), t (B(t) - 2), b (B(b) - 2), T1(t), T1(s), T2(t), T2(s), D(s, t)]`.
fn expected_from_masters(row: &BoundaryRow) -> Vec<Complex<Float>> {
    let four = row.s.from_i64(4);
    let bubble = |x: &Float, master: &Complex<Float>| {
        sqrt_real(&(four.clone() - x), true) * sqrt_real(&-x.clone(), false) * master
    };
    let radicand = row.s.clone() * &row.t - four.clone() * (row.s.clone() + &row.t - &row.b);
    let box_function =
        -(sqrt_real(&-row.s.clone(), false) * sqrt_real(&-row.t.clone(), false) * &row.masters[7]
            / sqrt_real(&radicand, false));
    vec![
        bubble(&row.s, &row.masters[0]),
        bubble(&row.t, &row.masters[1]),
        bubble(&row.b, &row.masters[2]),
        row.masters[3].clone(),
        row.masters[4].clone(),
        row.masters[5].clone(),
        row.masters[6].clone(),
        box_function,
    ]
}

/// The same eight combinations from OneLoopMaster in the arithmetic `T`.
fn computed<T: Carrier>(
    scalars: &mut Scalars<T>,
    row: &BoundaryRow,
    bits: u32,
) -> Vec<Complex<Float>> {
    let widen = |z: &Complex<T>| {
        complex(
            Float::with_val(BITS, z.re.to_f64()),
            Float::with_val(BITS, z.im.to_f64()),
        )
    };
    let (s, t, b) = (
        T::lift(row.s.to_f64(), bits),
        T::lift(row.t.to_f64(), bits),
        T::lift(row.b.to_f64(), bits),
    );
    let tt = -t.clone();
    let uu = s.clone() + &t - &b;
    let f = scalars.functions(&b, &tt, &uu).unwrap().values;
    let two = Float::with_val(BITS, 2.0);
    let shifted = |x: &Float, value: &Complex<T>| {
        let value = widen(value);
        complex((value.re - &two) * x, value.im * x)
    };
    vec![
        shifted(&row.s, &f[1]),
        shifted(&row.t, &f[2]),
        shifted(&row.b, &f[4]),
        widen(&f[6]),
        widen(&f[5]),
        widen(&f[9]),
        widen(&f[8]),
        widen(&f[11]),
    ]
}

/// Every stored point of the old boundary grid (all crossings, `b = mH^2/mt^2` of either
/// sign, `s` below and above threshold) agrees with the scalar integrals in MPFR arithmetic to
/// the accuracy the old code claimed for the point.
#[test]
fn canonical_masters_are_the_scalar_integrals_multi_precision() {
    let mut scalars = Scalars::<Float>::new(Some(BITS)).unwrap();
    let rows = boundary_rows();
    assert!(rows.len() >= 360);
    let mut worst = 0f64;
    for row in &rows {
        let expected = expected_from_masters(row);
        let (tt, uu) = (-row.t.clone(), row.s.clone() + &row.t - &row.b);
        let f = scalars.functions(&row.b, &tt, &uu).unwrap().values;
        let two = row.s.from_i64(2);
        let shifted = |x: &Float, value: &Complex<Float>| {
            complex((value.re.clone() - &two) * x, value.im.clone() * x)
        };
        let got = [
            shifted(&row.s, &f[1]),
            shifted(&row.t, &f[2]),
            shifted(&row.b, &f[4]),
            f[6].clone(),
            f[5].clone(),
            f[9].clone(),
            f[8].clone(),
            f[11].clone(),
        ];
        for (k, (g, e)) in got.iter().zip(&expected).enumerate() {
            let d = distance(g, e);
            worst = worst.max(d);
            assert!(
                d <= 1e-17_f64.max(1e3 * row.delta),
                "master combination {k} at s = {}, t = {}, b = {}: {g} vs {e} (distance {d:e}, delta {:e})",
                row.s,
                row.t,
                row.b,
                row.delta
            );
        }
    }
    println!("worst distance to the old boundary values at {BITS} bits: {worst:e}");
}

/// The same identification in binary64 and double-double arithmetic.
#[test]
fn canonical_masters_are_the_scalar_integrals_fixed_precision() {
    let mut double = Scalars::<f64>::new(None).unwrap();
    let mut double_double = Scalars::<DoubleFloat>::new(None).unwrap();
    let (mut worst_double, mut worst_double_double) = (0f64, 0f64);
    for row in &boundary_rows() {
        let expected = expected_from_masters(row);
        // The stored rationals are not binary64 numbers: both sides are compared at the
        // rounded point, which moves the functions by a relative 1e-16 times their slope.
        for (g, e) in computed(&mut double, row, 53).iter().zip(&expected) {
            worst_double = worst_double.max(distance(g, e));
        }
        for (g, e) in computed(&mut double_double, row, 106).iter().zip(&expected) {
            worst_double_double = worst_double_double.max(distance(g, e));
        }
    }
    println!(
        "worst distance: binary64 {worst_double:e}, double-double at binary64 inputs {worst_double_double:e}"
    );
    assert!(
        worst_double < 1e-11,
        "binary64 scalar integrals off by {worst_double:e}"
    );
    assert!(
        worst_double_double < 1e-11,
        "double-double scalar integrals off by {worst_double_double:e}"
    );
}

/// Dimensionless `fflist` at arbitrary real `(s, t, b)` (any channel), in MPFR arithmetic.
fn fflist(scalars: &mut Scalars<Float>, s: f64, t: f64, b: f64) -> [Complex<Float>; 4] {
    let lift = |x: f64| Float::with_val(BITS, x);
    let (b, tt, uu) = (lift(b), -lift(t), lift(s) + &lift(t) - &lift(b));
    let f = scalars.functions(&b, &tt, &uu).unwrap();
    combine(&f, &b, &tt, &uu, 0.0).0
}

fn assert_close(a: &Complex<Float>, b: &Complex<Float>, what: &str) {
    let d = distance(a, b);
    assert!(d < 1e-40, "{what}: {a} vs {b} (distance {d:e})");
}

/// Bose symmetry. The colour factor `f^{abc}` is antisymmetric, so `sum_i F_i T_i` must be
/// antisymmetric under the exchange of two gluons. With the explicit tensors this gives, for
/// the exchange of the two incoming gluons (`t <-> u`),
/// `t F1(s,t) = u F1(s,u)`, `F2(s,t) = -F3(s,u)`, `F4(s,t) = F4(s,u)`,
/// in the physical region and in the two crossed channels.
#[test]
fn bose_symmetry_under_the_exchange_of_t_and_u() {
    let mut scalars = Scalars::<Float>::new(Some(BITS)).unwrap();
    // Dyadic numbers, so that `u` is exact in binary64 and both points are the same.
    let b = 67.0 / 128.0;
    for (s, t) in [
        (1.3125, -0.1875),
        (3.90625, -1.125),
        (4.5, -3.0),
        (33.375, -23.0),
        (900.0, -1.5),
        (-2.0, 7.5),
        (-0.75, -1.875),
        (-12.0, -30.0),
    ] {
        let u = b - s - t;
        assert_eq!(b - s - u, t);
        let (a, c) = (fflist(&mut scalars, s, t, b), fflist(&mut scalars, s, u, b));
        let lift = |x: f64| Float::with_val(BITS, x);
        let scale =
            |z: &Complex<Float>, x: f64| complex(z.re.clone() * lift(x), z.im.clone() * lift(x));
        assert_close(&scale(&a[0], t), &scale(&c[0], u), "t F1");
        assert_close(&a[1], &-c[2].clone(), "F2 = -F3");
        assert_close(&a[2], &-c[1].clone(), "F3 = -F2");
        assert_close(&a[3], &c[3], "F4");
    }
}

/// Bose symmetry under all six permutations of the gluons, which reach the crossed channels:
/// the polarisation-summed square of the tensor, `sum_ij F_i conj(F_j) G_ij`, is the same
/// number when the three invariants are permuted (the form factors being evaluated at the
/// permuted point, where two of the invariants play the roles of `s` and `t`).
#[test]
fn squared_tensor_is_invariant_under_all_crossings() {
    let mut scalars = Scalars::<Float>::new(Some(BITS)).unwrap();
    let b = 0.5228209462394333;
    let mut contraction = |s: f64, t: f64| {
        let f = fflist(&mut scalars, s, t, b);
        let f: [Complex<f64>; 4] =
            std::array::from_fn(|i| Complex::new(f[i].re.to_f64(), f[i].im.to_f64()));
        super::gram_contraction(&f, s, t, b - s - t)
    };
    for (s, t) in [(1.3, -0.2), (4.5, -3.0), (33.4, -23.0), (-0.7, -1.9)] {
        let u = b - s - t;
        let reference = contraction(s, t);
        for (x, y) in [(s, u), (t, s), (t, u), (u, s), (u, t)] {
            let value = contraction(x, y);
            assert!(
                (value / reference - 1.0).abs() < 1e-12,
                "crossing ({s}, {t}) -> ({x}, {y}): {value:e} vs {reference:e}"
            );
        }
    }
}

/// Where the time of a binary64 evaluation goes. Run with `--ignored --nocapture`.
#[test]
#[ignore = "timing printout, not a check"]
fn timing_breakdown() {
    use oneloop::{NativeEvaluator, ScalarIntegral};
    use std::hint::black_box;
    use std::time::Instant;
    let c = |x: f64| Complex::new(x, 0.0);
    let points: Vec<(f64, f64, f64)> = (0..2000)
        .map(|n| {
            let s = 0.6 + 40.0 * (n as f64 * 0.618_033_988_75).fract().powi(3);
            let b = 0.5228209462394333;
            let t = -(s - b) * (0.01 + 0.98 * (n as f64 * 0.754_877_666_2).fract());
            (s, t, b)
        })
        .collect();
    let mut out = [c(0.0); 3];
    let per_point = |clock: Instant| clock.elapsed().as_secs_f64() / points.len() as f64 * 1e6;

    let mut b0 = NativeEvaluator::<f64>::new(ScalarIntegral::B0).unwrap();
    let clock = Instant::now();
    for &(s, _, _) in &points {
        b0.evaluate(&[c(s), c(1.0), c(1.0), c(1.0)], &mut out)
            .unwrap();
        black_box(&out);
    }
    println!("one B0:               {:.3} us", per_point(clock));

    let mut c0 = NativeEvaluator::<f64>::new(ScalarIntegral::C0).unwrap();
    let clock = Instant::now();
    for &(s, _, _) in &points {
        c0.evaluate(
            &[c(0.0), c(0.0), c(s), c(1.0), c(1.0), c(1.0), c(1.0)],
            &mut out,
        )
        .unwrap();
        black_box(&out);
    }
    println!("one C0(0,0,s):        {:.3} us", per_point(clock));
    let clock = Instant::now();
    for &(s, _, b) in &points {
        c0.evaluate(
            &[c(0.0), c(s), c(b), c(1.0), c(1.0), c(1.0), c(1.0)],
            &mut out,
        )
        .unwrap();
        black_box(&out);
    }
    println!("one C0(0,s,b):        {:.3} us", per_point(clock));
    let clock = Instant::now();
    for &(_, t, b) in &points {
        c0.evaluate(
            &[c(0.0), c(t), c(b), c(1.0), c(1.0), c(1.0), c(1.0)],
            &mut out,
        )
        .unwrap();
        black_box(&out);
    }
    println!("one C0(0,t,b):        {:.3} us", per_point(clock));

    let mut d0 = NativeEvaluator::<f64>::new(ScalarIntegral::D0).unwrap();
    let clock = Instant::now();
    for &(s, t, b) in &points {
        d0.evaluate(
            &[
                c(0.0),
                c(0.0),
                c(0.0),
                c(b),
                c(s),
                c(t),
                c(1.0),
                c(1.0),
                c(1.0),
                c(1.0),
                c(1.0),
            ],
            &mut out,
        )
        .unwrap();
        black_box(&out);
    }
    println!("one D0(s,t):          {:.3} us", per_point(clock));
    let clock = Instant::now();
    for &(s, t, b) in &points {
        let u = b - s - t;
        d0.evaluate(
            &[
                c(0.0),
                c(0.0),
                c(0.0),
                c(b),
                c(t),
                c(u),
                c(1.0),
                c(1.0),
                c(1.0),
                c(1.0),
                c(1.0),
            ],
            &mut out,
        )
        .unwrap();
        black_box(&out);
    }
    println!("one D0(t,u):          {:.3} us", per_point(clock));

    let mut scalars = Scalars::<f64>::new(None).unwrap();
    let clock = Instant::now();
    for &(s, t, b) in &points {
        black_box(scalars.functions(&b, &-t, &(s + t - b)).unwrap().values);
    }
    println!("all scalar functions: {:.3} us", per_point(clock));
    let functions: Vec<_> = points
        .iter()
        .map(|&(s, t, b)| scalars.functions(&b, &-t, &(s + t - b)).unwrap())
        .collect();
    let clock = Instant::now();
    for (f, &(s, t, b)) in functions.iter().zip(&points) {
        black_box(combine(f, &b, &-t, &(s + t - b), 0.0));
    }
    println!("coefficients:         {:.3} us", per_point(clock));
}

const NAMES: [&str; 14] = [
    "1", "B(s)", "B(t)", "B(u)", "B(b)", "T1(s)", "T1(t)", "T1(u)", "T2(s)", "T2(t)", "T2(u)",
    "D(s,t)", "D(s,u)", "D(t,u)",
];

/// The kernels of an accuracy scan: the three arithmetics under test and a reference.
struct ScanKernels {
    double: Scalars<f64>,
    double_double: Scalars<DoubleFloat>,
    multi: Scalars<Float>,
    reference: Scalars<Float>,
}

const SCAN_MULTI_BITS: u32 = 192;
const SCAN_REFERENCE_BITS: u32 = 448;

impl ScanKernels {
    fn new() -> Self {
        Self {
            double: Scalars::new(None).unwrap(),
            double_double: Scalars::new(None).unwrap(),
            multi: Scalars::new(Some(SCAN_MULTI_BITS)).unwrap(),
            reference: Scalars::new(Some(SCAN_REFERENCE_BITS)).unwrap(),
        }
    }

    /// For each function at the binary64 point `(b, T, U)`: its magnitude and, for
    /// binary64, double-double and 192-bit MPFR, the true error and the bound the kernels
    /// claim, both relative to the magnitude (`NaN` where an arithmetic declines the point).
    fn point(&mut self, b: f64, tt: f64, uu: f64) -> [[f64; 7]; 14] {
        let lift = |x: f64| Float::with_val(SCAN_REFERENCE_BITS, x);
        let exact = self
            .reference
            .functions(&lift(b), &lift(tt), &lift(uu))
            .unwrap()
            .values;
        let double = self.double.functions(&b, &tt, &uu).ok();
        let double_double = self
            .double_double
            .functions(
                &DoubleFloat::from(b),
                &DoubleFloat::from(tt),
                &DoubleFloat::from(uu),
            )
            .ok();
        let low = |x: f64| Float::with_val(SCAN_MULTI_BITS, x);
        let multi = self.multi.functions(&low(b), &low(tt), &low(uu)).ok();
        std::array::from_fn(|k| {
            let e = &exact[k];
            let size = e.re.to_f64().hypot(e.im.to_f64());
            let mut row = [f64::NAN; 7];
            row[0] = size;
            if let Some(f) = &double {
                row[1] =
                    (f.values[k].re - e.re.to_f64()).hypot(f.values[k].im - e.im.to_f64()) / size;
                row[2] = f.errors[k] / size;
            }
            if let Some(f) = &double_double {
                let re = (f.values[k].re - e.re.to_double_float()).to_f64();
                let im = (f.values[k].im - e.im.to_double_float()).to_f64();
                row[3] = re.hypot(im) / size;
                row[4] = f.errors[k] / size;
            }
            if let Some(f) = &multi {
                let re = (f.values[k].re.clone() - &e.re).to_f64();
                let im = (f.values[k].im.clone() - &e.im).to_f64();
                row[5] = re.hypot(im) / size;
                row[6] = f.errors[k] / size;
            }
            row
        })
    }
}

/// Point `n` of a reproducible random sample of `(b, T, U)`: `b = mH^2/mt^2` is the
/// physical top value, log-uniform in `[1e-6, 1e10]` or next to the threshold `b = 4`;
/// `T` and `U` are log-uniform in `[1e-12, 1e10]` or in `[1e-4, 1e4]`.
fn random_point(n: u64) -> (f64, f64, f64) {
    // SplitMix64, to stay free of further dependencies.
    let uniform = |stream: u64| {
        let mut z = n
            .wrapping_mul(0x9E37_79B9_7F4A_7C15)
            .wrapping_add(stream.wrapping_mul(0xD1B5_4A32_D192_ED03));
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    };
    let b = match n % 3 {
        0 => 0.5228209462394333,
        1 => 10f64.powf(-6.0 + 16.0 * uniform(1)),
        _ => 4.0 * (1.0 + (2.0 * uniform(1) - 1.0) * 10f64.powf(-12.0 * uniform(4))),
    };
    let range = if n % 2 == 0 {
        (-12.0, 10.0)
    } else {
        (-4.0, 4.0)
    };
    let tt = 10f64.powf(range.0 + (range.1 - range.0) * uniform(2));
    let uu = 10f64.powf(range.0 + (range.1 - range.0) * uniform(3));
    (b, tt, uu)
}

/// The error bounds of the scalar functions are bounds: on random points over 22 orders of
/// magnitude in the invariants and 16 in `mH^2/mt^2`, every binary64, double-double and
/// 192-bit MPFR value that the kernels return is within the error they claim for it.
#[test]
fn error_bounds_of_the_scalar_functions_hold() {
    use rayon::prelude::*;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(8)
        .build()
        .unwrap();
    let rows: Vec<((f64, f64, f64), [[f64; 7]; 14])> = pool.install(|| {
        (0..1500u64)
            .into_par_iter()
            .map_init(ScanKernels::new, |kernels, n| {
                let (b, tt, uu) = random_point(7 * n + 1);
                ((b, tt, uu), kernels.point(b, tt, uu))
            })
            .collect()
    });
    let mut used = [0usize; 3];
    let mut worst = [0f64; 3];
    for ((b, tt, uu), row) in &rows {
        for (arithmetic, name) in ["binary64", "double-double", "192-bit MPFR"]
            .iter()
            .enumerate()
        {
            used[arithmetic] += usize::from(!row[1][1 + 2 * arithmetic].is_nan());
            for k in 1..14 {
                let (error, bound) = (row[k][1 + 2 * arithmetic], row[k][2 + 2 * arithmetic]);
                if error.is_nan() {
                    continue;
                }
                assert!(
                    error <= bound,
                    "{name} {} at b = {b:e}, T = {tt:e}, U = {uu:e}: error {error:e} above its bound {bound:e}",
                    NAMES[k]
                );
                worst[arithmetic] = worst[arithmetic].max(error / bound);
            }
        }
    }
    println!(
        "points used of {}: binary64 {}, double-double {}, MPFR {}; largest error/bound {:.2}, {:.2}, {:.2}",
        rows.len(),
        used[0],
        used[1],
        used[2],
        worst[0],
        worst[1],
        worst[2]
    );
    // The fixed-precision kernels decline only extreme hierarchies.
    assert!(used[0] > rows.len() / 2 && used[1] > used[0] && used[2] == rows.len());
}

/// Accuracy scan of the scalar functions, written as a table to the file named by
/// `PPHJ_TOPLOOP_SCAN_OUT`: `b T U` and, for each of the 13 functions, its magnitude and the
/// relative error and claimed bound in binary64, double-double and 192-bit MPFR arithmetic.
/// The points are `PPHJ_TOPLOOP_SCAN_POINTS` random ones (default 20000), or those of the
/// file `PPHJ_TOPLOOP_POINTS` (`s t u` in GeV^2 per line, with `mt = 173`).
/// Run with `--ignored --nocapture`.
#[test]
#[ignore = "diagnostic table, not a check"]
fn scan_scalar_functions() {
    use rayon::prelude::*;
    use std::io::Write;
    let path = std::env::var("PPHJ_TOPLOOP_SCAN_OUT").expect("set PPHJ_TOPLOOP_SCAN_OUT");
    let points: Vec<(f64, f64, f64)> = match std::env::var("PPHJ_TOPLOOP_POINTS") {
        Ok(file) => std::fs::read_to_string(file)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
            .map(|l| {
                let v: Vec<f64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
                let mt2 = 173.0 * 173.0;
                ((v[0] + v[1] + v[2]) / mt2, -v[1] / mt2, -v[2] / mt2)
            })
            .collect(),
        Err(_) => {
            let count: u64 = std::env::var("PPHJ_TOPLOOP_SCAN_POINTS")
                .map(|v| v.parse().unwrap())
                .unwrap_or(20_000);
            (0..count).map(random_point).collect()
        }
    };
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(16)
        .build()
        .unwrap();
    let rows: Vec<String> = pool.install(|| {
        points
            .par_iter()
            .map_init(ScanKernels::new, |kernels, &(b, tt, uu)| {
                let mut line = format!("{b:e} {tt:e} {uu:e}");
                for row in &kernels.point(b, tt, uu)[1..] {
                    for value in row {
                        line.push_str(&format!(" {value:.3e}"));
                    }
                }
                line
            })
            .collect()
    });
    let mut file = std::fs::File::create(&path).unwrap();
    writeln!(
        file,
        "# b T U then (|value|, error and bound in binary64, double-double, 192-bit MPFR) for {}",
        NAMES[1..].join(" ")
    )
    .unwrap();
    for row in &rows {
        writeln!(file, "{row}").unwrap();
    }
    println!("wrote {} rows to {path}", rows.len());
}

/// The rounding counts of the coefficients are derived from the generated table (verifier
/// defect: the former constant 32 was not a worst-case count) and they bound the rounding
/// of `combine` itself: with the same binary64 function values and no function error, the
/// binary64 result stays within its bound of the 300-bit result, on random points.
#[test]
fn coefficient_rounding_counts_follow_the_table_and_bound_the_rounding() {
    use super::integrals::Functions;
    use super::{COEFFICIENT_ROUNDINGS, COEFFICIENTS, MONOMIALS};
    let counts: &[f64] = &COEFFICIENT_ROUNDINGS;
    assert_eq!(counts.len(), COEFFICIENTS.len());
    let largest_sum = COEFFICIENTS
        .iter()
        .map(|c| c.monomials.1 - c.monomials.0)
        .max()
        .unwrap();
    let (low, high) = counts
        .iter()
        .fold((f64::INFINITY, 0f64), |(l, h), &c| (l.min(c), h.max(c)));
    println!(
        "coefficient rounding counts: {low} to {high} unit roundoffs; largest numerator {largest_sum} monomials of {}",
        MONOMIALS.len()
    );
    // Each count includes at least the products of a monomial, the division and the
    // accumulation over the terms of its form factor.
    assert!(low >= 8.0 && high > 32.0 && high < 150.0, "{low} .. {high}");

    let mut worst = 0f64;
    for n in 0..400u64 {
        let (b, tt, uu) = random_point(11 * n + 5);
        // Arbitrary O(1) complex function values, the same in both arithmetics.
        let value = |k: usize| {
            let x = ((n as f64 + 1.0) * (k as f64 + 0.5)).sin();
            let y = ((n as f64 + 2.0) * (k as f64 + 1.5)).cos();
            (x, y)
        };
        let double = Functions::<f64> {
            values: std::array::from_fn(|k| {
                let (x, y) = value(k);
                Complex::new(x, y)
            }),
            errors: [0.0; 14],
        };
        let multi = Functions::<Float> {
            values: std::array::from_fn(|k| {
                let (x, y) = value(k);
                Complex::new(Float::with_val(300, x), Float::with_val(300, y))
            }),
            errors: [0.0; 14],
        };
        let (low, bounds) = combine(&double, &b, &tt, &uu, f64::EPSILON / 2.0);
        let lift = |x: f64| Float::with_val(300, x);
        let (high, _) = combine(&multi, &lift(b), &lift(tt), &lift(uu), 0.0);
        for i in 0..4 {
            let dre = (Float::with_val(300, low[i].re) - &high[i].re).to_f64();
            let dim = (Float::with_val(300, low[i].im) - &high[i].im).to_f64();
            let error = dre.hypot(dim);
            if error > 0.0 {
                worst = worst.max(error / bounds[i]);
            }
            assert!(
                error <= bounds[i],
                "point {n}, F{}: rounding {error:e} above the bound {:e}",
                i + 1,
                bounds[i]
            );
        }
    }
    println!("coefficient rounding: largest error / bound {worst:.3e}");
}

/// The escalation clamps its last step to `max_bits` and follows double-double with MPFR
/// whenever `max_bits` allows any (verifier defect: start 300 / max 1024 stopped at 600,
/// and `max_bits < 256` never reached MPFR).
#[test]
fn escalation_clamps_to_the_largest_precision() {
    use super::{Options, Precision, TopLoop};
    let sequence = |options: Options| {
        let evaluator = TopLoop::with_options(options).unwrap();
        let mut steps = vec![options.start];
        while let Some(next) = evaluator.next_precision(*steps.last().unwrap()) {
            steps.push(next);
        }
        steps
    };
    use Precision::{Double, DoubleDouble, Multi};
    assert_eq!(
        sequence(Options::default()),
        vec![Double, DoubleDouble, Multi(256), Multi(512), Multi(1024)]
    );
    assert_eq!(
        sequence(Options {
            start: Multi(300),
            ..Options::default()
        }),
        vec![Multi(300), Multi(600), Multi(1024)]
    );
    assert_eq!(
        sequence(Options {
            max_bits: 128,
            ..Options::default()
        }),
        vec![Double, DoubleDouble, Multi(128)]
    );
    assert_eq!(
        sequence(Options {
            max_bits: 32,
            ..Options::default()
        }),
        vec![Double, DoubleDouble]
    );
    assert_eq!(
        sequence(Options {
            max_bits: 4096,
            start: Multi(3000),
            ..Options::default()
        }),
        vec![Multi(3000), Multi(4096)]
    );
}
