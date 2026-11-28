//! Robustness of the finite-top form factors in the regions a Monte Carlo integration
//! reaches: across `s = 4 mt^2`, around `mH = 2 mt`, next to `s = mH^2` (soft), at small
//! transverse momentum (collinear), at high energy and for extreme quark masses.
//!
//! Every point is evaluated with the default options and compared with a 512-bit MPFR
//! evaluation of the same binary64 input.

use pp_hj::symbolica::domains::float::Complex;
use pp_hj::top_loop::{Options, Point, Precision, TopLoop, gram_contraction};

const MT: f64 = 173.0;
const MH: f64 = 125.09;

struct Scan {
    evaluator: TopLoop,
    reference: TopLoop,
    worst: f64,
    counts: [usize; 3],
}

impl Scan {
    fn new() -> Self {
        Self {
            evaluator: TopLoop::new().unwrap(),
            reference: TopLoop::with_options(Options {
                start: Precision::Multi(512),
                ..Options::default()
            })
            .unwrap(),
            worst: 0.0,
            counts: [0; 3],
        }
    }

    /// Evaluate at `(s, t, u)` and check against the reference.
    fn check(&mut self, s: f64, t: f64, u: f64, mt: f64) {
        let point = Point::Mandelstam { s, t, u };
        let got = self
            .evaluator
            .evaluate(point, mt)
            .unwrap_or_else(|e| panic!("{point:?}, mt = {mt}: {e}"));
        let exact = self
            .reference
            .evaluate(point, mt)
            .unwrap_or_else(|e| panic!("reference at {point:?}, mt = {mt}: {e}"));
        let (a, b) = (&got.form_factors.values, &exact.form_factors.values);
        assert!(
            a.iter().all(|z| z.re.is_finite() && z.im.is_finite()),
            "{point:?}: {a:?}"
        );
        let difference: [Complex<f64>; 4] = std::array::from_fn(|i| a[i] - b[i]);
        let distance =
            (gram_contraction(&difference, s, t, u) / gram_contraction(b, s, t, u)).sqrt();
        let tolerance = self.evaluator.options().tolerance;
        assert!(
            distance <= tolerance && got.relative_error <= tolerance,
            "{point:?}, mt = {mt}: distance {distance:e}, estimate {:e}, {:?}",
            got.relative_error,
            got.precision
        );
        self.worst = self.worst.max(distance);
        self.counts[match got.precision {
            Precision::Double => 0,
            Precision::DoubleDouble => 1,
            Precision::Multi(_) => 2,
        }] += 1;
    }

    /// `t = -fraction (s - mH^2)` at Higgs mass `mh`.
    fn check_fraction(&mut self, s: f64, fraction: f64, mh: f64, mt: f64) {
        let span = s - mh * mh;
        self.check(s, -span * fraction, -span * (1.0 - fraction), mt);
    }

    fn report(&self, what: &str) {
        println!(
            "{what}: worst Gram distance {:.2e}; binary64 {}, double-double {}, MPFR {}",
            self.worst, self.counts[0], self.counts[1], self.counts[2]
        );
    }
}

const OFFSETS: [f64; 8] = [1e-1, 1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-13, 1e-15];

#[test]
fn across_the_top_threshold() {
    let mut scan = Scan::new();
    let threshold = 4.0 * MT * MT;
    for fraction in [0.03, 0.31, 0.5, 0.97] {
        scan.check_fraction(threshold, fraction, MH, MT);
        for offset in OFFSETS {
            scan.check_fraction(threshold * (1.0 + offset), fraction, MH, MT);
            scan.check_fraction(threshold * (1.0 - offset), fraction, MH, MT);
        }
    }
    // The crossed thresholds |t| = 4 mt^2 and |u| = 4 mt^2 are not singular, but the
    // scalar integrals switch representation there.
    for rs in [500.0f64, 2000.0] {
        for offset in [0.0, 1e-3, -1e-3, 1e-9, -1e-9, 1e-15, -1e-15] {
            let (s, t) = (rs * rs, -threshold * (1.0 + offset));
            scan.check(s, t, MH * MH - s - t, MT);
            scan.check(s, MH * MH - s - t, t, MT);
        }
    }
    scan.report("top threshold");
}

#[test]
fn around_mh_equal_two_mt() {
    let mut scan = Scan::new();
    for mh in [
        100.0, 300.0, 340.0, 345.999, 346.0, 346.001, 350.0, 500.0, 1500.0,
    ] {
        for rs in [mh + 0.5, mh + 40.0, 3.0 * mh, 6000.0] {
            for fraction in [0.07, 0.6] {
                scan.check_fraction(rs * rs, fraction, mh, MT);
            }
        }
    }
    for offset in OFFSETS {
        for sign in [1.0, -1.0] {
            let mh = 2.0 * MT * (1.0 + sign * offset);
            scan.check_fraction(1000.0f64.powi(2), 0.4, mh, MT);
        }
    }
    scan.report("mH around 2 mt");
}

#[test]
fn soft_limit() {
    let mut scan = Scan::new();
    let mh2 = MH * MH;
    for offset in [1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-8, 1e-10, 1e-12] {
        for fraction in [0.02, 0.5, 0.8] {
            // t and u are given, as a Monte Carlo would compute them from the momenta.
            let (t, u) = (-mh2 * offset * fraction, -mh2 * offset * (1.0 - fraction));
            scan.check(mh2 + (-t - u), t, u, MT);
        }
    }
    scan.report("soft limit");
}

#[test]
fn collinear_limits() {
    let mut scan = Scan::new();
    let mh2 = MH * MH;
    for rs in [130.0f64, 250.0, 346.0, 500.0, 3000.0, 13000.0] {
        let s = rs * rs;
        for ratio in [1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 1e-14, 1e-16, 1e-18] {
            let small = -s * ratio;
            let large = mh2 - s - small;
            scan.check(s, small, large, MT);
            scan.check(s, large, small, MT);
        }
    }
    scan.report("collinear limits");
}

#[test]
fn high_energy() {
    let mut scan = Scan::new();
    for rs in [1.0e4f64, 1.0e5, 1.0e6, 1.0e7, 1.0e9] {
        for fraction in [1e-9, 1e-5, 1e-2, 0.3, 0.5, 0.99, 1.0 - 1e-7] {
            scan.check_fraction(rs * rs, fraction, MH, MT);
        }
    }
    scan.report("high energy");
}

#[test]
fn extreme_quark_masses() {
    let mut scan = Scan::new();
    for mt in [1e-3, 0.1, 4.18, 60.0, 1.0e3, 1.0e4, 1.0e6, 1.0e8] {
        for rs in [126.0f64, 300.0, 2000.0] {
            for fraction in [1e-4, 0.25, 0.5] {
                scan.check_fraction(rs * rs, fraction, MH, mt);
            }
        }
    }
    scan.report("extreme quark masses");
}
