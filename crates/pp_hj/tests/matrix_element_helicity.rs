//! Per-helicity error bounds of `MatrixElement` (HEFT + top loop) against multi-precision
//! references: the bounds must be honest, and the points flagged as missing the target
//! should mostly be points that really miss it.
//!
//! The measurement on the verifier's stressed set and on the 29,175 points of the old Monte
//! Carlo table is ignored by default (it needs 256-bit references of every point):
//!
//! ```text
//! cargo test --release -p pp_hj --test matrix_element_helicity -- --ignored --nocapture
//! ```
//!
//! A false alarm is a flagged point (some term misses the target according to its error
//! estimate) at which every flagged term actually meets the target against the reference.
//!
//! Measured with this file (CORE3, `work/core3/flags_{before,after}.log`), target 1e-5,
//! flagged points / false alarms, before and after the per-form-factor bounds:
//!
//! | set                     | `+-+`              | `-++`              |
//! |-------------------------|--------------------|--------------------|
//! | 3,000 stressed points   | 508 / 465 -> 63 / 20 | 519 / 462 -> 78 / 21 |
//! | 29,175 table points     | 76 / 75 -> 1 / 0     | 71 / 71 -> 1 / 1     |

use std::io::Read;
use std::sync::Arc;

use pp_hj::kinematics::{KinematicsBatch, Mandelstam, MomentumBatch};
use pp_hj::matrix_element::{
    AlphaS, DetailedEvaluation, EstimatedFormFactors, FormFactorProvider, HelicitySelection,
    MatrixElement, Term, product_from_helicity_coefficients, tensor_coefficients,
};
use pp_hj::params::Parameters;
use pp_hj::symbolica::domains::float::{Complex, Float, Real, RealLike};
use pp_hj::tensor::{HelicityConfiguration, helicity_coefficients};
use pp_hj::top_loop::{Point, TopLoop, TopLoopProvider};
use pp_hj::{Contribution, FormFactors, heft};
use rayon::prelude::*;

mod old_code;

/// Precision of the references.
const BITS: u32 = 256;

fn terms() -> Vec<Term> {
    vec![
        Term::top_loop_squared(),
        Term::pair(Contribution::TopLoop, Contribution::Heft),
        Term::heft_squared(),
        Term::squared(&[Contribution::TopLoop, Contribution::Heft]).unwrap(),
    ]
}

fn selections() -> Vec<HelicitySelection> {
    let mut selections = vec![HelicitySelection::Summed];
    for (l1, l2, l4) in [(1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)] {
        selections.push(HelicitySelection::Configuration(
            HelicityConfiguration::new(l1, l2, l4).unwrap(),
        ));
    }
    selections
}

/// A pool of at most 16 threads for the references (the host is shared).
fn pool() -> rayon::ThreadPool {
    rayon::ThreadPoolBuilder::new()
        .num_threads(16)
        .build()
        .unwrap()
}

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    fn range(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.next()
    }
}

/// The CORE2 verifier's stressed set: bulk, collinear (to 1e-10), soft (to 1e-8 above
/// `mH`), next to `sqrt(s) = 2 mt` (to 1e-9), high energy (to 100 TeV) and high-energy
/// collinear points, in turn. `t` and `u` are formed without cancellation and `s` is
/// `rs^2`, so the batch is closed to rounding.
fn stressed_points(
    n: usize,
    seed: u64,
    mh2: f64,
    mt: f64,
) -> (KinematicsBatch<f64>, Vec<&'static str>) {
    let mut r = Rng(seed);
    let mh = mh2.sqrt();
    let (mut s, mut t, mut u, mut kinds) = (vec![], vec![], vec![], vec![]);
    for i in 0..n {
        let (rs, f, kind) = match i % 6 {
            0 => (
                mh * 1.01 * (3000.0 / (mh * 1.01)).powf(r.next()),
                r.range(0.01, 0.99),
                "bulk",
            ),
            1 => {
                let rs = 200.0 * (50000.0f64 / 200.0).powf(r.next());
                let e = 10f64.powf(-r.range(3.0, 10.0));
                (rs, if r.next() < 0.5 { e } else { 1.0 - e }, "collinear")
            }
            2 => (
                mh * (1.0 + 10f64.powf(-r.range(2.0, 8.0))),
                r.range(0.001, 0.999),
                "soft",
            ),
            3 => {
                let d = 10f64.powf(-r.range(3.0, 9.0));
                let sign = if r.next() < 0.5 { d } else { -d };
                (2.0 * mt * (1.0 + sign), r.range(0.01, 0.99), "threshold")
            }
            4 => (
                3000.0 * (100000.0f64 / 3000.0).powf(r.next()),
                r.range(0.05, 0.95),
                "high",
            ),
            _ => {
                let rs = 3000.0 * (50000.0f64 / 3000.0).powf(r.next());
                let e = 10f64.powf(-r.range(2.0, 7.0));
                (
                    rs,
                    if r.next() < 0.5 { e } else { 1.0 - e },
                    "high-collinear",
                )
            }
        };
        let sv = rs * rs;
        let total = sv - mh2;
        let (tv, uv) = if f < 0.5 {
            (-total * f, -total + total * f)
        } else {
            (-total + total * (1.0 - f), -total * (1.0 - f))
        };
        s.push(sv);
        t.push(tv);
        u.push(uv);
        kinds.push(kind);
    }
    (KinematicsBatch::from_s_t_u(s, t, u, mh2).unwrap(), kinds)
}

/// The momenta and strong couplings of the old plugin's Monte Carlo table.
fn table() -> (MomentumBatch<f64>, Vec<f64>) {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/core_data/processed_fm_grid_30k_HEFT.dat.gz"
    );
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let mut lines = text.lines();
    let count: usize = lines.next().unwrap().trim().parse().unwrap();
    let mut rows = Vec::with_capacity(16 * count);
    let mut alpha_s = Vec::with_capacity(count);
    for line in lines.filter(|l| !l.trim().is_empty()) {
        let x: Vec<f64> = line
            .split_whitespace()
            .map(|v| v.replace(['D', 'd'], "E").parse().unwrap())
            .collect();
        rows.extend_from_slice(&x[..16]);
        alpha_s.push(x[16] * x[16] / (4.0 * std::f64::consts::PI));
    }
    assert_eq!(alpha_s.len(), count);
    (MomentumBatch::from_rows(&rows).unwrap(), alpha_s)
}

/// 256-bit top-loop form factors at `(mh2, t, u)`.
fn reference_top(points: &KinematicsBatch<f64>, mt: f64) -> Vec<[Complex<Float>; 4]> {
    pool().install(|| {
        (0..points.len())
            .into_par_iter()
            .map_init(
                || TopLoop::new().unwrap(),
                |evaluator, i| {
                    let point = Point::MassAndTransfers {
                        mh2: points.mh2,
                        t: points.t[i],
                        u: points.u[i],
                    };
                    let (form_factors, estimate) =
                        evaluator.evaluate_multi(point, mt, BITS).unwrap();
                    assert!(estimate < 1e-40, "point {i}: estimate {estimate}");
                    form_factors.values
                },
            )
            .collect()
    })
}

/// The four terms in 256-bit arithmetic at the closed point `s = mh2 - t - u`, with the
/// HEFT suppressed class from its closed form.
fn reference_terms(
    parameters: &Parameters,
    points: &KinematicsBatch<f64>,
    alpha_s: &[f64],
    top: &[[Complex<Float>; 4]],
    helicity: HelicitySelection,
) -> Vec<[f64; 4]> {
    let f = |x: f64| Float::with_val(BITS, x);
    // The coupling factors divided by aS^(3/2) come from a symbolic evaluation, which an
    // unlicensed Symbolica allows on one thread only: compute them here, on the calling
    // thread, and only multiply by aS^(3/2) in the pool (prefactor_at does the same).
    let stripped_top = parameters
        .stripped_prefactor_at(Contribution::TopLoop, &f(1.0))
        .unwrap();
    let stripped_heft = parameters
        .stripped_prefactor_at(Contribution::Heft, &f(1.0))
        .unwrap();
    let scaled = |stripped: &Complex<Float>, a: &Float| {
        let power = a.clone() * &a.sqrt();
        Complex::new(stripped.re.clone() * &power, stripped.im.clone() * &power)
    };
    pool().install(|| {
        (0..points.len())
            .into_par_iter()
            .map(|i| {
                let a = f(alpha_s[i]);
                let top_prefactor = scaled(&stripped_top, &a);
                let heft_prefactor = scaled(&stripped_heft, &a);
                let k = Mandelstam {
                    s: f(points.mh2) - &f(points.t[i]) - &f(points.u[i]),
                    t: f(points.t[i]),
                    u: f(points.u[i]),
                    mh2: f(points.mh2),
                };
                let ht = helicity_coefficients(
                    &tensor_coefficients(
                        &top_prefactor,
                        &pp_hj::FormFactors {
                            values: top[i].clone(),
                        },
                    ),
                    &k,
                );
                let mut hh = helicity_coefficients(
                    &tensor_coefficients(&heft_prefactor, &heft::form_factors(&k)),
                    &k,
                );
                let kc = heft::outgoing_opposite_combination(&k);
                hh[1] = Complex::new(
                    heft_prefactor.re.clone() * &kc.re - heft_prefactor.im.clone() * &kc.im,
                    heft_prefactor.re.clone() * &kc.im + heft_prefactor.im.clone() * &kc.re,
                );
                let sum: [Complex<Float>; 4] = std::array::from_fn(|j| {
                    Complex::new(ht[j].re.clone() + &hh[j].re, ht[j].im.clone() + &hh[j].im)
                });
                let p = |x: &[Complex<Float>; 4], y: &[Complex<Float>; 4]| {
                    product_from_helicity_coefficients(x, y, &k, helicity)
                };
                [
                    p(&ht, &ht).to_f64(),
                    (p(&ht, &hh) * &f(2.0)).to_f64(),
                    p(&hh, &hh).to_f64(),
                    p(&sum, &sum).to_f64(),
                ]
            })
            .collect()
    })
}

/// What the flags of one evaluation are worth against the references.
#[derive(Debug, Default)]
struct FlagStatistics {
    flagged: usize,
    false_alarms: usize,
    /// Term values whose true error exceeds the estimate (beyond 1e-14 of the scale).
    underestimates: usize,
    /// Term values flagged as met with a true error above the target.
    false_met: usize,
    rerequested: usize,
    rounds: usize,
    /// Largest true error / estimate.
    worst_ratio: f64,
}

fn flag_statistics(
    detailed: &DetailedEvaluation,
    reference: &[[f64; 4]],
    target: f64,
) -> FlagStatistics {
    let mut statistics = FlagStatistics {
        rerequested: detailed.rerequested_points(),
        rounds: detailed.rounds.len(),
        ..Default::default()
    };
    for i in 0..detailed.len() {
        assert!(
            detailed.failures[i].is_none(),
            "point {i}: {:?}",
            detailed.failures[i]
        );
        let mut all_flagged_fine = true;
        for (k, term) in detailed.terms.iter().enumerate() {
            let error = (term.values[i] - reference[i][k]).abs();
            if error > term.errors[i] + 1e-14 * term.scales[i] {
                statistics.underestimates += 1;
            }
            if term.errors[i] > 0.0 {
                statistics.worst_ratio = statistics.worst_ratio.max(error / term.errors[i]);
            }
            if term.target_met[i] {
                if error > target * term.scales[i] + 1e-14 * term.scales[i] {
                    statistics.false_met += 1;
                }
            } else if error > target * term.scales[i] {
                all_flagged_fine = false;
            }
        }
        if !detailed.target_met[i] {
            statistics.flagged += 1;
            if all_flagged_fine {
                statistics.false_alarms += 1;
            }
        }
    }
    statistics
}

fn report(label: &str, helicity: HelicitySelection, target: f64, n: usize, s: &FlagStatistics) {
    let name = match helicity {
        HelicitySelection::Summed => "summed".to_owned(),
        HelicitySelection::Configuration(c) => format!("{c}"),
    };
    println!(
        "{label} {name:>9} target {target:.0e}: flagged {:5} of {n} ({:.3} %), false alarms {:5} ({:.1} % of flagged), re-requested {:5}, rounds {}, underestimates {}, met but above target {}, worst true/estimate {:.3}",
        s.flagged,
        100.0 * s.flagged as f64 / n as f64,
        s.false_alarms,
        if s.flagged == 0 {
            0.0
        } else {
            100.0 * s.false_alarms as f64 / s.flagged as f64
        },
        s.rerequested,
        s.rounds,
        s.underestimates,
        s.false_met,
        s.worst_ratio,
    );
}

/// Evaluate the four terms with a fresh top-loop provider (statistics per run).
fn evaluate(
    parameters: &Parameters,
    points: &KinematicsBatch<f64>,
    alpha_s: &[f64],
    helicity: HelicitySelection,
    target: f64,
) -> (DetailedEvaluation, Arc<TopLoopProvider>) {
    let provider = Arc::new(TopLoopProvider::new(parameters));
    let engine = MatrixElement::new(parameters.clone())
        .with_provider(Contribution::TopLoop, provider.clone())
        .with_precision_target(target)
        .unwrap()
        .with_threads(16)
        .unwrap();
    let detailed = engine
        .evaluate_detailed(&terms(), points, AlphaS::PerPoint(alpha_s), helicity)
        .unwrap();
    (detailed, provider)
}

/// The top-loop provider without its per-form-factor bounds: only the Gram-norm estimate
/// reaches the evaluator, as before CORE3 (and as for providers that do not implement
/// `form_factors_bounded_per_point`).
struct GramOnly(TopLoopProvider);

impl FormFactorProvider for GramOnly {
    fn form_factors(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
    ) -> pp_hj::Result<Vec<FormFactors<f64>>> {
        self.0.form_factors(contribution, points)
    }

    fn form_factors_estimated_per_point(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
        tolerance: &[f64],
    ) -> pp_hj::Result<Vec<pp_hj::Result<EstimatedFormFactors<f64>>>> {
        self.0
            .form_factors_estimated_per_point(contribution, points, tolerance)
    }
}

/// CORE2 verifier: per-helicity bounds of the classes `+-+` and `-++` took the Gram-norm
/// error as the error of one helicity amplitude, so that about 17 % of the stressed points
/// were flagged and 90 % of those met the target. With the top loop's per-form-factor
/// bounds the flags are rare and mostly real, and the bounds stay honest.
#[test]
fn per_helicity_bounds_use_the_form_factor_bounds() {
    let parameters = Parameters::default();
    let (points, _) = stressed_points(600, 11, parameters.mh2(), parameters.mt());
    let alpha_s = vec![parameters.alpha_s(); points.len()];
    let top = reference_top(&points, parameters.mt());
    let target = 1e-5;
    let run = |helicity: HelicitySelection, bounds: bool| {
        let provider: Arc<dyn FormFactorProvider> = if bounds {
            Arc::new(TopLoopProvider::new(&parameters))
        } else {
            Arc::new(GramOnly(TopLoopProvider::new(&parameters)))
        };
        MatrixElement::new(parameters.clone())
            .with_provider(Contribution::TopLoop, provider)
            .with_threads(8)
            .unwrap()
            .evaluate_detailed(&terms(), &points, AlphaS::PerPoint(&alpha_s), helicity)
            .unwrap()
    };
    for (l1, l2, l4) in [(1, -1, 1), (-1, 1, 1)] {
        let helicity =
            HelicitySelection::Configuration(HelicityConfiguration::new(l1, l2, l4).unwrap());
        let reference = reference_terms(&parameters, &points, &alpha_s, &top, helicity);
        let with = flag_statistics(&run(helicity, true), &reference, target);
        let without = flag_statistics(&run(helicity, false), &reference, target);
        report("with bounds   ", helicity, target, points.len(), &with);
        report("without bounds", helicity, target, points.len(), &without);
        for statistics in [&with, &without] {
            assert_eq!(statistics.underestimates, 0);
            assert_eq!(statistics.false_met, 0);
        }
        assert!(
            4 * with.flagged <= without.flagged,
            "{with:?} vs {without:?}"
        );
        assert!(
            5 * with.false_alarms <= without.false_alarms,
            "{with:?} vs {without:?}"
        );
        assert!(2 * with.false_alarms <= with.flagged, "{with:?}");
        assert!(with.rerequested < without.rerequested);
    }
    // Helicity-summed terms keep the Gram-norm estimate: identical either way.
    let (a, b) = (
        run(HelicitySelection::Summed, true),
        run(HelicitySelection::Summed, false),
    );
    for (x, y) in a.terms.iter().zip(&b.terms) {
        assert_eq!(x.values, y.values);
        assert_eq!(x.errors, y.errors);
    }
}

#[test]
#[ignore = "measurement on 3,000 stressed and 29,175 table points with 256-bit references"]
fn per_helicity_flag_rates_on_the_stressed_set_and_the_table() {
    // The verifier's stressed set (default parameters, seed 11).
    let parameters = Parameters::default();
    let (points, kinds) = stressed_points(3000, 11, parameters.mh2(), parameters.mt());
    let alpha_s = vec![parameters.alpha_s(); points.len()];
    let top = reference_top(&points, parameters.mt());
    for helicity in selections() {
        let reference = reference_terms(&parameters, &points, &alpha_s, &top, helicity);
        for target in [1e-5, 1e-8] {
            let (detailed, provider) = evaluate(&parameters, &points, &alpha_s, helicity, target);
            let statistics = flag_statistics(&detailed, &reference, target);
            report("stressed", helicity, target, points.len(), &statistics);
            let mut by_kind = std::collections::BTreeMap::<&str, usize>::new();
            for i in (0..points.len()).filter(|&i| !detailed.target_met[i]) {
                *by_kind.entry(kinds[i]).or_default() += 1;
            }
            println!(
                "    flagged by kind {by_kind:?}; top-loop provider {:?}",
                provider.statistics()
            );
        }
    }

    // The Monte Carlo table, momenta entry (the old parameter card, per-row strong coupling).
    let parameters = old_code::parameters();
    let (momenta, alpha_s) = table();
    let points = momenta.mandelstam(&parameters.mh2(), &1e-6).unwrap();
    let mut closed = points.clone();
    for i in 0..closed.len() {
        closed.s[i] = closed.mh2 - closed.t[i] - closed.u[i];
    }
    let top = reference_top(&closed, parameters.mt());
    let terms = terms();
    for helicity in selections() {
        let reference = reference_terms(&parameters, &closed, &alpha_s, &top, helicity);
        let target = 1e-5;
        let provider = Arc::new(TopLoopProvider::new(&parameters));
        let engine = MatrixElement::new(parameters.clone())
            .with_provider(Contribution::TopLoop, provider.clone())
            .with_threads(16)
            .unwrap();
        let detailed = engine
            .evaluate_momenta_detailed(&terms, &momenta, AlphaS::PerPoint(&alpha_s), helicity, 1e-6)
            .unwrap();
        let statistics = flag_statistics(&detailed, &reference, target);
        report("table", helicity, target, momenta.len(), &statistics);
        println!("    top-loop provider {:?}", provider.statistics());
    }
}
