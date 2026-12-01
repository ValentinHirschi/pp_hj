//! The top loop through `MatrixElement` with the default-registered provider: the old
//! check_sa number, helicity sums, interferences, Bose symmetry through the provider, the
//! precision target against multi-precision references, threads and complex amplitudes.

use std::sync::Arc;

use pp_hj::kinematics::{KinematicsBatch, Mandelstam, MomentumBatch, PhaseSpacePoint};
use pp_hj::matrix_element::{
    AlphaS, FormFactorProvider, HelicitySelection, MatrixElement, Term, product,
    tensor_coefficients,
};
use pp_hj::params::Parameters;
use pp_hj::symbolica::domains::float::{Complex, Float, RealLike};
use pp_hj::tensor::{HelicityConfiguration, bose_image};
use pp_hj::top_loop::{Point, TopLoop, TopLoopProvider, gram_contraction};
use pp_hj::{Contribution, heft};

mod old_code;

const MH: f64 = 125.09;
const MT: f64 = 173.0;

fn check_sa(parameters: &Parameters) -> KinematicsBatch<f64> {
    let mh2 = parameters.mh2();
    KinematicsBatch::from_s_t(vec![1.0e6], vec![-2.957_458_221_065_934e5], mh2).unwrap()
}

fn top_and_heft_terms() -> Vec<Term> {
    vec![
        Term::top_loop_squared(),
        Term::pair(Contribution::TopLoop, Contribution::Heft),
        Term::heft_squared(),
        Term::squared(&[Contribution::TopLoop, Contribution::Heft]).unwrap(),
    ]
}

/// A spread of physical points: bulk, soft, collinear, next to s = 4 mt^2, high energy.
fn hard_points(mh2: f64) -> KinematicsBatch<f64> {
    let mut s = Vec::new();
    let mut t = Vec::new();
    let mut u = Vec::new();
    let mut push = |rs: f64, fraction: f64| {
        // t = -(s - mh2) fraction, u = -(s - mh2) (1 - fraction), both from the
        // transverse momentum without cancellation.
        let s_value = rs * rs;
        let total = s_value - mh2;
        s.push(s_value);
        t.push(-total * fraction);
        u.push(-total * (1.0 - fraction));
    };
    for (rs, fraction) in [
        (1000.0, 0.3),
        (300.0, 0.5),
        (MH * (1.0 + 1e-6), 0.4),
        (500.0, 1e-9),
        (500.0, 1.0 - 1e-7),
        (2.0 * MT * (1.0 + 1e-6), 0.2),
        (2.0 * MT * (1.0 - 1e-6), 0.6),
        (13000.0, 0.5),
        (13000.0, 1e-6),
        (700.0, 0.01),
    ] {
        push(rs, fraction);
    }
    KinematicsBatch::from_s_t_u(s, t, u, mh2).unwrap()
}

/// Reference values of the terms, computed entirely in 512-bit MPFR from the binary64
/// `mh2`, `t`, `u`: top-loop form factors from MPFR kernels, HEFT form factors, prefactors
/// and the helicity projection (so that the suppressed class has no cancellation either).
fn reference_values(
    parameters: &Parameters,
    points: &KinematicsBatch<f64>,
    terms: &[Term],
    helicity: HelicitySelection,
) -> Vec<Vec<f64>> {
    const BITS: u32 = 512;
    let f = |x: f64| Float::with_val(BITS, x);
    let alpha_s = f(parameters.alpha_s());
    let prefactor = |c: Contribution| parameters.prefactor_at(c, &alpha_s).unwrap();
    let (top_prefactor, heft_prefactor) = (
        prefactor(Contribution::TopLoop),
        prefactor(Contribution::Heft),
    );
    let mut evaluator = TopLoop::new().unwrap();
    let mut values = vec![Vec::with_capacity(points.len()); terms.len()];
    for i in 0..points.len() {
        let point = Point::MassAndTransfers {
            mh2: points.mh2,
            t: points.t[i],
            u: points.u[i],
        };
        let (top, estimate) = evaluator.evaluate_multi(point, MT, BITS).unwrap();
        assert!(estimate < 1e-100, "point {i}: 512-bit estimate {estimate}");
        // The point is (mh2, t, u) with s = mh2 - t - u, as the top-loop provider and the
        // closed form of the suppressed HEFT class take it (the binary64 s differs from
        // it by the rounding of the invariants).
        let k = Mandelstam {
            s: f(points.mh2) - &f(points.t[i]) - &f(points.u[i]),
            t: f(points.t[i]),
            u: f(points.u[i]),
            mh2: f(points.mh2),
        };
        let heft_ff = heft::form_factors(&k);
        let top_c = tensor_coefficients(&top_prefactor, &top);
        let heft_c = tensor_coefficients(&heft_prefactor, &heft_ff);
        let coefficients = |set: &std::collections::BTreeSet<Contribution>| {
            let mut total: [Complex<Float>; 4] =
                std::array::from_fn(|_| Complex::new(f(0.0), f(0.0)));
            for c in set {
                let add = match c {
                    Contribution::TopLoop => &top_c,
                    Contribution::Heft => &heft_c,
                    other => panic!("no reference for {other:?}"),
                };
                for j in 0..4 {
                    total[j] = Complex::new(
                        total[j].re.clone() + &add[j].re,
                        total[j].im.clone() + &add[j].im,
                    );
                }
            }
            total
        };
        for (term, column) in terms.iter().zip(values.iter_mut()) {
            let a = coefficients(term.left());
            let b = coefficients(term.right());
            let weight = if term.is_square() { 1.0 } else { 2.0 };
            column.push(weight * product(&a, &b, &k, helicity).to_f64());
        }
    }
    values
}

#[test]
fn check_sa_top_loop_squared_through_the_default_provider() {
    let parameters = old_code::parameters();
    let engine = MatrixElement::new(parameters.clone());
    assert!(engine.has_provider(Contribution::TopLoop));
    let points = check_sa(&parameters);
    let detailed = engine
        .evaluate_detailed(
            &[Term::top_loop_squared()],
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    let value = detailed.terms[0].values[0];
    let reference = 1.175_645_268_397_211_9e-3;
    println!(
        "check_sa |top loop|^2 = {value:.16e} (old {reference:.16e}), deviation {:.2e}, estimated relative error {:.2e}",
        (value / reference - 1.0).abs(),
        detailed.terms[0].relative_errors()[0]
    );
    assert!((value / reference - 1.0).abs() < 1e-12, "{value:e}");
    assert!(detailed.all_met());
    assert!(detailed.rounds.is_empty());
    // The provider's error estimate is the top loop's Gram-norm bound.
    let estimate = detailed.contributions[&Contribution::TopLoop].relative_errors[0];
    assert!(estimate > 0.0 && estimate < 1e-10, "{estimate}");
}

#[test]
fn helicity_configurations_of_the_top_loop_add_up_and_interferences_are_consistent() {
    let parameters = old_code::parameters();
    let engine = MatrixElement::new(parameters.clone());
    let mut points = check_sa(&parameters);
    let more = hard_points(parameters.mh2());
    points.s.extend(&more.s);
    points.t.extend(&more.t);
    points.u.extend(&more.u);
    let terms = top_and_heft_terms();
    let summed = engine
        .evaluate(
            &terms,
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    let mut totals = vec![vec![0.0; points.len()]; terms.len()];
    for configuration in HelicityConfiguration::ALL {
        let values = engine
            .evaluate(
                &terms,
                &points,
                AlphaS::Reference,
                HelicitySelection::Configuration(configuration),
            )
            .unwrap();
        for (total, value) in totals.iter_mut().zip(&values) {
            for (t, v) in total.iter_mut().zip(value) {
                *t += v;
            }
        }
    }
    for i in 0..points.len() {
        let (top2, interference, heft2, sum2) =
            (summed[0][i], summed[1][i], summed[2][i], summed[3][i]);
        for (term, total) in totals.iter().enumerate() {
            let scale = summed[0][i] + summed[2][i];
            assert!(
                (total[i] - summed[term][i]).abs() <= 1e-13 * scale,
                "point {i}, term {term}: {} vs {}",
                total[i],
                summed[term][i]
            );
        }
        // |A + B|^2 = |A|^2 + |B|^2 + 2 Re(A conj B), to rounding.
        assert!(
            (sum2 - (top2 + heft2 + interference)).abs() <= 1e-13 * (top2 + heft2),
            "point {i}"
        );
        // Cauchy-Schwarz.
        assert!(interference.abs() <= 2.0 * (top2 * heft2).sqrt() * (1.0 + 1e-12));
    }
    // At check_sa (the old parameter card): the old |top|^2 and |HEFT|^2.
    assert!((summed[0][0] / 1.175_645_268_397_211_9e-3 - 1.0).abs() < 1e-12);
    assert!((summed[2][0] / 2.175_401_490_388_094_3e-3 - 1.0).abs() < 1e-13);
    println!(
        "check_sa: 2 Re(top HEFT*) = {:.16e}, |top + HEFT|^2 = {:.16e}",
        summed[1][0], summed[3][0]
    );
}

#[test]
fn top_loop_form_factors_are_bose_symmetric_through_the_provider() {
    let parameters = Parameters::new(pp_hj::params::SmInputs::electroweak_reference()).unwrap();
    let provider = TopLoopProvider::new(&parameters);
    let mh2 = parameters.mh2();
    let mut state = 0x2545F4914F6CDD1D_u64;
    let mut uniform = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut points = KinematicsBatch::new(mh2);
    for _ in 0..300 {
        let rs = MH * (1.0 + 10f64.powf(-4.0 + 6.0 * uniform()));
        let fraction = 10f64.powf(-6.0 * uniform());
        let total = rs * rs - mh2;
        let t = -total * fraction;
        let u = -total * (1.0 - fraction);
        points.s.push(rs * rs);
        points.t.push(t);
        points.u.push(u);
    }
    let swapped =
        KinematicsBatch::from_s_t_u(points.s.clone(), points.u.clone(), points.t.clone(), mh2)
            .unwrap();
    let tolerance = vec![1e-10; points.len()];
    let direct = provider
        .form_factors_estimated(Contribution::TopLoop, &points, &tolerance)
        .unwrap();
    let image = provider
        .form_factors_estimated(Contribution::TopLoop, &swapped, &tolerance)
        .unwrap();
    let mut worst = 0f64;
    for i in 0..points.len() {
        let k = points.get(i);
        let predicted = bose_image(&image[i].form_factors.values, &k);
        let a = &direct[i].form_factors.values;
        let difference: [Complex<f64>; 4] = std::array::from_fn(|j| a[j] - predicted[j]);
        let norm = gram_contraction(a, k.s, k.t, k.u).sqrt();
        let distance = gram_contraction(&difference, k.s, k.t, k.u).sqrt() / norm;
        // The estimates, plus the binary64 arithmetic of the comparison itself.
        let allowed = direct[i].relative_error + image[i].relative_error + 8.0 * f64::EPSILON;
        worst = worst.max(distance / allowed);
        assert!(distance <= allowed, "point {i}: {distance:e} > {allowed:e}");
    }
    println!("Bose symmetry through the provider: worst distance / estimates = {worst:.3}");
    let statistics = provider.statistics();
    assert_eq!(statistics.evaluated(), 600);
    assert_eq!(statistics.failed, 0);
}

#[test]
fn precision_target_is_met_against_multi_precision_references() {
    let parameters = Parameters::new(pp_hj::params::SmInputs::electroweak_reference()).unwrap();
    let mh2 = parameters.mh2();
    let points = hard_points(mh2);
    let terms = top_and_heft_terms();
    for (target, helicity) in [
        (1e-5, HelicitySelection::Summed),
        (1e-12, HelicitySelection::Summed),
        (
            1e-8,
            HelicitySelection::Configuration(HelicityConfiguration::new(1, 1, -1).unwrap()),
        ),
    ] {
        let provider = Arc::new(TopLoopProvider::new(&parameters));
        let engine = MatrixElement::new(parameters.clone())
            .with_provider(Contribution::TopLoop, provider.clone())
            .with_precision_target(target)
            .unwrap();
        let detailed = engine
            .evaluate_detailed(&terms, &points, AlphaS::Reference, helicity)
            .unwrap();
        let reference = reference_values(&parameters, &points, &terms, helicity);
        let statistics = provider.statistics();
        println!(
            "target {target:e}, {helicity:?}: {} rounds, {} points asked again, provider: {statistics:?}",
            detailed.rounds.len(),
            detailed.rerequested_points()
        );
        for i in 0..points.len() {
            if !detailed.target_met[i] {
                println!(
                    "  not met at point {i} (sqrt(s) = {:.6e}, t/s = {:.1e}): relative errors {:?}, top-loop estimate {:.2e}, tolerance {:.2e}, re-requests {}",
                    points.s[i].sqrt(),
                    points.t[i] / points.s[i],
                    detailed
                        .terms
                        .iter()
                        .map(|t| t.relative_errors()[i])
                        .collect::<Vec<_>>(),
                    detailed.contributions[&Contribution::TopLoop].relative_errors[i],
                    detailed.contributions[&Contribution::TopLoop].tolerances[i],
                    detailed.contributions[&Contribution::TopLoop].rerequests[i],
                );
            }
        }
        match helicity {
            HelicitySelection::Summed => assert!(detailed.all_met(), "{:?}", detailed.target_met),
            // The suppressed class of the top loop is formed from binary64 form factors:
            // at 13 TeV its rounding can exceed a tight target, and the point is flagged
            // (module documentation of matrix_element). Up to 1 TeV it is met.
            HelicitySelection::Configuration(_) => {
                for i in 0..points.len() {
                    if points.s[i] <= 1.0e6 * (1.0 + 1e-12) {
                        assert!(detailed.target_met[i], "point {i}");
                    }
                }
            }
        }
        for (term, evaluation) in detailed.terms.iter().enumerate() {
            for i in 0..points.len() {
                let error = (evaluation.values[i] - reference[term][i]).abs();
                // The estimate is a bound on the true error (with room for the binary64
                // rounding of the reference itself) and within the target.
                let rounding = 1e-14 * evaluation.scales[i];
                assert!(
                    error <= evaluation.errors[i] + rounding,
                    "target {target:e}, term {term}, point {i}: true error {error:e} above the estimate {:e}",
                    evaluation.errors[i]
                );
                if evaluation.target_met[i] {
                    assert!(error <= target * evaluation.scales[i] + rounding);
                }
            }
        }
        if target == 1e-12 {
            // The first tolerance (2.5e-13) already sends the provider beyond binary64.
            assert!(statistics.escalated() > 0, "{statistics:?}");
        }
    }
}

#[test]
fn private_threads_give_the_serial_results() {
    let parameters = Parameters::new(pp_hj::params::SmInputs::electroweak_reference()).unwrap();
    let mh2 = parameters.mh2();
    let n = 400;
    let s: Vec<f64> = (0..n).map(|i| mh2 * (1.2 + 0.37 * i as f64)).collect();
    let t: Vec<f64> = s
        .iter()
        .enumerate()
        .map(|(i, s)| -(s - mh2) * (0.01 + 0.98 * ((i * 37) % 101) as f64 / 101.0))
        .collect();
    let points = KinematicsBatch::from_s_t(s, t, mh2).unwrap();
    let terms = top_and_heft_terms();
    let serial = MatrixElement::new(parameters.clone())
        .with_precision_target(1e-11)
        .unwrap();
    let threaded = serial.clone().with_threads(4).unwrap();
    let a = serial
        .evaluate_detailed(
            &terms,
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    let b = threaded
        .evaluate_detailed(
            &terms,
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    for (x, y) in a.terms.iter().zip(&b.terms) {
        assert_eq!(x.values, y.values);
        assert_eq!(x.errors, y.errors);
    }
    assert_eq!(a.target_met, b.target_met);
    assert_eq!(a.rounds, b.rounds);
    // A caller-supplied pool works as well.
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .unwrap(),
    );
    let c = serial
        .clone()
        .with_thread_pool(pool)
        .evaluate(
            &terms,
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    for (x, y) in a.terms.iter().zip(&c) {
        assert_eq!(&x.values, y);
    }
}

/// Momenta of a point with the gluon at polar angle `theta` and azimuth `phi` in the
/// partonic centre-of-mass frame.
fn momenta(rs: f64, cos_theta: f64, phi: f64) -> PhaseSpacePoint<f64> {
    let e = rs / 2.0;
    let k = (rs * rs - MH * MH) / (2.0 * rs);
    let sin_theta = (1.0 - cos_theta * cos_theta).sqrt();
    let p1 = [e, 0.0, 0.0, e];
    let p2 = [e, 0.0, 0.0, -e];
    let pg = [
        k,
        k * sin_theta * phi.cos(),
        k * sin_theta * phi.sin(),
        k * cos_theta,
    ];
    let ph: [f64; 4] = std::array::from_fn(|i| p1[i] + p2[i] - pg[i]);
    PhaseSpacePoint::new(p1, p2, ph, pg)
}

#[test]
fn complex_helicity_amplitudes_reproduce_the_per_helicity_values() {
    let parameters = old_code::parameters();
    let engine = MatrixElement::new(parameters.clone());
    let mut batch = MomentumBatch::new();
    batch.push(&PhaseSpacePoint::new(
        [500.0, 0.0, 0.0, 500.0],
        [500.0, 0.0, 0.0, -500.0],
        [507.8238, 109.1886, 437.8703, -196.4304],
        [492.1762, -109.1886, -437.8703, 196.4304],
    ));
    for (rs, c, phi) in [
        (300.0, 0.3, 0.4),
        (3000.0, -0.99, 2.0),
        (360.0, 0.9999, -1.0),
    ] {
        batch.push(&momenta(rs, c, phi));
    }
    for contributions in [
        vec![Contribution::TopLoop],
        vec![Contribution::TopLoop, Contribution::Heft],
    ] {
        let amplitudes = engine
            .helicity_amplitudes(&contributions, &batch, AlphaS::Reference, 1e-6)
            .unwrap();
        let term = Term::squared(&contributions).unwrap();
        let points = batch.mandelstam(&parameters.mh2(), &1e-6).unwrap();
        let summed = engine
            .evaluate_momenta(
                std::slice::from_ref(&term),
                &batch,
                AlphaS::Reference,
                HelicitySelection::Summed,
                1e-6,
            )
            .unwrap();
        for (h, configuration) in HelicityConfiguration::ALL.iter().enumerate() {
            let values = engine
                .evaluate(
                    std::slice::from_ref(&term),
                    &points,
                    AlphaS::Reference,
                    HelicitySelection::Configuration(*configuration),
                )
                .unwrap();
            for i in 0..batch.len() {
                let modulus = 24.0 / 256.0 * amplitudes[i][h].norm_squared();
                assert!(
                    (modulus - values[0][i]).abs() <= 1e-12 * summed[0][i],
                    "{contributions:?}, {configuration}, point {i}: {modulus} vs {}",
                    values[0][i]
                );
            }
        }
    }
}

/// A point at `sqrt(s) = rs` with `t = -(s - mh2) fraction`, `u = -(s - mh2) (1 - fraction)`
/// and `s` off its closed value `mh2 - t - u` by the relative `defect`.
fn shifted_point(mh2: f64, rs: f64, fraction: f64, defect: f64) -> KinematicsBatch<f64> {
    let total = rs * rs - mh2;
    let (t, u) = (-total * fraction, -total * (1.0 - fraction));
    let s = (mh2 - t - u) * (1.0 + defect);
    KinematicsBatch::from_s_t_u(vec![s], vec![t], vec![u], mh2).unwrap()
}

#[test]
fn input_off_closure_is_evaluated_at_one_consistent_point() {
    // CORE2 verifier: with s + t + u - mh2 = 5e-7 s (inside the default closure tolerance
    // of 1e-6), the top loop used s = mh2 - t - u while HEFT and the helicity weights used
    // the given s. In the class l1 = l2 = -l4 this was amplified like (s/mh2)^2: at 13 TeV
    // |top|^2 was off by 1.95e-3 while estimated at 2.1e-7 and flagged as met.
    let parameters = Parameters::new(pp_hj::params::SmInputs::electroweak_reference()).unwrap();
    let mh2 = parameters.mh2();
    let terms = top_and_heft_terms();
    let suppressed = HelicityConfiguration::new(1, 1, -1).unwrap();
    let engine = MatrixElement::new(parameters.clone());
    for (rs, defect) in [(13000.0, 5e-7), (13000.0, -5e-7), (1000.0, 5e-7)] {
        let shifted = shifted_point(mh2, rs, 0.3, defect);
        let closed = shifted_point(mh2, rs, 0.3, 0.0);
        assert!((shifted.get(0).closure_defect() - defect).abs() < 1e-12);
        for helicity in [
            HelicitySelection::Configuration(suppressed),
            HelicitySelection::Summed,
        ] {
            let detailed = engine
                .evaluate_detailed(&terms, &shifted, AlphaS::Reference, helicity)
                .unwrap();
            let at_closed = engine
                .evaluate_detailed(&terms, &closed, AlphaS::Reference, helicity)
                .unwrap();
            // The reference at the closed point (mh2, t, u), in 512-bit arithmetic.
            let reference = reference_values(&parameters, &closed, &terms, helicity);
            for (k, term) in detailed.terms.iter().enumerate() {
                let error = (term.values[0] - reference[k][0]).abs();
                println!(
                    "sqrt(s) = {rs}, defect {defect:e}, {helicity:?}, term {k}: relative deviation {:.2e}, estimate {:.2e}, met {}",
                    error / term.scales[0],
                    term.relative_errors()[0],
                    term.target_met[0]
                );
                assert!(
                    error <= term.errors[0] + 1e-14 * term.scales[0],
                    "term {k}: true error {error:e} above the estimate {:e}",
                    term.errors[0]
                );
                if term.target_met[0] {
                    assert!(error <= 1e-5 * term.scales[0]);
                }
                // The given s only enters the checks: the evaluation is that of the
                // closed point. The closed point's u is also the rounding of
                // mh2 - s - t, i.e. a possible completion of (s, t), whose rounding the
                // estimate adds (kinematics::reconstruction_uncertainty); the shifted
                // point's u is not and is exact.
                assert_eq!(term.values[0], at_closed.terms[k].values[0]);
                assert!(term.errors[0] <= at_closed.terms[k].errors[0]);
            }
        }
    }
    // The same through momenta: the printed check_sa momenta have a closure defect of
    // 1e-8; the suppressed class of |top|^2 is evaluated at (mh2, t, u) of the momenta.
    let parameters = old_code::parameters();
    let engine = MatrixElement::new(parameters.clone());
    let mut momenta = MomentumBatch::new();
    momenta.push(&PhaseSpacePoint::new(
        [500.0, 0.0, 0.0, 500.0],
        [500.0, 0.0, 0.0, -500.0],
        [507.8238, 109.1886, 437.8703, -196.4304],
        [492.1762, -109.1886, -437.8703, 196.4304],
    ));
    let points = momenta.mandelstam(&parameters.mh2(), &1e-6).unwrap();
    assert!(points.get(0).closure_defect().abs() > 1e-9);
    let helicity = HelicitySelection::Configuration(suppressed);
    let detailed = engine
        .evaluate_momenta_detailed(&terms, &momenta, AlphaS::Reference, helicity, 1e-6)
        .unwrap();
    let reference = reference_values(&parameters, &points, &terms, helicity);
    for (k, term) in detailed.terms.iter().enumerate() {
        let error = (term.values[0] - reference[k][0]).abs();
        assert!(
            error <= term.errors[0] + 1e-14 * term.scales[0],
            "check_sa momenta, term {k}: true error {error:e} above the estimate {:e}",
            term.errors[0]
        );
    }
}

#[test]
fn tight_targets_do_not_run_mpfr_for_nothing() {
    // CORE2 verifier: at target 1e-15 the first tolerance (2.5e-16, below the top loop's
    // binary64 output floor of about 4e-16) sent both points to MPFR up to 1024 bits,
    // 125.8 ms for two points against 0.9 ms at 1e-14.
    let parameters = Parameters::new(pp_hj::params::SmInputs::electroweak_reference()).unwrap();
    let mh2 = parameters.mh2();
    let points =
        KinematicsBatch::from_s_t(vec![1.69e8, 1.0e6], vec![-1.69e8 * 1e-6, -3e5], mh2).unwrap();
    for target in [1e-14, 1e-15, 1e-16] {
        let provider = Arc::new(TopLoopProvider::new(&parameters));
        let engine = MatrixElement::new(parameters.clone())
            .with_provider(Contribution::TopLoop, provider.clone())
            .with_precision_target(target)
            .unwrap();
        let start = std::time::Instant::now();
        let detailed = engine
            .evaluate_detailed(
                &[Term::top_loop_squared()],
                &points,
                AlphaS::Reference,
                HelicitySelection::Summed,
            )
            .unwrap();
        let statistics = provider.statistics();
        println!(
            "target {target:e}: {:.2} ms, met {:?}, rounds {}, {statistics:?}, relative errors {:?}",
            start.elapsed().as_secs_f64() * 1e3,
            detailed.target_met,
            detailed.rounds.len(),
            detailed.terms[0].relative_errors()
        );
        assert_eq!(statistics.multi, 0, "target {target:e}: {statistics:?}");
        assert_eq!(statistics.failed, 0);
        // The first request is at the tolerance floor (1e-15) at the latest.
        assert!(
            detailed.contributions[&Contribution::TopLoop]
                .tolerances
                .iter()
                .all(|t| *t >= 1e-15)
        );
    }
}
