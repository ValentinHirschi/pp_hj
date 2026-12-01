//! Cost of the core building blocks per phase-space point, measured on one thread.
//!
//! The measured numbers are printed (`cargo test -- --nocapture`). The bounds (the
//! requirements of the work package with a wide margin for a busy host) are asserted only
//! when the environment variable `PP_HJ_ASSERT_TIMINGS` is set to `1`: wall-clock limits
//! in the default test set fail spuriously on oversubscribed machines.

use std::hint::black_box;
use std::time::{Duration, Instant};

use symbolica::domains::float::{Complex, DoubleFloat};

use pp_hj::kinematics::{KinematicsBatch, MomentumBatch, PhaseSpacePoint};
use pp_hj::matrix_element::{AlphaS, AmplitudeBatch, HelicitySelection, MatrixElement, Term};
use pp_hj::params::Parameters;
use pp_hj::tensor::{HelicityConfiguration, helicity_amplitudes};
use pp_hj::{Contribution, FormFactors};

mod old_code;

const MH: f64 = 125.09;

/// Deterministic points in frames boosted along the beam axis.
fn points(count: usize) -> Vec<PhaseSpacePoint<f64>> {
    let mut state = 0x9E3779B97F4A7C15_u64;
    let mut uniform = || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..count)
        .map(|_| {
            let rs = MH * (1.01 + 60.0 * uniform());
            let cos_theta = -0.999 + 1.998 * uniform();
            let phi = std::f64::consts::TAU * uniform();
            let boost = -0.9 + 1.8 * uniform();
            let (e, k) = (rs / 2.0, (rs * rs - MH * MH) / (2.0 * rs));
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
            let gamma = 1.0 / (1.0 - boost * boost).sqrt();
            let b = |p: [f64; 4]| {
                [
                    gamma * (p[0] + boost * p[3]),
                    p[1],
                    p[2],
                    gamma * (p[3] + boost * p[0]),
                ]
            };
            PhaseSpacePoint::new(b(p1), b(p2), b(ph), b(pg))
        })
        .collect()
}

/// Assert a timing bound if `PP_HJ_ASSERT_TIMINGS=1`; otherwise only report it.
fn timing_bound(what: &str, measured: Duration, bound: Duration) {
    let enforce = std::env::var("PP_HJ_ASSERT_TIMINGS").is_ok_and(|v| v == "1");
    println!(
        "{what}: {measured:?} against the bound {bound:?} ({})",
        if enforce {
            "asserted"
        } else {
            "not asserted; set PP_HJ_ASSERT_TIMINGS=1"
        }
    );
    if enforce {
        assert!(measured < bound, "{what}: {measured:?} exceeds {bound:?}");
    }
}

/// Best of five timings of `work`, per item.
fn per_item(items: usize, mut work: impl FnMut()) -> Duration {
    (0..5)
        .map(|_| {
            let start = Instant::now();
            work();
            start.elapsed()
        })
        .min()
        .unwrap()
        / items as u32
}

#[test]
fn per_point_cost_of_the_core() {
    let single = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    let mh2 = MH * MH;
    let sample = points(400_000);

    // Parameters: model expressions are built once per process, later constructions only
    // evaluate them.
    let start = Instant::now();
    // The sample is at the electroweak reference masses (its MH = 125.09).
    let parameters = Parameters::new(pp_hj::params::SmInputs::electroweak_reference()).unwrap();
    let first = start.elapsed();
    let start = Instant::now();
    black_box(old_code::parameters());
    println!(
        "Parameters: first construction {first:?}, later ones {:?}",
        start.elapsed()
    );
    let cheap = per_item(1_000_000, || {
        for i in 0..1_000_000 {
            black_box(
                parameters
                    .prefactor_with_alpha_s(Contribution::EwW, black_box(0.1 + 1e-8 * i as f64)),
            );
        }
    });
    println!("prefactor at a new strong coupling: {cheap:?}");

    // Invariants from momenta (validated).
    let mut momenta = MomentumBatch::new();
    for point in &sample {
        momenta.push(point);
    }
    let invariants = per_item(sample.len(), || {
        black_box(momenta.mandelstam(&mh2, &1e-9).unwrap());
    });
    println!("validated invariants from momenta: {invariants:?} per point");
    let batch = momenta.mandelstam(&mh2, &1e-9).unwrap();

    // All eight helicity configurations of the four structures in binary64.
    let helicities = per_item(sample.len(), || {
        for (index, point) in sample.iter().enumerate() {
            black_box(helicity_amplitudes(point, &batch.get(index)).unwrap());
        }
    });
    println!("8 helicity configurations x 4 structures, binary64: {helicities:?} per point");
    timing_bound("helicities", helicities, Duration::from_micros(10));

    // The same in double-double arithmetic.
    let few = &sample[..20_000];
    let dd: Vec<PhaseSpacePoint<DoubleFloat>> = few
        .iter()
        .map(|p| PhaseSpacePoint {
            momenta: p.momenta.map(|m| m.map(DoubleFloat::from)),
        })
        .collect();
    let mh2_dd = DoubleFloat::from(MH) * &DoubleFloat::from(MH);
    let helicities_dd = per_item(few.len(), || {
        for point in &dd {
            let k = point.mandelstam(&mh2_dd).unwrap();
            black_box(helicity_amplitudes(point, &k).unwrap());
        }
    });
    println!(
        "8 helicity configurations x 4 structures, double-double: {helicities_dd:?} per point"
    );

    // Assembly alone: three terms from stored form factors of three contributions.
    let form_factors: Vec<FormFactors<f64>> = (0..batch.len())
        .map(|i| FormFactors {
            values: std::array::from_fn(|j| {
                Complex::new(1e-14 * (1.0 + j as f64), -2e-14 + 1e-20 * i as f64)
            }),
        })
        .collect();
    let heft: Vec<FormFactors<f64>> = (0..batch.len())
        .map(|i| pp_hj::heft::form_factors(&batch.get(i)))
        .collect();
    let alpha_s: Vec<f64> = (0..batch.len()).map(|i| 0.1 + 1e-7 * i as f64).collect();
    let terms = [
        Term::ew_squared(),
        Term::ew_heft_interference(),
        Term::heft_squared(),
    ];
    let build = || {
        AmplitudeBatch::from_form_factors(
            &parameters,
            &batch,
            AlphaS::PerPoint(&alpha_s),
            &[
                (Contribution::EwW, &form_factors),
                (Contribution::EwZ, &form_factors),
                (Contribution::Heft, &heft),
            ],
        )
        .unwrap()
    };
    let conversion = single.install(|| per_item(batch.len(), || drop(black_box(build()))));
    let amplitudes = build();
    let assembly = single.install(|| {
        per_item(batch.len(), || {
            for term in &terms {
                black_box(
                    amplitudes
                        .evaluate(term, HelicitySelection::Summed)
                        .unwrap(),
                );
            }
        })
    });
    let one_helicity = single.install(|| {
        per_item(batch.len(), || {
            black_box(
                amplitudes
                    .evaluate(
                        &terms[1],
                        HelicitySelection::Configuration(HelicityConfiguration::ALL[6]),
                    )
                    .unwrap(),
            );
        })
    });
    println!(
        "form factors -> helicity coefficients (3 contributions, aS per point): {conversion:?} per point"
    );
    println!(
        "|EW|^2, 2 Re(EW HEFT*) and |HEFT|^2 from helicity coefficients: {assembly:?} per point"
    );
    println!("one helicity configuration of one term: {one_helicity:?} per point");
    timing_bound(
        "conversion and assembly",
        conversion + assembly,
        Duration::from_micros(2),
    );

    // End to end for HEFT: provider, prefactors, assembly with error estimates (precision
    // control); one thread and a private pool of 8 threads.
    let engine = MatrixElement::new(parameters.clone());
    let run = |engine: &MatrixElement, points: &KinematicsBatch<f64>| {
        black_box(
            engine
                .evaluate(
                    &terms[2..],
                    points,
                    AlphaS::PerPoint(&alpha_s),
                    HelicitySelection::Summed,
                )
                .unwrap(),
        );
    };
    let serial = per_item(batch.len(), || run(&engine, &batch));
    let threaded = engine.clone().with_threads(8).unwrap();
    let parallel = per_item(batch.len(), || run(&threaded, &batch));
    println!(
        "|HEFT|^2 end to end: {serial:?} per point on one thread, {parallel:?} per point (wall) on 8 threads"
    );
    timing_bound("|HEFT|^2 end to end", serial, Duration::from_micros(2));
}
