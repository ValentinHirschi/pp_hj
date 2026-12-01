//! The three evaluation routes of the squared matrix element (helicity classes, Gram
//! matrix, explicit helicity amplitudes) compared over phase space in binary64.

use symbolica::domains::float::Complex;

use pp_hj::kinematics::PhaseSpacePoint;
use pp_hj::matrix_element::{
    HelicitySelection, product, product_from_amplitudes, product_from_gram, tensor_coefficients,
};
use pp_hj::params::Parameters;
use pp_hj::tensor::{HelicityConfiguration, helicity_amplitudes};
use pp_hj::{Contribution, heft};

const MH: f64 = 125.09;

struct Uniform(u64);

impl Uniform {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// A point at partonic energy `rs` with the gluon at `cos_theta`, boosted along the beam.
fn point(rs: f64, cos_theta: f64, phi: f64, boost: f64) -> PhaseSpacePoint<f64> {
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
}

#[test]
fn evaluation_routes_agree_over_phase_space() {
    // The points are at the electroweak reference masses (MH = 125.09).
    let parameters = Parameters::new(pp_hj::params::SmInputs::electroweak_reference()).unwrap();
    let heft_prefactor = parameters.prefactor(Contribution::Heft);
    let mut random = Uniform(0x1234_5678_9ABC_DEF0);
    let (mut gram_bulk, mut gram_all, mut explicit_sum, mut explicit_one) =
        (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let mut heft_gram = 0.0_f64;
    for _ in 0..50_000 {
        // Energies from just above threshold to 13 TeV, angles down to 1e-6 of the axis.
        let rs = MH * (1.0 + 10f64.powf(-3.0 + 5.0 * random.next()));
        let edge = 10f64.powf(-12.0 * random.next());
        let cos_theta = (1.0 - edge) * if random.next() < 0.5 { -1.0 } else { 1.0 };
        let p = point(
            rs,
            cos_theta,
            std::f64::consts::TAU * random.next(),
            -0.95 + 1.9 * random.next(),
        );
        let k = p.mandelstam(&(MH * MH)).unwrap();
        let a: [Complex<f64>; 4] = std::array::from_fn(|_| {
            Complex::new(2.0 * random.next() - 1.0, 2.0 * random.next() - 1.0)
        });
        let b: [Complex<f64>; 4] = std::array::from_fn(|_| {
            Complex::new(2.0 * random.next() - 1.0, 2.0 * random.next() - 1.0)
        });
        let aa = product(&a, &a, &k, HelicitySelection::Summed);
        let bb = product(&b, &b, &k, HelicitySelection::Summed);
        let ab = product(&a, &b, &k, HelicitySelection::Summed);
        assert!(aa > 0.0 && bb > 0.0 && ab * ab <= aa * bb * (1.0 + 1e-12));
        let scale = (aa * bb).sqrt();

        // Gram matrix: its entries carry 1/t and 1/u poles that cancel in the sum.
        let closeness = (-k.t).min(-k.u) / k.s;
        let gram = ((product_from_gram(&a, &b, &k) - ab) / scale).abs();
        gram_all = gram_all.max(gram);
        if closeness > 1e-3 {
            gram_bulk = gram_bulk.max(gram);
        }
        // Explicit helicity amplitudes.
        let amplitudes = helicity_amplitudes(&p, &k).unwrap();
        let explicit = product_from_amplitudes(&a, &b, &amplitudes, HelicitySelection::Summed);
        explicit_sum = explicit_sum.max(((explicit - ab) / scale).abs());
        for configuration in HelicityConfiguration::ALL {
            let selection = HelicitySelection::Configuration(configuration);
            let one = product(&a, &a, &k, selection);
            let other = product_from_amplitudes(&a, &a, &amplitudes, selection);
            assert!(one >= 0.0);
            explicit_one = explicit_one.max(((other - one) / one).abs());
        }
        // The physical HEFT amplitude through the Gram matrix.
        let c = tensor_coefficients(&heft_prefactor, &heft::form_factors(&k));
        let exact = heft::squared_closed_form(&k, &parameters.alpha_s(), &parameters.vev());
        assert!((product(&c, &c, &k, HelicitySelection::Summed) / exact - 1.0).abs() < 1e-13);
        heft_gram = heft_gram.max((product_from_gram(&c, &c, &k) / exact - 1.0).abs());
    }
    println!("Gram matrix against helicity classes, generic coefficients:");
    println!("  min(|t|, |u|)/s > 1e-3: {gram_bulk:.2e};  all points: {gram_all:.2e}");
    println!("Gram matrix against the closed form of |HEFT|^2, all points: {heft_gram:.2e}");
    println!(
        "explicit helicity amplitudes against helicity classes: sum {explicit_sum:.2e}, single configuration {explicit_one:.2e}"
    );
    assert!(gram_all < 1e-12);
    assert!(heft_gram < 1e-12);
    assert!(explicit_sum < 1e-12);
    assert!(explicit_one < 1e-10);
}
