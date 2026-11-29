//! Regression against the numbers of the old `higgsew` plugin: the check_sa point of
//! `g g > H g` and the `g g > H` values printed by the old interface.
//!
//! All references were produced with the old plugin's `param_card.dat`, i.e. with
//! `aEWM1 = 132.2319` (`old_code::card`).

use std::sync::Arc;

use symbolica::domains::float::Complex;

use pp_hj::ggh::{self, EpsOrder, EwBosons, EwLoops};
use pp_hj::kinematics::{
    DEFAULT_TOLERANCE, KinematicsBatch, Mandelstam, MomentumBatch, PhaseSpacePoint,
};
use pp_hj::matrix_element::{
    AlphaS, AmplitudeBatch, EW, FnProvider, HelicitySelection, MatrixElement, Term, product,
    product_from_gram, tensor_coefficients,
};
use pp_hj::params::Parameters;
use pp_hj::tensor::HelicityConfiguration;
use pp_hj::{Contribution, Error, FormFactors, heft};

mod old_code;

/// Invariants of the check_sa point as the old code passed them to its form-factor
/// scripts.
const S: f64 = 1.00000000000000000e+06;
const T: f64 = -2.95745822106593405e+05;
const MH: f64 = 125.09;

/// Old `expew.wls` output for the W boson at `mV = 80.38499404477372` (from the user's
/// description of the old run, reproduced on this host with the old Mathematica code).
const W_FORM_FACTORS: [(f64, f64); 4] = [
    (1.4975814776786e-14, -6.85770425950888e-14),
    (8.165537650467662e-15, -1.6960500322174485e-14),
    (-2.0295037707602994e-14, 1.1779994961757748e-14),
    (2.337502335716104e-14, -7.28554176367769e-14),
];

/// Old `expew.wls` output for the Z boson at `mV = 91.1876` (produced on this host with
/// the old Mathematica code).
const Z_FORM_FACTORS: [(f64, f64); 4] = [
    (1.107553335667165e-14, -5.4249905133056456e-14),
    (6.570171918902896e-15, -1.3455178068462075e-14),
    (-1.7432051915247007e-14, 9.218301370850055e-15),
    (1.8130594574258646e-14, -5.773206374516957e-14),
];

/// Old squared matrix elements at the check_sa point (helicity- and colour-summed,
/// averaged with 1/256).
const OLD_HEFT_SQUARED: f64 = 2.1754014903880943E-003;
const OLD_EW_SQUARED: f64 = 5.8687340870758073E-008;
const OLD_EW_HEFT_INTERFERENCE: f64 = 2.1698252286841051E-005;

fn form_factors(values: [(f64, f64); 4]) -> FormFactors<f64> {
    FormFactors {
        values: values.map(|(re, im)| Complex::new(re, im)),
    }
}

fn check_sa() -> Mandelstam<f64> {
    Mandelstam {
        s: S,
        t: T,
        u: MH * MH - S - T,
        mh2: MH * MH,
    }
}

fn relative(value: f64, reference: f64) -> f64 {
    (value / reference - 1.0).abs()
}

/// An evaluator whose electroweak providers return the old form factors at every point.
fn engine_with_old_form_factors() -> MatrixElement {
    let provider = Arc::new(FnProvider(
        |contribution: Contribution,
         points: &KinematicsBatch<f64>|
         -> pp_hj::Result<Vec<FormFactors<f64>>> {
            let values = match contribution {
                Contribution::EwW => W_FORM_FACTORS,
                Contribution::EwZ => Z_FORM_FACTORS,
                other => {
                    return Err(Error::Unsupported(format!(
                        "no reference form factors for {other:?}"
                    )));
                }
            };
            Ok(vec![form_factors(values); points.len()])
        },
    ));
    MatrixElement::new(old_code::parameters())
        .with_provider(Contribution::EwW, provider.clone())
        .with_provider(Contribution::EwZ, provider)
}

#[test]
fn check_sa_heft_squared() {
    let parameters = old_code::parameters();
    let engine = MatrixElement::new(parameters.clone());
    let k = check_sa();
    let value = engine
        .evaluate_point(
            &Term::heft_squared(),
            &k,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    println!(
        "|HEFT|^2 = {value:.16e}, old {OLD_HEFT_SQUARED:.16e}, deviation {:e}",
        relative(value, OLD_HEFT_SQUARED)
    );
    assert!(relative(value, OLD_HEFT_SQUARED) < 1e-14);

    // The same through the three evaluation routes and the closed formula.
    let c = tensor_coefficients(
        &parameters.prefactor(Contribution::Heft),
        &heft::form_factors(&k),
    );
    assert!(
        relative(
            product(&c, &c, &k, HelicitySelection::Summed),
            OLD_HEFT_SQUARED
        ) < 1e-14
    );
    assert!(relative(product_from_gram(&c, &c, &k), OLD_HEFT_SQUARED) < 1e-14);
    let closed = heft::squared_closed_form(&k, &parameters.alpha_s(), &parameters.vev());
    assert!(relative(closed, OLD_HEFT_SQUARED) < 1e-14);
    // The old literal formula for F4 gives the same number here.
    let literal = tensor_coefficients(
        &parameters.prefactor(Contribution::Heft),
        &heft::form_factors_from_s_t(&k.invariants()),
    );
    assert!(relative(product_from_gram(&literal, &literal, &k), OLD_HEFT_SQUARED) < 1e-14);
}

#[test]
fn check_sa_electroweak_squared_and_interference() {
    let engine = engine_with_old_form_factors();
    let k = check_sa();
    let mut points = KinematicsBatch::new(k.mh2);
    points.push(&k).unwrap();
    let terms = [
        Term::ew_squared(),
        Term::ew_heft_interference(),
        Term::heft_squared(),
    ];
    let values = engine
        .evaluate(
            &terms,
            &points,
            AlphaS::Reference,
            HelicitySelection::Summed,
        )
        .unwrap();
    let (ew, interference, heft) = (values[0][0], values[1][0], values[2][0]);
    println!(
        "|EW|^2          = {ew:.16e}, old {OLD_EW_SQUARED:.16e}, deviation {:e}",
        relative(ew, OLD_EW_SQUARED)
    );
    println!(
        "2 Re(EW HEFT*)  = {interference:.16e}, old {OLD_EW_HEFT_INTERFERENCE:.16e}, deviation {:e}",
        relative(interference, OLD_EW_HEFT_INTERFERENCE)
    );
    assert!(relative(ew, OLD_EW_SQUARED) < 1e-13);
    assert!(relative(interference, OLD_EW_HEFT_INTERFERENCE) < 1e-13);
    assert!(relative(heft, OLD_HEFT_SQUARED) < 1e-14);

    // Building the amplitudes from form factors directly is the same computation.
    let parameters = engine.parameters();
    let (w, z) = (
        [form_factors(W_FORM_FACTORS)],
        [form_factors(Z_FORM_FACTORS)],
    );
    let h = [heft::form_factors(&k)];
    let batch = AmplitudeBatch::from_form_factors(
        parameters,
        &points,
        AlphaS::Constant(0.118),
        &[
            (Contribution::EwW, &w),
            (Contribution::EwZ, &z),
            (Contribution::Heft, &h),
        ],
    )
    .unwrap();
    assert_eq!(
        batch
            .evaluate(&Term::ew_squared(), HelicitySelection::Summed)
            .unwrap()[0],
        ew
    );
    assert_eq!(
        batch
            .evaluate(&Term::ew_heft_interference(), HelicitySelection::Summed)
            .unwrap()[0],
        interference
    );
}

#[test]
fn check_sa_w_only_and_z_only() {
    // The old code printed only the W+Z totals. The single-boson numbers below come from
    // an independent recomputation (numpy, Gram matrix, binary64) from the same 16
    // form-factor numbers; they tie the decomposition, not the old code.
    const W_SQUARED: f64 = 2.4205099393038633e-08;
    const W_HEFT: f64 = 1.3928299283588819e-05;
    const Z_SQUARED: f64 = 7.513705330459984e-09;
    const Z_HEFT: f64 = 7.769953003252213e-06;

    let engine = engine_with_old_form_factors();
    let k = check_sa();
    let evaluate = |term: &Term| {
        engine
            .evaluate_point(term, &k, AlphaS::Reference, HelicitySelection::Summed)
            .unwrap()
    };
    let (w, z, h) = (Contribution::EwW, Contribution::EwZ, Contribution::Heft);
    let w_squared = evaluate(&Term::pair(w, w));
    let z_squared = evaluate(&Term::pair(z, z));
    let w_heft = evaluate(&Term::pair(w, h));
    let z_heft = evaluate(&Term::pair(z, h));
    let w_z = evaluate(&Term::pair(w, z));
    println!("W only: |W|^2 = {w_squared:.16e}, 2 Re(W HEFT*) = {w_heft:.16e}");
    println!("Z only: |Z|^2 = {z_squared:.16e}, 2 Re(Z HEFT*) = {z_heft:.16e}");
    println!("2 Re(W Z*) = {w_z:.16e}");
    assert!(relative(w_squared, W_SQUARED) < 1e-13);
    assert!(relative(z_squared, Z_SQUARED) < 1e-13);
    assert!(relative(w_heft, W_HEFT) < 1e-13);
    assert!(relative(z_heft, Z_HEFT) < 1e-13);
    // The single-boson pieces add up to the old totals.
    assert!(relative(w_squared + z_squared + w_z, OLD_EW_SQUARED) < 1e-13);
    assert!(relative(w_heft + z_heft, OLD_EW_HEFT_INTERFERENCE) < 1e-13);
    assert!(relative(evaluate(&Term::squared(&EW).unwrap()), OLD_EW_SQUARED) < 1e-13);
    // The order of the two sides of an interference does not matter.
    assert_eq!(evaluate(&Term::pair(h, w)), w_heft);
}

#[test]
fn check_sa_helicity_configurations_add_up_to_the_sum() {
    let engine = engine_with_old_form_factors();
    let k = check_sa();
    for (term, reference) in [
        (Term::heft_squared(), OLD_HEFT_SQUARED),
        (Term::ew_squared(), OLD_EW_SQUARED),
        (Term::ew_heft_interference(), OLD_EW_HEFT_INTERFERENCE),
    ] {
        let mut total = 0.0;
        for configuration in HelicityConfiguration::ALL {
            let value = engine
                .evaluate_point(
                    &term,
                    &k,
                    AlphaS::Reference,
                    HelicitySelection::Configuration(configuration),
                )
                .unwrap();
            let conjugate = engine
                .evaluate_point(
                    &term,
                    &k,
                    AlphaS::Reference,
                    HelicitySelection::Configuration(configuration.parity_conjugate()),
                )
                .unwrap();
            assert_eq!(value, conjugate, "parity: {configuration}");
            total += value;
        }
        assert!(
            relative(total, reference) < 1e-13,
            "{term:?}: {total} vs {reference}"
        );
    }
    // HEFT per class: (mH^8, s^4, t^4, u^4) / (s t u) in the order of the classes.
    let parameters = engine.parameters();
    let common = parameters.alpha_s().powi(3)
        / (48.0 * std::f64::consts::PI * parameters.vev().powi(2) * k.s * k.t * k.u);
    for (helicities, power) in [
        ((1, 1, 1), k.s.powi(4)),
        ((1, 1, -1), k.mh2.powi(4)),
        ((1, -1, 1), k.u.powi(4)),
        ((-1, 1, 1), k.t.powi(4)),
    ] {
        let configuration =
            HelicityConfiguration::new(helicities.0, helicities.1, helicities.2).unwrap();
        let value = engine
            .evaluate_point(
                &Term::heft_squared(),
                &k,
                AlphaS::Reference,
                HelicitySelection::Configuration(configuration),
            )
            .unwrap();
        // The ++- class is 2.4e-4 of its individual terms at this point (mH^4 / s^2), so
        // it carries a correspondingly larger rounding error.
        assert!(
            relative(value, common * power) < 1e-10,
            "{configuration}: {value} vs {}",
            common * power
        );
        assert!((value - common * power).abs() < 1e-15 * OLD_HEFT_SQUARED);
    }
}

#[test]
fn check_sa_complex_helicity_amplitudes_from_momenta() {
    // The printed momenta of the check_sa point (seven digits), so the invariants agree
    // with the exact ones to 1e-7 only; this test compares routes at the same momenta.
    let point = PhaseSpacePoint::new(
        [500.0, 0.0, 0.0, 500.0],
        [500.0, 0.0, 0.0, -500.0],
        [507.8238, 109.1886, 437.8703, -196.4304],
        [492.1762, -109.1886, -437.8703, 196.4304],
    );
    let mut momenta = MomentumBatch::new();
    momenta.push(&point);
    let engine = engine_with_old_form_factors();
    let average = 24.0 / 256.0;
    for (set, term) in [
        (vec![Contribution::Heft], Term::heft_squared()),
        (EW.to_vec(), Term::ew_squared()),
    ] {
        let amplitudes = engine
            .helicity_amplitudes(&set, &momenta, AlphaS::Reference, DEFAULT_TOLERANCE)
            .unwrap();
        let summed = engine
            .evaluate_momenta(
                std::slice::from_ref(&term),
                &momenta,
                AlphaS::Reference,
                HelicitySelection::Summed,
                DEFAULT_TOLERANCE,
            )
            .unwrap()[0][0];
        let mut total = 0.0;
        for configuration in HelicityConfiguration::ALL {
            let a = amplitudes[0][configuration.index()];
            let one = engine
                .evaluate_momenta(
                    std::slice::from_ref(&term),
                    &momenta,
                    AlphaS::Reference,
                    HelicitySelection::Configuration(configuration),
                    DEFAULT_TOLERANCE,
                )
                .unwrap()[0][0];
            let from_amplitude = average * a.norm_squared();
            assert!(
                relative(from_amplitude, one) < 1e-10,
                "{configuration}: {from_amplitude} vs {one}"
            );
            assert!((from_amplitude - one).abs() < 1e-14 * summed);
            // Parity: A(-h) = -conj(A(h)) holds for real coefficients (HEFT); in general
            // only the moduli agree.
            let b = amplitudes[0][configuration.parity_conjugate().index()];
            assert!(relative(b.norm_squared(), a.norm_squared()) < 1e-10);
            if set == [Contribution::Heft] {
                assert!((b.re + a.re).abs() <= 1e-12 * a.norm_squared().sqrt());
                assert!((b.im - a.im).abs() <= 1e-12 * a.norm_squared().sqrt());
            }
            total += from_amplitude;
        }
        assert!(relative(total, summed) < 1e-12);
    }
    // At the printed momenta |HEFT|^2 agrees with the old number to the printed digits.
    let heft = engine
        .evaluate_momenta(
            &[Term::heft_squared()],
            &momenta,
            AlphaS::Reference,
            HelicitySelection::Summed,
            DEFAULT_TOLERANCE,
        )
        .unwrap()[0][0];
    assert!(relative(heft, OLD_HEFT_SQUARED) < 1e-6);
    // The interference of two sets from complex amplitudes: 2 Re(A_EW conj(A_HEFT)).
    let ew = engine
        .helicity_amplitudes(&EW, &momenta, AlphaS::Reference, DEFAULT_TOLERANCE)
        .unwrap();
    let h = engine
        .helicity_amplitudes(
            &[Contribution::Heft],
            &momenta,
            AlphaS::Reference,
            DEFAULT_TOLERANCE,
        )
        .unwrap();
    let interference: f64 = (0..8)
        .map(|i| 2.0 * average * (ew[0][i].re * h[0][i].re + ew[0][i].im * h[0][i].im))
        .sum();
    let direct = engine
        .evaluate_momenta(
            &[Term::ew_heft_interference()],
            &momenta,
            AlphaS::Reference,
            HelicitySelection::Summed,
            DEFAULT_TOLERANCE,
        )
        .unwrap()[0][0];
    assert!(relative(interference, direct) < 1e-12);
}

#[test]
fn gg_to_h_values_of_the_old_interface() {
    let parameters = old_code::parameters();
    let mu_r = parameters.mh();
    let checks = [
        (
            "HEFT tree (GGHEFT^2==2 QCD^2==4)",
            ggh::heft_born(&parameters),
            9.8921556514387915E-003,
        ),
        (
            "HEFT virtual (GGHEFT^2==2 QCD^2==6)",
            ggh::heft_virtual(&parameters, mu_r, EpsOrder::Finite).unwrap(),
            7.5442032032723176E-003,
        ),
        (
            "EW x HEFT, LO (QCD^2==4)",
            ggh::ew_heft_born(&parameters, mu_r, EwBosons::Both, EwLoops::Both).unwrap(),
            5.1508192663885107E-004,
        ),
        // The old interface log printed the two splits with the labels LO and NLO
        // exchanged; the assignment below is the one that adds up to the totals.
        (
            "EW x HEFT, LO, Z only",
            ggh::ew_heft_born(&parameters, mu_r, EwBosons::Z, EwLoops::Both).unwrap(),
            1.6048383476430626E-004,
        ),
        (
            "EW x HEFT, LO, W only",
            ggh::ew_heft_born(&parameters, mu_r, EwBosons::W, EwLoops::Both).unwrap(),
            3.5459809187454478E-004,
        ),
        (
            "EW x HEFT, NLO virtual (QCD^2==6)",
            ggh::ew_heft_virtual(
                &parameters,
                mu_r,
                EwBosons::Both,
                EwLoops::Both,
                EpsOrder::Finite,
            )
            .unwrap(),
            3.6824078313995917E-004,
        ),
        (
            "EW x HEFT, NLO virtual, Z only",
            ggh::ew_heft_virtual(
                &parameters,
                mu_r,
                EwBosons::Z,
                EwLoops::Both,
                EpsOrder::Finite,
            )
            .unwrap(),
            1.1017011639877968E-004,
        ),
        (
            "EW x HEFT, NLO virtual, W only",
            ggh::ew_heft_virtual(
                &parameters,
                mu_r,
                EwBosons::W,
                EwLoops::Both,
                EpsOrder::Finite,
            )
            .unwrap(),
            2.5807066674117947E-004,
        ),
    ];
    for (label, value, reference) in checks {
        println!(
            "{label}: {value:.16e}, old {reference:.16e}, deviation {:e}",
            relative(value, reference)
        );
        assert!(
            relative(value, reference) < 1e-14,
            "{label}: {value} vs {reference}"
        );
    }
    // With the default aEWM1 (not truncated) at the old code's masses the electroweak
    // values move by a few 1e-7, the HEFT ones not at all (the vev depends on Gf only).
    let defaults = Parameters::new(pp_hj::params::SmInputs::electroweak_reference()).unwrap();
    let lo = ggh::ew_heft_born(&defaults, defaults.mh(), EwBosons::Both, EwLoops::Both).unwrap();
    assert!(
        relative(lo, 5.1508192663885107E-004) > 1e-7
            && relative(lo, 5.1508192663885107E-004) < 1e-6
    );
    assert!(relative(ggh::heft_born(&defaults), 9.8921556514387915E-003) < 1e-14);
    // The default MH = 125 is outside the mass point of the old electroweak constants.
    let grid = Parameters::default();
    assert!(matches!(
        ggh::ew_heft_born(&grid, grid.mh(), EwBosons::Both, EwLoops::Both),
        Err(pp_hj::Error::Unsupported(m)) if m.contains("125.09")
    ));
}
