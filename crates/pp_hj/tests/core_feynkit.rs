//! The closed forms of `pp_hj::tensor` and the assembly of `pp_hj::matrix_element` against
//! FeynKIT: the effective `g g g H` vertices are generated as tree diagrams in FeynKIT's
//! Standard Model, their UFO Lorentz structures are contracted by idenso/spenso, and the
//! results are compared with the hard-coded formulas at exact rational points.

use std::collections::{BTreeMap, HashMap};
use std::sync::Arc;

use feynkit_generator::{GenerationOptions, Process};
use feynkit_graph::{ExternalState, symbols};
use feynkit_kinematics::Kinematics;
use feynkit_model::Model;
use idenso::tensor::{AlgebraContraction, AlgebraSettings, SymbolicTensor};
use spenso::structure::representation::{Minkowski, RepName};
use symbolica::domains::float::{Complex, Float, Real, RealLike};
use symbolica::domains::rational::Rational;
use symbolica::prelude::*;
use symbolica_amflow::RunContext;
use symbolica_amflow::gg_hg::amplitude::HiggsJetAmplitude;

use pp_hj::kinematics::Mandelstam;
use pp_hj::matrix_element::{HelicitySelection, product, tensor_coefficients};
use pp_hj::tensor::{LorentzProducts, contract_structures};
use pp_hj::{Contribution, FormFactors, heft};

mod old_code;

fn extended_model() -> Arc<Model> {
    pp_hj::data::install();
    Arc::new(HiggsJetAmplitude::with_form_factor_vertices(&Model::standard_model()).unwrap())
}

fn ufo(name: &str) -> Atom {
    Atom::var(symbol!(&format!("UFO::{name}")))
}

/// Deterministic small non-zero rationals.
struct Rationals(u64);

impl Rationals {
    fn next(&mut self) -> Rational {
        let mut draw = || {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((self.0 >> 33) % 37) as i64
        };
        let numerator = draw() - 18;
        let denominator = draw() % 9 + 1;
        Rational::from((if numerator == 0 { 19 } else { numerator }, denominator))
    }
}

/// The names of the form-factor parameters of the three effective vertices, in the order
/// HEFT 1..4, then `(RE, IM)` of W 1..4, then `(RE, IM)` of Z 1..4.
fn form_factor_names() -> Vec<String> {
    let mut names: Vec<String> = (1..=4).map(|i| format!("GGGH_HEFT_ForFac{i}")).collect();
    for tag in ["GGGHEWWW", "GGGHEWZZ"] {
        for i in 1..=4 {
            for part in ["RE", "IM"] {
                names.push(format!("{tag}_ForFac{i}_{part}"));
            }
        }
    }
    names
}

#[test]
fn ufo_structures_contract_to_the_closed_forms_through_feynkit() {
    let model = extended_model();
    let process = Process::new([21_i64, 21], [21_i64, 25]).with_filters(
        vec![],
        Some(vec![
            "GGGHEWZZ".into(),
            "GGGHEWWW".into(),
            "GGGHHEFT".into(),
        ]),
        vec![],
    );
    let amplitude = process
        .generate_amplitude(
            model.clone(),
            &GenerationOptions::default()
                .with_loop_count(0, 0)
                .unwrap()
                .threads(1),
            Default::default(),
        )
        .unwrap();
    // One diagram per effective vertex; legs 0 and 1 are the incoming gluons, leg 2 the
    // outgoing gluon and leg 3 the Higgs boson.
    assert_eq!(amplitude.diagrams().len(), 3);
    let states: Vec<_> = amplitude
        .legs()
        .iter()
        .map(|leg| (leg.index, leg.state))
        .collect();
    assert_eq!(
        states,
        [
            (0, ExternalState::Incoming),
            (1, ExternalState::Incoming),
            (2, ExternalState::Outgoing),
            (3, ExternalState::Outgoing)
        ]
    );

    // Contract the open Lorentz index of gluon leg k with a generic vector, for which the
    // momentum-like head P(k + 4) stands in, and reduce to dot products with idenso.
    let rep = Minkowski {}.new_rep(4);
    let vector = |index: usize| symbols::external_momentum().call(index);
    let mut expression = amplitude.expression().unwrap();
    for leg in amplitude.legs().iter().filter(|leg| leg.index < 3) {
        let indexed = rep.vector(vector(leg.index + 4).as_view(), [leg.index_atom()]);
        expression = expression
            .multiply(&SymbolicTensor::infer(indexed).unwrap())
            .unwrap();
    }
    let algebra = AlgebraSettings {
        contract: AlgebraContraction::Dots,
        ..AlgebraSettings::hep()
    };
    let contracted = expression
        .simplify_algebra(&algebra)
        .unwrap()
        .expanded(None, false)
        .unwrap()
        .simplify_algebra(&algebra)
        .unwrap();
    assert!(contracted.contraction_complete());
    let contracted = contracted.into_expression();

    let names = form_factor_names();
    let couplings = ["G", "CHEFT", "AllGGGHEWWWCoup", "AllGGGHEWZZCoup"];
    let mut random = Rationals(20261127);
    for _ in 0..4 {
        // Independent rational values for all scalar products of the physical momenta
        // P(0), P(1), P(2) and the three generic vectors P(4), P(5), P(6).
        let labels = [0_usize, 1, 2, 4, 5, 6];
        let mut dot: BTreeMap<(usize, usize), Rational> = BTreeMap::new();
        let mut kinematics = Kinematics::new();
        for (position, &a) in labels.iter().enumerate() {
            for &b in &labels[position..] {
                let value = random.next();
                kinematics = kinematics
                    .with_scalar_product(&vector(a), &vector(b), Atom::num(value.clone()))
                    .unwrap();
                dot.insert((a, b), value);
            }
        }
        // Strip the colour factor f^{abc}, common to all terms.
        let numeric = kinematics
            .apply(&contracted)
            .replace_map(|view, _, output| {
                if let AtomView::Fun(function) = view
                    && function.get_symbol() == idenso::color::CS.f
                {
                    **output = Atom::num(1);
                }
            });
        for symbol in numeric.get_all_symbols(true) {
            assert_eq!(
                symbol.get_namespace(),
                "UFO",
                "unexpected symbol {symbol} left after the contraction"
            );
        }

        // The closed form, with the vertex momenta P1 = P(0), P2 = P(1), P3 = -P(2).
        let d = |a: usize, b: usize| dot[&(a.min(b), a.max(b))].clone();
        let real = |value: Rational| Complex::new(value, Rational::zero());
        let products = LorentzProducts {
            e1p2: real(d(4, 1)),
            e1p3: real(-d(4, 2)),
            e2p1: real(d(5, 0)),
            e2p3: real(-d(5, 2)),
            e3p1: real(d(6, 0)),
            e3p2: real(d(6, 1)),
            e1e2: real(d(4, 5)),
            e1e3: real(d(4, 6)),
            e2e3: real(d(5, 6)),
        };
        let s = contract_structures(&d(0, 1), &(-d(0, 2)), &(-d(1, 2)), &products);
        assert!(s.iter().all(|value| value.im.is_zero()));

        // Probe every form-factor parameter on its own, then all of them together.
        let mut probes: Vec<Vec<Rational>> = (0..names.len())
            .map(|active| {
                (0..names.len())
                    .map(|i| {
                        if i == active {
                            random.next()
                        } else {
                            Rational::zero()
                        }
                    })
                    .collect()
            })
            .collect();
        probes.push((0..names.len()).map(|_| random.next()).collect());
        for probe in probes {
            let coupling_values: Vec<Rational> = couplings.iter().map(|_| random.next()).collect();
            let mut value = numeric.clone();
            for (name, number) in couplings
                .iter()
                .copied()
                .zip(&coupling_values)
                .chain(names.iter().map(String::as_str).zip(&probe))
            {
                value = value.replace(ufo(name)).with(Atom::num(number.clone()));
            }
            // Expected: sum_i C_i S_i with the model's couplings
            //   HEFT: C_i = -1/2 G CHEFT F_i,   W, Z: C_i = AllGGGHEW..Coup (RE_i + i IM_i).
            let [g, cheft, w, z] = <[Rational; 4]>::try_from(coupling_values).unwrap();
            let mut expected = Complex::new(Rational::zero(), Rational::zero());
            for i in 0..4 {
                let heft = -(g.clone() * &cheft * &probe[i]) / &Rational::from(2_i64);
                expected.re += heft * &s[i].re;
                for (boson, coupling) in [(0, &w), (1, &z)] {
                    let offset = 4 + 8 * boson + 2 * i;
                    expected.re += coupling.clone() * &probe[offset] * &s[i].re;
                    expected.im += coupling.clone() * &probe[offset + 1] * &s[i].re;
                }
            }
            let difference = (value - Atom::num(expected)).expand();
            assert!(
                difference.is_zero(),
                "FeynKIT contraction differs from the closed form by {difference}"
            );
        }
    }
}

#[test]
fn squared_matrix_elements_agree_with_feynkit_state_sums() {
    // RustFlow's kernel squares the same effective diagrams and lets FeynKIT sum over the
    // spins and colours and average over the initial state. HEPKit allows the covariant
    // polarisation sum (-g) on at most one coloured massless vector, so the two incoming
    // gluons use each other's momentum as axial reference and the outgoing one -g. Its
    // three expressions are |EW|^2, 2 Re(EW conj(HEFT)) and |HEFT|^2 as functions of the
    // invariants, the model inputs and the 16 real electroweak form-factor parameters.
    let model = extended_model();
    let kernel = HiggsJetAmplitude::new(model, &RunContext::default()).unwrap();
    let [library_ew, library_interference, library_heft] = kernel.expressions();
    let coordinates = kernel.coordinate_symbols().map(Atom::var);

    let bits = 260;
    let float = |value: &Rational| value.to_multi_prec_float(bits);
    let real = |value: Float| Complex::new(value, Float::with_val(bits, 0));
    let parameters = old_code::parameters();
    let inputs = parameters.inputs();
    let alpha_s = float(&inputs.alpha_s);
    let prefactor = |contribution| parameters.prefactor_at(contribution, &alpha_s).unwrap();
    let (a_heft, a_w, a_z) = (
        prefactor(Contribution::Heft),
        prefactor(Contribution::EwW),
        prefactor(Contribution::EwZ),
    );

    let names: Vec<String> = form_factor_names().split_off(4);
    let mut random = Rationals(31415926);
    let mut worst = 0.0_f64;
    for (s, t, mh2) in [
        ("1000000", "-295745.822106593405", "15647.5081"),
        ("40000", "-21000.5", "9000"),
    ] {
        let k = {
            let [s, t, mh2] = [s, t, mh2].map(|text| float(&pp_hj::params::decimal(text).unwrap()));
            let u = mh2.clone() - &s - &t;
            Mandelstam { s, t, u, mh2 }
        };
        let c_heft = tensor_coefficients(&a_heft, &heft::form_factors(&k));
        let mut values: HashMap<Atom, Complex<Float>> = HashMap::new();
        for (atom, value) in coordinates.iter().zip([&k.s, &k.t, &k.mh2]) {
            values.insert(atom.clone(), real(value.clone()));
        }
        for (name, value) in [
            ("aEWM1", &inputs.aewm1),
            ("Gf", &inputs.gf),
            ("MZ", &inputs.mz),
            ("aS", &inputs.alpha_s),
        ] {
            values.insert(ufo(name), real(float(value)));
        }

        let own_heft = product(&c_heft, &c_heft, &k, HelicitySelection::Summed);
        let heft_value = library_heft.evaluate_with_prec(&values, bits).unwrap();
        let deviation = ((heft_value.re.clone() - &own_heft) / &own_heft)
            .norm()
            .to_f64();
        worst = worst.max(deviation);
        assert!(
            deviation < 1e-60,
            "|HEFT|^2 differs from the FeynKIT state sum by {deviation}"
        );
        assert!(heft_value.im.norm().to_f64() < 1e-60 * own_heft.to_f64());

        // One form-factor parameter at a time, then generic combinations.
        let mut probes: Vec<Vec<Rational>> = (0..16)
            .map(|active| {
                (0..16)
                    .map(|i| {
                        if i == active {
                            random.next()
                        } else {
                            Rational::zero()
                        }
                    })
                    .collect()
            })
            .collect();
        for _ in 0..4 {
            probes.push((0..16).map(|_| random.next()).collect());
        }
        for probe in probes {
            for (name, value) in names.iter().zip(&probe) {
                values.insert(ufo(name), real(float(value)));
            }
            let form_factors = |offset: usize| FormFactors {
                values: std::array::from_fn(|i| {
                    Complex::new(
                        float(&probe[offset + 2 * i]),
                        float(&probe[offset + 2 * i + 1]),
                    )
                }),
            };
            let (c_w, c_z) = (
                tensor_coefficients(&a_w, &form_factors(0)),
                tensor_coefficients(&a_z, &form_factors(8)),
            );
            let c_ew: [Complex<Float>; 4] = std::array::from_fn(|i| {
                Complex::new(
                    c_w[i].re.clone() + &c_z[i].re,
                    c_w[i].im.clone() + &c_z[i].im,
                )
            });
            let own_ew = product(&c_ew, &c_ew, &k, HelicitySelection::Summed);
            let own_interference =
                product(&c_ew, &c_heft, &k, HelicitySelection::Summed) * &Float::with_val(bits, 2);
            let ew_value = library_ew.evaluate_with_prec(&values, bits).unwrap();
            let interference_value = library_interference
                .evaluate_with_prec(&values, bits)
                .unwrap();

            let deviation = ((ew_value.re - &own_ew) / &own_ew).norm().to_f64();
            worst = worst.max(deviation);
            assert!(
                deviation < 1e-60,
                "|EW|^2 differs from the FeynKIT state sum by {deviation}"
            );
            // The interference vanishes for some single-parameter probes: compare on the
            // natural scale sqrt(|EW|^2 |HEFT|^2).
            let scale = (own_ew * &own_heft).sqrt();
            let deviation = ((interference_value.re - &own_interference) / &scale)
                .norm()
                .to_f64();
            worst = worst.max(deviation);
            assert!(
                deviation < 1e-60,
                "2 Re(EW conj(HEFT)) differs from the FeynKIT state sum by {deviation}"
            );
        }
    }
    println!("largest relative deviation from the FeynKIT state sums: {worst:e}");
}
