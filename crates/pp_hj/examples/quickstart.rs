//! Quick start: the check_sa matrix elements of the old plugin (with the `aEWM1` of its
//! parameter card), a batch from momenta with a per-point strong coupling, error
//! estimates, one helicity configuration and the complex helicity amplitudes.
//!
//! ```text
//! cargo run --release -p pp_hj --example quickstart
//! ```

use pp_hj::calculator::madgraph::check_point;
use pp_hj::calculator::{Calculator, NamedTerm};
use pp_hj::matrix_element::{AlphaS, HelicitySelection};
use pp_hj::params::{SmInputs, decimal};
use pp_hj::tensor::HelicityConfiguration;
use pp_hj::{Contribution, Result};

fn main() -> Result<()> {
    // The old plugin's parameter card: the masses of the old electroweak code (MH = 125.09,
    // MT = ymt = 173) and aEWM1 truncated to 132.2319 (MW = 80.38499404477372);
    // Calculator::new() uses the pp_hj defaults (MH = 125, MT = ymt = 125 sqrt(23/12),
    // MW = 80.385 exactly). The electroweak amplitudes are evaluated at these masses.
    let old_card = SmInputs {
        aewm1: decimal("132.2319")?,
        ..SmInputs::electroweak_reference()
    };
    let calculator = Calculator::builder()
        .inputs(old_card)
        .precision_target(1e-10)
        .build()?;

    // The four entries of the old interface, by old coupling orders or by name.
    let quantities: Vec<NamedTerm> = [
        "GGGHEFT^2==2",
        "GGGHQCD^2==2",
        "GGGHEW^2==2",
        "2Re(EW HEFT*)",
    ]
    .iter()
    .map(|text| NamedTerm::parse(text))
    .collect::<Result<_>>()?;

    // Invariants of MadGraph's check point (s, t in GeV^2).
    let points = calculator.invariants(vec![1.0e6], vec![-2.95745822106593405e5])?;
    let evaluation = calculator.evaluate_detailed(
        &quantities,
        &points,
        AlphaS::Reference,
        HelicitySelection::Summed,
    )?;
    for (q, name) in evaluation.names.iter().enumerate() {
        println!(
            "{name:<16} = {:.16e}  (estimated relative error {:.1e}, target met: {})",
            evaluation.values[q][0], evaluation.relative_errors[q][0], evaluation.term_met[q][0]
        );
    }

    // Momenta in MadGraph order g g > H g, 16 numbers per point, with alpha_s per point.
    let rows = check_point(calculator.parameters().mh()).momenta.concat();
    let two_points = calculator.momenta(&[rows.clone(), rows].concat())?;
    let alpha_s = [0.118, 0.130];
    let heft_top = [NamedTerm::parse("|HEFT+top|^2")?];
    let values = calculator.evaluate(
        &heft_top,
        &two_points,
        AlphaS::PerPoint(&alpha_s),
        HelicitySelection::Summed,
    )?;
    println!("|HEFT+top|^2 at alpha_s = 0.118, 0.130: {:?}", values[0]);

    // One helicity configuration (normalised so that the eight add up to the sum) and the
    // complex amplitudes A(l1, l2, l4) with HELAS phases.
    let plus_plus_plus = HelicityConfiguration::new(1, 1, 1)?;
    let one = calculator.evaluate(
        &heft_top,
        &two_points,
        AlphaS::PerPoint(&alpha_s),
        HelicitySelection::Configuration(plus_plus_plus),
    )?;
    let amplitudes = calculator.helicity_amplitudes(
        &[Contribution::Heft, Contribution::TopLoop],
        &two_points,
        AlphaS::PerPoint(&alpha_s),
    )?;
    let a = amplitudes[0][plus_plus_plus.index()];
    println!(
        "+++: value {:.10e}, (24/256)|A|^2 = {:.10e}, A = {:.6e} {:+.6e} i",
        one[0][0],
        24.0 / 256.0 * (a.re * a.re + a.im * a.im),
        a.re,
        a.im
    );
    Ok(())
}
