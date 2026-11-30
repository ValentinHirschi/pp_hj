//! The Rust quick start of DOCUMENTATION.md, verbatim (`cargo run --release -p pp_hj --example
//! readme_api`; `tests/api_cli.rs` checks that the two agree).

use pp_hj::calculator::{Calculator, NamedTerm};
use pp_hj::matrix_element::{AlphaS, HelicitySelection};

fn main() -> pp_hj::Result<()> {
    // The pp_hj defaults (MH = 125, MT = ymt = 125 sqrt(23/12), MW = 80.385); see
    // "Parameters and mass ratios" for other inputs.
    let calculator = Calculator::new()?;
    let terms: Vec<NamedTerm> = ["GGGHEFT^2==2", "|top|^2", "ew2", "2Re(EW HEFT*)"]
        .iter()
        .map(|t| NamedTerm::parse(t))
        .collect::<pp_hj::Result<_>>()?;
    let points = calculator.invariants(vec![1.0e6], vec![-2.95745822106593405e5])?;
    let evaluation = calculator.evaluate_detailed(
        &terms,
        &points,
        AlphaS::Reference,
        HelicitySelection::Summed,
    )?;
    for (q, name) in evaluation.names.iter().enumerate() {
        println!(
            "{name} = {:e} +- {:.1e}",
            evaluation.values[q][0], evaluation.errors[q][0]
        );
    }
    Ok(())
}
