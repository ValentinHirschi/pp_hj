//! The Rust example of the QCD section of DOCUMENTATION.md, verbatim (`cargo run --release -p pp_hj
//! --example readme_qcd`; `tests/api_cli.rs` checks that the two agree).

use pp_hj::calculator::{Calculator, NamedTerm};
use pp_hj::matrix_element::{AlphaS, HelicitySelection};
use pp_hj::qcd::{QcdOptions, RenormalisationScale, Subprocess};

fn main() -> pp_hj::Result<()> {
    let calc = Calculator::builder()
        .qcd_options(QcdOptions { nf: 4, ..QcdOptions::default() })
        .mt("173")? // one mass changed, the rest default
        .build()?;
    // d(p1) g(p2) > H d(p4) at s = 1e6 GeV^2, t = (p1 - p4)^2 = -3e5 GeV^2
    let points = calc.invariants(vec![1.0e6], vec![-3.0e5])?;
    let values = calc.evaluate_subprocess(
        Subprocess::QgHq,
        &[NamedTerm::parse("top2")?, NamedTerm::parse("2Re(top HEFT*)")?],
        &points,
        AlphaS::Reference,
        RenormalisationScale::Reference,
        HelicitySelection::Summed,
    )?;
    println!("|top|^2 = {:e}, 2Re(top HEFT*) = {:e}", values[0][0], values[1][0]);
    Ok(())
}
