//! The 29,175-row `|HEFT|^2` table of the old plugin
//! (`Results/cross_sections/MadFKS/sampling_points/processed_fm_grid_30k_HEFT.dat`,
//! SHA-256 69baca704139880ce3724fce06e068aaa89070ff1111b2d411f944a8e411bcfb, stored
//! gzip-compressed next to this file).
//!
//! Each row holds the 16 momentum components of `g g > H g` (MadGraph order), the strong
//! coupling constant `G`, the renormalisation scale and the old matrix element. The
//! points are the phase-space points of an NLO run and reach deep into the soft and
//! collinear regions (gluon transverse momenta down to 2e-6 GeV).

use std::io::Read;

use symbolica::domains::float::{DoubleFloat, RealLike};

use pp_hj::kinematics::{Mandelstam, MomentumBatch, PhaseSpacePoint};
use pp_hj::matrix_element::{
    AlphaS, HelicitySelection, MatrixElement, Term, product_from_gram, tensor_coefficients,
};
use pp_hj::{Contribution, heft};

mod old_code;

struct Table {
    momenta: MomentumBatch<f64>,
    alpha_s: Vec<f64>,
    old: Vec<f64>,
}

fn load() -> Table {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/core_data/processed_fm_grid_30k_HEFT.dat.gz"
    );
    let mut text = String::new();
    flate2::read::GzDecoder::new(
        std::fs::File::open(path).expect("the reference table is part of the repository"),
    )
    .read_to_string(&mut text)
    .expect("the reference table is valid gzip");
    let mut lines = text.lines();
    let count: usize = lines.next().unwrap().trim().parse().unwrap();
    let mut rows = Vec::with_capacity(16 * count);
    let (mut alpha_s, mut old) = (Vec::with_capacity(count), Vec::with_capacity(count));
    for line in lines.filter(|line| !line.trim().is_empty()) {
        let numbers: Vec<f64> = line
            .split_whitespace()
            .map(|token| token.parse().unwrap())
            .collect();
        assert_eq!(
            numbers.len(),
            19,
            "a row has 16 momentum components, G, MU_R and the matrix element"
        );
        rows.extend_from_slice(&numbers[..16]);
        // G = sqrt(4 pi aS); the scale MU_R = 125.09 does not enter a tree amplitude.
        alpha_s.push(numbers[16] * numbers[16] / (4.0 * std::f64::consts::PI));
        assert_eq!(numbers[17], 125.09);
        old.push(numbers[18]);
    }
    assert_eq!(old.len(), count);
    assert_eq!(count, 29175);
    Table {
        momenta: MomentumBatch::from_rows(&rows).unwrap(),
        alpha_s,
        old,
    }
}

fn fraction_below(deviations: &[f64], bound: f64) -> f64 {
    deviations.iter().filter(|d| **d < bound).count() as f64 / deviations.len() as f64
}

fn maximum(values: impl Iterator<Item = f64>) -> f64 {
    values.fold(0.0, f64::max)
}

#[test]
fn heft_table_of_the_old_plugin() {
    let table = load();
    let parameters = old_code::parameters();
    let mh2 = parameters.mh2();
    let engine = MatrixElement::new(parameters.clone());

    // Production path: validated momenta, stable invariants, batch assembly.
    let tolerance = 1e-9;
    let points = table.momenta.mandelstam(&mh2, &tolerance).unwrap();
    let start = std::time::Instant::now();
    let values = engine
        .evaluate(
            &[Term::heft_squared()],
            &points,
            AlphaS::PerPoint(&table.alpha_s),
            HelicitySelection::Summed,
        )
        .unwrap()
        .remove(0);
    println!(
        "batch evaluation of {} points: {:?}",
        values.len(),
        start.elapsed()
    );
    let deviations: Vec<f64> = values
        .iter()
        .zip(&table.old)
        .map(|(new, old)| (new / old - 1.0).abs())
        .collect();

    // How close each point is to a collinear or soft limit.
    let closeness: Vec<f64> = (0..points.len())
        .map(|i| (-points.t[i]).min(-points.u[i]) / points.s[i])
        .collect();
    println!(
        "deviation |new/old - 1| of |HEFT|^2 over {} rows:",
        deviations.len()
    );
    println!("  maximum {:.3e}", maximum(deviations.iter().copied()));
    for bound in [1e-14, 1e-13, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8] {
        println!(
            "  below {bound:.0e}: {:.4} %",
            100.0 * fraction_below(&deviations, bound)
        );
    }
    println!("  by min(|t|, |u|)/s:");
    let mut edges = vec![0.0, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1.0];
    edges.dedup();
    for window in edges.windows(2) {
        let selected: Vec<f64> = (0..deviations.len())
            .filter(|&i| closeness[i] >= window[0] && closeness[i] < window[1])
            .map(|i| deviations[i])
            .collect();
        if selected.is_empty() {
            continue;
        }
        let mut sorted = selected.clone();
        sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
        println!(
            "    [{:.0e}, {:.0e}): {:5} rows, median {:.2e}, maximum {:.2e}",
            window[0],
            window[1],
            selected.len(),
            sorted[sorted.len() / 2],
            sorted[sorted.len() - 1]
        );
    }
    // Soft points: gluon energy below 1 GeV in the frame of the table.
    let soft: Vec<f64> = (0..deviations.len())
        .filter(|&i| table.momenta.column(3, 0)[i] < 1.0)
        .map(|i| deviations[i])
        .collect();
    println!(
        "  soft (E_g < 1 GeV): {} rows, maximum {:.2e}",
        soft.len(),
        maximum(soft.iter().copied())
    );

    assert!(maximum(deviations.iter().copied()) < 5e-8);
    assert!(fraction_below(&deviations, 1e-9) > 0.9995);
    assert!(fraction_below(&deviations, 1e-12) > 0.99);
    let well_conditioned = |bound: f64| {
        maximum(
            (0..deviations.len())
                .filter(|&i| closeness[i] >= bound)
                .map(|i| deviations[i]),
        )
    };
    assert!(well_conditioned(1e-2) < 5e-12, "{}", well_conditioned(1e-2));
    assert!(well_conditioned(1e-4) < 1e-10, "{}", well_conditioned(1e-4));
    assert!(well_conditioned(1e-6) < 1e-9, "{}", well_conditioned(1e-6));

    // The rows that deviate most are the old code's: our binary64 result agrees with the
    // same computation in double-double arithmetic on the same momenta.
    let mut order: Vec<usize> = (0..deviations.len()).collect();
    order.sort_by(|&a, &b| deviations[b].partial_cmp(&deviations[a]).unwrap());
    let high = parameters.values_at(&DoubleFloat::from(0.0)).unwrap();
    let mut worst_own = 0.0_f64;
    for &index in order.iter().take(200) {
        let point = table.momenta.get(index);
        let dd = PhaseSpacePoint {
            momenta: point.momenta.map(|p| p.map(DoubleFloat::from)),
        };
        let k = dd.mandelstam(&(high.mh.clone() * &high.mh)).unwrap();
        let reference =
            heft::squared_closed_form(&k, &DoubleFloat::from(table.alpha_s[index]), &high.vev)
                .to_f64();
        worst_own = worst_own.max((values[index] / reference - 1.0).abs());
    }
    println!(
        "  binary64 against double-double on the 200 most deviating rows: maximum {worst_own:.2e}"
    );
    assert!(worst_own < 1e-13);

    // The old code's own route (invariants from all four components, u = mh2 - s - t, the
    // literal F4, Gram matrix) deviates by its rounding in the same places.
    let old_route: Vec<f64> = (0..points.len())
        .map(|index| {
            // the literal u = mh2 - s - t of the old code (from_invariants compensates it)
            let invariants = old_code::invariants(&table.momenta.get(index), mh2);
            let k = Mandelstam {
                s: invariants.s,
                t: invariants.t,
                u: invariants.mh2 - invariants.s - invariants.t,
                mh2: invariants.mh2,
            };
            let prefactor =
                parameters.prefactor_with_alpha_s(Contribution::Heft, table.alpha_s[index]);
            let c = tensor_coefficients(&prefactor, &heft::form_factors_from_s_t(&k.invariants()));
            (product_from_gram(&c, &c, &k) / table.old[index] - 1.0).abs()
        })
        .collect();
    println!(
        "  literal old formulas in binary64: maximum {:.3e}, below 1e-9: {:.4} %",
        maximum(old_route.iter().copied()),
        100.0 * fraction_below(&old_route, 1e-9)
    );
    assert!(fraction_below(&old_route, 1e-9) > 0.999);
}
