//! How the grid grows in a scan: the two-loop QCD pieces of `g g > H g` at `n` points, with
//! `grow_grid` on and the grown layer in DIR, repeated `passes` times (each pass a new
//! calculator, which reads what the earlier passes grew). Per pass: the two-loop
//! transports, their Taylor charts, how many started from a grown record, the records kept
//! and the records per point.
//!
//! ```sh
//! export PP_HJ_CACHE_DIR=/path/to/grid          # the official grid (pp_hj grids fetch)
//! cargo run --release -p pp_hj --example grid_growth -- DIR line 200 2 8
//! cargo run --release -p pp_hj --example grid_growth -- DIR random 200 2 8
//! ```
//!
//! `line`: `sqrt(s)` from 300 to 3000 GeV (geometric) at `z = 0.37`, the scan of
//! `example/steer.py` with `n` points; `random`: `sqrt(s)` log-uniform in 300..3000 GeV and
//! `z` uniform in 0.05..0.95 (a fixed seed).

use std::collections::BTreeMap;

use pp_hj::calculator::{Calculator, NamedTerm};
use pp_hj::masters::engine::VectorOrigin;
use pp_hj::matrix_element::{AlphaS, HelicitySelection};
use pp_hj::qcd::{QcdOptions, RenormalisationScale, Subprocess};

fn points(kind: &str, n: usize) -> (Vec<f64>, Vec<f64>) {
    let mh2 = 125.0f64 * 125.0;
    let mut state = 0x2545_f491_4f6c_dd1du64;
    let mut uniform = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let (mut s, mut t) = (Vec::new(), Vec::new());
    for i in 0..n {
        let (root, z) = match kind {
            "line" => (300.0 * 10f64.powf(i as f64 / (n.max(2) - 1) as f64), 0.37),
            _ => (300.0 * 10f64.powf(uniform()), 0.05 + 0.9 * uniform()),
        };
        s.push(root * root);
        t.push(-z * (root * root - mh2));
    }
    (s, t)
}

fn main() -> pp_hj::Result<()> {
    let arguments: Vec<String> = std::env::args().collect();
    let layer = arguments.get(1).expect("the grown layer DIR").clone();
    let kind = arguments.get(2).map_or("line", String::as_str).to_owned();
    let n: usize = arguments.get(3).map_or(200, |a| a.parse().expect("n"));
    let passes: usize = arguments.get(4).map_or(2, |a| a.parse().expect("passes"));
    let threads: usize = arguments.get(5).map_or(8, |a| a.parse().expect("threads"));
    let (s, t) = points(&kind, n);
    let terms = [NamedTerm::parse("2Re(qcd2l qcd1l*)")?];
    for pass in 1..=passes {
        let clock = std::time::Instant::now();
        let calculator = Calculator::builder()
            .qcd_options(QcdOptions { nf: 4, ..QcdOptions::default() })
            .threads(threads)
            .grown_dir(&layer)
            .grow_grid(true)
            .build()?;
        let batch = calculator.invariants(s.clone(), t.clone())?;
        let evaluation = calculator.evaluate_subprocess_detailed(
            Subprocess::GgHg,
            &terms,
            &batch,
            AlphaS::Reference,
            RenormalisationScale::Reference,
            HelicitySelection::Summed,
        )?;
        let saved = calculator.save_grid()?;
        let grid = calculator.qcd_grid().expect("the grid provider");
        // every two-loop transport once (the reports repeat a vector for every piece)
        let mut transports: BTreeMap<(String, String, u64, u64), (usize, bool)> = BTreeMap::new();
        for report in grid.reports() {
            for vector in &report.vectors {
                if let VectorOrigin::Transported { charts, bank, .. } = &vector.origin
                    && vector.system == "qcd-2l"
                {
                    transports.insert(
                        (vector.system.into(), vector.mass.into(), report.point[0].to_bits(), report.point[1].to_bits()),
                        (charts.charts, bank.contains("/grown/") || bank.contains(&layer)),
                    );
                }
            }
        }
        let mut charts: Vec<usize> = transports.values().map(|(c, _)| *c).collect();
        charts.sort_unstable();
        let from_grown = transports.values().filter(|(_, g)| *g).count();
        let failed = evaluation.failures.iter().filter(|f| f.is_some()).count();
        let growth = saved.growth.clone().unwrap_or_default();
        let total: usize = charts.iter().sum();
        println!(
            "{kind} pass {pass}: {n} points ({failed} failed), {} two-loop transports, charts mean {:.2} median {} max {} \
             (total {total}), {from_grown} from grown records; growth: offered {}, kept {}, short {}, inaccurate {}, \
             other mass {}, written {} => {:.3} records per point; {:.0} s",
            charts.len(),
            total as f64 / charts.len().max(1) as f64,
            charts.get(charts.len() / 2).copied().unwrap_or(0),
            charts.last().copied().unwrap_or(0),
            growth.offered,
            growth.kept,
            growth.short,
            growth.inaccurate,
            growth.other_mass,
            growth.written,
            growth.written as f64 / n as f64,
            clock.elapsed().as_secs_f64()
        );
        for file in &saved.qcd {
            println!("  {}: {} records in the file ({} new)", file.path.display(), file.records, file.added);
        }
        let histogram: BTreeMap<usize, usize> = charts.iter().fold(BTreeMap::new(), |mut h, c| {
            *h.entry(*c).or_insert(0) += 1;
            h
        });
        println!("  charts per transport: {histogram:?}");
    }
    Ok(())
}
