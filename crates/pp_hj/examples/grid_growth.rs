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
//! cargo run --release -p pp_hj --example grid_growth -- DIR random 200 5 8 new
//! cargo run --release -p pp_hj --example grid_growth -- DIR random 200 5 8 new 8   # min_charts 8
//! cargo run --release -p pp_hj --example grid_growth -- DIR file:points.txt 0 1 8 - 4 inf
//! ```
//!
//! With `new`, every pass takes new points (the next ones of the same distribution), as a
//! run that continues (`new@K`: starting with the points of pass K); otherwise every pass
//! repeats the same points.
//!
//! `line`: `sqrt(s)` from 300 to 3000 GeV (geometric) at `z = 0.37`, the scan of
//! `example/steer.py` with `n` points; `random`: `sqrt(s)` log-uniform in 300..3000 GeV and
//! `z` uniform in 0.05..0.95 (a fixed seed); `file:PATH`: the points of PATH, one
//! `sqrt(s) z` per line (`n` is ignored).
//!
//! The rule is the default one ([`GrowthRule::default`]); the seventh argument changes its
//! least number of charts, the eighth its largest error excess (`inf`: none, only the
//! grid's standard of verified digits, the acceptance of the first rule, for comparison).

use std::collections::BTreeMap;

use pp_hj::calculator::{Calculator, NamedTerm};
use pp_hj::masters::engine::VectorOrigin;
use pp_hj::masters::grow::GrowthRule;
use pp_hj::matrix_element::{AlphaS, HelicitySelection};
use pp_hj::qcd::{QcdOptions, RenormalisationScale, Subprocess};

fn points(kind: &str, n: usize, pass: usize) -> (Vec<f64>, Vec<f64>) {
    let mh2 = 125.0f64 * 125.0;
    if let Some(path) = kind.strip_prefix("file:") {
        let text = std::fs::read_to_string(path).expect("the points file");
        let (mut s, mut t) = (Vec::new(), Vec::new());
        for line in text.lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')) {
            let mut fields = line.split_whitespace().map(|f| f.parse::<f64>().expect("sqrt(s) z"));
            let (root, z) = (fields.next().expect("sqrt(s)"), fields.next().expect("z"));
            s.push(root * root);
            t.push(-z * (root * root - mh2));
        }
        return (s, t);
    }
    let mut state = 0x2545_f491_4f6c_dd1du64 ^ (pass as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    let mut uniform = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let (mut s, mut t) = (Vec::new(), Vec::new());
    for i in 0..n {
        let (root, z) = match kind {
            "line" => (300.0 * 10f64.powf((i as f64 + pass as f64 / 7.0) / (n.max(2) - 1) as f64), 0.37),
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
    let new = arguments.get(6).is_some_and(|a| a.starts_with("new"));
    // `new@K`: the passes take the points of passes K, K+1, ... of `new`
    let first: usize = arguments.get(6).and_then(|a| a.strip_prefix("new@")).map_or(1, |k| k.parse().expect("K"));
    let mut rule = GrowthRule::default();
    if let Some(charts) = arguments.get(7) {
        rule.min_charts = charts.parse().expect("min charts");
    }
    if let Some(excess) = arguments.get(8) {
        rule.max_excess = if excess == "inf" { f64::INFINITY } else { excess.parse().expect("max excess") };
    }
    let terms = [NamedTerm::parse("2Re(qcd2l qcd1l*)")?];
    for pass in 1..=passes {
        let (s, t) = points(&kind, n, if new { pass + first - 2 } else { 0 });
        let n = s.len();
        let clock = std::time::Instant::now();
        let calculator = Calculator::builder()
            .qcd_options(QcdOptions { nf: 4, ..QcdOptions::default() })
            .threads(threads)
            .grown_dir(&layer)
            .grow_grid(true)
            .growth_rule(rule)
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
             (total {total}), {from_grown} from grown records; growth: offered {}, kept {}, short {}, near a locus {}, inaccurate {}, \
             other mass {}, written {} => {:.3} records per point; {:.0} s",
            charts.len(),
            total as f64 / charts.len().max(1) as f64,
            charts.get(charts.len() / 2).copied().unwrap_or(0),
            charts.last().copied().unwrap_or(0),
            growth.offered,
            growth.kept,
            growth.short,
            growth.near_locus,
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
