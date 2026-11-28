//! Measurement driver for the production electroweak engine ([`pp_hj::ew::engine`]).
//!
//! ```text
//! cargo run --release -p pp_hj --example ew_engine_bench -- [key=value ...]
//! ```
//!
//! Keys (defaults in brackets):
//!
//! * `mode` \[`table`\]: `table` evaluates rows of the old Monte Carlo table for W and Z
//!   and prints wall time, process CPU, the per-point CPU distribution, the per-stage
//!   breakdown, the share of escalated points and the cost of each rung, and the peak
//!   memory; `cost` transports targets from several sources each and prints the
//!   kernel's cost against the source-selection metric (one line per transport, for a
//!   fit); `compare` evaluates every point at the exact mass ratio, snapped (KeepTU) and
//!   at the simplest rational within `10^-simple` \[24\] of the exact ratio, alternating
//!   point by point on one thread, and prints the CPU of each.
//! * `bank` \[`legacy`\] (directory `banks` \[SCRATCHPAD/work/cache\]) or `shipped`.
//! * `rows` \[`random:500:3`\]: `random:N:SEED`, `first:N`, `list:I,J,..`.
//! * `threads` \[16\] (comma-separated list: one measurement per entry), `tolerance`
//!   \[1e-6\], `convention` \[`exact`\], `tu` or `st` (see `SnapConvention`), `card`
//!   \[`legacy`\] or `default` (the W mass of the legacy card, `80.38499404477372`, or of
//!   the default one, `80.385`), `memo` \[1024\] (boundary memo capacity), `evaluators`
//!   \[6\] (largest number of projection evaluators of each arithmetic).
//! * `json`: file that receives one JSON document per measurement.

use std::io::Write;
use std::sync::Arc;
use std::time::Instant;

use pp_hj::cache::{PointBank, default_bank_dir};
use pp_hj::ew::engine::{EngineOptions, EwEngine, EwEstimate, KernelSettings, Rung};
use pp_hj::ew::timing::{StageTime, peak_resident_bytes, process_cpu_time};
use pp_hj::ew::transport::EwPoint;
use pp_hj::kinematics::MomentumBatch;
use pp_hj::matrix_element::{AlphaS, AmplitudeBatch, HelicitySelection, Term};
use pp_hj::params::Parameters;
use pp_hj::{Contribution, FormFactors};
use symbolica::domains::rational::Rational;

const TABLE: &str = "/shared/vhirschi/t3code/pp_hj/SCRATCHPAD/old_impl/higgsew_zip/\
aschweitzer-higgsew-b117233073e7/Results/cross_sections/MadFKS/sampling_points/\
processed_v3_fm_grid_30k.dat";

/// Current resident memory in MB (`VmRSS`), Linux only.
fn current_rss_mb() -> f64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|text| {
            text.lines()
                .find(|line| line.starts_with("VmRSS:"))
                .and_then(|line| line.split_whitespace().nth(1)?.parse::<f64>().ok())
        })
        .map_or(f64::NAN, |kb| kb / 1024.0)
}

fn quantile(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() {
        return f64::NAN;
    }
    sorted[((sorted.len() - 1) as f64 * q).round() as usize]
}

fn select(spec: &str, count: usize) -> Vec<usize> {
    let parts: Vec<&str> = spec.split(':').collect();
    match parts.as_slice() {
        ["first", n] => (0..n.parse::<usize>().unwrap().min(count)).collect(),
        ["list", list] => list.split(',').map(|i| i.parse().unwrap()).collect(),
        ["random", n, seed] => {
            let n: usize = n.parse().unwrap();
            let mut state: u64 = seed.parse().unwrap();
            let mut chosen = std::collections::BTreeSet::new();
            while chosen.len() < n.min(count) {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                chosen.insert((state >> 33) as usize % count);
            }
            chosen.into_iter().collect()
        }
        _ => panic!("rows={spec}"),
    }
}

struct Rows {
    momenta: Vec<[f64; 16]>,
    alpha_s: Vec<f64>,
}

fn load_rows(selection: &[usize]) -> Rows {
    let text = std::fs::read_to_string(TABLE).unwrap();
    let lines: Vec<&str> = text
        .lines()
        .skip(1)
        .filter(|l| !l.trim().is_empty())
        .collect();
    let mut rows = Rows {
        momenta: Vec::new(),
        alpha_s: Vec::new(),
    };
    for &row in selection {
        let numbers: Vec<f64> = lines[row]
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect();
        rows.momenta.push(numbers[..16].try_into().unwrap());
        rows.alpha_s
            .push(numbers[16] * numbers[16] / (4.0 * std::f64::consts::PI));
    }
    rows
}

fn bank(kind: &str, directory: &str) -> Arc<PointBank> {
    let bank = PointBank::new();
    match kind {
        "legacy" => {
            for file in ["legacy_planar.pphj", "legacy_nonplanar.pphj"] {
                bank.load(format!("{directory}/{file}")).unwrap();
            }
        }
        "shipped" => {
            bank.load_dir(default_bank_dir()).unwrap();
        }
        other => panic!("bank={other}"),
    }
    Arc::new(bank)
}

fn main() {
    let arguments: std::collections::BTreeMap<String, String> = std::env::args()
        .skip(1)
        .map(|a| {
            let (k, v) = a.split_once('=').expect("key=value");
            (k.to_owned(), v.to_owned())
        })
        .collect();
    let text = |key: &str, default: &str| arguments.get(key).cloned().unwrap_or(default.into());
    let mode = text("mode", "table");
    let bank_kind = text("bank", "legacy");
    let directory = text(
        "banks",
        "/shared/vhirschi/t3code/pp_hj/SCRATCHPAD/work/cache",
    );
    let tolerance: f64 = text("tolerance", "1e-6").parse().unwrap();
    let parameters = match text("card", "legacy").as_str() {
        "legacy" => Parameters::legacy_param_card(),
        "default" => Parameters::default(),
        other => panic!("card={other}"),
    };
    let mut json = arguments
        .get("json")
        .map(|p| std::fs::File::create(p).unwrap());
    let selection = select(&text("rows", "random:500:3"), 29175);
    let rows = load_rows(&selection);
    let flat: Vec<f64> = rows.momenta.iter().flatten().copied().collect();
    let kinematics = MomentumBatch::from_rows(&flat)
        .unwrap()
        .mandelstam(&parameters.mh2(), &1e-9)
        .unwrap();
    let convention = text("convention", "exact");
    let mut points = Vec::new();
    for i in 0..kinematics.len() {
        let k = kinematics.get(i);
        for mv in [parameters.mw(), parameters.mz()] {
            points.push(match convention.as_str() {
                "st" => {
                    let r = |x: f64| Rational::try_from(x).unwrap();
                    EwPoint::from_rationals(r(k.s), r(k.t), r(k.mh2), r(mv * mv), 1e-6).unwrap()
                }
                "tu" => EwPoint::from_invariants(k.s, k.t, k.u, k.mh2, mv * mv, 1e-6).unwrap(),
                "exact" => EwPoint::from_invariants(k.s, k.t, k.u, k.mh2, mv * mv, 0.0).unwrap(),
                other => panic!("convention={other}"),
            });
        }
    }
    println!(
        "card W mass {}, convention {convention}, start-up resident memory {:.0} MB",
        parameters.mw(),
        current_rss_mb()
    );
    match mode.as_str() {
        "table" => {
            for threads in text("threads", "16").split(',') {
                let threads: usize = threads.parse().unwrap();
                let started = Instant::now();
                let cpu0 = process_cpu_time().unwrap_or_default();
                if let Some(limit) = arguments.get("evaluators") {
                    pp_hj::ew::projection::Projection::shared()
                        .unwrap()
                        .set_evaluator_limit(limit.parse().unwrap());
                }
                let engine = EwEngine::new(
                    bank(&bank_kind, &directory),
                    EngineOptions {
                        threads,
                        tolerance,
                        memo_capacity: text("memo", "1024").parse().unwrap(),
                        ..EngineOptions::default()
                    },
                )
                .unwrap();
                let load_wall = started.elapsed().as_secs_f64();
                let load_cpu = (process_cpu_time().unwrap_or_default() - cpu0).as_secs_f64();
                let rss_before = current_rss_mb();
                println!(
                    "  engine built: {load_wall:.2} s wall, projection {:?} in {:.3} s, resident {rss_before:.0} MB",
                    engine.projection().origin(),
                    engine.projection().build_time().as_secs_f64()
                );
                for pass in 1..text("repeat", "1").parse::<usize>().unwrap() {
                    let again = engine
                        .evaluate(&points, &vec![tolerance; points.len()])
                        .unwrap();
                    drop(again);
                    println!("  pass {pass}: resident memory {:.0} MB", current_rss_mb());
                }
                let wall = Instant::now();
                let cpu1 = process_cpu_time().unwrap_or_default();
                let results = engine
                    .evaluate(&points, &vec![tolerance; points.len()])
                    .unwrap();
                let wall = wall.elapsed().as_secs_f64();
                let cpu = (process_cpu_time().unwrap_or_default() - cpu1).as_secs_f64();
                let rss_after = current_rss_mb();
                // Assembly of 2 Re(EW HEFT^*) from the form factors.
                let ok: Vec<&EwEstimate> = results.iter().filter_map(|r| r.as_ref().ok()).collect();
                let failures = results.len() - ok.len();
                let mut assembly = f64::NAN;
                if failures == 0 {
                    let w: Vec<FormFactors<f64>> = ok
                        .iter()
                        .step_by(2)
                        .map(|e| e.form_factors.clone())
                        .collect();
                    let z: Vec<FormFactors<f64>> = ok
                        .iter()
                        .skip(1)
                        .step_by(2)
                        .map(|e| e.form_factors.clone())
                        .collect();
                    let heft: Vec<FormFactors<f64>> = (0..kinematics.len())
                        .map(|i| pp_hj::heft::form_factors(&kinematics.get(i)))
                        .collect();
                    let watch = Instant::now();
                    let batch = AmplitudeBatch::from_form_factors(
                        &parameters,
                        &kinematics,
                        AlphaS::PerPoint(&rows.alpha_s),
                        &[
                            (Contribution::EwW, &w),
                            (Contribution::EwZ, &z),
                            (Contribution::Heft, &heft),
                        ],
                    )
                    .unwrap();
                    let values = batch
                        .evaluate(&Term::ew_heft_interference(), HelicitySelection::Summed)
                        .unwrap();
                    assembly = watch.elapsed().as_secs_f64() / values.len() as f64;
                }
                // Per point (W+Z) CPU and stages.
                let mut per_point = Vec::new();
                let mut discarded = 0.0f64;
                let mut displaced = 0usize;
                let mut stages = [StageTime::default(); 4];
                let mut escalated = 0usize;
                let mut rung_cpu = std::collections::BTreeMap::<Rung, (usize, f64)>::new();
                let mut errors = Vec::new();
                for pair in ok.chunks(2) {
                    let mut sum = 0.0;
                    for e in pair {
                        sum += e.cpu_seconds();
                        discarded += e.discarded.cpu_seconds()
                            + e.transports
                                .iter()
                                .map(|t| t.discarded.cpu_seconds())
                                .sum::<f64>();
                        if e.displacement.evaluated {
                            displaced += 1;
                        }
                        if !e.escalations.is_empty() {
                            escalated += 1;
                        }
                        errors.push(e.relative_error());
                        for t in &e.transports {
                            stages[0] = stages[0].plus(t.selection);
                            stages[1] = stages[1].plus(t.conversion);
                            stages[2] = stages[2].plus(t.transport);
                            let entry = rung_cpu.entry(t.rung).or_insert((0, 0.0));
                            entry.0 += 1;
                            entry.1 += t.transport.cpu_seconds();
                        }
                        stages[3] = stages[3].plus(e.projection_time);
                    }
                    per_point.push(sum);
                }
                per_point.sort_by(f64::total_cmp);
                errors.sort_by(f64::total_cmp);
                let n = per_point.len() as f64;
                let mean = per_point.iter().sum::<f64>() / n;
                println!(
                    "bank {bank_kind}, tolerance {tolerance:.0e}, threads {threads} (effective {}): {} points (W+Z), {failures} failed",
                    engine.threads(),
                    per_point.len()
                );
                println!(
                    "  load {load_wall:.2} s wall / {load_cpu:.2} s CPU {:?}",
                    engine.load_times()
                );
                println!(
                    "  batch {wall:.2} s wall, {cpu:.1} s process CPU: {:.4} wall-s and {:.4} core-s per point",
                    wall / n,
                    cpu / n
                );
                println!(
                    "  engine CPU per point: median {:.4}, mean {mean:.4}, 90% {:.4}, 99% {:.4}, max {:.4}",
                    quantile(&per_point, 0.5),
                    quantile(&per_point, 0.9),
                    quantile(&per_point, 0.99),
                    quantile(&per_point, 1.0)
                );
                println!(
                    "  stages per point (CPU s): selection {:.5}, conversion {:.5}, transport {:.5}, projection {:.5}, assembly {:.2e}",
                    stages[0].cpu_seconds() / n,
                    stages[1].cpu_seconds() / n,
                    stages[2].cpu_seconds() / n,
                    stages[3].cpu_seconds() / n,
                    assembly
                );
                println!(
                    "  escalated estimates {escalated} of {} ({:.2}%); per rung (transports, transport CPU s): {rung_cpu:?}",
                    ok.len(),
                    100.0 * escalated as f64 / ok.len() as f64
                );
                println!(
                    "  discarded work {:.5} CPU-s per point; displacement evaluated for {displaced} estimates; projection evaluators (double-double, binary64) {:?} of at most {}",
                    discarded / n,
                    engine.projection().evaluators_created(),
                    engine.projection().evaluator_limit()
                );
                println!(
                    "  estimated relative error: median {:.2e}, 99% {:.2e}, max {:.2e}; memo {:?}; peak memory {:.0} MB",
                    quantile(&errors, 0.5),
                    quantile(&errors, 0.99),
                    quantile(&errors, 1.0),
                    engine.memo_stats(),
                    peak_resident_bytes().unwrap_or(0) as f64 / 1e6
                );
                drop(ok);
                drop(results);
                println!(
                    "  resident memory: {rss_before:.0} MB before the batch, {rss_after:.0} MB after it, {:.0} MB after dropping the results; peak above the built engine {:.0} MB ({:.0} MB per thread)",
                    current_rss_mb(),
                    peak_resident_bytes().unwrap_or(0) as f64 / 1048576.0 - rss_before,
                    (peak_resident_bytes().unwrap_or(0) as f64 / 1048576.0 - rss_before)
                        / engine.threads() as f64
                );
                if let Some(file) = &mut json {
                    writeln!(
                        file,
                        "{}",
                        serde_json::json!({
                            "bank": bank_kind, "tolerance": tolerance, "threads": threads,
                            "effective_threads": engine.threads(), "points": per_point.len(),
                            "failures": failures, "wall": wall, "cpu": cpu, "load_wall": load_wall,
                            "median": quantile(&per_point, 0.5), "mean": mean,
                            "p90": quantile(&per_point, 0.9), "p99": quantile(&per_point, 0.99),
                            "max": quantile(&per_point, 1.0),
                            "selection": stages[0].cpu_seconds() / n, "conversion": stages[1].cpu_seconds() / n,
                            "transport": stages[2].cpu_seconds() / n, "projection": stages[3].cpu_seconds() / n,
                            "assembly": assembly, "escalated": escalated,
                            "convention": convention, "card_mw": parameters.mw(),
                            "discarded": discarded / n, "displaced": displaced,
                            "rss_engine_mb": rss_before, "rss_after_mb": rss_after,
                            "peak_mb": peak_resident_bytes().unwrap_or(0) as f64 / 1e6,
                        })
                    )
                    .unwrap();
                }
            }
        }
        "compare" => {
            // The exact mass ratio against KeepTU snapping on the same points, alternating
            // point by point on one thread so that the host's load affects both alike.
            let engine = EwEngine::new(
                bank(&bank_kind, &directory),
                EngineOptions {
                    threads: 1,
                    tolerance,
                    ..EngineOptions::default()
                },
            )
            .unwrap();
            let mut totals = [(0.0f64, 0usize, 0usize, 0.0f64); 3];
            let digits: u32 = text("simple", "24").parse().unwrap();
            for i in 0..kinematics.len() {
                let k = kinematics.get(i);
                for mv in [parameters.mw(), parameters.mz()] {
                    for slot in 0..3 {
                        let point = match slot {
                            0 => EwPoint::from_invariants(k.s, k.t, k.u, k.mh2, mv * mv, 0.0),
                            1 => EwPoint::from_invariants(k.s, k.t, k.u, k.mh2, mv * mv, 1e-6),
                            _ => {
                                // The exact ratio replaced by the simplest rational within
                                // 10^-digits relative.
                                let r = |x: f64| Rational::try_from(x).unwrap();
                                let mv2 = r(mv * mv);
                                let b = &r(k.mh2) / &mv2;
                                let mut width = b.clone();
                                for _ in 0..digits {
                                    width = &width / &Rational::from(10);
                                }
                                let simple = b.round(&width);
                                let t_over = &r(k.t) / &mv2;
                                let u_over = &r(k.u) / &mv2;
                                let s_over = &(&simple - &t_over) - &u_over;
                                EwPoint::from_rationals(
                                    &s_over * &mv2,
                                    &t_over * &mv2,
                                    &simple * &mv2,
                                    mv2,
                                    0.0,
                                )
                            }
                        }
                        .unwrap();
                        let watch = pp_hj::ew::timing::thread_cpu_time().unwrap_or_default();
                        let estimate = engine
                            .evaluate(std::slice::from_ref(&point), &[tolerance])
                            .unwrap()
                            .pop()
                            .unwrap()
                            .unwrap();
                        let spent =
                            pp_hj::ew::timing::thread_cpu_time().unwrap_or_default() - watch;
                        totals[slot].0 += spent.as_secs_f64();
                        totals[slot].1 +=
                            estimate.transports.iter().map(|t| t.steps).sum::<usize>();
                        totals[slot].2 += estimate
                            .transports
                            .iter()
                            .map(|t| t.rejected_steps)
                            .sum::<usize>();
                        totals[slot].3 += estimate.projection_time.cpu_seconds();
                    }
                }
            }
            let n = kinematics.len() as f64;
            for (name, (cpu, steps, rejected, projection)) in
                ["exact", "KeepTU", "simplest b"].iter().zip(totals)
            {
                println!(
                    "{name}: {:.4} CPU-s per W+Z point (projection {:.4}), {:.2} accepted and {:.2} rejected charts per point",
                    cpu / n,
                    projection / n,
                    steps as f64 / n,
                    rejected as f64 / n
                );
            }
            println!(
                "exact / KeepTU CPU: {:.3}; simplest b (10^-{digits}) / KeepTU: {:.3}",
                totals[0].0 / totals[1].0,
                totals[2].0 / totals[1].0
            );
        }
        "cost" => {
            // For each target, transport from its best few sources and print the metric
            // against the measured cost.
            let engine = EwEngine::new(
                bank(&bank_kind, &directory),
                EngineOptions {
                    threads: 1,
                    candidates: text("candidates", "6").parse().unwrap(),
                    ..EngineOptions::default()
                },
            )
            .unwrap();
            let kernel = KernelSettings {
                digits: 12,
                guard_digits: 6,
                series_order: 48,
                max_steps: 400,
            };
            println!("family\tcrossing\tcost\tsucceeded\tsteps\torder\tbits\tseconds");
            for point in points.iter().take(text("targets", "40").parse().unwrap()) {
                for sample in engine.cost_study(point, kernel).unwrap() {
                    println!(
                        "{:?}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{:.5}",
                        sample.family,
                        sample.crossing,
                        sample.cost,
                        u8::from(sample.succeeded),
                        sample.steps,
                        sample.series_order,
                        sample.working_bits,
                        sample.seconds
                    );
                }
            }
        }
        other => panic!("mode={other}"),
    }
}
