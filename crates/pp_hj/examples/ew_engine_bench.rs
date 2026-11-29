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
//!   kernel's cost against the source-selection metric and the work it counts (one
//!   line per transport, for a fit; kernel settings `digits` \[12\], `guard` \[6\],
//!   `order` \[48\], `steps` \[400\]); `compare` evaluates every point at the exact mass
//!   ratio, at the nearest stored ratio (the same `t` and `u`, `s` absorbing the shift,
//!   so that no transport moves in `b`) and at the simplest rational within
//!   `10^-simple` \[24\] of the exact ratio, alternating point by point on one thread,
//!   and prints the CPU of each; `scan` evaluates a grid of soft and collinear points with the region check
//!   off (`grid` \[`collinear`\] or `soft`, see `scan_grid`, or `points=FILE` with one
//!   `s t` line per point) for W and Z, all points as one batch, and prints one
//!   tab-separated line per point (outcome, estimate, CPU, work) for the documentation
//!   of `SupportedRegion`; `point` evaluates one point (`s`, `t`, `boson`) and prints
//!   every vector's report; `projection` times one projection per arithmetic.
//! * `bank` \[`full`\] (the full grid: directory `banks`, default `$PPHJ_FULL_GRID` or
//!   `SCRATCHPAD/work/full-grid` under the workspace) or `shipped`.
//! * `rows` \[`random:500:3`\]: `random:N:SEED`, `first:N`, `list:I,J,..`.
//! * `threads` \[16\] (comma-separated list: one measurement per entry), `tolerance`
//!   \[1e-6\], `card` \[`old`\] or `default` (the inputs of the old plugin's parameter
//!   card, `MH = 125.09`, `aEWM1 = 132.2319` and `MW = 80.38499404477372`, or the pp_hj
//!   defaults, `MH = 125` and `MW = 80.385`), `mh` (replaces the Higgs mass of the card;
//!   the rows keep their `t` and `u` and `s` absorbs the change, so that `s - mH^2` is the
//!   table's), `memo` \[1024\] (boundary memo capacity), `evaluators`
//!   \[6\] (largest number of projection evaluators of each arithmetic), `work`
//!   (`EngineOptions::work_budget`, default the engine's) and `cap` (the wall-time cap
//!   `EngineOptions::escalation_budget` in seconds, default the engine's).
//! * `json`: file that receives one JSON document per measurement.
//!
//! The old Monte Carlo table is read from `$PPHJ_TABLE`, by default from the unpacked old
//! plugin under `SCRATCHPAD/old_impl` in the workspace: `$PP_HJ_WORKSPACE`, or the
//! directory that holds this checkout.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

use pp_hj::cache::{PointBank, default_bank_dir};
use pp_hj::ew::engine::{EngineOptions, EwEngine, EwEstimate, KernelSettings, Rung};
use pp_hj::ew::timing::{StageTime, peak_resident_bytes, process_cpu_time};
use pp_hj::ew::transport::{EwPoint, MassRatio};
use pp_hj::kinematics::MomentumBatch;
use pp_hj::matrix_element::{AlphaS, AmplitudeBatch, HelicitySelection, Term};
use pp_hj::params::{Parameters, SmInputs, decimal};
use pp_hj::{Contribution, FormFactors};
use symbolica::domains::rational::Rational;

/// The old Monte Carlo table relative to the workspace.
const OLD_TABLE: &str = "SCRATCHPAD/old_impl/higgsew_zip/aschweitzer-higgsew-b117233073e7/\
Results/cross_sections/MadFKS/sampling_points/processed_v3_fm_grid_30k.dat";

/// The directory that holds this checkout next to the `SCRATCHPAD` work area:
/// `$PP_HJ_WORKSPACE`, or the parent directory of the checkout.
fn workspace() -> PathBuf {
    std::env::var_os("PP_HJ_WORKSPACE")
        .map(PathBuf::from)
        .unwrap_or_else(|| Path::new(env!("CARGO_MANIFEST_DIR")).join("../../.."))
}

/// `$PPHJ_TABLE`, or the old plugin's table under the workspace.
fn table_path() -> PathBuf {
    std::env::var_os("PPHJ_TABLE")
        .map(PathBuf::from)
        .unwrap_or_else(|| workspace().join(OLD_TABLE))
}

/// `$PPHJ_FULL_GRID`, or `SCRATCHPAD/work/full-grid` under the workspace.
fn full_grid() -> PathBuf {
    std::env::var_os("PPHJ_FULL_GRID")
        .map(PathBuf::from)
        .unwrap_or_else(|| workspace().join("SCRATCHPAD/work/full-grid"))
}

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
    let path = table_path();
    let text = std::fs::read_to_string(&path).unwrap_or_else(|error| {
        panic!(
            "{}: {error}; set PPHJ_TABLE to the old plugin's processed_v3_fm_grid_30k.dat, or \
             PP_HJ_WORKSPACE to the directory that holds SCRATCHPAD",
            path.display()
        )
    });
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
        "full" => {
            for file in ["planar-full.pphj", "nonplanar-full.pphj"] {
                let path = Path::new(directory).join(file);
                bank.load(&path).unwrap_or_else(|error| {
                    panic!(
                        "{}: {error}; set banks=DIR or PPHJ_FULL_GRID to the directory of \
                         the full grid",
                        path.display()
                    )
                });
            }
        }
        "shipped" => {
            bank.load_dir(default_bank_dir()).unwrap();
        }
        other => panic!("bank={other}"),
    }
    Arc::new(bank)
}

/// Grid points `(s, t)` in GeV^2 of `mode=scan`: `collinear` takes `s` from `2e4` to
/// `1e8` GeV^2 and `y = min(|t|, |u|) / (s - mH^2)` from `1e-3` down to `3e-11`, with the
/// small invariant in `t` and in `u`; `soft` takes `x = (s - mH^2) / s` from `3e-4` down
/// to `5e-7` and `y` from `0.5` down to `1e-6`.
fn scan_grid(kind: &str, mh2: f64) -> Vec<(f64, f64)> {
    let mut grid = Vec::new();
    let mut push = |s: f64, y: f64| {
        let small = y * (s - mh2);
        grid.push((s, -small));
        if y < 0.5 {
            // The small invariant in u instead of t.
            grid.push((s, -(s - mh2 - small)));
        }
    };
    match kind {
        "collinear" => {
            for s in [
                2.0e4, 5.0e4, 1.0e5, 3.0e5, 1.0e6, 4.0e6, 1.6e7, 6.4e7, 1.0e8,
            ] {
                for y in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 3e-11] {
                    push(s, y);
                }
            }
        }
        "soft" => {
            for x in [3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1.5e-6, 1e-6, 5e-7] {
                let s = mh2 / (1.0 - x);
                for y in [0.5, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6] {
                    push(s, y);
                }
            }
        }
        other => panic!("grid={other}"),
    }
    grid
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
    let bank_kind = text("bank", "full");
    let directory = text("banks", &full_grid().to_string_lossy());
    let defaults = EngineOptions::default();
    let work_budget: u64 = arguments
        .get("work")
        .map_or(defaults.work_budget, |v| v.parse().unwrap());
    let cap = arguments
        .get("cap")
        .map_or(defaults.escalation_budget, |v| {
            std::time::Duration::from_secs_f64(v.parse().unwrap())
        });
    let tolerance: f64 = text("tolerance", "1e-6").parse().unwrap();
    let mut inputs = match text("card", "old").as_str() {
        "old" => SmInputs {
            aewm1: decimal("132.2319").unwrap(),
            ..SmInputs::electroweak_reference()
        },
        "default" => SmInputs::pp_hj_default(),
        other => panic!("card={other}"),
    };
    if let Some(mh) = arguments.get("mh") {
        inputs.mh = decimal(mh).unwrap();
    }
    let parameters = Parameters::new(inputs).unwrap();
    // The table's momenta are at the old code's Higgs mass.
    let table_mh2 = 125.09_f64 * 125.09;
    let mut json = arguments
        .get("json")
        .map(|p| std::fs::File::create(p).unwrap());
    let selection = select(&text("rows", "random:500:3"), 29175);
    let rows = load_rows(&selection);
    let flat: Vec<f64> = rows.momenta.iter().flatten().copied().collect();
    let table = MomentumBatch::from_rows(&flat)
        .unwrap()
        .mandelstam(&table_mh2, &1e-9)
        .unwrap();
    // At another Higgs mass the rows keep t and u; s absorbs the change of mH^2.
    let kinematics = if parameters.mh2() == table_mh2 {
        table
    } else {
        let mh2 = parameters.mh2();
        let t: Vec<f64> = table.t.clone();
        let u: Vec<f64> = table.u.clone();
        let s: Vec<f64> = t.iter().zip(&u).map(|(t, u)| mh2 - t - u).collect();
        pp_hj::kinematics::KinematicsBatch::from_s_t_u(s, t, u, mh2).unwrap()
    };
    let mut points = Vec::new();
    for i in 0..kinematics.len() {
        let k = kinematics.get(i);
        for mv in [parameters.mw(), parameters.mz()] {
            points.push(EwPoint::from_invariants(k.s, k.t, k.u, k.mh2, mv * mv).unwrap());
        }
    }
    println!(
        "card W mass {}, start-up resident memory {:.0} MB",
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
                        work_budget,
                        escalation_budget: cap,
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
                let outcomes = engine
                    .evaluate_outcomes(&points, &vec![tolerance; points.len()])
                    .unwrap();
                let wall = wall.elapsed().as_secs_f64();
                let cpu = (process_cpu_time().unwrap_or_default() - cpu1).as_secs_f64();
                let rss_after = current_rss_mb();
                // CPU and work per W+Z point including failed points.
                let mut point_cpu: Vec<f64> = outcomes
                    .chunks(2)
                    .map(|pair| pair.iter().map(|o| o.cpu_seconds()).sum())
                    .collect();
                let mut point_work: Vec<f64> = outcomes
                    .chunks(2)
                    .map(|pair| pair.iter().map(|o| o.work as f64).sum())
                    .collect();
                point_cpu.sort_by(f64::total_cmp);
                point_work.sort_by(f64::total_cmp);
                // `+ 0.0` turns the empty sum's -0.0 into 0.0.
                let failed_cpu: f64 = outcomes
                    .iter()
                    .filter(|o| o.result.is_err())
                    .map(|o| o.cpu_seconds())
                    .sum::<f64>()
                    + 0.0;
                let unmet = outcomes
                    .iter()
                    .filter(|o| o.result.as_ref().is_ok_and(|e| !e.met))
                    .count();
                let results: Vec<pp_hj::Result<EwEstimate>> =
                    outcomes.into_iter().map(|o| o.result).collect();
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
                    "  including failed points: CPU per point mean {:.4}, max {:.4} ({failed_cpu:.2} CPU-s on failed estimates); work units per point median {:.0}, mean {:.0}, 99% {:.0}, max {:.0}; {unmet} estimates miss the tolerance",
                    point_cpu.iter().sum::<f64>() / point_cpu.len().max(1) as f64,
                    quantile(&point_cpu, 1.0),
                    quantile(&point_work, 0.5),
                    point_work.iter().sum::<f64>() / point_work.len().max(1) as f64,
                    quantile(&point_work, 0.99),
                    quantile(&point_work, 1.0)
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
                    "  discarded work {:.5} CPU-s per point; displacement evaluated for {displaced} estimates; projection evaluators (double-double, binary64) {:?} of at most {}, MPFR (created, peak) {:?}",
                    discarded / n,
                    engine.projection().evaluators_created(),
                    engine.projection().evaluator_limit(),
                    engine.projection().multiple_evaluators()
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
                            "card_mw": parameters.mw(),
                            "discarded": discarded / n, "displaced": displaced,
                            "rss_engine_mb": rss_before, "rss_after_mb": rss_after,
                            "peak_mb": peak_resident_bytes().unwrap_or(0) as f64 / 1e6,
                            "cpu_with_failed_mean": point_cpu.iter().sum::<f64>() / point_cpu.len().max(1) as f64,
                            "failed_cpu": failed_cpu, "unmet": unmet,
                            "work_median": quantile(&point_work, 0.5),
                            "work_mean": point_work.iter().sum::<f64>() / point_work.len().max(1) as f64,
                            "work_max": quantile(&point_work, 1.0),
                            "work_budget": work_budget, "cap": cap.as_secs_f64(),
                        })
                    )
                    .unwrap();
                }
            }
        }
        "compare" => {
            // The exact mass ratio against the nearest stored ratio on the same points,
            // alternating point by point on one thread so that the host's load affects
            // both alike.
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
                        let r = |x: f64| Rational::try_from(x).unwrap();
                        let mv2 = r(mv * mv);
                        let b = &r(k.mh2) / &mv2;
                        // The point at the mass ratio `ratio` with the same t and u.
                        let at_ratio = |ratio: &Rational| {
                            let t_over = &r(k.t) / &mv2;
                            let u_over = &r(k.u) / &mv2;
                            let s_over = &(ratio - &t_over) - &u_over;
                            EwPoint::from_rationals(
                                &s_over * &mv2,
                                &t_over * &mv2,
                                ratio * &mv2,
                                mv2.clone(),
                            )
                        };
                        let point = match slot {
                            0 => EwPoint::from_invariants(k.s, k.t, k.u, k.mh2, mv * mv),
                            1 => {
                                let stored = MassRatio::ALL
                                    .into_iter()
                                    .map(MassRatio::value)
                                    .min_by(|x, y| (&b - x).abs().cmp(&(&b - y).abs()))
                                    .unwrap();
                                at_ratio(&stored)
                            }
                            _ => {
                                // The exact ratio replaced by the simplest rational within
                                // 10^-digits relative.
                                let mut width = b.clone();
                                for _ in 0..digits {
                                    width = &width / &Rational::from(10);
                                }
                                at_ratio(&b.round(&width))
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
                ["exact", "stored b", "simplest b"].iter().zip(totals)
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
                "exact / stored b CPU: {:.3}; simplest b (10^-{digits}) / stored b: {:.3}",
                totals[0].0 / totals[1].0,
                totals[2].0 / totals[1].0
            );
        }
        "scan" => {
            let mh2 = parameters.mh2();
            let engine = EwEngine::new(
                bank(&bank_kind, &directory),
                EngineOptions {
                    threads: text("threads", "16").parse().unwrap(),
                    tolerance,
                    work_budget,
                    escalation_budget: cap,
                    supported_region: None,
                    ..EngineOptions::default()
                },
            )
            .unwrap();
            let grid = match arguments.get("points") {
                // A file of "s t" lines (GeV^2) instead of a grid.
                Some(file) => std::fs::read_to_string(file)
                    .unwrap()
                    .lines()
                    .filter(|line| !line.trim().is_empty() && !line.starts_with('#'))
                    .map(|line| {
                        let mut numbers =
                            line.split_whitespace().map(|x| x.parse::<f64>().unwrap());
                        (numbers.next().unwrap(), numbers.next().unwrap())
                    })
                    .collect(),
                None => scan_grid(&text("grid", "collinear"), mh2),
            };
            let mut points = Vec::new();
            let mut labels = Vec::new();
            for &(s, t) in &grid {
                for (boson, mv) in [("W", parameters.mw()), ("Z", parameters.mz())] {
                    points.push(EwPoint::from_invariants(s, t, mh2 - s - t, mh2, mv * mv).unwrap());
                    labels.push((s, t, boson));
                }
            }
            let started = Instant::now();
            let outcomes = engine
                .evaluate_outcomes(&points, &vec![tolerance; points.len()])
                .unwrap();
            println!(
                "# bank {bank_kind}, work budget {work_budget}, cap {cap:?}, tolerance {tolerance:e}, {} points in {:.1} s wall",
                points.len(),
                started.elapsed().as_secs_f64()
            );
            println!(
                "s\tt\tu\tx\ty\tz\tboson\toutcome\testimate\tcpu\twork\trung\tescalations\terror"
            );
            for ((s, t, boson), outcome) in labels.into_iter().zip(&outcomes) {
                let u = mh2 - s - t;
                let x = (s - mh2) / s;
                let z = t.abs().min(u.abs()) / s;
                let (kind, estimate, rung, escalations, error) = match &outcome.result {
                    Ok(e) => (
                        if e.met { "met" } else { "unmet" },
                        e.relative_error(),
                        format!("{:?}", e.rung),
                        e.escalations.len(),
                        String::new(),
                    ),
                    Err(error) => {
                        let message = error.to_string().replace(['\t', '\n'], " ");
                        (
                            "error",
                            f64::NAN,
                            "-".into(),
                            0,
                            message[..message.len().min(240)].to_owned(),
                        )
                    }
                };
                println!(
                    "{s:.6e}\t{t:.6e}\t{u:.6e}\t{x:.3e}\t{:.3e}\t{z:.3e}\t{boson}\t{kind}\t{estimate:.3e}\t{:.3}\t{}\t{rung}\t{escalations}\t{error}",
                    z / x,
                    outcome.cpu_seconds(),
                    outcome.work
                );
            }
        }
        "point" => {
            // One point (s, t in GeV^2, boson W or Z) with every vector's report: where the
            // time and the work go.
            let mh2 = parameters.mh2();
            let s: f64 = text("s", "1e6").parse().unwrap();
            let t: f64 = text("t", "-2.957458221065934e5").parse().unwrap();
            let mv = if text("boson", "W") == "Z" {
                parameters.mz()
            } else {
                parameters.mw()
            };
            let engine = EwEngine::new(
                bank(&bank_kind, &directory),
                EngineOptions {
                    threads: text("threads", "1").parse().unwrap(),
                    tolerance,
                    work_budget,
                    escalation_budget: cap,
                    supported_region: None,
                    ..EngineOptions::default()
                },
            )
            .unwrap();
            let point = EwPoint::from_invariants(s, t, mh2 - s - t, mh2, mv * mv).unwrap();
            let outcome = engine
                .evaluate_outcomes(std::slice::from_ref(&point), &[tolerance])
                .unwrap()
                .pop()
                .unwrap();
            println!(
                "{:.3} CPU-s, {} work units",
                outcome.cpu_seconds(),
                outcome.work
            );
            match &outcome.result {
                Ok(e) => {
                    println!(
                        "estimate {:.3e}, met {}, projections {} ({:.3} CPU-s), discarded {:.3} CPU-s",
                        e.relative_error(),
                        e.met,
                        e.projections,
                        e.projection_time.cpu_seconds(),
                        e.discarded.cpu_seconds()
                    );
                    for r in &e.transports {
                        println!(
                            "  {:?} {:?}: {} steps + {} rejected, order {}, {} bits, transport {:.3} + discarded {:.3} CPU-s, work {}",
                            r.family,
                            r.rung,
                            r.steps,
                            r.rejected_steps,
                            r.series_order,
                            r.working_bits,
                            r.transport.cpu_seconds(),
                            r.discarded.cpu_seconds(),
                            r.work
                        );
                    }
                    for line in &e.escalations {
                        println!("  escalation: {}", &line[..line.len().min(400)]);
                    }
                }
                Err(error) => println!("error: {error}"),
            }
        }
        "projection" => {
            // CPU of one projection per arithmetic at the first points (the vectors from
            // the production kernel), for the work units of the projection.
            use pp_hj::ew::projection::Arithmetic;
            let engine = EwEngine::new(
                bank(&bank_kind, &directory),
                EngineOptions {
                    threads: 1,
                    ..EngineOptions::default()
                },
            )
            .unwrap();
            let kernel = EngineOptions::default().kernel;
            println!("arithmetic\tpoint\tseconds");
            for (index, point) in points
                .iter()
                .take(text("targets", "4").parse().unwrap())
                .enumerate()
            {
                for arithmetic in [
                    Arithmetic::Double,
                    Arithmetic::Multiple(128),
                    Arithmetic::Multiple(256),
                    Arithmetic::Multiple(512),
                ] {
                    for _ in 0..2 {
                        let estimate = engine
                            .evaluate_fixed(std::slice::from_ref(point), kernel, arithmetic)
                            .unwrap()
                            .pop()
                            .unwrap()
                            .unwrap();
                        println!(
                            "{arithmetic:?}\t{index}\t{:.4}",
                            estimate.projection_time.cpu_seconds()
                        );
                    }
                }
            }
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
                digits: text("digits", "12").parse().unwrap(),
                guard_digits: text("guard", "6").parse().unwrap(),
                series_order: text("order", "48").parse().unwrap(),
                max_steps: text("steps", "400").parse().unwrap(),
            };
            println!(
                "family\tcrossing\tcost\tsucceeded\tsteps\trejected\tescalations\torder\tbits\tseconds\twork"
            );
            for point in points.iter().take(text("targets", "40").parse().unwrap()) {
                for sample in engine.cost_study(point, kernel).unwrap() {
                    println!(
                        "{:?}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.5}\t{}",
                        sample.family,
                        sample.crossing,
                        sample.cost,
                        u8::from(sample.succeeded),
                        sample.steps,
                        sample.rejected_steps,
                        sample.precision_escalations,
                        sample.series_order,
                        sample.working_bits,
                        sample.seconds,
                        sample.work
                    );
                }
            }
        }
        other => panic!("mode={other}"),
    }
}
