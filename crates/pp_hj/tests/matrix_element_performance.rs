//! Cost of the matrix-element assembly with the precision control (HEFT + top loop) on the
//! 29,175 phase-space points of the old plugin's Monte Carlo table, with one thread and a
//! private pool of 16 threads, and the share of top-loop points that leave binary64.
//!
//! A measurement, not a check: it is ignored by default. Run it with
//!
//! ```text
//! cargo test --release -p pp_hj --test matrix_element_performance -- --ignored --nocapture
//! ```
//!
//! The momenta are those of `tests/core_data/processed_fm_grid_30k_HEFT.dat.gz`, which are
//! identical to those of the old `processed_v3_fm_grid_30k.dat` (same 29,175 rows, same
//! momenta and strong coupling). CPU time is the process's user plus system time from
//! `/proc/self/stat` (Linux, clock ticks of 10 ms); peak memory is `VmHWM`.

use std::io::Read;
use std::sync::Arc;
use std::time::{Duration, Instant};

use pp_hj::Contribution;
use pp_hj::kinematics::MomentumBatch;
use pp_hj::matrix_element::{AlphaS, HelicitySelection, MatrixElement, Term};
use pp_hj::params::Parameters;
use pp_hj::top_loop::TopLoopProvider;

fn table() -> (MomentumBatch<f64>, Vec<f64>) {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/core_data/processed_fm_grid_30k_HEFT.dat.gz"
    );
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let mut lines = text.lines();
    let count: usize = lines.next().unwrap().trim().parse().unwrap();
    let mut rows = Vec::with_capacity(16 * count);
    let mut alpha_s = Vec::with_capacity(count);
    for line in lines.filter(|l| !l.trim().is_empty()) {
        let x: Vec<f64> = line
            .split_whitespace()
            .map(|v| v.replace(['D', 'd'], "E").parse().unwrap())
            .collect();
        rows.extend_from_slice(&x[..16]);
        alpha_s.push(x[16] * x[16] / (4.0 * std::f64::consts::PI));
    }
    assert_eq!(alpha_s.len(), count);
    (MomentumBatch::from_rows(&rows).unwrap(), alpha_s)
}

/// User plus system CPU time of the process.
fn cpu_time() -> Duration {
    let stat = std::fs::read_to_string("/proc/self/stat").unwrap();
    // Fields after the command name (which is in parentheses).
    let rest = &stat[stat.rfind(')').unwrap() + 2..];
    let fields: Vec<&str> = rest.split_whitespace().collect();
    let ticks: u64 = fields[11].parse::<u64>().unwrap() + fields[12].parse::<u64>().unwrap();
    Duration::from_millis(ticks * 10)
}

fn peak_memory() -> String {
    std::fs::read_to_string("/proc/self/status")
        .unwrap()
        .lines()
        .find(|l| l.starts_with("VmHWM"))
        .unwrap_or("VmHWM: unknown")
        .split_whitespace()
        .skip(1)
        .collect::<Vec<_>>()
        .join(" ")
}

fn load_average() -> String {
    std::fs::read_to_string("/proc/loadavg")
        .unwrap()
        .split_whitespace()
        .take(3)
        .collect::<Vec<_>>()
        .join(" ")
}

fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    values[values.len() / 2]
}

#[test]
#[ignore = "measurement on 29,175 points, not a check"]
fn assembly_with_precision_control_on_the_monte_carlo_table() {
    let (momenta, alpha_s) = table();
    let n = momenta.len();
    let parameters = Parameters::legacy_param_card();
    let terms = [
        Term::top_loop_squared(),
        Term::pair(Contribution::TopLoop, Contribution::Heft),
        Term::heft_squared(),
    ];
    println!("{n} points; load average before: {}", load_average());
    for threads in [1usize, 16] {
        let mut walls = Vec::new();
        let mut cpus = Vec::new();
        for repeat in 0..3 {
            let provider = Arc::new(TopLoopProvider::new(&parameters));
            let engine = MatrixElement::new(parameters.clone())
                .with_provider(Contribution::TopLoop, provider.clone())
                .with_threads(threads)
                .unwrap();
            let (cpu0, start) = (cpu_time(), Instant::now());
            let detailed = engine
                .evaluate_momenta_detailed(
                    &terms,
                    &momenta,
                    AlphaS::PerPoint(&alpha_s),
                    HelicitySelection::Summed,
                    1e-9,
                )
                .unwrap();
            let wall = start.elapsed();
            let cpu = cpu_time() - cpu0;
            let statistics = provider.statistics();
            let flagged = detailed.target_met.iter().filter(|met| !**met).count();
            let failures = detailed.failures.iter().flatten().count();
            let worst = detailed
                .terms
                .iter()
                .map(|t| t.relative_errors().into_iter().fold(0.0, f64::max))
                .fold(0.0, f64::max);
            println!(
                "threads {threads}, run {repeat}: wall {:.3} s ({:.2} us/point), CPU {:.2} s ({:.2} core-us/point); \
                 top loop {statistics:?}, escalated {:.3} %; re-request rounds {}, points asked again {}; \
                 flagged {flagged}, failures {failures}, worst relative error of a term {worst:.2e}; peak memory {}",
                wall.as_secs_f64(),
                1e6 * wall.as_secs_f64() / n as f64,
                cpu.as_secs_f64(),
                1e6 * cpu.as_secs_f64() / n as f64,
                100.0 * statistics.escalated() as f64 / statistics.evaluated() as f64,
                detailed.rounds.len(),
                detailed.rerequested_points(),
                peak_memory()
            );
            assert_eq!(failures, 0);
            walls.push(1e6 * wall.as_secs_f64() / n as f64);
            cpus.push(1e6 * cpu.as_secs_f64() / n as f64);
        }
        println!(
            "threads {threads}: median wall {:.2} us/point, median CPU {:.2} core-us/point",
            median(walls),
            median(cpus)
        );
    }

    // The parts: the top-loop provider alone at the first tolerance (2.5e-6), and the
    // assembly with HEFT only (the precision machinery without any provider cost).
    let points = momenta.mandelstam(&parameters.mh2(), &1e-9).unwrap();
    let provider = TopLoopProvider::new(&parameters);
    let tolerance = vec![2.5e-6; n];
    let start = Instant::now();
    let results = provider.evaluate(&points, &tolerance).unwrap();
    let provider_time = start.elapsed();
    assert!(results.iter().all(Result::is_ok));
    let engine = MatrixElement::new(parameters.clone());
    let start = Instant::now();
    let heft = engine
        .evaluate_detailed(
            &terms[2..],
            &points,
            AlphaS::PerPoint(&alpha_s),
            HelicitySelection::Summed,
        )
        .unwrap();
    let heft_time = start.elapsed();
    assert!(heft.all_met());
    println!(
        "parts, one thread: top-loop provider alone {:.2} us/point; |HEFT|^2 with precision control {:.3} us/point",
        1e6 * provider_time.as_secs_f64() / n as f64,
        1e6 * heft_time.as_secs_f64() / n as f64
    );
    println!("load average after: {}", load_average());
}
