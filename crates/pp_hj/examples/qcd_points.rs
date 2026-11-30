//! Evaluate QCD pieces with the grid provider at given points and write one JSON line per
//! point, subprocess and piece: pp_hj's Laurent form factors, the plugin's form factors per
//! unit Yukawa coupling at the requested scales, the error estimates, and where the master
//! integrals came from and what every stage cost. Used for the validation campaigns and the
//! timing tables of the provider.
//!
//! ```text
//! cargo run --release -p pp_hj --example qcd_points -- \
//!     --points points.json [--mt 173.0547|grid] [--mb 4.2|grid|0] [--process "g g > h g"]... \
//!     [--piece ytqcd]... [--mu 125]... [--nf 5] [--qcd-bank DIR]... [--region anywhere] \
//!     [--threads 8] [--transport kernel|general] [--digits 16] [--transport-target 1e-16] \
//!     [--charts 64|unlimited] [--seconds 600|inf] [--output out.jsonl]
//! ```
//!
//! `--transport` selects the transport of the masters (default the kernel), `--digits`
//! fixes the kernel's digits (default: from the transport target and the source's errors),
//! `--transport-target` sets the engine's transport target. The budget defaults to the
//! transport's.
//!
//! `points.json` is a list of `{"id": ..., "s": "...", "t": "..."}` (exact rationals or
//! decimals, GeV^2, pp_hj's `t = (p1 - p4)^2`). All points of one subprocess and piece are
//! asked for in one batch (transports in parallel with a licence).

use std::io::Write;
use std::path::PathBuf;
use std::sync::Arc;
use std::time::Instant;

use pp_hj::Contribution;
use pp_hj::kinematics::KinematicsBatch;
use pp_hj::masters::engine::{EngineOptions, QcdTransport, RegionPolicy};
use pp_hj::masters::kernel::{KernelSettings, KernelTransport};
use pp_hj::qcd::grid_provider::{GridProvider, GridProviderOptions};
use pp_hj::qcd::one_loop;
use pp_hj::qcd::provider::{QcdFormFactorProvider, TwoLoopInputs};
use pp_hj::qcd::{Scheme, Subprocess};
use serde_json::{Value, json};

fn rational(text: &str) -> f64 {
    let r = if text.contains('/') {
        pp_hj::cache::parse_rational(text)
    } else {
        pp_hj::params::decimal(text)
    };
    r.unwrap_or_else(|e| panic!("{text}: {e}")).to_f64()
}

fn contribution(name: &str) -> Contribution {
    match name {
        "yt" | "top" => Contribution::TopLoop,
        "yb" | "bottom" => Contribution::BottomLoop,
        "ytqcd" => Contribution::TopTwoLoopQcd,
        "ytmt" => Contribution::TopTwoLoopTopBubble,
        "ytmb" => Contribution::TopTwoLoopBottomBubble,
        "ybqcd" => Contribution::BottomTwoLoopQcd,
        "ybmb" => Contribution::BottomTwoLoopBottomBubble,
        "ybmt" => Contribution::BottomTwoLoopTopBubble,
        other => panic!("unknown piece {other}"),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut points_file = None;
    let (mut mt, mut mb) = ("grid".to_string(), "grid".to_string());
    let mut processes = Vec::new();
    let mut pieces = Vec::new();
    let mut scales = Vec::new();
    let mut nf = 5u8;
    let mut banks: Vec<PathBuf> = Vec::new();
    let mut region = RegionPolicy::Anywhere;
    let mut threads = None;
    let mut charts: Option<usize> = None;
    let mut seconds: Option<f64> = None;
    let mut transport = QcdTransport::Kernel;
    let mut digits: Option<u32> = None;
    let mut target: Option<f64> = None;
    let mut output = None;
    let mut mass_on_shell = false;
    let mut yukawa_on_shell = false;
    let mut i = 0;
    while i < args.len() {
        let value = || args.get(i + 1).cloned().unwrap_or_else(|| panic!("{} needs a value", args[i]));
        match args[i].as_str() {
            "--points" => points_file = Some(value()),
            "--mt" => mt = value(),
            "--mb" => mb = value(),
            "--process" => processes.push(value()),
            "--piece" => pieces.push(value()),
            "--mu" => scales.push(value().parse::<f64>().unwrap()),
            "--nf" => nf = value().parse().unwrap(),
            "--qcd-bank" => banks.push(PathBuf::from(value())),
            "--region" => region = RegionPolicy::parse(&value()).unwrap(),
            "--threads" => threads = Some(value().parse::<usize>().unwrap()),
            "--charts" => {
                let text = value();
                charts = Some(if text == "unlimited" { usize::MAX } else { text.parse().unwrap() });
            }
            "--seconds" => seconds = Some(value().parse::<f64>().unwrap()),
            "--transport" => transport = QcdTransport::parse(&value()).unwrap(),
            "--digits" => digits = Some(value().parse::<u32>().unwrap()),
            "--transport-target" => target = Some(value().parse::<f64>().unwrap()),
            "--output" => output = Some(value()),
            "--on-shell-mass" => {
                mass_on_shell = true;
                i += 1;
                continue;
            }
            "--on-shell-yukawa" => {
                yukawa_on_shell = true;
                i += 1;
                continue;
            }
            other => panic!("unknown option {other}"),
        }
        i += 2;
    }
    let points: Value = serde_json::from_str(&std::fs::read_to_string(points_file.expect("--points")).unwrap()).unwrap();
    let points = points.as_array().expect("a list of points").clone();
    if processes.is_empty() {
        processes.push("g g > h g".to_string());
    }
    if pieces.is_empty() {
        pieces.extend(["ytqcd", "ytmt"].map(String::from));
    }
    if scales.is_empty() {
        scales.push(125.0);
    }
    let mh2 = 15625.0;
    let grid_mt = (359375.0f64 / 12.0).sqrt();
    let (top_on_grid, mt_value) = if mt == "grid" { (true, grid_mt) } else { (false, rational(&mt)) };
    let (bottom_on_grid, mb_value) = if mb == "grid" { (true, 4.2) } else { (false, rational(&mb)) };
    let inputs = TwoLoopInputs {
        mh2,
        mt: mt_value,
        mb: mb_value,
        yt: 1.0,
        yb: 1.0,
        nf,
        mass_scheme: if mass_on_shell { Scheme::OnShell } else { Scheme::MsBar },
        yukawa_scheme: if yukawa_on_shell { Scheme::OnShell } else { Scheme::MsBar },
        top_on_grid,
        bottom_on_grid,
    };
    let mut budget = transport.default_budget();
    if let Some(charts) = charts {
        budget.charts = charts;
    }
    if let Some(seconds) = seconds {
        budget.seconds = seconds;
    }
    let mut engine = EngineOptions {
        region,
        budget,
        ..EngineOptions::default()
    };
    if let Some(target) = target {
        engine.transport_target = target;
    }
    if !banks.is_empty() {
        engine.directories = banks.iter().cloned().chain(engine.directories).collect();
    }
    let options = GridProviderOptions {
        engine,
        threads,
        transport,
        ..GridProviderOptions::default()
    };
    let provider = Arc::new(match (transport, digits) {
        (QcdTransport::Kernel, Some(digits)) => {
            GridProvider::with_transport(options, Arc::new(KernelTransport::new(KernelSettings::with_digits(digits))))
        }
        _ => GridProvider::new(options),
    });
    eprintln!(
        "transport {} (digits {}), budget {} charts, {} s, transport target {:e}",
        transport.name(),
        digits.map_or("auto".to_string(), |d| d.to_string()),
        budget.charts,
        budget.seconds,
        provider.engine().transport_target()
    );
    let s: Vec<f64> = points.iter().map(|p| rational(p["s"].as_str().unwrap())).collect();
    let t: Vec<f64> = points.iter().map(|p| rational(p["t"].as_str().unwrap())).collect();
    let batch = KinematicsBatch::from_s_t(s.clone(), t.clone(), mh2).unwrap();
    let mut out: Box<dyn Write> = match &output {
        Some(path) => Box::new(std::fs::File::create(path).unwrap()),
        None => Box::new(std::io::stdout()),
    };
    let clock = Instant::now();
    for process in &processes {
        let subprocess = Subprocess::parse(process).unwrap();
        let contributions: Vec<Contribution> = pieces.iter().map(|p| contribution(p)).collect();
        let started = Instant::now();
        provider.prepare(&contributions, subprocess, &batch, &inputs).unwrap();
        let prepared = started.elapsed().as_secs_f64();
        eprintln!("[{:.1} s] {process}: masters of {} points ready in {prepared:.1} s", clock.elapsed().as_secs_f64(), points.len());
        for piece in &pieces {
            let c = contribution(piece);
            let started = Instant::now();
            provider.clear_reports();
            let results = if c.loops() == 1 {
                provider.one_loop(c, subprocess, &batch, &inputs)
            } else {
                provider.two_loop(c, subprocess, &batch, &inputs)
            }
            .unwrap();
            let seconds = started.elapsed().as_secs_f64();
            let reports = provider.reports();
            for (index, result) in results.into_iter().enumerate() {
                let k = batch.get(index);
                let id = points[index]["id"].clone();
                let report = reports
                    .iter()
                    .find(|r| r.point == [k.s, k.t, k.u])
                    .map(|r| serde_json::to_value(r).unwrap());
                let line = match result {
                    Ok(laurent) => {
                        let mut plugin = serde_json::Map::new();
                        let mut errors = serde_json::Map::new();
                        for &mu in &scales {
                            let log = (mu * mu / mh2).ln();
                            let mut orders = serde_json::Map::new();
                            let mut order_errors = serde_json::Map::new();
                            let lowest = laurent.leading_order;
                            for order in lowest..lowest + laurent.coefficients.len() as i8 {
                                let (values, bounds) = laurent.at(order, log).unwrap();
                                let converted = one_loop::to_plugin(subprocess, &values, k.s, k.t, k.u, 1.0);
                                let unit = [pp_hj::symbolica::domains::float::Complex::new(1.0, 0.0); 4];
                                let factors = one_loop::to_plugin(subprocess, &unit, k.s, k.t, k.u, 1.0);
                                let n = subprocess.channel().form_factor_count();
                                orders.insert(
                                    order.to_string(),
                                    json!(converted[..n].iter().map(|z| [z.re, z.im]).collect::<Vec<_>>()),
                                );
                                order_errors.insert(
                                    order.to_string(),
                                    json!((0..n).map(|j| bounds[j] * factors[j].re.hypot(factors[j].im)).collect::<Vec<_>>()),
                                );
                            }
                            plugin.insert(format!("{mu}"), Value::Object(orders));
                            errors.insert(format!("{mu}"), Value::Object(order_errors));
                        }
                        json!({
                            "id": id, "process": process, "piece": piece, "s": k.s, "t": k.t, "u": k.u,
                            "mt": mt, "mb": mb, "nf": nf,
                            "plugin_per_unit_yukawa": plugin, "plugin_errors": errors,
                            "report": report, "batch_seconds": seconds,
                        })
                    }
                    Err(error) => json!({
                        "id": id, "process": process, "piece": piece, "s": k.s, "t": k.t, "u": k.u,
                        "mt": mt, "mb": mb, "error": error.to_string(), "batch_seconds": seconds,
                    }),
                };
                writeln!(out, "{line}").unwrap();
            }
            eprintln!("[{:.1} s] {process} {piece}: {seconds:.2} s", clock.elapsed().as_secs_f64());
        }
    }
    eprintln!("engine: {}", serde_json::to_string(&provider.engine().statistics()).unwrap());
}
