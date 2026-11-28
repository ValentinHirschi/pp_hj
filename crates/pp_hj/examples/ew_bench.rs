//! Measurement driver for the two-loop electroweak form factors.
//!
//! ```text
//! cargo run --release -p pp_hj --example ew_bench -- [key=value ...]
//! ```
//!
//! Keys (defaults in brackets):
//!
//! * `mode` \[`point`\]: `point` evaluates one phase-space point per listed boson and
//!   prints every stage; `batch` evaluates `n` generated points for W and Z as one batch
//!   and prints the throughput; `neighbours` evaluates the point, writes the results
//!   back, and then evaluates the points with `s` and `t` multiplied by each of `scales`
//!   from that enlarged store without writing back (cost against the distance from the
//!   nearest stored boundary); `masters` transports one vector of masters, selected
//!   with `family` \[`planar`\] and `crossing` \[2\].
//! * `sqrts` \[1000\] or `s` (GeV^2), `t` \[-295745.822106593405\] (GeV^2), `mh` \[125.09\],
//!   `mw` \[80.38499404477372\], `mz` \[91.1876\], `bosons` \[`W,Z`\].
//! * `digits` \[16\], `guard` \[20\], `order` \[32\], `attempts` \[3\], `steps` \[300\], `reach` \[2.5\], `strategy`
//!   \[`halving`\] (or `bracketed`), `margin` \[3\], `candidates` \[3\], `threads` \[1\], `projection` \[60\].
//! * `verification` \[`checked`\] (or `single`: one RustFlow pass, nominal errors).
//! * `rationalization` \[`simplest`\] (or `dyadic`), `tolerance` \[1e-16\], `snap` \[1e-6\].
//! * `repeat` \[1\]: evaluate the point this many times (later passes are cache hits).
//! * `n` \[8\], `seed` \[1\], `smin` \[900\], `smax` \[1100\] (GeV), `fmin` \[0.3\], `fmax` \[0.7\]
//!   (`t = -(s - mH^2) f`): batch mode.
//! * `scales` \[`1.001:1.002,1.01:1.02,1.05:1.1,1.2:1.1,1.1:1.3,0.8:0.9`\]: neighbours mode;
//!   each entry `a:b` multiplies `s` by `a` and `t` by `b` (a single `a` scales both).
//!   Equal factors put source and target on a ray through the origin of the `(s, t)`
//!   plane, a geometry on which RustFlow's checked transport fails ('pole roots fail
//!   polynomial reconstruction') for reasons unrelated to the distance; the default
//!   directions avoid it.
//! * `json`: path of a file that receives one JSON document per evaluation.
//!
//! Requires `SYMBOLICA_LICENSE` for more than one thread.

use std::collections::BTreeMap;
use std::io::Write;
use std::time::Instant;

use pp_hj::ew::Family;
use pp_hj::ew::transport::{
    EwEvaluator, EwOptions, EwPoint, EwResult, KinematicsPolicy, Rationalization, StageTime,
    Verification,
};
use pp_hj::rustflow::StepSizeStrategy;
use pp_hj::types::Invariants;

/// Wall and CPU seconds of a stage; a stage that did not run counts as zero, a missing
/// CPU reading of a stage that ran as NaN.
fn seconds(time: StageTime) -> (f64, f64) {
    let missing = if time.wall.is_zero() { 0.0 } else { f64::NAN };
    (
        time.wall.as_secs_f64(),
        time.cpu.map_or(missing, |cpu| cpu.as_secs_f64()),
    )
}

fn peak_memory_mb() -> f64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|text| {
            text.lines()
                .find(|line| line.starts_with("VmHWM:"))
                .and_then(|line| line.split_whitespace().nth(1)?.parse::<f64>().ok())
        })
        .map_or(f64::NAN, |kb| kb / 1024.0)
}

fn process_cpu_seconds() -> f64 {
    std::fs::read_to_string("/proc/self/schedstat")
        .ok()
        .and_then(|text| text.split_whitespace().next()?.parse::<f64>().ok())
        .map_or(f64::NAN, |ns| ns * 1e-9)
}

/// Total CPU time of all threads of the process, from `/proc/self/stat` (user + system).
fn total_cpu_seconds() -> f64 {
    let Ok(text) = std::fs::read_to_string("/proc/self/stat") else {
        return f64::NAN;
    };
    // Fields after the closing parenthesis of the command name; utime and stime are
    // fields 14 and 15 of the full line, i.e. 12 and 13 after the parenthesis.
    let Some(rest) = text.rsplit(')').next() else {
        return f64::NAN;
    };
    let fields: Vec<&str> = rest.split_whitespace().collect();
    let ticks: f64 = [11, 12]
        .iter()
        .filter_map(|&index| fields.get(index)?.parse::<f64>().ok())
        .sum();
    ticks / 100.0
}

fn report(label: &str, result: &EwResult) -> serde_json::Value {
    let values = result.to_f64();
    let errors = result.relative_errors();
    println!(
        "  {label}: point (s, t, b)/mV^2 = ({:.9}, {:.9}, {:.9}) snapped {:?}",
        result.point.point()[0].to_f64(),
        result.point.point()[1].to_f64(),
        result.point.point()[2].to_f64(),
        result.point.snapped()
    );
    for (index, value) in values.values.iter().enumerate() {
        println!(
            "    F{} = {:+.16e} {:+.16e} i   rel.err {:.1e}  digits {:?}",
            index + 1,
            value.re,
            value.im,
            errors[index],
            result.verified_relative_digits[index]
        );
    }
    let mut transports = Vec::new();
    let (mut wall, mut cpu) = (0.0, 0.0);
    for (slot, transport) in result.transports.iter().enumerate() {
        let (w, c) = seconds(transport.transport);
        let (cw, cc) = seconds(transport.convert);
        wall += w + cw;
        cpu += c + cc;
        let crossing = if transport.family == Family::Planar {
            slot + 1
        } else {
            slot - 2
        };
        println!(
            "    {:<9} crossing {} hit {:<5} steps {:>2} (+{} rejected) bits {:>3} order {:>3} dist {:.3} digits {:>2} <- {:>2}  convert {:.3}s  transport wall {:.2}s cpu {:.2}s{}",
            format!("{:?}", transport.family),
            crossing,
            transport.cache_hit,
            transport.steps,
            transport.rejected_steps,
            transport.working_bits,
            transport.expansion_order,
            transport.distance,
            transport.verified_digits,
            transport.source_verified_digits,
            cw,
            w,
            c,
            if transport.rejections.is_empty() {
                String::new()
            } else {
                format!("  rejections: {:?}", transport.rejections)
            }
        );
        transports.push(serde_json::json!({
            "family": format!("{:?}", transport.family),
            "crossing": crossing,
            "cache_hit": transport.cache_hit,
            "steps": transport.steps,
            "rejected_steps": transport.rejected_steps,
            "working_bits": transport.working_bits,
            "expansion_order": transport.expansion_order,
            "distance": transport.distance,
            "verified_digits": transport.verified_digits,
            "source_verified_digits": transport.source_verified_digits,
            "convert_wall": cw, "convert_cpu": cc,
            "transport_wall": w, "transport_cpu": c,
            "rejections": transport.rejections,
        }));
    }
    let (pw, pc) = seconds(result.projection);
    println!(
        "    seven transports: wall sum {wall:.2}s cpu sum {cpu:.2}s; projection wall {pw:.2}s cpu {pc:.2}s"
    );
    serde_json::json!({
        "label": label,
        "point": [result.point.point()[0].to_string(), result.point.point()[1].to_string(), result.point.point()[2].to_string()],
        "re": values.values.iter().map(|v| v.re).collect::<Vec<_>>(),
        "im": values.values.iter().map(|v| v.im).collect::<Vec<_>>(),
        "relative_errors": errors,
        "verified_relative_digits": result.verified_relative_digits,
        "transports": transports,
        "transport_wall_sum": wall, "transport_cpu_sum": cpu,
        "projection_wall": pw, "projection_cpu": pc,
    })
}

/// Deterministic generator (SplitMix64) for the batch points.
struct Generator(u64);
impl Generator {
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        (z >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn main() {
    let arguments: BTreeMap<String, String> = std::env::args()
        .skip(1)
        .map(|argument| {
            let (key, value) = argument
                .split_once('=')
                .unwrap_or_else(|| panic!("argument '{argument}' is not key=value"));
            (key.to_owned(), value.to_owned())
        })
        .collect();
    let text = |key: &str, default: &str| {
        arguments
            .get(key)
            .cloned()
            .unwrap_or_else(|| default.to_owned())
    };
    let number = |key: &str, default: f64| {
        arguments.get(key).map_or(default, |value| {
            value
                .parse::<f64>()
                .unwrap_or_else(|_| panic!("{key}={value} is not a number"))
        })
    };
    let integer = |key: &str, default: usize| number(key, default as f64) as usize;

    let mh = number("mh", 125.09);
    let mw = number("mw", 80.38499404477372);
    let mz = number("mz", 91.1876);
    let options = EwOptions {
        digits: integer("digits", 16) as u32,
        guard_digits: integer("guard", 20) as u32,
        series_order: integer("order", 32),
        max_precision_attempts: integer("attempts", 3),
        max_steps: integer("steps", 300),
        max_transport_distance: number("reach", 2.5),
        step_size_strategy: match text("strategy", "halving").as_str() {
            "halving" => StepSizeStrategy::Halving,
            "bracketed" => StepSizeStrategy::Bracketed,
            other => panic!("unknown strategy {other}"),
        },
        verification: match text("verification", "checked").as_str() {
            "checked" => Verification::Checked,
            "single" => Verification::SinglePass,
            other => panic!("unknown verification {other}"),
        },
        source_margin_digits: integer("margin", 3) as u32,
        max_candidates: integer("candidates", 3),
        threads: integer("threads", 1),
        projection_digits: integer("projection", 60) as u32,
        kinematics: KinematicsPolicy {
            rationalization: match text("rationalization", "simplest").as_str() {
                "simplest" => Rationalization::Simplest {
                    relative_tolerance: number("tolerance", 1e-16),
                },
                "dyadic" => Rationalization::Dyadic,
                other => panic!("unknown rationalization {other}"),
            },
            mass_ratio_tolerance: number("snap", 1e-6),
        },
        insert_results: integer("insert", 1) != 0,
        insert_checkpoints: integer("checkpoints", 0) != 0,
    };
    println!("options: {options:?}");
    let mut json = arguments
        .get("json")
        .map(|path| std::fs::File::create(path).expect("cannot create the JSON file"));
    let mut emit = |value: serde_json::Value| {
        if let Some(file) = &mut json {
            writeln!(file, "{value}").expect("cannot write the JSON file");
        }
    };

    let started = Instant::now();
    let cpu_before = process_cpu_seconds();
    let evaluator = EwEvaluator::with_seeds(options.clone()).expect("evaluator");
    let load = evaluator.load_timings();
    let load_wall = started.elapsed().as_secs_f64();
    println!(
        "load: planar {:.2}s, nonplanar {:.2}s, projector {:.2}s, self-check {:.2}s (wall); total wall {:.2}s cpu {:.2}s; peak memory {:.0} MB",
        seconds(load.planar).0,
        seconds(load.nonplanar).0,
        seconds(load.projector).0,
        seconds(load.self_check).0,
        load_wall,
        process_cpu_seconds() - cpu_before,
        peak_memory_mb()
    );
    emit(serde_json::json!({
        "stage": "load",
        "planar": seconds(load.planar), "nonplanar": seconds(load.nonplanar),
        "projector": seconds(load.projector), "self_check": seconds(load.self_check),
        "total_wall": load_wall, "peak_memory_mb": peak_memory_mb(),
    }));

    match text("mode", "point").as_str() {
        "point" => {
            let s = arguments
                .get("s")
                .map_or_else(|| number("sqrts", 1000.0).powi(2), |_| number("s", 0.0));
            let t = number("t", -2.957_458_221_065_934e5);
            for pass in 0..integer("repeat", 1) {
                for boson in text("bosons", "W,Z").split(',') {
                    let mv = match boson {
                        "W" => mw,
                        "Z" => mz,
                        other => panic!("unknown boson {other}"),
                    };
                    let point = match EwPoint::from_f64(s, t, mh * mh, mv * mv, &options.kinematics)
                    {
                        Ok(point) => point,
                        Err(error) => {
                            println!("pass {pass} {boson}: {error}");
                            continue;
                        }
                    };
                    let wall = Instant::now();
                    let cpu = total_cpu_seconds();
                    match evaluator.evaluate(&point) {
                        Ok(result) => {
                            let wall = wall.elapsed().as_secs_f64();
                            let cpu = total_cpu_seconds() - cpu;
                            println!(
                                "pass {pass} {boson} s={s:e} t={t:e}: wall {wall:.2}s, process cpu {cpu:.2}s, peak memory {:.0} MB",
                                peak_memory_mb()
                            );
                            let mut value = report(boson, &result);
                            value["pass"] = pass.into();
                            value["s"] = s.into();
                            value["t"] = t.into();
                            value["mv"] = mv.into();
                            value["wall"] = wall.into();
                            value["process_cpu"] = cpu.into();
                            value["peak_memory_mb"] = peak_memory_mb().into();
                            emit(value);
                        }
                        Err(error) => {
                            println!(
                                "pass {pass} {boson} s={s:e} t={t:e}: FAILED after {:.2}s: {error}",
                                wall.elapsed().as_secs_f64()
                            );
                            emit(serde_json::json!({
                                "label": boson, "pass": pass, "s": s, "t": t, "mv": mv,
                                "error": error.to_string(),
                            }));
                        }
                    }
                }
            }
        }
        "batch" => {
            let count = integer("n", 8);
            let mut generator = Generator(integer("seed", 1) as u64);
            let (smin, smax) = (number("smin", 900.0), number("smax", 1100.0));
            // t = -(s - mH^2) f with f uniform in [fmin, fmax]; the shipped seeds sit at
            // sqrt(s) = 1004 GeV with f = 0.565 (crossings with t) and 0.435 (with u).
            let (fmin, fmax) = (number("fmin", 0.3), number("fmax", 0.7));
            let mut invariants = Vec::new();
            while invariants.len() < count {
                let sqrts = smin * (smax / smin).powf(generator.uniform());
                let s = sqrts * sqrts;
                let t = -(s - mh * mh) * (fmin + (fmax - fmin) * generator.uniform());
                invariants.push(Invariants { s, t, mh2: mh * mh });
            }
            let wall = Instant::now();
            let cpu = total_cpu_seconds();
            let results = evaluator.evaluate_bosons(&invariants, mw * mw, mz * mz);
            let wall = wall.elapsed().as_secs_f64();
            let cpu = total_cpu_seconds() - cpu;
            let mut failures = 0;
            let mut steps = 0;
            let mut worst: f64 = 0.0;
            for (invariant, pair) in invariants.iter().zip(&results) {
                for (boson, result) in ["W", "Z"].iter().zip(pair) {
                    match result {
                        Ok(result) => {
                            steps += result.transports.iter().map(|t| t.steps).sum::<usize>();
                            worst = result
                                .relative_errors()
                                .iter()
                                .fold(worst, |a, &b| a.max(b));
                            println!(
                                "  sqrt(s) {:8.2} t {:+.6e} {boson}: steps {:?} rel.err max {:.1e} transport cpu {:.1}s projection cpu {:.2}s",
                                invariant.s.sqrt(),
                                invariant.t,
                                result
                                    .transports
                                    .iter()
                                    .map(|t| t.steps)
                                    .collect::<Vec<_>>(),
                                result
                                    .relative_errors()
                                    .iter()
                                    .fold(0.0f64, |a, &b| a.max(b)),
                                result
                                    .transports
                                    .iter()
                                    .map(|t| seconds(t.transport).1)
                                    .sum::<f64>(),
                                seconds(result.projection).1,
                            );
                        }
                        Err(error) => {
                            failures += 1;
                            println!(
                                "  sqrt(s) {:8.2} t {:+.6e} {boson}: FAILED: {error}",
                                invariant.s.sqrt(),
                                invariant.t
                            );
                        }
                    }
                }
            }
            let evaluations = 2 * count;
            println!(
                "batch: {count} points x 2 bosons, threads {}: wall {wall:.2}s, process cpu {cpu:.2}s, {:.2}s wall per point (W+Z), {:.2} cpu-s per point, {failures} failures, {steps} accepted steps in total, worst relative error estimate {worst:.1e}, peak memory {:.0} MB",
                options.threads,
                wall / count as f64,
                cpu / count as f64,
                peak_memory_mb()
            );
            emit(serde_json::json!({
                "stage": "batch", "points": count, "evaluations": evaluations,
                "threads": options.threads, "wall": wall, "process_cpu": cpu,
                "failures": failures, "steps": steps, "worst_relative_error": worst,
                "peak_memory_mb": peak_memory_mb(),
            }));
        }
        "masters" => {
            // One vector of masters: `family=planar|nonplanar crossing=1..4`.
            let s = arguments
                .get("s")
                .map_or_else(|| number("sqrts", 1000.0).powi(2), |_| number("s", 0.0));
            let t = number("t", -2.957_458_221_065_934e5);
            let family = match text("family", "planar").as_str() {
                "planar" => Family::Planar,
                "nonplanar" => Family::Nonplanar,
                other => panic!("unknown family {other}"),
            };
            let crossing = integer("crossing", 2);
            for boson in text("bosons", "W").split(',') {
                let mv = match boson {
                    "W" => mw,
                    "Z" => mz,
                    other => panic!("unknown boson {other}"),
                };
                let point = EwPoint::from_f64(s, t, mh * mh, mv * mv, &options.kinematics)
                    .expect("physical point");
                let target = &point.crossings()[crossing - 1];
                let wall = Instant::now();
                match evaluator.masters(family, target) {
                    Ok(masters) => {
                        let r = &masters.report;
                        let (w, c) = seconds(r.transport);
                        println!(
                            "masters {boson} {family:?} crossing {crossing} s={s:e} t={t:e}: steps {} (+{} rejected) bits {} order {} dist {:.3} digits {} verified {} transport wall {w:.2}s cpu {c:.2}s rejections {:?}",
                            r.steps,
                            r.rejected_steps,
                            r.working_bits,
                            r.expansion_order,
                            r.distance,
                            r.verified_digits,
                            r.verified,
                            r.rejections
                        );
                        emit(serde_json::json!({
                            "stage": "masters", "boson": boson, "family": format!("{family:?}"),
                            "crossing": crossing, "s": s, "t": t, "steps": r.steps,
                            "rejected_steps": r.rejected_steps, "working_bits": r.working_bits,
                            "expansion_order": r.expansion_order, "distance": r.distance,
                            "verified_digits": r.verified_digits, "transport_wall": w,
                            "transport_cpu": c, "rejections": r.rejections,
                        }));
                    }
                    Err(error) => println!(
                        "masters {boson} {family:?} crossing {crossing} s={s:e} t={t:e}: FAILED after {:.2}s: {error}",
                        wall.elapsed().as_secs_f64()
                    ),
                }
            }
        }
        "neighbours" => {
            let s = arguments
                .get("s")
                .map_or_else(|| number("sqrts", 1000.0).powi(2), |_| number("s", 0.0));
            let t = number("t", -2.957_458_221_065_934e5);
            // The base point is always computed with the checked transport and written
            // back; the neighbours use the configured verification and write nothing.
            let base = EwEvaluator::new(
                evaluator.source().clone(),
                EwOptions {
                    verification: Verification::Checked,
                    insert_results: true,
                    ..options.clone()
                },
            )
            .expect("base evaluator");
            let frozen = EwEvaluator::new(
                evaluator.source().clone(),
                EwOptions {
                    insert_results: false,
                    ..options.clone()
                },
            )
            .expect("second evaluator");
            let scales: Vec<(f64, f64)> = text(
                "scales",
                "1.001:1.002,1.01:1.02,1.05:1.1,1.2:1.1,1.1:1.3,0.8:0.9",
            )
            .split(',')
            .map(|entry| match entry.split_once(':') {
                Some((a, b)) => (a.parse().expect("scale"), b.parse().expect("scale")),
                None => {
                    let a: f64 = entry.parse().expect("scale");
                    (a, a)
                }
            })
            .collect();
            for boson in text("bosons", "W,Z").split(',') {
                let mv = match boson {
                    "W" => mw,
                    "Z" => mz,
                    other => panic!("unknown boson {other}"),
                };
                let mut run = |label: String,
                               evaluator: &EwEvaluator,
                               (scale, t_scale): (f64, f64)| {
                    let wall = Instant::now();
                    let cpu = total_cpu_seconds();
                    match evaluator.evaluate_f64(s * scale, t * t_scale, mh * mh, mv * mv) {
                        Ok(result) => {
                            let wall = wall.elapsed().as_secs_f64();
                            let cpu = total_cpu_seconds() - cpu;
                            println!(
                                "{label} scales {scale}:{t_scale}: wall {wall:.2}s, process cpu {cpu:.2}s"
                            );
                            let mut value = report(boson, &result);
                            value["pass"] = 0.into();
                            value["scale"] = scale.into();
                            value["t_scale"] = t_scale.into();
                            value["s"] = (s * scale).into();
                            value["t"] = (t * t_scale).into();
                            value["mv"] = mv.into();
                            value["wall"] = wall.into();
                            value["process_cpu"] = cpu.into();
                            emit(value);
                        }
                        Err(error) => println!("{label} scales {scale}:{t_scale}: FAILED: {error}"),
                    }
                };
                run(format!("{boson} base"), &base, (1.0, 1.0));
                for &scales in &scales {
                    run(format!("{boson} neighbour"), &frozen, scales);
                }
            }
        }
        other => panic!("unknown mode {other}"),
    }
    println!(
        "stored records: planar {}, nonplanar {}; peak memory {:.0} MB",
        evaluator.source().len(Family::Planar),
        evaluator.source().len(Family::Nonplanar),
        peak_memory_mb()
    );
}
