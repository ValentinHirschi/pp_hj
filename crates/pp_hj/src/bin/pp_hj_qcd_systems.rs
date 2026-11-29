//! `pp_hj_qcd_systems`: the differential-equation systems of the pure-QCD master integrals.
//!
//! ```text
//! pp_hj_qcd_systems info                         facts and fingerprints of the shipped systems
//! pp_hj_qcd_systems pack EXPORT.json OUT.json.gz pack an export of the plugin's sessions
//! pp_hj_qcd_systems singular --system 2l OUT     derive the singular set (cell polynomials)
//! pp_hj_qcd_systems integrability --system 2l    numerical integrability check at random points
//! pp_hj_qcd_systems euler EXPORT.json            sum_v v A_v of an exported system
//! pp_hj_qcd_systems transport ...                one general-route transport between grid records
//! ```

use std::collections::BTreeMap;
use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Parser, Subcommand};
use pp_hj::masters::systems::{self, ParsedSystem, System, SystemDocument};
use pp_hj::symbolica::domains::rational::Rational;
use sha2::{Digest, Sha256};

#[derive(Parser)]
#[command(name = "pp_hj_qcd_systems", about = "Differential-equation systems of the pure-QCD master integrals")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Facts and fingerprints of the shipped systems (JSON).
    Info,
    /// Pack an export of the plugin's DiffExp sessions into a shipped system document.
    Pack {
        /// The export (`linlo DE system export v1`).
        export: PathBuf,
        /// The gzip-compressed document to write.
        output: PathBuf,
        /// The name of the export recorded in the provenance (default: the file name).
        #[arg(long)]
        name: Option<String>,
    },
    /// Derive the singular set of a shipped system (the irreducible factors of the
    /// matrices' denominators and of the radicands) and write it as the shipped JSON.
    Singular {
        /// `1l` or `2l`.
        #[arg(long)]
        system: String,
        /// Write the document here (default: standard output).
        output: Option<PathBuf>,
    },
    /// Check the integrability conditions order by order at random real points.
    Integrability {
        /// `1l` or `2l`.
        #[arg(long)]
        system: String,
        /// Number of random points.
        #[arg(long, default_value_t = 2)]
        points: usize,
        /// Working precision in bits.
        #[arg(long, default_value_t = 512)]
        bits: u32,
        /// Relative step of the central differences, `10^-step`.
        #[arg(long, default_value_t = 40)]
        step: u32,
        /// Seed of the random points.
        #[arg(long, default_value_t = 1)]
        seed: u64,
        /// Check at this point instead, `pp4,s,t` as exact rationals (repeatable).
        #[arg(long)]
        point: Vec<String>,
    },
    /// Transport a grid record to another grid point with RustFlow's general route and
    /// compare with the record stored there.
    Transport {
        /// `1l` or `2l`.
        #[arg(long)]
        system: String,
        /// The source record file of the plugin's grid.
        #[arg(long)]
        source: PathBuf,
        /// The destination record file.
        #[arg(long)]
        target: PathBuf,
        /// Target digits of the first profile.
        #[arg(long, default_value_t = 30)]
        digits: u32,
        /// Guard digits of the first profile.
        #[arg(long, default_value_t = 10)]
        guard: u32,
        /// Series order of the first profile.
        #[arg(long, default_value_t = 60)]
        order: usize,
        /// Also run a second, more precise profile (digits + 10, guard + 5, order + 20) as
        /// an estimate of the transport's own error.
        #[arg(long)]
        refine: bool,
        /// Substitute the records' mass ratio pp4 into the system once, so that segments
        /// are pulled back in (s, t) only.
        #[arg(long)]
        fix_pp4: bool,
    },
    /// `sum_v v A_v` of an exported system at random real points, against `-weight eps 1`
    /// (use `--weight 2` for the two-mass system, whose coordinates carry all scales).
    Euler {
        /// The export (`linlo DE system export v1`), any system.
        export: PathBuf,
        /// Expected `sum_v v A_v^(1) = -weight 1` (and zero at every other order).
        #[arg(long, default_value_t = 2)]
        weight: i64,
        /// Number of random points.
        #[arg(long, default_value_t = 3)]
        points: usize,
        /// Working precision in bits.
        #[arg(long, default_value_t = 256)]
        bits: u32,
    },
}

/// A small deterministic generator (SplitMix64) for reproducible random points.
struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// A rational in `[low, high)` with denominator 1000003.
    fn rational(&mut self, low: i64, high: i64) -> Rational {
        let denominator = 1_000_003i64;
        let span = ((high - low) * denominator) as u64;
        let numerator = low * denominator + (self.next() % span) as i64;
        Rational::from((numerator, denominator))
    }
}

/// Peak resident memory of this process in MB (`VmHWM`), where the system reports it.
fn peak_rss_mb() -> Option<f64> {
    let status = std::fs::read_to_string("/proc/self/status").ok()?;
    let line = status.lines().find(|l| l.starts_with("VmHWM:"))?;
    let kb: f64 = line.split_whitespace().nth(1)?.parse().ok()?;
    Some(kb / 1024.0)
}

fn sha256(bytes: &[u8]) -> String {
    Sha256::digest(bytes).iter().map(|b| format!("{b:02x}")).collect()
}

fn run(cli: Cli) -> pp_hj::Result<()> {
    match cli.command {
        Command::Info => {
            let mut out = Vec::new();
            for system in System::ALL {
                let document = system.document()?;
                let mut nonzero = BTreeMap::new();
                for variable in &document.variables {
                    nonzero.insert(
                        variable.clone(),
                        (0..document.orders)
                            .map(|k| document.nonzero(variable, k))
                            .collect::<Vec<_>>(),
                    );
                }
                out.push(serde_json::json!({
                    "system": system.name(),
                    "basis": system.grid_name(),
                    "masters": document.masters.len(),
                    "roots": document.roots.len(),
                    "prescriptions": document.prescriptions.len(),
                    "orders": document.orders,
                    "variables": document.variables,
                    "nonzero": nonzero,
                    "fingerprint": system.fingerprint()?,
                    "singular_factors": pp_hj::masters::singular::SingularSet::of(system)?.len(),
                    "singular_set_fingerprint": pp_hj::masters::singular::SingularSet::of(system)?.fingerprint(),
                    "compressed_bytes": system.compressed_document().len(),
                    "compressed_sha256": sha256(system.compressed_document()),
                }));
            }
            println!("{}", serde_json::to_string_pretty(&out).expect("JSON"));
        }
        Command::Pack {
            export,
            output,
            name,
        } => {
            let bytes = std::fs::read(&export)?;
            let value: serde_json::Value = serde_json::from_slice(&bytes)
                .map_err(|e| pp_hj::Error::InvalidInput(format!("{}: {e}", export.display())))?;
            let name = name.unwrap_or_else(|| {
                export
                    .file_name()
                    .map(|n| n.to_string_lossy().into_owned())
                    .unwrap_or_default()
            });
            let document = SystemDocument::from_export(&value, &name, &sha256(&bytes))?;
            let packed = document.to_gzip()?;
            // The packed document must read back to the same content.
            if SystemDocument::from_gzip(&packed)? != document {
                return Err(pp_hj::Error::InvalidInput("packed document does not read back".into()));
            }
            std::fs::write(&output, &packed)?;
            println!(
                "{}",
                serde_json::json!({
                    "system": document.system,
                    "masters": document.masters.len(),
                    "roots": document.roots.len(),
                    "fingerprint": document.fingerprint(),
                    "bytes": packed.len(),
                    "sha256": sha256(&packed),
                })
            );
        }
        Command::Singular { system, output } => {
            let system = System::parse(&system)?;
            let clock = std::time::Instant::now();
            let parsed = ParsedSystem::load(system, &format!("pp_hj_qcd_singular_{}", system.name().replace('-', "_")))?;
            let parse_seconds = clock.elapsed().as_secs_f64();
            let document = pp_hj::masters::singular::derive(&parsed)?;
            let text = document.to_json()?;
            eprintln!(
                "{}: {} factors ({} from denominators), fingerprint {}, parse {:.1} s, derive {:.1} s",
                system,
                document.factors.len(),
                document.factors.iter().filter(|f| f.denominator_entries > 0).count(),
                document.fingerprint(),
                parse_seconds,
                clock.elapsed().as_secs_f64() - parse_seconds
            );
            match output {
                Some(path) => std::fs::write(path, text)?,
                None => print!("{text}"),
            }
        }
        Command::Integrability {
            system,
            points,
            bits,
            step,
            seed,
            point,
        } => {
            let system = System::parse(&system)?;
            let start = std::time::Instant::now();
            let parsed = ParsedSystem::load(system, "pp_hj_qcd_check")?;
            eprintln!("parsed {} in {:.1} s", system, start.elapsed().as_secs_f64());
            for text in &point {
                let values: Vec<Rational> = text
                    .split(',')
                    .map(pp_hj::cache::parse_rational)
                    .collect::<pp_hj::Result<_>>()?;
                let exact: [Rational; 3] = values
                    .try_into()
                    .map_err(|_| pp_hj::Error::InvalidInput(format!("point '{text}' needs pp4,s,t")))?;
                let report = systems::check_integrability(&parsed, &exact, bits, step)?;
                let mut value = serde_json::to_value(&report).expect("JSON");
                value["peak_rss_mb"] = serde_json::json!(peak_rss_mb());
                println!("{value}");
            }
            let points = if point.is_empty() { points } else { 0 };
            let mut random = Random(seed);
            let mut done = 0;
            let mut attempts = 0;
            while done < points && attempts < 100 * points {
                attempts += 1;
                // Generic real points of every sign pattern of the plugin's region and around it.
                let point = [
                    random.rational(-3, 30),
                    random.rational(-40, 40),
                    random.rational(-40, 40),
                ];
                match systems::check_integrability(&parsed, &point, bits, step) {
                    Ok(report) => {
                        let mut value = serde_json::to_value(&report).expect("JSON");
                        value["peak_rss_mb"] = serde_json::json!(peak_rss_mb());
                        println!("{value}");
                        done += 1;
                    }
                    Err(pp_hj::Error::Kinematics(message)) => eprintln!("skipped point: {message}"),
                    Err(error) => return Err(error),
                }
            }
        }
        Command::Transport {
            system,
            source,
            target,
            digits,
            guard,
            order,
            refine,
            fix_pp4,
        } => {
            use pp_hj::masters::grid;
            use pp_hj::masters::transport::{self, GeneralRoute};
            let system = System::parse(&system)?;
            let read = |path: &PathBuf| -> pp_hj::Result<grid::GridRecord> {
                grid::parse_record(&std::fs::read(path)?)
            };
            let (from, to) = (read(&source)?, read(&target)?);
            let (a, b) = (from.one_mass_point()?, to.one_mass_point()?);
            // The exact segment test first: a segment that meets the singular set is
            // refused before the route is built.
            let clock = std::time::Instant::now();
            pp_hj::masters::singular::SingularSet::of(system)?
                .check_segment(&a, &b)
                .map_err(pp_hj::Error::from)?;
            eprintln!("segment admitted by the singular set ({:.3} s)", clock.elapsed().as_secs_f64());
            let clock = std::time::Instant::now();
            let route = if fix_pp4 {
                GeneralRoute::at_mass_ratio(system, &a[0])?
            } else {
                GeneralRoute::new(system)?
            };
            let load_seconds = clock.elapsed().as_secs_f64();
            let bits = 400;
            let reference = transport::grid_values(&to, bits);
            let start = transport::grid_values(&from, bits);
            let compare_precision = pp_hj::rustflow::Precision { bits };
            let context = pp_hj::rustflow::RunContext::default();
            let mut profiles = Vec::new();
            let settings = if refine {
                vec![(digits, guard, order), (digits + 10, guard + 5, order + 20)]
            } else {
                vec![(digits, guard, order)]
            };
            let mut results = Vec::new();
            for (digits, guard, order) in settings {
                let flow = pp_hj::rustflow::FlowOptions {
                    digits,
                    guard_digits: guard,
                    series_order: order,
                    ..Default::default()
                };
                let progress = |stage: &str, seconds: f64| {
                    eprintln!(
                        "[{digits}+{guard} digits, order {order}] {stage}: {seconds:.2} s, peak RSS {:.0} MB",
                        peak_rss_mb().unwrap_or(0.0)
                    );
                };
                let (compiled, seconds) = route.compile_segment(&a, &b, &flow, &context, &progress)?;
                let result = route.transport_compiled(&compiled, &start, &flow, &context, seconds)?;
                progress("transport", result.seconds.transport);
                let agreement = transport::agreement(&result.values, &reference, compare_precision);
                profiles.push(serde_json::json!({
                    "digits": digits,
                    "guard_digits": guard,
                    "series_order": order,
                    "bits": result.bits,
                    "seconds": result.seconds,
                    "seconds_total": result.seconds.total(),
                    "steps": format!("{:?}", result.diagnostics),
                    "agreement_with_stored": agreement,
                    "peak_rss_mb_after": peak_rss_mb(),
                }));
                results.push(result.values);
            }
            let internal = (results.len() == 2)
                .then(|| transport::agreement(&results[0], &results[1], compare_precision));
            println!(
                "{}",
                serde_json::to_string_pretty(&serde_json::json!({
                    "system": system.name(),
                    "fixed_pp4": fix_pp4,
                    "source_point": a.iter().map(|v| v.to_string()).collect::<Vec<_>>(),
                    "target_point": b.iter().map(|v| v.to_string()).collect::<Vec<_>>(),
                    "load_seconds": load_seconds,
                    "profiles": profiles,
                    "profile_agreement": internal,
                    "source_vs_target": transport::agreement(&start, &reference, compare_precision),
                    "peak_rss_mb": peak_rss_mb(),
                }))
                .expect("JSON")
            );
        }
        Command::Euler {
            export,
            weight,
            points,
            bits,
        } => {
            let value: serde_json::Value = serde_json::from_slice(&std::fs::read(&export)?)
                .map_err(|e| pp_hj::Error::InvalidInput(format!("{}: {e}", export.display())))?;
            let variables: Vec<String> = value["variables"]
                .as_array()
                .map(|a| a.iter().filter_map(|v| v.as_str().map(str::to_owned)).collect())
                .unwrap_or_default();
            let mut random = Random(7);
            let precision = pp_hj::rustflow::Precision { bits };
            for _ in 0..points {
                let point: BTreeMap<String, Rational> = variables
                    .iter()
                    .map(|name| (name.clone(), random.rational(-40, 40)))
                    .collect();
                let (matrices, coordinates) = match systems::evaluate_export(
                    &value,
                    &point,
                    bits,
                    "pp_hj_qcd_euler",
                ) {
                    Ok(result) => result,
                    Err(pp_hj::Error::Kinematics(message)) => {
                        eprintln!("skipped point: {message}");
                        continue;
                    }
                    Err(error) => return Err(error),
                };
                let report = systems::check_euler_identity(&matrices, &coordinates, precision, |k, i, j| {
                    if k == 1 && i == j { -weight } else { 0 }
                });
                println!(
                    "{}",
                    serde_json::json!({
                        "system": value["system"],
                        "point": point.iter().map(|(k, v)| (k.clone(), v.to_string())).collect::<BTreeMap<_, _>>(),
                        "expected": format!("sum_v v A_v = -{weight} eps 1"),
                        "report": report,
                    })
                );
            }
        }
    }
    Ok(())
}

fn main() -> ExitCode {
    match run(Cli::parse()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("pp_hj_qcd_systems: {error}");
            ExitCode::FAILURE
        }
    }
}
