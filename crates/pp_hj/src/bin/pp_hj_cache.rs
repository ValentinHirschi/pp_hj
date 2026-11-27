//! `pp_hj_cache`: create, inspect, combine and check point-bank files.
//!
//! The file format is described in `docs/cache-format.md`; the operations are those of
//! [`pp_hj::cache`].

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Instant;

use clap::{Parser, Subcommand};
use pp_hj::cache::legacy::{self, LegacyOptions, boson_of};
use pp_hj::cache::thin::{self, Quantiles, ThinOptions};
use pp_hj::cache::{
    self, BankStats, FAMILIES, FILE_EXTENSION, PointBank, Query, family_name, format_rational,
    json, parse_family, parse_rational,
};
use pp_hj::ew::{BoundarySource, Family};
use pp_hj::symbolica::domains::rational::Rational;
use pp_hj::{Error, Result};
use sha2::Digest;

#[derive(Parser)]
#[command(
    name = "pp_hj_cache",
    version,
    about = "Create, inspect, combine and check pp_hj point banks (portable boundary-value caches)"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Convert a boundary grid of the old Mathematica implementation into a bank file.
    ConvertLegacy {
        /// Family of the grid: planar (Planar_EW1) or nonplanar (NP_EW1).
        #[arg(long)]
        family: String,
        /// Directory of the family, containing BClist/ and Exists/. It is only read.
        #[arg(long)]
        grid: PathBuf,
        /// Inventory `{s,t,b} -> "hash"` of the grid files; without it, every BClist file
        /// of the directory is converted.
        #[arg(long)]
        inventory: Option<PathBuf>,
        /// Bank file to write.
        #[arg(long)]
        output: PathBuf,
        /// Binary digits kept below the stored error estimate of each record.
        #[arg(long, default_value_t = 24)]
        guard_bits: u32,
        /// Upper limit of the verified digits claimed for a record.
        #[arg(long, default_value_t = 24)]
        digits_cap: u32,
        /// Worker threads.
        #[arg(long, default_value_t = 16)]
        threads: usize,
        /// Write the conversion report as JSON to this file.
        #[arg(long)]
        report: Option<PathBuf>,
    },
    /// Describe bank files: family, counts per boson and chamber, accuracy, sizes.
    Info {
        /// Bank files.
        #[arg(required = true)]
        files: Vec<PathBuf>,
        /// Print JSON instead of text.
        #[arg(long)]
        json: bool,
    },
    /// Merge bank files into new files (one per family), keeping the more accurate record
    /// at equal points.
    Merge {
        /// Bank files to merge.
        #[arg(required = true)]
        inputs: Vec<PathBuf>,
        /// Output file; allowed when all inputs belong to one family.
        #[arg(long, conflicts_with = "output_dir")]
        output: Option<PathBuf>,
        /// Output directory; writes `<prefix><family>.pphj` for every family present.
        #[arg(long)]
        output_dir: Option<PathBuf>,
        /// File name prefix used with --output-dir.
        #[arg(long, default_value = "")]
        prefix: String,
    },
    /// Append to an existing bank file the records of other files that it lacks or holds
    /// less accurately. Existing content is not rewritten.
    Append {
        /// The bank file to extend (created if missing).
        #[arg(long)]
        to: PathBuf,
        /// Family of the target file; needed only when it does not exist yet and the
        /// inputs hold both families.
        #[arg(long)]
        family: Option<String>,
        /// Bank files providing the records.
        #[arg(required = true)]
        inputs: Vec<PathBuf>,
    },
    /// Select a well-spread subset of complete crossing groups (farthest-point sampling in
    /// (ln|t|, ln|u|)) and write one file per family.
    Thin {
        /// Bank files to thin (give both families to select the same physical points in
        /// both).
        #[arg(long, required = true, num_args = 1..)]
        input: Vec<PathBuf>,
        /// Bank files whose records are all kept: their points are selected first and
        /// their records are merged over the selection.
        #[arg(long, num_args = 1..)]
        seeds: Vec<PathBuf>,
        /// Largest total size in bytes of all output files together.
        #[arg(long)]
        max_bytes: Option<u64>,
        /// Largest number of crossing groups to keep.
        #[arg(long)]
        max_groups: Option<usize>,
        /// Stop when every group is within this distance in (ln|t|, ln|u|) of a kept one.
        #[arg(long)]
        radius: Option<f64>,
        /// Output directory; writes `<prefix><family>.pphj`.
        #[arg(long)]
        output_dir: PathBuf,
        /// File name prefix.
        #[arg(long, default_value = "")]
        prefix: String,
        /// Worker threads for the coverage statistics.
        #[arg(long, default_value_t = 16)]
        threads: usize,
        /// Write selection and coverage statistics as JSON to this file.
        #[arg(long)]
        report: Option<PathBuf>,
        /// Write a manifest of the output files (sizes, checksums, selection rule,
        /// coverage) as JSON to this file.
        #[arg(long)]
        manifest: Option<PathBuf>,
    },
    /// Measure how well a thinned bank covers a full one.
    Coverage {
        /// Files of the full bank.
        #[arg(long, required = true, num_args = 1..)]
        full: Vec<PathBuf>,
        /// Files of the thinned bank.
        #[arg(long, required = true, num_args = 1..)]
        thinned: Vec<PathBuf>,
        /// Worker threads.
        #[arg(long, default_value_t = 16)]
        threads: usize,
        /// Write the statistics as JSON to this file.
        #[arg(long)]
        report: Option<PathBuf>,
    },
    /// Export the records of bank files as a JSON seed bundle.
    ExportJson {
        /// Bank files.
        #[arg(required = true)]
        inputs: Vec<PathBuf>,
        /// Bundle to write; gzip-compressed when the name ends in .gz.
        #[arg(long)]
        output: PathBuf,
        /// Also write a manifest (checksum, fingerprints) to this file.
        #[arg(long)]
        manifest: Option<PathBuf>,
        /// Text for the origin field of the bundle.
        #[arg(long, default_value = "Exported from a pp_hj point bank")]
        description: String,
    },
    /// Import a JSON seed bundle into bank files (one per family).
    ImportJson {
        /// The bundle (.json or .json.gz).
        bundle: PathBuf,
        /// Check the bundle against this manifest first.
        #[arg(long)]
        manifest: Option<PathBuf>,
        /// Output directory; writes or extends `<prefix><family>.pphj`.
        #[arg(long)]
        output_dir: PathBuf,
        /// File name prefix.
        #[arg(long, default_value = "seeds_")]
        prefix: String,
        /// Append to existing files instead of replacing them.
        #[arg(long)]
        append: bool,
    },
    /// Check bank files completely: checksums, index, and that every record decodes and
    /// satisfies its accuracy claim.
    Verify {
        /// Bank files.
        #[arg(required = true)]
        files: Vec<PathBuf>,
        /// Only check checksums and the index; do not decode the records.
        #[arg(long)]
        shallow: bool,
    },
    /// Salvage the complete records of a file without a valid footer into a new file.
    Recover {
        /// The damaged file.
        input: PathBuf,
        /// The file to write.
        #[arg(long)]
        output: PathBuf,
    },
    /// List the records nearest to a point.
    Nearest {
        /// Bank files.
        #[arg(required = true)]
        files: Vec<PathBuf>,
        /// The point as exact rationals `s,t,b` in units of mV^2 (use --point=... when s is
        /// negative).
        #[arg(long)]
        point: String,
        /// Restrict to one family.
        #[arg(long)]
        family: Option<String>,
        /// Number of records to list.
        #[arg(long, default_value_t = 4)]
        limit: usize,
    },
    /// Time loading and nearest-neighbour queries.
    Bench {
        /// Bank files.
        #[arg(required = true)]
        files: Vec<PathBuf>,
        /// Number of queries per family.
        #[arg(long, default_value_t = 1000)]
        queries: usize,
        /// Records requested per query.
        #[arg(long, default_value_t = 4)]
        limit: usize,
    },
}

fn main() -> ExitCode {
    match run(Cli::parse().command) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error}");
            ExitCode::FAILURE
        }
    }
}

fn pool(threads: usize) -> Result<rayon::ThreadPool> {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()
        .map_err(|error| Error::InvalidInput(format!("cannot start worker threads: {error}")))
}

fn write_json(path: &Path, value: &serde_json::Value) -> Result<()> {
    let mut text = serde_json::to_string_pretty(value)
        .map_err(|error| Error::Io(std::io::Error::other(error)))?;
    text.push('\n');
    std::fs::write(path, text)?;
    Ok(())
}

fn load_all(files: &[PathBuf]) -> Result<PointBank> {
    let bank = PointBank::new();
    for file in files {
        bank.load(file)?;
    }
    Ok(bank)
}

fn boson_label(b: &Rational) -> String {
    match boson_of(b) {
        Some(name) => format!("{name} (b = {})", format_rational(b)),
        None => format!("b = {}", format_rational(b)),
    }
}

fn family_path(directory: &Path, prefix: &str, family: Family) -> PathBuf {
    directory.join(format!("{prefix}{}.{FILE_EXTENSION}", family_name(family)))
}

/// Save every non-empty family of `bank` to `<directory>/<prefix><family>.pphj`.
fn save_families(bank: &PointBank, directory: &Path, prefix: &str) -> Result<Vec<(PathBuf, u64)>> {
    std::fs::create_dir_all(directory)?;
    let mut written = Vec::new();
    for family in FAMILIES {
        if bank.len(family) == 0 {
            continue;
        }
        let path = family_path(directory, prefix, family);
        let report = bank.save(family, &path)?;
        println!(
            "wrote {}: {} records, {} bytes",
            path.display(),
            report.records,
            report.file_bytes
        );
        written.push((path, report.file_bytes));
    }
    Ok(written)
}

fn stats_json(stats: &BankStats) -> serde_json::Value {
    let chambers: Vec<serde_json::Value> = stats
        .by_b_and_chamber
        .iter()
        .map(|((b, chamber), count)| {
            serde_json::json!({
                "b": format_rational(b),
                "boson": boson_of(b),
                "chamber": chamber.to_string(),
                "physical": chamber.is_physical(),
                "records": count,
            })
        })
        .collect();
    serde_json::json!({
        "family": family_name(stats.family),
        "records": stats.records,
        "stored_bytes": stats.stored_bytes,
        "by_boson_and_chamber": chambers,
        "by_verified_digits": stats.by_verified_digits.iter().map(|(k, v)| (k.to_string(), *v)).collect::<BTreeMap<_, _>>(),
        "by_bits": stats.by_bits.iter().map(|(k, v)| (k.to_string(), *v)).collect::<BTreeMap<_, _>>(),
        "by_provenance": stats.by_provenance,
    })
}

fn print_stats(stats: &BankStats) {
    println!(
        "  {} records, {} bytes of encoded records ({:.0} bytes per record)",
        stats.records,
        stats.stored_bytes,
        if stats.records == 0 {
            0.0
        } else {
            stats.stored_bytes as f64 / stats.records as f64
        }
    );
    println!("  records per boson and chamber:");
    for ((b, chamber), count) in &stats.by_b_and_chamber {
        println!(
            "    {:<28} {:<34} {:>7}{}",
            boson_label(b),
            chamber.to_string(),
            count,
            if chamber.is_physical() {
                ""
            } else {
                "  (not a physical chamber)"
            }
        );
    }
    println!(
        "  records per verified digits: {:?}",
        stats.by_verified_digits
    );
    println!(
        "  records per stored precision in bits: {:?}",
        stats.by_bits
    );
    println!("  records per provenance:");
    for (text, count) in &stats.by_provenance {
        println!("    {count:>7}  {text}");
    }
}

fn quantiles_json(q: &Quantiles) -> serde_json::Value {
    serde_json::json!({
        "count": q.count, "min": q.min, "median": q.median, "p90": q.p90, "p99": q.p99,
        "max": q.max, "mean": q.mean,
    })
}

fn coverage_json(report: &thin::CoverageReport) -> serde_json::Value {
    serde_json::json!({
        "groups": report.groups,
        "retained_groups": report.retained_groups,
        "uncovered_groups": report.uncovered_groups,
        "log_distance": quantiles_json(&report.log_distance),
        "worst_factor": report.worst_factor,
        "chambers": report.chambers.iter().map(|c| serde_json::json!({
            "family": family_name(c.family),
            "b": format_rational(&c.b),
            "boson": boson_of(&c.b),
            "chamber": c.chamber.to_string(),
            "records": c.records,
            "retained": c.retained,
            "distance": quantiles_json(&c.distance),
            "relative_distance": quantiles_json(&c.relative_distance),
        })).collect::<Vec<_>>(),
    })
}

fn print_coverage(report: &thin::CoverageReport) {
    println!(
        "crossing groups: {} of {} retained; {} groups in cells without a retained group",
        report.retained_groups, report.groups, report.uncovered_groups
    );
    let q = &report.log_distance;
    println!(
        "distance in (ln|t|, ln|u|) from each group to the nearest retained group of its cell:\n  median {:.3}, 90% {:.3}, 99% {:.3}, max {:.3}, mean {:.3} (worst factor in |t| or |u|: {:.2})",
        q.median, q.p90, q.p99, q.max, q.mean, report.worst_factor
    );
    println!(
        "Euclidean distance in (s, t, b) from each record to the nearest retained record of the same boson and chamber:"
    );
    println!(
        "  {:<10} {:<4} {:<34} {:>7} {:>8} {:>10} {:>10} {:>10} {:>10} {:>9} {:>9}",
        "family",
        "V",
        "chamber",
        "records",
        "retained",
        "median",
        "90%",
        "99%",
        "max",
        "rel.med",
        "rel.max"
    );
    for c in &report.chambers {
        println!(
            "  {:<10} {:<4} {:<34} {:>7} {:>8} {:>10.4} {:>10.4} {:>10.4} {:>10.4} {:>9.4} {:>9.4}",
            family_name(c.family),
            boson_of(&c.b).unwrap_or("-"),
            c.chamber.to_string(),
            c.records,
            c.retained,
            c.distance.median,
            c.distance.p90,
            c.distance.p99,
            c.distance.max,
            c.relative_distance.median,
            c.relative_distance.max
        );
    }
}

fn parse_point(text: &str) -> Result<[Rational; 3]> {
    let parts: Vec<Rational> = text
        .split(',')
        .map(|part| parse_rational(part.trim()))
        .collect::<Result<_>>()?;
    <[Rational; 3]>::try_from(parts)
        .map_err(|_| Error::InvalidInput("a point needs three coordinates s,t,b".into()))
}

fn run(command: Command) -> Result<()> {
    match command {
        Command::ConvertLegacy {
            family,
            grid,
            inventory,
            output,
            guard_bits,
            digits_cap,
            threads,
            report,
        } => {
            let family = parse_family(&family)?;
            let options = LegacyOptions {
                guard_bits,
                digits_cap,
            };
            let bank = PointBank::new();
            let started = Instant::now();
            let conversion = pool(threads)?.install(|| {
                legacy::convert_grid(family, &grid, inventory.as_deref(), &options, &bank)
            })?;
            let convert_seconds = started.elapsed().as_secs_f64();
            let saved = bank.save(family, &output)?;
            println!(
                "{}: {} grid files, {} converted, {} skipped, in {:.1} s",
                legacy::legacy_family_name(family),
                conversion.files,
                conversion.converted,
                conversion.skipped.len(),
                convert_seconds
            );
            for (listing, count) in &conversion.by_listing {
                println!("  {listing:?}: {count}");
            }
            for (file, reason) in &conversion.skipped {
                println!("  skipped {file}: {reason}");
            }
            for (list, points) in &conversion.exists_points {
                println!(
                    "  Exists list {list}: {points} points, {} glued lines",
                    conversion.glued_lines.get(list).copied().unwrap_or(0)
                );
            }
            println!(
                "  points listed in Exists without a converted file: {}",
                conversion.listed_without_file.len()
            );
            println!(
                "  grid files not in the inventory: {}",
                conversion.files_not_in_inventory.len()
            );
            println!(
                "  delta range {:e} .. {:e}; largest |part| {:e}; precision histogram {:?}",
                conversion.delta_range.0,
                conversion.delta_range.1,
                conversion.largest_part,
                conversion.by_bits
            );
            println!(
                "wrote {}: {} records, {} bytes",
                output.display(),
                saved.records,
                saved.file_bytes
            );
            if let Some(path) = report {
                write_json(
                    &path,
                    &serde_json::json!({
                        "family": family_name(family),
                        "grid": grid.display().to_string(),
                        "inventory": inventory.as_ref().map(|p| p.display().to_string()),
                        "guard_bits": guard_bits,
                        "digits_cap": digits_cap,
                        "files": conversion.files,
                        "converted": conversion.converted,
                        "by_listing": conversion.by_listing.iter().map(|(k, v)| (format!("{k:?}"), *v)).collect::<BTreeMap<_, _>>(),
                        "skipped": conversion.skipped,
                        "exists_points": conversion.exists_points,
                        "glued_lines": conversion.glued_lines,
                        "listed_without_file": conversion.listed_without_file.iter().map(|p| p.iter().map(format_rational).collect::<Vec<_>>()).collect::<Vec<_>>(),
                        "files_not_in_inventory": conversion.files_not_in_inventory,
                        "delta_min": conversion.delta_range.0,
                        "delta_max": conversion.delta_range.1,
                        "largest_part": conversion.largest_part,
                        "by_bits": conversion.by_bits.iter().map(|(k, v)| (k.to_string(), *v)).collect::<BTreeMap<_, _>>(),
                        "insert_outcomes": { "added": conversion.outcomes.0, "replaced": conversion.outcomes.1, "kept": conversion.outcomes.2 },
                        "convert_seconds": convert_seconds,
                        "output": output.display().to_string(),
                        "output_records": saved.records,
                        "output_bytes": saved.file_bytes,
                        "stats": stats_json(&bank.stats(family)),
                    }),
                )?;
            }
            Ok(())
        }
        Command::Info { files, json } => {
            let mut documents = Vec::new();
            for file in &files {
                let bank = PointBank::new();
                let started = Instant::now();
                let load = bank.load(file)?;
                let load_seconds = started.elapsed().as_secs_f64();
                let stats = bank.stats(load.family);
                if json {
                    documents.push(serde_json::json!({
                        "file": file.display().to_string(),
                        "schema_version": cache::SCHEMA_VERSION,
                        "fingerprint": cache::fingerprint(load.family),
                        "file_bytes": load.file_bytes,
                        "record_frames": load.records_in_file,
                        "load_seconds": load_seconds,
                        "stats": stats_json(&stats),
                    }));
                } else {
                    println!("{}", file.display());
                    println!(
                        "  family {} (schema version {}, fingerprint {})",
                        family_name(load.family),
                        cache::SCHEMA_VERSION,
                        cache::fingerprint(load.family)
                    );
                    println!(
                        "  {} bytes, {} record frames, index loaded in {:.1} ms",
                        load.file_bytes,
                        load.records_in_file,
                        1.0e3 * load_seconds
                    );
                    print_stats(&stats);
                }
            }
            if json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&documents)
                        .map_err(|error| Error::Io(std::io::Error::other(error)))?
                );
            }
            Ok(())
        }
        Command::Merge {
            inputs,
            output,
            output_dir,
            prefix,
        } => {
            let bank = PointBank::new();
            for input in &inputs {
                let report = bank.load(input)?;
                println!(
                    "{}: {} added, {} replaced, {} not better",
                    input.display(),
                    report.added,
                    report.replaced,
                    report.kept
                );
            }
            match (output, output_dir) {
                (Some(path), _) => {
                    let present: Vec<Family> =
                        FAMILIES.into_iter().filter(|&f| bank.len(f) > 0).collect();
                    let [family] = present[..] else {
                        return Err(Error::InvalidInput(
                            "--output needs inputs of exactly one family; use --output-dir".into(),
                        ));
                    };
                    let report = bank.save(family, &path)?;
                    println!(
                        "wrote {}: {} records, {} bytes",
                        path.display(),
                        report.records,
                        report.file_bytes
                    );
                }
                (None, Some(directory)) => {
                    save_families(&bank, &directory, &prefix)?;
                }
                (None, None) => {
                    return Err(Error::InvalidInput("give --output or --output-dir".into()));
                }
            }
            Ok(())
        }
        Command::Append { to, family, inputs } => {
            let bank = load_all(&inputs)?;
            let family = match family {
                Some(name) => parse_family(&name)?,
                None if to.is_file() && std::fs::metadata(&to)?.len() > 0 => {
                    PointBank::verify_file(&to, false)?.family
                }
                None => {
                    let present: Vec<Family> =
                        FAMILIES.into_iter().filter(|&f| bank.len(f) > 0).collect();
                    let [family] = present[..] else {
                        return Err(Error::InvalidInput(
                            "the inputs hold both families; say which with --family".into(),
                        ));
                    };
                    family
                }
            };
            let report = bank.append(family, &to)?;
            println!(
                "{}: appended {} records; the file now has {} record frames and {} bytes",
                to.display(),
                report.appended,
                report.records_in_file,
                report.file_bytes
            );
            Ok(())
        }
        Command::Thin {
            input,
            seeds,
            max_bytes,
            max_groups,
            radius,
            output_dir,
            prefix,
            threads,
            report,
            manifest,
        } => {
            let bank = load_all(&input)?;
            let seed_bank = load_all(&seeds)?;
            let mut forced_points = Vec::new();
            let mut seed_bytes = 0u64;
            for family in FAMILIES {
                let infos = seed_bank.infos(family);
                if !infos.is_empty() {
                    seed_bytes += PointBank::file_size_estimate(&infos);
                }
                forced_points.extend(infos.into_iter().map(|info| info.point));
            }
            let options = ThinOptions {
                max_groups,
                max_bytes: max_bytes.map(|limit| limit.saturating_sub(seed_bytes)),
                radius,
                forced_points,
            };
            let plan = thin::plan(&bank, &options)?;
            println!(
                "{} complete crossing groups in {} cells ({} incomplete groups are never selected); selected {} ({} forced by seeds)",
                plan.complete_groups,
                plan.cells,
                plan.incomplete_groups,
                plan.selected.len(),
                plan.forced_groups
            );
            println!(
                "covering radius in (ln|t|, ln|u|) after the selection: {:.3}",
                plan.covering_radius
                    .last()
                    .copied()
                    .unwrap_or(f64::INFINITY)
            );
            let thinned = thin::apply(&bank, &plan)?;
            let merged = thinned.extend(&seed_bank)?;
            println!(
                "seed records: {} added, {} replaced a selected record, {} not better",
                merged.added, merged.replaced, merged.kept
            );
            let written = save_families(&thinned, &output_dir, &prefix)?;
            let total: u64 = written.iter().map(|(_, bytes)| bytes).sum();
            println!("total size {total} bytes");
            if max_bytes.is_some_and(|limit| total > limit) {
                return Err(Error::InvalidInput(format!(
                    "the output ({total} bytes) exceeds --max-bytes"
                )));
            }
            let coverage = pool(threads)?.install(|| thin::coverage(&bank, &thinned));
            print_coverage(&coverage);
            if let Some(path) = manifest {
                let name = |path: &PathBuf| {
                    path.file_name()
                        .map(|name| name.to_string_lossy().into_owned())
                        .unwrap_or_default()
                };
                let mut files = Vec::new();
                for (file, bytes) in &written {
                    let content = std::fs::read(file)?;
                    let family = PointBank::verify_file(file, false)?.family;
                    files.push(serde_json::json!({
                        "file": name(file),
                        "family": family_name(family),
                        "fingerprint": cache::fingerprint(family),
                        "bytes": bytes,
                        "records": thinned.len(family),
                        "blake3": blake3::hash(&content).to_hex().to_string(),
                        "sha256": sha2::Sha256::digest(&content).iter().map(|byte| format!("{byte:02x}")).collect::<String>(),
                    }));
                }
                write_json(
                    &path,
                    &serde_json::json!({
                        "schema": "pp_hj-point-bank-manifest-v1",
                        "format_version": cache::SCHEMA_VERSION,
                        "files": files,
                        "total_bytes": total,
                        "sources": input.iter().map(name).collect::<Vec<_>>(),
                        "source_records": { "planar": bank.len(Family::Planar), "nonplanar": bank.len(Family::Nonplanar) },
                        "seeds": seeds.iter().map(name).collect::<Vec<_>>(),
                        "seed_records": { "planar": seed_bank.len(Family::Planar), "nonplanar": seed_bank.len(Family::Nonplanar) },
                        "selection": {
                            "rule": "farthest-point sampling of complete crossing groups in (ln|t|, ln|u|), separately in each cell (b, sign(4-b+u), sign(4-b+t)); seed groups first; records outside the physical chambers kept",
                            "max_bytes": max_bytes,
                            "max_groups": max_groups,
                            "radius": radius,
                            "complete_groups": plan.complete_groups,
                            "incomplete_groups": plan.incomplete_groups,
                            "cells": plan.cells,
                            "selected_groups": plan.selected.len(),
                            "forced_groups": plan.forced_groups,
                        },
                        "covering_radius": coverage.log_distance.max,
                        "worst_factor": coverage.worst_factor,
                        "log_distance": quantiles_json(&coverage.log_distance),
                        "chambers": coverage_json(&coverage)["chambers"],
                    }),
                )?;
            }
            if let Some(path) = report {
                write_json(
                    &path,
                    &serde_json::json!({
                        "inputs": input.iter().map(|p| p.display().to_string()).collect::<Vec<_>>(),
                        "seeds": seeds.iter().map(|p| p.display().to_string()).collect::<Vec<_>>(),
                        "max_bytes": max_bytes,
                        "max_groups": max_groups,
                        "radius": radius,
                        "complete_groups": plan.complete_groups,
                        "incomplete_groups": plan.incomplete_groups,
                        "cells": plan.cells,
                        "selected_groups": plan.selected.len(),
                        "forced_groups": plan.forced_groups,
                        "covering_radius": plan.covering_radius.last(),
                        "covering_radius_history": plan.covering_radius.iter().map(|r| if r.is_finite() { serde_json::json!(r) } else { serde_json::Value::Null }).collect::<Vec<_>>(),
                        "selected": plan.selected.iter().map(|g| serde_json::json!({
                            "b": format_rational(&g.b), "s": format_rational(&g.s),
                            "t": format_rational(&g.t), "u": format_rational(&g.u),
                        })).collect::<Vec<_>>(),
                        "outputs": written.iter().map(|(p, bytes)| serde_json::json!({"file": p.display().to_string(), "bytes": bytes})).collect::<Vec<_>>(),
                        "total_bytes": total,
                        "stats": FAMILIES.iter().filter(|&&f| thinned.len(f) > 0).map(|&f| stats_json(&thinned.stats(f))).collect::<Vec<_>>(),
                        "coverage": coverage_json(&coverage),
                    }),
                )?;
            }
            Ok(())
        }
        Command::Coverage {
            full,
            thinned,
            threads,
            report,
        } => {
            let full = load_all(&full)?;
            let thinned = load_all(&thinned)?;
            let coverage = pool(threads)?.install(|| thin::coverage(&full, &thinned));
            print_coverage(&coverage);
            if let Some(path) = report {
                write_json(&path, &coverage_json(&coverage))?;
            }
            Ok(())
        }
        Command::ExportJson {
            inputs,
            output,
            manifest,
            description,
        } => {
            let bank = load_all(&inputs)?;
            let records = FAMILIES.into_iter().flat_map(|family| {
                let bank = &bank;
                bank.infos(family).into_iter().map(move |info| {
                    bank.record(&info)?.ok_or_else(|| {
                        Error::Cache("a record disappeared during the export".into())
                    })
                })
            });
            let summary =
                json::write_bundle_file(&output, records, &description, manifest.as_deref())?;
            println!(
                "wrote {}: {} records, {} complex coefficients",
                output.display(),
                summary.records,
                summary.complex_coefficients
            );
            Ok(())
        }
        Command::ImportJson {
            bundle,
            manifest,
            output_dir,
            prefix,
            append,
        } => {
            if let Some(manifest) = &manifest {
                json::check_manifest(manifest, &bundle)?;
            }
            let bank = PointBank::new();
            let records = json::read_bundle_file(&bundle)?;
            for record in &records {
                bank.insert_record(record)?;
            }
            println!("{}: {} records", bundle.display(), records.len());
            if append {
                std::fs::create_dir_all(&output_dir)?;
                for family in FAMILIES {
                    if bank.len(family) == 0 {
                        continue;
                    }
                    let path = family_path(&output_dir, &prefix, family);
                    let report = bank.append(family, &path)?;
                    println!(
                        "{}: appended {} records ({} bytes)",
                        path.display(),
                        report.appended,
                        report.file_bytes
                    );
                }
            } else {
                save_families(&bank, &output_dir, &prefix)?;
            }
            Ok(())
        }
        Command::Verify { files, shallow } => {
            for file in &files {
                let started = Instant::now();
                let report = PointBank::verify_file(file, !shallow)?;
                println!(
                    "{}: ok ({}, {} record frames, {} distinct points, {} provenance texts, {} bytes, {} check in {:.2} s)",
                    file.display(),
                    family_name(report.family),
                    report.record_frames,
                    report.live_records,
                    report.provenance_texts,
                    report.file_bytes,
                    if report.deep { "full" } else { "shallow" },
                    started.elapsed().as_secs_f64()
                );
            }
            Ok(())
        }
        Command::Recover { input, output } => {
            let bank = PointBank::new();
            let report = bank.recover(&input)?;
            match &report.damage {
                Some(damage) => println!("{}: scan stopped early: {damage}", input.display()),
                None => println!("{}: all frames are intact", input.display()),
            }
            let saved = bank.save(report.family, &output)?;
            println!(
                "wrote {}: {} records, {} bytes",
                output.display(),
                saved.records,
                saved.file_bytes
            );
            Ok(())
        }
        Command::Nearest {
            files,
            point,
            family,
            limit,
        } => {
            let bank = load_all(&files)?;
            let target = parse_point(&point)?;
            let families = match family {
                Some(name) => vec![parse_family(&name)?],
                None => FAMILIES.into_iter().filter(|&f| bank.len(f) > 0).collect(),
            };
            for family in families {
                println!(
                    "{}: chamber {}",
                    family_name(family),
                    cache::Chamber::of(family, &target)
                );
                for (distance2, info) in bank.nearest_info(family, &target, &Query::nearest(limit))
                {
                    println!(
                        "  distance {:.6e}  s = {}  t = {}  b = {}  digits {}  bits {}  {} bytes",
                        distance2.to_f64().sqrt(),
                        format_rational(&info.point[0]),
                        format_rational(&info.point[1]),
                        format_rational(&info.point[2]),
                        info.verified_digits,
                        info.bits,
                        info.stored_bytes
                    );
                }
            }
            Ok(())
        }
        Command::Bench {
            files,
            queries,
            limit,
        } => {
            for file in &files {
                let started = Instant::now();
                let bank = PointBank::open(file)?;
                let lazy = started.elapsed().as_secs_f64();
                let started = Instant::now();
                let eager = PointBank::new();
                let load = eager.load_eager(file)?;
                let eager_seconds = started.elapsed().as_secs_f64();
                let family = load.family;
                println!(
                    "{}: {} records; lazy load {:.1} ms; eager load (all payloads read and checked) {:.2} s",
                    file.display(),
                    bank.len(family),
                    1.0e3 * lazy,
                    eager_seconds
                );
                let infos = bank.infos(family);
                if infos.is_empty() || queries == 0 {
                    continue;
                }
                // Targets: stored points displaced by a few per mille, which keeps them in
                // the chamber of the point for all but a negligible fraction.
                let step = (infos.len() / queries).max(1);
                let targets: Vec<[Rational; 3]> = (0..queries)
                    .map(|k| {
                        let point = &infos[(k * step) % infos.len()].point;
                        let shift = |x: &Rational, per_mille: i64| {
                            x * &Rational::from((1000 + per_mille, 1000i64))
                        };
                        [
                            shift(&point[0], 1 + (k % 7) as i64),
                            shift(&point[1], -2 - (k % 5) as i64),
                            point[2].clone(),
                        ]
                    })
                    .collect();
                let query = Query::nearest(limit);
                let started = Instant::now();
                let mut found = 0usize;
                for target in &targets {
                    found += bank.nearest_info(family, target, &query).len();
                }
                let search = started.elapsed().as_secs_f64();
                let started = Instant::now();
                let mut decoded = 0usize;
                for target in &targets {
                    decoded += bank.nearest_query(family, target, &query)?.len();
                }
                let fetch = started.elapsed().as_secs_f64();
                println!(
                    "  {} queries for the {} nearest: search only {:.1} us per query ({} hits); search, read from disk, verify and decode {:.2} ms per query ({} records, {:.2} ms per record)",
                    targets.len(),
                    limit,
                    1.0e6 * search / targets.len() as f64,
                    found,
                    1.0e3 * fetch / targets.len() as f64,
                    decoded,
                    if decoded == 0 {
                        0.0
                    } else {
                        1.0e3 * (fetch - search) / decoded as f64
                    }
                );
            }
            Ok(())
        }
    }
}
