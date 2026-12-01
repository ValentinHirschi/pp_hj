//! `pp_hj_cache`: create, inspect, combine and check point-bank files.
//!
//! The file format is described in `docs/cache-format.md`; the operations are those of
//! [`pp_hj::cache`].

use std::collections::BTreeMap;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Instant;

use clap::{Parser, Subcommand};
use pp_hj::cache::grid::{self, GridOptions, boson_of};
use pp_hj::cache::manifest::{self, DownloadManifest};
use pp_hj::cache::thin::{self, Quantiles, ThinOptions};
use pp_hj::cache::{
    self, BankStats, FAMILIES, FILE_EXTENSION, LoadReport, PointBank, SourceQuery, family_name,
    format_rational, json, other_schema, parse_family, parse_rational,
};
use pp_hj::ew::{BoundarySource, Family};
use pp_hj::symbolica::domains::rational::Rational;
use pp_hj::{Error, Result};
use sha2::Digest;

/// Write one line to standard output. A closed pipe (a reader such as `head` that exits
/// early) surfaces as an I/O error of kind `BrokenPipe`, which ends the program
/// successfully instead of panicking.
macro_rules! say {
    ($($arg:tt)*) => {
        emit(format_args!($($arg)*))?
    };
}

fn emit(arguments: std::fmt::Arguments<'_>) -> Result<()> {
    let mut out = std::io::stdout().lock();
    out.write_fmt(arguments)
        .and_then(|()| out.write_all(b"\n"))
        .map_err(Error::Io)
}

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
    /// The pure-QCD banks (schema version 2): conversion of the grid of the linlo_pp_hj
    /// plugin, checks, subsets and release packaging.
    Qcd {
        #[command(subcommand)]
        command: QcdCommand,
    },
    /// Convert a boundary grid of the old Mathematica implementation into a bank file.
    ConvertGrid {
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
    /// Merge bank files (or directories of bank files) into new files, one per family,
    /// keeping the more accurate record at equal points.
    Merge {
        /// Bank files, or directories whose *.pphj files are all merged.
        #[arg(required = true)]
        inputs: Vec<PathBuf>,
        /// Output file; allowed when all inputs belong to one family (empty files belong
        /// to none; if every input is empty, nothing is written).
        #[arg(long, conflicts_with = "output_dir")]
        output: Option<PathBuf>,
        /// Output directory; writes `<prefix><family>.pphj` for every family present.
        #[arg(long)]
        output_dir: Option<PathBuf>,
        /// File name prefix used with --output-dir.
        #[arg(long, default_value = "")]
        prefix: String,
    },
    /// Append to a bank file the records of other files that it lacks or holds less
    /// accurately. Existing content is not rewritten; the file is locked, so several
    /// processes can append to it at the same time.
    Append {
        /// The bank file to extend (created if missing: complete, or not at all).
        #[arg(long)]
        to: PathBuf,
        /// Family of the target file; needed only when it does not exist yet (or is empty)
        /// and the inputs hold both families. When every input is empty, nothing is
        /// appended and a missing target is created only with --family.
        #[arg(long)]
        family: Option<String>,
        /// Bank files (or directories of bank files) providing the records; all must be
        /// of the target's family. Empty files (0 bytes) add nothing.
        #[arg(required = true)]
        inputs: Vec<PathBuf>,
    },
    /// Rewrite bank files without superseded records: each file is atomically replaced by
    /// a compacted copy (same permissions and group) under the file lock.
    Compact {
        /// Bank files.
        #[arg(required = true)]
        files: Vec<PathBuf>,
    },
    /// Remove the temporary files that killed saves, compactions, first appends or unpacks
    /// left behind (`<name>.tmp-<pid>-<n>`, `<name>.unpack-<pid>`), when their process no
    /// longer runs on this host and nobody holds them locked.
    Clean {
        /// Bank files (their temporary files are considered) or directories (the
        /// temporary files of all *.pphj names in them).
        #[arg(required = true)]
        paths: Vec<PathBuf>,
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
        /// Accept a selection that leaves a populated cell without a group.
        #[arg(long)]
        allow_uncovered: bool,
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
    /// satisfies its accuracy claim. With --manifest, check downloaded files (compressed
    /// or not) against a download manifest such as data/cache/GRID_MANIFEST.json.
    Verify {
        /// Bank files, or with --manifest the downloaded files.
        #[arg(required = true)]
        files: Vec<PathBuf>,
        /// Only check checksums and the index; do not decode the records.
        #[arg(long)]
        shallow: bool,
        /// Download manifest to check the files against.
        #[arg(long)]
        manifest: Option<PathBuf>,
    },
    /// Write a download manifest for bank files and their gzip-compressed copies.
    Manifest {
        /// Bank files, in the order of --compressed.
        #[arg(long, required = true, num_args = 1..)]
        bank: Vec<PathBuf>,
        /// Their gzip-compressed copies (`gzip -9 -n`), in the same order.
        #[arg(long, required = true, num_args = 1..)]
        compressed: Vec<PathBuf>,
        /// JSON files describing how each bank was produced, in the same order.
        #[arg(long, num_args = 1..)]
        conversion: Vec<PathBuf>,
        /// What the files are.
        #[arg(long)]
        description: String,
        /// The manifest to write.
        #[arg(long)]
        output: PathBuf,
    },
    /// Decompress downloaded files after checking them against a download manifest.
    Unpack {
        /// The download manifest.
        #[arg(long)]
        manifest: PathBuf,
        /// The downloaded, compressed files.
        #[arg(required = true)]
        files: Vec<PathBuf>,
        /// Directory to write the banks to.
        #[arg(long)]
        output_dir: PathBuf,
    },
    /// Show the banks a computation uses by default: the given paths, then every *.pphj
    /// file of $PP_HJ_CACHE_DIR, then the shipped bank embedded in this program.
    Defaults {
        /// Bank files or directories to load first.
        paths: Vec<PathBuf>,
        /// Print JSON instead of text.
        #[arg(long)]
        json: bool,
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
        /// Rank by the Euclidean distance in (s, t, b) instead of by mass ratio first.
        #[arg(long)]
        euclidean: bool,
    },
    /// Time loading and nearest-neighbour queries.
    Bench {
        /// Bank files.
        files: Vec<PathBuf>,
        /// Also time the shipped bank embedded in this program.
        #[arg(long)]
        embedded: bool,
        /// Number of queries per family.
        #[arg(long, default_value_t = 1000)]
        queries: usize,
        /// Records requested per query.
        #[arg(long, default_value_t = 4)]
        limit: usize,
    },
}

#[derive(Subcommand)]
enum QcdCommand {
    /// The plugin solver's error estimates in the skeleton files of a system, per mass.
    Calibrate {
        /// Directory holding 1LCombined/ and 2LCombined/ (only read).
        #[arg(long)]
        grid: PathBuf,
        /// qcd-1l or qcd-2l.
        #[arg(long)]
        system: String,
    },
    /// Convert the DataPoints of one system and mass into bank files.
    ImportGrid {
        /// Directory holding 1LCombined/ and 2LCombined/ (only read).
        #[arg(long)]
        grid: PathBuf,
        /// qcd-1l or qcd-2l.
        #[arg(long)]
        system: String,
        /// top or bottom.
        #[arg(long)]
        mass: String,
        /// Output directory; files are named `<system>-<mass>[-<part>].pphj`.
        #[arg(long)]
        output_dir: PathBuf,
        /// Number of files (consecutive ranges of sqrt(s)).
        #[arg(long, default_value_t = 1)]
        parts: usize,
        /// Factor between the skeleton's largest relative error and the assigned one.
        #[arg(long, default_value_t = 10.0)]
        safety: f64,
        /// Binary digits kept below the error.
        #[arg(long, default_value_t = 24)]
        guard_bits: u32,
        /// Upper limit of the verified digits of a record.
        #[arg(long, default_value_t = 30)]
        digits_cap: u32,
        /// Convert only every n-th record (for tests and sizing).
        #[arg(long, default_value_t = 1)]
        stride: usize,
        /// Worker threads.
        #[arg(long, default_value_t = 16)]
        threads: usize,
        /// Write the conversion report as JSON here.
        #[arg(long)]
        report: Option<PathBuf>,
    },
    /// Layout, records and sizes of QCD bank files.
    Info {
        /// Bank files.
        #[arg(required = true)]
        files: Vec<PathBuf>,
    },
    /// Read every frame and record of QCD bank files and check every accuracy claim.
    Verify {
        /// Bank files.
        #[arg(required = true)]
        files: Vec<PathBuf>,
    },
    /// Compare records of a bank with the grid files they were converted from.
    CheckGrid {
        /// The bank file.
        bank: PathBuf,
        /// Directory holding 1LCombined/ and 2LCombined/.
        #[arg(long)]
        grid: PathBuf,
        /// Number of records to compare (spread evenly over the file).
        #[arg(long, default_value_t = 20)]
        samples: usize,
        /// Guard bits used by the conversion.
        #[arg(long, default_value_t = 24)]
        guard_bits: u32,
    },
    /// Copy the records at given grid points into new bank files.
    Subset {
        /// Bank files to take records from.
        #[arg(required = true)]
        banks: Vec<PathBuf>,
        /// Grid points as sqrt_s:m (sqrt(s) in GeV, angle index 0..21), comma separated.
        #[arg(long)]
        points: String,
        /// Output directory; one file per input, same name.
        #[arg(long)]
        output_dir: PathBuf,
    },
    /// Records per cell of the system's singular set; with --scan, also the cells of a
    /// fine scan of the physical region that hold no record (a target there is reached
    /// through complex kinematics).
    Cells {
        /// Bank files.
        #[arg(required = true)]
        files: Vec<PathBuf>,
        /// Scan with this many energies (logarithmic) and angles, as ENERGIES,ANGLES.
        #[arg(long)]
        scan: Option<String>,
        /// sqrt(s) range of the scan in GeV, as LOW,HIGH.
        #[arg(long, default_value = "125.5,30099")]
        range: String,
    },
    /// The transport source for a target point: the nearest record of the target's cell
    /// whose straight segment avoids the singular set, or a two-segment path, or (where no
    /// record shares the target's cell) a path through complex kinematics, or why there is
    /// none.
    #[command(allow_negative_numbers = true)]
    Source {
        /// The bank file.
        bank: PathBuf,
        /// sqrt(s) of the target in GeV (a decimal, taken exactly).
        #[arg(long)]
        sqrt_s: String,
        /// z = -t/(s - mH^2) of the target (a decimal, taken exactly; negative values, as
        /// `--z -0.1`, are accepted and refused as unphysical with the loci in the way).
        #[arg(long)]
        z: String,
    },
    /// Install the full QCD grid: download the four banks of the release qcd-grid-v1,
    /// check their size and SHA-256 against the manifest shipped with pp_hj
    /// (data/cache/QCD_GRID_MANIFEST.json) and install them into $PP_HJ_CACHE_DIR/qcd/,
    /// where pp_hj looks for them first. Installed files that check out are kept; an
    /// interrupted download resumes. Needs curl (or --from).
    Fetch {
        /// Installation directory [default: $PP_HJ_CACHE_DIR/qcd].
        #[arg(long)]
        dir: Option<PathBuf>,
        /// Copy the assets from this local directory instead of downloading them.
        #[arg(long, conflicts_with = "base_url")]
        from: Option<PathBuf>,
        /// Download from this base URL instead of the release's.
        #[arg(long)]
        base_url: Option<String>,
        /// Only these assets (repeatable), e.g. qcd-1l-top.pphj.
        #[arg(long = "only", value_name = "NAME")]
        only: Vec<String>,
        /// Another manifest (a QCD_MANIFEST.json of the same schema).
        #[arg(long)]
        manifest: Option<PathBuf>,
        /// Retries of a failed download.
        #[arg(long, default_value_t = 5)]
        retries: u32,
        /// Print what would be done and do nothing.
        #[arg(long)]
        dry_run: bool,
    },
    /// Write QCD_MANIFEST.json and SHA256SUMS for the bank files of a directory.
    Package {
        /// Directory of the assets.
        #[arg(long)]
        dir: PathBuf,
        /// Release tag.
        #[arg(long, default_value = "qcd-grid-v1")]
        release: String,
    },
}

fn run_qcd(command: QcdCommand) -> Result<()> {
    use pp_hj::cache::v2::BankFile;
    use pp_hj::masters::banks::{self, Mass};
    use pp_hj::masters::{System, grid as qcd_grid, release};
    match command {
        QcdCommand::Calibrate { grid, system } => {
            let calibrations = banks::calibrate(System::parse(&system)?, &grid)?;
            print_json(&serde_json::to_value(&calibrations).expect("JSON"))?;
        }
        QcdCommand::ImportGrid {
            grid,
            system,
            mass,
            output_dir,
            parts,
            safety,
            guard_bits,
            digits_cap,
            stride,
            threads,
            report,
        } => {
            let system = System::parse(&system)?;
            let mass = Mass::parse(&mass)?;
            let clock = Instant::now();
            let calibration = banks::calibrate(system, &grid)?
                .into_iter()
                .find(|c| c.mass == mass)
                .expect("one calibration per mass");
            let model = banks::error_model(&calibration, safety, guard_bits, digits_cap);
            let mut files = banks::list_data_points(system, mass, &grid, threads)?;
            if stride > 1 {
                files = files.into_iter().step_by(stride).collect();
            }
            eprintln!(
                "{} {}: {} records, rho = {:.3e}, listed in {:.1} s",
                system,
                mass.name(),
                files.len(),
                model.relative,
                clock.elapsed().as_secs_f64()
            );
            std::fs::create_dir_all(&output_dir)?;
            let groups = release::split_by_energy(&files, parts);
            let mut reports = Vec::new();
            for (index, group) in groups.iter().enumerate() {
                let name = if groups.len() == 1 {
                    format!("{}-{}.pphj", system.name(), mass.name())
                } else {
                    format!("{}-{}-{}.pphj", system.name(), mass.name(), (b'a' + index as u8) as char)
                };
                let converted = banks::convert_files(system, mass, group, &model, &output_dir.join(name), threads)?;
                eprintln!(
                    "  {}: {} records, {} bytes, {:.1} s",
                    converted.output.display(),
                    converted.records,
                    converted.bytes,
                    converted.seconds
                );
                reports.push(converted);
            }
            let value = serde_json::json!({
                "calibration": calibration,
                "files": reports,
                "seconds": clock.elapsed().as_secs_f64(),
            });
            if let Some(path) = report {
                write_json(&path, &value)?;
            }
            print_json(&value)?;
        }
        QcdCommand::Info { files } => {
            let mut out = Vec::new();
            for path in &files {
                let asset = release::describe(path)?;
                let bank = BankFile::open(path)?;
                out.push(serde_json::json!({
                    "file": path.display().to_string(),
                    "layout": {
                        "code": bank.layout.code,
                        "name": bank.layout.name,
                        "coordinates": bank.layout.coordinates,
                        "roots": bank.layout.roots,
                        "masters": bank.layout.masters,
                        "leading": bank.layout.leading,
                        "orders": bank.layout.orders,
                        "cell_polynomials": bank.layout.cell_polynomials,
                        "cell_set": bank.layout.cell_set.iter().map(|b| format!("{b:02x}")).collect::<String>(),
                        "singular_set_fingerprint": pp_hj::masters::singular::SingularSet::of(System::parse(&bank.layout.name)?)?.fingerprint(),
                        "fingerprint": bank.layout.fingerprint,
                    },
                    "asset": asset,
                    "bytes_per_record": asset.bytes as f64 / asset.records.max(1) as f64,
                }));
            }
            print_json(&serde_json::Value::Array(out))?;
        }
        QcdCommand::Verify { files } => {
            for path in &files {
                let clock = Instant::now();
                let bank = BankFile::open(path)?;
                let report = bank.verify()?;
                say!(
                    "{}: ok, {} records, {} provenance texts, verified digits {:?}, {:.1} s",
                    path.display(),
                    report.records,
                    report.provenance_texts,
                    report.verified_digits,
                    clock.elapsed().as_secs_f64()
                );
            }
        }
        QcdCommand::CheckGrid {
            bank,
            grid,
            samples,
            guard_bits,
        } => {
            let file = BankFile::open(&bank)?;
            let system = System::parse(&file.layout.name)?;
            let pp4 = file
                .index
                .first()
                .map(|e| e.head.point[0].clone())
                .ok_or_else(|| Error::InvalidInput("empty bank".into()))?;
            let mass = Mass::of_pp4(&pp4).ok_or_else(|| Error::InvalidInput("unknown mass".into()))?;
            let sources = banks::list_data_points(system, mass, &grid, 16)?;
            let by_point: BTreeMap<String, PathBuf> = sources
                .into_iter()
                .map(|f| (format!("{},{},{}", f.point[0], f.point[1], f.point[2]), f.path))
                .collect();
            let model = banks::ErrorModel {
                relative: 0.0,
                guard_bits,
                digits_cap: 0,
            };
            let step = (file.len() / samples.max(1)).max(1);
            let mut checks = Vec::new();
            let mut all_ok = true;
            for i in (0..file.len()).step_by(step).take(samples) {
                let record = file.record(i)?;
                let key = format!("{},{},{}", record.point[0], record.point[1], record.point[2]);
                let path = by_point
                    .get(&key)
                    .ok_or_else(|| Error::InvalidInput(format!("no grid file for record {i}")))?;
                let source = qcd_grid::parse_record(&std::fs::read(path)?)?;
                let check = banks::check_lossless(
                    &record,
                    &source,
                    &model,
                    &path.file_name().unwrap().to_string_lossy(),
                )?;
                all_ok &= check.ok;
                checks.push(check);
            }
            print_json(&serde_json::json!({
                "bank": bank.display().to_string(),
                "all_ok": all_ok,
                "checks": checks,
            }))?;
            if !all_ok {
                return Err(Error::Cache("a record differs from its source beyond the rounding".into()));
            }
        }
        QcdCommand::Subset {
            banks: inputs,
            points,
            output_dir,
        } => {
            std::fs::create_dir_all(&output_dir)?;
            let pairs: Vec<(u32, u32)> = points
                .split(',')
                .map(|item| {
                    let (a, b) = item
                        .trim()
                        .split_once(':')
                        .ok_or_else(|| Error::InvalidInput(format!("point '{item}' is not sqrt_s:m")))?;
                    Ok((
                        a.parse().map_err(|_| Error::InvalidInput(format!("bad sqrt(s) in '{item}'")))?,
                        b.parse().map_err(|_| Error::InvalidInput(format!("bad angle index in '{item}'")))?,
                    ))
                })
                .collect::<Result<_>>()?;
            for path in &inputs {
                let bank = BankFile::open(path)?;
                let wanted: Vec<_> = Mass::ALL
                    .iter()
                    .flat_map(|&mass| pairs.iter().map(move |&(e, m)| release::grid_point(mass, e, m)))
                    .collect();
                let output = output_dir.join(path.file_name().expect("file name"));
                let count = release::write_subset(&bank, &wanted, &output)?;
                say!("{}: {count} records", output.display());
            }
        }
        QcdCommand::Cells { files, scan, range } => {
            use pp_hj::masters::singular::{self, SingularSet};
            let pair = |text: &str, what: &str| -> Result<(f64, f64)> {
                let (a, b) = text
                    .split_once(',')
                    .ok_or_else(|| Error::InvalidInput(format!("{what} '{text}' is not A,B")))?;
                Ok((
                    a.trim().parse().map_err(|_| Error::InvalidInput(format!("bad {what} '{text}'")))?,
                    b.trim().parse().map_err(|_| Error::InvalidInput(format!("bad {what} '{text}'")))?,
                ))
            };
            let range = pair(&range, "range")?;
            let scan = scan.map(|text| pair(&text, "scan")).transpose()?;
            let mut out = Vec::new();
            for path in &files {
                let bank = BankFile::open(path)?;
                let system = System::parse(&bank.layout.name)?;
                let set = SingularSet::of(system)?;
                let pp4 = bank
                    .index
                    .first()
                    .map(|e| e.head.point[0].clone())
                    .ok_or_else(|| Error::InvalidInput(format!("{}: empty bank", path.display())))?;
                let mass = Mass::of_pp4(&pp4)
                    .ok_or_else(|| Error::InvalidInput(format!("{}: unknown mass", path.display())))?;
                let census = singular::census(&bank, &mass.mass_squared());
                let empty = scan.map(|(energies, angles)| {
                    singular::empty_cells(
                        set,
                        &census,
                        pp4.to_f64(),
                        mass.mass_squared().to_f64(),
                        range,
                        energies as usize,
                        angles as usize,
                    )
                });
                out.push(serde_json::json!({
                    "file": path.display().to_string(),
                    "system": system.name(),
                    "mass": mass.name(),
                    "factors": set.len(),
                    "singular_set_fingerprint": set.fingerprint(),
                    "census": census,
                    "scan": scan.map(|(e, a)| serde_json::json!({"energies": e, "angles": a, "sqrt_s_gev": range})),
                    "scan_cells_without_records": empty,
                }));
            }
            print_json(&serde_json::Value::Array(out))?;
        }
        QcdCommand::Source { bank, sqrt_s, z } => {
            use pp_hj::masters::singular::{SingularSet, SourceSearch, select_source};
            let decimal = |text: &str| -> Result<Rational> {
                let bad = || Error::InvalidInput(format!("'{text}' is not a decimal number"));
                let (whole, fraction) = text.trim().split_once('.').unwrap_or((text.trim(), ""));
                if fraction.chars().any(|c| !c.is_ascii_digit()) {
                    return Err(bad());
                }
                let digits = format!("{whole}{fraction}");
                let numerator: i128 = digits.parse().map_err(|_| bad())?;
                let denominator = 10i128.checked_pow(fraction.len() as u32).ok_or_else(bad)?;
                Ok(Rational::from((
                    pp_hj::symbolica::domains::integer::Integer::from(numerator),
                    pp_hj::symbolica::domains::integer::Integer::from(denominator),
                )))
            };
            let file = BankFile::open(&bank)?;
            let system = System::parse(&file.layout.name)?;
            let pp4 = file
                .index
                .first()
                .map(|e| e.head.point[0].clone())
                .ok_or_else(|| Error::InvalidInput("empty bank".into()))?;
            let mass = Mass::of_pp4(&pp4).ok_or_else(|| Error::InvalidInput("unknown mass".into()))?;
            let (root_s, angle) = (decimal(&sqrt_s)?, decimal(&z)?);
            let m2 = mass.mass_squared();
            let s = &root_s * &root_s;
            let t = -(&angle * &(&s - &banks::grid_mh2()));
            let target = [pp4, &s / &m2, &t / &m2];
            let clock = Instant::now();
            let set = SingularSet::of(system)?;
            let plan = select_source(&file, set, &target, SourceSearch::default());
            let seconds = clock.elapsed().as_secs_f64();
            let describe = |p: &[Rational; 3]| -> serde_json::Value {
                let s_gev = (&p[1] * &m2).to_f64();
                serde_json::json!({
                    "point": p.iter().map(|v| v.to_string()).collect::<Vec<_>>(),
                    "sqrt_s_gev": s_gev.sqrt(),
                    "z": -(&p[2] / &(&p[1] - &p[0])).to_f64(),
                })
            };
            let value = match plan {
                Ok(plan) => {
                    let mut value = serde_json::json!({
                        "system": system.name(),
                        "mass": mass.name(),
                        "target": describe(&target),
                        "source_record": plan.source,
                        "source": describe(&plan.start),
                        "path": plan.path.iter().map(&describe).collect::<Vec<_>>(),
                        "log_distance": plan.distance,
                        "seconds": seconds,
                    });
                    if plan.is_complex() {
                        // the imaginary parts of the path's points, and the loci passed
                        value["imaginary"] = serde_json::json!(plan
                            .imaginary
                            .iter()
                            .map(|p| p.iter().map(|v| v.to_string()).collect::<Vec<_>>())
                            .collect::<Vec<_>>());
                        value["complex"] = serde_json::json!(plan.bridges);
                    }
                    value
                }
                Err(error) => serde_json::json!({
                    "system": system.name(),
                    "mass": mass.name(),
                    "target": describe(&target),
                    "error": error.to_string(),
                    "seconds": seconds,
                }),
            };
            print_json(&value)?;
        }
        QcdCommand::Fetch {
            dir,
            from,
            base_url,
            only,
            manifest,
            retries,
            dry_run,
        } => {
            use pp_hj::masters::fetch::{self, FetchOptions, FetchSource};
            let manifest = match manifest {
                Some(path) => fetch::parse_manifest(&std::fs::read_to_string(&path)?)?,
                None => fetch::shipped_manifest()?,
            };
            let directory = match dir {
                Some(dir) => dir,
                None => fetch::default_directory()?,
            };
            let mut options = FetchOptions::new(directory);
            options.only = only;
            options.dry_run = dry_run;
            options.retries = retries;
            if let Some(from) = from {
                options.source = FetchSource::Directory(from);
            } else if let Some(base) = base_url {
                options.source = FetchSource::Url(base);
            }
            let clock = Instant::now();
            let fetched = fetch::fetch(&manifest, &options, &|line| eprintln!("{line}"))?;
            print_json(&serde_json::json!({
                "release": manifest.release,
                "directory": options.directory,
                "dry_run": dry_run,
                "assets": fetched,
                "seconds": clock.elapsed().as_secs_f64(),
            }))?;
        }
        QcdCommand::Package { dir, release: tag } => {
            let manifest = release::write_manifest(&dir, &tag)?;
            print_json(&serde_json::to_value(&manifest).expect("JSON"))?;
        }
    }
    Ok(())
}

fn main() -> ExitCode {
    match run(Cli::parse().command) {
        Ok(()) => ExitCode::SUCCESS,
        Err(Error::Io(error)) if error.kind() == std::io::ErrorKind::BrokenPipe => {
            ExitCode::SUCCESS
        }
        Err(error) => {
            eprintln!("error: {error}");
            ExitCode::FAILURE
        }
    }
}

fn write_json(path: &Path, value: &serde_json::Value) -> Result<()> {
    let mut text = serde_json::to_string_pretty(value)
        .map_err(|error| Error::Io(std::io::Error::other(error)))?;
    text.push('\n');
    std::fs::write(path, text)?;
    Ok(())
}

fn print_json(value: &serde_json::Value) -> Result<()> {
    let text = serde_json::to_string_pretty(value)
        .map_err(|error| Error::Io(std::io::Error::other(error)))?;
    say!("{text}");
    Ok(())
}

/// The bank files named by `inputs`: files as given, directories replaced by their
/// `*.pphj` files in name order (without point banks of another schema version, which
/// are skipped with a note). Inputs that hold only such banks are an error, so that a
/// command pointed at the QCD banks does not succeed with nothing done.
fn expand_inputs(inputs: &[PathBuf]) -> Result<Vec<PathBuf>> {
    let mut files = Vec::new();
    let mut skipped = 0usize;
    for input in inputs {
        if input.is_dir() {
            let mut found: Vec<PathBuf> = Vec::new();
            for entry in std::fs::read_dir(input)? {
                let path = entry?.path();
                if path.extension().is_some_and(|e| e == FILE_EXTENSION) && path.is_file() {
                    // A QCD bank (another schema version) next to electroweak banks is
                    // skipped with a note, as the default lookup does; named explicitly,
                    // it is refused by the loader.
                    if let Some(what) = other_schema(&path) {
                        eprintln!(
                            "note: {} skipped: {what}, not an electroweak bank (QCD banks: pp_hj_cache qcd ...)",
                            path.display()
                        );
                        skipped += 1;
                        continue;
                    }
                    found.push(path);
                }
            }
            found.sort();
            files.extend(found);
        } else {
            files.push(input.clone());
        }
    }
    if files.is_empty() && skipped > 0 {
        return Err(Error::InvalidInput(format!(
            "the inputs hold no electroweak point bank, only {skipped} point bank(s) of another schema \
             version (skipped above); QCD banks are handled by pp_hj_cache qcd ..."
        )));
    }
    Ok(files)
}

/// Report a file that had to be read by scanning its frames, was empty, or was read
/// without a lock.
fn warn_damage(report: &LoadReport) {
    if let Some(damage) = &report.damage {
        eprintln!("warning: {}: {damage}", report.path.display());
    }
    if let Some(unlocked) = &report.unlocked {
        eprintln!("warning: {}: {unlocked}", report.path.display());
    }
}

/// Whether `path` is an empty regular file (0 bytes), which declares no family and holds
/// no records. Errors name the file.
fn is_empty_file(path: &Path) -> Result<bool> {
    std::fs::metadata(path)
        .map(|metadata| metadata.is_file() && metadata.len() == 0)
        .map_err(|error| {
            Error::Io(std::io::Error::new(
                error.kind(),
                format!("{}: {error}", path.display()),
            ))
        })
}

/// The family of a load report for printing: `empty` for an empty file, which declares
/// none.
fn report_family(report: &LoadReport) -> &'static str {
    if report.empty {
        "empty"
    } else {
        family_name(report.family)
    }
}

fn load_all(files: &[PathBuf]) -> Result<PointBank> {
    let bank = PointBank::new();
    for file in expand_inputs(files)? {
        warn_damage(&bank.load(&file)?);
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
        say!(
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

fn print_stats(stats: &BankStats) -> Result<()> {
    say!(
        "  {} records, {} bytes of encoded records ({:.0} bytes per record)",
        stats.records,
        stats.stored_bytes,
        if stats.records == 0 {
            0.0
        } else {
            stats.stored_bytes as f64 / stats.records as f64
        }
    );
    say!("  records per boson and chamber:");
    for ((b, chamber), count) in &stats.by_b_and_chamber {
        say!(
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
    say!(
        "  records per verified digits: {:?}",
        stats.by_verified_digits
    );
    say!(
        "  records per stored precision in bits: {:?}",
        stats.by_bits
    );
    say!("  records per provenance:");
    for (text, count) in &stats.by_provenance {
        say!("    {count:>7}  {text}");
    }
    Ok(())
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

fn print_coverage(report: &thin::CoverageReport) -> Result<()> {
    say!(
        "crossing groups: {} of {} retained; {} groups in cells without a retained group",
        report.retained_groups,
        report.groups,
        report.uncovered_groups
    );
    let q = &report.log_distance;
    say!(
        "distance in (ln|t|, ln|u|) from each group to the nearest retained group of its cell:\n  median {:.3}, 90% {:.3}, 99% {:.3}, max {:.3}, mean {:.3} (worst factor in |t| or |u|: {:.2})",
        q.median,
        q.p90,
        q.p99,
        q.max,
        q.mean,
        report.worst_factor
    );
    say!(
        "Euclidean distance in (s, t, b) from each record to the nearest retained record of the same boson and chamber:"
    );
    say!(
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
        say!(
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
    Ok(())
}

fn parse_point(text: &str) -> Result<[Rational; 3]> {
    let parts: Vec<Rational> = text
        .split(',')
        .map(|part| parse_rational(part.trim()))
        .collect::<Result<_>>()?;
    <[Rational; 3]>::try_from(parts)
        .map_err(|_| Error::InvalidInput("a point needs three coordinates s,t,b".into()))
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|byte| format!("{byte:02x}")).collect()
}

/// BLAKE3 over the record digests of `family` in canonical order: equal for two banks
/// exactly when they hold the same records.
fn content_digest(bank: &PointBank, family: Family) -> String {
    let mut hasher = blake3::Hasher::new();
    for info in bank.infos(family) {
        hasher.update(&info.digest);
    }
    hasher.finalize().to_hex().to_string()
}

fn load_report_json(report: &LoadReport) -> serde_json::Value {
    serde_json::json!({
        "source": report.path.display().to_string(),
        "family": (!report.empty).then(|| family_name(report.family)),
        "records_in_file": report.records_in_file,
        "added": report.added,
        "replaced": report.replaced,
        "kept": report.kept,
        "bytes": report.file_bytes,
        "damage": report.damage,
        "empty": report.empty,
        "unlocked": report.unlocked,
    })
}

/// Query targets for the benchmark: stored points displaced by a few per mille, which
/// keeps them in the chamber of the point for all but a negligible fraction.
fn bench_targets(bank: &PointBank, family: Family, queries: usize) -> Vec<[Rational; 3]> {
    let infos = bank.infos(family);
    if infos.is_empty() || queries == 0 {
        return Vec::new();
    }
    let step = (infos.len() / queries).max(1);
    (0..queries)
        .map(|k| {
            let point = &infos[(k * step) % infos.len()].point;
            let shift =
                |x: &Rational, per_mille: i64| x * &Rational::from((1000 + per_mille, 1000i64));
            [
                shift(&point[0], 1 + (k % 7) as i64),
                shift(&point[1], -2 - (k % 5) as i64),
                point[2].clone(),
            ]
        })
        .collect()
}

/// Time the searches of `bank` for `family` with both rankings and print the result.
fn bench_queries(bank: &PointBank, family: Family, queries: usize, limit: usize) -> Result<()> {
    let targets = bench_targets(bank, family, queries);
    if targets.is_empty() {
        return Ok(());
    }
    for (name, query) in [
        ("euclidean", SourceQuery::euclidean(limit)),
        ("mass ratio first", SourceQuery::mass_ratio_first(limit)),
    ] {
        let started = Instant::now();
        let mut found = 0usize;
        for target in &targets {
            found += bank.nearest_ranked_info(family, target, &query).len();
        }
        let search = started.elapsed().as_secs_f64();
        let started = Instant::now();
        let mut decoded = 0usize;
        for target in &targets {
            decoded += bank.nearest_ranked(family, target, &query)?.len();
        }
        let fetch = started.elapsed().as_secs_f64();
        say!(
            "  {} queries for the {} nearest, {name}: search only {:.1} us per query ({} hits); search, read, verify and decode {:.2} ms per query ({} records, {:.2} ms per record)",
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

fn run(command: Command) -> Result<()> {
    match command {
        Command::Qcd { command } => run_qcd(command),
        Command::ConvertGrid {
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
            let options = GridOptions {
                guard_bits,
                digits_cap,
            };
            let bank = PointBank::new();
            let started = Instant::now();
            let conversion = grid::convert_grid_with_threads(
                family,
                &grid,
                inventory.as_deref(),
                &options,
                &bank,
                threads,
            )?;
            let convert_seconds = started.elapsed().as_secs_f64();
            let saved = bank.save(family, &output)?;
            say!(
                "{}: {} grid files, {} converted, {} skipped, in {:.1} s",
                grid::grid_family_name(family),
                conversion.files,
                conversion.converted,
                conversion.skipped.len(),
                convert_seconds
            );
            for (listing, count) in &conversion.by_listing {
                say!("  {listing:?}: {count}");
            }
            for (file, reason) in &conversion.skipped {
                say!("  skipped {file}: {reason}");
            }
            for (list, points) in &conversion.exists_points {
                say!(
                    "  Exists list {list}: {points} points, {} glued lines",
                    conversion.glued_lines.get(list).copied().unwrap_or(0)
                );
            }
            say!(
                "  points listed in Exists without a converted file: {}",
                conversion.listed_without_file.len()
            );
            say!(
                "  grid files not in the inventory: {}",
                conversion.files_not_in_inventory.len()
            );
            say!(
                "  delta range {:e} .. {:e}; largest |part| {:e}; precision histogram {:?}",
                conversion.delta_range.0,
                conversion.delta_range.1,
                conversion.largest_part,
                conversion.by_bits
            );
            say!(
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
                warn_damage(&load);
                if load.empty {
                    if json {
                        documents.push(serde_json::json!({
                            "file": file.display().to_string(),
                            "empty": true,
                            "family": null,
                            "file_bytes": 0,
                            "record_frames": 0,
                            "sealed": false,
                            "unlocked": load.unlocked,
                            "load_seconds": load_seconds,
                        }));
                    } else {
                        say!("{}", file.display());
                        say!("  empty file (0 bytes): no records, no family");
                    }
                    continue;
                }
                let stats = bank.stats(load.family);
                if json {
                    documents.push(serde_json::json!({
                        "file": file.display().to_string(),
                        "schema_version": cache::SCHEMA_VERSION,
                        "fingerprint": cache::fingerprint(load.family),
                        "file_bytes": load.file_bytes,
                        "record_frames": load.records_in_file,
                        "sealed": load.damage.is_none(),
                        "empty": false,
                        "unlocked": load.unlocked,
                        "load_seconds": load_seconds,
                        "stats": stats_json(&stats),
                    }));
                } else {
                    say!("{}", file.display());
                    say!(
                        "  family {} (schema version {}, fingerprint {})",
                        family_name(load.family),
                        cache::SCHEMA_VERSION,
                        cache::fingerprint(load.family)
                    );
                    say!(
                        "  {} bytes, {} record frames, index loaded in {:.1} ms",
                        load.file_bytes,
                        load.records_in_file,
                        1.0e3 * load_seconds
                    );
                    print_stats(&stats)?;
                }
            }
            if json {
                print_json(&serde_json::Value::Array(documents))?;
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
            // The families declared by the non-empty inputs (an empty file declares none).
            let mut declared: Vec<Family> = Vec::new();
            for input in expand_inputs(&inputs)? {
                let report = bank.load(&input)?;
                warn_damage(&report);
                if !report.empty && !declared.contains(&report.family) {
                    declared.push(report.family);
                }
                say!(
                    "{}: {} added, {} replaced, {} not better",
                    input.display(),
                    report.added,
                    report.replaced,
                    report.kept
                );
            }
            match (output, output_dir) {
                (Some(path), _) => {
                    let mut present: Vec<Family> =
                        FAMILIES.into_iter().filter(|&f| bank.len(f) > 0).collect();
                    if present.is_empty() {
                        match declared[..] {
                            // Files of one family without records: an empty bank of it.
                            [family] => present.push(family),
                            // Only empty files (or none), like --output-dir: nothing to
                            // write, and no family to write it in.
                            [] => {
                                say!(
                                    "nothing to merge: no input declares a family (every \
                                     input is empty, or there is none); {} was not written",
                                    path.display()
                                );
                                return Ok(());
                            }
                            _ => {}
                        }
                    }
                    let [family] = present[..] else {
                        return Err(Error::InvalidInput(
                            "--output needs inputs of exactly one family; use --output-dir".into(),
                        ));
                    };
                    let report = bank.save(family, &path)?;
                    say!(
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
            let inputs = expand_inputs(&inputs)?;
            let family = match family {
                Some(name) => parse_family(&name)?,
                None if to.is_file() && std::fs::metadata(&to)?.len() > 0 => {
                    PointBank::family_of_file(&to)?
                }
                None => {
                    let mut present = Vec::new();
                    for input in &inputs {
                        // An empty file declares no family and adds nothing, as for
                        // merge, info and load_dir.
                        if is_empty_file(input)? {
                            continue;
                        }
                        let family = PointBank::family_of_file(input)?;
                        if !present.contains(&family) {
                            present.push(family);
                        }
                    }
                    match present[..] {
                        [family] => family,
                        [] => {
                            // Nothing to append, and no family for a new file: the
                            // target stays as it is (missing or empty).
                            for input in &inputs {
                                warn_damage(&PointBank::new().load(input)?);
                            }
                            say!(
                                "{}: nothing to append: {}; the file was left as it is \
                                 (give --family to create an empty bank file)",
                                to.display(),
                                if inputs.is_empty() {
                                    "no input files"
                                } else {
                                    "every input is empty (0 bytes)"
                                }
                            );
                            return Ok(());
                        }
                        _ => {
                            return Err(Error::InvalidInput(
                                "the inputs hold both families; say which with --family".into(),
                            ));
                        }
                    }
                }
            };
            // Every input must be of the target's family: a file of the other family is
            // an error, not an empty contribution.
            let bank = PointBank::new();
            for input in &inputs {
                warn_damage(&bank.load_family(input, family)?);
            }
            let report = bank.append(family, &to)?;
            if let Some(repaired) = &report.repaired {
                say!("{}: repaired before appending: {repaired}", to.display());
            }
            say!(
                "{}: appended {} records; the file now has {} record frames and {} bytes",
                to.display(),
                report.appended,
                report.records_in_file,
                report.file_bytes
            );
            Ok(())
        }
        Command::Compact { files } => {
            for file in &files {
                let report = PointBank::compact_file(file)?;
                if let Some(damage) = &report.damage {
                    say!("{}: {damage}", file.display());
                }
                say!(
                    "{}: {} {} records from {} record frames; {} -> {} bytes",
                    file.display(),
                    family_name(report.family),
                    report.records,
                    report.frames_before,
                    report.bytes.0,
                    report.bytes.1
                );
            }
            Ok(())
        }
        Command::Clean { paths } => {
            for path in &paths {
                let report = PointBank::clean_temporaries(path)?;
                for (file, bytes) in &report.removed {
                    say!("removed {} ({bytes} bytes)", file.display());
                }
                for (file, reason) in &report.kept {
                    say!("kept {}: {reason}", file.display());
                }
                say!(
                    "{}: {} stale temporary files removed ({} bytes), {} kept",
                    path.display(),
                    report.removed.len(),
                    report.removed.iter().map(|(_, bytes)| bytes).sum::<u64>(),
                    report.kept.len()
                );
            }
            Ok(())
        }
        Command::Thin {
            input,
            seeds,
            max_bytes,
            max_groups,
            radius,
            allow_uncovered,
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
                allow_uncovered,
            };
            let plan = thin::plan(&bank, &options)?;
            say!(
                "{} complete crossing groups in {} cells ({} incomplete groups are never selected); selected {} ({} forced by seeds)",
                plan.complete_groups,
                plan.cells,
                plan.incomplete_groups,
                plan.selected.len(),
                plan.forced_groups
            );
            say!(
                "covering radius in (ln|t|, ln|u|) after the selection: {:.3}",
                plan.covering_radius
                    .last()
                    .copied()
                    .unwrap_or(f64::INFINITY)
            );
            let thinned = thin::apply(&bank, &plan)?;
            let merged = thinned.extend(&seed_bank)?;
            say!(
                "seed records: {} added, {} replaced a selected record, {} not better",
                merged.added,
                merged.replaced,
                merged.kept
            );
            // The size of the output is known exactly enough before anything is written.
            let estimate: u64 = FAMILIES
                .iter()
                .filter(|&&family| thinned.len(family) > 0)
                .map(|&family| PointBank::file_size_estimate(&thinned.infos(family)))
                .sum();
            if let Some(limit) = max_bytes
                && estimate > limit
            {
                return Err(Error::InvalidInput(format!(
                    "the output would take up to {estimate} bytes, more than --max-bytes {limit}; nothing was written"
                )));
            }
            let written = save_families(&thinned, &output_dir, &prefix)?;
            let total: u64 = written.iter().map(|(_, bytes)| bytes).sum();
            say!("total size {total} bytes (estimated {estimate})");
            if max_bytes.is_some_and(|limit| total > limit) {
                return Err(Error::InvalidInput(format!(
                    "the output ({total} bytes) exceeds --max-bytes although its estimate did not"
                )));
            }
            let coverage = thin::coverage_with_threads(&bank, &thinned, threads)?;
            print_coverage(&coverage)?;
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
                        "sha256": hex(&sha2::Sha256::digest(&content)),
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
            let coverage = thin::coverage_with_threads(&full, &thinned, threads)?;
            print_coverage(&coverage)?;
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
            say!(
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
            say!("{}: {} records", bundle.display(), records.len());
            if append {
                std::fs::create_dir_all(&output_dir)?;
                for family in FAMILIES {
                    if bank.len(family) == 0 {
                        continue;
                    }
                    let path = family_path(&output_dir, &prefix, family);
                    let report = bank.append(family, &path)?;
                    say!(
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
        Command::Verify {
            files,
            shallow,
            manifest,
        } => {
            match manifest {
                Some(manifest_path) => {
                    let manifest: DownloadManifest = manifest::read_manifest(&manifest_path)?;
                    for file in &files {
                        let started = Instant::now();
                        let verified = manifest::verify_download(&manifest, file, !shallow)?;
                        say!(
                            "{}: ok, matches {} of {} ({:.1} s)",
                            file.display(),
                            verified.entry,
                            manifest_path.display(),
                            started.elapsed().as_secs_f64()
                        );
                        for check in &verified.checks {
                            say!("  {check}");
                        }
                    }
                }
                None => {
                    for file in &files {
                        let started = Instant::now();
                        let report = PointBank::verify_file(file, !shallow)?;
                        if let Some(unlocked) = &report.unlocked {
                            eprintln!("warning: {}: {unlocked}", file.display());
                        }
                        say!(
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
                }
            }
            Ok(())
        }
        Command::Manifest {
            bank,
            compressed,
            conversion,
            description,
            output,
        } => {
            if bank.len() != compressed.len()
                || (!conversion.is_empty() && conversion.len() != bank.len())
            {
                return Err(Error::InvalidInput(
                    "give one --compressed (and, if any, one --conversion) per --bank".into(),
                ));
            }
            let mut files = Vec::new();
            for (index, (bank, compressed)) in bank.iter().zip(&compressed).enumerate() {
                let provenance = match conversion.get(index) {
                    Some(path) => {
                        serde_json::from_str(&std::fs::read_to_string(path)?).map_err(|error| {
                            Error::InvalidInput(format!("{}: not JSON: {error}", path.display()))
                        })?
                    }
                    None => serde_json::Value::Null,
                };
                let entry = manifest::describe(bank, compressed, provenance)?;
                say!(
                    "{}: {} records, {} bytes ({} bytes compressed)",
                    entry.name,
                    entry.records,
                    entry.bytes,
                    entry.compressed_bytes
                );
                files.push(entry);
            }
            manifest::write_manifest(
                &output,
                &DownloadManifest {
                    schema: manifest::MANIFEST_SCHEMA.into(),
                    format_version: cache::SCHEMA_VERSION,
                    description,
                    compression: manifest::COMPRESSION.into(),
                    files,
                },
            )?;
            say!("wrote {}", output.display());
            Ok(())
        }
        Command::Unpack {
            manifest,
            files,
            output_dir,
        } => {
            let manifest = manifest::read_manifest(&manifest)?;
            for file in &files {
                let started = Instant::now();
                let bank = manifest::unpack(&manifest, file, &output_dir)?;
                say!(
                    "{} -> {}: checked and unpacked in {:.1} s",
                    file.display(),
                    bank.display(),
                    started.elapsed().as_secs_f64()
                );
            }
            Ok(())
        }
        Command::Defaults { paths, json } => {
            let started = Instant::now();
            let defaults = cache::default_banks(&paths)?;
            let seconds = started.elapsed().as_secs_f64();
            for report in &defaults.sources {
                warn_damage(report);
            }
            for skipped in &defaults.skipped {
                eprintln!("note: {} skipped: {}", skipped.path.display(), skipped.reason);
            }
            let embedded: Vec<serde_json::Value> = cache::embedded_files()
                .iter()
                .map(|(name, bytes)| {
                    serde_json::json!({
                        "file": name,
                        "bytes": bytes.len(),
                        "sha256": hex(&sha2::Sha256::digest(bytes)),
                    })
                })
                .collect();
            let families: Vec<serde_json::Value> = FAMILIES
                .iter()
                .map(|&family| {
                    serde_json::json!({
                        "family": family_name(family),
                        "records": defaults.bank.len(family),
                        "content_digest": content_digest(&defaults.bank, family),
                    })
                })
                .collect();
            if json {
                print_json(&serde_json::json!({
                    "load_seconds": seconds,
                    "cache_dir_variable": cache::BANK_DIR_VARIABLE,
                    "cache_dir": std::env::var_os(cache::BANK_DIR_VARIABLE).map(|v| v.to_string_lossy().into_owned()),
                    "embedded_bank": cache::EMBEDDED_BANK,
                    "embedded_files": embedded,
                    "sources": defaults.sources.iter().map(load_report_json).collect::<Vec<_>>(),
                    "skipped": defaults
                        .skipped
                        .iter()
                        .map(|s| serde_json::json!({"file": s.path.display().to_string(), "reason": s.reason}))
                        .collect::<Vec<_>>(),
                    "families": families,
                }))?;
            } else {
                say!(
                    "default banks loaded in {:.1} ms (embedded shipped bank: {})",
                    1.0e3 * seconds,
                    if cache::EMBEDDED_BANK { "yes" } else { "no" }
                );
                for report in &defaults.sources {
                    say!(
                        "  {}: {} {} record frames, {} added, {} replaced, {} not better{}{}",
                        report.path.display(),
                        report.records_in_file,
                        report_family(report),
                        report.added,
                        report.replaced,
                        report.kept,
                        if report.empty {
                            " (empty file)"
                        } else if report.damage.is_some() {
                            " (not sealed, read by scanning)"
                        } else {
                            ""
                        },
                        if report.unlocked.is_some() {
                            " (read without a lock)"
                        } else {
                            ""
                        }
                    );
                }
                for family in FAMILIES {
                    say!(
                        "  {}: {} records",
                        family_name(family),
                        defaults.bank.len(family)
                    );
                }
            }
            Ok(())
        }
        Command::Recover { input, output } => {
            let bank = PointBank::new();
            let report = bank.recover(&input)?;
            if let Some(unlocked) = &report.unlocked {
                eprintln!("warning: {}: {unlocked}", input.display());
            }
            if report.empty {
                return Err(Error::InvalidInput(format!(
                    "{} is empty (0 bytes): there is nothing to recover",
                    input.display()
                )));
            }
            match &report.damage {
                Some(damage) => say!("{}: scan stopped early: {damage}", input.display()),
                None => say!("{}: all frames are intact", input.display()),
            }
            let saved = bank.save(report.family, &output)?;
            say!(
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
            euclidean,
        } => {
            let bank = load_all(&files)?;
            let target = parse_point(&point)?;
            let families = match family {
                Some(name) => vec![parse_family(&name)?],
                None => FAMILIES.into_iter().filter(|&f| bank.len(f) > 0).collect(),
            };
            let query = if euclidean {
                SourceQuery::euclidean(limit)
            } else {
                SourceQuery::mass_ratio_first(limit)
            };
            for family in families {
                say!(
                    "{}: chamber {}",
                    family_name(family),
                    cache::Chamber::of(family, &target)
                );
                for (distance2, info) in bank.nearest_ranked_info(family, &target, &query) {
                    say!(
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
            embedded,
            queries,
            limit,
        } => {
            if files.is_empty() && !embedded {
                return Err(Error::InvalidInput(
                    "give bank files, --embedded, or both".into(),
                ));
            }
            for file in &files {
                let started = Instant::now();
                let bank = PointBank::open(file)?;
                let lazy = started.elapsed().as_secs_f64();
                let started = Instant::now();
                let eager = PointBank::new();
                let load = eager.load_eager(file)?;
                let eager_seconds = started.elapsed().as_secs_f64();
                let family = load.family;
                say!(
                    "{}: {} records; lazy load {:.1} ms; eager load (all payloads read and checked) {:.2} s",
                    file.display(),
                    bank.len(family),
                    1.0e3 * lazy,
                    eager_seconds
                );
                bench_queries(&bank, family, queries, limit)?;
            }
            if embedded {
                if !cache::EMBEDDED_BANK {
                    return Err(Error::Unsupported(
                        "this program was built without the embedded-bank feature".into(),
                    ));
                }
                let started = Instant::now();
                let bank = PointBank::new();
                let reports = cache::load_embedded(&bank)?;
                let seconds = started.elapsed().as_secs_f64();
                say!(
                    "embedded shipped bank: {} files, {} records; lazy load {:.2} ms",
                    reports.len(),
                    bank.total_len(),
                    1.0e3 * seconds
                );
                for family in FAMILIES {
                    say!("  {}:", family_name(family));
                    bench_queries(&bank, family, queries, limit)?;
                }
            }
            Ok(())
        }
    }
}
