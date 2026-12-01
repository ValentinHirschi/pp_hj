//! Packing the current grid into a shareable archive: [`pack`].

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::time::Instant;

use serde::Serialize;

use super::archive::{Content, WriteOptions, write};
use super::grown::{self, Stored};
use super::{
    BaseIdentity, GrownSummary, MANIFEST, MadeWith, OFFICIAL, PACK_SCHEMA, PackManifest, PackedBank, SUMS,
    describe_bank, format_sums, human_bytes, identify, parse_sums, provenance_key, qcd_standard, sha256_of_file,
};
use crate::cache::v2::BankFile;
use crate::cache::{FAMILIES, PointBank, family_name};
use crate::ew::Family;
use crate::masters::System;
use crate::masters::banks::Mass;
use crate::progress::Stage;
use crate::{Error, Result};

/// The default zstd level of [`pack`].
pub const DEFAULT_LEVEL: i32 = 12;

/// Options of [`pack`].
#[derive(Clone, Debug)]
pub struct PackOptions {
    /// The grid directory (default: [`super::active_dir`], else [`super::default_dir`]).
    pub directory: Option<PathBuf>,
    /// The archive to write, `<name>.tar.zst`; `<name>` is also its top directory.
    pub output: PathBuf,
    /// Pack only the grown records (an overlay) instead of the full grid.
    pub grown_only: bool,
    /// Free text for the manifest and README.
    pub description: Option<String>,
    /// Who packs it, as you want it shown (nothing by default).
    pub author: Option<String>,
    /// zstd level ([`DEFAULT_LEVEL`]).
    pub level: Option<i32>,
    /// zstd worker threads (default: the available cores, at most 16). The bytes do not
    /// depend on it.
    pub threads: Option<u32>,
}

impl PackOptions {
    /// Pack the full grid of the default directory into `output`.
    pub fn new(output: impl Into<PathBuf>) -> PackOptions {
        PackOptions {
            directory: None,
            output: output.into(),
            grown_only: false,
            description: None,
            author: None,
            level: None,
            threads: None,
        }
    }
}

/// What [`pack`] wrote.
#[derive(Clone, Debug, Serialize)]
pub struct PackReport {
    /// The archive.
    pub output: PathBuf,
    /// `full` or `overlay`.
    pub kind: String,
    /// Its name (and top directory).
    pub name: String,
    /// Size in bytes.
    pub bytes: u64,
    /// SHA-256.
    pub sha256: String,
    /// Its manifest.
    pub manifest: PackManifest,
    /// The command the recipient runs.
    pub install_command: String,
    /// Seconds spent.
    pub seconds: f64,
}

/// The base identity of the grid in `directory`.
fn base_identity(directory: &Path, grown_only: bool) -> Result<BaseIdentity> {
    let (kind, name, digest, manifest) = identify(directory)?;
    match (kind.as_str(), digest) {
        ("official", Some(digest)) => Ok(BaseIdentity {
            name: OFFICIAL.name.into(),
            official: true,
            digest,
            archive_sha256: Some(OFFICIAL.sha256.into()),
        }),
        ("enhanced", Some(digest)) => Ok(BaseIdentity {
            name: name.or_else(|| manifest.map(|m| m.name)).unwrap_or_default(),
            official: false,
            digest,
            archive_sha256: None,
        }),
        ("unidentified", Some(digest)) => Ok(BaseIdentity { name: "unidentified".into(), official: false, digest, archive_sha256: None }),
        ("incomplete", _) => Err(Error::Cache(format!(
            "an installation into {} was interrupted: finish it (pp_hj grids fetch or install) before packing",
            directory.display()
        ))),
        _ if grown_only => Ok(BaseIdentity { name: "none".into(), official: false, digest: super::sha256_hex(b""), archive_sha256: None }),
        _ => Err(Error::Cache(format!(
            "no base grid in {} ({SUMS} missing): install one with `pp_hj grids fetch`, or pack the grown records \
             alone with --grown-only",
            directory.display()
        ))),
    }
}

/// The grown records of a grid, taken under the grown layer's shared lock.
struct Snapshot {
    /// QCD records eligible for use (at the grid's standard of accuracy), per system and mass.
    qcd: BTreeMap<(System, Mass), Vec<Stored>>,
    /// Electroweak records, saved to files in the work directory, per family.
    ew: BTreeMap<Family, (PathBuf, usize)>,
    /// Provenance summary.
    provenance: BTreeMap<String, usize>,
}

impl Snapshot {
    fn take(layer: &Path, scratch: &Path) -> Result<Snapshot> {
        let mut snapshot = Snapshot { qcd: BTreeMap::new(), ew: BTreeMap::new(), provenance: BTreeMap::new() };
        if !layer.is_dir() {
            return Ok(snapshot);
        }
        let _lock = grown::lock(layer, false)?;
        for (system, mass, path) in grown::qcd_files(layer) {
            let file = BankFile::open(&path)?;
            let standard = qcd_standard(system, mass);
            let records: Vec<Stored> = grown::read_all(&file)?
                .into_iter()
                .filter(|r| r.head.verified_digits >= standard && r.head.point.first() == Some(&mass.pp4()))
                .collect();
            for record in &records {
                *snapshot.provenance.entry(provenance_key(&record.provenance)).or_insert(0) += 1;
            }
            if !records.is_empty() {
                snapshot.qcd.insert((system, mass), records);
            }
        }
        let bank = PointBank::new();
        for (_, path) in grown::ew_files(layer) {
            bank.load(&path)?;
        }
        for family in FAMILIES {
            let infos = bank.infos(family);
            if infos.is_empty() {
                continue;
            }
            for info in &infos {
                *snapshot.provenance.entry(provenance_key(&info.provenance)).or_insert(0) += 1;
            }
            let path = scratch.join(format!("{}_{}.pphj", grown::EW_STEM, family_name(family)));
            bank.save(family, &path)?;
            snapshot.ew.insert(family, (path, infos.len()));
        }
        Ok(snapshot)
    }

    fn records(&self) -> usize {
        self.qcd.values().map(Vec::len).sum::<usize>() + self.ew.values().map(|(_, n)| n).sum::<usize>()
    }
}

/// The README of a packed grid.
fn readme(manifest: &PackManifest, archive: &str) -> String {
    let mut text = format!(
        "{name}: a pp_hj grid packed with `pp_hj grids pack` ({kind})\n{rule}\n\n",
        name = manifest.name,
        kind = if manifest.kind == "full" { "a full grid" } else { "an overlay of grown records" },
        rule = "=".repeat(manifest.name.len() + 60)
    );
    if let Some(description) = &manifest.description {
        text.push_str(&format!("{description}\n\n"));
    }
    if let Some(author) = &manifest.author {
        text.push_str(&format!("Packed by: {author}\n"));
    }
    text.push_str(&format!(
        "Made with: pp_hj {} (commit {})\nBase grid: {} (digest {}{})\nRecords added to the base: {}\n\n",
        manifest.made_with.pp_hj,
        manifest.made_with.commit,
        manifest.base.name,
        manifest.base.digest,
        if manifest.base.official { ", the official package" } else { "" },
        manifest.grown.records
    ));
    text.push_str("Banks:\n");
    for bank in &manifest.banks {
        text.push_str(&format!(
            "  {:<32} {:>8} records ({} added)\n",
            bank.path, bank.records, bank.added
        ));
    }
    text.push_str(&format!(
        "\nInstall (pp_hj checks every file, then puts it into place):\n\n  pp_hj grids install {archive}\n\n"
    ));
    if manifest.kind == "full" {
        text.push_str(&format!(
            "or by hand:\n\n  tar -I zstd -xf {archive} -C /some/dir\n  cd /some/dir/{} && sha256sum -c SHA256SUMS\n  \
             export PP_HJ_CACHE_DIR=/some/dir/{}\n\n",
            manifest.name, manifest.name
        ));
    } else {
        text.push_str(
            "An overlay installs only on top of its base grid: pp_hj merges its records into the grown layer\n\
             (grown/) of the installed grid.\n\n",
        );
    }
    text.push_str(
        "PP_HJ_GRID.json describes the archive (base, banks, records added, provenance); every record\n\
         keeps its own provenance and error estimates. Format: docs/cache-format.md of pp_hj, section 15.\n\n\
         Licence: 0BSD, like pp_hj's code and grid. As a courtesy, please cite arXiv:2010.09451,\n\
         arXiv:2206.10490 and the boundary-condition dataset doi:10.14428/DVN/046TAO.\n",
    );
    text
}

/// Pack the grid into a deterministic `.tar.zst` (module documentation of [`super`]): the
/// full grid (the base layer with the grown records merged in: at a point present in both,
/// the more accurate record; the layout of the official package) or, with
/// [`PackOptions::grown_only`], an overlay of the grown records. Grown QCD records below
/// the grid's standard of accuracy are left out. The archive holds `PP_HJ_GRID.json`,
/// `README.txt` and `SHA256SUMS`; the same records give the same bytes (sorted entries,
/// fixed time, owner and mode). The grown layer is read under its shared lock, so runs
/// that grow the grid meanwhile do not disturb the snapshot (their later records are not
/// in it).
///
/// # Errors
/// No base grid for a full archive (or an interrupted installation), an output name that is
/// not `<name>.tar.zst`, nothing to pack, an I/O error; [`Error::Cancelled`] when the
/// monitor is cancelled.
pub fn pack(options: &PackOptions) -> Result<PackReport> {
    let clock = Instant::now();
    let directory = super::resolve(options.directory.as_deref())?;
    let file_name = options
        .output
        .file_name()
        .and_then(|n| n.to_str())
        .ok_or_else(|| Error::InvalidInput(format!("{} is not a file name", options.output.display())))?
        .to_owned();
    let name = file_name
        .strip_suffix(".tar.zst")
        .ok_or_else(|| Error::InvalidInput(format!("the archive's name must end in .tar.zst, got {file_name}")))?
        .to_owned();
    super::check_relative(&name)?;
    if name.len() > 64 || name.contains('/') {
        return Err(Error::InvalidInput(format!("the archive's name {name} is too long (64 characters at most)")));
    }
    let base = base_identity(&directory, options.grown_only)?;
    let parent = match options.output.parent() {
        Some(p) if !p.as_os_str().is_empty() => p.to_path_buf(),
        _ => PathBuf::from("."),
    };
    std::fs::create_dir_all(&parent)?;
    let scratch = parent.join(format!(".{name}.parts-{}", std::process::id()));
    if scratch.exists() {
        std::fs::remove_dir_all(&scratch)?;
    }
    std::fs::create_dir_all(&scratch)?;
    let result = pack_into(options, &directory, &name, &file_name, base, &scratch);
    let _ = std::fs::remove_dir_all(&scratch);
    let mut report = result?;
    report.seconds = clock.elapsed().as_secs_f64();
    Ok(report)
}

/// Add a file written into the scratch directory: its checksum and bank entry.
#[allow(clippy::too_many_arguments)]
fn add_new(
    banks: &mut Vec<PackedBank>,
    relative: String,
    path: PathBuf,
    family: String,
    mass: Option<String>,
    records: usize,
    base_records: usize,
    entries: &mut BTreeMap<String, Content>,
    sums: &mut BTreeMap<String, String>,
) -> Result<()> {
    crate::progress::report(|m| m.set_stage(Stage::Grid, format!("hashing {relative}")));
    let (bytes, sha256) = sha256_of_file(&path, &|_| {})?;
    banks.push(PackedBank {
        path: relative.clone(),
        family,
        mass,
        records,
        base_records,
        added: records.saturating_sub(base_records),
        bytes,
        sha256: sha256.clone(),
    });
    sums.insert(relative.clone(), sha256);
    entries.insert(relative, Content::File(path));
    Ok(())
}

fn pack_into(
    options: &PackOptions,
    directory: &Path,
    name: &str,
    file_name: &str,
    base: BaseIdentity,
    scratch: &Path,
) -> Result<PackReport> {
    crate::progress::report(|m| m.set_stage(Stage::Grid, "taking a snapshot of the grown layer"));
    let snapshot = Snapshot::take(&super::grown_layer(directory), scratch)?;
    if options.grown_only && snapshot.records() == 0 {
        return Err(Error::InvalidInput(format!(
            "the grid in {} has no grown records to pack (run with grow_grid=True / --grow-grid first)",
            directory.display()
        )));
    }
    let mut entries: BTreeMap<String, Content> = BTreeMap::new();
    let mut sums: BTreeMap<String, String> = BTreeMap::new();
    let mut banks: Vec<PackedBank> = Vec::new();
    if options.grown_only {
        for ((system, mass), records) in &snapshot.qcd {
            let relative = format!("{}/{}/{}-{}.pphj", super::GROWN, grown::QCD, system.name(), mass.name());
            let path = scratch.join(relative.replace('/', "_"));
            let layout = crate::cache::v2::Layout::qcd(*system)?;
            let (written, _) = grown::write_merged(&path, &layout, Vec::new(), records.clone())?;
            add_new(&mut banks, relative, path, system.name().into(), Some(mass.name().into()), written, 0, &mut entries, &mut sums)?;
        }
        for (family, (path, records)) in &snapshot.ew {
            let relative = format!("{}/{}_{}.pphj", super::GROWN, grown::EW_STEM, family_name(*family));
            add_new(&mut banks, relative, path.clone(), family_name(*family).into(), None, *records, 0, &mut entries, &mut sums)?;
        }
    } else {
        let listed = parse_sums(&std::fs::read_to_string(directory.join(SUMS))?)?;
        let mut ew_done: Vec<Family> = Vec::new();
        let mut qcd_done: Vec<(System, Mass)> = Vec::new();
        let mut changed_ew = false;
        let mut changed_qcd = false;
        let mut others: Vec<(String, String)> = Vec::new();
        for (relative, sum) in &listed {
            let path = directory.join(relative);
            if !relative.ends_with(".pphj") {
                others.push((relative.clone(), sum.clone()));
                continue;
            }
            crate::progress::check()?;
            let (family, mass, records) = describe_bank(&path)?;
            let grown_qcd = mass
                .as_deref()
                .and_then(|m| Mass::parse(m).ok())
                .and_then(|m| System::parse(&family).ok().map(|s| (s, m)))
                .filter(|key| !qcd_done.contains(key))
                .and_then(|key| snapshot.qcd.get(&key).map(|r| (key, r)));
            let grown_ew = crate::cache::parse_family(&family)
                .ok()
                .filter(|f| mass.is_none() && !ew_done.contains(f))
                .and_then(|f| snapshot.ew.get(&f).map(|r| (f, r)));
            if let Some((key, extra)) = grown_qcd {
                crate::progress::report(|m| m.set_stage(Stage::Grid, format!("merging the grown records into {relative}")));
                let out = scratch.join(relative.replace('/', "_"));
                let file = BankFile::open(&path)?;
                let (written, base_records) = grown::write_merged_streaming(&out, &file, extra.clone())?;
                qcd_done.push(key);
                changed_qcd = true;
                add_new(&mut banks, relative.clone(), out, family, mass, written, base_records, &mut entries, &mut sums)?;
            } else if let Some((f, (grown_path, _))) = grown_ew {
                crate::progress::report(|m| m.set_stage(Stage::Grid, format!("merging the grown records into {relative}")));
                let merged = PointBank::new();
                merged.load(&path)?;
                merged.load(grown_path)?;
                let out = scratch.join(relative.replace('/', "_"));
                merged.save(f, &out)?;
                ew_done.push(f);
                changed_ew = true;
                let written = merged.infos(f).len();
                add_new(&mut banks, relative.clone(), out, family, None, written, records, &mut entries, &mut sums)?;
            } else {
                let bytes = std::fs::metadata(&path)?.len();
                banks.push(PackedBank {
                    path: relative.clone(),
                    family,
                    mass,
                    records,
                    base_records: records,
                    added: 0,
                    bytes,
                    sha256: sum.clone(),
                });
                sums.insert(relative.clone(), sum.clone());
                entries.insert(relative.clone(), Content::File(path));
            }
        }
        // grown records of banks that the base lacks
        for ((system, mass), records) in &snapshot.qcd {
            if qcd_done.contains(&(*system, *mass)) {
                continue;
            }
            let relative = format!("qcd/{}-{}.pphj", system.name(), mass.name());
            let path = scratch.join(relative.replace('/', "_"));
            let layout = crate::cache::v2::Layout::qcd(*system)?;
            let (written, _) = grown::write_merged(&path, &layout, Vec::new(), records.clone())?;
            changed_qcd = true;
            add_new(&mut banks, relative, path, system.name().into(), Some(mass.name().into()), written, 0, &mut entries, &mut sums)?;
        }
        for (family, (path, records)) in &snapshot.ew {
            if ew_done.contains(family) {
                continue;
            }
            let relative = format!("{}-grown.pphj", family_name(*family));
            changed_ew = true;
            add_new(&mut banks, relative, path.clone(), family_name(*family).into(), None, *records, 0, &mut entries, &mut sums)?;
        }
        // the base's other files: its manifests stay only where they still describe the banks
        for (relative, sum) in others {
            let stale = (relative == "GRID_MANIFEST.json" && changed_ew)
                || (relative == "qcd/QCD_MANIFEST.json" && changed_qcd)
                || relative == "README.txt"
                || relative == MANIFEST;
            if !stale {
                entries.insert(relative.clone(), Content::File(directory.join(&relative)));
                sums.insert(relative, sum);
            }
        }
    }
    banks.sort_by(|a, b| a.path.cmp(&b.path));
    let manifest = PackManifest {
        schema: PACK_SCHEMA.into(),
        kind: if options.grown_only { "overlay" } else { "full" }.into(),
        name: name.to_owned(),
        description: options.description.clone().filter(|d| !d.trim().is_empty()),
        author: options.author.clone().filter(|a| !a.trim().is_empty()),
        made_with: MadeWith::this_build(),
        base,
        grown: GrownSummary {
            records: banks.iter().map(|b| b.added).sum(),
            provenance: snapshot.provenance.clone(),
        },
        banks,
    };
    let manifest_text = manifest.to_text().into_bytes();
    let readme_text = readme(&manifest, file_name).into_bytes();
    sums.insert(MANIFEST.into(), super::sha256_hex(&manifest_text));
    sums.insert("README.txt".into(), super::sha256_hex(&readme_text));
    let sums_text = format_sums(&sums.into_iter().collect::<Vec<_>>()).into_bytes();
    entries.insert(MANIFEST.into(), Content::Bytes(manifest_text));
    entries.insert("README.txt".into(), Content::Bytes(readme_text));
    entries.insert(SUMS.into(), Content::Bytes(sums_text));
    let total: u64 = entries
        .values()
        .map(|c| match c {
            Content::File(p) => std::fs::metadata(p).map(|m| m.len()).unwrap_or(0),
            Content::Bytes(b) => b.len() as u64,
        })
        .sum();
    crate::progress::report(|m| {
        m.set_stage(Stage::Grid, format!("compressing {} into {file_name}", human_bytes(total)));
        m.add_bytes(total);
    });
    let threads = options.threads.unwrap_or_else(|| {
        std::thread::available_parallelism().map_or(1, |n| n.get()).min(16) as u32
    });
    let (bytes, sha256) = write(
        &options.output,
        name,
        entries,
        &WriteOptions { level: options.level.unwrap_or(DEFAULT_LEVEL), threads },
    )?;
    Ok(PackReport {
        output: options.output.clone(),
        kind: manifest.kind.clone(),
        name: name.to_owned(),
        bytes,
        sha256: sha256.clone(),
        install_command: format!("pp_hj grids install {file_name} --sha256 {sha256}"),
        manifest,
        seconds: 0.0,
    })
}
