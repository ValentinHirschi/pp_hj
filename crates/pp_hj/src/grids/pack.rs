//! Packing the current grid into a shareable archive: [`pack`].

use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};
use std::time::Instant;

use serde::Serialize;

use super::archive::{Content, WriteOptions, write};
use super::grown::{self, Stored};
use super::layout::{Slot, classify};
use super::{
    BaseIdentity, GrownSummary, MANIFEST, MadeWith, OFFICIAL, PACK_SCHEMA, PackManifest, PackedBank, SUMS,
    describe_bank, format_sums, human_bytes, identify, parse_sums, provenance_key, qcd_standard, read_bounded,
    sha256_of_file,
};
use crate::cache::v2::{BankFile, Layout};
use crate::cache::{PointBank, family_name};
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
    /// The grown layer to pack (default: the grid's, `<grid>/grown`; the `grown_dir` of a
    /// campaign that grew a grid it could not write to).
    pub grown: Option<PathBuf>,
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
            grown: None,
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

/// The base identity of the grid in `directory`; an error without one (an overlay needs a
/// base its recipients can have: the official grid, or a grid installed from an archive).
fn base_identity(directory: &Path) -> Result<BaseIdentity> {
    let (kind, name, digest, manifest) = identify(directory)?;
    let no_base = || {
        Error::Cache(format!(
            "no base grid in {} ({SUMS} missing): install the official grid with `pp_hj grids fetch`, or pack \
             from the grid the records were grown on (--dir)",
            directory.display()
        ))
    };
    match (kind.as_str(), digest) {
        ("official", Some(digest)) => Ok(BaseIdentity {
            name: OFFICIAL.name.into(),
            official: true,
            digest,
            archive_sha256: Some(OFFICIAL.sha256.into()),
            ancestors: Vec::new(),
            manifests: BTreeMap::new(),
        }),
        ("enhanced", Some(digest)) => {
            let manifest = manifest.ok_or_else(no_base)?;
            let mut ancestors = vec![manifest.base.digest.clone()];
            ancestors.extend(manifest.base.ancestors.iter().cloned());
            Ok(BaseIdentity {
                name: name.unwrap_or(manifest.name),
                official: false,
                digest,
                archive_sha256: None,
                ancestors,
                manifests: BTreeMap::new(),
            })
        }
        ("unidentified", Some(digest)) => Ok(BaseIdentity {
            name: "unidentified".into(),
            official: false,
            digest,
            archive_sha256: None,
            ancestors: Vec::new(),
            manifests: BTreeMap::new(),
        }),
        ("incomplete", _) => Err(Error::Cache(format!(
            "an installation into {} was interrupted: finish it (pp_hj grids fetch or install) before packing",
            directory.display()
        ))),
        _ => Err(no_base()),
    }
}

/// The grown records of a grid, read and checked while the grown layer's lock is held.
struct Snapshot {
    /// QCD records at the grid's standard of accuracy, per system and mass.
    qcd: BTreeMap<(System, Mass), Vec<Stored>>,
    /// Electroweak records, per family.
    ew: BTreeMap<Family, PointBank>,
}

impl Snapshot {
    fn take(layer: &Path) -> Result<Snapshot> {
        let mut snapshot = Snapshot { qcd: BTreeMap::new(), ew: BTreeMap::new() };
        if !layer.is_dir() {
            return Ok(snapshot);
        }
        for (system, mass, path) in grown::qcd_files(layer) {
            let file = BankFile::open(&path)?;
            if file.layout != Layout::qcd(system)? {
                return Err(Error::Cache(format!("{}: not a bank of this build's {system} system", path.display())));
            }
            let standard = qcd_standard(system, mass);
            let records: Vec<Stored> = grown::read_all(&file)
                .map_err(|e| Error::Cache(format!("{}: {e}", path.display())))?
                .into_iter()
                .filter(|r| r.head.verified_digits >= standard && r.head.point.first() == Some(&mass.pp4()))
                .collect();
            if !records.is_empty() {
                snapshot.qcd.insert((system, mass), records);
            }
        }
        for (family, path) in grown::ew_files(layer) {
            // every record decoded and its accuracy claim checked
            PointBank::verify_file(&path, true).map_err(|e| Error::Cache(format!("{}: {e}", path.display())))?;
            let bank = PointBank::new();
            let report = bank.load(&path)?;
            if report.family != family {
                return Err(Error::Cache(format!("{}: not a {} bank", path.display(), family_name(family))));
            }
            if !bank.infos(family).is_empty() {
                snapshot.ew.insert(family, bank);
            }
        }
        Ok(snapshot)
    }

    fn records(&self) -> usize {
        self.qcd.values().map(Vec::len).sum::<usize>()
            + self.ew.iter().map(|(f, b)| b.infos(*f).len()).sum::<usize>()
    }
}

/// The identity key of a QCD record (point and root sheets).
fn qcd_key(stored: &Stored) -> (Vec<symbolica::domains::rational::Rational>, Vec<u8>) {
    (stored.head.point.clone(), stored.head.sheets.clone())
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
/// the grid's standard of accuracy are left out, and every grown record is decoded and its
/// accuracy claim checked. The archive holds `PP_HJ_GRID.json`, `README.txt` and
/// `SHA256SUMS`; the same records give the same bytes (sorted entries, fixed time, owner
/// and mode). For the whole pack the base is pinned (an installation cannot switch it
/// meanwhile: the commit lock is held shared, and every base file is hashed again and
/// compared with `SHA256SUMS`) and the grown layer's lock is held shared, so runs that
/// grow the grid wait for the pack and the snapshot is consistent.
///
/// # Errors
/// No base grid (or an interrupted installation), a changed base file, a grown record that
/// fails its checks, an output name that is not `<name>.tar.zst`, nothing to pack, an I/O
/// error; [`Error::Cancelled`] when the monitor is cancelled.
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
    super::check_relative(&name).map_err(|_| Error::InvalidInput(format!("{name:?} is not a plain archive name")))?;
    if name.len() > 64 || name.contains('/') {
        return Err(Error::InvalidInput(format!("the archive's name {name} is too long (64 characters at most)")));
    }
    // pin the base and the grown layer for the whole pack
    let _commit = super::reading(&directory)?;
    let layer = options.grown.clone().unwrap_or_else(|| super::grown_layer(&directory));
    let _grown = if layer.is_dir() { Some(grown::lock(&layer, false)?) } else { None };
    let base = base_identity(&directory)?;
    let parent = match options.output.parent() {
        Some(p) if !p.as_os_str().is_empty() => p.to_path_buf(),
        _ => PathBuf::from("."),
    };
    std::fs::create_dir_all(&parent)?;
    let scratch = parent.join(format!(".{name}.parts-{}", super::unique()));
    std::fs::create_dir_all(&scratch)?;
    let result = pack_into(options, &directory, &layer, &name, &file_name, base, &scratch);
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
    added: usize,
    entries: &mut BTreeMap<String, Content>,
    sums: &mut BTreeMap<String, String>,
) -> Result<()> {
    crate::progress::report(|m| m.set_stage(Stage::Grid, format!("hashing {relative}")));
    let (bytes, sha256) = sha256_of_file(&path, &|_| {})?;
    banks.push(PackedBank { path: relative.clone(), family, mass, records, base_records, added, bytes, sha256: sha256.clone() });
    sums.insert(relative.clone(), sha256);
    entries.insert(relative, Content::File(path));
    Ok(())
}

/// Hash the base files again (several at a time) and compare them with `SHA256SUMS`.
fn check_base(directory: &Path, listed: &[(String, String)]) -> Result<()> {
    let results: Vec<Result<()>> = std::thread::scope(|scope| {
        let handles: Vec<_> = listed
            .iter()
            .map(|(relative, expected)| {
                let monitor = crate::progress::current();
                scope.spawn(move || {
                    crate::progress::scoped(monitor.as_ref(), || {
                        let (_, sum) = sha256_of_file(&directory.join(relative), &|n| crate::progress::report(|m| m.bytes_done(n)))?;
                        if !sum.eq_ignore_ascii_case(expected) {
                            return Err(Error::Cache(format!(
                                "{relative}: SHA-256 {sum}, the grid's {SUMS} says {expected}: the base changed; \
                                 run `pp_hj grids verify` (nothing was packed)"
                            )));
                        }
                        Ok(())
                    })
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap_or_else(|p| std::panic::resume_unwind(p))).collect()
    });
    results.into_iter().collect()
}

fn pack_into(
    options: &PackOptions,
    directory: &Path,
    layer: &Path,
    name: &str,
    file_name: &str,
    mut base: BaseIdentity,
    scratch: &Path,
) -> Result<PackReport> {
    crate::progress::report(|m| m.set_stage(Stage::Grid, "reading and checking the grown layer"));
    let snapshot = Snapshot::take(layer)?;
    if options.grown_only && snapshot.records() == 0 {
        return Err(Error::InvalidInput(format!(
            "the grown layer {} has no grown records to pack (run with grow_grid=True / --grow-grid first)",
            layer.display()
        )));
    }
    let mut entries: BTreeMap<String, Content> = BTreeMap::new();
    let mut sums: BTreeMap<String, String> = BTreeMap::new();
    let mut banks: Vec<PackedBank> = Vec::new();
    // the provenance of the grown records that entered the archive
    let mut provenance: BTreeMap<String, usize> = BTreeMap::new();
    let mut count = |text: &str| *provenance.entry(provenance_key(text)).or_insert(0) += 1;
    if options.grown_only {
        for ((system, mass), records) in &snapshot.qcd {
            let relative = format!("{}/{}/{}-{}.pphj", super::GROWN, grown::QCD, system.name(), mass.name());
            let path = scratch.join(relative.replace('/', "_"));
            let layout = Layout::qcd(*system)?;
            for record in records {
                count(&record.provenance);
            }
            let (written, _) = grown::write_merged(&path, &layout, Vec::new(), records.clone())?;
            add_new(&mut banks, relative, path, system.name().into(), Some(mass.name().into()), written, 0, written, &mut entries, &mut sums)?;
        }
        for (family, bank) in &snapshot.ew {
            let relative = format!("{}/{}_{}.pphj", super::GROWN, grown::EW_STEM, family_name(*family));
            let path = scratch.join(relative.replace('/', "_"));
            bank.save(*family, &path)?;
            let infos = bank.infos(*family);
            for info in &infos {
                count(&info.provenance);
            }
            add_new(&mut banks, relative, path, family_name(*family).into(), None, infos.len(), 0, infos.len(), &mut entries, &mut sums)?;
        }
    } else {
        let listed = parse_sums(&read_bounded(&directory.join(SUMS), super::layout::MAX_METADATA_BYTES)?)?;
        crate::progress::report(|m| {
            m.set_stage(Stage::Grid, "checking the SHA-256 of the base");
            m.add_bytes(listed.iter().filter_map(|(p, _)| std::fs::metadata(directory.join(p)).ok()).map(|m| m.len()).sum());
        });
        check_base(directory, &listed)?;
        let mut changed_ew = false;
        let mut changed_qcd = false;
        // the electroweak base files of each family
        let mut ew_files: BTreeMap<Family, Vec<String>> = BTreeMap::new();
        for (relative, _) in &listed {
            if let Some(Slot::Electroweak(family)) = classify(relative) {
                ew_files.entry(family).or_default().push(relative.clone());
            }
        }
        // the grown electroweak records new to the base (at points it lacks or holds less
        // accurately), merged into the family's first base file or a file of their own
        let mut ew_new: BTreeMap<Family, PointBank> = BTreeMap::new();
        for (family, grown_bank) in &snapshot.ew {
            let known = PointBank::new();
            for relative in ew_files.get(family).into_iter().flatten() {
                known.load(directory.join(relative))?;
            }
            let held: HashMap<String, u32> = known
                .infos(*family)
                .iter()
                .map(|i| (format!("{:?}{:?}", i.point, i.root_sheets), i.verified_digits))
                .collect();
            let new = grown_bank.filtered(|i| {
                held.get(&format!("{:?}{:?}", i.point, i.root_sheets)).is_none_or(|&digits| digits < i.verified_digits)
            })?;
            if !new.infos(*family).is_empty() {
                ew_new.insert(*family, new);
            }
        }
        for (relative, sum) in &listed {
            let path = directory.join(relative);
            let slot = classify(relative);
            crate::progress::check()?;
            match slot {
                Some(Slot::Qcd(system, mass)) if snapshot.qcd.contains_key(&(system, mass)) => {
                    crate::progress::report(|m| m.set_stage(Stage::Grid, format!("merging the grown records into {relative}")));
                    let extra = snapshot.qcd[&(system, mass)].clone();
                    let file = BankFile::open(&path)?;
                    let held: HashMap<(Vec<symbolica::domains::rational::Rational>, Vec<u8>), u32> = file
                        .index
                        .iter()
                        .map(|e| ((e.head.point.clone(), e.head.sheets.clone()), e.head.verified_digits))
                        .collect();
                    let mut entered = 0;
                    for record in &extra {
                        if held.get(&qcd_key(record)).is_none_or(|&digits| digits < record.head.verified_digits) {
                            count(&record.provenance);
                            entered += 1;
                        }
                    }
                    let out = scratch.join(relative.replace('/', "_"));
                    let (written, base_records) = grown::write_merged_streaming(&out, &file, extra)?;
                    changed_qcd = true;
                    add_new(&mut banks, relative.clone(), out, system.name().into(), Some(mass.name().into()), written, base_records, entered, &mut entries, &mut sums)?;
                }
                Some(Slot::Electroweak(family))
                    if ew_new.contains_key(&family) && ew_files.get(&family).and_then(|f| f.first()) == Some(relative) =>
                {
                    crate::progress::report(|m| m.set_stage(Stage::Grid, format!("merging the grown records into {relative}")));
                    let new = ew_new.remove(&family).expect("checked");
                    let merged = PointBank::new();
                    merged.load(&path)?;
                    let base_records = merged.infos(family).len();
                    let new_infos = new.infos(family);
                    for info in &new_infos {
                        count(&info.provenance);
                    }
                    merged.extend(&new)?;
                    let out = scratch.join(relative.replace('/', "_"));
                    merged.save(family, &out)?;
                    changed_ew = true;
                    let written = merged.infos(family).len();
                    add_new(&mut banks, relative.clone(), out, family_name(family).into(), None, written, base_records, new_infos.len(), &mut entries, &mut sums)?;
                }
                Some(slot) if slot.is_bank() => {
                    let (family, mass, records) = describe_bank(&path)?;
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
                // metadata: kept below
                Some(_) => {}
                None => {
                    return Err(Error::Cache(format!("{relative} (listed in {SUMS}) is not part of a grid's layout")));
                }
            }
        }
        // grown records of banks the base lacks
        for ((system, mass), records) in &snapshot.qcd {
            let relative = format!("qcd/{}-{}.pphj", system.name(), mass.name());
            if listed.iter().any(|(p, _)| *p == relative) {
                continue;
            }
            let path = scratch.join(relative.replace('/', "_"));
            let layout = Layout::qcd(*system)?;
            for record in records {
                count(&record.provenance);
            }
            let (written, _) = grown::write_merged(&path, &layout, Vec::new(), records.clone())?;
            changed_qcd = true;
            add_new(&mut banks, relative, path, system.name().into(), Some(mass.name().into()), written, 0, written, &mut entries, &mut sums)?;
        }
        for (family, new) in ew_new {
            let relative = format!("{}-grown.pphj", family_name(family));
            let path = scratch.join(&relative);
            new.save(family, &path)?;
            let infos = new.infos(family);
            for info in &infos {
                count(&info.provenance);
            }
            changed_ew = true;
            add_new(&mut banks, relative, path, family_name(family).into(), None, infos.len(), 0, infos.len(), &mut entries, &mut sums)?;
        }
        // the base's other files: its manifests stay where they still describe the banks;
        // the others are referenced by digest
        for (relative, sum) in &listed {
            if classify(relative) != Some(Slot::Metadata) {
                continue;
            }
            let stale = (relative == "GRID_MANIFEST.json" && changed_ew) || (relative == "qcd/QCD_MANIFEST.json" && changed_qcd);
            if stale {
                base.manifests.insert(relative.clone(), sum.clone());
            } else if !matches!(relative.as_str(), "README.txt" | MANIFEST | SUMS) {
                entries.insert(relative.clone(), Content::File(directory.join(relative)));
                sums.insert(relative.clone(), sum.clone());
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
        grown: GrownSummary { records: banks.iter().map(|b| b.added).sum(), provenance },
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
    let threads = options.threads.unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |n| n.get()).min(16) as u32);
    let (bytes, sha256) = write(&options.output, name, entries, &WriteOptions { level: options.level.unwrap_or(DEFAULT_LEVEL), threads })?;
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
