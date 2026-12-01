//! Installing a grid: [`fetch`] (the official package) and [`install`] (any archive made
//! by pp_hj: the official package, an enhanced full grid, an overlay).
//!
//! The work directory `<grid>/.pp_hj-grids/` holds the download (`download/`, resumed after
//! an interruption), the extracted files (`staging/`) and, while files are put into place,
//! the journal `commit.json`. The order of the steps:
//!
//! 1. finish an installation that an earlier run left in its last step (the journal);
//! 2. download into `download/<name>.part` (curl, resumed) and rename it when complete;
//! 3. check the archive's size and SHA-256 (the official identity, or `--sha256`);
//! 4. extract it into `staging/` (streaming, every file hashed as it is written);
//! 5. check every file against the archive's `SHA256SUMS` (and, for the official package,
//!    against the identity compiled into pp_hj), and open every bank: its family and
//!    fingerprint must be this build's, its record count the manifest's;
//! 6. a full grid: write the journal, remove the old `SHA256SUMS`, rename every file into
//!    place (`SHA256SUMS` last), remove the files of the old base layer that the new one
//!    lacks, remove the journal; an overlay: merge its records into the grown layer;
//! 7. remove `staging/` and, unless kept, a downloaded archive.
//!
//! Nothing is put into place before step 6, and step 6 is completed by the next run if it
//! is interrupted; [`super::status`] reports such a grid as `incomplete`. One installation
//! runs at a time per grid (a lock on the work directory).

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{File, OpenOptions};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{Duration, Instant};

use serde::{Deserialize, Serialize};

use super::archive::{extract, sync_directory};
use super::{
    BaseIdentity, MANIFEST, MadeWith, OFFICIAL, PackManifest, SUMS, WORK, describe_bank, grid_digest, grown,
    human_bytes, identify, parse_sums, sha256_of_file,
};
use crate::cache::PointBank;
use crate::cache::v2::{BankFile, Layout};
use crate::masters::System;
use crate::masters::banks::Mass;
use crate::progress::Stage;
use crate::{Error, Result};

/// The journal of an installation's last step.
pub(crate) const JOURNAL: &str = "commit.json";

/// Options of [`fetch`].
#[derive(Clone, Debug, Default)]
pub struct FetchOptions {
    /// The grid directory (default [`super::default_dir`]: `$PP_HJ_CACHE_DIR`, else the
    /// data directory).
    pub directory: Option<PathBuf>,
    /// A copy of the official archive on disk, used instead of the download (checked the
    /// same way, never deleted).
    pub from: Option<PathBuf>,
    /// Another URL of the official archive (a mirror).
    pub url: Option<String>,
    /// Keep the downloaded archive (in `<grid>/.pp_hj-grids/download/`).
    pub keep: bool,
    /// Install again even when the official grid is installed and checks out.
    pub force: bool,
}

/// Options of [`install`].
#[derive(Clone, Debug, Default)]
pub struct InstallOptions {
    /// The grid directory (default [`super::default_dir`]).
    pub directory: Option<PathBuf>,
    /// The archive's SHA-256, checked before anything is extracted.
    pub sha256: Option<String>,
    /// Keep an archive downloaded from a URL.
    pub keep: bool,
}

/// One bank of an installation ([`InstallReport::banks`]).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct InstalledBank {
    /// Path inside the grid.
    pub path: String,
    /// Family or system.
    pub family: String,
    /// For a QCD bank: `top` or `bottom`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mass: Option<String>,
    /// Records in the file.
    pub records: usize,
    /// Records added to the base (an enhanced grid: its grown records; an overlay: the
    /// records new to the local grown layer).
    pub added: usize,
}

/// What [`fetch`] or [`install`] did.
#[derive(Clone, Debug, Serialize)]
pub struct InstallReport {
    /// The grid directory.
    pub directory: PathBuf,
    /// `installed`, `present` (the official grid was installed and checks out already),
    /// `merged` (an overlay) or `finished` (an interrupted installation was completed).
    pub action: String,
    /// `official`, `full` (an enhanced grid) or `overlay`.
    pub kind: String,
    /// The name of what was installed.
    pub name: String,
    /// The archive: path, size and SHA-256.
    pub archive: Option<ArchiveFile>,
    /// For an enhanced grid or an overlay: the base it extends.
    pub base: Option<BaseIdentity>,
    /// Who made it, as they gave it.
    pub author: Option<String>,
    /// Its description.
    pub description: Option<String>,
    /// What made it.
    pub made_with: Option<MadeWith>,
    /// The banks.
    pub banks: Vec<InstalledBank>,
    /// Seconds per step: `download`, `check`, `extract`, `verify`, `install`.
    pub seconds: BTreeMap<String, f64>,
    /// Notes (a resumed download, a completed earlier installation, a deleted archive).
    pub notes: Vec<String>,
}

/// An archive file.
#[derive(Clone, Debug, Serialize)]
pub struct ArchiveFile {
    /// Where it is (or was).
    pub path: PathBuf,
    /// Size in bytes.
    pub bytes: u64,
    /// SHA-256.
    pub sha256: String,
    /// Whether it was deleted after the installation.
    pub deleted: bool,
}

/// The journal: files to move from `staging/` into place (in order), files to remove.
#[derive(Clone, Debug, Serialize, Deserialize)]
struct Journal {
    files: Vec<String>,
    remove: Vec<String>,
}

/// The exclusive lock of an installation in `directory`.
fn lock_work(directory: &Path) -> Result<File> {
    let work = directory.join(WORK);
    std::fs::create_dir_all(&work)?;
    let file = OpenOptions::new().read(true).write(true).create(true).truncate(false).open(work.join("lock"))?;
    match file.try_lock() {
        Ok(()) => Ok(file),
        Err(std::fs::TryLockError::WouldBlock) => Err(Error::Unsupported(format!(
            "another installation into {} is running; wait for it to finish",
            directory.display()
        ))),
        Err(std::fs::TryLockError::Error(error)) if crate::cache::lock_unsupported(&error) => Ok(file),
        Err(std::fs::TryLockError::Error(error)) => Err(error.into()),
    }
}

/// Finish the journal of an interrupted installation, if there is one.
fn finish_journal(directory: &Path) -> Result<bool> {
    let work = directory.join(WORK);
    let path = work.join(JOURNAL);
    let text = match std::fs::read_to_string(&path) {
        Ok(text) => text,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(false),
        Err(error) => return Err(error.into()),
    };
    let journal: Journal = serde_json::from_str(&text)
        .map_err(|e| Error::Cache(format!("{}: unreadable journal ({e}); remove {} and install again", path.display(), work.display())))?;
    let staging = work.join("staging");
    for file in &journal.files {
        let from = staging.join(file);
        let to = directory.join(file);
        if from.is_file() {
            if let Some(parent) = to.parent() {
                std::fs::create_dir_all(parent)?;
            }
            std::fs::rename(&from, &to)?;
        } else if !to.is_file() {
            return Err(Error::Cache(format!(
                "the interrupted installation into {} lost {file}; remove {} and install again",
                directory.display(),
                work.display()
            )));
        }
    }
    for file in &journal.remove {
        match std::fs::remove_file(directory.join(file)) {
            Ok(()) => {}
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => {}
            Err(error) => return Err(error.into()),
        }
    }
    sync_directory(directory);
    std::fs::remove_file(&path)?;
    let _ = std::fs::remove_dir_all(&staging);
    Ok(true)
}

/// Download `url` into `target` (through `target.part`, resumed), reporting the bytes.
fn download(url: &str, target: &Path, expected: Option<u64>) -> Result<()> {
    let part = target.with_file_name(format!(
        "{}.part",
        target.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default()
    ));
    if let Some(parent) = part.parent() {
        std::fs::create_dir_all(parent)?;
    }
    if let Some(expected) = expected
        && std::fs::metadata(&part).is_ok_and(|m| m.len() > expected)
    {
        std::fs::remove_file(&part)?;
    }
    let start = std::fs::metadata(&part).map(|m| m.len()).unwrap_or(0);
    crate::progress::report(|m| {
        m.set_stage(Stage::Grid, format!("downloading {url}"));
        if let Some(expected) = expected {
            m.add_bytes(expected);
            m.bytes_done(start);
        }
    });
    let mut child = Command::new("curl")
        .args(["--fail", "--location", "--silent", "--show-error", "--retry", "5", "--retry-delay", "5"])
        .args(["--continue-at", "-", "--output"])
        .arg(&part)
        .arg(url)
        .spawn()
        .map_err(|error| {
            if error.kind() == std::io::ErrorKind::NotFound {
                Error::Unsupported(format!(
                    "curl is not installed: download {url} by hand and install it with `pp_hj grids install FILE`"
                ))
            } else {
                Error::Io(error)
            }
        })?;
    let mut reported = start;
    let status = loop {
        if let Some(status) = child.try_wait()? {
            break status;
        }
        if crate::progress::cancelled() {
            let _ = child.kill();
            let _ = child.wait();
            return Err(Error::Cancelled(format!(
                "the download of {url} was interrupted; {} is kept, and the next run resumes it",
                part.display()
            )));
        }
        std::thread::sleep(Duration::from_millis(200));
        let now = std::fs::metadata(&part).map(|m| m.len()).unwrap_or(reported);
        if now > reported {
            crate::progress::report(|m| m.bytes_done(now - reported));
            reported = now;
        }
    };
    if !status.success() {
        return Err(Error::Cache(format!(
            "downloading {url} failed (curl exit status {}); run the command again to resume",
            status.code().map_or_else(|| "killed".to_string(), |c| c.to_string())
        )));
    }
    std::fs::rename(&part, target)?;
    Ok(())
}

/// Check the archive's size and SHA-256.
fn check_archive(path: &Path, bytes: Option<u64>, sha256: Option<&str>) -> Result<(u64, String)> {
    let size = std::fs::metadata(path)?.len();
    if let Some(bytes) = bytes
        && size != bytes
    {
        return Err(Error::Cache(format!(
            "{}: {size} bytes, expected {bytes} ({}): an incomplete or different file",
            path.display(),
            human_bytes(bytes)
        )));
    }
    crate::progress::report(|m| {
        m.set_stage(Stage::Grid, format!("checking the SHA-256 of {}", path.display()));
        m.add_bytes(size);
    });
    let (_, sum) = sha256_of_file(path, &|n| crate::progress::report(|m| m.bytes_done(n)))?;
    if let Some(expected) = sha256
        && !sum.eq_ignore_ascii_case(expected)
    {
        return Err(Error::Cache(format!(
            "{}: SHA-256 {sum}, expected {expected}: a damaged or different file (nothing was installed)",
            path.display()
        )));
    }
    Ok((size, sum))
}

/// The family, mass and records of a bank, checked: it opens as a bank of this build (the
/// family's fingerprint), and a QCD bank lies at one grid mass.
fn check_bank(path: &Path, relative: &str) -> Result<(String, Option<String>, usize)> {
    describe_bank(path).map_err(|error| {
        Error::Cache(format!("{relative} is a foreign or damaged bank: {error} (nothing was installed)"))
    })
}

/// What a staged archive is, from its files.
enum Kind {
    Official,
    Full(PackManifest),
    Overlay(PackManifest),
}

/// Check the staged files: `SHA256SUMS` against the extracted files, the official identity
/// or the manifest, every bank. Returns the kind and the banks.
fn check_staged(staging: &Path, files: &BTreeMap<String, (u64, String)>, archive_sha256: &str) -> Result<(Kind, Vec<InstalledBank>)> {
    let sums_text = std::fs::read_to_string(staging.join(SUMS))
        .map_err(|_| Error::Cache(format!("the archive has no {SUMS}: not a grid made by pp_hj (nothing was installed)")))?;
    let listed = parse_sums(&sums_text)?;
    for (path, sum) in &listed {
        match files.get(path) {
            Some((_, actual)) if actual == sum => {}
            Some((_, actual)) => {
                return Err(Error::Cache(format!(
                    "{path}: SHA-256 {actual}, the archive's {SUMS} says {sum}: a damaged archive (nothing was installed)"
                )));
            }
            None => return Err(Error::Cache(format!("{path} is listed in {SUMS} but missing (nothing was installed)"))),
        }
    }
    for path in files.keys() {
        if path != SUMS && !listed.iter().any(|(p, _)| p == path) {
            return Err(Error::Cache(format!("{path} is not listed in the archive's {SUMS} (nothing was installed)")));
        }
    }
    let digest = super::sha256_hex(sums_text.as_bytes());
    let kind = if digest == OFFICIAL.digest || archive_sha256 == OFFICIAL.sha256 {
        for file in OFFICIAL.files {
            match files.get(file.path) {
                Some((bytes, sum)) if *bytes == file.bytes && sum == file.sha256 => {}
                _ => {
                    return Err(Error::Cache(format!(
                        "{} differs from the official package's (nothing was installed)",
                        file.path
                    )));
                }
            }
        }
        Kind::Official
    } else {
        let text = std::fs::read_to_string(staging.join(MANIFEST)).map_err(|_| {
            Error::Cache(format!(
                "the archive is neither the official package nor a grid packed by pp_hj (no {MANIFEST}); \
                 nothing was installed"
            ))
        })?;
        let manifest = PackManifest::parse(&text)?;
        for bank in &manifest.banks {
            match files.get(&bank.path) {
                Some((bytes, sum)) if *bytes == bank.bytes && sum == &bank.sha256 => {}
                _ => {
                    return Err(Error::Cache(format!(
                        "{}: not the file its {MANIFEST} describes (nothing was installed)",
                        bank.path
                    )));
                }
            }
        }
        if manifest.kind == "full" { Kind::Full(manifest) } else { Kind::Overlay(manifest) }
    };
    let mut banks = Vec::new();
    for path in files.keys().filter(|p| p.ends_with(".pphj")) {
        crate::progress::check()?;
        crate::progress::report(|m| m.set_stage(Stage::Grid, format!("opening {path}")));
        let (family, mass, records) = check_bank(&staging.join(path), path)?;
        let (expected, added) = match &kind {
            Kind::Official => (OFFICIAL.file(path).and_then(|f| f.records), 0),
            Kind::Full(manifest) | Kind::Overlay(manifest) => {
                let packed = manifest.banks.iter().find(|b| &b.path == path);
                if let Some(packed) = packed
                    && (packed.family != family || packed.mass != mass)
                {
                    return Err(Error::Cache(format!(
                        "{path} is a foreign bank: a {family}{} bank where its manifest says {}{} (nothing was installed)",
                        mass.as_deref().map(|m| format!(" {m}")).unwrap_or_default(),
                        packed.family,
                        packed.mass.as_deref().map(|m| format!(" {m}")).unwrap_or_default()
                    )));
                }
                (packed.map(|b| b.records), packed.map_or(0, |b| b.added))
            }
        };
        // a bank where the layout puts another family
        let qcd_place = path.starts_with("qcd/") || path.starts_with(&format!("{}/qcd/", super::GROWN));
        if qcd_place != family.starts_with("qcd") {
            return Err(Error::Cache(format!(
                "{path} is a foreign bank: a {family} bank in the place of {} banks (nothing was installed)",
                if qcd_place { "QCD" } else { "electroweak" }
            )));
        }
        if let Some(expected) = expected
            && expected != records
        {
            return Err(Error::Cache(format!(
                "{path}: {records} records, its manifest says {expected} (nothing was installed)"
            )));
        }
        if expected.is_none() {
            return Err(Error::Cache(format!("{path} is not described by the archive's manifest (nothing was installed)")));
        }
        let overlay = matches!(kind, Kind::Overlay(_));
        let in_grown = path.starts_with(&format!("{}/", super::GROWN));
        if overlay != in_grown {
            return Err(Error::Cache(format!(
                "{path}: an overlay holds only grown/ files, a full grid none (nothing was installed)"
            )));
        }
        banks.push(InstalledBank { path: path.clone(), family, mass, records, added });
    }
    Ok((kind, banks))
}

/// Merge the staged overlay's records into the grown layer of `directory`. Returns the
/// records new to the layer per bank.
fn merge_overlay(directory: &Path, staging: &Path, banks: &mut [InstalledBank]) -> Result<()> {
    let layer = super::grown_layer(directory);
    std::fs::create_dir_all(&layer)?;
    for bank in banks.iter_mut() {
        crate::progress::report(|m| m.set_stage(Stage::Grid, format!("merging {}", bank.path)));
        let source = staging.join(&bank.path);
        if bank.family.starts_with("qcd") {
            let file = BankFile::open(&source)?;
            let system = System::parse(&file.layout.name)?;
            if file.layout != Layout::qcd(system)? {
                return Err(Error::Cache(format!("{}: not a bank of this build's {system} system", bank.path)));
            }
            let mass = bank
                .mass
                .as_deref()
                .map(Mass::parse)
                .transpose()?
                .ok_or_else(|| Error::Cache(format!("{}: an empty QCD bank", bank.path)))?;
            // records the base layer holds at least as accurately add nothing
            let base_path = directory.join("qcd").join(format!("{}-{}.pphj", system.name(), mass.name()));
            let mut known: BTreeMap<(Vec<symbolica::domains::rational::Rational>, Vec<u8>), u32> = BTreeMap::new();
            if let Ok(base) = BankFile::open(&base_path) {
                for entry in &base.index {
                    known.insert((entry.head.point.clone(), entry.head.sheets.clone()), entry.head.verified_digits);
                }
            }
            let records: Vec<_> = grown::read_all(&file)?
                .into_iter()
                .filter(|r| {
                    known
                        .get(&(r.head.point.clone(), r.head.sheets.clone()))
                        .is_none_or(|&digits| digits < r.head.verified_digits)
                })
                .collect();
            bank.added = if records.is_empty() { 0 } else { grown::merge_qcd_stored(&layer, system, mass, records)?.added };
        } else {
            let incoming = PointBank::new();
            let report = incoming.load(&source)?;
            // records the base layer holds at least as accurately add nothing
            let base = PointBank::new();
            for path in super::bank_files_under(directory)? {
                if !path.contains('/') && super::describe_bank(&directory.join(&path)).is_ok_and(|(f, _, _)| f == bank.family) {
                    base.load(directory.join(&path))?;
                }
            }
            let known: BTreeMap<String, u32> = base
                .infos(report.family)
                .iter()
                .map(|i| (format!("{:?}{:?}", i.point, i.root_sheets), i.verified_digits))
                .collect();
            let new = incoming.filtered(|i| {
                known.get(&format!("{:?}{:?}", i.point, i.root_sheets)).is_none_or(|&digits| digits < i.verified_digits)
            })?;
            bank.added = if new.infos(report.family).is_empty() {
                0
            } else {
                let target = layer.join(format!("{}_{}.pphj", grown::EW_STEM, bank.family));
                new.append(report.family, &target)?.appended
            };
        }
    }
    Ok(())
}

/// The base identity of the grid in `directory`, and that of its own base (an enhanced
/// grid's), for the check of an overlay.
fn installed_bases(directory: &Path) -> Result<Vec<String>> {
    let mut out = Vec::new();
    if let Some(digest) = grid_digest(directory)? {
        out.push(digest);
    }
    if let Ok((_, _, _, Some(manifest))) = identify(directory) {
        out.push(manifest.base.digest);
    }
    Ok(out)
}

/// Install the extracted, checked archive.
fn install_staged(
    directory: &Path,
    archive: &Path,
    archive_sha256: &str,
    report: &mut InstallReport,
) -> Result<()> {
    let work = directory.join(WORK);
    let staging = work.join("staging");
    if staging.exists() {
        std::fs::remove_dir_all(&staging)?;
    }
    let clock = Instant::now();
    let size = std::fs::metadata(archive)?.len();
    crate::progress::report(|m| {
        m.set_stage(Stage::Grid, format!("extracting {}", archive.display()));
        m.add_bytes(size);
    });
    let extracted = match extract(archive, &staging) {
        Ok(extracted) => extracted,
        Err(error) => {
            let _ = std::fs::remove_dir_all(&staging);
            return Err(error);
        }
    };
    report.seconds.insert("extract".into(), clock.elapsed().as_secs_f64());
    let clock = Instant::now();
    let checked = check_staged(&staging, &extracted.files, archive_sha256);
    let (kind, mut banks) = match checked {
        Ok(checked) => checked,
        Err(error) => {
            let _ = std::fs::remove_dir_all(&staging);
            return Err(error);
        }
    };
    report.seconds.insert("verify".into(), clock.elapsed().as_secs_f64());
    report.name = extracted.top.clone();
    let clock = Instant::now();
    match kind {
        Kind::Overlay(manifest) => {
            let bases = installed_bases(directory)?;
            if !bases.contains(&manifest.base.digest) {
                let _ = std::fs::remove_dir_all(&staging);
                return Err(Error::Cache(format!(
                    "the overlay {} extends the grid {} (digest {}), which is not the grid installed in {} ({}): \
                     install that grid first, or ask for a full archive (nothing was installed)",
                    manifest.name,
                    manifest.base.name,
                    &manifest.base.digest[..12.min(manifest.base.digest.len())],
                    directory.display(),
                    if bases.is_empty() { "no grid".to_string() } else { format!("digest {}", &bases[0][..12]) }
                )));
            }
            merge_overlay(directory, &staging, &mut banks)?;
            report.kind = "overlay".into();
            report.action = "merged".into();
            report.base = Some(manifest.base.clone());
            report.author = manifest.author.clone();
            report.description = manifest.description.clone();
            report.made_with = Some(manifest.made_with.clone());
            let _ = std::fs::remove_dir_all(&staging);
        }
        kind => {
            // the old base layer's files that the new one lacks
            let new: BTreeSet<&String> = extracted.files.keys().collect();
            let mut remove: Vec<String> = Vec::new();
            if let Ok(text) = std::fs::read_to_string(directory.join(SUMS)) {
                for (path, _) in parse_sums(&text).unwrap_or_default() {
                    if !new.contains(&path) {
                        remove.push(path);
                    }
                }
            }
            if !new.contains(&MANIFEST.to_string()) && directory.join(MANIFEST).is_file() {
                remove.push(MANIFEST.into());
            }
            let mut files: Vec<String> = extracted.files.keys().filter(|p| p.as_str() != SUMS).cloned().collect();
            files.push(SUMS.into());
            let journal = Journal { files, remove };
            super::write_atomic(
                &work.join(JOURNAL),
                serde_json::to_string_pretty(&journal).expect("a journal serialises").as_bytes(),
            )?;
            match std::fs::remove_file(directory.join(SUMS)) {
                Ok(()) => {}
                Err(error) if error.kind() == std::io::ErrorKind::NotFound => {}
                Err(error) => return Err(error.into()),
            }
            crate::progress::report(|m| m.set_stage(Stage::Grid, "putting the files into place"));
            finish_journal(directory)?;
            report.action = "installed".into();
            match kind {
                Kind::Official => {
                    report.kind = "official".into();
                }
                Kind::Full(manifest) => {
                    report.kind = "full".into();
                    report.base = Some(manifest.base.clone());
                    report.author = manifest.author.clone();
                    report.description = manifest.description.clone();
                    report.made_with = Some(manifest.made_with.clone());
                }
                Kind::Overlay(_) => unreachable!("handled above"),
            }
        }
    }
    report.seconds.insert("install".into(), clock.elapsed().as_secs_f64());
    report.banks = banks;
    Ok(())
}

fn new_report(directory: &Path) -> InstallReport {
    InstallReport {
        directory: directory.to_path_buf(),
        action: String::new(),
        kind: String::new(),
        name: String::new(),
        archive: None,
        base: None,
        author: None,
        description: None,
        made_with: None,
        banks: Vec::new(),
        seconds: BTreeMap::new(),
        notes: Vec::new(),
    }
}

/// Install the official grid (module documentation): download
/// [`OFFICIAL`]`.url` (or use [`FetchOptions::from`]), check its size and SHA-256, extract,
/// check every file and bank, put the files into place, delete the download unless kept.
/// When the official grid is installed already and its quick checks pass, nothing is
/// downloaded (unless [`FetchOptions::force`]). Progress is reported in bytes
/// ([`crate::progress`]); a cancellation stops the download (kept, to be resumed) or the
/// extraction (nothing installed).
///
/// # Errors
/// A failed or interrupted download, a file that is not the official archive, a damaged
/// archive, an I/O error; [`Error::Cancelled`] when the monitor is cancelled.
pub fn fetch(options: &FetchOptions) -> Result<InstallReport> {
    let directory = match &options.directory {
        Some(directory) => directory.clone(),
        None => super::default_dir()?,
    };
    std::fs::create_dir_all(&directory)?;
    let _lock = lock_work(&directory)?;
    let mut report = new_report(&directory);
    report.kind = "official".into();
    report.name = OFFICIAL.name.into();
    if finish_journal(&directory)? {
        report.notes.push("completed an interrupted installation".into());
    }
    if !options.force {
        let state = super::status(Some(&directory))?;
        if state.kind == "official" && state.ok {
            report.action = "present".into();
            report.banks = state
                .banks
                .iter()
                .filter(|b| b.layer == "base")
                .map(|b| InstalledBank {
                    path: b.path.clone(),
                    family: b.family.clone(),
                    mass: b.mass.clone(),
                    records: b.records,
                    added: 0,
                })
                .collect();
            report.notes.push("the official grid is installed and its files are present; `pp_hj grids verify` checks their SHA-256".into());
            return Ok(report);
        }
    }
    let downloads = directory.join(WORK).join("download");
    let (archive, downloaded) = match &options.from {
        Some(path) => (path.clone(), false),
        None => {
            let target = downloads.join(OFFICIAL.archive);
            if !target.is_file() {
                let clock = Instant::now();
                let url = options.url.as_deref().unwrap_or(OFFICIAL.url);
                if target.with_file_name(format!("{}.part", OFFICIAL.archive)).is_file() {
                    report.notes.push("resumed an interrupted download".into());
                }
                download(url, &target, Some(OFFICIAL.bytes))?;
                report.seconds.insert("download".into(), clock.elapsed().as_secs_f64());
            } else {
                report.notes.push(format!("used the download kept in {}", target.display()));
            }
            (target, true)
        }
    };
    let clock = Instant::now();
    let checked = check_archive(&archive, Some(OFFICIAL.bytes), Some(OFFICIAL.sha256));
    if checked.is_err() && downloaded {
        // a complete download that is not the archive: start afresh next time
        let _ = std::fs::remove_file(&archive);
    }
    let (bytes, sha256) = checked?;
    report.seconds.insert("check".into(), clock.elapsed().as_secs_f64());
    install_staged(&directory, &archive, &sha256, &mut report)?;
    let deleted = downloaded && !options.keep;
    if deleted {
        std::fs::remove_file(&archive)?;
        let _ = std::fs::remove_dir(&downloads);
        report.notes.push(format!("deleted the download ({}); --keep keeps it", human_bytes(bytes)));
    }
    report.archive = Some(ArchiveFile { path: archive, bytes, sha256, deleted });
    Ok(report)
}

/// Install an archive given by path or URL (module documentation): the official package
/// or an enhanced full grid replace the base layer, an overlay is merged into the grown
/// layer (after checking that it extends the installed grid). The report says what was
/// installed: the base, the records added per bank, and who and what made it.
///
/// # Errors
/// As [`fetch`]; a wrong `sha256`, an archive that pp_hj did not make, a foreign or damaged
/// bank, an overlay of another base.
pub fn install(source: &str, options: &InstallOptions) -> Result<InstallReport> {
    let directory = match &options.directory {
        Some(directory) => directory.clone(),
        None => super::default_dir()?,
    };
    std::fs::create_dir_all(&directory)?;
    let _lock = lock_work(&directory)?;
    let mut report = new_report(&directory);
    if finish_journal(&directory)? {
        report.notes.push("completed an interrupted installation".into());
    }
    let url = source.starts_with("https://") || source.starts_with("http://");
    let archive = if url {
        let name = source.rsplit('/').next().filter(|n| !n.is_empty()).unwrap_or("grid.tar.zst");
        super::check_relative(name)?;
        let target = directory.join(WORK).join("download").join(name);
        if !target.is_file() {
            let clock = Instant::now();
            download(source, &target, None)?;
            report.seconds.insert("download".into(), clock.elapsed().as_secs_f64());
        }
        target
    } else {
        PathBuf::from(source)
    };
    if !archive.is_file() {
        return Err(Error::InvalidInput(format!("{} is not a file", archive.display())));
    }
    let clock = Instant::now();
    let checked = check_archive(&archive, None, options.sha256.as_deref());
    if checked.is_err() && url {
        let _ = std::fs::remove_file(&archive);
    }
    let (bytes, sha256) = checked?;
    report.seconds.insert("check".into(), clock.elapsed().as_secs_f64());
    install_staged(&directory, &archive, &sha256, &mut report)?;
    let deleted = url && !options.keep;
    if deleted {
        std::fs::remove_file(&archive)?;
        if let Some(parent) = archive.parent() {
            let _ = std::fs::remove_dir(parent);
        }
    }
    report.archive = Some(ArchiveFile { path: archive, bytes, sha256, deleted });
    Ok(report)
}
