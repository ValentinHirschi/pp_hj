//! Installing a grid: [`fetch`] (the official package) and [`install`] (any archive made
//! by pp_hj: the official package, an enhanced full grid, an overlay).
//!
//! Archives and URLs are untrusted input. The work directory `<grid>/.pp_hj-grids/` holds
//! the download (`download/`, named after the URL, resumed after an interruption), the
//! extracted files (`staging/`), the files of the previous base layer while a new one is
//! put into place (`previous/`) and the journal `commit.json`. The steps:
//!
//! 1. finish an installation that an earlier run left in its last step (the journal);
//! 2. download (curl, `http`/`https` only) into `download/<url digest>.part` and rename it
//!    when complete;
//! 3. check the archive's size and SHA-256 (the official identity, or `--sha256`);
//! 4. extract it into `staging/`, every entry checked against the layout of a grid and the
//!    extraction budgets before it is written, every file hashed as it is written
//!    ([`super::layout`]);
//! 5. check every file against the archive's `SHA256SUMS` and manifest (or the official
//!    identity), and decode and check every record of every bank that is not an official
//!    file ([`super::layout::validate_bank`]);
//! 6. a full grid: under the commit lock, write the journal, move the old base layer's files
//!    aside into `previous/`, move the new files in (`SHA256SUMS` last), remove the journal;
//!    on an error, move everything back. An overlay: under the grown layer's lock, write the
//!    merged files next to their targets, then rename them over the targets, putting the
//!    old ones back on an error;
//! 7. remove `staging/` (on every outcome) and a downloaded archive (unless kept and the
//!    installation succeeded).
//!
//! Nothing is put into place before step 6. Readers take the commit lock shared while they
//! open the grid's banks and refuse a grid whose journal is there ([`super::reading`]), so
//! they never open a grid in the middle of a switch; the next installation finishes an
//! interrupted step 6. One installation runs at a time per grid (a lock on the work
//! directory; on a file system without locks installations are refused).

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs::{File, OpenOptions};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{Duration, Instant};

use serde::{Deserialize, Serialize};

use super::archive::{extract, sync_directory};
use super::layout::{Slot, classify, validate_bank};
use super::{
    BaseIdentity, COMMIT_LOCK, MANIFEST, MadeWith, OFFICIAL, PackManifest, SUMS, WORK, grid_digest, grown, human_bytes,
    identify, parse_sums, read_bounded, sha256_of_file,
};
use crate::cache::PointBank;
use crate::cache::v2::{BankFile, Layout};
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

/// The journal of a full installation's last step: the files to move from `staging/` into
/// place, in order (`SHA256SUMS` last), and the files of the previous base layer moved aside
/// into `previous/` first.
#[derive(Clone, Debug, Serialize, Deserialize)]
struct Journal {
    files: Vec<String>,
    previous: Vec<String>,
}

/// The identity of the installed base layer, written by an installation
/// (`.pp_hj-grids/installed.json`), so that [`super::verify`] can tell a changed grid.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct Installed {
    /// `official` or `full`.
    pub kind: String,
    /// The name of what was installed.
    pub name: String,
    /// [`super::grid_digest`] of the installed files.
    pub digest: String,
    /// The SHA-256 of the archive.
    pub archive_sha256: String,
}

/// The file of [`Installed`].
pub(crate) const INSTALLED: &str = "installed.json";

/// The exclusive lock of an installation in `directory`. Installations need file locks:
/// on a file system without them they are refused.
fn lock_work(directory: &Path) -> Result<File> {
    let work = directory.join(WORK);
    std::fs::create_dir_all(&work)?;
    let file = OpenOptions::new().read(true).write(true).create(true).truncate(false).open(work.join("lock"))?;
    match file.try_lock() {
        Ok(()) => Ok(file),
        Err(std::fs::TryLockError::WouldBlock) => Err(Error::Unsupported(format!(
            "another installation into {}, or a pack of it, is running; wait for it to finish",
            directory.display()
        ))),
        Err(std::fs::TryLockError::Error(error)) if crate::cache::lock_unsupported(&error) => Err(Error::Unsupported(
            format!(
                "{}: the file system does not support file locks ({error}); installing a grid needs them to keep \
                 other installations and the runs that read the grid apart",
                directory.display()
            ),
        )),
        Err(std::fs::TryLockError::Error(error)) => Err(error.into()),
    }
}

/// The commit lock of `directory`, exclusively (readers hold it shared while they open banks).
fn lock_commit(directory: &Path) -> Result<File> {
    let path = directory.join(WORK).join(COMMIT_LOCK);
    let file = OpenOptions::new().read(true).write(true).create(true).truncate(false).open(&path)?;
    file.lock().map_err(|error| {
        if crate::cache::lock_unsupported(&error) {
            Error::Unsupported(format!("{}: the file system does not support file locks ({error})", path.display()))
        } else {
            Error::Io(error)
        }
    })?;
    Ok(file)
}

/// Move `from` to `to`, creating `to`'s directory.
fn move_file(from: &Path, to: &Path) -> Result<()> {
    if let Some(parent) = to.parent() {
        std::fs::create_dir_all(parent)?;
    }
    std::fs::rename(from, to)?;
    Ok(())
}

/// Carry out (or, after an interruption, finish) the journal: move the files of `previous`
/// aside, then the new files into place. On an error the moves done are undone and the
/// journal removed (unless `undo` is false: then it stays for the next run).
fn apply_journal(directory: &Path, journal: &Journal, undo: bool) -> Result<()> {
    let work = directory.join(WORK);
    let staging = work.join("staging");
    let previous = work.join("previous");
    let mut moved_aside: Vec<&String> = Vec::new();
    let mut moved_in: Vec<&String> = Vec::new();
    let result = (|| -> Result<()> {
        for file in &journal.previous {
            let live = directory.join(file);
            if live.is_file() {
                move_file(&live, &previous.join(file))?;
                moved_aside.push(file);
            }
        }
        for file in &journal.files {
            let from = staging.join(file);
            let to = directory.join(file);
            if from.is_file() {
                move_file(&from, &to)?;
                moved_in.push(file);
            } else if !to.is_file() {
                return Err(Error::Cache(format!(
                    "the installation into {} lost {file}; remove {} and install again",
                    directory.display(),
                    work.display()
                )));
            }
        }
        Ok(())
    })();
    if let Err(error) = result {
        if undo {
            for file in moved_in.iter().rev() {
                let _ = move_file(&directory.join(file), &staging.join(file));
            }
            for file in moved_aside.iter().rev() {
                let _ = move_file(&previous.join(file), &directory.join(file));
            }
            let _ = std::fs::remove_file(work.join(JOURNAL));
        }
        return Err(error);
    }
    sync_directory(directory);
    std::fs::remove_file(work.join(JOURNAL))?;
    let _ = std::fs::remove_dir_all(&previous);
    let _ = std::fs::remove_dir_all(&staging);
    Ok(())
}

/// Finish the journal of an interrupted installation, if there is one.
fn finish_journal(directory: &Path) -> Result<bool> {
    let work = directory.join(WORK);
    let path = work.join(JOURNAL);
    if !path.exists() {
        return Ok(false);
    }
    let text = read_bounded(&path, 1 << 20)?;
    let journal: Journal = serde_json::from_str(&text)
        .map_err(|e| Error::Cache(format!("{}: unreadable journal ({e}); remove {} and install again", path.display(), work.display())))?;
    for file in journal.files.iter().chain(&journal.previous) {
        super::check_relative(file)?;
    }
    let _commit = lock_commit(directory)?;
    apply_journal(directory, &journal, false)?;
    Ok(true)
}

/// The scheme of a URL that may be downloaded: `https://` or `http://` (any case).
fn check_url(url: &str) -> Result<()> {
    let lower = url.get(..8).unwrap_or(url).to_ascii_lowercase();
    if !(lower.starts_with("https://") || lower.starts_with("http://")) || url.chars().any(char::is_control) {
        return Err(Error::InvalidInput(format!(
            "{url:?} is not an http(s) URL (only https:// and http:// are downloaded)"
        )));
    }
    Ok(())
}

/// The file a download of `url` goes to in `downloads`: named after the URL's digest (two
/// URLs never share a file), with the URL's file name, without query or fragment, for
/// readers.
fn download_path(downloads: &Path, url: &str) -> PathBuf {
    let digest = super::sha256_hex(url.as_bytes());
    let path = url.split(['?', '#']).next().unwrap_or(url);
    let name: String = path
        .rsplit('/')
        .next()
        .unwrap_or("")
        .chars()
        .filter(|c| c.is_ascii_alphanumeric() || matches!(c, '-' | '_' | '.'))
        .take(64)
        .collect();
    let name = name.trim_start_matches('.');
    downloads.join(format!("{}-{}", &digest[..16], if name.is_empty() { "grid.tar.zst" } else { name }))
}

/// Download `url` into `target` (through `target.part`, resumed), reporting the bytes.
fn download(url: &str, target: &Path, expected: Option<u64>) -> Result<()> {
    check_url(url)?;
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
        .args(["--proto", "=https,http", "--proto-redir", "=https,http", "--max-redirs", "10"])
        .args(["--continue-at", "-", "--output"])
        .arg(&part)
        .arg("--")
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
        // a refused request leaves nothing to resume
        if status.code() == Some(22) {
            let _ = std::fs::remove_file(&part);
        }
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
    if let Some(expected) = sha256
        && !super::is_sha256(expected)
    {
        return Err(Error::InvalidInput(format!("{expected:?} is not a SHA-256 (64 hexadecimal digits)")));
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

/// What a staged archive is, from its files.
enum Kind {
    Official,
    Full(PackManifest),
    Overlay(PackManifest),
}

/// Check the staged files: `SHA256SUMS` against the extracted files, the official identity
/// or the manifest, the layout of the kind, every bank decoded and checked (the official
/// files, known by their SHA-256, are not decoded again). Returns the kind and the banks.
fn check_staged(staging: &Path, files: &BTreeMap<String, (u64, String)>, archive_sha256: &str) -> Result<(Kind, Vec<InstalledBank>)> {
    let sums_path = staging.join(SUMS);
    if !sums_path.is_file() {
        return Err(Error::Cache(format!("the archive has no {SUMS}: not a grid made by pp_hj (nothing was installed)")));
    }
    let sums_text = read_bounded(&sums_path, super::layout::MAX_METADATA_BYTES)?;
    let listed = parse_sums(&sums_text)?;
    for (path, sum) in &listed {
        match files.get(path) {
            Some((_, actual)) if actual.eq_ignore_ascii_case(sum) => {}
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
        if files.keys().any(|p| p != SUMS && OFFICIAL.file(p).is_none()) {
            return Err(Error::Cache("the archive holds files the official package does not (nothing was installed)".into()));
        }
        Kind::Official
    } else {
        if !files.contains_key(MANIFEST) {
            return Err(Error::Cache(format!(
                "the archive is neither the official package nor a grid packed by pp_hj (no {MANIFEST}); \
                 nothing was installed"
            )));
        }
        let manifest = PackManifest::parse(&read_bounded(&staging.join(MANIFEST), super::layout::MAX_METADATA_BYTES)?)?;
        for bank in &manifest.banks {
            match files.get(&bank.path) {
                Some((bytes, sum)) if *bytes == bank.bytes && sum.eq_ignore_ascii_case(&bank.sha256) => {}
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
    let overlay = matches!(kind, Kind::Overlay(_));
    // the layout of the kind: a full grid has no grown layer, an overlay nothing else
    let mut slots: Vec<(&String, Slot)> = Vec::new();
    for path in files.keys() {
        let slot = classify(path).ok_or_else(|| Error::Cache(format!("{path} is not part of a grid (nothing was installed)")))?;
        if slot.is_bank() {
            if slot.is_grown() != overlay {
                return Err(Error::Cache(format!(
                    "{path}: an overlay holds only grown/ banks, a full grid none (nothing was installed)"
                )));
            }
            slots.push((path, slot));
        } else if overlay && !matches!(path.as_str(), SUMS | MANIFEST | "README.txt") {
            return Err(Error::Cache(format!("{path} does not belong in an overlay (nothing was installed)")));
        }
    }
    if slots.is_empty() {
        return Err(Error::Cache("the archive holds no bank (nothing was installed)".into()));
    }
    // decode and check every bank that is not an official file, several at a time
    let checked: Vec<Result<InstalledBank>> = std::thread::scope(|scope| {
        let handles: Vec<_> = slots
            .iter()
            .map(|&(path, slot)| {
                let (bytes, sum) = &files[path];
                let monitor = crate::progress::current();
                let kind = &kind;
                scope.spawn(move || -> Result<InstalledBank> {
                    crate::progress::scoped(monitor.as_ref(), || {
                        crate::progress::check()?;
                        let (family, mass) = slot.names();
                        let official = OFFICIAL.file(path).is_some_and(|f| f.bytes == *bytes && f.sha256 == sum);
                        let records = if official {
                            OFFICIAL.file(path).and_then(|f| f.records).unwrap_or(0)
                        } else {
                            crate::progress::report(|m| m.set_stage(Stage::Grid, format!("checking every record of {path}")));
                            validate_bank(&staging.join(path), path, slot)?
                        };
                        let (expected, added) = match kind {
                            Kind::Official => (OFFICIAL.file(path).and_then(|f| f.records), 0),
                            Kind::Full(manifest) | Kind::Overlay(manifest) => {
                                let packed = manifest.banks.iter().find(|b| &b.path == path);
                                if let Some(packed) = packed
                                    && (packed.family != family || packed.mass != mass)
                                {
                                    return Err(Error::Cache(format!(
                                        "{path} is a foreign bank: its manifest says {} {} (nothing was installed)",
                                        packed.family,
                                        packed.mass.as_deref().unwrap_or("")
                                    )));
                                }
                                (packed.map(|b| b.records), packed.map_or(0, |b| b.added))
                            }
                        };
                        match expected {
                            Some(expected) if expected == records => {}
                            Some(expected) => {
                                return Err(Error::Cache(format!(
                                    "{path}: {records} records, its manifest says {expected} (nothing was installed)"
                                )));
                            }
                            None => {
                                return Err(Error::Cache(format!(
                                    "{path} is not described by the archive's manifest (nothing was installed)"
                                )));
                            }
                        }
                        Ok(InstalledBank { path: path.clone(), family, mass, records, added })
                    })
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap_or_else(|panic| std::panic::resume_unwind(panic))).collect()
    });
    let mut banks = Vec::new();
    for bank in checked {
        banks.push(bank?);
    }
    if let Kind::Full(manifest) | Kind::Overlay(manifest) = &kind
        && let Some(missing) = manifest.banks.iter().find(|b| !banks.iter().any(|x| x.path == b.path))
    {
        return Err(Error::Cache(format!("{} is in the manifest but not in the archive (nothing was installed)", missing.path)));
    }
    Ok((kind, banks))
}

/// The base identities an overlay may extend in `directory`: the installed grid's, and for
/// an enhanced grid its base and that base's ancestors.
fn installed_bases(directory: &Path) -> Result<Vec<String>> {
    let mut out = Vec::new();
    if let Some(digest) = grid_digest(directory)? {
        out.push(digest);
    }
    if let Ok((_, _, _, Some(manifest))) = identify(directory) {
        out.push(manifest.base.digest);
        out.extend(manifest.base.ancestors);
    }
    Ok(out)
}

/// The records of the base layer of `directory` at the identities of a QCD bank slot, with
/// their verified digits (all parts of the slot).
fn base_qcd_digits(directory: &Path, slot: Slot) -> HashMap<Vec<u8>, u32> {
    let mut out = HashMap::new();
    let Slot::GrownQcd(system, mass) = slot else { return out };
    let path = directory.join("qcd").join(format!("{}-{}.pphj", system.name(), mass.name()));
    if let Ok(file) = BankFile::open(&path) {
        for entry in &file.index {
            out.insert(identity_key(&entry.head.point, &entry.head.sheets), entry.head.verified_digits);
        }
    }
    out
}

fn identity_key(point: &[symbolica::domains::rational::Rational], sheets: &[u8]) -> Vec<u8> {
    let mut key: Vec<u8> = point.iter().flat_map(|p| p.to_string().into_bytes().into_iter().chain(*b";")).collect();
    key.extend_from_slice(sheets);
    key
}

/// Merge the staged overlay's banks into the grown layer of `directory`, all or nothing:
/// under the layer's exclusive lock every merged file is written next to its target, then
/// renamed over it; on an error the files already renamed are put back. Records the base
/// layer holds at least as accurately are left out. Sets each bank's records added.
fn merge_overlay(directory: &Path, staging: &Path, banks: &mut [InstalledBank]) -> Result<()> {
    let layer = super::grown_layer(directory);
    let _lock = grown::lock(&layer, true)?;
    let tag = super::unique();
    // (temporary file, target), in order
    let mut writes: Vec<(PathBuf, PathBuf)> = Vec::new();
    let prepared = (|| -> Result<()> {
        for bank in banks.iter_mut() {
            crate::progress::check()?;
            crate::progress::report(|m| m.set_stage(Stage::Grid, format!("merging {}", bank.path)));
            let slot = classify(&bank.path).ok_or_else(|| Error::Cache(format!("{} is not a grown bank", bank.path)))?;
            let source = staging.join(&bank.path);
            let target = directory.join(&bank.path);
            let temporary = target.with_file_name(format!(".{}.overlay-{tag}", bank.path.replace('/', "_")));
            std::fs::create_dir_all(target.parent().expect("a parent"))?;
            match slot {
                Slot::GrownQcd(system, _) => {
                    let layout = Layout::qcd(system)?;
                    let incoming = grown::read_all(&BankFile::open(&source)?)?;
                    let base = base_qcd_digits(directory, slot);
                    let incoming: Vec<_> = incoming
                        .into_iter()
                        .filter(|r| {
                            base.get(&identity_key(&r.head.point, &r.head.sheets))
                                .is_none_or(|&digits| digits < r.head.verified_digits)
                        })
                        .collect();
                    if incoming.is_empty() {
                        // nothing the grid lacks: no file is written
                        bank.added = 0;
                        continue;
                    }
                    let existing = match BankFile::open(&target) {
                        Ok(file) if file.layout == layout => grown::read_all(&file)?,
                        Ok(_) => return Err(Error::Cache(format!("{}: not a bank of this build's {system} system", target.display()))),
                        Err(Error::Io(error)) if error.kind() == std::io::ErrorKind::NotFound => Vec::new(),
                        Err(error) => return Err(error),
                    };
                    let (_, added) = grown::write_merged(&temporary, &layout, existing, incoming)?;
                    bank.added = added;
                }
                Slot::GrownElectroweak(family) => {
                    let incoming = PointBank::new();
                    incoming.load(&source)?;
                    // what the base layer and the grown file hold at least as accurately
                    let known = PointBank::new();
                    for path in super::bank_files_under(directory)? {
                        if matches!(classify(&path), Some(Slot::Electroweak(f)) if f == family) || path == bank.path {
                            known.load(directory.join(&path))?;
                        }
                    }
                    let held: HashMap<String, u32> = known
                        .infos(family)
                        .iter()
                        .map(|i| (format!("{:?}{:?}", i.point, i.root_sheets), i.verified_digits))
                        .collect();
                    let new = incoming.filtered(|i| {
                        held.get(&format!("{:?}{:?}", i.point, i.root_sheets)).is_none_or(|&digits| digits < i.verified_digits)
                    })?;
                    bank.added = new.infos(family).len();
                    if bank.added == 0 {
                        continue;
                    }
                    // the grown file with the new records, written in one piece
                    let merged = PointBank::new();
                    if target.is_file() {
                        merged.load(&target)?;
                    }
                    merged.extend(&new)?;
                    merged.save(family, &temporary)?;
                }
                _ => return Err(Error::Cache(format!("{} is not a grown bank", bank.path))),
            }
            writes.push((temporary, target));
        }
        Ok(())
    })();
    if let Err(error) = prepared {
        for (temporary, _) in &writes {
            let _ = std::fs::remove_file(temporary);
        }
        return Err(error);
    }
    // the switch: every target replaced, or none
    let backup = layer.join(format!(".overlay-backup-{tag}"));
    let mut done: Vec<(PathBuf, Option<PathBuf>)> = Vec::new();
    let switched = (|| -> Result<()> {
        for (n, (temporary, target)) in writes.iter().enumerate() {
            let saved = if target.is_file() {
                let saved = backup.join(format!("{n}"));
                move_file(target, &saved)?;
                Some(saved)
            } else {
                None
            };
            done.push((target.clone(), saved));
            std::fs::rename(temporary, target)?;
        }
        Ok(())
    })();
    if let Err(error) = switched {
        for (target, saved) in done.iter().rev() {
            match saved {
                Some(saved) => {
                    let _ = std::fs::rename(saved, target);
                }
                None => {
                    let _ = std::fs::remove_file(target);
                }
            }
        }
        for (temporary, _) in &writes {
            let _ = std::fs::remove_file(temporary);
        }
        let _ = std::fs::remove_dir_all(&backup);
        return Err(error);
    }
    let _ = std::fs::remove_dir_all(&backup);
    Ok(())
}

/// Install the extracted, checked archive.
fn install_staged(directory: &Path, archive: &Path, archive_sha256: &str, report: &mut InstallReport) -> Result<()> {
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
    let extracted = extract(archive, &staging)?;
    report.seconds.insert("extract".into(), clock.elapsed().as_secs_f64());
    let clock = Instant::now();
    let (kind, mut banks) = check_staged(&staging, &extracted.files, archive_sha256)?;
    report.seconds.insert("verify".into(), clock.elapsed().as_secs_f64());
    report.name = extracted.top.clone();
    let clock = Instant::now();
    match kind {
        Kind::Overlay(manifest) => {
            let bases = installed_bases(directory)?;
            if !bases.contains(&manifest.base.digest) {
                let short = |d: &str| d.chars().take(12).collect::<String>();
                return Err(Error::Cache(format!(
                    "the overlay {} extends the grid {} (digest {}), which is not the grid installed in {} ({}): \
                     install that grid first, or ask for a full archive (nothing was installed)",
                    manifest.name,
                    manifest.base.name,
                    short(&manifest.base.digest),
                    directory.display(),
                    bases.first().map_or_else(|| "no grid".to_string(), |d| format!("digest {}", short(d)))
                )));
            }
            merge_overlay(directory, &staging, &mut banks)?;
            report.kind = "overlay".into();
            report.action = "merged".into();
            report.base = Some(manifest.base.clone());
            report.author = manifest.author.clone();
            report.description = manifest.description.clone();
            report.made_with = Some(manifest.made_with.clone());
        }
        kind => {
            // the old base layer's files (moved aside first, so that an error can put them back)
            let new: BTreeSet<&String> = extracted.files.keys().collect();
            let mut previous: Vec<String> = Vec::new();
            if let Ok(text) = read_bounded(&directory.join(SUMS), super::layout::MAX_METADATA_BYTES) {
                previous.extend(parse_sums(&text).unwrap_or_default().into_iter().map(|(p, _)| p));
            }
            previous.extend([SUMS.to_owned(), MANIFEST.to_owned()]);
            previous.extend(new.iter().map(|p| (*p).clone()));
            previous.sort();
            previous.dedup();
            previous.retain(|p| super::check_relative(p).is_ok() && classify(p).is_some());
            // SHA256SUMS first aside and last in
            if let Some(i) = previous.iter().position(|p| p == SUMS) {
                let sums = previous.remove(i);
                previous.insert(0, sums);
            }
            let mut files: Vec<String> = extracted.files.keys().filter(|p| p.as_str() != SUMS).cloned().collect();
            files.push(SUMS.into());
            // nothing in the way of a file (a directory where a file goes, a file where a
            // directory goes): refused before anything moves
            for file in &files {
                let mut place = directory.to_path_buf();
                let parts: Vec<&str> = file.split('/').collect();
                for (n, part) in parts.iter().enumerate() {
                    place = place.join(part);
                    let last = n + 1 == parts.len();
                    if let Ok(meta) = std::fs::symlink_metadata(&place)
                        && (if last { meta.is_dir() } else { !meta.is_dir() })
                    {
                        return Err(Error::Cache(format!(
                            "{} is in the way of {file} (nothing was installed)",
                            place.display()
                        )));
                    }
                }
            }
            let journal = Journal { files, previous };
            crate::progress::report(|m| m.set_stage(Stage::Grid, "putting the files into place"));
            {
                let _commit = lock_commit(directory)?;
                super::write_atomic(
                    &work.join(JOURNAL),
                    serde_json::to_string_pretty(&journal).expect("a journal serialises").as_bytes(),
                )?;
                apply_journal(directory, &journal, true)?;
            }
            let installed = Installed {
                kind: if matches!(kind, Kind::Official) { "official".into() } else { "full".into() },
                name: extracted.top.clone(),
                digest: grid_digest(directory)?.unwrap_or_default(),
                archive_sha256: archive_sha256.to_owned(),
            };
            super::write_atomic(&work.join(INSTALLED), serde_json::to_string_pretty(&installed).expect("JSON").as_bytes())?;
            report.action = "installed".into();
            match kind {
                Kind::Official => report.kind = "official".into(),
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

/// Remove the staging directory when dropped, and a downloaded archive unless disarmed.
struct Cleanup {
    staging: PathBuf,
    download: Option<PathBuf>,
}

impl Drop for Cleanup {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.staging);
        if let Some(download) = &self.download {
            let _ = std::fs::remove_file(download);
        }
    }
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
/// A failed or interrupted download, a URL that is not http(s), a file that is not the
/// official archive, a damaged archive, an I/O error, a file system without locks;
/// [`Error::Cancelled`] when the monitor is cancelled.
pub fn fetch(options: &FetchOptions) -> Result<InstallReport> {
    let directory = match &options.directory {
        Some(directory) => directory.clone(),
        None => super::default_dir()?,
    };
    let url = options.url.as_deref().unwrap_or(OFFICIAL.url);
    if options.from.is_none() {
        check_url(url)?;
    }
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
            let target = download_path(&downloads, url);
            if !target.is_file() {
                let clock = Instant::now();
                if target.with_file_name(format!("{}.part", target.file_name().unwrap_or_default().to_string_lossy())).is_file() {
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
    // on any failure from here: no staging left, no downloaded archive kept
    let mut cleanup = Cleanup { staging: directory.join(WORK).join("staging"), download: downloaded.then(|| archive.clone()) };
    let clock = Instant::now();
    let (bytes, sha256) = check_archive(&archive, Some(OFFICIAL.bytes), Some(OFFICIAL.sha256))?;
    report.seconds.insert("check".into(), clock.elapsed().as_secs_f64());
    install_staged(&directory, &archive, &sha256, &mut report)?;
    let deleted = downloaded && !options.keep;
    if !deleted {
        cleanup.download = None;
    } else {
        report.notes.push(format!("deleted the download ({}); --keep keeps it", human_bytes(bytes)));
    }
    drop(cleanup);
    let _ = std::fs::remove_dir(&downloads);
    report.archive = Some(ArchiveFile { path: archive, bytes, sha256, deleted });
    Ok(report)
}

/// Install an archive given by path or http(s) URL (module documentation): the official
/// package or an enhanced full grid replace the base layer, an overlay is merged into the
/// grown layer (after checking that it extends the installed grid). The report says what
/// was installed: the base, the records added per bank, and who and what made it.
///
/// # Errors
/// As [`fetch`]; a wrong `sha256`, an archive that pp_hj did not make, a file outside the
/// layout of a grid, a foreign or damaged bank, an overlay of another base.
pub fn install(source: &str, options: &InstallOptions) -> Result<InstallReport> {
    let directory = match &options.directory {
        Some(directory) => directory.clone(),
        None => super::default_dir()?,
    };
    let lower = source.get(..8).unwrap_or(source).to_ascii_lowercase();
    let url = lower.starts_with("https://") || lower.starts_with("http://");
    if url {
        check_url(source)?;
    } else if source.contains("://") {
        return Err(Error::InvalidInput(format!("{source:?}: only http(s) URLs and files are installed")));
    }
    std::fs::create_dir_all(&directory)?;
    let _lock = lock_work(&directory)?;
    let mut report = new_report(&directory);
    if finish_journal(&directory)? {
        report.notes.push("completed an interrupted installation".into());
    }
    let downloads = directory.join(WORK).join("download");
    let archive = if url {
        let target = download_path(&downloads, source);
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
    let mut cleanup = Cleanup { staging: directory.join(WORK).join("staging"), download: url.then(|| archive.clone()) };
    let clock = Instant::now();
    let (bytes, sha256) = check_archive(&archive, None, options.sha256.as_deref())?;
    report.seconds.insert("check".into(), clock.elapsed().as_secs_f64());
    install_staged(&directory, &archive, &sha256, &mut report)?;
    let deleted = url && !options.keep;
    if !deleted {
        cleanup.download = None;
    }
    drop(cleanup);
    let _ = std::fs::remove_dir(&downloads);
    report.archive = Some(ArchiveFile { path: archive, bytes, sha256, deleted });
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_http_urls_are_downloaded_and_their_files_are_distinct() {
        assert!(check_url("https://example.org/a.tar.zst").is_ok());
        assert!(check_url("HTTP://example.org/a.tar.zst").is_ok());
        for bad in ["-V", "--url=-V", "file:///etc/hosts", "ftp://x/y", "https://x/\ny", "https://x/\u{1b}[31m"] {
            assert!(check_url(bad).is_err(), "{bad}");
        }
        let d = Path::new("/d");
        let a = download_path(d, "https://a.org/x/grid.tar.zst?token=1");
        let b = download_path(d, "https://b.org/y/grid.tar.zst");
        assert_ne!(a, b);
        assert!(a.file_name().unwrap().to_string_lossy().ends_with("-grid.tar.zst"));
    }
}
