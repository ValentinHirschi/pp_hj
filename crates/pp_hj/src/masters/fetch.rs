//! Installing the full QCD grid: the four banks of the release
//! [`RELEASE_TAG`] of pp_hj on GitHub, checked against the manifest shipped with pp_hj.
//!
//! The banks (`qcd-1l-top.pphj`, `qcd-1l-bottom.pphj`, `qcd-2l-top.pphj`,
//! `qcd-2l-bottom.pphj`; 3.5 GB in all, each under 2 GB) are too large for the repository,
//! which ships a test subset (`data/cache/qcd`). [`fetch`] downloads them from
//! [`RELEASE_BASE_URL`] (or copies them from a local directory), checks the size and SHA-256
//! of each against [`shipped_manifest`] (`data/cache/QCD_GRID_MANIFEST.json`, embedded in the
//! library), and installs them into `$PP_HJ_CACHE_DIR/qcd/`
//! ([`super::banks::BANK_SUBDIRECTORY`]), where the QCD engine looks for them first
//! ([`super::banks::default_bank_dirs`]).
//!
//! * A file already installed with the right size and checksum is kept.
//! * Downloads go to `<name>.part` in the installation directory, resumed after an
//!   interruption, and are renamed into place only after the checksum matched; a part
//!   whose checksum fails is deleted.
//! * The download uses `curl` (`--fail --location --retry`), which must be on the `PATH`;
//!   without it the error says which URLs to download by hand.
//! * An installed bank is also opened as a bank: its family and fingerprint must be those
//!   of this build's systems.

use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;

use serde::{Deserialize, Serialize};

use super::banks::BANK_SUBDIRECTORY;
use super::release::sha256_file;
use crate::cache::v2::{BankFile, Layout};
use crate::masters::System;
use crate::{Error, Result};

/// The release whose assets this version of pp_hj uses.
pub const RELEASE_TAG: &str = "qcd-grid-v1";

/// Where the assets of [`RELEASE_TAG`] are downloaded from.
pub const RELEASE_BASE_URL: &str = "https://github.com/ValentinHirschi/pp_hj/releases/download/qcd-grid-v1";

/// The manifest of the release, as shipped in the repository.
const SHIPPED_MANIFEST: &str = include_str!("../../../../data/cache/QCD_GRID_MANIFEST.json");

/// The manifest of the QCD grid (the parts [`fetch`] needs; the file holds more).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct GridManifest {
    /// `pp_hj-qcd-bank-manifest-v1`.
    pub schema: String,
    /// The release tag.
    pub release: String,
    /// The assets.
    pub assets: Vec<GridAsset>,
}

/// One asset of a [`GridManifest`].
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct GridAsset {
    /// File name.
    pub name: String,
    /// Size in bytes.
    pub bytes: u64,
    /// SHA-256, lower-case hexadecimal.
    pub sha256: String,
    /// `qcd-1l` or `qcd-2l`.
    pub system: String,
    /// The system's fingerprint.
    pub fingerprint: String,
    /// `top` or `bottom`.
    pub mass: String,
    /// Number of records.
    pub records: usize,
}

/// Parse a manifest.
///
/// # Errors
/// [`Error::InvalidInput`] for text that is not a QCD grid manifest.
pub fn parse_manifest(text: &str) -> Result<GridManifest> {
    let manifest: GridManifest =
        serde_json::from_str(text).map_err(|e| Error::InvalidInput(format!("not a QCD grid manifest: {e}")))?;
    if manifest.schema != "pp_hj-qcd-bank-manifest-v1" {
        return Err(Error::InvalidInput(format!(
            "a QCD grid manifest of schema {}, expected pp_hj-qcd-bank-manifest-v1",
            manifest.schema
        )));
    }
    for asset in &manifest.assets {
        let plain = !asset.name.is_empty()
            && asset
                .name
                .chars()
                .all(|c| c.is_ascii_alphanumeric() || matches!(c, '-' | '_' | '.'))
            && !asset.name.starts_with('.');
        if !plain || asset.sha256.len() != 64 || !asset.sha256.chars().all(|c| c.is_ascii_hexdigit()) {
            return Err(Error::InvalidInput(format!(
                "the manifest's asset {:?} has a name or checksum that is not plain",
                asset.name
            )));
        }
    }
    Ok(manifest)
}

/// The manifest shipped with this version of pp_hj.
///
/// # Errors
/// Never for a correct build (the file is checked by a test).
pub fn shipped_manifest() -> Result<GridManifest> {
    parse_manifest(SHIPPED_MANIFEST)
}

/// The default installation directory: `$PP_HJ_CACHE_DIR/qcd`.
///
/// # Errors
/// [`Error::InvalidInput`] when `PP_HJ_CACHE_DIR` is not set.
pub fn default_directory() -> Result<PathBuf> {
    match std::env::var_os(crate::cache::BANK_DIR_VARIABLE).filter(|v| !v.is_empty()) {
        Some(directory) => Ok(PathBuf::from(directory).join(BANK_SUBDIRECTORY)),
        None => Err(Error::InvalidInput(format!(
            "{} is not set: set it to a directory with about 4 GB free (pp_hj looks for the QCD \
             grid in its subdirectory {BANK_SUBDIRECTORY}/), or give the installation directory \
             explicitly (and pass it to pp_hj with --qcd-bank)",
            crate::cache::BANK_DIR_VARIABLE
        ))),
    }
}

/// Where the assets come from.
#[derive(Clone, Debug)]
pub enum FetchSource {
    /// Download from a base URL (`<base>/<name>`), with `curl`.
    Url(String),
    /// Copy from a local directory holding the assets.
    Directory(PathBuf),
}

/// Options of [`fetch`].
#[derive(Clone, Debug)]
pub struct FetchOptions {
    /// The installation directory ([`default_directory`]).
    pub directory: PathBuf,
    /// Where the assets come from (default: [`RELEASE_BASE_URL`]).
    pub source: FetchSource,
    /// Only these assets (by name); all when empty.
    pub only: Vec<String>,
    /// Report what would be done, do nothing.
    pub dry_run: bool,
    /// Retries of a failed download (`curl --retry`).
    pub retries: u32,
}

impl FetchOptions {
    /// Download every asset of the release into `directory`.
    pub fn new(directory: PathBuf) -> FetchOptions {
        FetchOptions {
            directory,
            source: FetchSource::Url(RELEASE_BASE_URL.to_owned()),
            only: Vec::new(),
            dry_run: false,
            retries: 5,
        }
    }
}

/// What happened to one asset.
#[derive(Clone, Debug, Serialize)]
pub struct FetchedAsset {
    /// File name.
    pub name: String,
    /// `present` (kept), `installed`, or with a dry run `would-install`.
    pub action: String,
    /// The installed path.
    pub path: PathBuf,
    /// Size in bytes.
    pub bytes: u64,
    /// SHA-256 checked.
    pub sha256: String,
    /// Where it came from.
    pub from: String,
    /// Seconds spent.
    pub seconds: f64,
}

/// Size and SHA-256 of a file, if it exists.
fn digest_if_present(path: &Path) -> Result<Option<(u64, String)>> {
    match std::fs::metadata(path) {
        Ok(metadata) if metadata.is_file() => Ok(Some((metadata.len(), sha256_file(path)?))),
        Ok(_) => Err(Error::InvalidInput(format!("{} exists and is not a file", path.display()))),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(None),
        Err(error) => Err(error.into()),
    }
}

/// Check an installed bank: its family and fingerprint are those of the manifest's system
/// in this build.
fn check_bank(path: &Path, asset: &GridAsset) -> Result<()> {
    let system = System::parse(&asset.system)?;
    let expected = Layout::qcd(system)?;
    let file = BankFile::open(path)?;
    if file.layout.fingerprint != expected.fingerprint || file.layout.fingerprint != asset.fingerprint {
        return Err(Error::Cache(format!(
            "{}: the bank's system fingerprint {} is not this build's {} ({})",
            path.display(),
            file.layout.fingerprint,
            expected.fingerprint,
            asset.system
        )));
    }
    if file.len() != asset.records {
        return Err(Error::Cache(format!(
            "{}: {} records, the manifest says {}",
            path.display(),
            file.len(),
            asset.records
        )));
    }
    Ok(())
}

/// Download `url` into `part` with curl (resuming a partial file).
fn curl(url: &str, part: &Path, retries: u32) -> Result<()> {
    let status = Command::new("curl")
        .arg("--fail")
        .arg("--location")
        .arg("--silent")
        .arg("--show-error")
        .arg("--retry")
        .arg(retries.to_string())
        .arg("--retry-delay")
        .arg("5")
        .arg("--continue-at")
        .arg("-")
        .arg("--output")
        .arg(part)
        .arg(url)
        .status();
    match status {
        Ok(status) if status.success() => Ok(()),
        Ok(status) => Err(Error::Cache(format!(
            "downloading {url} failed (curl exit status {}); run the command again to resume",
            status.code().map_or_else(|| "killed".to_string(), |c| c.to_string())
        ))),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Err(Error::Unsupported(format!(
            "curl is not installed: download {url} by hand into {} and run the command again \
             (it then checks and installs the file)",
            part.with_extension("").display()
        ))),
        Err(error) => Err(error.into()),
    }
}

/// Install the QCD grid (module documentation). `progress` is told what happens.
///
/// # Errors
/// An unknown asset name in `only`; a failed download or copy; a size or checksum that is
/// not the manifest's; a bank that does not open as a bank of this build's systems.
pub fn fetch(manifest: &GridManifest, options: &FetchOptions, progress: &dyn Fn(&str)) -> Result<Vec<FetchedAsset>> {
    for name in &options.only {
        if !manifest.assets.iter().any(|a| &a.name == name) {
            return Err(Error::InvalidInput(format!(
                "the release {} has no asset {name} (it has {})",
                manifest.release,
                manifest.assets.iter().map(|a| a.name.as_str()).collect::<Vec<_>>().join(", ")
            )));
        }
    }
    let selected: Vec<&GridAsset> = manifest
        .assets
        .iter()
        .filter(|a| options.only.is_empty() || options.only.contains(&a.name))
        .collect();
    if !options.dry_run {
        std::fs::create_dir_all(&options.directory)?;
    }
    let mut out = Vec::new();
    for asset in selected {
        let clock = Instant::now();
        let path = options.directory.join(&asset.name);
        let from = match &options.source {
            FetchSource::Url(base) => format!("{}/{}", base.trim_end_matches('/'), asset.name),
            FetchSource::Directory(dir) => dir.join(&asset.name).display().to_string(),
        };
        if let Some((bytes, sha256)) = digest_if_present(&path)?
            && bytes == asset.bytes
            && sha256 == asset.sha256
        {
            progress(&format!("{}: present and checked", asset.name));
            if !options.dry_run {
                check_bank(&path, asset)?;
            }
            out.push(FetchedAsset {
                name: asset.name.clone(),
                action: "present".into(),
                path,
                bytes,
                sha256,
                from,
                seconds: clock.elapsed().as_secs_f64(),
            });
            continue;
        }
        if options.dry_run {
            progress(&format!("{}: would install {} bytes from {from}", asset.name, asset.bytes));
            out.push(FetchedAsset {
                name: asset.name.clone(),
                action: "would-install".into(),
                path,
                bytes: asset.bytes,
                sha256: asset.sha256.clone(),
                from,
                seconds: 0.0,
            });
            continue;
        }
        let part = options.directory.join(format!("{}.part", asset.name));
        match &options.source {
            FetchSource::Url(_) => {
                progress(&format!("{}: downloading {} bytes from {from}", asset.name, asset.bytes));
                // a part longer than the asset cannot be resumed
                if std::fs::metadata(&part).is_ok_and(|m| m.len() > asset.bytes) {
                    std::fs::remove_file(&part)?;
                }
                curl(&from, &part, options.retries)?;
            }
            FetchSource::Directory(dir) => {
                progress(&format!("{}: copying from {}", asset.name, dir.display()));
                std::fs::copy(dir.join(&asset.name), &part).map_err(|e| {
                    Error::Cache(format!("cannot copy {} from {}: {e}", asset.name, dir.display()))
                })?;
            }
        }
        let (bytes, sha256) = digest_if_present(&part)?
            .ok_or_else(|| Error::Cache(format!("{}: nothing was downloaded", asset.name)))?;
        if bytes != asset.bytes || sha256 != asset.sha256 {
            std::fs::remove_file(&part)?;
            return Err(Error::Cache(format!(
                "{}: got {bytes} bytes with SHA-256 {sha256}, the manifest says {} bytes with {}; \
                 the file was deleted (run the command again to download it anew)",
                asset.name, asset.bytes, asset.sha256
            )));
        }
        if let Err(error) = check_bank(&part, asset) {
            std::fs::remove_file(&part)?;
            return Err(error);
        }
        std::fs::rename(&part, &path)?;
        progress(&format!("{}: installed ({bytes} bytes, SHA-256 {sha256})", asset.name));
        out.push(FetchedAsset {
            name: asset.name.clone(),
            action: "installed".into(),
            path,
            bytes,
            sha256,
            from,
            seconds: clock.elapsed().as_secs_f64(),
        });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_shipped_manifest_lists_the_four_banks_of_the_release() {
        let manifest = shipped_manifest().unwrap();
        assert_eq!(manifest.release, RELEASE_TAG);
        assert!(RELEASE_BASE_URL.ends_with(RELEASE_TAG));
        let mut names: Vec<&str> = manifest.assets.iter().map(|a| a.name.as_str()).collect();
        names.sort();
        assert_eq!(names, ["qcd-1l-bottom.pphj", "qcd-1l-top.pphj", "qcd-2l-bottom.pphj", "qcd-2l-top.pphj"]);
        for asset in &manifest.assets {
            let system = System::parse(&asset.system).unwrap();
            assert_eq!(asset.fingerprint, Layout::qcd(system).unwrap().fingerprint, "{}", asset.name);
            assert!(asset.bytes < 2_000_000_000);
            assert_eq!(asset.records, 41_800);
        }
    }

    /// The data licence is in the manifest (0BSD, as `release::LICENCE`), and a
    /// manifest with another licence text or release name (the first upload of the release)
    /// gives the same assets: the licence does not enter the checks.
    #[test]
    fn the_licence_field_does_not_enter_the_checks() {
        let shipped: serde_json::Value = serde_json::from_str(SHIPPED_MANIFEST).unwrap();
        assert_eq!(shipped["licence"], super::super::release::LICENCE);
        let licence = super::super::release::LICENCE;
        assert!(licence.starts_with("0BSD") && licence.contains("doi:10.14428/DVN/046TAO") && licence.contains("arXiv:2206.10490"));
        let mut first_upload = shipped.clone();
        first_upload["licence"] = "licence to be confirmed by the owner; cite arXiv:2206.10490".into();
        first_upload["release"] = "qcd-banks-v1".into();
        let parsed = parse_manifest(&serde_json::to_string(&first_upload).unwrap()).unwrap();
        let expected = shipped_manifest().unwrap();
        assert_eq!(serde_json::to_string(&parsed.assets).unwrap(), serde_json::to_string(&expected.assets).unwrap());
    }

    #[test]
    fn manifests_with_unsafe_names_are_refused() {
        let text = r#"{"schema": "pp_hj-qcd-bank-manifest-v1", "release": "x", "assets": [
            {"name": "../evil.pphj", "bytes": 1, "sha256": "00", "system": "qcd-1l", "fingerprint": "", "mass": "top", "records": 1}]}"#;
        assert!(parse_manifest(text).is_err());
        assert!(parse_manifest("{}").is_err());
    }
}
