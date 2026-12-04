//! The grid: the one official package of pre-filled point banks, its installation, its
//! growth during runs and the archives that share a grown ("enhanced") grid.
//!
//! # The official package
//!
//! [`OFFICIAL`] is `pp_hj-grids-v1.tar.zst` of the release `grids-v1` (1.64 GB, 3.9 GB
//! unpacked): the electroweak full grid (`planar-full.pphj`, `nonplanar-full.pphj`) and the
//! QCD grid (`qcd/qcd-{1l,2l}-{top,bottom}.pphj`), with `README.txt`, the manifests and
//! `SHA256SUMS`. Its name, URL, size, SHA-256 and the checksum of every file are compiled
//! into the library, so that [`fetch`] can check what it downloads and [`status`] can tell
//! the official grid from any other.
//!
//! # Where the grid lives
//!
//! The grid directory is `$PP_HJ_CACHE_DIR` if that variable is set (and not empty), else
//! the data directory [`data_dir`] (`$XDG_DATA_HOME/pp_hj/grids`, by default
//! `~/.local/share/pp_hj/grids`) when it exists ([`active_dir`]). Every computation reads
//! the electroweak banks (`*.pphj` at its top) and the QCD banks (`qcd/`) from there, so
//! that `pp_hj grids fetch` alone makes every later run find the grid.
//!
//! # Layers
//!
//! * the **base layer**: the files of an installed archive, listed in its `SHA256SUMS`:
//!   the official package, or an enhanced full grid made with [`pack`];
//! * the **grown layer**, `<grid>/grown/` ([`grown_layer`]): records that runs added
//!   (`Calculator` option `grow_grid`) or that an overlay archive brought,
//!   `grown/grown_planar.pphj`, `grown/grown_nonplanar.pphj` (electroweak, appended under
//!   a file lock) and `grown/qcd/qcd-2l-top.pphj`, `grown/qcd/qcd-2l-bottom.pphj` (QCD,
//!   merged under the layer's lock and replaced atomically).
//!
//! # Operations
//!
//! * [`fetch`]: download the official archive (resumable), check its size and SHA-256,
//!   extract it while hashing every file, check every file against `SHA256SUMS` and open
//!   every bank, and put the files into place; an interrupted run resumes where it
//!   stopped, and nothing unchecked is ever put into place.
//! * [`install`]: the same for an archive given by path or URL: the official one, an
//!   enhanced full grid (replaces the base layer) or an overlay (merged into the grown
//!   layer).
//! * [`status`] and [`verify`]: what is installed, and whether it checks out.
//! * [`pack`]: a deterministic `.tar.zst` of the current grid: the base and grown records
//!   merged (full), or the grown records only (overlay), with a manifest
//!   ([`PackManifest`], `PP_HJ_GRID.json`), `README.txt` and `SHA256SUMS`.
//!
//! The formats are specified in `docs/cache-format.md`, section 15.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::{Error, Result};

#[cfg(feature = "grid-archives")]
mod archive;
pub mod grown;
#[cfg(feature = "grid-archives")]
mod install;
pub(crate) mod layout;
#[cfg(feature = "grid-archives")]
mod pack;
mod types;
#[cfg(not(feature = "grid-archives"))]
mod unavailable;

#[cfg(feature = "grid-archives")]
pub use install::{fetch, install};
#[cfg(feature = "grid-archives")]
pub use pack::pack;
pub use types::{ArchiveFile, DEFAULT_LEVEL, FetchOptions, InstallOptions, InstallReport, InstalledBank, PackOptions, PackReport};
#[cfg(not(feature = "grid-archives"))]
pub use unavailable::{fetch, install, pack};

/// Whether this build has the grid archives: [`fetch`], [`install`] and [`pack`] (cargo
/// feature `grid-archives`, on by default; off in the WebAssembly build, where the three
/// return [`Error::Unsupported`]).
pub const ARCHIVES: bool = cfg!(feature = "grid-archives");

/// What to do about a grid that is not installed, for messages: the command that installs
/// it, or what a build without the grid archives runs on.
pub fn install_hint() -> &'static str {
    if ARCHIVES {
        "install the grid with `pp_hj grids fetch`"
    } else if crate::platform::WEBASSEMBLY {
        "the WebAssembly build cannot install the grid: it computes from the data it ships"
    } else {
        "this build has no `pp_hj grids fetch` (cargo feature `grid-archives`): point PP_HJ_CACHE_DIR at an \
         installed grid"
    }
}

/// One file of the official package.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct OfficialFile {
    /// Path inside the grid directory.
    pub path: &'static str,
    /// Size in bytes.
    pub bytes: u64,
    /// SHA-256, lower-case hexadecimal.
    pub sha256: &'static str,
    /// For a bank: its number of records.
    pub records: Option<usize>,
    /// For a bank: the fewest verified digits any of its records claims (the grid's
    /// standard of accuracy, which grown records must meet).
    pub min_verified_digits: Option<u32>,
    /// For a QCD bank: `rho`, the error of every coefficient of a master relative to the
    /// master's largest coefficient, of its records (`pp_hj::masters::banks`).
    pub rho: Option<f64>,
}

/// The identity of the official package.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct Official {
    /// The name of the package and of its top directory.
    pub name: &'static str,
    /// The GitHub release that hosts it.
    pub release: &'static str,
    /// The file name of the archive.
    pub archive: &'static str,
    /// Where it is downloaded from.
    pub url: &'static str,
    /// Size of the archive in bytes.
    pub bytes: u64,
    /// SHA-256 of the archive.
    pub sha256: &'static str,
    /// SHA-256 of its `SHA256SUMS` file: the identity of the unpacked grid ([`grid_digest`]).
    pub digest: &'static str,
    /// The files, in the order of `SHA256SUMS`.
    pub files: &'static [OfficialFile],
}

impl Official {
    /// Size of the unpacked files in bytes.
    pub fn unpacked_bytes(&self) -> u64 {
        self.files.iter().map(|f| f.bytes).sum::<u64>() + SUMS_BYTES
    }

    /// The file at `path`, if the package has it.
    pub fn file(&self, path: &str) -> Option<&OfficialFile> {
        self.files.iter().find(|f| f.path == path)
    }
}

/// Size of the official `SHA256SUMS`.
const SUMS_BYTES: u64 = 769;

/// The official package: `pp_hj-grids-v1.tar.zst` of the release `grids-v1`.
pub const OFFICIAL: Official = Official {
    name: "pp_hj-grids-v1",
    release: "grids-v1",
    archive: "pp_hj-grids-v1.tar.zst",
    url: "https://github.com/ValentinHirschi/pp_hj/releases/download/grids-v1/pp_hj-grids-v1.tar.zst",
    bytes: 1_639_990_132,
    sha256: "bf0c5ee8ac782e5cb9b3f592c536d4aa0f0533b8ae28b6dc1f1fffd0039a35af",
    digest: "94e8a4ff4827cea26af0e8711300ac12d489bad0ed3403c2bf7f60ec13f35bd9",
    files: &[
        OfficialFile {
            path: "planar-full.pphj",
            bytes: 169_015_847,
            sha256: "b8e0369d71c1c25b61e3e83971ce86d22203c9ad61aaee2605be9475d832585b",
            records: Some(32_689),
            rho: None,
            min_verified_digits: Some(24),
        },
        OfficialFile {
            path: "nonplanar-full.pphj",
            bytes: 226_319_868,
            sha256: "c5af870a9a139ad647bad164f3f6a57349f035e9778137e3ba4ee4c9e0218994",
            records: Some(32_687),
            rho: None,
            min_verified_digits: Some(24),
        },
        OfficialFile {
            path: "GRID_MANIFEST.json",
            bytes: 8_999,
            sha256: "4ca5c6fd089bfd80dcff939765f342aed66f952c8fba805c2abe14136bef74a9",
            records: None,
            rho: None,
            min_verified_digits: None,
        },
        OfficialFile {
            path: "qcd/qcd-1l-top.pphj",
            bytes: 60_452_259,
            sha256: "7d830138af1bf5ed92548c6581010e9d2ef8b1e049e346b9c46fb2a308725804",
            records: Some(41_800),
            rho: Some(7.386e-23),
            min_verified_digits: Some(19),
        },
        OfficialFile {
            path: "qcd/qcd-1l-bottom.pphj",
            bytes: 72_271_857,
            sha256: "b561aeff4eb23e350114765258a99adaa15de871a653a57b78a909079f1bf529",
            records: Some(41_800),
            rho: Some(3.078e-24),
            min_verified_digits: Some(20),
        },
        OfficialFile {
            path: "qcd/qcd-2l-top.pphj",
            bytes: 1_639_698_777,
            sha256: "61b634569f06383028dfba3f30f2c2e27f5b3ae21ba3a66e43d137b1a2b91a11",
            records: Some(41_800),
            rho: Some(4.559e-25),
            min_verified_digits: Some(17),
        },
        OfficialFile {
            path: "qcd/qcd-2l-bottom.pphj",
            bytes: 1_720_597_818,
            sha256: "1b308fd85765ac21f9dd93a46bab82bdd73c7600d9671aa14de764bff772f45a",
            records: Some(41_800),
            rho: Some(1.829e-20),
            min_verified_digits: Some(11),
        },
        OfficialFile {
            path: "qcd/QCD_MANIFEST.json",
            bytes: 20_673,
            sha256: "3b0934fc3277230edab520788f6d1fc50c602f47533bea76a83deea023f5c09e",
            records: None,
            rho: None,
            min_verified_digits: None,
        },
        OfficialFile {
            path: "README.txt",
            bytes: 1_584,
            sha256: "67f825cea7c2deb60d8af7cf04d0b42044e39cda9bb9a55cfaed56ec07af2716",
            records: None,
            rho: None,
            min_verified_digits: None,
        },
    ],
};

/// The file of an unpacked grid that lists the SHA-256 of every other file.
pub const SUMS: &str = "SHA256SUMS";

/// The manifest of a grid made with [`pack`] ([`PackManifest`]).
pub const MANIFEST: &str = "PP_HJ_GRID.json";

/// The subdirectory of the grid that holds the grown layer.
pub const GROWN: &str = "grown";

/// The subdirectory of the grid where [`fetch`] and [`install`] keep their downloads, the
/// extracted files before they are put into place, and the journal of an installation.
pub const WORK: &str = ".pp_hj-grids";

/// The fixed modification time of the entries of the archives (2026-11-30 00:00 UTC, as in
/// the official package).
pub const ARCHIVE_MTIME: u64 = 1_795_996_800;

/// The grid's standard of accuracy for grown QCD records of `system` and `mass`: the fewest
/// verified digits a record of the official bank claims (one loop: 19 top, 20 bottom; two
/// loops: 17 top, 11 bottom). Grown records below it are not stored, and not used when read.
pub fn qcd_standard(system: crate::masters::System, mass: crate::masters::banks::Mass) -> u32 {
    let path = format!("qcd/{}-{}.pphj", system.name(), mass.name());
    OFFICIAL.file(&path).and_then(|f| f.min_verified_digits).unwrap_or(0)
}

/// `rho` of the official bank of `system` and `mass` ([`OfficialFile::rho`]).
pub fn qcd_rho(system: crate::masters::System, mass: crate::masters::banks::Mass) -> f64 {
    let path = format!("qcd/{}-{}.pphj", system.name(), mass.name());
    OFFICIAL.file(&path).and_then(|f| f.rho).unwrap_or(0.0)
}

/// The data directory of the grid when `$PP_HJ_CACHE_DIR` is not set:
/// `$XDG_DATA_HOME/pp_hj/grids` (an absolute `XDG_DATA_HOME` only), else
/// `$HOME/.local/share/pp_hj/grids`; `None` without a home directory.
pub fn data_dir() -> Option<PathBuf> {
    let base = std::env::var_os("XDG_DATA_HOME")
        .map(PathBuf::from)
        .filter(|p| p.is_absolute())
        .or_else(|| {
            std::env::var_os("HOME")
                .filter(|h| !h.is_empty())
                .map(|home| PathBuf::from(home).join(".local").join("share"))
        })?;
    Some(base.join("pp_hj").join("grids"))
}

/// `$PP_HJ_CACHE_DIR`, if set and not empty.
fn variable() -> Option<PathBuf> {
    std::env::var_os(crate::cache::BANK_DIR_VARIABLE)
        .filter(|v| !v.is_empty())
        .map(PathBuf::from)
}

/// Where [`fetch`] installs the grid and where growth writes by default: `$PP_HJ_CACHE_DIR`
/// if set, else [`data_dir`].
///
/// # Errors
/// [`Error::InvalidInput`] when neither the variable nor a home directory is set.
pub fn default_dir() -> Result<PathBuf> {
    variable().or_else(data_dir).ok_or_else(|| {
        Error::InvalidInput(format!(
            "no grid directory: set {} (or HOME, for the default {})",
            crate::cache::BANK_DIR_VARIABLE,
            "~/.local/share/pp_hj/grids"
        ))
    })
}

/// The grid directory that computations read: `$PP_HJ_CACHE_DIR` if set, else
/// [`data_dir`] if it exists.
pub fn active_dir() -> Option<PathBuf> {
    variable().or_else(|| data_dir().filter(|d| d.is_dir()))
}

/// The grown layer of the grid `grid`: `<grid>/grown`.
pub fn grown_layer(grid: &Path) -> PathBuf {
    grid.join(GROWN)
}

/// Where a grid directory came from, for messages.
fn origin_of(directory: &Path) -> &'static str {
    if variable().as_deref() == Some(directory) {
        "$PP_HJ_CACHE_DIR"
    } else if data_dir().as_deref() == Some(directory) {
        "the default data directory"
    } else {
        "given"
    }
}

/// SHA-256 of a byte string, as hexadecimal.
pub fn sha256_hex(bytes: &[u8]) -> String {
    hex(&Sha256::digest(bytes))
}

pub(crate) fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

/// SHA-256 and size of a file (read in 4 MB blocks; `progress` gets the bytes read).
pub(crate) fn sha256_of_file(path: &Path, progress: &dyn Fn(u64)) -> Result<(u64, String)> {
    let mut file = File::open(path)?;
    let mut hash = Sha256::new();
    let mut buffer = vec![0u8; 1 << 22];
    let mut total = 0u64;
    loop {
        crate::progress::check()?;
        let n = file.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        hash.update(&buffer[..n]);
        total += n as u64;
        progress(n as u64);
    }
    Ok((total, hex(&hash.finalize())))
}

/// The identity of an unpacked grid: the SHA-256 of its `SHA256SUMS` file. Two grids with
/// the same files have the same digest, however they were installed.
pub fn grid_digest(directory: &Path) -> Result<Option<String>> {
    match std::fs::read(directory.join(SUMS)) {
        Ok(bytes) => Ok(Some(sha256_hex(&bytes))),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(None),
        Err(error) => Err(error.into()),
    }
}

/// Parse a `SHA256SUMS` text (`<64 hex digits>  <path>` per line; `*` binary marks
/// accepted) into `(path, sha256)` in file order. Paths must be relative, plain and unique.
pub(crate) fn parse_sums(text: &str) -> Result<Vec<(String, String)>> {
    let mut out: Vec<(String, String)> = Vec::new();
    for (number, line) in text.lines().enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let bad = || Error::Cache(format!("{SUMS}, line {}: not '<sha256>  <path>'", number + 1));
        let (sum, rest) = line.split_once(' ').ok_or_else(bad)?;
        let path = rest.trim_start_matches(' ').trim_start_matches('*');
        if sum.len() != 64 || !sum.chars().all(|c| c.is_ascii_hexdigit()) || path.is_empty() {
            return Err(bad());
        }
        check_relative(path)?;
        if out.iter().any(|(p, _)| p == path) {
            return Err(Error::Cache(format!("{SUMS} lists {path} twice")));
        }
        out.push((path.to_owned(), sum.to_ascii_lowercase()));
    }
    Ok(out)
}

/// A text file of at most `limit` bytes.
pub(crate) fn read_bounded(path: &Path, limit: u64) -> Result<String> {
    let file = File::open(path)?;
    let mut text = String::new();
    file.take(limit + 1).read_to_string(&mut text).map_err(|e| Error::Cache(format!("{}: {e}", path.display())))?;
    if text.len() as u64 > limit {
        return Err(Error::Cache(format!("{} is larger than {limit} bytes", path.display())));
    }
    Ok(text)
}

/// A name part that no other call of this process or another uses at the same time: the
/// process id, a counter and the time.
#[cfg_attr(not(feature = "grid-archives"), allow(dead_code))] // used by the archive code only
pub(crate) fn unique() -> String {
    static COUNTER: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
    let n = COUNTER.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let nanos = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.subsec_nanos());
    format!("{}-{n}-{nanos}", std::process::id())
}

/// Whether a text is 64 lower-case or upper-case hexadecimal digits.
pub(crate) fn is_sha256(text: &str) -> bool {
    text.len() == 64 && text.chars().all(|c| c.is_ascii_hexdigit())
}

/// The lock of the moment an installation puts files into place
/// (`<grid>/.pp_hj-grids/commit.lock`): exclusive for the installation, shared for readers
/// opening the grid's banks and for packing, so that readers never open a grid in the middle
/// of a switch.
pub(crate) const COMMIT_LOCK: &str = "commit.lock";

/// Before the banks of the grid `grid` are opened: an error when an installation into it was
/// interrupted (its journal is there; the next `fetch` or `install` finishes it), else the
/// shared commit lock, held while the files are opened (`None` where the grid has no work
/// directory or the file system no locks).
pub(crate) fn reading(grid: &Path) -> Result<Option<File>> {
    let work = grid.join(WORK);
    if work.join(types::JOURNAL).exists() {
        return Err(Error::Cache(format!(
            "an installation into the grid {} was interrupted; run `pp_hj grids fetch` (or the install command \
             again) to finish it",
            grid.display()
        )));
    }
    let path = work.join(COMMIT_LOCK);
    let Ok(file) = File::open(&path) else { return Ok(None) };
    match file.lock_shared() {
        Ok(()) => Ok(Some(file)),
        Err(error) if crate::cache::lock_unsupported(&error) => Ok(None),
        Err(error) => Err(error.into()),
    }
}

/// The text of a `SHA256SUMS` file for `(path, sha256)` pairs, in the given order.
#[cfg_attr(not(feature = "grid-archives"), allow(dead_code))] // used by the archive code only
pub(crate) fn format_sums(entries: &[(String, String)]) -> String {
    entries.iter().map(|(path, sum)| format!("{sum}  {path}\n")).collect()
}

/// Refuse a path that is absolute, has a component that is empty or starts with `.` (`.`,
/// `..`, hidden files such as the work directory), or characters outside a plain set.
pub(crate) fn check_relative(path: &str) -> Result<()> {
    let plain = !path.is_empty()
        && path.len() <= 255
        && !path.starts_with('/')
        && path.split('/').all(|part| {
            !part.is_empty()
                && !part.starts_with('.')
                && part.chars().all(|c| c.is_ascii_alphanumeric() || matches!(c, '-' | '_' | '.' | '+'))
        });
    if plain {
        Ok(())
    } else {
        Err(Error::Cache(format!("the path {path:?} is not a plain relative path")))
    }
}

/// The base a packed grid was made from ([`PackManifest::base`]).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct BaseIdentity {
    /// Its name (`pp_hj-grids-v1` for the official package).
    pub name: String,
    /// Whether it is the official package.
    pub official: bool,
    /// Its identity, [`grid_digest`] (the SHA-256 of its `SHA256SUMS`).
    pub digest: String,
    /// The SHA-256 of the archive it was installed from, where known (the official one's).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub archive_sha256: Option<String>,
    /// The identities of the grids the base was made from in turn (its own base, that one's
    /// base, ...), so that an overlay made on any of them installs on it.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub ancestors: Vec<String>,
    /// The SHA-256 of the base's manifests that the pack left out because the banks they
    /// describe changed (`GRID_MANIFEST.json`, `qcd/QCD_MANIFEST.json`).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub manifests: BTreeMap<String, String>,
}

/// What made a packed grid.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct MadeWith {
    /// The version of pp_hj.
    pub pp_hj: String,
    /// The git commit pp_hj was built from (`unknown` outside a checkout).
    pub commit: String,
}

impl MadeWith {
    /// This build.
    pub fn this_build() -> MadeWith {
        MadeWith {
            pp_hj: env!("CARGO_PKG_VERSION").to_owned(),
            commit: option_env!("PP_HJ_GIT_COMMIT").unwrap_or("unknown").to_owned(),
        }
    }
}

/// One bank of a packed grid ([`PackManifest::banks`]).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PackedBank {
    /// Path inside the grid.
    pub path: String,
    /// The family or system: `planar`, `nonplanar`, `qcd-1l`, `qcd-2l`.
    pub family: String,
    /// For a QCD bank: `top` or `bottom`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mass: Option<String>,
    /// Records in the file.
    pub records: usize,
    /// Records of the base's bank (zero in an overlay).
    pub base_records: usize,
    /// Records the grown layer added (an overlay: every record).
    pub added: usize,
    /// Size in bytes.
    pub bytes: u64,
    /// SHA-256.
    pub sha256: String,
}

/// The manifest `PP_HJ_GRID.json` of an archive made with [`pack`].
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PackManifest {
    /// `pp_hj-grid-pack-v1`.
    pub schema: String,
    /// `full` (the base and the grown records, the official layout) or `overlay` (the
    /// grown records only, to install on top of the base).
    pub kind: String,
    /// The name of the archive and of its top directory.
    pub name: String,
    /// Free text given by whoever packed it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub description: Option<String>,
    /// Who packed it, as they gave it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub author: Option<String>,
    /// What packed it.
    pub made_with: MadeWith,
    /// The grid it extends.
    pub base: BaseIdentity,
    /// The banks of the archive.
    pub banks: Vec<PackedBank>,
    /// The grown records: how many, and their provenance (the first part of each record's
    /// provenance text, with the number of records that have it).
    pub grown: GrownSummary,
}

/// The grown records of a packed grid.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct GrownSummary {
    /// Records added to the base.
    pub records: usize,
    /// Provenance summary: text (up to its first `:`) and count.
    pub provenance: BTreeMap<String, usize>,
}

/// The schema name of [`PackManifest`].
pub const PACK_SCHEMA: &str = "pp_hj-grid-pack-v1";

impl PackManifest {
    /// Parse and check a manifest.
    ///
    /// # Errors
    /// [`Error::Cache`] for text that is not a manifest of this schema.
    pub fn parse(text: &str) -> Result<PackManifest> {
        let manifest: PackManifest = serde_json::from_str(text)
            .map_err(|e| Error::Cache(format!("{MANIFEST} is not a grid manifest: {e}")))?;
        if manifest.schema != PACK_SCHEMA {
            return Err(Error::Cache(format!(
                "{MANIFEST} has schema {}, this pp_hj reads {PACK_SCHEMA}",
                manifest.schema
            )));
        }
        if manifest.kind != "full" && manifest.kind != "overlay" {
            return Err(Error::Cache(format!("{MANIFEST}: unknown kind {:?}", manifest.kind)));
        }
        check_relative(&manifest.name)?;
        if !is_sha256(&manifest.base.digest)
            || manifest.base.archive_sha256.as_deref().is_some_and(|s| !is_sha256(s))
            || manifest.base.ancestors.iter().any(|d| !is_sha256(d))
        {
            return Err(Error::Cache(format!("{MANIFEST}: a base digest is not a SHA-256")));
        }
        for bank in &manifest.banks {
            check_relative(&bank.path)?;
            if !is_sha256(&bank.sha256) {
                return Err(Error::Cache(format!("{MANIFEST}: the SHA-256 of {} is not a SHA-256", bank.path)));
            }
        }
        Ok(manifest)
    }

    /// The manifest as pretty JSON with a final newline.
    pub fn to_text(&self) -> String {
        serde_json::to_string_pretty(self).expect("a manifest serialises") + "\n"
    }
}

/// The summary key of a provenance text: up to its first `": "` (so that `arXiv:...` and
/// `doi:...` stay whole), at most 120 characters.
#[cfg_attr(not(feature = "grid-archives"), allow(dead_code))] // used by the archive code only
pub(crate) fn provenance_key(text: &str) -> String {
    let head = text.split(": ").next().unwrap_or(text).trim();
    head.chars().take(120).collect()
}

/// One bank of an installed grid ([`GridStatus::banks`]).
#[derive(Clone, Debug, Serialize)]
pub struct BankStatus {
    /// Path inside the grid.
    pub path: String,
    /// `planar`, `nonplanar`, `qcd-1l`, `qcd-2l` (empty when the file does not open).
    pub family: String,
    /// For a QCD bank: `top` or `bottom`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mass: Option<String>,
    /// `base` or `grown`.
    pub layer: String,
    /// Records in the file.
    pub records: usize,
    /// Size in bytes.
    pub bytes: u64,
}

/// What [`status`] found.
#[derive(Clone, Debug, Serialize)]
pub struct GridStatus {
    /// The grid directory.
    pub directory: PathBuf,
    /// Where the directory came from: `$PP_HJ_CACHE_DIR`, `the default data directory` or
    /// `given`.
    pub origin: String,
    /// Whether the directory exists.
    pub exists: bool,
    /// `official` (the official package), `enhanced` (a full grid made with
    /// [`pack`]), `unidentified` (files without a known identity), `incomplete` (an
    /// installation was interrupted) or `none` (no base grid).
    pub kind: String,
    /// The name of the base layer (`pp_hj-grids-v1`, or a packed grid's).
    pub name: Option<String>,
    /// [`grid_digest`] of the base layer.
    pub digest: Option<String>,
    /// For an enhanced grid: its manifest.
    pub manifest: Option<PackManifest>,
    /// The banks, base and grown layer.
    pub banks: Vec<BankStatus>,
    /// Records of the base layer.
    pub base_records: usize,
    /// Records of the grown layer.
    pub grown_records: usize,
    /// The grown layer's directory.
    pub grown_directory: PathBuf,
    /// Bytes on disk (base and grown layer, without downloads kept).
    pub disk_bytes: u64,
    /// Whether the quick checks pass (every file of `SHA256SUMS` present with its size,
    /// every bank opens).
    pub ok: bool,
    /// What the checks found wrong, and notes.
    pub problems: Vec<String>,
    /// The command that installs the official grid here, when it is missing.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub hint: Option<String>,
}

/// Open a bank file and describe it: family, mass (QCD) and records.
pub(crate) fn describe_bank(path: &Path) -> Result<(String, Option<String>, usize)> {
    if crate::cache::other_schema(path).is_some() {
        let file = crate::cache::v2::BankFile::open(path)?;
        let mass = match file.index.first() {
            Some(entry) => Some(
                crate::masters::banks::Mass::of_pp4(&entry.head.point[0])
                    .ok_or_else(|| Error::Cache(format!("{}: records at an unknown mass ratio", path.display())))?
                    .name()
                    .to_owned(),
            ),
            None => None,
        };
        Ok((file.layout.name.clone(), mass, file.len()))
    } else {
        let bank = crate::cache::PointBank::new();
        let report = bank.load(path)?;
        if let Some(damage) = report.damage {
            return Err(Error::Cache(format!("{}: {damage}", path.display())));
        }
        Ok((crate::cache::family_name(report.family).to_owned(), None, bank.total_len()))
    }
}

/// The bank files of a directory tree (`*.pphj`, sorted, relative paths), skipping the
/// work directory.
pub(crate) fn bank_files_under(root: &Path) -> Result<Vec<String>> {
    let mut out = Vec::new();
    let mut stack = vec![PathBuf::new()];
    while let Some(relative) = stack.pop() {
        let directory = root.join(&relative);
        let entries = match std::fs::read_dir(&directory) {
            Ok(entries) => entries,
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => continue,
            Err(error) => return Err(error.into()),
        };
        for entry in entries {
            let entry = entry?;
            let name = entry.file_name().to_string_lossy().into_owned();
            if name.starts_with('.') {
                continue;
            }
            let path = relative.join(&name);
            let kind = entry.file_type()?;
            if kind.is_dir() {
                stack.push(path);
            } else if name.ends_with(".pphj") {
                out.push(path.to_string_lossy().replace('\\', "/"));
            }
        }
    }
    out.sort();
    Ok(out)
}

/// Bytes of the files under `root`, the work directory excluded.
fn disk_bytes(root: &Path) -> u64 {
    let mut total = 0;
    let mut stack = vec![root.to_path_buf()];
    while let Some(directory) = stack.pop() {
        let Ok(entries) = std::fs::read_dir(&directory) else { continue };
        for entry in entries.flatten() {
            if entry.file_name() == WORK {
                continue;
            }
            match entry.metadata() {
                Ok(m) if m.is_dir() => stack.push(entry.path()),
                Ok(m) => total += m.len(),
                Err(_) => {}
            }
        }
    }
    total
}

/// The directory a function of this module works on: `directory`, else [`active_dir`],
/// else [`default_dir`].
pub(crate) fn resolve(directory: Option<&Path>) -> Result<PathBuf> {
    match directory {
        Some(directory) => Ok(directory.to_path_buf()),
        None => match active_dir() {
            Some(directory) => Ok(directory),
            None => default_dir(),
        },
    }
}

/// The kind and identity of the base layer of `directory` from its `SHA256SUMS` and
/// manifest: `(kind, name, digest, manifest)`.
/// The identity of a base layer: kind, name, digest and manifest ([`identify`]).
pub(crate) type Identity = (String, Option<String>, Option<String>, Option<PackManifest>);

pub(crate) fn identify(directory: &Path) -> Result<Identity> {
    if directory.join(WORK).join(types::JOURNAL).is_file() {
        return Ok(("incomplete".into(), None, None, None));
    }
    let Some(digest) = grid_digest(directory)? else {
        return Ok(("none".into(), None, None, None));
    };
    if digest == OFFICIAL.digest {
        return Ok(("official".into(), Some(OFFICIAL.name.into()), Some(digest), None));
    }
    match std::fs::read_to_string(directory.join(MANIFEST)) {
        Ok(text) => {
            let manifest = PackManifest::parse(&text)?;
            Ok(("enhanced".into(), Some(manifest.name.clone()), Some(digest), Some(manifest)))
        }
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
            Ok(("unidentified".into(), None, Some(digest), None))
        }
        Err(error) => Err(error.into()),
    }
}

/// What is installed in the grid directory (`None`: [`active_dir`], else [`default_dir`]),
/// with quick checks: every file of `SHA256SUMS` present (with its size, where the official
/// table or the manifest gives it) and every bank opens. [`verify`] checks the checksums.
///
/// # Errors
/// Only when no grid directory can be named, or a file cannot be read for a reason other
/// than its absence (problems of the grid itself are reported in [`GridStatus::problems`]).
pub fn status(directory: Option<&Path>) -> Result<GridStatus> {
    let directory = resolve(directory)?;
    let grown_directory = grown_layer(&directory);
    let mut out = GridStatus {
        origin: origin_of(&directory).to_owned(),
        exists: directory.is_dir(),
        directory: directory.clone(),
        kind: "none".into(),
        name: None,
        digest: None,
        manifest: None,
        banks: Vec::new(),
        base_records: 0,
        grown_records: 0,
        grown_directory: grown_directory.clone(),
        disk_bytes: 0,
        ok: false,
        problems: Vec::new(),
        hint: None,
    };
    // the command that installs the grid, in a build that has it
    let fetch = ARCHIVES.then(|| format!("pp_hj grids fetch{}", dir_argument(&directory)));
    if !out.exists {
        out.hint = fetch;
        out.problems.push(format!("{} does not exist", directory.display()));
        return Ok(out);
    }
    match identify(&directory) {
        Ok((kind, name, digest, manifest)) => {
            out.kind = kind;
            out.name = name;
            out.digest = digest;
            out.manifest = manifest;
        }
        Err(error) => {
            out.kind = "unidentified".into();
            out.problems.push(error.to_string());
        }
    }
    if out.kind == "incomplete" {
        out.problems.push(format!(
            "an installation was interrupted: run `pp_hj grids fetch{}` (or the install command again) to finish it",
            dir_argument(&directory)
        ));
    }
    if out.kind == "none" {
        out.hint = fetch;
    }
    // the base layer's files, as SHA256SUMS lists them
    let listed: Vec<(String, String)> = match std::fs::read_to_string(directory.join(SUMS)) {
        Ok(text) => parse_sums(&text).unwrap_or_else(|error| {
            out.problems.push(error.to_string());
            Vec::new()
        }),
        Err(_) => Vec::new(),
    };
    let sizes: BTreeMap<String, u64> = match (&out.kind[..], &out.manifest) {
        ("official", _) => OFFICIAL.files.iter().map(|f| (f.path.to_owned(), f.bytes)).collect(),
        (_, Some(manifest)) => manifest.banks.iter().map(|b| (b.path.clone(), b.bytes)).collect(),
        _ => BTreeMap::new(),
    };
    for (path, _) in &listed {
        match std::fs::metadata(directory.join(path)) {
            Ok(meta) => {
                if let Some(&expected) = sizes.get(path)
                    && meta.len() != expected
                {
                    out.problems.push(format!("{path}: {} bytes, expected {expected}", meta.len()));
                }
            }
            Err(_) => out.problems.push(format!("{path} is missing")),
        }
    }
    // the banks of both layers
    let in_grown = |p: &str| p.starts_with(&format!("{GROWN}/"));
    for path in bank_files_under(&directory)? {
        let layer = if in_grown(&path) { "grown" } else { "base" };
        if layer == "base" && !listed.is_empty() && !listed.iter().any(|(p, _)| p == &path) {
            out.problems.push(format!("{path} is not listed in {SUMS} (a file added by hand?)"));
        }
        let full = directory.join(&path);
        let bytes = std::fs::metadata(&full).map(|m| m.len()).unwrap_or(0);
        match describe_bank(&full) {
            Ok((family, mass, records)) => {
                if layer == "base" {
                    out.base_records += records;
                } else {
                    out.grown_records += records;
                }
                out.banks.push(BankStatus { path, family, mass, layer: layer.into(), records, bytes });
            }
            Err(error) => {
                out.problems.push(format!("{path} does not open as a bank: {error}"));
                out.banks.push(BankStatus {
                    path,
                    family: String::new(),
                    mass: None,
                    layer: layer.into(),
                    records: 0,
                    bytes,
                });
            }
        }
    }
    if out.kind == "official" {
        for file in OFFICIAL.files.iter().filter(|f| f.records.is_some()) {
            if let Some(bank) = out.banks.iter().find(|b| b.path == file.path)
                && Some(bank.records) != file.records
            {
                out.problems.push(format!(
                    "{}: {} records, the official package has {}",
                    file.path,
                    bank.records,
                    file.records.unwrap_or(0)
                ));
            }
        }
    }
    if let Some(manifest) = &out.manifest {
        for packed in &manifest.banks {
            if let Some(bank) = out.banks.iter().find(|b| b.path == packed.path)
                && bank.records != packed.records
            {
                out.problems.push(format!(
                    "{}: {} records, its manifest says {}",
                    packed.path, bank.records, packed.records
                ));
            }
        }
    }
    out.disk_bytes = disk_bytes(&directory);
    out.ok = matches!(&out.kind[..], "official" | "enhanced") && out.problems.is_empty();
    Ok(out)
}

/// ` --dir <directory>` unless the directory is the default one.
pub(crate) fn dir_argument(directory: &Path) -> String {
    if default_dir().ok().as_deref() == Some(directory) {
        String::new()
    } else {
        format!(" --dir {}", directory.display())
    }
}

/// The result of [`verify`].
#[derive(Clone, Debug, Serialize)]
pub struct VerifyReport {
    /// The grid directory.
    pub directory: PathBuf,
    /// The kind of the base layer ([`GridStatus::kind`]).
    pub kind: String,
    /// Files whose SHA-256 was checked, with the result (`ok` or what was wrong).
    pub files: BTreeMap<String, String>,
    /// Banks whose every record was decoded and checked (with `deep`), and the number of
    /// records.
    pub decoded: BTreeMap<String, usize>,
    /// Whether everything checks out.
    pub ok: bool,
    /// What was wrong.
    pub problems: Vec<String>,
    /// Seconds spent.
    pub seconds: f64,
}

/// Check the grid: the SHA-256 of every file of the base layer against `SHA256SUMS` (and,
/// for the official package, against the identity compiled into pp_hj), every bank of the
/// grown layer opened and, with `deep`, every record of every bank decoded and its accuracy
/// claim checked (minutes for the full grid). Progress is reported in bytes
/// ([`crate::progress`]).
///
/// # Errors
/// [`Error::Cancelled`] when the monitor is cancelled; problems of the grid are reported
/// in [`VerifyReport::problems`].
pub fn verify(directory: Option<&Path>, deep: bool) -> Result<VerifyReport> {
    let clock = std::time::Instant::now();
    let directory = resolve(directory)?;
    let state = status(Some(&directory))?;
    let mut report = VerifyReport {
        directory: directory.clone(),
        kind: state.kind.clone(),
        files: BTreeMap::new(),
        decoded: BTreeMap::new(),
        ok: false,
        problems: Vec::new(),
        seconds: 0.0,
    };
    let listed: Vec<(String, String)> = match read_bounded(&directory.join(SUMS), layout::MAX_METADATA_BYTES) {
        Ok(text) => match parse_sums(&text) {
            Ok(listed) => listed,
            Err(error) => {
                report.problems.push(error.to_string());
                Vec::new()
            }
        },
        Err(_) => {
            report.problems.push(format!("no {SUMS} in {}: no base grid installed", directory.display()));
            Vec::new()
        }
    };
    // the identity recorded by the installation, against the files now
    if let Ok(text) = read_bounded(&directory.join(WORK).join(types::INSTALLED), 1 << 20)
        && let Ok(installed) = serde_json::from_str::<types::Installed>(&text)
        && state.digest.as_deref() != Some(installed.digest.as_str())
    {
        report.problems.push(format!(
            "the grid's {SUMS} changed since {} was installed (installed digest {}, now {})",
            installed.name,
            installed.digest.chars().take(12).collect::<String>(),
            state.digest.as_deref().map_or_else(|| "none".to_owned(), |d| d.chars().take(12).collect())
        ));
    }
    // a packed grid's manifest against SHA256SUMS
    if let Some(manifest) = &state.manifest {
        for bank in &manifest.banks {
            if !listed.iter().any(|(p, sum)| p == &bank.path && sum.eq_ignore_ascii_case(&bank.sha256)) {
                report.problems.push(format!("{}: {MANIFEST} and {SUMS} disagree", bank.path));
            }
        }
    }
    let total: u64 = listed
        .iter()
        .filter_map(|(p, _)| std::fs::metadata(directory.join(p)).ok().map(|m| m.len()))
        .sum();
    crate::progress::report(|m| {
        m.set_stage(crate::progress::Stage::Grid, "checking SHA-256");
        m.add_bytes(total);
    });
    for (path, expected) in &listed {
        let full = directory.join(path);
        let result = match sha256_of_file(&full, &|n| crate::progress::report(|m| m.bytes_done(n))) {
            Ok((_, sum)) if &sum == expected => "ok".to_owned(),
            Ok((_, sum)) => format!("SHA-256 {sum}, {SUMS} says {expected}"),
            Err(Error::Cancelled(message)) => return Err(Error::Cancelled(message)),
            Err(error) => format!("unreadable: {error}"),
        };
        if result != "ok" {
            report.problems.push(format!("{path}: {result}"));
        }
        if state.kind == "official"
            && let Some(file) = OFFICIAL.file(path)
            && file.sha256 != expected
        {
            report.problems.push(format!("{path}: {SUMS} differs from the official package"));
        }
        report.files.insert(path.clone(), result);
    }
    report.problems.extend(state.problems.iter().filter(|p| !p.contains("does not open")).cloned());
    for bank in &state.banks {
        if bank.family.is_empty() {
            report.problems.push(format!("{} does not open as a bank", bank.path));
        }
    }
    if deep {
        crate::progress::report(|m| m.set_stage(crate::progress::Stage::Grid, "decoding every record"));
        for bank in state.banks.iter().filter(|b| !b.family.is_empty()) {
            crate::progress::check()?;
            let full = directory.join(&bank.path);
            let result = if bank.family.starts_with("qcd") {
                crate::cache::v2::BankFile::open(&full).and_then(|f| f.verify()).map(|r| r.records)
            } else {
                crate::cache::PointBank::verify_file(&full, true).map(|r| r.live_records)
            };
            match result {
                Ok(records) => {
                    report.decoded.insert(bank.path.clone(), records);
                }
                Err(error) => report.problems.push(format!("{}: {error}", bank.path)),
            }
        }
    }
    if state.kind == "unidentified" {
        report.problems.push(format!("the grid is neither the official one nor a packed one (no {MANIFEST})"));
    }
    report.ok = report.problems.is_empty() && !listed.is_empty();
    report.seconds = clock.elapsed().as_secs_f64();
    Ok(report)
}

/// A writer that hashes and counts what passes through it.
#[cfg_attr(not(feature = "grid-archives"), allow(dead_code))] // used by the archive code only
pub(crate) struct HashingWriter<W: Write> {
    pub(crate) inner: W,
    hash: Sha256,
    pub(crate) bytes: u64,
}

#[cfg_attr(not(feature = "grid-archives"), allow(dead_code))] // used by the archive code only
impl<W: Write> HashingWriter<W> {
    pub(crate) fn new(inner: W) -> Self {
        HashingWriter { inner, hash: Sha256::new(), bytes: 0 }
    }

    /// The hexadecimal SHA-256 and the count so far, and the inner writer.
    pub(crate) fn finish(self) -> (String, u64, W) {
        (hex(&self.hash.finalize()), self.bytes, self.inner)
    }
}

impl<W: Write> Write for HashingWriter<W> {
    fn write(&mut self, buffer: &[u8]) -> std::io::Result<usize> {
        let n = self.inner.write(buffer)?;
        self.hash.update(&buffer[..n]);
        self.bytes += n as u64;
        Ok(n)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.inner.flush()
    }
}

/// Write `bytes` to `path` atomically (a temporary file in the same directory, synced,
/// renamed).
#[cfg_attr(not(feature = "grid-archives"), allow(dead_code))] // used by the archive code only
pub(crate) fn write_atomic(path: &Path, bytes: &[u8]) -> Result<()> {
    let temporary = path.with_file_name(format!(
        ".{}.tmp-{}",
        path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default(),
        std::process::id()
    ));
    let mut file = File::create(&temporary)?;
    file.write_all(bytes)?;
    file.sync_all()?;
    drop(file);
    std::fs::rename(&temporary, path)?;
    Ok(())
}

/// Human-readable bytes (`1.64 GB`).
pub fn human_bytes(bytes: u64) -> String {
    let b = bytes as f64;
    if b >= 1e9 {
        format!("{:.2} GB", b / 1e9)
    } else if b >= 1e6 {
        format!("{:.1} MB", b / 1e6)
    } else if b >= 1e3 {
        format!("{:.1} kB", b / 1e3)
    } else {
        format!("{bytes} B")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sums_round_trip_and_refuse_unsafe_paths() {
        let entries = vec![("a.pphj".to_owned(), "0".repeat(64)), ("qcd/b.pphj".to_owned(), "f".repeat(64))];
        assert_eq!(parse_sums(&format_sums(&entries)).unwrap(), entries);
        assert!(parse_sums(&format!("{}  ../x\n", "0".repeat(64))).is_err());
        assert!(parse_sums(&format!("{}  /x\n", "0".repeat(64))).is_err());
        assert!(parse_sums("abc  x\n").is_err());
    }

    #[test]
    fn the_official_identity_is_consistent() {
        assert_eq!(OFFICIAL.files.len(), 9);
        assert!(OFFICIAL.url.ends_with(&format!("{}/{}", OFFICIAL.release, OFFICIAL.archive)));
        assert_eq!(OFFICIAL.unpacked_bytes(), 3_888_388_451);
        // the official SHA256SUMS, rebuilt from the table, has the official digest
        let entries: Vec<(String, String)> =
            OFFICIAL.files.iter().map(|f| (f.path.to_owned(), f.sha256.to_owned())).collect();
        let text = format_sums(&entries);
        assert_eq!(text.len() as u64, SUMS_BYTES);
        assert_eq!(sha256_hex(text.as_bytes()), OFFICIAL.digest);
    }

    #[test]
    fn provenance_keys_stop_at_the_first_colon() {
        assert_eq!(provenance_key("grown by pp_hj 0.1.0 (abc): kernel transport"), "grown by pp_hj 0.1.0 (abc)");
        assert_eq!(provenance_key("boundary grid (arXiv:2206.10490): rest"), "boundary grid (arXiv:2206.10490)");
        assert_eq!(provenance_key("plain"), "plain");
    }
}
