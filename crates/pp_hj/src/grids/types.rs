//! The options and reports of [`super::fetch`], [`super::install`] and [`super::pack`], and
//! the names of the files an installation leaves in the grid's work directory.
//!
//! They are defined apart from the operations: a build without the cargo feature
//! `grid-archives` (the WebAssembly build) has no archives, no download and no installation,
//! but the same API, whose three operations return an "unsupported" error (the module
//! `unavailable`), and it still reads grids that are there ([`super::status`],
//! [`super::verify`]).

use std::collections::BTreeMap;
use std::path::PathBuf;

use serde::{Deserialize, Serialize};

use super::{BaseIdentity, MadeWith, PackManifest};

/// The journal of an installation's last step.
pub(crate) const JOURNAL: &str = "commit.json";

/// Options of [`super::fetch`].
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

/// Options of [`super::install`].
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

/// What [`super::fetch`] or [`super::install`] did.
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

/// The default zstd level of [`super::pack`].
pub const DEFAULT_LEVEL: i32 = 12;

/// Options of [`super::pack`].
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

/// What [`super::pack`] wrote.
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
