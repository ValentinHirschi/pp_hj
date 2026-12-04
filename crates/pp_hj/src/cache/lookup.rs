//! The banks every computation should use: [`default_banks`], and the shipped bank
//! embedded in the library.

use std::path::{Path, PathBuf};

use super::{BANK_DIR_VARIABLE, LoadReport, PointBank, SkippedFile, default_bank_dir};
use crate::{Error, Result};

/// Whether this build embeds the shipped bank (cargo feature `embedded-bank`, on by
/// default).
pub const EMBEDDED_BANK: bool = cfg!(feature = "embedded-bank");

#[cfg(feature = "embedded-bank")]
static EMBEDDED: [(&str, &[u8]); 2] = [
    (
        "planar.pphj",
        include_bytes!("../../../../data/cache/planar.pphj"),
    ),
    (
        "nonplanar.pphj",
        include_bytes!("../../../../data/cache/nonplanar.pphj"),
    ),
];

#[cfg(not(feature = "embedded-bank"))]
static EMBEDDED: [(&str, &[u8]); 0] = [];

/// The files of `data/cache` embedded in the library at compile time, as
/// `(file name, content)`: the shipped bank, byte for byte. Empty when the cargo
/// feature `embedded-bank` is disabled.
pub fn embedded_files() -> &'static [(&'static str, &'static [u8])] {
    &EMBEDDED
}

/// Whether this build embeds the shipped QCD node banks (cargo feature
/// `embedded-qcd-bank`; the WebAssembly build selects it).
pub const EMBEDDED_QCD_BANK: bool = cfg!(feature = "embedded-qcd-bank");

/// The name under which the embedded QCD node banks stand among the directories searched
/// for QCD banks ([`crate::masters::banks::default_bank_dirs`]): a label, not a directory of
/// the file system. `embedded:data/cache/qcd/<file>` names one of them, and
/// [`super::v2::BankFile::open`] opens it from the library's own bytes.
pub const EMBEDDED_QCD_DIRECTORY: &str = "embedded:data/cache/qcd";

#[cfg(feature = "embedded-qcd-bank")]
static EMBEDDED_QCD: [(&str, &[u8]); 4] = [
    (
        "qcd-1l-top.pphj",
        include_bytes!("../../../../data/cache/qcd/qcd-1l-top.pphj"),
    ),
    (
        "qcd-1l-bottom.pphj",
        include_bytes!("../../../../data/cache/qcd/qcd-1l-bottom.pphj"),
    ),
    (
        "qcd-2l-top.pphj",
        include_bytes!("../../../../data/cache/qcd/qcd-2l-top.pphj"),
    ),
    (
        "qcd-2l-bottom.pphj",
        include_bytes!("../../../../data/cache/qcd/qcd-2l-bottom.pphj"),
    ),
];

#[cfg(not(feature = "embedded-qcd-bank"))]
static EMBEDDED_QCD: [(&str, &[u8]); 0] = [];

/// The files of `data/cache/qcd` embedded in the library at compile time, as
/// `(file name, content)`: the shipped QCD node banks (44 grid points per system and loop
/// mass), byte for byte. Empty when the cargo feature `embedded-qcd-bank` is disabled.
pub fn embedded_qcd_files() -> &'static [(&'static str, &'static [u8])] {
    &EMBEDDED_QCD
}

/// The embedded QCD bank that `path` names (`embedded:data/cache/qcd/<file>`,
/// [`EMBEDDED_QCD_DIRECTORY`]), if it is one.
pub fn embedded_qcd_file(path: &Path) -> Option<&'static [u8]> {
    let name = path.strip_prefix(EMBEDDED_QCD_DIRECTORY).ok()?.to_str()?;
    EMBEDDED_QCD.iter().find(|(file, _)| *file == name).map(|(_, bytes)| *bytes)
}

/// Merge the embedded shipped bank into `bank` (lazily: only the tables of contents are
/// read now). Returns one report per file, labelled `embedded:data/cache/<file>`; none
/// when the feature `embedded-bank` is disabled.
pub fn load_embedded(bank: &PointBank) -> Result<Vec<LoadReport>> {
    embedded_files()
        .iter()
        .map(|(name, bytes)| bank.load_static(bytes, format!("embedded:data/cache/{name}")))
        .collect()
}

/// A bank assembled by [`default_banks`], with a report for every file or buffer that
/// went into it, in the order they were loaded.
pub struct DefaultBanks {
    /// The merged bank.
    pub bank: PointBank,
    /// What was loaded from where.
    pub sources: Vec<LoadReport>,
    /// Files of the directories that were not loaded because they are point banks of
    /// another schema version (e.g. a QCD bank placed next to the electroweak ones).
    pub skipped: Vec<SkippedFile>,
}

/// Load `path`: a bank file, or every `*.pphj` file of a directory.
fn load_path(bank: &PointBank, path: &Path, skipped: &mut Vec<SkippedFile>) -> Result<Vec<LoadReport>> {
    if path.is_dir() {
        let (reports, other) = bank.load_dir_noting(path)?;
        skipped.extend(other);
        Ok(reports)
    } else {
        Ok(vec![bank.load(path)?])
    }
}

/// The banks every computation should use, merged into one [`PointBank`].
///
/// Sources, in this order:
///
/// 1. every entry of `explicit`: a bank file, or a directory whose `*.pphj` files are
///    all loaded;
/// 2. every `*.pphj` file of the grid directory ([`crate::grids::active_dir`]: the directory
///    named by the environment variable `PP_HJ_CACHE_DIR` if it is set and not empty, else
///    the data directory `~/.local/share/pp_hj/grids` if it exists; this is where
///    `pp_hj grids fetch` installs the grid), then of its grown layer `grown/` (records
///    grown by earlier runs). A variable that is not a directory is an
///    [`Error::InvalidInput`]. Point banks of another schema version there (QCD banks, whose
///    place is `qcd/`) are skipped and listed in [`DefaultBanks::skipped`];
/// 3. the shipped bank embedded in the library (cargo feature `embedded-bank`, on by
///    default). Without the feature, `data/cache` of the source tree the crate was built
///    from takes its place if `PP_HJ_CACHE_DIR` is not set and the directory exists.
///
/// All sources are merged: at a point present in several of them the more accurate
/// record is kept (more verified digits, then the smaller largest error), so the result
/// does not depend on the order. Files are loaded lazily and under a shared lock, so
/// banks that other processes are appending to can be used.
pub fn default_banks(explicit: &[PathBuf]) -> Result<DefaultBanks> {
    default_banks_with(explicit, crate::grids::active_dir())
}

/// [`default_banks`] with the grid directory given (`None`: no grid; the shipped bank and
/// the explicit paths only), whatever the environment says: for programs and tests that
/// must not depend on the user's installed grid. `$PP_HJ_CACHE_DIR` is not read.
pub fn default_banks_with(explicit: &[PathBuf], grid: Option<PathBuf>) -> Result<DefaultBanks> {
    let bank = PointBank::new();
    let mut sources = Vec::new();
    let mut skipped = Vec::new();
    for path in explicit {
        sources.extend(load_path(&bank, path, &mut skipped)?);
    }
    // the grid: $PP_HJ_CACHE_DIR, else the data directory where `pp_hj grids fetch`
    // installs it, and its grown layer
    if let Some(directory) = &grid {
        if !directory.is_dir() {
            return Err(Error::InvalidInput(format!(
                "the grid directory {} ({BANK_DIR_VARIABLE} or the data directory) is not a directory",
                directory.display()
            )));
        }
        // not in the middle of an installation's switch
        let _reading = crate::grids::reading(directory)?;
        sources.extend(load_path(&bank, directory, &mut skipped)?);
        let grown = crate::grids::grown_layer(directory);
        if grown.is_dir() {
            sources.extend(load_path(&bank, &grown, &mut skipped)?);
        }
    }
    if EMBEDDED_BANK {
        sources.extend(load_embedded(&bank)?);
    } else if grid.is_none() {
        let directory = default_bank_dir();
        if directory.is_dir() {
            sources.extend(load_path(&bank, &directory, &mut skipped)?);
        }
    }
    Ok(DefaultBanks { bank, sources, skipped })
}
