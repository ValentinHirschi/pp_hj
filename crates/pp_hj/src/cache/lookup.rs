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
    let bank = PointBank::new();
    let mut sources = Vec::new();
    let mut skipped = Vec::new();
    for path in explicit {
        sources.extend(load_path(&bank, path, &mut skipped)?);
    }
    let environment = std::env::var_os(BANK_DIR_VARIABLE).filter(|value| !value.is_empty());
    if let Some(directory) = &environment {
        let directory = Path::new(directory);
        if !directory.is_dir() {
            return Err(Error::InvalidInput(format!(
                "{BANK_DIR_VARIABLE}={} is not a directory",
                directory.display()
            )));
        }
    }
    // the grid: $PP_HJ_CACHE_DIR, else the data directory where `pp_hj grids fetch`
    // installs it, and its grown layer
    let grid = crate::grids::active_dir();
    if let Some(directory) = &grid {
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
