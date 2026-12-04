//! What a grid archive may hold, and the checks of every bank before it is used.
//!
//! Archives come from other people, so their content is checked against a fixed layout
//! ([`classify`]) before a byte is written, within budgets ([`Admission`]), and every bank
//! is decoded and checked before anything is put into place ([`validate_bank`]).

// Most of this module serves the archive reader; a build without it keeps what `verify` uses.
#![cfg_attr(not(feature = "grid-archives"), allow(dead_code))]

use std::collections::{BTreeMap, HashSet};
use std::path::Path;

use crate::cache::PointBank;
use crate::cache::v2::{BankFile, Layout};
use crate::ew::Family;
use crate::masters::System;
use crate::masters::banks::Mass;
use crate::{Error, Result};

/// The most entries (files and directories) an archive may have.
pub const MAX_ENTRIES: usize = 64;

/// The largest metadata file (`SHA256SUMS`, `README.txt`, the manifests).
pub const MAX_METADATA_BYTES: u64 = 1 << 20;

/// The largest bank file.
pub const MAX_BANK_BYTES: u64 = 4 << 30;

/// The most bytes an archive may unpack to.
pub const MAX_TOTAL_BYTES: u64 = 16 << 30;

/// The place of a file in a grid.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Slot {
    /// `SHA256SUMS`, `README.txt`, `PP_HJ_GRID.json`, `GRID_MANIFEST.json`,
    /// `qcd/QCD_MANIFEST.json`.
    Metadata,
    /// An electroweak bank at the top: `planar[-*].pphj`, `nonplanar[-*].pphj`.
    Electroweak(Family),
    /// A QCD bank: `qcd/<system>-<mass>.pphj`.
    Qcd(System, Mass),
    /// A grown electroweak bank: `grown/grown_<family>.pphj`.
    GrownElectroweak(Family),
    /// A grown QCD bank: `grown/qcd/<system>-<mass>.pphj`.
    GrownQcd(System, Mass),
}

impl Slot {
    /// Whether the slot is a bank.
    pub(crate) fn is_bank(self) -> bool {
        self != Slot::Metadata
    }

    /// Whether the slot belongs to the grown layer.
    pub(crate) fn is_grown(self) -> bool {
        matches!(self, Slot::GrownElectroweak(_) | Slot::GrownQcd(..))
    }

    /// The family or system name and the mass of a bank slot.
    pub(crate) fn names(self) -> (String, Option<String>) {
        match self {
            Slot::Metadata => (String::new(), None),
            Slot::Electroweak(f) | Slot::GrownElectroweak(f) => (crate::cache::family_name(f).to_owned(), None),
            Slot::Qcd(s, m) | Slot::GrownQcd(s, m) => (s.name().to_owned(), Some(m.name().to_owned())),
        }
    }
}

/// The directories an archive may hold (below its top directory).
const DIRECTORIES: [&str; 3] = ["qcd", "grown", "grown/qcd"];

/// The metadata files an archive may hold.
const METADATA: [&str; 5] = ["SHA256SUMS", "README.txt", "PP_HJ_GRID.json", "GRID_MANIFEST.json", "qcd/QCD_MANIFEST.json"];

/// The QCD bank of a file name `<system>-<mass>.pphj`.
fn qcd_slot(name: &str) -> Option<(System, Mass)> {
    let stem = name.strip_suffix(".pphj")?;
    for system in System::ALL {
        for mass in Mass::ALL {
            if stem == format!("{}-{}", system.name(), mass.name()) {
                return Some((system, mass));
            }
        }
    }
    None
}

/// The family of a top-level electroweak bank name: `planar.pphj`, `planar-<tag>.pphj`, and
/// the same for `nonplanar`, the tag of lower-case letters, digits, `-` and `_`.
fn electroweak_slot(name: &str) -> Option<Family> {
    let stem = name.strip_suffix(".pphj")?;
    for family in crate::cache::FAMILIES {
        let prefix = crate::cache::family_name(family);
        let ok = stem == prefix
            || stem.strip_prefix(prefix).and_then(|rest| rest.strip_prefix('-')).is_some_and(|tag| {
                !tag.is_empty() && tag.chars().all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '-' || c == '_')
            });
        if ok {
            return Some(family);
        }
    }
    None
}

/// The slot of a file at `path` (relative to the grid), or `None` when the layout of a grid
/// has no such file.
pub(crate) fn classify(path: &str) -> Option<Slot> {
    if METADATA.contains(&path) {
        return Some(Slot::Metadata);
    }
    let parts: Vec<&str> = path.split('/').collect();
    match parts.as_slice() {
        [name] => electroweak_slot(name).map(Slot::Electroweak),
        ["qcd", name] => qcd_slot(name).map(|(s, m)| Slot::Qcd(s, m)),
        ["grown", name] => crate::cache::FAMILIES
            .into_iter()
            .find(|&f| *name == format!("{}_{}.pphj", super::grown::EW_STEM, crate::cache::family_name(f)))
            .map(Slot::GrownElectroweak),
        ["grown", "qcd", name] => qcd_slot(name).map(|(s, m)| Slot::GrownQcd(s, m)),
        _ => None,
    }
}

/// The kind of an archive entry.
pub(crate) enum EntryKind {
    Directory,
    File,
}

/// The checks of the entries of an archive as they are read, before anything is written:
/// the layout ([`classify`]), names that differ only in case, the number of entries, the
/// size of each by its kind and in all, and, once `SHA256SUMS` and `PP_HJ_GRID.json` were
/// read (they come before the banks in a packed archive), that every later file is listed
/// with the size its manifest gives.
#[derive(Default)]
pub(crate) struct Admission {
    entries: usize,
    total: u64,
    names: HashSet<String>,
    folded: HashSet<String>,
    /// Files listed in `SHA256SUMS`, when read.
    listed: Option<HashSet<String>>,
    /// Sizes from `PP_HJ_GRID.json` or the official identity, when known.
    sizes: BTreeMap<String, u64>,
}

impl Admission {
    /// Admit an entry at `path` of `kind` and `size` bytes, or say why not.
    pub(crate) fn admit(&mut self, path: &str, kind: EntryKind, size: u64) -> Result<()> {
        let refuse = |why: String| Err(Error::Cache(format!("the archive entry {path:?} is refused: {why} (nothing was installed)")));
        self.entries += 1;
        if self.entries > MAX_ENTRIES {
            return refuse(format!("more than {MAX_ENTRIES} entries"));
        }
        if super::check_relative(path).is_err() {
            return refuse("not a plain relative path (hidden files and directories included)".into());
        }
        let folded = path.to_ascii_lowercase();
        if !self.names.insert(path.to_owned()) {
            return refuse("it appears twice".into());
        }
        if !self.folded.insert(folded) {
            return refuse("another entry differs from it only in case".into());
        }
        match kind {
            EntryKind::Directory => {
                if !DIRECTORIES.contains(&path) {
                    return refuse("a grid has no such directory".into());
                }
            }
            EntryKind::File => {
                let Some(slot) = classify(path) else {
                    return refuse("a grid has no such file (only its banks, SHA256SUMS, README.txt and manifests)".into());
                };
                let limit = if slot.is_bank() { MAX_BANK_BYTES } else { MAX_METADATA_BYTES };
                if size > limit {
                    return refuse(format!("{size} bytes, more than the {limit} allowed"));
                }
                if let Some(listed) = &self.listed
                    && path != super::SUMS
                    && !listed.contains(path)
                {
                    return refuse(format!("not listed in {}", super::SUMS));
                }
                if let Some(&expected) = self.sizes.get(path)
                    && expected != size
                {
                    return refuse(format!("{size} bytes, its manifest says {expected}"));
                }
                self.total += size;
                if self.total > MAX_TOTAL_BYTES {
                    return refuse(format!("the archive unpacks to more than {MAX_TOTAL_BYTES} bytes"));
                }
            }
        }
        Ok(())
    }

    /// Learn from a metadata file just written: the files `SHA256SUMS` lists, the sizes
    /// `PP_HJ_GRID.json` gives, or those of the official package.
    pub(crate) fn learn(&mut self, path: &str, written: &Path) -> Result<()> {
        if path == super::SUMS {
            let text = super::read_bounded(written, MAX_METADATA_BYTES)?;
            let entries = super::parse_sums(&text)?;
            if super::sha256_hex(text.as_bytes()) == super::OFFICIAL.digest {
                for file in super::OFFICIAL.files {
                    self.sizes.insert(file.path.to_owned(), file.bytes);
                }
            }
            let listed: HashSet<String> = entries.into_iter().map(|(p, _)| p).collect();
            // files written before SHA256SUMS must be listed too
            if let Some(unlisted) = self.names.iter().find(|n| *n != path && classify(n).is_some() && !listed.contains(*n)) {
                return Err(Error::Cache(format!("{unlisted} is not listed in the archive's {} (nothing was installed)", super::SUMS)));
            }
            self.listed = Some(listed);
        } else if path == super::MANIFEST {
            let text = super::read_bounded(written, MAX_METADATA_BYTES)?;
            let manifest = super::PackManifest::parse(&text)?;
            for bank in manifest.banks {
                self.sizes.insert(bank.path, bank.bytes);
            }
        }
        Ok(())
    }
}

/// Decode and check every record of the bank at `path` in `slot` (an archive's or the
/// grown layer's): the frame checks, the index against the payloads, the shape and the
/// accuracy claim of every record (an error must support the verified digits claimed); a
/// QCD bank must have this build's layout of its slot's system, every record at its slot's
/// mass ratio, on the principal root sheets and, in the grown layer, at the grid's standard
/// of accuracy ([`super::qcd_standard`]); an electroweak bank must be of its slot's family.
/// Empty banks are refused. Returns the records.
pub(crate) fn validate_bank(path: &Path, relative: &str, slot: Slot) -> Result<usize> {
    let refuse = |why: String| Error::Cache(format!("{relative} is a foreign or damaged bank: {why} (nothing was installed)"));
    match slot {
        Slot::Metadata => Err(refuse("not a bank slot".into())),
        Slot::Qcd(system, mass) | Slot::GrownQcd(system, mass) => {
            if crate::cache::other_schema(path).is_none() {
                return Err(refuse(format!("not a QCD bank of the {} system", system.name())));
            }
            let file = BankFile::open(path).map_err(|e| refuse(e.to_string()))?;
            let layout = Layout::qcd(system)?;
            if file.layout != layout {
                return Err(refuse(format!("a {} bank where its name says {}", file.layout.name, system.name())));
            }
            if file.is_empty() {
                return Err(refuse("no record".into()));
            }
            let pp4 = mass.pp4();
            let standard = super::qcd_standard(system, mass);
            for (i, entry) in file.index.iter().enumerate() {
                if entry.head.point.first() != Some(&pp4) {
                    return Err(refuse(format!("record {i} is not at the {} mass ratio its name says", mass.name())));
                }
                if entry.head.sheets.iter().any(|&b| b != 0) {
                    return Err(refuse(format!("record {i} is not on the principal root sheets")));
                }
                if slot.is_grown() && entry.head.verified_digits < standard {
                    return Err(refuse(format!(
                        "record {i} claims {} verified digits, below the grid's standard {standard}",
                        entry.head.verified_digits
                    )));
                }
                if !(entry.head.max_error.is_finite() && entry.head.max_error >= 0.0) {
                    return Err(refuse(format!("record {i} has no finite error")));
                }
            }
            let report = file.verify().map_err(|e| refuse(e.to_string()))?;
            Ok(report.records)
        }
        Slot::Electroweak(family) | Slot::GrownElectroweak(family) => {
            if crate::cache::other_schema(path).is_some() {
                return Err(refuse(format!("not an electroweak bank of the {} family", crate::cache::family_name(family))));
            }
            let report = PointBank::verify_file(path, true).map_err(|e| refuse(e.to_string()))?;
            if report.family != family {
                return Err(refuse(format!(
                    "a {} bank where its name says {}",
                    crate::cache::family_name(report.family),
                    crate::cache::family_name(family)
                )));
            }
            if report.record_frames == 0 {
                return Err(refuse("no record".into()));
            }
            if report.record_frames != report.live_records {
                return Err(refuse("several records at one point".into()));
            }
            Ok(report.live_records)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_layout_admits_the_grid_and_nothing_else() {
        assert_eq!(classify("planar-full.pphj"), Some(Slot::Electroweak(Family::Planar)));
        assert_eq!(classify("nonplanar-full.pphj"), Some(Slot::Electroweak(Family::Nonplanar)));
        assert_eq!(classify("planar-grown.pphj"), Some(Slot::Electroweak(Family::Planar)));
        assert_eq!(classify("qcd/qcd-2l-top.pphj"), Some(Slot::Qcd(System::TwoLoop, Mass::Top)));
        assert_eq!(classify("grown/qcd/qcd-2l-bottom.pphj"), Some(Slot::GrownQcd(System::TwoLoop, Mass::Bottom)));
        assert_eq!(classify("grown/grown_planar.pphj"), Some(Slot::GrownElectroweak(Family::Planar)));
        assert_eq!(classify("qcd/QCD_MANIFEST.json"), Some(Slot::Metadata));
        for refused in [
            "planar-full.PPHJ",
            "Planar-full.pphj",
            "sub/planar-full.pphj",
            "qcd/qcd-3l-top.pphj",
            "qcd/qcd-2l-top-a.pphj",
            "grown/evil.txt",
            "grown/qcd/notes.txt",
            ".bashrc",
            ".pp_hj-grids/commit.json",
            "notes.txt",
            "readme.txt",
            "planar-Full.pphj",
        ] {
            assert_eq!(classify(refused), None, "{refused}");
        }
    }

    #[test]
    fn admission_refuses_case_collisions_and_oversized_entries() {
        let mut admission = Admission::default();
        admission.admit("qcd", EntryKind::Directory, 0).unwrap();
        admission.admit("README.txt", EntryKind::File, 10).unwrap();
        assert!(admission.admit("README.txt", EntryKind::File, 10).is_err());
        assert!(admission.admit("QCD", EntryKind::Directory, 0).is_err());
        assert!(admission.admit("SHA256SUMS", EntryKind::File, MAX_METADATA_BYTES + 1).is_err());
        assert!(admission.admit(".pp_hj-grids", EntryKind::Directory, 0).is_err());
        assert!(admission.admit("other", EntryKind::Directory, 0).is_err());
    }
}
