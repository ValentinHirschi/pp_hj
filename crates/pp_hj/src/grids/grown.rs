//! The grown layer of a grid, `<grid>/grown/`: the records that runs added and that
//! overlays brought.
//!
//! * electroweak: `grown_planar.pphj`, `grown_nonplanar.pphj` (schema version 1), appended
//!   to under each file's own lock ([`crate::cache::PointBank::append`]);
//! * QCD: `qcd/<system>-<mass>.pphj` (schema version 2, e.g. `qcd/qcd-2l-top.pphj`). Version
//!   2 files are written once, so new records are merged in by rewriting the file: under the
//!   layer's lock (`<grid>/grown/.lock`, exclusive) the file is read, the new records are
//!   added (at a point that the file holds already the more accurate record is kept), and
//!   the result is written to a temporary file, synced and renamed over the old one
//!   ([`merge_qcd`]). Readers that opened the old file keep reading it; a writer that dies
//!   leaves the old file intact. The records are ordered by point, so the same records give
//!   the same bytes.
//!
//! [`lock`] takes the layer's lock: exclusively for the QCD writers, shared for
//! [`super::pack`], which so takes a consistent snapshot while runs go on.

use std::collections::BTreeMap;
use std::fs::{File, OpenOptions};
use std::path::{Path, PathBuf};

use symbolica::domains::rational::Rational;

use crate::cache::v2::{BankFile, Head, Layout, Record, Writer, encode, provenance_key};
use crate::masters::System;
use crate::masters::banks::Mass;
use crate::{Error, Result};

/// The lock file of a grown layer.
pub const LOCK: &str = ".lock";

/// The subdirectory of the QCD records in a grown layer.
pub const QCD: &str = "qcd";

/// The file stem of the electroweak records in a grown layer (`grown_planar.pphj`, ...).
pub const EW_STEM: &str = "grown";

/// The lock of the grown layer `layer` (created if needed), held until the file is dropped.
///
/// # Errors
/// An I/O error; [`Error::Unsupported`] on a file system without file locks (growth and
/// packing need them, as appends do).
pub fn lock(layer: &Path, exclusive: bool) -> Result<File> {
    std::fs::create_dir_all(layer)?;
    let path = layer.join(LOCK);
    let file = OpenOptions::new().read(true).write(true).create(true).truncate(false).open(&path)?;
    let locked = if exclusive { file.lock() } else { file.lock_shared() };
    match locked {
        Ok(()) => Ok(file),
        Err(error) if crate::cache::lock_unsupported(&error) => Err(Error::Unsupported(format!(
            "{}: the file system does not support file locks ({error}); growing and packing a grid \
             need them to coordinate processes: give the runs a grown layer on a file system with locks",
            path.display()
        ))),
        Err(error) => Err(error.into()),
    }
}

/// The path of the QCD bank of `system` and `mass` in the grown layer `layer`.
pub fn qcd_path(layer: &Path, system: System, mass: Mass) -> PathBuf {
    layer.join(QCD).join(format!("{}-{}.{}", system.name(), mass.name(), crate::cache::FILE_EXTENSION))
}

/// A stored record: its payload, index head and provenance text.
#[derive(Clone)]
pub(crate) struct Stored {
    pub payload: Vec<u8>,
    pub head: Head,
    pub provenance: String,
}

impl Stored {
    /// Whether `self` is more accurate than `other`: more verified digits, then a smaller
    /// largest error.
    fn better_than(&self, other: &Stored) -> bool {
        (self.head.verified_digits, -self.head.max_error) > (other.head.verified_digits, -other.head.max_error)
    }
}

/// The identity of a record in a file: its point and root sheets.
fn identity(head: &Head) -> (Vec<Rational>, Vec<u8>) {
    (head.point.clone(), head.sheets.clone())
}

/// The records this process has decoded and checked ([`read_all`]), by the content
/// identity of their frames: a record read again is not decoded again.
fn checked() -> &'static std::sync::Mutex<std::collections::HashSet<[u8; 16]>> {
    static CHECKED: std::sync::OnceLock<std::sync::Mutex<std::collections::HashSet<[u8; 16]>>> =
        std::sync::OnceLock::new();
    CHECKED.get_or_init(Default::default)
}

/// Every record of a version-2 file, in file order, each checked: its frame, its head
/// against the index, its shape and its accuracy claim (the stored errors must support the
/// verified digits claimed) and a finite largest error.
pub(crate) fn read_all(file: &BankFile) -> Result<Vec<Stored>> {
    let texts: BTreeMap<u64, String> = file.provenance_texts().map(|t| (provenance_key(t), t.to_owned())).collect();
    (0..file.len())
        .map(|i| {
            let entry = &file.index[i];
            let head = entry.head.clone();
            let provenance = texts
                .get(&head.provenance)
                .cloned()
                .ok_or_else(|| Error::Cache("a record without its provenance text".into()))?;
            let payload = file.payload(i)?;
            let known = checked().lock().unwrap_or_else(|e| e.into_inner()).contains(&entry.check);
            if !known {
                if !(head.max_error.is_finite() && head.max_error >= 0.0) {
                    return Err(Error::Cache(format!("record {i} has no finite error")));
                }
                let record = file.record(i)?;
                crate::cache::v2::validate_shape(&file.layout, &record)?;
                crate::cache::v2::validate_accuracy(&record)
                    .map_err(|e| Error::Cache(format!("record {i} fails its accuracy claim: {e}")))?;
                checked().lock().unwrap_or_else(|e| e.into_inner()).insert(entry.check);
            }
            Ok(Stored { payload, head, provenance })
        })
        .collect()
}

/// Encode records of `layout`.
pub(crate) fn encode_all(layout: &Layout, records: &[Record]) -> Result<Vec<Stored>> {
    records
        .iter()
        .map(|record| {
            let (payload, head) = encode(layout, record)?;
            Ok(Stored { payload, head, provenance: record.provenance.clone() })
        })
        .collect()
}

/// Write `records` to `path` (temporary file, synced, renamed): `base` first in its order
/// (a record replaced by a more accurate one of `extra` at the same point gives way), then
/// the records of `extra` at other points, ordered by point. At equal points within
/// `extra`, the more accurate record is kept. Returns the records written and those of
/// `extra` that are in the file (new points, or more accurate than the base's).
pub(crate) fn write_merged(path: &Path, layout: &Layout, base: Vec<Stored>, extra: Vec<Stored>) -> Result<(usize, usize)> {
    let mut best: BTreeMap<(Vec<Rational>, Vec<u8>), Stored> = BTreeMap::new();
    for record in extra {
        let key = identity(&record.head);
        match best.get(&key) {
            Some(kept) if !record.better_than(kept) => {}
            _ => {
                best.insert(key, record);
            }
        }
    }
    let mut writer = Writer::create(path, layout)?;
    let mut replaced = 0;
    for record in base {
        let key = identity(&record.head);
        let chosen = match best.remove(&key) {
            Some(other) if other.better_than(&record) => {
                replaced += 1;
                other
            }
            _ => record,
        };
        writer.add_encoded(&chosen.payload, chosen.head, &chosen.provenance)?;
    }
    let added = best.len() + replaced;
    for (_, record) in best {
        writer.add_encoded(&record.payload, record.head, &record.provenance)?;
    }
    let written = writer.len();
    writer.finish()?;
    Ok((written, added))
}

/// Write to `path` the records of `base` in its order (one replaced by a more accurate
/// record of `extra` at the same point), then the other records of `extra` ordered by
/// point, reading `base` one record at a time. Returns `(written, records of the base)`.
#[cfg_attr(not(feature = "grid-archives"), allow(dead_code))] // used by the archive code only
pub(crate) fn write_merged_streaming(path: &Path, base: &BankFile, extra: Vec<Stored>) -> Result<(usize, usize)> {
    let mut best: BTreeMap<(Vec<Rational>, Vec<u8>), Stored> = BTreeMap::new();
    for record in extra {
        let key = identity(&record.head);
        match best.get(&key) {
            Some(kept) if !record.better_than(kept) => {}
            _ => {
                best.insert(key, record);
            }
        }
    }
    let texts: BTreeMap<u64, String> = base.provenance_texts().map(|t| (provenance_key(t), t.to_owned())).collect();
    let mut writer = Writer::create(path, &base.layout)?;
    for i in 0..base.len() {
        if i % 256 == 0 {
            crate::progress::check()?;
        }
        let head = base.index[i].head.clone();
        let key = identity(&head);
        match best.remove(&key) {
            Some(other)
                if other.better_than(&Stored { payload: Vec::new(), head: head.clone(), provenance: String::new() }) =>
            {
                writer.add_encoded(&other.payload, other.head, &other.provenance)?;
            }
            _ => {
                let text = texts
                    .get(&head.provenance)
                    .ok_or_else(|| Error::Cache("a record without its provenance text".into()))?;
                writer.add_encoded(&base.payload(i)?, head, text)?;
            }
        }
    }
    for (_, record) in best {
        writer.add_encoded(&record.payload, record.head, &record.provenance)?;
    }
    let written = writer.len();
    writer.finish()?;
    Ok((written, base.len()))
}

/// What [`merge_qcd`] did to one file.
#[derive(Clone, Debug, serde::Serialize)]
pub struct QcdMerge {
    /// The file.
    pub path: PathBuf,
    /// Records offered.
    pub offered: usize,
    /// Records new to the file (at points it did not hold, or more accurate).
    pub added: usize,
    /// Records in the file afterwards.
    pub records: usize,
}

/// Merge QCD `records` (all of one system and grid mass) into the grown layer `layer`
/// under its exclusive lock (module documentation).
///
/// # Errors
/// Records of another shape, an unreadable existing file, an I/O error or a file system
/// without locks.
pub fn merge_qcd(layer: &Path, system: System, mass: Mass, records: &[Record]) -> Result<QcdMerge> {
    let layout = Layout::qcd(system)?;
    for record in records {
        crate::cache::v2::validate_shape(&layout, record)?;
        crate::cache::v2::validate_accuracy(record)?;
    }
    let stored = encode_all(&layout, records)?;
    merge_qcd_stored(layer, system, mass, stored)
}

/// [`merge_qcd`] with encoded records.
pub(crate) fn merge_qcd_stored(layer: &Path, system: System, mass: Mass, records: Vec<Stored>) -> Result<QcdMerge> {
    let layout = Layout::qcd(system)?;
    let offered = records.len();
    let pp4 = mass.pp4();
    if let Some(bad) = records.iter().find(|r| r.head.point.first() != Some(&pp4)) {
        return Err(Error::InvalidInput(format!(
            "a grown {} record of the {} grid mass at pp4 = {}",
            system.name(),
            mass.name(),
            bad.head.point.first().map(ToString::to_string).unwrap_or_default()
        )));
    }
    let _lock = lock(layer, true)?;
    let path = qcd_path(layer, system, mass);
    std::fs::create_dir_all(path.parent().expect("a parent"))?;
    let existing = match BankFile::open(&path) {
        Ok(file) => {
            if file.layout != layout {
                return Err(Error::Cache(format!("{}: not a bank of this build's {} system", path.display(), system)));
            }
            read_all(&file)?
        }
        Err(Error::Io(error)) if error.kind() == std::io::ErrorKind::NotFound => Vec::new(),
        Err(error) => return Err(error),
    };
    // the existing records stay in their order unless an offered one is more accurate; the
    // offered records at other points follow, ordered by point
    let (records_after, added) = write_merged(&path, &layout, existing, records)?;
    Ok(QcdMerge { path, offered, added, records: records_after })
}

/// The QCD banks of a grown layer: `(system, mass, path)` of every `qcd/<system>-<mass>.pphj`
/// that exists.
pub fn qcd_files(layer: &Path) -> Vec<(System, Mass, PathBuf)> {
    let mut out = Vec::new();
    for system in System::ALL {
        for mass in Mass::ALL {
            let path = qcd_path(layer, system, mass);
            if path.is_file() {
                out.push((system, mass, path));
            }
        }
    }
    out
}

/// The electroweak files of a grown layer that exist (`grown_<family>.pphj`).
pub fn ew_files(layer: &Path) -> Vec<(crate::ew::Family, PathBuf)> {
    crate::cache::FAMILIES
        .iter()
        .map(|&family| (family, layer.join(format!("{EW_STEM}_{}.pphj", crate::cache::family_name(family)))))
        .filter(|(_, path)| path.is_file())
        .collect()
}
