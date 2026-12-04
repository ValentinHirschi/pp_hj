//! The in-memory point bank and its persistence.

use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{File, OpenOptions};
use std::path::{Path, PathBuf};
use std::sync::atomic::AtomicU64;
use std::sync::{Arc, PoisonError, RwLock, RwLockReadGuard, RwLockWriteGuard};
use std::time::Duration;

use symbolica::domains::rational::Rational;

use super::codec::{self, RecordHead};
use super::format::{
    self, BankWriter, ByteSource, Bytes, FRAME_OVERHEAD, FRAME_RECORD, FileIndex, HEADER_LEN,
    ScanEnd, ScannedFrame,
};
use super::kdtree::{Best, Candidate, KdTree, distance2};
use super::{Chamber, FAMILIES, family_index, family_name};
use crate::ew::{BoundaryRecord, BoundarySource, Family};
use crate::{Error, Result};

/// Where the bytes of a loaded bank live.
enum Backing {
    /// An open file, read on demand.
    File(File),
    /// A buffer shared with the caller.
    Shared(Arc<[u8]>),
    /// A buffer that lives for the whole program, such as the embedded shipped bank.
    Static(&'static [u8]),
}

/// A bank whose record payloads are read on demand.
struct Source {
    backing: Backing,
    /// The path of the file, or the label given to a bank in memory.
    label: PathBuf,
}

impl ByteSource for Source {
    fn read_at(&self, buffer: &mut [u8], offset: u64) -> Result<()> {
        match &self.backing {
            Backing::File(file) => file.read_at(buffer, offset),
            Backing::Shared(bytes) => Bytes(bytes).read_at(buffer, offset),
            Backing::Static(bytes) => Bytes(bytes).read_at(buffer, offset),
        }
    }

    fn size(&self) -> Result<u64> {
        match &self.backing {
            Backing::File(file) => file.size(),
            Backing::Shared(bytes) => Ok(bytes.len() as u64),
            Backing::Static(bytes) => Ok(bytes.len() as u64),
        }
    }
}

/// Where the encoded bytes of a record live.
#[derive(Clone)]
enum Blob {
    Memory(Arc<[u8]>),
    Stored {
        source: Arc<Source>,
        offset: u64,
        length: u32,
    },
}

impl Blob {
    /// The verified payload.
    fn fetch(&self, check: &[u8; 16]) -> Result<Arc<[u8]>> {
        match self {
            Blob::Memory(bytes) => Ok(bytes.clone()),
            Blob::Stored {
                source,
                offset,
                length,
            } => format::read_frame(&**source, FRAME_RECORD, *offset, *length, check)
                .map(Arc::from)
                .map_err(|error| match error {
                    Error::Cache(message) => {
                        Error::Cache(format!("{}: {message}", source.label.display()))
                    }
                    other => other,
                }),
        }
    }

    fn length(&self) -> usize {
        match self {
            Blob::Memory(bytes) => bytes.len(),
            Blob::Stored { length, .. } => *length as usize,
        }
    }

    fn on_disk(&self) -> bool {
        matches!(
            self,
            Blob::Stored { source, .. } if matches!(source.backing, Backing::File(_))
        )
    }
}

struct Entry {
    head: RecordHead,
    coordinates: [f64; 3],
    chamber: Chamber,
    check: [u8; 16],
    blob: Blob,
}

/// The records of one chamber that share one value of `b`: a k-d tree over the first
/// `indexed` ids and a short list of more recent ids that is searched linearly until the
/// tree is rebuilt.
#[derive(Default)]
struct ChamberIndex {
    ids: Vec<u32>,
    tree: KdTree,
    indexed: usize,
}

impl ChamberIndex {
    fn rebuild(&mut self, entries: &[Entry]) {
        self.tree = KdTree::build(
            self.ids
                .iter()
                .map(|&id| (entries[id as usize].coordinates, id))
                .collect(),
        );
        self.indexed = self.ids.len();
    }

    fn pending(&self) -> usize {
        self.ids.len() - self.indexed
    }
}

/// The records of one chamber, grouped by their value of `b`.
#[derive(Default)]
struct ChamberGroups {
    by_b: BTreeMap<Rational, ChamberIndex>,
}

struct Store {
    family: Family,
    entries: Vec<Entry>,
    keys: HashMap<Vec<u8>, u32>,
    chambers: HashMap<Chamber, ChamberGroups>,
    strings: HashMap<u64, Arc<str>>,
}

/// What happened to a record offered to a bank.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InsertOutcome {
    /// No record existed at this point; the record was added.
    Added,
    /// The record replaced a less accurate one at the same point.
    Replaced,
    /// A record at least as accurate exists at this point; the bank is unchanged.
    Kept,
}

/// Whether a record with metadata `new` should replace `old` at the same point: more
/// verified digits win, then the smaller largest error, then the smaller content hash
/// (which makes merging independent of the order of insertion).
fn supersedes(new: (&RecordHead, &[u8; 16]), old: (&RecordHead, &[u8; 16])) -> bool {
    if new.0.verified_digits != old.0.verified_digits {
        return new.0.verified_digits > old.0.verified_digits;
    }
    match new.0.max_error.total_cmp(&old.0.max_error) {
        Ordering::Less => true,
        Ordering::Greater => false,
        Ordering::Equal => new.1 < old.1,
    }
}

fn coordinates_of(point: &[Rational; 3]) -> [f64; 3] {
    [point[0].to_f64(), point[1].to_f64(), point[2].to_f64()]
}

fn squared_distance(a: &[Rational; 3], b: &[Rational; 3]) -> Rational {
    let mut total = Rational::zero();
    for (x, y) in a.iter().zip(b) {
        let difference = x - y;
        total += &(&difference * &difference);
    }
    total
}

impl Store {
    fn new(family: Family) -> Self {
        Store {
            family,
            entries: Vec::new(),
            keys: HashMap::new(),
            chambers: HashMap::new(),
            strings: HashMap::new(),
        }
    }

    fn register_string(&mut self, text: &str) -> Result<u64> {
        let hash = codec::provenance_hash(text);
        match self.strings.get(&hash) {
            Some(existing) if &**existing != text => Err(Error::Cache(format!(
                "two provenance texts share the hash {hash:016x}"
            ))),
            Some(_) => Ok(hash),
            None => {
                self.strings.insert(hash, Arc::from(text));
                Ok(hash)
            }
        }
    }

    /// Add an encoded record whose provenance text is registered. New chamber members are
    /// left pending; call [`Store::reindex`] afterwards.
    fn add(&mut self, head: RecordHead, check: [u8; 16], blob: Blob) -> Result<InsertOutcome> {
        if !self.strings.contains_key(&head.provenance) {
            return Err(Error::Cache(
                "a record refers to an undefined provenance text".into(),
            ));
        }
        let mut key = Vec::with_capacity(96);
        codec::put_identity(&mut key, self.family, &head.point, head.sheets);
        if let Some(&id) = self.keys.get(&key) {
            let existing = &mut self.entries[id as usize];
            if existing.check == check
                || !supersedes((&head, &check), (&existing.head, &existing.check))
            {
                return Ok(InsertOutcome::Kept);
            }
            existing.head = head;
            existing.check = check;
            existing.blob = blob;
            return Ok(InsertOutcome::Replaced);
        }
        let coordinates = coordinates_of(&head.point);
        if coordinates.iter().any(|x| !x.is_finite()) {
            return Err(Error::InvalidInput(
                "a coordinate of the point is too large for the spatial index".into(),
            ));
        }
        let id = u32::try_from(self.entries.len())
            .map_err(|_| Error::Cache("a point bank holds at most 2^32 records".into()))?;
        let chamber = Chamber::of(self.family, &head.point);
        let b = head.point[2].clone();
        self.entries.push(Entry {
            head,
            coordinates,
            chamber,
            check,
            blob,
        });
        self.keys.insert(key, id);
        self.chambers
            .entry(chamber)
            .or_default()
            .by_b
            .entry(b)
            .or_default()
            .ids
            .push(id);
        Ok(InsertOutcome::Added)
    }

    /// Rebuild the trees with pending members: all of them when `force` is set,
    /// otherwise those whose pending list has outgrown a quarter of the tree.
    fn reindex(&mut self, force: bool) {
        let entries = &self.entries;
        for groups in self.chambers.values_mut() {
            for index in groups.by_b.values_mut() {
                let pending = index.pending();
                if pending > 0 && (force || pending > (index.indexed / 4).max(32)) {
                    index.rebuild(entries);
                }
            }
        }
    }

    fn text(&self, hash: u64) -> Option<Arc<str>> {
        self.strings.get(&hash).cloned()
    }

    fn info(&self, entry: &Entry) -> RecordInfo {
        RecordInfo {
            family: self.family,
            point: entry.head.point.clone(),
            root_sheets: codec::sheets_vector(self.family, entry.head.sheets),
            verified_digits: entry.head.verified_digits,
            max_error: entry.head.max_error,
            bits: entry.head.bits,
            provenance: self
                .text(entry.head.provenance)
                .expect("every stored record has a registered provenance text"),
            chamber: entry.chamber,
            stored_bytes: entry.blob.length(),
            digest: entry.check,
        }
    }

    /// Ids of the up to `query.limit` accepted records of the target's chamber in the
    /// order of `query.ranking`, with exact squared distances in `(s, t, b)`.
    fn search(&self, target: &[Rational; 3], query: &SourceQuery) -> Vec<(Rational, u32)> {
        if query.limit == 0 {
            return Vec::new();
        }
        let Some(groups) = self.chambers.get(&Chamber::of(self.family, target)) else {
            return Vec::new();
        };
        let sheets = query.root_sheets.as_deref().map(codec::sheets_mask);
        let accept = |id: u32| {
            let head = &self.entries[id as usize].head;
            head.verified_digits >= query.min_verified_digits
                && sheets.is_none_or(|mask| mask == head.sheets)
        };
        // The groups of the chamber by increasing |b - b_target|, within the limit.
        let mut ordered: Vec<(Rational, &ChamberIndex)> = groups
            .by_b
            .iter()
            .filter_map(|(b, index)| {
                let gap = (b - &target[2]).abs();
                match &query.max_delta_b {
                    Some(limit) if gap > *limit => None,
                    _ => Some((gap, index)),
                }
            })
            .collect();
        ordered.sort_by(|a, b| a.0.cmp(&b.0));
        let approximate = coordinates_of(target);
        let mut out = Vec::new();
        match query.ranking {
            Ranking::Euclidean => self.search_groups(
                &ordered,
                target,
                &approximate,
                &accept,
                query.limit,
                &mut out,
            ),
            Ranking::MassRatioFirst => {
                let mut start = 0;
                while start < ordered.len() && out.len() < query.limit {
                    let mut stop = start + 1;
                    while stop < ordered.len() && ordered[stop].0 == ordered[start].0 {
                        stop += 1;
                    }
                    let need = query.limit - out.len();
                    self.search_groups(
                        &ordered[start..stop],
                        target,
                        &approximate,
                        &accept,
                        need,
                        &mut out,
                    );
                    start = stop;
                }
            }
        }
        out
    }

    /// Append to `out` the up to `limit` accepted records of the given groups (sorted by
    /// increasing distance in `b`) nearest to `target` in the Euclidean distance of
    /// `(s, t, b)`, ranked exactly.
    fn search_groups(
        &self,
        groups: &[(Rational, &ChamberIndex)],
        target: &[Rational; 3],
        approximate: &[f64; 3],
        accept: &dyn Fn(u32) -> bool,
        limit: usize,
        out: &mut Vec<(Rational, u32)>,
    ) {
        // A limit beyond the number of records asks for all of them; clamping it keeps a
        // huge limit from being preallocated.
        let available: usize = groups.iter().map(|(_, index)| index.ids.len()).sum();
        let limit = limit.min(available);
        if limit == 0 {
            return;
        }
        let candidates: Vec<u32> = if approximate.iter().all(|x| x.is_finite()) {
            let mut best = Best::new(limit);
            for (gap, index) in groups {
                // Every record of this group, and of all later ones, is at least `gap`
                // away; once that exceeds the current k-th distance nothing can improve.
                let gap = gap.to_f64();
                if best.is_full() && gap * gap > best.bound() * (1.0 + 1.0e-9) {
                    break;
                }
                index.tree.nearest(approximate, accept, &mut best);
                for &id in &index.ids[index.indexed..] {
                    let d2 = distance2(approximate, &self.entries[id as usize].coordinates);
                    if d2 <= best.bound() && accept(id) {
                        best.offer(d2, id);
                    }
                }
            }
            if best.is_full() {
                // Double-precision distances carry a relative error of a few 1e-16 of
                // (|target| + distance). Widen the search so that every record that can
                // be among the exact `limit` nearest is ranked exactly.
                let worst = best.bound().sqrt();
                let norm = distance2(approximate, &[0.0; 3]).sqrt();
                let radius = (worst + 2.0e-14 * (norm + worst)) * (1.0 + 1.0e-13);
                let radius2 = radius * radius;
                let mut ids: Vec<u32> = Vec::new();
                for (gap, index) in groups {
                    if gap.to_f64() > radius * (1.0 + 1.0e-12) {
                        break;
                    }
                    let mut inside: Vec<Candidate> = Vec::new();
                    index.tree.within(approximate, radius2, accept, &mut inside);
                    ids.extend(inside.into_iter().map(|c| c.id));
                    for &id in &index.ids[index.indexed..] {
                        if distance2(approximate, &self.entries[id as usize].coordinates) <= radius2
                            && accept(id)
                        {
                            ids.push(id);
                        }
                    }
                }
                ids
            } else {
                best.into_vec().into_iter().map(|c| c.id).collect()
            }
        } else {
            groups
                .iter()
                .flat_map(|(_, index)| index.ids.iter().copied())
                .filter(|&id| accept(id))
                .collect()
        };
        let mut ranked: Vec<(Rational, u32)> = candidates
            .into_iter()
            .map(|id| {
                (
                    squared_distance(target, &self.entries[id as usize].head.point),
                    id,
                )
            })
            .collect();
        ranked.sort_by(|a, b| self.rank(a, b));
        ranked.truncate(limit);
        out.extend(ranked);
    }

    /// Order of two candidates: exact distance, then more verified digits, then the
    /// point itself and the sheets, so that the order never depends on insertion.
    fn rank(&self, a: &(Rational, u32), b: &(Rational, u32)) -> Ordering {
        let (x, y) = (
            &self.entries[a.1 as usize].head,
            &self.entries[b.1 as usize].head,
        );
        a.0.cmp(&b.0)
            .then(y.verified_digits.cmp(&x.verified_digits))
            .then_with(|| x.point.cmp(&y.point))
            .then(x.sheets.cmp(&y.sheets))
    }

    /// Entry ids in the canonical order of a saved file: by point, then sheets.
    fn canonical_order(&self) -> Vec<u32> {
        let mut ids: Vec<u32> = (0..self.entries.len() as u32).collect();
        ids.sort_by(|&a, &b| {
            let (x, y) = (
                &self.entries[a as usize].head,
                &self.entries[b as usize].head,
            );
            x.point.cmp(&y.point).then(x.sheets.cmp(&y.sheets))
        });
        ids
    }
}

/// Selection criteria of a nearest-neighbour query ranked by the Euclidean distance in
/// `(s, t, b)`. [`SourceQuery`] offers the ranking by mass ratio as well.
#[derive(Clone, Debug)]
pub struct Query {
    /// Largest number of records returned.
    pub limit: usize,
    /// Only records with at least this many verified digits are considered.
    pub min_verified_digits: u32,
    /// When set, only records on exactly these root sheets are considered.
    pub root_sheets: Option<Vec<bool>>,
    /// When set, only records with exactly the `b` of the target are considered, i.e.
    /// starting points from which `b` need not be transported.
    pub same_b: bool,
}

impl Default for Query {
    fn default() -> Self {
        Query {
            limit: 1,
            min_verified_digits: 0,
            root_sheets: None,
            same_b: false,
        }
    }
}

impl Query {
    /// A query for the `limit` nearest records without further conditions.
    pub fn nearest(limit: usize) -> Self {
        Query {
            limit,
            ..Query::default()
        }
    }
}

/// How a [`SourceQuery`] orders the records of the target's chamber.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Ranking {
    /// By the Euclidean distance in `(s, t, b)`: a record of the other boson can come
    /// first when it is closer in `(s, t)` than every record with the target's `b`.
    #[default]
    Euclidean,
    /// By `|b - b_target|` first and by the Euclidean distance in `(s, t)` among records
    /// with the same `|b - b_target|`: every record with the target's exact `b` comes
    /// before any record with another `b`, and among other values the nearest `b` comes
    /// first. This is the order in which transport sources should be tried, since a
    /// transport that also moves `b` is much longer than one at fixed `b`.
    MassRatioFirst,
}

/// Selection criteria and order of a search for transport sources.
///
/// Within the target's chamber, the records that satisfy every condition are ordered by
/// [`SourceQuery::ranking`]; ties go to more verified digits, then to the smaller point
/// and root sheets, so the order never depends on how the bank was filled. The result
/// is that of an exhaustive search in exact rational arithmetic.
#[derive(Clone, Debug, Default)]
pub struct SourceQuery {
    /// Largest number of records returned.
    pub limit: usize,
    /// The order of the records.
    pub ranking: Ranking,
    /// Only records with at least this many verified digits are considered.
    pub min_verified_digits: u32,
    /// When set, only records with `|b - b_target| <= max_delta_b` are considered;
    /// `Some(0)` restricts the search to the target's own `b`.
    pub max_delta_b: Option<Rational>,
    /// When set, only records on exactly these root sheets are considered.
    pub root_sheets: Option<Vec<bool>>,
}

impl SourceQuery {
    /// Up to `limit` records ranked by mass ratio first ([`Ranking::MassRatioFirst`]),
    /// without further conditions. This is the query behind
    /// [`BoundarySource::nearest`] for a [`PointBank`].
    pub fn mass_ratio_first(limit: usize) -> Self {
        SourceQuery {
            limit,
            ranking: Ranking::MassRatioFirst,
            ..SourceQuery::default()
        }
    }

    /// Up to `limit` records ranked by the Euclidean distance in `(s, t, b)`.
    pub fn euclidean(limit: usize) -> Self {
        SourceQuery {
            limit,
            ranking: Ranking::Euclidean,
            ..SourceQuery::default()
        }
    }
}

impl From<&Query> for SourceQuery {
    fn from(query: &Query) -> Self {
        SourceQuery {
            limit: query.limit,
            ranking: Ranking::Euclidean,
            min_verified_digits: query.min_verified_digits,
            max_delta_b: query.same_b.then(Rational::zero),
            root_sheets: query.root_sheets.clone(),
        }
    }
}

/// Metadata of a stored record, available without decoding its coefficients.
#[derive(Clone, Debug)]
pub struct RecordInfo {
    /// Family of the record.
    pub family: Family,
    /// `(s, t, b)` in units of `mV^2`, in lowest terms.
    pub point: [Rational; 3],
    /// Sheet of each registered square root (`true`: opposite to the principal sheet).
    pub root_sheets: Vec<bool>,
    /// Verified decimal digits claimed by the record.
    pub verified_digits: u32,
    /// Upper bound of the largest error estimate of the record.
    pub max_error: f64,
    /// Binary precision of the stored coefficients.
    pub bits: u32,
    /// Origin of the values.
    pub provenance: Arc<str>,
    /// Kinematic chamber of the point.
    pub chamber: Chamber,
    /// Size of the encoded record in bytes.
    pub stored_bytes: usize,
    /// Content hash of the encoded record (first 16 bytes of a BLAKE3 hash).
    pub digest: [u8; 16],
}

/// A file of a bank directory that [`PointBank::load_dir`] did not load.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SkippedFile {
    /// The file.
    pub path: PathBuf,
    /// Why it was skipped.
    pub reason: String,
}

/// Result of [`PointBank::load`] and its variants, and of [`PointBank::recover`].
#[derive(Clone, Debug)]
pub struct LoadReport {
    /// The file that was read, or the label of a bank loaded from memory.
    pub path: PathBuf,
    /// Family declared by the file.
    pub family: Family,
    /// Record frames in the file.
    pub records_in_file: usize,
    /// Records that were new to the bank.
    pub added: usize,
    /// Records that replaced a less accurate record of the bank.
    pub replaced: usize,
    /// Records ignored because the bank (or a later frame of the file) has an equally or
    /// more accurate record at the same point.
    pub kept: usize,
    /// Length of the file in bytes.
    pub file_bytes: u64,
    /// For a file that was not sealed (an interrupted append) and was read by scanning
    /// its frames, for an empty file (see [`LoadReport::empty`]), or for a recovered
    /// file: what was found, and where and why the scan stopped before the end of the
    /// file if it did. `None` for a sealed file.
    pub damage: Option<String>,
    /// Whether the file was empty (0 bytes), as an interrupted first append of an older
    /// version of this crate could leave it, or as `touch` creates it. Such a file is
    /// read as a bank without records, like [`PointBank::append`] treats it; it declares
    /// no family, so [`LoadReport::family`] is then the family asked for
    /// ([`PointBank::load_family`]) or [`Family::Planar`].
    pub empty: bool,
    /// `Some(reason)` when the file system refused the shared lock as unsupported (no
    /// `flock` on the mount, as on some NFS and Lustre configurations) and the file was
    /// read without a lock; see [`PointBank::load`].
    pub unlocked: Option<String>,
}

/// Result of [`PointBank::save`].
#[derive(Clone, Debug)]
pub struct SaveReport {
    /// Records written.
    pub records: usize,
    /// Length of the file in bytes.
    pub file_bytes: u64,
}

/// Result of [`PointBank::append`].
#[derive(Clone, Debug)]
pub struct AppendReport {
    /// Record frames appended.
    pub appended: usize,
    /// Record frames in the file afterwards (including superseded ones).
    pub records_in_file: usize,
    /// Length of the file in bytes afterwards.
    pub file_bytes: u64,
    /// When the file was found unsealed (an earlier append was interrupted) and was
    /// repaired before appending: what the scan of its frames found.
    pub repaired: Option<String>,
}

/// Result of [`PointBank::compact_file`].
#[derive(Clone, Debug)]
pub struct CompactReport {
    /// Family of the file.
    pub family: Family,
    /// Record frames before, including superseded ones.
    pub frames_before: usize,
    /// Records written, one per point.
    pub records: usize,
    /// Length of the file before and after, in bytes.
    pub bytes: (u64, u64),
    /// For a file that was not sealed: what the scan of its frames found.
    pub damage: Option<String>,
}

/// Result of [`PointBank::extend`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct MergeReport {
    /// Records that were new to the receiving bank.
    pub added: usize,
    /// Records that replaced a less accurate record.
    pub replaced: usize,
    /// Records ignored because an equally or more accurate one was present.
    pub kept: usize,
}

impl MergeReport {
    fn count(&mut self, outcome: InsertOutcome) {
        match outcome {
            InsertOutcome::Added => self.added += 1,
            InsertOutcome::Replaced => self.replaced += 1,
            InsertOutcome::Kept => self.kept += 1,
        }
    }
}

/// Result of [`PointBank::verify_file`].
#[derive(Clone, Debug)]
pub struct VerifyReport {
    /// Family declared by the file.
    pub family: Family,
    /// Record frames in the file.
    pub record_frames: usize,
    /// Distinct points among them (the records a load keeps).
    pub live_records: usize,
    /// Provenance texts defined in the file.
    pub provenance_texts: usize,
    /// Length of the file in bytes.
    pub file_bytes: u64,
    /// Whether every record was fully decoded and its accuracy claim checked.
    pub deep: bool,
    /// `Some(reason)` when the file system does not support file locks and the file was
    /// read without its shared lock (see [`LoadReport::unlocked`]).
    pub unlocked: Option<String>,
}

/// Result of [`PointBank::clean_temporaries`].
#[derive(Clone, Debug, Default)]
pub struct CleanReport {
    /// Temporary files that were removed, with their sizes in bytes.
    pub removed: Vec<(PathBuf, u64)>,
    /// Temporary files that were kept, with the reason (their writer may still run).
    pub kept: Vec<(PathBuf, String)>,
}

/// Summary of the records of one family in a bank.
#[derive(Clone, Debug)]
pub struct BankStats {
    /// The family.
    pub family: Family,
    /// Number of records.
    pub records: usize,
    /// Total size of the encoded records in bytes.
    pub stored_bytes: u64,
    /// Records whose payload is still on disk (lazily loaded).
    pub on_disk: usize,
    /// Number of records per value of `b = mH^2 / mV^2` and chamber.
    pub by_b_and_chamber: BTreeMap<(Rational, Chamber), usize>,
    /// Number of records per count of verified digits.
    pub by_verified_digits: BTreeMap<u32, usize>,
    /// Number of records per stored binary precision.
    pub by_bits: BTreeMap<u32, usize>,
    /// Number of records per provenance text.
    pub by_provenance: BTreeMap<String, usize>,
}

impl BankStats {
    /// Number of records per chamber, summed over `b`.
    pub fn by_chamber(&self) -> BTreeMap<Chamber, usize> {
        let mut out = BTreeMap::new();
        for ((_, chamber), count) in &self.by_b_and_chamber {
            *out.entry(*chamber).or_insert(0) += count;
        }
        out
    }

    /// Number of records per value of `b`.
    pub fn by_b(&self) -> BTreeMap<Rational, usize> {
        let mut out = BTreeMap::new();
        for ((b, _), count) in &self.by_b_and_chamber {
            *out.entry(b.clone()).or_insert(0) += count;
        }
        out
    }
}

/// The contents of a bank file or buffer as read by a load: its table of contents, the
/// verified payloads for an eager load, and a description of the damage of a file that
/// was not sealed.
struct Contents {
    index: FileIndex,
    payloads: Option<Vec<Arc<[u8]>>>,
    damage: Option<String>,
}

/// Read the table of contents of `source`: from the footer of a sealed file, or by
/// scanning the frames of a file that was not sealed. With `eager`, every record payload
/// is read and checked as well.
fn read_contents(source: &dyn ByteSource, eager: bool) -> Result<Contents> {
    let (_, family) = format::read_header(source)?;
    let (index, damage) = if format::is_sealed(source)? {
        (format::read_index(source)?, None)
    } else {
        let (index, end) = format::recover_index(source)?;
        let damage = describe_scan(&index, &end);
        (index, Some(damage))
    };
    debug_assert_eq!(index.family, family);
    let payloads = if eager {
        let mut payloads = Vec::with_capacity(index.records.len());
        for record in &index.records {
            let payload = format::read_frame(
                source,
                FRAME_RECORD,
                record.offset,
                record.length,
                &record.check,
            )?;
            let head = codec::decode_head(index.family, &payload)?;
            if !codec::heads_equal(&head, &record.head) {
                return Err(Error::Cache(
                    "footer entry disagrees with its record".into(),
                ));
            }
            payloads.push(Arc::from(payload));
        }
        Some(payloads)
    } else {
        None
    };
    Ok(Contents {
        index,
        payloads,
        damage,
    })
}

/// The description of a scanned, unsealed file for [`LoadReport::damage`].
fn describe_scan(index: &FileIndex, end: &ScanEnd) -> String {
    match end {
        ScanEnd::Clean => format!(
            "file was not sealed (interrupted append?); all {} record frames are intact",
            index.records.len()
        ),
        ScanEnd::Damaged { offset, reason } => format!(
            "file was not sealed (interrupted append?); {} complete record frames read, scan stopped at offset {offset}: {reason}",
            index.records.len()
        ),
    }
}

/// Process-wide counter that makes the names of temporary files unique.
static TEMPORARY_COUNTER: AtomicU64 = AtomicU64::new(0);

/// A new, empty temporary file next to `path`, named `<name>.tmp-<pid>-<n>`. Files whose
/// name ends like this are never picked up by [`PointBank::load_dir`].
fn create_temporary(path: &Path) -> Result<(PathBuf, File)> {
    let name = path
        .file_name()
        .map(|n| n.to_os_string())
        .ok_or_else(|| Error::InvalidInput(format!("{} is not a file name", path.display())))?;
    loop {
        let counter = TEMPORARY_COUNTER.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let mut temporary = name.clone();
        temporary.push(format!(".tmp-{}-{counter}", std::process::id()));
        let temporary = path.with_file_name(temporary);
        match OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&temporary)
        {
            Ok(file) => return Ok((temporary, file)),
            // A leftover of an earlier process with the same id: take the next number.
            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(error) => return Err(io_error_at(&temporary, error)),
        }
    }
}

/// Raw `errno` values meaning "not supported by this file system" on the platforms where
/// they are known (`ENOSYS`, `EOPNOTSUPP`/`ENOTSUP`); elsewhere only
/// [`std::io::ErrorKind::Unsupported`] is recognised.
#[cfg(any(target_os = "linux", target_os = "android"))]
const NOT_SUPPORTED_CODES: &[i32] = &[38, 95];
#[cfg(any(target_os = "macos", target_os = "ios"))]
const NOT_SUPPORTED_CODES: &[i32] = &[45, 78, 102];
#[cfg(not(any(
    target_os = "linux",
    target_os = "android",
    target_os = "macos",
    target_os = "ios"
)))]
const NOT_SUPPORTED_CODES: &[i32] = &[];

/// `ENOLCK` (no lock manager, as on NFS mounted without one) and `EINVAL` (the file
/// system does not implement the operation; the arguments of this crate's lock calls are
/// always valid).
#[cfg(any(target_os = "linux", target_os = "android"))]
const NO_LOCK_CODES: &[i32] = &[37, 22];
#[cfg(any(target_os = "macos", target_os = "ios"))]
const NO_LOCK_CODES: &[i32] = &[77, 22];
#[cfg(not(any(
    target_os = "linux",
    target_os = "android",
    target_os = "macos",
    target_os = "ios"
)))]
const NO_LOCK_CODES: &[i32] = &[];

fn not_supported(error: &std::io::Error) -> bool {
    error.kind() == std::io::ErrorKind::Unsupported
        || error
            .raw_os_error()
            .is_some_and(|code| NOT_SUPPORTED_CODES.contains(&code))
}

/// Whether a failed `flock` means that the file system does not support file locks at
/// all (`ENOSYS` on Lustre without the `flock` mount option and on some FUSE file
/// systems, `ENOLCK` on NFS without a lock manager, `EOPNOTSUPP`, `EINVAL`), rather than
/// an I/O failure.
pub(crate) fn lock_unsupported(error: &std::io::Error) -> bool {
    not_supported(error)
        || error
            .raw_os_error()
            .is_some_and(|code| NO_LOCK_CODES.contains(&code))
}

/// Whether a failed lock means that the descriptor's access mode does not allow it
/// (`EBADF`: NFS clients emulate `flock` with `fcntl` locks, whose exclusive form needs a
/// descriptor open for writing).
fn bad_descriptor(error: &std::io::Error) -> bool {
    // EBADF is 9 on every Unix this crate builds on.
    cfg!(unix) && error.raw_os_error() == Some(9)
}

/// Whether a failed hard link means that the file system has no hard links (`EPERM` on
/// FAT, `EOPNOTSUPP`, `ENOSYS`; `EMLINK` in the in-memory file system of a WebAssembly
/// build).
fn link_unsupported(error: &std::io::Error) -> bool {
    not_supported(error)
        || matches!(error.kind(), std::io::ErrorKind::PermissionDenied | std::io::ErrorKind::TooManyLinks)
}

/// The error of an append or compaction on a file system without file locks.
fn locks_required(path: &Path, error: &std::io::Error) -> Error {
    Error::Unsupported(format!(
        "{}: the file system does not support file locks (flock: {error}); appending to and \
         compacting a bank file need them to coordinate processes. Write one file per job \
         there and merge the files afterwards (pp_hj_cache merge), or keep the shared file \
         on a file system with locks (docs/cache-format.md, sections 3 and 8)",
        path.display()
    ))
}

/// Lock `file` (the file `path`, or a temporary file next to it) exclusively, waiting
/// for other holders; on a file system without locks this is the error of
/// [`locks_required`].
fn lock_exclusive(file: &File, path: &Path) -> Result<()> {
    file.lock().map_err(|error| {
        if lock_unsupported(&error) {
            locks_required(path, &error)
        } else {
            Error::Io(error)
        }
    })
}

/// Lock the new temporary `file` exclusively where the file system supports locks, so
/// that [`PointBank::clean_temporaries`] (in this or another process, possibly on
/// another host) sees that its writer is alive.
pub(crate) fn lock_temporary(file: &File) -> Result<()> {
    match file.lock() {
        Ok(()) => Ok(()),
        Err(error) if lock_unsupported(&error) => Ok(()),
        Err(error) => Err(error.into()),
    }
}

/// Pause before an unlocked read that looked torn or unsealed is repeated.
const UNLOCKED_RETRY_PAUSE: Duration = Duration::from_millis(100);

/// Longest time an unlocked read keeps being repeated while the file changes.
const UNLOCKED_PATIENCE: Duration = Duration::from_secs(10);

/// Run `read` on `file` under the file's shared lock. Where the file system does not
/// support locks, run it without one instead: a read that overlaps a concurrent append
/// can then see a half-written state, which the trailer check, the footer digest and the
/// frame checksums detect (a cache error, or a file that looks unsealed). A result for
/// which `repeat` returns `true` is therefore read once more after a short pause, and
/// again after further pauses for as long as the length of the file changed during the
/// previous read and pause (a writer at work), up to [`UNLOCKED_PATIENCE`]. A file whose
/// length stays the same, such as one left unsealed by a killed append, is read twice.
/// The last result is final. Returns the result and, for an unlocked read, the note for
/// the report.
fn read_shared<T>(
    file: &File,
    read: impl Fn() -> Result<T>,
    repeat: impl Fn(&Result<T>) -> bool,
) -> Result<(T, Option<String>)> {
    match file.lock_shared() {
        Ok(()) => {
            let result = read();
            let unlocked = file.unlock();
            let value = result?;
            unlocked?;
            Ok((value, None))
        }
        Err(error) if lock_unsupported(&error) => {
            let note = format!(
                "read without a lock: the file system does not support file locks ({error}); \
                 a concurrent append is detected by the checksums and the read is repeated"
            );
            let length = || file.metadata().map(|metadata| metadata.len()).ok();
            let started = std::time::Instant::now();
            let mut before = length();
            let mut result = read();
            let mut repeats = 0;
            while repeat(&result) && started.elapsed() < UNLOCKED_PATIENCE {
                std::thread::sleep(UNLOCKED_RETRY_PAUSE);
                // After the first repeat, only a file that changed during the last read
                // and pause is being written; anything else is final.
                if repeats > 0 && length() == before {
                    break;
                }
                repeats += 1;
                before = length();
                result = read();
            }
            result.map(|value| (value, Some(note)))
        }
        Err(error) => Err(error.into()),
    }
}

/// Description of an empty file in [`LoadReport::damage`].
const EMPTY_FILE: &str = "empty file (0 bytes, no header), as an interrupted first append of an \
     older version or `touch` leaves it: read as a bank without records; the next append \
     writes it anew";

/// The process id of the temporary file `name` (`<base>.tmp-<pid>-<n>`, or
/// `<base>.unpack-<pid>` of [`manifest::unpack`](super::manifest::unpack)), where `<base>`
/// is `base` if given and otherwise any name ending in `.pphj`.
fn temporary_pid(name: &str, base: Option<&str>) -> Option<u32> {
    let digits = |text: &str| !text.is_empty() && text.bytes().all(|c| c.is_ascii_digit());
    let (stem, pid) = if let Some(at) = name.rfind(".tmp-") {
        let (pid, counter) = name[at + 5..].split_once('-')?;
        if !digits(pid) || !digits(counter) {
            return None;
        }
        (&name[..at], pid)
    } else {
        let at = name.rfind(".unpack-")?;
        let pid = &name[at + 8..];
        if !digits(pid) {
            return None;
        }
        (&name[..at], pid)
    };
    let stem_matches = match base {
        Some(base) => stem == base,
        None => stem
            .strip_suffix(format::FILE_EXTENSION)
            .is_some_and(|rest| rest.len() > 1 && rest.ends_with('.')),
    };
    if stem_matches { pid.parse().ok() } else { None }
}

/// Whether process `pid` runs on this host; `None` where this cannot be told (no
/// `/proc`).
fn process_alive(pid: u32) -> Option<bool> {
    if pid == std::process::id() {
        return Some(true);
    }
    let proc = Path::new("/proc");
    if !proc.join("self").exists() {
        return None;
    }
    Some(proc.join(pid.to_string()).exists())
}

/// Remove the temporary file `path` of process `pid` if that process is gone and no
/// process holds the file locked; otherwise say why it stays.
fn remove_if_stale(path: &Path, pid: u32, report: &mut CleanReport) {
    let keep = |report: &mut CleanReport, reason: String| report.kept.push((path.into(), reason));
    match process_alive(pid) {
        Some(true) => return keep(report, format!("process {pid} is running")),
        None => {
            return keep(
                report,
                format!("cannot tell whether process {pid} is running (no /proc)"),
            );
        }
        Some(false) => {}
    }
    // Opened for writing where allowed: NFS clients emulate `flock` with whole-file
    // `fcntl` locks, and an exclusive one needs a descriptor open for writing (on a
    // read-only descriptor the probe fails with `EBADF`). Removing the file needs only
    // the directory, so a file this user may not write is probed read-only.
    let opened = match OpenOptions::new().read(true).write(true).open(path) {
        Err(error)
            if matches!(
                error.kind(),
                std::io::ErrorKind::PermissionDenied | std::io::ErrorKind::ReadOnlyFilesystem
            ) =>
        {
            File::open(path).map(|file| (file, false))
        }
        opened => opened.map(|file| (file, true)),
    };
    let (file, writable) = match opened {
        Ok(opened) => opened,
        // Renamed into place or removed since the directory was listed.
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return,
        Err(error) => return keep(report, format!("cannot open it: {error}")),
    };
    match file.try_lock() {
        Ok(()) => {}
        Err(std::fs::TryLockError::WouldBlock) => {
            return keep(
                report,
                "a process holds it locked (a writer on another host?)".into(),
            );
        }
        // Without locks the dead process id is the only evidence.
        Err(std::fs::TryLockError::Error(error)) if lock_unsupported(&error) => {}
        Err(std::fs::TryLockError::Error(error)) if !writable && bad_descriptor(&error) => {
            return keep(
                report,
                format!(
                    "its lock cannot be tested without write access to it ({error}; NFS \
                     emulates flock with fcntl locks, which need it)"
                ),
            );
        }
        Err(std::fs::TryLockError::Error(error)) => {
            return keep(report, format!("cannot lock it: {error}"));
        }
    }
    // The name may have been reused for the file that was locked; remove only what was
    // checked.
    match names_file(&file, path) {
        Ok(true) => {}
        Ok(false) => return,
        Err(error) => return keep(report, format!("cannot check it: {error}")),
    }
    let bytes = file.metadata().map_or(0, |metadata| metadata.len());
    match std::fs::remove_file(path) {
        Ok(()) => report.removed.push((path.into(), bytes)),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => {}
        Err(error) => keep(report, format!("cannot remove it: {error}")),
    }
}

/// Give the new file `to` the permission bits and, where allowed, the group of the file
/// `from` that it is about to replace; nothing if there is no such file.
fn copy_permissions(from: &Path, to: &File) -> Result<()> {
    let Ok(old) = std::fs::metadata(from) else {
        return Ok(());
    };
    #[cfg(unix)]
    {
        use std::os::unix::fs::{MetadataExt, PermissionsExt};
        if to.metadata()?.gid() != old.gid() {
            // Allowed only to members of the group; otherwise the file keeps the
            // writer's group. The group comes first: a change of group can clear the
            // set-group-id bit.
            let _ = std::os::unix::fs::fchown(to, None, Some(old.gid()));
        }
        to.set_permissions(std::fs::Permissions::from_mode(old.mode() & 0o7777))?;
    }
    #[cfg(not(unix))]
    to.set_permissions(old.permissions())?;
    Ok(())
}

/// The directory that holds `path` (`.` for a bare file name).
fn directory_of(path: &Path) -> &Path {
    match path.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent,
        _ => Path::new("."),
    }
}

/// Make a rename in the directory of `path` durable.
fn sync_directory(path: &Path) -> Result<()> {
    #[cfg(unix)]
    File::open(directory_of(path))?.sync_all()?;
    #[cfg(not(unix))]
    let _ = path;
    Ok(())
}

/// Longest chain of symbolic links that [`follow_links`] follows (the limit of Linux).
const MAX_SYMBOLIC_LINKS: usize = 40;

/// `path` with symbolic links in its last component followed, link by link, as far as
/// they go: `path` itself when it is not a link, otherwise the file the chain of links
/// ends at, which need not exist (a dangling link). A relative link target is relative to
/// the directory of the link. Links in the directories of the path are left to the
/// kernel, which follows them alike for every operation.
fn follow_links(path: &Path) -> Result<PathBuf> {
    // Let the kernel decide first whether the chain of links may be followed at all.
    // Resolving links by hand with read_link would bypass the kernel's checks, notably
    // fs.protected_symlinks, which refuses to follow a link that another user planted in a
    // sticky world-writable directory such as /tmp. stat follows the chain with those
    // checks: it fails with PermissionDenied for a refused link (existing or dangling
    // target), with NotFound for a dangling link this user may follow, and with
    // FilesystemLoop for a loop (reported below with the same check by hand).
    if matches!(std::fs::symlink_metadata(path), Ok(metadata) if metadata.file_type().is_symlink())
    {
        if let Err(error) = std::fs::metadata(path) {
            if error.kind() == std::io::ErrorKind::PermissionDenied {
                return Err(Error::Io(std::io::Error::new(
                    error.kind(),
                    format!(
                        "{}: the system refuses to follow this symbolic link ({error}); \
                         for example fs.protected_symlinks refuses links owned by another \
                         user in a sticky, world-writable directory",
                        path.display()
                    ),
                )));
            }
        }
    }
    let mut current = path.to_path_buf();
    for _ in 0..=MAX_SYMBOLIC_LINKS {
        match std::fs::symlink_metadata(&current) {
            Ok(metadata) if metadata.file_type().is_symlink() => {
                let link = std::fs::read_link(&current)?;
                // An absolute link target replaces the directory.
                current = match current.parent() {
                    Some(parent) => parent.join(link),
                    None => link,
                };
            }
            _ => return Ok(current),
        }
    }
    Err(Error::InvalidInput(format!(
        "{}: more than {MAX_SYMBOLIC_LINKS} levels of symbolic links (a loop?)",
        path.display()
    )))
}

/// What a file of type `kind` is, for messages.
fn kind_name(kind: std::fs::FileType) -> &'static str {
    #[cfg(unix)]
    {
        use std::os::unix::fs::FileTypeExt;
        if kind.is_fifo() {
            return "a FIFO (named pipe)";
        }
        if kind.is_socket() {
            return "a socket";
        }
        if kind.is_block_device() || kind.is_char_device() {
            return "a device";
        }
    }
    if kind.is_dir() {
        "a directory"
    } else if kind.is_symlink() {
        "a symbolic link"
    } else {
        "a special file"
    }
}

/// The error for the bank path `path`, which names (through symbolic links, if `target`
/// differs) the existing file `target` of type `kind`, when that is not a regular file.
fn not_regular(path: &Path, target: &Path, kind: std::fs::FileType) -> Error {
    let what = if path == target {
        String::new()
    } else {
        format!(" (symbolic link to {})", target.display())
    };
    Error::InvalidInput(format!(
        "{}{what} is {}, not a regular file; a bank file must be a regular file or a \
         symbolic link to one",
        path.display(),
        kind_name(kind)
    ))
}

/// The file that writers ([`PointBank::append`], [`PointBank::save`],
/// [`PointBank::compact_file`], [`manifest::unpack`](super::manifest::unpack)) act on for
/// the bank path `path`: `path` itself, or, when it is a symbolic link, the file the link
/// points to ([`follow_links`]), which they extend, create or replace while the link
/// stays a link. Readers open `path` and so follow the link as well, and the lock of the
/// file is the lock of that file whichever name is used.
///
/// Errors, at once: the file exists but is not a regular file (a directory, FIFO, socket
/// or device), the chain of links is too long (a loop), or the file does not exist and
/// neither does its directory (for a dangling link: the directory of the link's target).
pub(crate) fn bank_target(path: &Path) -> Result<PathBuf> {
    let target = follow_links(path)?;
    match std::fs::symlink_metadata(&target) {
        Ok(metadata) if metadata.is_file() => Ok(target),
        Ok(metadata) => Err(not_regular(path, &target, metadata.file_type())),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
            let directory = directory_of(&target);
            match std::fs::metadata(directory) {
                Ok(metadata) if metadata.is_dir() => Ok(target),
                Ok(metadata) => Err(not_regular(directory, directory, metadata.file_type())),
                Err(error) => {
                    let link = if target == path {
                        String::new()
                    } else {
                        format!(" (symbolic link to {})", target.display())
                    };
                    Err(Error::Io(std::io::Error::new(
                        error.kind(),
                        format!(
                            "{}{link}: the directory {} cannot be used: {error}",
                            path.display(),
                            directory.display()
                        ),
                    )))
                }
            }
        }
        Err(error) => Err(io_error_at(path, error)),
    }
}

/// The I/O error `error` of an operation on `path`, with the path in its message (the
/// kind is kept).
fn io_error_at(path: &Path, error: std::io::Error) -> Error {
    Error::Io(std::io::Error::new(
        error.kind(),
        format!("{}: {error}", path.display()),
    ))
}

/// Open the bank file `path` for reading. Anything but a regular file (or a symbolic link
/// to one) is refused at once with [`Error::InvalidInput`], before it is opened, so that
/// a FIFO cannot block the reader. A missing file is an [`Error::Io`] that names it.
fn open_regular(path: &Path) -> Result<File> {
    let metadata = std::fs::metadata(path).map_err(|error| io_error_at(path, error))?;
    if !metadata.is_file() {
        return Err(not_regular(
            path,
            &follow_links(path)?,
            metadata.file_type(),
        ));
    }
    Ok(File::open(path)?)
}

/// Check that the open `file`, which `path` names, is a regular file.
fn check_regular(file: &File, path: &Path) -> Result<()> {
    let metadata = file.metadata()?;
    if metadata.is_file() {
        Ok(())
    } else {
        Err(not_regular(path, path, metadata.file_type()))
    }
}

/// Whether the open `file` is still the file that `path` names (it is not when another
/// process replaced it by a rename since it was opened).
fn names_file(file: &File, path: &Path) -> Result<bool> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let open = file.metadata()?;
        match std::fs::metadata(path) {
            Ok(named) => Ok(open.dev() == named.dev() && open.ino() == named.ino()),
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(false),
            Err(error) => Err(error.into()),
        }
    }
    #[cfg(not(unix))]
    {
        let _ = (file, path);
        Ok(true)
    }
}

/// Open `path` for reading and writing and lock it exclusively. If the file is replaced
/// by a rename while waiting for the lock (a concurrent [`PointBank::save`] or
/// [`PointBank::compact_file`]), the replacement is opened and locked instead. On a file
/// system without locks this is an [`Error::Unsupported`] that says so; a file that is
/// not a regular file is an [`Error::InvalidInput`].
fn open_exclusive(path: &Path, create: bool) -> Result<File> {
    for _ in 0..1000 {
        let file = OpenOptions::new()
            .read(true)
            .write(true)
            .create(create)
            .truncate(false)
            .open(path)?;
        check_regular(&file, path)?;
        lock_exclusive(&file, path)?;
        if names_file(&file, path)? {
            return Ok(file);
        }
    }
    Err(Error::Cache(format!(
        "{}: the file was replaced 1000 times while waiting for its lock",
        path.display()
    )))
}

/// Lock the existing file `path` exclusively, so that a rename over it waits for the
/// appends in progress. `None` when there is no such file, when it is not writable (then
/// nobody can append to it), or when the file system does not support locks (then
/// nobody can append to it either, since appends need the lock). A file that is not a
/// regular file is an [`Error::InvalidInput`]: it is not replaced.
fn lock_existing(path: &Path) -> Result<Option<File>> {
    for _ in 0..1000 {
        match OpenOptions::new().read(true).write(true).open(path) {
            Ok(file) => {
                check_regular(&file, path)?;
                match file.lock() {
                    Ok(()) => {}
                    Err(error) if lock_unsupported(&error) => return Ok(None),
                    Err(error) => return Err(error.into()),
                }
                // Another writer may have replaced the file while this one waited.
                if names_file(&file, path)? {
                    return Ok(Some(file));
                }
            }
            Err(error)
                if matches!(
                    error.kind(),
                    std::io::ErrorKind::NotFound | std::io::ErrorKind::PermissionDenied
                ) =>
            {
                return Ok(None);
            }
            Err(error) => return Err(error.into()),
        }
    }
    Err(Error::Cache(format!(
        "{}: the file was replaced 1000 times while waiting for its lock",
        path.display()
    )))
}

/// Write `snapshot` as a sealed file of `family` to a new temporary file next to `path`
/// (locked, so that cleaners see that it is in use). Returns the temporary file, still
/// locked and open, its record count and its length; on an error the temporary file is
/// removed.
fn write_temporary(
    family: Family,
    snapshot: &[SnapshotItem],
    path: &Path,
    temporary_lock: fn(&File, &Path) -> Result<()>,
) -> Result<(PathBuf, File, usize, u64)> {
    let (temporary, file) = create_temporary(path)?;
    let result = (|| -> Result<(File, usize, u64)> {
        temporary_lock(&file, path)?;
        let mut writer = BankWriter::create(file, family)?;
        for item in snapshot {
            writer.add_string(&item.text)?;
            writer.add_record(
                &item.blob.fetch(&item.check)?,
                item.head.clone(),
                item.check,
            )?;
        }
        let records = writer.record_count();
        let (file, file_bytes) = writer.finish()?;
        Ok((file, records, file_bytes))
    })();
    match result {
        Ok((file, records, file_bytes)) => Ok((temporary, file, records, file_bytes)),
        Err(error) => {
            // The error is what the caller needs to see; a leftover temporary file has a
            // name that loads ignore and that clean_temporaries removes.
            let _ = std::fs::remove_file(&temporary);
            Err(error)
        }
    }
}

/// Write `snapshot` as a sealed file of `family` and rename it over `path`, with the
/// permission bits and group of the file it replaces. Unless the caller already holds
/// the lock of the current file (`locked`), that file is locked exclusively for the
/// rename where the file system supports locks.
fn write_snapshot(
    family: Family,
    snapshot: &[SnapshotItem],
    path: &Path,
    locked: bool,
) -> Result<SaveReport> {
    let (temporary, file, records, file_bytes) =
        write_temporary(family, snapshot, path, |file, _| lock_temporary(file))?;
    let result = (|| -> Result<()> {
        let lock = if locked { None } else { lock_existing(path)? };
        copy_permissions(path, &file)?;
        std::fs::rename(&temporary, path)?;
        // The lock of the replaced file is released when `lock` is dropped; waiting
        // appenders then notice the replacement and continue with the new file, whose
        // lock (held through `file`) is released right after.
        drop(lock);
        drop(file);
        sync_directory(path)
    })();
    if result.is_err() {
        let _ = std::fs::remove_file(&temporary);
    }
    result.map(|()| SaveReport {
        records,
        file_bytes,
    })
}

/// The first version of the bank file `target`, which did not exist, written completely
/// under a temporary name next to it and kept locked until it is linked into place or
/// dropped. Dropping it removes the temporary name (after a link it is a second name of
/// the new bank file; after a lost race or an error it is a useless file) and only then
/// releases the lock.
struct FirstVersion {
    /// The bank file it is meant for (no symbolic link; see [`bank_target`]).
    target: PathBuf,
    temporary: PathBuf,
    /// Holds the lock of the new file.
    file: Option<File>,
    records: usize,
    file_bytes: u64,
}

impl FirstVersion {
    /// Write the first version of `target` from `snapshot`: every payload is read and
    /// checked before anything is created (a damaged source creates nothing), stale
    /// temporary files of `target` are removed, and the file is written and synced under
    /// a temporary name. On a file system without locks this is the error of
    /// [`locks_required`], as for an existing file.
    fn write(family: Family, snapshot: &[SnapshotItem], target: &Path) -> Result<Self> {
        for item in snapshot {
            item.blob.fetch(&item.check)?;
        }
        let _ = PointBank::clean_temporaries(target);
        let (temporary, file, records, file_bytes) =
            write_temporary(family, snapshot, target, lock_exclusive)?;
        Ok(FirstVersion {
            target: target.to_owned(),
            temporary,
            file: Some(file),
            records,
            file_bytes,
        })
    }

    /// Give the first version the name `target` by a hard link, so that `target` is
    /// either missing or a complete sealed file at every moment, even if the process is
    /// killed. `None` when `target` exists (another process created it in the meantime;
    /// the caller then appends to that file). The temporary file stays, so a further
    /// attempt costs a link, not a rewrite.
    ///
    /// On a file system without hard links, `target` is created empty, locked, and the
    /// temporary file is renamed over it; a process killed in between leaves an empty
    /// file, which loads as a bank without records and is replaced by the next append.
    fn link(&self) -> Result<Option<AppendReport>> {
        match std::fs::hard_link(&self.temporary, &self.target) {
            Ok(()) => {}
            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => return Ok(None),
            Err(error) if link_unsupported(&error) => {
                let existing = open_exclusive(&self.target, true)?;
                if existing.metadata()?.len() != 0 {
                    return Ok(None);
                }
                std::fs::rename(&self.temporary, &self.target)
                    .map_err(|error| io_error_at(&self.target, error))?;
                drop(existing);
            }
            Err(error) => return Err(io_error_at(&self.target, error)),
        }
        sync_directory(&self.target)?;
        Ok(Some(AppendReport {
            appended: self.records,
            records_in_file: self.records,
            file_bytes: self.file_bytes,
            repaired: None,
        }))
    }
}

impl Drop for FirstVersion {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.temporary);
        drop(self.file.take());
    }
}

/// A thread-safe store of boundary records of both families.
///
/// Queries take a shared lock per family and decode the returned records outside the
/// lock; inserts encode outside the lock and take the exclusive lock only to update the
/// index. See the [module documentation](super) for the storage model.
pub struct PointBank {
    stores: [RwLock<Store>; 2],
}

impl Default for PointBank {
    fn default() -> Self {
        PointBank::new()
    }
}

impl PointBank {
    /// An empty bank.
    pub fn new() -> Self {
        PointBank {
            stores: [
                RwLock::new(Store::new(Family::Planar)),
                RwLock::new(Store::new(Family::Nonplanar)),
            ],
        }
    }

    /// A bank holding the records of the file `path` (loaded lazily, see
    /// [`PointBank::load`]).
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let bank = PointBank::new();
        bank.load(path)?;
        Ok(bank)
    }

    // A poisoned lock is taken over instead of reported. A store is only modified by
    // `Store::add` and `Store::reindex`; an update interrupted by a panic leaves at worst
    // a valid record that is stored but not yet indexed, i.e. not found by searches.
    fn read(&self, family: Family) -> RwLockReadGuard<'_, Store> {
        self.stores[family_index(family)]
            .read()
            .unwrap_or_else(PoisonError::into_inner)
    }

    fn write(&self, family: Family) -> RwLockWriteGuard<'_, Store> {
        self.stores[family_index(family)]
            .write()
            .unwrap_or_else(PoisonError::into_inner)
    }

    /// The kinematic chamber of `point` for `family`, as used by every search of the bank
    /// (see [`Chamber::of`]). Two points can be joined by a straight transport only when
    /// their chambers are equal.
    pub fn chamber_of(family: Family, point: &[Rational; 3]) -> Chamber {
        Chamber::of(family, point)
    }

    /// The family declared by the header of the bank file `path` (only the header is read
    /// and checked). An empty file declares no family and is an [`Error::Cache`]; callers
    /// that treat it as a bank without records check its length first.
    pub fn family_of_file(path: impl AsRef<Path>) -> Result<Family> {
        let path = path.as_ref();
        let file = open_regular(path)?;
        format::read_header(&file)
            .map(|(_, family)| family)
            .map_err(|e| with_label(path, e))
    }

    /// Merge the records of a bank file into this bank.
    ///
    /// Only the table of contents is read (and verified against its digest); the file is
    /// kept open and the payload of a record is read and checked when the record is first
    /// needed. At equal points the more accurate record is kept.
    ///
    /// The table of contents is read under a shared lock of the file, so a load never
    /// sees the intermediate state of a concurrent [`PointBank::append`]. Where the file
    /// system does not support locks, the file is read without one
    /// ([`LoadReport::unlocked`]): a read that overlaps an append is then detected by the
    /// trailer check, the footer digest or the frame checksums and repeated after a short
    /// pause (once, and further while the file keeps changing, for up to 10 s).
    ///
    /// A file that was not sealed because an append was interrupted is read by scanning
    /// its frames: every complete frame is loaded and [`LoadReport::damage`] says what
    /// was found. An empty file (0 bytes) is a bank without records
    /// ([`LoadReport::empty`]). A file that is not a point bank, is damaged, has another
    /// schema version, or whose mathematical fingerprint differs from this build's is
    /// rejected with [`Error::Cache`]; a path that names no regular file (a directory,
    /// FIFO, socket or device) with [`Error::InvalidInput`], before it is opened.
    pub fn load(&self, path: impl AsRef<Path>) -> Result<LoadReport> {
        self.load_file(path.as_ref(), None, false)
    }

    /// Like [`PointBank::load`], but reject the file with [`Error::Cache`] unless it
    /// holds records of `family`.
    pub fn load_family(&self, path: impl AsRef<Path>, family: Family) -> Result<LoadReport> {
        self.load_file(path.as_ref(), Some(family), false)
    }

    /// Like [`PointBank::load`], but read and verify every record payload now and close
    /// the file, so that the bank does not depend on the file afterwards.
    pub fn load_eager(&self, path: impl AsRef<Path>) -> Result<LoadReport> {
        self.load_file(path.as_ref(), None, true)
    }

    /// Load every `*.pphj` file of a directory, in the order of their names. Empty files
    /// are reported as banks without records (see [`PointBank::load`]); temporary files
    /// of writers in progress or killed (`<name>.tmp-<pid>-<n>`) are not `*.pphj` files
    /// and are ignored. Point banks of another schema version (the QCD banks of schema
    /// version 2, which belong in a `qcd/` subdirectory) are skipped:
    /// [`PointBank::load_dir_noting`] says which.
    pub fn load_dir(&self, directory: impl AsRef<Path>) -> Result<Vec<LoadReport>> {
        Ok(self.load_dir_noting(directory)?.0)
    }

    /// Like [`PointBank::load_dir`], and also return the files that were skipped because
    /// they are point banks of another schema version, with the reason.
    pub fn load_dir_noting(&self, directory: impl AsRef<Path>) -> Result<(Vec<LoadReport>, Vec<SkippedFile>)> {
        let mut paths = Vec::new();
        for entry in std::fs::read_dir(directory.as_ref())? {
            let path = entry?.path();
            if path
                .extension()
                .is_some_and(|e| e == format::FILE_EXTENSION)
                && path.is_file()
            {
                paths.push(path);
            }
        }
        paths.sort();
        let mut reports = Vec::new();
        let mut skipped = Vec::new();
        for path in paths {
            if let Some(what) = format::other_schema(&path) {
                skipped.push(SkippedFile {
                    reason: format!(
                        "{what}, not an electroweak bank of schema version {}; QCD banks belong in the \
                         qcd/ subdirectory",
                        format::SCHEMA_VERSION
                    ),
                    path,
                });
                continue;
            }
            reports.push(self.load(&path)?);
        }
        Ok((reports, skipped))
    }

    /// Merge the bank held in `bytes` (the content of a bank file) into this bank,
    /// reading and verifying every record now; the bank keeps its own copy of the
    /// payloads. `label` names the bank in reports and error messages.
    pub fn load_bytes(&self, bytes: &[u8], label: impl AsRef<str>) -> Result<LoadReport> {
        let label = PathBuf::from(label.as_ref());
        if bytes.is_empty() {
            return Ok(empty_report(&label, None, None));
        }
        let contents = read_contents(&Bytes(bytes), true).map_err(|e| with_label(&label, e))?;
        let source = Arc::new(Source {
            backing: Backing::Shared(Arc::from(&[][..])),
            label,
        });
        self.merge_contents(source, contents, bytes.len() as u64, None)
    }

    /// Merge the bank held in `bytes` into this bank lazily: the table of contents is
    /// read and verified now, a record payload is checked and decoded when it is first
    /// needed. The buffer is shared, not copied.
    pub fn load_shared(&self, bytes: Arc<[u8]>, label: impl AsRef<str>) -> Result<LoadReport> {
        let label = PathBuf::from(label.as_ref());
        if bytes.is_empty() {
            return Ok(empty_report(&label, None, None));
        }
        let size = bytes.len() as u64;
        let source = Arc::new(Source {
            backing: Backing::Shared(bytes),
            label,
        });
        let contents = read_contents(&*source, false).map_err(|e| with_label(&source.label, e))?;
        self.merge_contents(source, contents, size, None)
    }

    /// Like [`PointBank::load_shared`] for a buffer that lives as long as the program,
    /// such as a bank embedded in the binary: nothing is copied.
    pub fn load_static(&self, bytes: &'static [u8], label: impl AsRef<str>) -> Result<LoadReport> {
        if bytes.is_empty() {
            return Ok(empty_report(Path::new(label.as_ref()), None, None));
        }
        let source = Arc::new(Source {
            backing: Backing::Static(bytes),
            label: PathBuf::from(label.as_ref()),
        });
        let contents = read_contents(&*source, false).map_err(|e| with_label(&source.label, e))?;
        self.merge_contents(source, contents, bytes.len() as u64, None)
    }

    fn load_file(&self, path: &Path, expected: Option<Family>, eager: bool) -> Result<LoadReport> {
        let file = open_regular(path)?;
        // Readers share the lock; an append holds it exclusively from before it reads the
        // index until the new footer is synced.
        let ((contents, file_bytes), unlocked) = read_shared(
            &file,
            || {
                let size = file.metadata()?.len();
                if size == 0 {
                    return Ok((None, 0));
                }
                read_contents(&file, eager).map(|contents| (Some(contents), size))
            },
            |result| {
                matches!(
                    result,
                    Err(Error::Cache(_))
                        | Ok((
                            Some(Contents {
                                damage: Some(_),
                                ..
                            }),
                            _
                        ))
                )
            },
        )
        .map_err(|e| with_label(path, e))?;
        let Some(contents) = contents else {
            return Ok(empty_report(path, expected, unlocked));
        };
        let source = Arc::new(Source {
            backing: Backing::File(file),
            label: path.to_owned(),
        });
        let mut report = self.merge_contents(source, contents, file_bytes, expected)?;
        report.unlocked = unlocked;
        Ok(report)
    }

    /// Add the records of `contents` to this bank: payloads from memory for an eager
    /// read, otherwise lazily from `source`.
    fn merge_contents(
        &self,
        source: Arc<Source>,
        contents: Contents,
        file_bytes: u64,
        expected: Option<Family>,
    ) -> Result<LoadReport> {
        let Contents {
            index,
            payloads,
            damage,
        } = contents;
        let context = |error: Error| with_label(&source.label, error);
        if let Some(expected) = expected
            && expected != index.family
        {
            return Err(context(Error::Cache(format!(
                "file holds {} records, expected a {} bank",
                family_name(index.family),
                family_name(expected)
            ))));
        }
        let blobs: Vec<Blob> = match payloads {
            Some(payloads) => payloads.into_iter().map(Blob::Memory).collect(),
            None => index
                .records
                .iter()
                .map(|record| Blob::Stored {
                    source: source.clone(),
                    offset: record.offset,
                    length: record.length,
                })
                .collect(),
        };
        let mut report = LoadReport {
            path: source.label.clone(),
            family: index.family,
            records_in_file: index.records.len(),
            added: 0,
            replaced: 0,
            kept: 0,
            file_bytes,
            damage,
            empty: false,
            unlocked: None,
        };
        let mut store = self.write(index.family);
        for (_, text) in &index.strings {
            store.register_string(text).map_err(context)?;
        }
        for (record, blob) in index.records.into_iter().zip(blobs) {
            match store
                .add(record.head, record.check, blob)
                .map_err(context)?
            {
                InsertOutcome::Added => report.added += 1,
                InsertOutcome::Replaced => report.replaced += 1,
                InsertOutcome::Kept => report.kept += 1,
            }
        }
        store.reindex(true);
        Ok(report)
    }

    /// Salvage a file without a valid footer, for example after an interrupted
    /// [`PointBank::append`]: frames are read from the start and every complete frame
    /// with a correct checksum up to the first damaged one is merged into this bank,
    /// with its payload copied into memory. [`LoadReport::damage`] says where and why the
    /// scan stopped early. ([`PointBank::load`] does the same automatically for a file
    /// that was not sealed, but keeps the payloads on disk.) The file is read under its
    /// shared lock where the file system supports locks, as by [`PointBank::load`]; an
    /// empty file gives an empty report ([`LoadReport::empty`]).
    pub fn recover(&self, path: impl AsRef<Path>) -> Result<LoadReport> {
        let path = path.as_ref();
        let file = open_regular(path)?;
        let (scanned, unlocked) = read_shared(
            &file,
            || {
                if file.metadata()?.len() == 0 {
                    return Ok(None);
                }
                Self::scan_all(&file).map(Some)
            },
            |result| {
                matches!(
                    result,
                    Err(Error::Cache(_)) | Ok(Some((_, _, _, ScanEnd::Damaged { .. })))
                )
            },
        )
        .map_err(|e| with_label(path, e))?;
        let Some((family, texts, records, end)) = scanned else {
            return Ok(empty_report(path, None, unlocked));
        };
        let file_bytes = file.metadata()?.len();
        let mut report = LoadReport {
            path: path.to_owned(),
            family,
            records_in_file: records.len(),
            added: 0,
            replaced: 0,
            kept: 0,
            file_bytes,
            damage: match end {
                ScanEnd::Clean => None,
                ScanEnd::Damaged { offset, reason } => Some(format!("{reason} at offset {offset}")),
            },
            empty: false,
            unlocked,
        };
        let mut store = self.write(family);
        for text in &texts {
            store.register_string(text)?;
        }
        for (head, check, payload) in records {
            match store.add(head, check, Blob::Memory(payload))? {
                InsertOutcome::Added => report.added += 1,
                InsertOutcome::Replaced => report.replaced += 1,
                InsertOutcome::Kept => report.kept += 1,
            }
        }
        store.reindex(true);
        Ok(report)
    }

    /// Every complete frame of `file`, in file order.
    #[allow(clippy::type_complexity)]
    fn scan_all(
        file: &File,
    ) -> Result<(
        Family,
        Vec<String>,
        Vec<(RecordHead, [u8; 16], Arc<[u8]>)>,
        ScanEnd,
    )> {
        let (_, family) = format::read_header(file)?;
        let file_bytes = file.metadata()?.len();
        let mut texts: Vec<String> = Vec::new();
        let mut records: Vec<(RecordHead, [u8; 16], Arc<[u8]>)> = Vec::new();
        let (_, end) = format::scan_frames(file, family, file_bytes, &mut |frame| {
            match frame {
                ScannedFrame::Text { text, .. } => texts.push(text.to_owned()),
                ScannedFrame::Record {
                    check,
                    head,
                    payload,
                    ..
                } => records.push((head, check, Arc::from(payload))),
            }
            Ok(())
        })?;
        Ok((family, texts, records, end))
    }

    /// Check a bank file completely: header, footer, the checksum of every frame, the
    /// agreement of the footer with the frames and, when `deep` is set, that every record
    /// decodes and that its accuracy claim holds
    /// ([`validate_record`](super::validate_record)). Any failure, including a file that
    /// is not sealed or is empty, is an [`Error::Cache`]. The file is read under a shared
    /// lock; where the file system does not support locks, without one, and a failed
    /// check is then repeated as for [`PointBank::load`] ([`VerifyReport::unlocked`]).
    pub fn verify_file(path: impl AsRef<Path>, deep: bool) -> Result<VerifyReport> {
        let path = path.as_ref();
        let file = open_regular(path)?;
        let report = read_shared(
            &file,
            || Self::verify_source(&file, deep),
            |result| matches!(result, Err(Error::Cache(_))),
        )
        .map(|(mut report, unlocked)| {
            report.unlocked = unlocked;
            report
        });
        report.map_err(|error| match error {
            Error::Cache(message) => Error::Cache(format!("{}: {message}", path.display())),
            Error::Accuracy(message) | Error::InvalidInput(message) => {
                Error::Cache(format!("{}: invalid record: {message}", path.display()))
            }
            other => other,
        })
    }

    /// Like [`PointBank::verify_file`] for a bank held in memory.
    pub fn verify_bytes(bytes: &[u8], deep: bool) -> Result<VerifyReport> {
        Self::verify_source(&Bytes(bytes), deep).map_err(|error| match error {
            Error::Accuracy(message) | Error::InvalidInput(message) => {
                Error::Cache(format!("invalid record: {message}"))
            }
            other => other,
        })
    }

    fn verify_source(file: &dyn ByteSource, deep: bool) -> Result<VerifyReport> {
        let index: FileIndex = format::read_index(file)?;
        let family = index.family;
        let mut texts: HashMap<u64, String> = HashMap::new();
        let mut text_order = Vec::new();
        let mut position = 0usize;
        let mut keys: HashSet<Vec<u8>> = HashSet::new();
        let (_, end) = format::scan_frames(file, family, index.footer_offset, &mut |frame| {
            match frame {
                ScannedFrame::Text { hash, text } => {
                    text_order.push((hash, text.to_owned()));
                    texts.insert(hash, text.to_owned());
                }
                ScannedFrame::Record {
                    offset,
                    check,
                    head,
                    payload,
                } => {
                    let listed = index.records.get(position).ok_or_else(|| {
                        Error::Cache("more record frames than footer entries".into())
                    })?;
                    if listed.offset != offset
                        || listed.length as usize != payload.len()
                        || listed.check != check
                        || !codec::heads_equal(&listed.head, &head)
                    {
                        return Err(Error::Cache(format!(
                            "footer entry {position} disagrees with the frame at offset {offset}"
                        )));
                    }
                    if !texts.contains_key(&head.provenance) {
                        return Err(Error::Cache(format!(
                            "record at offset {offset} precedes its provenance text"
                        )));
                    }
                    if deep {
                        let record = codec::decode_record(family, payload, &|hash| {
                            texts.get(&hash).cloned()
                        })?;
                        super::validate_record(&record)?;
                        let (again, _) = codec::encode_record(&record)?;
                        if again != payload {
                            return Err(Error::Cache(format!(
                                "record at offset {offset} is not in canonical encoding"
                            )));
                        }
                    }
                    let mut key = Vec::new();
                    codec::put_identity(&mut key, family, &head.point, head.sheets);
                    keys.insert(key);
                    position += 1;
                }
            }
            Ok(())
        })?;
        if let ScanEnd::Damaged { offset, reason } = end {
            return Err(Error::Cache(format!("{reason} at offset {offset}")));
        }
        if position != index.records.len() || text_order != index.strings {
            return Err(Error::Cache(
                "footer lists frames that are not in the file".into(),
            ));
        }
        Ok(VerifyReport {
            family,
            record_frames: index.records.len(),
            live_records: keys.len(),
            provenance_texts: index.strings.len(),
            file_bytes: file.size()?,
            deep,
            unlocked: None,
        })
    }

    /// Write all records of `family` to `path` as a new sealed file, replacing any
    /// existing file atomically: the data is written to a temporary file with a unique
    /// name in the same directory (`<name>.tmp-<pid>-<n>`), synced and renamed over
    /// `path`. The new file gets the permission bits and, where the writer may set it,
    /// the group of the file it replaces. An existing file is locked exclusively for the
    /// rename, so an append in progress completes first (its records are then replaced
    /// with the rest of the old file); on a file system without locks this lock is
    /// skipped (no process can append there).
    ///
    /// Temporary files of this name that killed writers left behind are removed first
    /// ([`PointBank::clean_temporaries`]).
    ///
    /// When `path` is a symbolic link, the file it points to is written (created, if the
    /// link dangles) and the link stays, as for [`PointBank::append`] and
    /// [`PointBank::compact_file`]. An existing `path` that is not a regular file (a
    /// directory, FIFO, socket or device) is an [`Error::InvalidInput`], and is not
    /// replaced.
    ///
    /// The output is deterministic: records are ordered by point and root sheets and
    /// provenance texts by first use, so two banks holding the same records produce
    /// byte-identical files irrespective of how they were filled.
    pub fn save(&self, family: Family, path: impl AsRef<Path>) -> Result<SaveReport> {
        let path = bank_target(path.as_ref())?;
        let snapshot = self.snapshot(family);
        let _ = Self::clean_temporaries(&path);
        write_snapshot(family, &snapshot, &path, false)
    }

    /// Append to the file `path` every record of `family` that the file lacks or holds
    /// less accurately, creating the file if it does not exist. Existing frames are
    /// never rewritten, so the cost is proportional to the number of new records; a
    /// superseded record stays in the file as dead weight until the file is rewritten
    /// ([`PointBank::save`], [`PointBank::compact_file`]).
    ///
    /// The file is locked exclusively for the duration of the call; concurrent appends
    /// from other threads or processes are serialised and loads wait for the new footer.
    /// If the process dies in the middle, the file is left without a footer: loads then
    /// read its complete frames by scanning, and the next append repairs it
    /// ([`AppendReport::repaired`]) before adding its own records.
    ///
    /// A file that does not exist yet is created complete or not at all: every payload is
    /// read and checked first (a damaged source creates nothing), and the first version
    /// is written under a temporary name and linked into place. An empty file (0 bytes)
    /// is replaced by a complete first version in the same way, under its lock.
    ///
    /// When `path` is a symbolic link, the file it points to is the bank file: it is
    /// extended, created (a dangling link) or replaced (an empty file) next to the file
    /// the link points to, and the link stays a link. An existing `path` that is not a
    /// regular file (a directory, FIFO, socket or device), a loop of symbolic links and a
    /// missing directory are [`Error::InvalidInput`] or [`Error::Io`] errors at once,
    /// before anything is written.
    ///
    /// Appending needs file locks. On a file system without them this is an
    /// [`Error::Unsupported`] that says so, and nothing is written; write one file per
    /// job there and merge the files afterwards.
    pub fn append(&self, family: Family, path: impl AsRef<Path>) -> Result<AppendReport> {
        let path = path.as_ref();
        let snapshot = self.snapshot(family);
        // The first version, once written, for the file it was written for: a lost race
        // followed by the removal of the winner's file costs a link, not a rewrite.
        let mut first: Option<FirstVersion> = None;
        for _ in 0..1000 {
            // Resolved again in every round: a symbolic link (also a dangling one) stands
            // for the file it points to, and an entry that is not a regular file is an
            // error at once.
            let target = bank_target(path)?;
            match open_exclusive(&target, false) {
                Ok(file) => {
                    drop(first.take());
                    return Self::append_locked(family, &snapshot, &target, file);
                }
                Err(Error::Io(error)) if error.kind() == std::io::ErrorKind::NotFound => {}
                Err(error) => return Err(error),
            }
            if first.as_ref().is_none_or(|first| first.target != target) {
                drop(first.take());
                first = Some(FirstVersion::write(family, &snapshot, &target)?);
            }
            if let Some(report) = first.as_ref().expect("written above").link()? {
                return Ok(report);
            }
            // Another process created the file in the meantime: append to it.
        }
        Err(Error::Cache(format!(
            "{}: the file appeared and disappeared 1000 times while appending",
            path.display()
        )))
    }

    /// Append the records of `snapshot` that the file `path`, open as `file` and locked
    /// exclusively, lacks.
    fn append_locked(
        family: Family,
        snapshot: &[SnapshotItem],
        path: &Path,
        file: File,
    ) -> Result<AppendReport> {
        let context = |error: Error| with_label(path, error);
        if file.metadata()?.len() == 0 {
            // An empty file: write the complete first version and rename it into place
            // while holding the lock of the empty file.
            let saved = write_snapshot(family, snapshot, path, true)?;
            file.unlock()?;
            return Ok(AppendReport {
                appended: saved.records,
                records_in_file: saved.records,
                file_bytes: saved.file_bytes,
                repaired: Some(format!("{EMPTY_FILE}; replaced by a complete file")),
            });
        }
        let mut repaired = None;
        let (_, declared) = format::read_header(&file).map_err(context)?;
        if declared != family {
            return Err(context(Error::Cache(format!(
                "file holds {} records, cannot append {} records",
                family_name(declared),
                family_name(family)
            ))));
        }
        let existing = if format::is_sealed(&file)? {
            format::read_index(&file).map_err(context)?
        } else {
            let (index, end) = format::recover_index(&file).map_err(context)?;
            repaired = Some(describe_scan(&index, &end));
            index
        };
        // The best record the file already has at each point.
        let mut present: HashMap<Vec<u8>, (RecordHead, [u8; 16])> = HashMap::new();
        for record in &existing.records {
            let mut key = Vec::new();
            codec::put_identity(&mut key, family, &record.head.point, record.head.sheets);
            let replace = present.get(&key).is_none_or(|(head, check)| {
                supersedes((&record.head, &record.check), (head, check))
            });
            if replace {
                present.insert(key, (record.head.clone(), record.check));
            }
        }
        let wanted: Vec<&SnapshotItem> = snapshot
            .iter()
            .filter(|item| {
                let mut key = Vec::new();
                codec::put_identity(&mut key, family, &item.head.point, item.head.sheets);
                present.get(&key).is_none_or(|(head, check)| {
                    *check != item.check && supersedes((&item.head, &item.check), (head, check))
                })
            })
            .collect();
        if wanted.is_empty() && repaired.is_none() {
            // Nothing to add: leave the sealed file untouched.
            let report = AppendReport {
                appended: 0,
                records_in_file: existing.records.len(),
                file_bytes: file.metadata()?.len(),
                repaired: None,
            };
            file.unlock()?;
            return Ok(report);
        }
        // Read and check every payload once before the footer of the target is removed,
        // so that a damaged source cannot leave the target unsealed.
        for item in &wanted {
            item.blob.fetch(&item.check)?;
        }
        let mut writer = BankWriter::resume(file, existing)?;
        let before = writer.record_count();
        for item in wanted {
            writer.add_string(&item.text)?;
            writer.add_record(
                &item.blob.fetch(&item.check)?,
                item.head.clone(),
                item.check,
            )?;
        }
        let records_in_file = writer.record_count();
        let (file, file_bytes) = writer.finish()?;
        file.unlock()?;
        Ok(AppendReport {
            appended: records_in_file - before,
            records_in_file,
            file_bytes,
            repaired,
        })
    }

    /// Rewrite the file `path` without superseded records, as [`PointBank::save`] would
    /// write it: the new file is written under a temporary name and atomically replaces
    /// `path` (a new file, with the permission bits and group of the old one), while the
    /// old file's exclusive lock is held, so concurrent appends wait and then continue
    /// with the new file. A file that was not sealed is read by scanning its frames; an
    /// empty file is an [`Error::Cache`] (there is nothing to compact; the next append
    /// replaces it). Stale temporary files of `path` are removed first
    /// ([`PointBank::clean_temporaries`]). Compaction needs file locks, like
    /// [`PointBank::append`]. When `path` is a symbolic link, the file it points to is
    /// replaced and the link stays; a `path` that is not a regular file is an
    /// [`Error::InvalidInput`]. The bank `self` is not involved.
    pub fn compact_file(path: impl AsRef<Path>) -> Result<CompactReport> {
        let named = path.as_ref();
        let target = bank_target(named)?;
        let path = target.as_path();
        let _ = Self::clean_temporaries(path);
        let file = open_exclusive(path, false).map_err(|error| match error {
            // Name the path as given (not its link target) for a missing file.
            Error::Io(error) if error.kind() == std::io::ErrorKind::NotFound => {
                io_error_at(named, error)
            }
            other => other,
        })?;
        let bytes_before = file.metadata()?.len();
        if bytes_before == 0 {
            return Err(Error::Cache(format!(
                "{}: {EMPTY_FILE}; there is nothing to compact",
                path.display()
            )));
        }
        let Contents {
            index,
            payloads,
            damage,
        } = read_contents(&file, true).map_err(|e| with_label(path, e))?;
        let family = index.family;
        let frames_before = index.records.len();
        let bank = PointBank::new();
        {
            let mut store = bank.write(family);
            for (_, text) in &index.strings {
                store.register_string(text)?;
            }
            let payloads = payloads.expect("an eager read returns the payloads");
            for (record, payload) in index.records.into_iter().zip(payloads) {
                store.add(record.head, record.check, Blob::Memory(payload))?;
            }
        }
        let snapshot = bank.snapshot(family);
        let saved = write_snapshot(family, &snapshot, path, true)?;
        // Releasing the lock of the replaced file lets waiting appenders reopen the path.
        file.unlock()?;
        Ok(CompactReport {
            family,
            frames_before,
            records: saved.records,
            bytes: (bytes_before, saved.file_bytes),
            damage,
        })
    }

    /// Remove the temporary files that killed writers left behind: a save, compaction or
    /// first append writes its file as `<name>.tmp-<pid>-<n>` next to the bank file
    /// `<name>`, and [`manifest::unpack`](super::manifest::unpack) writes
    /// `<name>.unpack-<pid>`; a process killed before its rename leaves that file.
    ///
    /// `path` is a bank file, whose temporary files are considered, or a directory, where
    /// those of every `*.pphj` name are. A temporary file is removed when its process
    /// `<pid>` no longer runs on this host and no process holds the file locked (writers
    /// lock their temporary files, which also protects a writer on another host that
    /// shares the directory); otherwise it is kept and the reason is reported. Where the
    /// liveness of a process cannot be told (no `/proc`), nothing is removed.
    /// [`PointBank::save`] and [`PointBank::compact_file`] call this for their file before
    /// they write; `pp_hj_cache clean` calls it on request.
    ///
    /// For a bank file that is a symbolic link, the temporary files of the file it points
    /// to are considered (writers put them there) as well as those of the link's own name.
    pub fn clean_temporaries(path: impl AsRef<Path>) -> Result<CleanReport> {
        let path = path.as_ref();
        let file_name = |path: &Path| {
            path.file_name()
                .map(|name| name.to_string_lossy().into_owned())
                .ok_or_else(|| {
                    Error::InvalidInput(format!("{} is not a file name", path.display()))
                })
        };
        // (directory, the bank name whose temporary files count, or every bank name).
        let mut places: Vec<(PathBuf, Option<String>)> = Vec::new();
        if path.is_dir() {
            places.push((path.to_owned(), None));
        } else {
            places.push((directory_of(path).to_owned(), Some(file_name(path)?)));
            let target = follow_links(path)?;
            if target != path {
                places.push((directory_of(&target).to_owned(), Some(file_name(&target)?)));
            }
        }
        let mut candidates = Vec::new();
        for (directory, base) in &places {
            for entry in std::fs::read_dir(directory)? {
                let entry = entry?;
                let name = entry.file_name();
                let Some(name) = name.to_str() else {
                    continue;
                };
                if let Some(pid) = temporary_pid(name, base.as_deref())
                    && entry.file_type().is_ok_and(|kind| kind.is_file())
                {
                    candidates.push((entry.path(), pid));
                }
            }
        }
        candidates.sort();
        candidates.dedup();
        let mut report = CleanReport::default();
        for (candidate, pid) in candidates {
            remove_if_stale(&candidate, pid, &mut report);
        }
        Ok(report)
    }

    /// The records of `family` in canonical order, with what is needed to write them.
    fn snapshot(&self, family: Family) -> Vec<SnapshotItem> {
        let store = self.read(family);
        store
            .canonical_order()
            .into_iter()
            .map(|id| {
                let entry = &store.entries[id as usize];
                SnapshotItem {
                    head: entry.head.clone(),
                    check: entry.check,
                    blob: entry.blob.clone(),
                    text: store
                        .text(entry.head.provenance)
                        .expect("every stored record has a registered provenance text"),
                }
            })
            .collect()
    }

    /// Merge all records of `other` into this bank, keeping the more accurate record at
    /// equal points. Encoded records are shared, not copied or re-encoded.
    pub fn extend(&self, other: &PointBank) -> Result<MergeReport> {
        let mut report = MergeReport::default();
        if std::ptr::eq(self, other) {
            report.kept = FAMILIES.iter().map(|&f| self.len(f)).sum();
            return Ok(report);
        }
        for family in FAMILIES {
            let snapshot = other.snapshot(family);
            let mut store = self.write(family);
            for item in snapshot {
                store.register_string(&item.text)?;
                report.count(store.add(item.head, item.check, item.blob)?);
            }
            store.reindex(true);
        }
        Ok(report)
    }

    /// A new bank holding the records for which `keep` returns `true`.
    pub fn filtered(&self, keep: impl Fn(&RecordInfo) -> bool) -> Result<PointBank> {
        let out = PointBank::new();
        for family in FAMILIES {
            let source = self.read(family);
            let mut target = out.write(family);
            for id in source.canonical_order() {
                let entry = &source.entries[id as usize];
                if keep(&source.info(entry)) {
                    let text = source
                        .text(entry.head.provenance)
                        .expect("every stored record has a registered provenance text");
                    target.register_string(&text)?;
                    target.add(entry.head.clone(), entry.check, entry.blob.clone())?;
                }
            }
            target.reindex(true);
        }
        Ok(out)
    }

    /// Add a record, or replace the record at the same point and root sheets if the new
    /// one is more accurate (more verified digits, then smaller largest error).
    ///
    /// The record is validated first ([`validate_record`](super::validate_record)): a
    /// malformed record is an [`Error::InvalidInput`], an accuracy claim that its own
    /// error estimates contradict is an [`Error::Accuracy`].
    pub fn insert_record(&self, record: &BoundaryRecord) -> Result<InsertOutcome> {
        super::validate_record(record)?;
        let (payload, head) = codec::encode_record(record)?;
        let check = format::frame_check(FRAME_RECORD, &payload);
        let mut store = self.write(record.family);
        store.register_string(&record.provenance)?;
        let outcome = store.add(head, check, Blob::Memory(Arc::from(payload)))?;
        store.reindex(false);
        Ok(outcome)
    }

    fn decode(
        family: Family,
        items: Vec<(Blob, [u8; 16], Option<Arc<str>>)>,
    ) -> Result<Vec<Arc<BoundaryRecord>>> {
        items
            .into_iter()
            .map(|(blob, check, text)| {
                let payload = blob.fetch(&check)?;
                codec::decode_record(family, &payload, &|_| text.as_deref().map(str::to_owned))
                    .map(Arc::new)
            })
            .collect()
    }

    /// Up to `query.limit` records of `family` in the kinematic chamber of `target` that
    /// satisfy the conditions of `query`, nearest first.
    ///
    /// The distance is the Euclidean distance in `(s, t, b)`. Candidates are found with a
    /// double-precision k-d tree; the final order is decided with exact rational
    /// arithmetic, so the result equals an exhaustive exact search. Ties are broken in
    /// favour of more verified digits, then by the coordinates.
    pub fn nearest_query(
        &self,
        family: Family,
        target: &[Rational; 3],
        query: &Query,
    ) -> Result<Vec<Arc<BoundaryRecord>>> {
        self.nearest_ranked(family, target, &SourceQuery::from(query))
    }

    /// The metadata and exact squared distances of the records
    /// [`PointBank::nearest_query`] would return, without reading or decoding them.
    pub fn nearest_info(
        &self,
        family: Family,
        target: &[Rational; 3],
        query: &Query,
    ) -> Vec<(Rational, RecordInfo)> {
        self.nearest_ranked_info(family, target, &SourceQuery::from(query))
    }

    /// Up to `query.limit` records of `family` in the kinematic chamber of `target` that
    /// satisfy the conditions of `query`, in the order of [`SourceQuery::ranking`] (see
    /// [`Ranking`]). The order is decided in exact rational arithmetic and equals that
    /// of an exhaustive search.
    pub fn nearest_ranked(
        &self,
        family: Family,
        target: &[Rational; 3],
        query: &SourceQuery,
    ) -> Result<Vec<Arc<BoundaryRecord>>> {
        let items = {
            let store = self.read(family);
            store
                .search(target, query)
                .into_iter()
                .map(|(_, id)| {
                    let entry = &store.entries[id as usize];
                    (
                        entry.blob.clone(),
                        entry.check,
                        store.text(entry.head.provenance),
                    )
                })
                .collect()
        };
        Self::decode(family, items)
    }

    /// The metadata of the records [`PointBank::nearest_ranked`] would return, with their
    /// exact squared distances to `target` in `(s, t, b)`, without reading or decoding
    /// them.
    pub fn nearest_ranked_info(
        &self,
        family: Family,
        target: &[Rational; 3],
        query: &SourceQuery,
    ) -> Vec<(Rational, RecordInfo)> {
        let store = self.read(family);
        store
            .search(target, query)
            .into_iter()
            .map(|(distance, id)| (distance, store.info(&store.entries[id as usize])))
            .collect()
    }

    /// The record at exactly `point` on the given root sheets, if the bank has one.
    pub fn get(
        &self,
        family: Family,
        point: &[Rational; 3],
        root_sheets: &[bool],
    ) -> Result<Option<Arc<BoundaryRecord>>> {
        if root_sheets.len() != family.roots() {
            return Err(Error::InvalidInput(format!(
                "{} root sheets given for the {} family, which has {}",
                root_sheets.len(),
                family_name(family),
                family.roots()
            )));
        }
        let canonical = [
            codec::canonical_rational(&point[0]),
            codec::canonical_rational(&point[1]),
            codec::canonical_rational(&point[2]),
        ];
        let mut key = Vec::new();
        codec::put_identity(
            &mut key,
            family,
            &canonical,
            codec::sheets_mask(root_sheets),
        );
        let item = {
            let store = self.read(family);
            store.keys.get(&key).map(|&id| {
                let entry = &store.entries[id as usize];
                (
                    entry.blob.clone(),
                    entry.check,
                    store.text(entry.head.provenance),
                )
            })
        };
        match item {
            None => Ok(None),
            Some(item) => Ok(Self::decode(family, vec![item])?.pop()),
        }
    }

    /// The record described by `info` (as returned by [`PointBank::infos`] or
    /// [`PointBank::nearest_info`]), if it is still in the bank.
    pub fn record(&self, info: &RecordInfo) -> Result<Option<Arc<BoundaryRecord>>> {
        self.get(info.family, &info.point, &info.root_sheets)
    }

    /// Metadata of all records of `family`, ordered by point and root sheets.
    pub fn infos(&self, family: Family) -> Vec<RecordInfo> {
        let store = self.read(family);
        store
            .canonical_order()
            .into_iter()
            .map(|id| store.info(&store.entries[id as usize]))
            .collect()
    }

    /// Number of records of both families.
    pub fn total_len(&self) -> usize {
        FAMILIES
            .iter()
            .map(|&family| self.read(family).entries.len())
            .sum()
    }

    /// Counts of the records of `family` by boson mass ratio, chamber, accuracy,
    /// precision and provenance.
    pub fn stats(&self, family: Family) -> BankStats {
        let store = self.read(family);
        let mut stats = BankStats {
            family,
            records: store.entries.len(),
            stored_bytes: 0,
            on_disk: 0,
            by_b_and_chamber: BTreeMap::new(),
            by_verified_digits: BTreeMap::new(),
            by_bits: BTreeMap::new(),
            by_provenance: BTreeMap::new(),
        };
        let mut by_text: HashMap<u64, usize> = HashMap::new();
        for entry in &store.entries {
            stats.stored_bytes += entry.blob.length() as u64;
            if entry.blob.on_disk() {
                stats.on_disk += 1;
            }
            *stats
                .by_b_and_chamber
                .entry((entry.head.point[2].clone(), entry.chamber))
                .or_insert(0) += 1;
            *stats
                .by_verified_digits
                .entry(entry.head.verified_digits)
                .or_insert(0) += 1;
            *stats.by_bits.entry(entry.head.bits).or_insert(0) += 1;
            *by_text.entry(entry.head.provenance).or_insert(0) += 1;
        }
        for (hash, count) in by_text {
            let text = store.text(hash).map_or_else(String::new, |t| t.to_string());
            *stats.by_provenance.entry(text).or_insert(0) += count;
        }
        stats
    }

    /// An upper bound, tight to a few bytes, of the size of the file that
    /// [`PointBank::save`] writes for exactly the given records of one family: header,
    /// provenance texts, record frames, footer and trailer.
    pub fn file_size_estimate(infos: &[RecordInfo]) -> u64 {
        let mut total = HEADER_LEN + format::FOOTER_PREFIX + format::TRAILER_LEN + 2 * 10;
        let mut texts: Vec<&str> = infos.iter().map(|info| &*info.provenance).collect();
        texts.sort_unstable();
        texts.dedup();
        for text in texts {
            // The frame, its copy in the footer (hash, length, text) and the wider offset
            // gap of the record that follows the frame.
            total += FRAME_OVERHEAD + 2 * text.len() as u64 + 8 + 10 + 10;
        }
        total + infos.iter().map(Self::record_size_estimate).sum::<u64>()
    }

    /// The number of bytes one record adds to a bank file: its frame and its entry in
    /// the footer.
    pub fn record_size_estimate(info: &RecordInfo) -> u64 {
        let mut entry = Vec::new();
        codec::put_varint(&mut entry, 0);
        codec::put_varint(&mut entry, info.stored_bytes as u64);
        entry.extend_from_slice(&info.digest);
        codec::put_head(
            &mut entry,
            info.family,
            &RecordHead {
                point: info.point.clone(),
                sheets: codec::sheets_mask(&info.root_sheets),
                verified_digits: info.verified_digits,
                provenance: 0,
                bits: info.bits,
                max_error: info.max_error,
            },
        );
        FRAME_OVERHEAD + info.stored_bytes as u64 + entry.len() as u64
    }
}

/// The report of an empty file or buffer `label`: a bank without records.
fn empty_report(label: &Path, expected: Option<Family>, unlocked: Option<String>) -> LoadReport {
    LoadReport {
        path: label.to_owned(),
        family: expected.unwrap_or(Family::Planar),
        records_in_file: 0,
        added: 0,
        replaced: 0,
        kept: 0,
        file_bytes: 0,
        damage: Some(EMPTY_FILE.to_owned()),
        empty: true,
        unlocked,
    }
}

/// Prefix a cache error with the file or label it concerns.
fn with_label(label: &Path, error: Error) -> Error {
    match error {
        Error::Cache(message) => Error::Cache(format!("{}: {message}", label.display())),
        other => other,
    }
}

struct SnapshotItem {
    head: RecordHead,
    check: [u8; 16],
    blob: Blob,
    text: Arc<str>,
}

impl BoundarySource for PointBank {
    /// The `limit` records of the target's chamber ranked by mass ratio first
    /// ([`Ranking::MassRatioFirst`]): records with the target's exact `b` come before all
    /// others, then records with the nearest `b`; within one `b`, nearest in `(s, t)`.
    fn nearest(
        &self,
        family: Family,
        target: &[Rational; 3],
        limit: usize,
    ) -> Result<Vec<Arc<BoundaryRecord>>> {
        self.nearest_ranked(family, target, &SourceQuery::mass_ratio_first(limit))
    }

    fn insert(&self, record: BoundaryRecord) -> Result<()> {
        self.insert_record(&record).map(|_| ())
    }

    fn len(&self, family: Family) -> usize {
        self.read(family).entries.len()
    }
}
