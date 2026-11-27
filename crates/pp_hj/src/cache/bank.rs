//! The in-memory point bank and its persistence.

use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{File, OpenOptions};
use std::path::{Path, PathBuf};
use std::sync::{Arc, PoisonError, RwLock, RwLockReadGuard, RwLockWriteGuard};

use symbolica::domains::rational::Rational;

use super::codec::{self, RecordHead};
use super::format::{
    self, BankWriter, FRAME_OVERHEAD, FRAME_RECORD, FileIndex, HEADER_LEN, ScanEnd, ScannedFrame,
};
use super::kdtree::{Best, Candidate, KdTree, distance2};
use super::{Chamber, FAMILIES, family_index, family_name};
use crate::ew::{BoundaryRecord, BoundarySource, Family};
use crate::{Error, Result};

/// A file whose record payloads are read on demand.
struct Source {
    file: File,
    path: PathBuf,
}

/// Where the encoded bytes of a record live.
#[derive(Clone)]
enum Blob {
    Memory(Arc<[u8]>),
    File {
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
            Blob::File {
                source,
                offset,
                length,
            } => format::read_frame(&source.file, FRAME_RECORD, *offset, *length, check)
                .map(Arc::from)
                .map_err(|error| match error {
                    Error::Cache(message) => {
                        Error::Cache(format!("{}: {message}", source.path.display()))
                    }
                    other => other,
                }),
        }
    }

    fn length(&self) -> usize {
        match self {
            Blob::Memory(bytes) => bytes.len(),
            Blob::File { length, .. } => *length as usize,
        }
    }
}

struct Entry {
    head: RecordHead,
    coordinates: [f64; 3],
    chamber: Chamber,
    check: [u8; 16],
    blob: Blob,
}

/// The records of one chamber: a k-d tree over the first `indexed` ids and a short list
/// of more recent ids that is searched linearly until the tree is rebuilt.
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

struct Store {
    family: Family,
    entries: Vec<Entry>,
    keys: HashMap<Vec<u8>, u32>,
    chambers: HashMap<Chamber, ChamberIndex>,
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
        self.entries.push(Entry {
            head,
            coordinates,
            chamber,
            check,
            blob,
        });
        self.keys.insert(key, id);
        self.chambers.entry(chamber).or_default().ids.push(id);
        Ok(InsertOutcome::Added)
    }

    /// Rebuild the trees of chambers with pending members: all of them when `force` is
    /// set, otherwise those whose pending list has outgrown a quarter of the tree.
    fn reindex(&mut self, force: bool) {
        let entries = &self.entries;
        for index in self.chambers.values_mut() {
            let pending = index.pending();
            if pending > 0 && (force || pending > (index.indexed / 4).max(32)) {
                index.rebuild(entries);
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

    /// Ids of the up to `limit` accepted records nearest to `target` in its chamber, with
    /// exact squared distances, nearest first.
    fn search(&self, target: &[Rational; 3], query: &Query) -> Vec<(Rational, u32)> {
        if query.limit == 0 {
            return Vec::new();
        }
        let Some(index) = self.chambers.get(&Chamber::of(self.family, target)) else {
            return Vec::new();
        };
        let sheets = query.root_sheets.as_deref().map(codec::sheets_mask);
        let accept = |id: u32| {
            let head = &self.entries[id as usize].head;
            head.verified_digits >= query.min_verified_digits
                && sheets.is_none_or(|mask| mask == head.sheets)
                && (!query.same_b || head.point[2] == target[2])
        };
        let approximate = coordinates_of(target);
        let candidates: Vec<u32> = if approximate.iter().all(|x| x.is_finite()) {
            let mut best = Best::new(query.limit);
            index.tree.nearest(&approximate, &accept, &mut best);
            for &id in &index.ids[index.indexed..] {
                let d2 = distance2(&approximate, &self.entries[id as usize].coordinates);
                if d2 <= best.bound() && accept(id) {
                    best.offer(d2, id);
                }
            }
            if best.is_full() {
                // Double-precision distances carry a relative error of a few 1e-16 of
                // (|target| + distance). Widen the search so that every record that can
                // be among the exact `limit` nearest is ranked exactly.
                let worst = best.bound().sqrt();
                let norm = distance2(&approximate, &[0.0; 3]).sqrt();
                let radius = (worst + 2.0e-14 * (norm + worst)) * (1.0 + 1.0e-13);
                let radius2 = radius * radius;
                let mut inside: Vec<Candidate> = Vec::new();
                index
                    .tree
                    .within(&approximate, radius2, &accept, &mut inside);
                let mut ids: Vec<u32> = inside.into_iter().map(|c| c.id).collect();
                for &id in &index.ids[index.indexed..] {
                    if distance2(&approximate, &self.entries[id as usize].coordinates) <= radius2
                        && accept(id)
                    {
                        ids.push(id);
                    }
                }
                ids
            } else {
                best.into_vec().into_iter().map(|c| c.id).collect()
            }
        } else {
            index.ids.iter().copied().filter(|&id| accept(id)).collect()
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
        ranked.truncate(query.limit);
        ranked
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

/// Selection criteria of a nearest-neighbour query.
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

/// Result of [`PointBank::load`] and [`PointBank::recover`].
#[derive(Clone, Debug)]
pub struct LoadReport {
    /// The file that was read.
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
    /// For a recovered file: the reason why the scan stopped before the end of the file,
    /// if it did.
    pub damage: Option<String>,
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

    /// Merge the records of a sealed bank file into this bank.
    ///
    /// Only the table of contents is read (and verified against its digest); the file is
    /// kept open and the payload of a record is read and checked when the record is first
    /// needed. At equal points the more accurate record is kept. A file that is not a
    /// point bank, is damaged, has another schema version, or whose mathematical
    /// fingerprint differs from this build's is rejected with [`Error::Cache`].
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

    /// Load every `*.pphj` file of a directory, in the order of their names.
    pub fn load_dir(&self, directory: impl AsRef<Path>) -> Result<Vec<LoadReport>> {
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
        paths.iter().map(|path| self.load(path)).collect()
    }

    fn load_file(&self, path: &Path, expected: Option<Family>, eager: bool) -> Result<LoadReport> {
        let context = |error: Error| match error {
            Error::Cache(message) => Error::Cache(format!("{}: {message}", path.display())),
            other => other,
        };
        let file = File::open(path)?;
        let index = format::read_index(&file).map_err(context)?;
        if let Some(expected) = expected
            && expected != index.family
        {
            return Err(Error::Cache(format!(
                "{}: file holds {} records, expected a {} bank",
                path.display(),
                family_name(index.family),
                family_name(expected)
            )));
        }
        let file_bytes = file.metadata()?.len();
        let source = Arc::new(Source {
            file,
            path: path.to_owned(),
        });
        let mut blobs = Vec::with_capacity(index.records.len());
        for record in &index.records {
            let lazy = Blob::File {
                source: source.clone(),
                offset: record.offset,
                length: record.length,
            };
            blobs.push(if eager {
                let payload = lazy.fetch(&record.check)?;
                let head = codec::decode_head(index.family, &payload).map_err(context)?;
                if !codec::heads_equal(&head, &record.head) {
                    return Err(context(Error::Cache(
                        "footer entry disagrees with its record".into(),
                    )));
                }
                Blob::Memory(payload)
            } else {
                lazy
            });
        }
        let mut report = LoadReport {
            path: path.to_owned(),
            family: index.family,
            records_in_file: index.records.len(),
            added: 0,
            replaced: 0,
            kept: 0,
            file_bytes,
            damage: None,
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
    /// with a correct checksum up to the first damaged one is merged into this bank.
    /// [`LoadReport::damage`] says where and why the scan stopped early.
    pub fn recover(&self, path: impl AsRef<Path>) -> Result<LoadReport> {
        let path = path.as_ref();
        let file = File::open(path)?;
        let (_, family) = format::read_header(&file).map_err(|error| match error {
            Error::Cache(message) => Error::Cache(format!("{}: {message}", path.display())),
            other => other,
        })?;
        let file_bytes = file.metadata()?.len();
        let mut texts: Vec<String> = Vec::new();
        let mut records: Vec<(RecordHead, [u8; 16], Arc<[u8]>)> = Vec::new();
        let (_, end) = format::scan_frames(&file, family, file_bytes, &mut |frame| {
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

    /// Check a bank file completely: header, footer, the checksum of every frame, the
    /// agreement of the footer with the frames and, when `deep` is set, that every record
    /// decodes and that its accuracy claim holds
    /// ([`validate_record`](super::validate_record)). Any failure is an [`Error::Cache`].
    pub fn verify_file(path: impl AsRef<Path>, deep: bool) -> Result<VerifyReport> {
        let path = path.as_ref();
        let context = |error: Error| match error {
            Error::Cache(message) => Error::Cache(format!("{}: {message}", path.display())),
            Error::Accuracy(message) | Error::InvalidInput(message) => {
                Error::Cache(format!("{}: invalid record: {message}", path.display()))
            }
            other => other,
        };
        let file = File::open(path)?;
        let index: FileIndex = format::read_index(&file).map_err(context)?;
        let family = index.family;
        let mut texts: HashMap<u64, String> = HashMap::new();
        let mut text_order = Vec::new();
        let mut position = 0usize;
        let mut keys: HashSet<Vec<u8>> = HashSet::new();
        let (_, end) = format::scan_frames(&file, family, index.footer_offset, &mut |frame| {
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
        })
        .map_err(context)?;
        if let ScanEnd::Damaged { offset, reason } = end {
            return Err(context(Error::Cache(format!(
                "{reason} at offset {offset}"
            ))));
        }
        if position != index.records.len() || text_order != index.strings {
            return Err(context(Error::Cache(
                "footer lists frames that are not in the file".into(),
            )));
        }
        Ok(VerifyReport {
            family,
            record_frames: index.records.len(),
            live_records: keys.len(),
            provenance_texts: index.strings.len(),
            file_bytes: file.metadata()?.len(),
            deep,
        })
    }

    /// Write all records of `family` to `path` as a new sealed file, replacing any
    /// existing file atomically (the data is written to a temporary file in the same
    /// directory, synced and renamed).
    ///
    /// The output is deterministic: records are ordered by point and root sheets and
    /// provenance texts by first use, so two banks holding the same records produce
    /// byte-identical files irrespective of how they were filled.
    pub fn save(&self, family: Family, path: impl AsRef<Path>) -> Result<SaveReport> {
        let path = path.as_ref();
        let snapshot = self.snapshot(family);
        let temporary = temporary_path(path);
        let result = (|| -> Result<SaveReport> {
            let file = OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(&temporary)?;
            let mut writer = BankWriter::create(file, family)?;
            for item in &snapshot {
                writer.add_string(&item.text)?;
                writer.add_record(
                    &item.blob.fetch(&item.check)?,
                    item.head.clone(),
                    item.check,
                )?;
            }
            let records = writer.record_count();
            let (_, file_bytes) = writer.finish()?;
            std::fs::rename(&temporary, path)?;
            Ok(SaveReport {
                records,
                file_bytes,
            })
        })();
        if result.is_err() {
            // Best effort: the temporary file is useless after a failure.
            let _ = std::fs::remove_file(&temporary);
        }
        result
    }

    /// Append to the sealed file `path` every record of `family` that the file lacks or
    /// holds less accurately, creating the file if it does not exist. Existing frames are
    /// never rewritten, so the cost is proportional to the number of new records; a
    /// superseded record stays in the file as dead weight until the bank is rewritten
    /// with [`PointBank::save`].
    ///
    /// The file is locked exclusively for the duration of the call. If the process dies
    /// in the middle, the file is left without a footer and [`PointBank::recover`]
    /// retrieves every completely written record.
    pub fn append(&self, family: Family, path: impl AsRef<Path>) -> Result<AppendReport> {
        let path = path.as_ref();
        let snapshot = self.snapshot(family);
        let file = OpenOptions::new()
            .read(true)
            .write(true)
            .create(true)
            .truncate(false)
            .open(path)?;
        file.lock()?;
        let existing = if file.metadata()?.len() == 0 {
            None
        } else {
            let index = format::read_index(&file).map_err(|error| match error {
                Error::Cache(message) => Error::Cache(format!("{}: {message}", path.display())),
                other => other,
            })?;
            if index.family != family {
                return Err(Error::Cache(format!(
                    "{}: file holds {} records, cannot append {} records",
                    path.display(),
                    family_name(index.family),
                    family_name(family)
                )));
            }
            Some(index)
        };
        // The best record the file already has at each point.
        let mut present: HashMap<Vec<u8>, (RecordHead, [u8; 16])> = HashMap::new();
        for record in existing.iter().flat_map(|index| &index.records) {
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
        if let Some(index) = &existing
            && wanted.is_empty()
        {
            // Nothing to add: leave the sealed file untouched.
            let report = AppendReport {
                appended: 0,
                records_in_file: index.records.len(),
                file_bytes: file.metadata()?.len(),
            };
            file.unlock()?;
            return Ok(report);
        }
        // Read and check every payload once before the footer of the target is removed,
        // so that a damaged source cannot leave the target unsealed.
        for item in &wanted {
            item.blob.fetch(&item.check)?;
        }
        let mut writer = match existing {
            None => BankWriter::create(file, family)?,
            Some(index) => BankWriter::resume(file, index)?,
        };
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
        })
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

    /// The metadata and exact squared distances of the records
    /// [`PointBank::nearest_query`] would return, without reading or decoding them.
    pub fn nearest_info(
        &self,
        family: Family,
        target: &[Rational; 3],
        query: &Query,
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
            if matches!(entry.blob, Blob::File { .. }) {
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

struct SnapshotItem {
    head: RecordHead,
    check: [u8; 16],
    blob: Blob,
    text: Arc<str>,
}

fn temporary_path(path: &Path) -> PathBuf {
    let mut name = path
        .file_name()
        .map(|n| n.to_os_string())
        .unwrap_or_default();
    name.push(format!(".tmp-{}", std::process::id()));
    path.with_file_name(name)
}

impl BoundarySource for PointBank {
    fn nearest(
        &self,
        family: Family,
        target: &[Rational; 3],
        limit: usize,
    ) -> Result<Vec<Arc<BoundaryRecord>>> {
        self.nearest_query(family, target, &Query::nearest(limit))
    }

    fn insert(&self, record: BoundaryRecord) -> Result<()> {
        self.insert_record(&record).map(|_| ())
    }

    fn len(&self, family: Family) -> usize {
        self.read(family).entries.len()
    }
}
