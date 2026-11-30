//! File layout of a point bank: header, frames, footer. See `docs/cache-format.md`.

use std::collections::HashSet;
use std::fs::File;
use std::io::{BufWriter, Seek, SeekFrom, Write};

use super::codec::{self, Reader, RecordHead};
use super::{EPSILON_ORDERS, fingerprint};
use crate::ew::Family;
use crate::{Error, Result};

/// File name extension of point-bank files.
pub const FILE_EXTENSION: &str = "pphj";

/// Version of the on-disk schema written by this crate. Files of another version are
/// rejected.
pub const SCHEMA_VERSION: u32 = 1;

pub(crate) const MAGIC: &[u8; 8] = b"PPHJBANK";
pub(crate) const END_MAGIC: &[u8; 8] = b"PPHJEND\0";
pub(crate) const HEADER_LEN: u64 = 128;
pub(crate) const TRAILER_LEN: u64 = 48;
pub(crate) const FRAME_STRING: u8 = 0x01;
pub(crate) const FRAME_RECORD: u8 = 0x02;
pub(crate) const FRAME_FOOTER: u8 = 0xF0;
/// Bytes of a string or record frame besides its payload: kind, length, check.
pub(crate) const FRAME_OVERHEAD: u64 = 1 + 4 + 16;
/// Bytes of the footer frame before its payload: kind and 64-bit length.
pub(crate) const FOOTER_PREFIX: u64 = 1 + 8;
/// Largest payload of a string or record frame.
pub(crate) const MAX_FRAME_LEN: u32 = 1 << 28;

/// If the file at `path` is a point bank of a schema version other than
/// [`SCHEMA_VERSION`] (a QCD bank of schema version 2, [`super::v2`]), a description of it
/// (`None` for anything else, including files that cannot be read: those are left to the
/// loader's own errors).
pub fn other_schema(path: &std::path::Path) -> Option<String> {
    use std::io::Read;
    let mut head = [0u8; 14];
    let mut file = File::open(path).ok()?;
    file.read_exact(&mut head).ok()?;
    if &head[..8] != MAGIC {
        return None;
    }
    let version = u32::from_le_bytes(head[8..12].try_into().expect("four bytes"));
    if version == SCHEMA_VERSION {
        return None;
    }
    let family = (version == super::v2::SCHEMA_VERSION)
        .then(|| super::v2::Layout::for_code(u16::from_le_bytes([head[12], head[13]])).ok())
        .flatten()
        .map_or_else(String::new, |layout| format!(" of family {}", layout.name));
    Some(format!("a point bank of schema version {version}{family}"))
}

fn bad(what: impl AsRef<str>) -> Error {
    Error::Cache(format!("invalid point-bank file: {}", what.as_ref()))
}

fn family_code(family: Family) -> u8 {
    match family {
        Family::Planar => 1,
        Family::Nonplanar => 2,
    }
}

/// The 128-byte header of a bank of `family`.
pub(crate) fn header_bytes(family: Family) -> [u8; HEADER_LEN as usize] {
    let mut header = [0u8; HEADER_LEN as usize];
    header[0..8].copy_from_slice(MAGIC);
    header[8..12].copy_from_slice(&SCHEMA_VERSION.to_le_bytes());
    header[12] = family_code(family);
    header[13] = family.roots() as u8;
    header[14..16].copy_from_slice(&(family.dimension() as u16).to_le_bytes());
    header[16] = EPSILON_ORDERS as u8;
    let text = fingerprint(family).as_bytes();
    header[20..22].copy_from_slice(&(text.len() as u16).to_le_bytes());
    header[22..22 + text.len()].copy_from_slice(text);
    let digest = blake3::hash(&header[..96]);
    header[96..128].copy_from_slice(digest.as_bytes());
    header
}

/// Validate a header and return the family it declares.
pub(crate) fn parse_header(header: &[u8]) -> Result<Family> {
    if header.len() < HEADER_LEN as usize || &header[0..8] != MAGIC {
        return Err(bad("missing magic number (not a pp_hj point bank)"));
    }
    let version = u32::from_le_bytes(header[8..12].try_into().expect("four bytes"));
    if version != SCHEMA_VERSION {
        return Err(bad(format!(
            "schema version {version} is not supported (this build reads version {SCHEMA_VERSION})"
        )));
    }
    if blake3::hash(&header[..96]).as_bytes()[..] != header[96..128] {
        return Err(bad("header checksum mismatch"));
    }
    let family = match header[12] {
        1 => Family::Planar,
        2 => Family::Nonplanar,
        code => return Err(bad(format!("unknown family code {code}"))),
    };
    let dimension = u16::from_le_bytes([header[14], header[15]]) as usize;
    if header[13] as usize != family.roots()
        || dimension != family.dimension()
        || header[16] as usize != EPSILON_ORDERS
        || header[17] != 0
    {
        return Err(bad(format!(
            "shape ({} roots, {dimension} masters, {} epsilon orders, flags {}) does not match the {family:?} family",
            header[13], header[16], header[17]
        )));
    }
    let length = u16::from_le_bytes([header[20], header[21]]) as usize;
    if length > 74 {
        return Err(bad("fingerprint field too long"));
    }
    let stored = &header[22..22 + length];
    if stored != fingerprint(family).as_bytes() {
        return Err(bad(format!(
            "mathematical fingerprint {} does not match the {family:?} system of this build ({})",
            String::from_utf8_lossy(stored),
            fingerprint(family)
        )));
    }
    Ok(family)
}

/// Integrity check of a string or record frame: the first 16 bytes of the BLAKE3 hash of
/// the frame kind, the payload length and the payload. It also serves as the content
/// identity of a record.
pub(crate) fn frame_check(kind: u8, payload: &[u8]) -> [u8; 16] {
    let mut hasher = blake3::Hasher::new();
    hasher.update(&[kind]);
    hasher.update(&(payload.len() as u32).to_le_bytes());
    hasher.update(payload);
    hasher.finalize().as_bytes()[..16]
        .try_into()
        .expect("sixteen bytes")
}

/// Read exactly `buffer.len()` bytes at `offset` without moving a shared cursor.
fn file_read_exact_at(file: &File, buffer: &mut [u8], offset: u64) -> std::io::Result<()> {
    #[cfg(unix)]
    {
        std::os::unix::fs::FileExt::read_exact_at(file, buffer, offset)
    }
    #[cfg(windows)]
    {
        use std::os::windows::fs::FileExt;
        let mut done = 0usize;
        while done < buffer.len() {
            let read = file.seek_read(&mut buffer[done..], offset + done as u64)?;
            if read == 0 {
                return Err(std::io::ErrorKind::UnexpectedEof.into());
            }
            done += read;
        }
        Ok(())
    }
}

/// The error for a read that ran past the end of the bank: the file is shorter than its
/// own index says, i.e. it was truncated or damaged.
fn truncated(offset: u64, length: usize) -> Error {
    bad(format!(
        "unexpected end of data reading {length} bytes at offset {offset} (truncated file?)"
    ))
}

/// Random access to the bytes of a bank: an open file or a buffer in memory.
///
/// A read beyond the end is an [`Error::Cache`], never an [`Error::Io`]: it means that
/// the bank is shorter than its own index claims.
pub(crate) trait ByteSource: Send + Sync {
    /// Fill `buffer` with the bytes at `offset`.
    fn read_at(&self, buffer: &mut [u8], offset: u64) -> Result<()>;
    /// Total length in bytes.
    fn size(&self) -> Result<u64>;
}

impl ByteSource for File {
    fn read_at(&self, buffer: &mut [u8], offset: u64) -> Result<()> {
        file_read_exact_at(self, buffer, offset).map_err(|error| {
            if error.kind() == std::io::ErrorKind::UnexpectedEof {
                truncated(offset, buffer.len())
            } else {
                Error::Io(error)
            }
        })
    }

    fn size(&self) -> Result<u64> {
        Ok(self.metadata()?.len())
    }
}

/// A bank held in memory.
pub(crate) struct Bytes<'a>(pub &'a [u8]);

impl ByteSource for Bytes<'_> {
    fn read_at(&self, buffer: &mut [u8], offset: u64) -> Result<()> {
        let start = usize::try_from(offset).map_err(|_| truncated(offset, buffer.len()))?;
        let slice = start
            .checked_add(buffer.len())
            .and_then(|end| self.0.get(start..end))
            .ok_or_else(|| truncated(offset, buffer.len()))?;
        buffer.copy_from_slice(slice);
        Ok(())
    }

    fn size(&self) -> Result<u64> {
        Ok(self.0.len() as u64)
    }
}

/// One record frame as listed in the footer.
#[derive(Clone, Debug)]
pub(crate) struct IndexedRecord {
    /// Offset of the first byte (the kind) of the frame.
    pub offset: u64,
    /// Payload length.
    pub length: u32,
    pub check: [u8; 16],
    pub head: RecordHead,
}

/// The table of contents of a bank file.
#[derive(Clone, Debug)]
pub(crate) struct FileIndex {
    pub family: Family,
    /// Interned provenance texts in the order of their frames.
    pub strings: Vec<(u64, String)>,
    /// Record frames in file order.
    pub records: Vec<IndexedRecord>,
    /// Offset at which the footer frame starts (or where it would be written).
    pub footer_offset: u64,
}

/// Read and verify one string or record frame whose position is known.
pub(crate) fn read_frame(
    file: &dyn ByteSource,
    kind: u8,
    offset: u64,
    length: u32,
    check: &[u8; 16],
) -> Result<Vec<u8>> {
    let mut frame = vec![0u8; length as usize + FRAME_OVERHEAD as usize];
    file.read_at(&mut frame, offset)?;
    let stored_length = u32::from_le_bytes(frame[1..5].try_into().expect("four bytes"));
    let payload_end = 5 + length as usize;
    if frame[0] != kind || stored_length != length {
        return Err(bad(format!(
            "frame at offset {offset} does not match the index"
        )));
    }
    let actual = frame_check(kind, &frame[5..payload_end]);
    if actual != frame[payload_end..] || &actual != check {
        return Err(bad(format!(
            "checksum mismatch in the frame at offset {offset}"
        )));
    }
    frame.truncate(payload_end);
    frame.drain(..5);
    Ok(frame)
}

fn footer_payload(family: Family, strings: &[(u64, String)], records: &[IndexedRecord]) -> Vec<u8> {
    let mut out = Vec::with_capacity(64 + 128 * records.len());
    codec::put_varint(&mut out, strings.len() as u64);
    for (hash, text) in strings {
        out.extend_from_slice(&hash.to_le_bytes());
        codec::put_varint(&mut out, text.len() as u64);
        out.extend_from_slice(text.as_bytes());
    }
    codec::put_varint(&mut out, records.len() as u64);
    let mut previous_end = HEADER_LEN;
    for record in records {
        codec::put_varint(&mut out, record.offset - previous_end);
        codec::put_varint(&mut out, u64::from(record.length));
        out.extend_from_slice(&record.check);
        codec::put_head(&mut out, family, &record.head);
        previous_end = record.offset + FRAME_OVERHEAD + u64::from(record.length);
    }
    out
}

fn parse_footer(family: Family, payload: &[u8], footer_offset: u64) -> Result<FileIndex> {
    let mut reader = Reader::new(payload);
    let string_count = reader.varint()?;
    let mut strings = Vec::new();
    let mut seen = HashSet::new();
    for _ in 0..string_count {
        let hash = u64::from_le_bytes(reader.array()?);
        let length =
            usize::try_from(reader.varint()?).map_err(|_| bad("provenance text too long"))?;
        let text = std::str::from_utf8(reader.bytes(length)?)
            .map_err(|_| bad("provenance text is not valid UTF-8"))?;
        if codec::provenance_hash(text) != hash || !seen.insert(hash) {
            return Err(bad("provenance table is inconsistent"));
        }
        strings.push((hash, text.to_owned()));
    }
    let record_count = reader.varint()?;
    let mut records = Vec::new();
    let mut previous_end = HEADER_LEN;
    for _ in 0..record_count {
        let gap = reader.varint()?;
        let length = reader.varint_u32()?;
        let check: [u8; 16] = reader.array()?;
        let head = codec::read_head(&mut reader, family)?;
        let offset = previous_end
            .checked_add(gap)
            .ok_or_else(|| bad("record offset overflows"))?;
        let end = offset
            .checked_add(FRAME_OVERHEAD + u64::from(length))
            .ok_or_else(|| bad("record offset overflows"))?;
        if length > MAX_FRAME_LEN || end > footer_offset {
            return Err(bad("a record lies outside the frame area"));
        }
        if !seen.contains(&head.provenance) {
            return Err(bad("a record refers to an undefined provenance text"));
        }
        records.push(IndexedRecord {
            offset,
            length,
            check,
            head,
        });
        previous_end = end;
    }
    if !reader.is_finished() {
        return Err(bad("trailing bytes in the footer"));
    }
    Ok(FileIndex {
        family,
        strings,
        records,
        footer_offset,
    })
}

/// Read the header of `file` and return its family.
pub(crate) fn read_header(file: &dyn ByteSource) -> Result<([u8; HEADER_LEN as usize], Family)> {
    let length = file.size()?;
    if length == 0 {
        return Err(bad("file is empty (0 bytes)"));
    }
    if length < HEADER_LEN {
        return Err(bad("file is shorter than a header"));
    }
    let mut header = [0u8; HEADER_LEN as usize];
    file.read_at(&mut header, 0)?;
    let family = parse_header(&header)?;
    Ok((header, family))
}

/// Whether `file`, whose header is valid, ends with a trailer. A file without one was
/// not sealed: its writer was interrupted (or it was truncated), and its complete frames
/// can be recovered by a sequential scan ([`recover_index`]).
pub(crate) fn is_sealed(file: &dyn ByteSource) -> Result<bool> {
    let length = file.size()?;
    if length < HEADER_LEN + FOOTER_PREFIX + TRAILER_LEN {
        return Ok(false);
    }
    let mut magic = [0u8; 8];
    file.read_at(&mut magic, length - 8)?;
    Ok(&magic == END_MAGIC)
}

/// Read the table of contents of a sealed bank file: header, trailer and footer, all
/// verified. Record payloads are not read.
pub(crate) fn read_index(file: &dyn ByteSource) -> Result<FileIndex> {
    let (header, family) = read_header(file)?;
    let length = file.size()?;
    if length < HEADER_LEN + FOOTER_PREFIX + TRAILER_LEN {
        return Err(bad(
            "file has no footer (interrupted write?); `pp_hj_cache recover` can salvage its complete records",
        ));
    }
    let mut trailer = [0u8; TRAILER_LEN as usize];
    file.read_at(&mut trailer, length - TRAILER_LEN)?;
    if &trailer[40..48] != END_MAGIC {
        return Err(bad(
            "file does not end with a footer (interrupted write?); `pp_hj_cache recover` can salvage its complete records",
        ));
    }
    let footer_offset = u64::from_le_bytes(trailer[0..8].try_into().expect("eight bytes"));
    let payload_end = length - TRAILER_LEN;
    if footer_offset < HEADER_LEN
        || footer_offset
            .checked_add(FOOTER_PREFIX)
            .is_none_or(|start| start > payload_end)
    {
        return Err(bad("footer offset out of range"));
    }
    let mut prefix = [0u8; FOOTER_PREFIX as usize];
    file.read_at(&mut prefix, footer_offset)?;
    let payload_length = u64::from_le_bytes(prefix[1..9].try_into().expect("eight bytes"));
    if prefix[0] != FRAME_FOOTER
        || footer_offset
            .checked_add(FOOTER_PREFIX)
            .and_then(|start| start.checked_add(payload_length))
            != Some(payload_end)
    {
        return Err(bad("footer frame is inconsistent with the file length"));
    }
    let payload_length =
        usize::try_from(payload_length).map_err(|_| bad("footer too large for this platform"))?;
    let mut payload = vec![0u8; payload_length];
    file.read_at(&mut payload, footer_offset + FOOTER_PREFIX)?;
    let mut hasher = blake3::Hasher::new();
    hasher.update(&header);
    hasher.update(&payload);
    if hasher.finalize().as_bytes()[..] != trailer[8..40] {
        return Err(bad("footer digest mismatch"));
    }
    parse_footer(family, &payload, footer_offset)
}

/// One frame met while scanning a file sequentially.
pub(crate) enum ScannedFrame<'a> {
    /// A provenance text.
    Text { hash: u64, text: &'a str },
    /// A record frame with its decoded head.
    Record {
        offset: u64,
        check: [u8; 16],
        head: RecordHead,
        payload: &'a [u8],
    },
}

/// How a sequential scan ended.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum ScanEnd {
    /// The scan reached the requested end offset or a footer frame.
    Clean,
    /// The scan stopped at a truncated or damaged frame at this offset.
    Damaged { offset: u64, reason: String },
}

/// Scan the frames of `file` from the end of the header up to `end` (or to a footer frame
/// or the first damaged frame), verifying every checksum, and hand each frame to `visit`.
/// Returns the offset just after the last good frame and how the scan ended.
pub(crate) fn scan_frames(
    file: &dyn ByteSource,
    family: Family,
    end: u64,
    visit: &mut dyn FnMut(ScannedFrame<'_>) -> Result<()>,
) -> Result<(u64, ScanEnd)> {
    let mut position = HEADER_LEN;
    let mut payload = Vec::new();
    loop {
        if position >= end {
            return Ok((position, ScanEnd::Clean));
        }
        let damaged = |reason: &str| {
            Ok((
                position,
                ScanEnd::Damaged {
                    offset: position,
                    reason: reason.to_owned(),
                },
            ))
        };
        let mut prefix = [0u8; 5];
        if end - position < FRAME_OVERHEAD {
            let mut kind = [0u8; 1];
            file.read_at(&mut kind, position)?;
            if kind[0] == FRAME_FOOTER {
                return Ok((position, ScanEnd::Clean));
            }
            return damaged("truncated frame");
        }
        file.read_at(&mut prefix, position)?;
        let kind = prefix[0];
        if kind == FRAME_FOOTER {
            return Ok((position, ScanEnd::Clean));
        }
        if kind != FRAME_STRING && kind != FRAME_RECORD {
            return damaged("unknown frame kind");
        }
        let length = u32::from_le_bytes(prefix[1..5].try_into().expect("four bytes"));
        if length > MAX_FRAME_LEN || u64::from(length) + FRAME_OVERHEAD > end - position {
            return damaged("truncated frame");
        }
        payload.resize(length as usize + 16, 0);
        file.read_at(&mut payload, position + 5)?;
        let (body, stored) = payload.split_at(length as usize);
        let check = frame_check(kind, body);
        if check != stored {
            return damaged("frame checksum mismatch");
        }
        if kind == FRAME_STRING {
            let Ok(text) = std::str::from_utf8(body) else {
                return damaged("provenance text is not valid UTF-8");
            };
            visit(ScannedFrame::Text {
                hash: codec::provenance_hash(text),
                text,
            })?;
        } else {
            let head = codec::decode_head(family, body)?;
            visit(ScannedFrame::Record {
                offset: position,
                check,
                head,
                payload: body,
            })?;
        }
        position += FRAME_OVERHEAD + u64::from(length);
    }
}

/// The table of contents of an unsealed file, rebuilt by scanning its frames from the
/// start: every complete frame with a correct checksum up to the first damaged one (or a
/// footer frame). `footer_offset` of the result is the end of the last good frame, where
/// a writer that reseals the file continues. Records whose provenance text is missing
/// end the scan as damage, so the index is always self-consistent.
pub(crate) fn recover_index(file: &dyn ByteSource) -> Result<(FileIndex, ScanEnd)> {
    let (_, family) = read_header(file)?;
    let length = file.size()?;
    let mut strings: Vec<(u64, String)> = Vec::new();
    let mut known: HashSet<u64> = HashSet::new();
    let mut records: Vec<IndexedRecord> = Vec::new();
    let mut orphan: Option<u64> = None;
    let (mut end, mut how) = scan_frames(file, family, length, &mut |frame| {
        if orphan.is_some() {
            return Ok(());
        }
        match frame {
            ScannedFrame::Text { hash, text } => {
                if known.insert(hash) {
                    strings.push((hash, text.to_owned()));
                }
            }
            ScannedFrame::Record {
                offset,
                check,
                head,
                payload,
            } => {
                if !known.contains(&head.provenance) {
                    orphan = Some(offset);
                    return Ok(());
                }
                records.push(IndexedRecord {
                    offset,
                    length: payload.len() as u32,
                    check,
                    head,
                });
            }
        }
        Ok(())
    })?;
    if let Some(offset) = orphan {
        end = offset;
        how = ScanEnd::Damaged {
            offset,
            reason: "record precedes its provenance text".into(),
        };
    }
    Ok((
        FileIndex {
            family,
            strings,
            records,
            footer_offset: end,
        },
        how,
    ))
}

/// Sequential writer of a bank file: header, frames, then footer and trailer on
/// [`BankWriter::finish`].
pub(crate) struct BankWriter {
    out: BufWriter<File>,
    family: Family,
    header: [u8; HEADER_LEN as usize],
    position: u64,
    strings: Vec<(u64, String)>,
    known_strings: HashSet<u64>,
    records: Vec<IndexedRecord>,
}

impl BankWriter {
    /// Start a new file: `file` must be empty and writable.
    pub(crate) fn create(file: File, family: Family) -> Result<Self> {
        let header = header_bytes(family);
        let mut out = BufWriter::with_capacity(1 << 20, file);
        out.write_all(&header)?;
        Ok(BankWriter {
            out,
            family,
            header,
            position: HEADER_LEN,
            strings: Vec::new(),
            known_strings: HashSet::new(),
            records: Vec::new(),
        })
    }

    /// Continue a sealed file whose table of contents is `index`: the footer is removed
    /// and new frames are written in its place.
    pub(crate) fn resume(mut file: File, index: FileIndex) -> Result<Self> {
        file.set_len(index.footer_offset)?;
        file.seek(SeekFrom::Start(index.footer_offset))?;
        let known_strings = index.strings.iter().map(|(hash, _)| *hash).collect();
        Ok(BankWriter {
            out: BufWriter::with_capacity(1 << 20, file),
            family: index.family,
            header: header_bytes(index.family),
            position: index.footer_offset,
            strings: index.strings,
            known_strings,
            records: index.records,
        })
    }

    fn frame(&mut self, kind: u8, payload: &[u8], check: &[u8; 16]) -> Result<u64> {
        if payload.len() > MAX_FRAME_LEN as usize {
            return Err(Error::InvalidInput(
                "a frame payload exceeds the format limit".into(),
            ));
        }
        let offset = self.position;
        self.out.write_all(&[kind])?;
        self.out.write_all(&(payload.len() as u32).to_le_bytes())?;
        self.out.write_all(payload)?;
        self.out.write_all(check)?;
        self.position += FRAME_OVERHEAD + payload.len() as u64;
        Ok(offset)
    }

    /// Define a provenance text unless the file already has it.
    pub(crate) fn add_string(&mut self, text: &str) -> Result<u64> {
        let hash = codec::provenance_hash(text);
        if self.known_strings.insert(hash) {
            let check = frame_check(FRAME_STRING, text.as_bytes());
            self.frame(FRAME_STRING, text.as_bytes(), &check)?;
            self.strings.push((hash, text.to_owned()));
        }
        Ok(hash)
    }

    /// Append a record frame. The provenance text of the record must have been added.
    pub(crate) fn add_record(
        &mut self,
        payload: &[u8],
        head: RecordHead,
        check: [u8; 16],
    ) -> Result<()> {
        if !self.known_strings.contains(&head.provenance) {
            return Err(Error::Cache(
                "a record was written before its provenance text".into(),
            ));
        }
        let offset = self.frame(FRAME_RECORD, payload, &check)?;
        self.records.push(IndexedRecord {
            offset,
            length: payload.len() as u32,
            check,
            head,
        });
        Ok(())
    }

    /// Number of record frames written or inherited so far.
    pub(crate) fn record_count(&self) -> usize {
        self.records.len()
    }

    /// Write footer and trailer, flush and sync. Returns the file and its length.
    pub(crate) fn finish(mut self) -> Result<(File, u64)> {
        let payload = footer_payload(self.family, &self.strings, &self.records);
        let footer_offset = self.position;
        self.out.write_all(&[FRAME_FOOTER])?;
        self.out.write_all(&(payload.len() as u64).to_le_bytes())?;
        self.out.write_all(&payload)?;
        let mut hasher = blake3::Hasher::new();
        hasher.update(&self.header);
        hasher.update(&payload);
        self.out.write_all(&footer_offset.to_le_bytes())?;
        self.out.write_all(hasher.finalize().as_bytes())?;
        self.out.write_all(END_MAGIC)?;
        let length = footer_offset + FOOTER_PREFIX + payload.len() as u64 + TRAILER_LEN;
        let file = self
            .out
            .into_inner()
            .map_err(|error| Error::Io(error.into_error()))?;
        file.sync_all()?;
        Ok((file, length))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn header_round_trips_and_detects_damage() {
        for family in [Family::Planar, Family::Nonplanar] {
            let header = header_bytes(family);
            assert_eq!(parse_header(&header).unwrap(), family);
            for position in [0usize, 9, 12, 14, 30, 100] {
                let mut damaged = header;
                damaged[position] ^= 0x40;
                assert!(matches!(parse_header(&damaged), Err(Error::Cache(_))));
            }
        }
        // A planar header that carries the non-planar fingerprint, with a valid checksum.
        let mut mixed = header_bytes(Family::Planar);
        let other = fingerprint(Family::Nonplanar).as_bytes();
        mixed[22..22 + other.len()].copy_from_slice(other);
        let digest = blake3::hash(&mixed[..96]);
        mixed[96..128].copy_from_slice(digest.as_bytes());
        assert!(matches!(parse_header(&mixed), Err(Error::Cache(_))));
    }
}
