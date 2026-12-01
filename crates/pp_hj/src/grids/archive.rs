//! The archives of the grid: streaming extraction (zstd, then tar, every file hashed as it
//! is written) and deterministic writing (sorted entries, fixed time, owner and mode,
//! multithreaded zstd).

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read};
use std::path::{Component, Path, PathBuf};

use super::layout::{Admission, EntryKind};
use super::{ARCHIVE_MTIME, HashingWriter, check_relative};
use crate::{Error, Result};

/// The largest zstd window accepted when reading: 128 MiB, the window of the official archive
/// and of the archives `pack` writes.
const WINDOW_LOG_MAX: u32 = 27;

/// The text of the I/O error by which a cancelled read or write stops (an `Other` error,
/// which `io::copy` does not retry as it retries `Interrupted`).
const CANCELLED: &str = "pp_hj: cancelled";

/// Whether an I/O error is the cancellation of [`Watched`].
fn is_cancelled(error: &std::io::Error) -> bool {
    error.kind() == std::io::ErrorKind::Other && error.to_string() == CANCELLED
}

/// A reader that counts bytes for the progress monitor and stops when it is cancelled.
struct Watched<R> {
    inner: R,
    since: u64,
}

impl<R: Read> Read for Watched<R> {
    fn read(&mut self, buffer: &mut [u8]) -> std::io::Result<usize> {
        if crate::progress::cancelled() {
            return Err(std::io::Error::other(CANCELLED));
        }
        let n = self.inner.read(buffer)?;
        self.since += n as u64;
        if self.since >= 1 << 22 {
            let done = std::mem::take(&mut self.since);
            crate::progress::report(|m| m.bytes_done(done));
        }
        Ok(n)
    }
}

/// What [`extract`] wrote.
pub(crate) struct Extracted {
    /// The archive's top directory.
    pub top: String,
    /// Every regular file, relative to the top directory, with its size and SHA-256.
    pub files: BTreeMap<String, (u64, String)>,
}

/// The error of a cancelled extraction, or the archive's damage.
fn read_error(archive: &Path, error: std::io::Error) -> Error {
    if crate::progress::cancelled() || is_cancelled(&error) {
        Error::Cancelled(format!("the extraction of {} was interrupted", archive.display()))
    } else {
        Error::Cache(format!(
            "{} is damaged or truncated: {error} (nothing was installed; download it again)",
            archive.display()
        ))
    }
}

/// Extract the `.tar.zst` `archive` into `staging` (which must be empty or absent),
/// stripping its single top directory and hashing every file as it is written.
///
/// Every entry passes [`Admission`] before anything of it is written: the layout of a grid
/// (directories `qcd`, `grown`, `grown/qcd`; its banks and metadata files), no name that
/// differs from another only in case, at most [`super::layout::MAX_ENTRIES`] entries, a size
/// within its kind's limit and the total within [`super::layout::MAX_TOTAL_BYTES`], and, once
/// read, the files and sizes of `SHA256SUMS` and `PP_HJ_GRID.json`. Links, devices, absolute
/// paths, dot components and anything outside one plain top directory are refused.
pub(crate) fn extract(archive: &Path, staging: &Path) -> Result<Extracted> {
    std::fs::create_dir_all(staging)?;
    let file = File::open(archive)?;
    let watched = Watched { inner: file, since: 0 };
    let mut decoder = zstd::stream::read::Decoder::new(watched).map_err(|e| read_error(archive, e))?;
    decoder.window_log_max(WINDOW_LOG_MAX).map_err(|e| read_error(archive, e))?;
    let mut tar = tar::Archive::new(decoder);
    let mut admission = Admission::default();
    let mut top: Option<String> = None;
    let mut files = BTreeMap::new();
    for entry in tar.entries().map_err(|e| read_error(archive, e))? {
        let mut entry = entry.map_err(|e| read_error(archive, e))?;
        let path = entry.path().map_err(|e| read_error(archive, e))?.into_owned();
        let mut parts = Vec::new();
        for component in path.components() {
            match component {
                Component::Normal(part) => parts.push(
                    part.to_str()
                        .ok_or_else(|| Error::Cache(format!("{}: an entry name is not UTF-8", archive.display())))?
                        .to_owned(),
                ),
                _ => {
                    return Err(Error::Cache(format!(
                        "{}: the entry {:?} is not a plain relative path; refused",
                        archive.display(),
                        path.display().to_string()
                    )));
                }
            }
        }
        let Some((first, rest)) = parts.split_first() else {
            continue;
        };
        match &top {
            None => {
                check_relative(first)?;
                if first.len() > 64 {
                    return Err(Error::Cache(format!("{}: the top directory's name is too long", archive.display())));
                }
                top = Some(first.clone());
            }
            Some(known) if known != first => {
                return Err(Error::Cache(format!(
                    "{}: entries under two top directories ({known:?} and {first:?}); refused",
                    archive.display()
                )));
            }
            Some(_) => {}
        }
        let kind = entry.header().entry_type();
        if rest.is_empty() {
            if !kind.is_dir() {
                return Err(Error::Cache(format!("{}: the top entry {first:?} is not a directory", archive.display())));
            }
            continue;
        }
        let relative = rest.join("/");
        let size = entry.header().size().map_err(|e| read_error(archive, e))?;
        if kind.is_dir() {
            admission.admit(&relative, EntryKind::Directory, 0)?;
            std::fs::create_dir_all(staging.join(&relative))?;
            continue;
        }
        if !kind.is_file() {
            return Err(Error::Cache(format!(
                "{}: the entry {relative:?} is not a regular file or directory (links and devices are refused)",
                archive.display()
            )));
        }
        admission.admit(&relative, EntryKind::File, size)?;
        let target = staging.join(&relative);
        if let Some(parent) = target.parent() {
            std::fs::create_dir_all(parent)?;
        }
        let out = File::create(&target)?;
        let mut writer = HashingWriter::new(BufWriter::with_capacity(1 << 22, out));
        let copied = std::io::copy(&mut (&mut entry).take(size), &mut writer).map_err(|e| read_error(archive, e))?;
        if copied != size {
            return Err(read_error(archive, std::io::Error::new(std::io::ErrorKind::UnexpectedEof, "an entry is cut short")));
        }
        let (sum, bytes, inner) = writer.finish();
        let out = inner.into_inner().map_err(|e| Error::Io(e.into_error()))?;
        out.sync_all()?;
        files.insert(relative.clone(), (bytes, sum));
        admission.learn(&relative, &target)?;
    }
    let top = top.ok_or_else(|| Error::Cache(format!("{}: the archive is empty", archive.display())))?;
    Ok(Extracted { top, files })
}

/// The content of one entry of an archive to write.
pub(crate) enum Content {
    /// A file on disk.
    File(PathBuf),
    /// Bytes in memory.
    Bytes(Vec<u8>),
}

/// Options of [`write`].
pub(crate) struct WriteOptions {
    /// zstd level.
    pub level: i32,
    /// zstd worker threads (at least 1).
    pub threads: u32,
}

/// A header of the archives: GNU format, owner 0:0 without names, the fixed time.
fn header(name: &str, size: u64, directory: bool) -> Result<tar::Header> {
    let mut header = tar::Header::new_gnu();
    let bytes = name.as_bytes();
    let slot = &mut header.as_old_mut().name;
    if bytes.len() >= slot.len() {
        return Err(Error::InvalidInput(format!("the archive path {name} is too long (99 bytes at most)")));
    }
    slot[..bytes.len()].copy_from_slice(bytes);
    header.set_mode(if directory { 0o755 } else { 0o644 });
    header.set_uid(0);
    header.set_gid(0);
    header.set_mtime(ARCHIVE_MTIME);
    header.set_size(size);
    header.set_entry_type(if directory { tar::EntryType::Directory } else { tar::EntryType::Regular });
    header.set_cksum();
    Ok(header)
}

/// Write the `.tar.zst` `output` (through a temporary file renamed into place) holding
/// `entries` (paths relative to the top directory `top`) and every directory above them,
/// sorted by path, each with the fixed time, owner `0:0` and mode `0644`/`0755`, compressed
/// with zstd (multithreaded, long window, with a checksum). Returns the size and SHA-256.
pub(crate) fn write(output: &Path, top: &str, entries: BTreeMap<String, Content>, options: &WriteOptions) -> Result<(u64, String)> {
    check_relative(top)?;
    let mut names: BTreeMap<String, Option<&Content>> = BTreeMap::new();
    names.insert(format!("{top}/"), None);
    for (path, content) in &entries {
        check_relative(path)?;
        let mut prefix = String::new();
        let parts: Vec<&str> = path.split('/').collect();
        for part in &parts[..parts.len() - 1] {
            prefix.push_str(part);
            prefix.push('/');
            names.insert(format!("{top}/{prefix}"), None);
        }
        names.insert(format!("{top}/{path}"), Some(content));
    }
    let temporary = output.with_file_name(format!(
        ".{}.tmp-{}",
        output.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default(),
        super::unique()
    ));
    let result = (|| -> Result<(u64, String)> {
        let file = File::create(&temporary)?;
        let hashing = HashingWriter::new(BufWriter::with_capacity(1 << 22, file));
        let mut encoder = zstd::stream::write::Encoder::new(hashing, options.level)?;
        encoder.include_checksum(true)?;
        encoder.include_contentsize(false)?;
        encoder.set_parameter(zstd::zstd_safe::CParameter::WindowLog(27))?;
        encoder.set_parameter(zstd::zstd_safe::CParameter::EnableLongDistanceMatching(true))?;
        encoder.multithread(options.threads.max(1))?;
        let mut builder = tar::Builder::new(encoder);
        builder.mode(tar::HeaderMode::Deterministic);
        for (name, content) in &names {
            crate::progress::check()?;
            match content {
                None => {
                    let header = header(name, 0, true)?;
                    builder.append(&header, std::io::empty())?;
                }
                Some(Content::Bytes(bytes)) => {
                    let header = header(name, bytes.len() as u64, false)?;
                    builder.append(&header, &bytes[..])?;
                }
                Some(Content::File(path)) => {
                    let size = std::fs::metadata(path)?.len();
                    let header = header(name, size, false)?;
                    let reader = Watched { inner: BufReader::with_capacity(1 << 22, File::open(path)?), since: 0 };
                    builder.append(&header, reader.take(size)).map_err(|e| {
                        if crate::progress::cancelled() || is_cancelled(&e) {
                            Error::Cancelled("packing was interrupted".into())
                        } else {
                            Error::Io(e)
                        }
                    })?;
                }
            }
        }
        let encoder = builder.into_inner()?;
        let hashing = encoder.finish()?;
        let (sum, bytes, writer) = hashing.finish();
        let file = writer.into_inner().map_err(|e| Error::Io(e.into_error()))?;
        file.sync_all()?;
        Ok((bytes, sum))
    })();
    match result {
        Ok(done) => {
            std::fs::rename(&temporary, output)?;
            Ok(done)
        }
        Err(error) => {
            let _ = std::fs::remove_file(&temporary);
            Err(error)
        }
    }
}

/// Flush and sync a directory entry's parent after renames (best effort).
pub(crate) fn sync_directory(directory: &Path) {
    if let Ok(handle) = File::open(directory) {
        let _ = handle.sync_all();
    }
}

