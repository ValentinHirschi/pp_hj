//! Manifests of downloadable bank files, such as the full grid (the complete converted
//! boundary grid of the old implementation, `data/cache/GRID_MANIFEST.json`), and their
//! verification.
//!
//! A bank that is too large for the repository is hosted as a gzip-compressed file. Its
//! manifest entry states, for the compressed and the uncompressed file, the name, size and
//! SHA-256 checksum, and for the bank its family, mathematical fingerprint, schema
//! version, record counts per boson, verified digits and provenance, plus a free-form
//! description of how it was produced. [`verify_download`] checks a downloaded file
//! (compressed or not) against the manifest; [`unpack`] decompresses a verified download
//! into place.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufReader, Read, Write};
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use super::grid::boson_of;
use super::{FAMILIES, PointBank, SCHEMA_VERSION, family_name, fingerprint, format_rational};
use crate::{Error, Result};

/// Schema tag of a download manifest.
pub const MANIFEST_SCHEMA: &str = "pp_hj-bank-download-manifest-v1";

/// The only compression of hosted files: gzip (RFC 1952), produced with `gzip -9 -n`.
pub const COMPRESSION: &str = "gzip";

/// A manifest of downloadable bank files.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DownloadManifest {
    /// [`MANIFEST_SCHEMA`].
    pub schema: String,
    /// Schema version of the bank files ([`SCHEMA_VERSION`]).
    pub format_version: u32,
    /// What the files are.
    pub description: String,
    /// Compression of the hosted files ([`COMPRESSION`]).
    pub compression: String,
    /// One entry per bank file.
    pub files: Vec<ManifestEntry>,
}

/// One downloadable bank file.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ManifestEntry {
    /// File name of the bank, e.g. `planar-full.pphj`.
    pub name: String,
    /// Size of the bank in bytes.
    pub bytes: u64,
    /// SHA-256 of the bank, lower-case hexadecimal.
    pub sha256: String,
    /// File name of the hosted, compressed file, e.g. `planar-full.pphj.gz`.
    pub compressed_name: String,
    /// Size of the compressed file in bytes.
    pub compressed_bytes: u64,
    /// SHA-256 of the compressed file.
    pub compressed_sha256: String,
    /// `planar` or `nonplanar`.
    pub family: String,
    /// Mathematical fingerprint of the family's canonical system.
    pub fingerprint: String,
    /// Schema version of the bank file.
    pub schema_version: u32,
    /// Records (distinct points and root sheets).
    pub records: usize,
    /// Record frames in the file (more than `records` if the file holds superseded ones).
    pub record_frames: usize,
    /// Records per boson: `W` and `Z` for the mass ratios of the old grid, otherwise
    /// `b=<ratio>`.
    pub records_by_boson: BTreeMap<String, usize>,
    /// Records per number of verified digits.
    pub records_by_verified_digits: BTreeMap<String, usize>,
    /// Records per provenance text.
    pub provenance: BTreeMap<String, usize>,
    /// How the bank was produced (tool, inputs, parameters, statistics).
    pub conversion: serde_json::Value,
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|byte| format!("{byte:02x}")).collect()
}

/// Size and SHA-256 of everything `reader` yields.
fn digest_reader(mut reader: impl Read) -> Result<(u64, String)> {
    let mut hasher = Sha256::new();
    let mut buffer = vec![0u8; 1 << 20];
    let mut total = 0u64;
    loop {
        let read = reader.read(&mut buffer)?;
        if read == 0 {
            break;
        }
        hasher.update(&buffer[..read]);
        total += read as u64;
    }
    Ok((total, hex(&hasher.finalize())))
}

/// Size and SHA-256 of a file.
pub fn file_digest(path: impl AsRef<Path>) -> Result<(u64, String)> {
    digest_reader(BufReader::new(File::open(path.as_ref())?))
}

/// Size and SHA-256 of the decompressed content of a gzip file.
pub fn gzip_content_digest(path: impl AsRef<Path>) -> Result<(u64, String)> {
    let path = path.as_ref();
    digest_reader(flate2::read::GzDecoder::new(BufReader::new(File::open(
        path,
    )?)))
    .map_err(|error| match error {
        Error::Io(error) => Error::Cache(format!(
            "{}: not a valid gzip file: {error}",
            path.display()
        )),
        other => other,
    })
}

fn file_name(path: &Path) -> Result<String> {
    path.file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .ok_or_else(|| Error::InvalidInput(format!("{} has no file name", path.display())))
}

/// The manifest entry of the bank file `bank` and its gzip-compressed copy `compressed`.
///
/// The bank is verified completely ([`PointBank::verify_file`] with `deep`), and the
/// decompressed content of `compressed` must equal it byte for byte.
pub fn describe(
    bank: impl AsRef<Path>,
    compressed: impl AsRef<Path>,
    conversion: serde_json::Value,
) -> Result<ManifestEntry> {
    let (bank, compressed) = (bank.as_ref(), compressed.as_ref());
    let verified = PointBank::verify_file(bank, true)?;
    let (bytes, sha256) = file_digest(bank)?;
    let (compressed_bytes, compressed_sha256) = file_digest(compressed)?;
    let (unpacked_bytes, unpacked_sha256) = gzip_content_digest(compressed)?;
    if (unpacked_bytes, &unpacked_sha256) != (bytes, &sha256) {
        return Err(Error::Cache(format!(
            "{} does not decompress to {}",
            compressed.display(),
            bank.display()
        )));
    }
    let loaded = PointBank::new();
    let report = loaded.load_family(bank, verified.family)?;
    let stats = loaded.stats(verified.family);
    let mut records_by_boson = BTreeMap::new();
    for (b, count) in stats.by_b() {
        let key = boson_of(&b).map_or_else(|| format!("b={}", format_rational(&b)), str::to_owned);
        *records_by_boson.entry(key).or_insert(0) += count;
    }
    Ok(ManifestEntry {
        name: file_name(bank)?,
        bytes,
        sha256,
        compressed_name: file_name(compressed)?,
        compressed_bytes,
        compressed_sha256,
        family: family_name(verified.family).to_owned(),
        fingerprint: fingerprint(verified.family).to_owned(),
        schema_version: SCHEMA_VERSION,
        records: stats.records,
        record_frames: report.records_in_file,
        records_by_boson,
        records_by_verified_digits: stats
            .by_verified_digits
            .iter()
            .map(|(digits, count)| (digits.to_string(), *count))
            .collect(),
        provenance: stats.by_provenance,
        conversion,
    })
}

/// Check that `name` is a plain file name: not empty, without a path separator (`/`, or
/// `\` on any platform), not `.` or `..`, not absolute and without a drive prefix. A
/// manifest entry names files that [`unpack`] creates inside its output directory, so
/// anything else could make it write elsewhere.
pub fn check_entry_name(name: &str) -> Result<()> {
    let mut components = Path::new(name).components();
    let plain = !name.is_empty()
        && !name.contains(['/', '\\', '\0'])
        && matches!(
            (components.next(), components.next()),
            (Some(std::path::Component::Normal(only)), None) if only == name
        );
    if plain {
        Ok(())
    } else {
        Err(Error::Cache(format!(
            "manifest entry name '{name}' is not a plain file name"
        )))
    }
}

/// Read and check a manifest: schema, format version and compression must be the ones
/// this build understands, every entry's fingerprint must be this build's for its
/// family, and the names of every entry must be plain file names
/// ([`check_entry_name`]).
pub fn read_manifest(path: impl AsRef<Path>) -> Result<DownloadManifest> {
    let path = path.as_ref();
    let text = std::fs::read_to_string(path)?;
    let manifest: DownloadManifest = serde_json::from_str(&text).map_err(|error| {
        Error::Cache(format!("{}: malformed manifest: {error}", path.display()))
    })?;
    if manifest.schema != MANIFEST_SCHEMA {
        return Err(Error::Cache(format!(
            "{}: unsupported manifest schema '{}'",
            path.display(),
            manifest.schema
        )));
    }
    if manifest.format_version != SCHEMA_VERSION || manifest.compression != COMPRESSION {
        return Err(Error::Cache(format!(
            "{}: manifest for bank format {} with {} compression; this build reads format {SCHEMA_VERSION} with {COMPRESSION}",
            path.display(),
            manifest.format_version,
            manifest.compression
        )));
    }
    for entry in &manifest.files {
        for name in [&entry.name, &entry.compressed_name] {
            check_entry_name(name)
                .map_err(|error| Error::Cache(format!("{}: {error}", path.display())))?;
        }
        let family = FAMILIES
            .into_iter()
            .find(|&family| family_name(family) == entry.family)
            .ok_or_else(|| {
                Error::Cache(format!(
                    "{}: entry {} has unknown family '{}'",
                    path.display(),
                    entry.name,
                    entry.family
                ))
            })?;
        if entry.fingerprint != fingerprint(family) {
            return Err(Error::Cache(format!(
                "{}: {} was made for another {} system (fingerprint {}, this build {})",
                path.display(),
                entry.name,
                entry.family,
                entry.fingerprint,
                fingerprint(family)
            )));
        }
    }
    Ok(manifest)
}

/// Write `manifest` as pretty-printed JSON with a final line break.
pub fn write_manifest(path: impl AsRef<Path>, manifest: &DownloadManifest) -> Result<()> {
    let mut text = serde_json::to_string_pretty(manifest)
        .map_err(|error| Error::Io(std::io::Error::other(error)))?;
    text.push('\n');
    std::fs::write(path, text)?;
    Ok(())
}

/// Which file of a manifest entry a downloaded file is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DownloadKind {
    /// The hosted, gzip-compressed file.
    Compressed,
    /// The bank itself.
    Bank,
}

/// The outcome of a successful [`verify_download`].
#[derive(Clone, Debug)]
pub struct VerifiedDownload {
    /// The file that was checked.
    pub path: PathBuf,
    /// The manifest entry it matched.
    pub entry: String,
    /// Compressed file or bank.
    pub kind: DownloadKind,
    /// What was checked, in words.
    pub checks: Vec<String>,
}

/// Check the downloaded file `path` against `manifest`. The file is matched by its name
/// (the bank's name or the compressed name of an entry) and must have the listed size
/// and SHA-256.
///
/// A compressed file is decompressed in memory, and the result must have the bank's size
/// and checksum. A bank is also verified as a bank ([`PointBank::verify_file`], with
/// `deep` decoding every record), and its family, fingerprint and record counts per
/// boson must be those of the manifest. Any mismatch is an [`Error::Cache`].
pub fn verify_download(
    manifest: &DownloadManifest,
    path: impl AsRef<Path>,
    deep: bool,
) -> Result<VerifiedDownload> {
    let path = path.as_ref();
    let name = file_name(path)?;
    let (entry, kind) = manifest
        .files
        .iter()
        .find_map(|entry| {
            if entry.name == name {
                Some((entry, DownloadKind::Bank))
            } else if entry.compressed_name == name {
                Some((entry, DownloadKind::Compressed))
            } else {
                None
            }
        })
        .ok_or_else(|| {
            Error::Cache(format!(
                "{}: the manifest lists no file named {name}",
                path.display()
            ))
        })?;
    let mismatch = |what: &str, expected: &dyn std::fmt::Display, found: &dyn std::fmt::Display| {
        Error::Cache(format!(
            "{}: {what} is {found}, the manifest says {expected}",
            path.display()
        ))
    };
    let mut checks = Vec::new();
    let (bytes, sha256) = file_digest(path)?;
    let (expected_bytes, expected_sha256) = match kind {
        DownloadKind::Compressed => (entry.compressed_bytes, &entry.compressed_sha256),
        DownloadKind::Bank => (entry.bytes, &entry.sha256),
    };
    if bytes != expected_bytes {
        return Err(mismatch("the size", &expected_bytes, &bytes));
    }
    if &sha256 != expected_sha256 {
        return Err(mismatch("the SHA-256", expected_sha256, &sha256));
    }
    checks.push(format!("size {bytes} bytes and SHA-256 {sha256}"));
    match kind {
        DownloadKind::Compressed => {
            let (unpacked_bytes, unpacked_sha256) = gzip_content_digest(path)?;
            if unpacked_bytes != entry.bytes || unpacked_sha256 != entry.sha256 {
                return Err(Error::Cache(format!(
                    "{}: decompresses to {unpacked_bytes} bytes with SHA-256 {unpacked_sha256}, the manifest says {} bytes with {}",
                    path.display(),
                    entry.bytes,
                    entry.sha256
                )));
            }
            checks.push(format!(
                "decompresses to {} ({unpacked_bytes} bytes, SHA-256 {unpacked_sha256})",
                entry.name
            ));
        }
        DownloadKind::Bank => {
            let verified = PointBank::verify_file(path, deep)?;
            if family_name(verified.family) != entry.family {
                return Err(mismatch(
                    "the family",
                    &entry.family,
                    &family_name(verified.family),
                ));
            }
            if verified.record_frames != entry.record_frames
                || verified.live_records != entry.records
            {
                return Err(mismatch(
                    "the number of records",
                    &entry.records,
                    &verified.live_records,
                ));
            }
            let loaded = PointBank::new();
            loaded.load_family(path, verified.family)?;
            let mut by_boson = BTreeMap::new();
            for (b, count) in loaded.stats(verified.family).by_b() {
                let key = boson_of(&b)
                    .map_or_else(|| format!("b={}", format_rational(&b)), str::to_owned);
                *by_boson.entry(key).or_insert(0usize) += count;
            }
            if by_boson != entry.records_by_boson {
                return Err(mismatch(
                    "the count of records per boson",
                    &format!("{:?}", entry.records_by_boson),
                    &format!("{by_boson:?}"),
                ));
            }
            checks.push(format!(
                "{} bank verified ({}), fingerprint {}, {} records ({:?})",
                entry.family,
                if deep {
                    "every record decoded and its accuracy checked"
                } else {
                    "checksums and index"
                },
                entry.fingerprint,
                entry.records,
                entry.records_by_boson
            ));
        }
    }
    Ok(VerifiedDownload {
        path: path.to_owned(),
        entry: entry.name.clone(),
        kind,
        checks,
    })
}

/// Decompress the verified download `compressed` into `directory`, under the bank's name
/// of its manifest entry, which must be a plain file name ([`check_entry_name`]). The
/// compressed file is checked first, the output is written to a temporary file
/// (`<name>.unpack-<pid>`, locked while it is written; a killed unpack leaves it for
/// [`PointBank::clean_temporaries`]), checked against the manifest's size and SHA-256 and
/// renamed into place. Returns the path of the bank in `directory`. If that name is a
/// symbolic link, the file it points to is written and the link stays (as for
/// [`PointBank::save`]); an existing entry that is not a regular file is an error.
pub fn unpack(
    manifest: &DownloadManifest,
    compressed: impl AsRef<Path>,
    directory: impl AsRef<Path>,
) -> Result<PathBuf> {
    let compressed = compressed.as_ref();
    for entry in &manifest.files {
        check_entry_name(&entry.name)?;
        check_entry_name(&entry.compressed_name)?;
    }
    let verified = verify_download(manifest, compressed, false)?;
    if verified.kind != DownloadKind::Compressed {
        return Err(Error::InvalidInput(format!(
            "{} is already the uncompressed bank",
            compressed.display()
        )));
    }
    let entry = manifest
        .files
        .iter()
        .find(|entry| entry.name == verified.entry)
        .expect("verify_download returns an entry of the manifest");
    std::fs::create_dir_all(directory.as_ref())?;
    let named = directory.as_ref().join(&entry.name);
    // A symbolic link in the output directory stands for the file it points to, as for
    // every writer of bank files; anything but a regular file there is an error.
    let target = super::bank::bank_target(&named)?;
    let mut temporary_name = target
        .file_name()
        .map(|name| name.to_os_string())
        .unwrap_or_else(|| entry.name.clone().into());
    temporary_name.push(format!(".unpack-{}", std::process::id()));
    let temporary = target.with_file_name(temporary_name);
    let result = (|| -> Result<()> {
        let mut decoder = flate2::read::GzDecoder::new(BufReader::new(File::open(compressed)?));
        let output = File::create(&temporary)?;
        super::bank::lock_temporary(&output)?;
        let mut output = std::io::BufWriter::new(output);
        std::io::copy(&mut decoder, &mut output)?;
        let file = output
            .into_inner()
            .map_err(|error| Error::Io(error.into_error()))?;
        file.sync_all()?;
        let (bytes, sha256) = file_digest(&temporary)?;
        if bytes != entry.bytes || sha256 != entry.sha256 {
            return Err(Error::Cache(format!(
                "{}: decompressed file has {bytes} bytes and SHA-256 {sha256}, the manifest says {} and {}",
                compressed.display(),
                entry.bytes,
                entry.sha256
            )));
        }
        std::fs::rename(&temporary, &target)?;
        // The lock of the temporary file is released only once it has its final name.
        drop(file);
        Ok(())
    })();
    if result.is_err() && temporary.exists() {
        // The caller needs the error of the unpacking; the partial output is useless.
        let _ = std::fs::remove_file(&temporary);
    }
    result.map(|()| named)
}

/// Compress `input` with gzip into `output` (used by tests and for local bundles; the
/// hosted files are made with `gzip -9 -n`, whose output differs byte-wise but
/// decompresses to the same content).
pub fn gzip_file(input: impl AsRef<Path>, output: impl AsRef<Path>) -> Result<()> {
    let mut reader = BufReader::new(File::open(input.as_ref())?);
    let mut encoder = flate2::write::GzEncoder::new(
        std::io::BufWriter::new(File::create(output.as_ref())?),
        flate2::Compression::best(),
    );
    std::io::copy(&mut reader, &mut encoder)?;
    let mut writer = encoder.finish()?;
    writer.flush()?;
    Ok(())
}
