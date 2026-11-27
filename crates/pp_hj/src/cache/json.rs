//! Conversion between bank records and the JSON seed bundle of `data/seeds`
//! (schema `higgs-jet-supplied-boundaries-v1`, the interchange format of the
//! symbolica-community Higgs-plus-jet example).
//!
//! In the bundle every real number is `[numerator, denominator, bits]`: decimal strings
//! of an exact binary rational in lowest terms and the binary precision of the
//! floating-point number it came from. Coordinates are exact rationals written `"a/b"`.
//!
//! A bundle record carries fields that a
//! [`BoundaryRecord`](crate::ew::BoundaryRecord) has no place for: `label`, `mass`,
//! `permutation`, `origin_identity` and the pair `verified_digits`,
//! `input_verified_digits`. On import they are appended to the provenance text as
//! ` [seed-bundle key=value; ...]`, and on export a provenance text with that suffix
//! yields the original fields again, so that importing a bundle into a bank and exporting
//! it reproduces every record of the bundle exactly. Records that never were in a bundle
//! are exported with generated labels, permutation 0 and an empty origin identity. The
//! sign of a negative zero is not representable in the bundle.

use std::collections::BTreeMap;
use std::io::{Read, Write};
use std::path::Path;
use std::sync::Arc;

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use symbolica::domains::backend::float::RoundingDirection;
use symbolica::domains::float::{Complex, Float};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;

use super::legacy::{boson_of, legacy_family_name};
use super::{
    EPSILON_ORDERS, FAMILIES, NONPLANAR_FINGERPRINT, PLANAR_FINGERPRINT, family_name,
    format_rational, parse_rational,
};
use crate::ew::{BoundaryRecord, Family};
use crate::{Error, Result};

/// Schema tag of a seed bundle.
pub const BUNDLE_SCHEMA: &str = "higgs-jet-supplied-boundaries-v1";
/// Number encoding tag of a seed bundle.
pub const BUNDLE_ENCODING: &str = "exact-integer-ratio-with-binary-precision";
/// Schema tag of the manifest that accompanies a bundle.
pub const MANIFEST_SCHEMA: &str = "higgs-jet-boundary-bundle-v1";

const SUFFIX_OPEN: &str = " [seed-bundle ";

type Number = (String, String, u32);

/// One boundary of a bundle. Fields are declared in alphabetical order, which is the key
/// order of the reference bundle.
#[derive(Serialize, Deserialize)]
struct BundleRecord {
    coefficients: Vec<Vec<(Number, Number)>>,
    comparison_errors: Vec<Vec<Number>>,
    coordinates: Vec<String>,
    dimension: usize,
    input_verified_digits: u32,
    label: String,
    leading_power: i64,
    mass: String,
    #[serde(default)]
    origin_identity: String,
    permutation: u32,
    provenance: String,
    root_sheets: BTreeMap<String, i32>,
    topology: String,
    verified_digits: u32,
    working_bits: u32,
}

#[derive(Deserialize)]
struct Bundle {
    boundaries: Vec<BundleRecord>,
    encoding: String,
    schema: String,
}

fn invalid(what: impl AsRef<str>) -> Error {
    Error::InvalidInput(format!("seed bundle: {}", what.as_ref()))
}

fn parse_integer(text: &str) -> Result<Integer> {
    let digits = text.strip_prefix('-').unwrap_or(text);
    if digits.is_empty() || digits.len() > 1 << 16 || !digits.bytes().all(|c| c.is_ascii_digit()) {
        return Err(invalid(format!("'{text}' is not a decimal integer")));
    }
    text.parse::<Integer>()
        .map_err(|_| invalid(format!("'{text}' is not a decimal integer")))
}

fn number_to_float(number: &Number) -> Result<Float> {
    let (numerator, denominator, bits) = number;
    if !(2..=1 << 20).contains(bits) {
        return Err(invalid(format!("unsupported binary precision {bits}")));
    }
    let numerator = parse_integer(numerator)?;
    let denominator = parse_integer(denominator)?;
    let shift = denominator.significant_bits().saturating_sub(1);
    if denominator.is_negative() || denominator != Integer::one() << shift {
        return Err(invalid("values must be exact binary rationals"));
    }
    let exact = Rational::new(numerator, denominator);
    let value = Float::from_rational_round(&exact, *bits, RoundingDirection::Nearest);
    if value.try_to_rational().as_ref() != Some(&exact) {
        return Err(invalid(
            "a value cannot be represented at its recorded precision",
        ));
    }
    Ok(value)
}

fn float_to_number(value: &Float) -> Result<Number> {
    let exact = value
        .try_to_rational()
        .ok_or_else(|| Error::InvalidInput("a stored number must be finite".into()))?;
    Ok((
        exact.numerator_ref().to_string(),
        exact.denominator_ref().to_string(),
        value.prec(),
    ))
}

fn family_of_topology(topology: &str) -> Result<Family> {
    match topology {
        "planar" => Ok(Family::Planar),
        "nonplanar" => Ok(Family::Nonplanar),
        other => Err(invalid(format!("unknown topology '{other}'"))),
    }
}

fn record_from_bundle(entry: &BundleRecord) -> Result<BoundaryRecord> {
    let family = family_of_topology(&entry.topology)?;
    let context = |error: Error| match error {
        Error::InvalidInput(message) => {
            Error::InvalidInput(format!("{message} (record '{}')", entry.label))
        }
        other => other,
    };
    if entry.dimension != family.dimension()
        || entry.leading_power != 0
        || entry.coefficients.len() != EPSILON_ORDERS
        || entry.comparison_errors.len() != EPSILON_ORDERS
        || entry
            .coefficients
            .iter()
            .any(|row| row.len() != family.dimension())
        || entry
            .comparison_errors
            .iter()
            .any(|row| row.len() != family.dimension())
    {
        return Err(context(invalid(
            "dimension, leading power or coefficient shape does not match the family",
        )));
    }
    let coordinates: Vec<Rational> = entry
        .coordinates
        .iter()
        .map(|text| parse_rational(text))
        .collect::<Result<_>>()
        .map_err(context)?;
    let point = <[Rational; 3]>::try_from(coordinates)
        .map_err(|_| context(invalid("a point needs exactly three coordinates")))?;
    let mut root_sheets = Vec::with_capacity(family.roots());
    for index in 1..=family.roots() {
        root_sheets.push(match entry.root_sheets.get(&format!("root{index}")) {
            Some(1) => false,
            Some(-1) => true,
            _ => return Err(context(invalid(format!("root{index} must be 1 or -1")))),
        });
    }
    if entry.root_sheets.len() != family.roots() {
        return Err(context(invalid("unexpected root-sheet entries")));
    }
    let mut coefficients = Vec::with_capacity(EPSILON_ORDERS);
    for row in &entry.coefficients {
        let mut values = Vec::with_capacity(row.len());
        for (re, im) in row {
            let (re, im) = (
                number_to_float(re).map_err(context)?,
                number_to_float(im).map_err(context)?,
            );
            if re.prec() != entry.working_bits || im.prec() != entry.working_bits {
                return Err(context(invalid(
                    "a coefficient precision differs from working_bits",
                )));
            }
            values.push(Complex::new(re, im));
        }
        coefficients.push(values);
    }
    let errors = entry
        .comparison_errors
        .iter()
        .map(|row| row.iter().map(number_to_float).collect::<Result<Vec<_>>>())
        .collect::<Result<Vec<_>>>()
        .map_err(context)?;
    for forbidden in ['[', ']', ';'] {
        if [&entry.label, &entry.mass, &entry.origin_identity]
            .iter()
            .any(|field| field.contains(forbidden))
        {
            return Err(context(invalid(
                "label, mass and origin identity must not contain '[', ']' or ';'",
            )));
        }
    }
    let provenance = format!(
        "{}{SUFFIX_OPEN}label={}; mass={}; permutation={}; origin_identity={}; verified_digits={}; input_verified_digits={}]",
        entry.provenance,
        entry.label,
        entry.mass,
        entry.permutation,
        entry.origin_identity,
        entry.verified_digits,
        entry.input_verified_digits
    );
    Ok(BoundaryRecord {
        family,
        point,
        root_sheets,
        coefficients,
        errors,
        verified_digits: entry.verified_digits.min(entry.input_verified_digits),
        provenance,
    })
}

/// Split a provenance text into its free text and the fields of a seed-bundle suffix.
fn split_provenance(provenance: &str) -> (&str, BTreeMap<&str, &str>) {
    let mut fields = BTreeMap::new();
    if let Some(start) = provenance.rfind(SUFFIX_OPEN)
        && let Some(body) = provenance[start + SUFFIX_OPEN.len()..].strip_suffix(']')
    {
        for item in body.split("; ") {
            if let Some((key, value)) = item.split_once('=') {
                fields.insert(key, value);
            }
        }
        return (&provenance[..start], fields);
    }
    (provenance, fields)
}

fn record_to_bundle(record: &BoundaryRecord, index: usize) -> Result<BundleRecord> {
    super::codec::validate_shape(record)?;
    let (text, fields) = split_provenance(&record.provenance);
    let number = |key: &str| fields.get(key).and_then(|value| value.parse::<u32>().ok());
    let mass = fields.get("mass").map_or_else(
        || boson_of(&record.point[2]).unwrap_or("other").to_owned(),
        |mass| (*mass).to_owned(),
    );
    let label = fields.get("label").map_or_else(
        || format!("{mass}-{}-p{index}", legacy_family_name(record.family)),
        |label| (*label).to_owned(),
    );
    let coefficients = record
        .coefficients
        .iter()
        .map(|row| {
            row.iter()
                .map(|z| Ok((float_to_number(&z.re)?, float_to_number(&z.im)?)))
                .collect::<Result<Vec<_>>>()
        })
        .collect::<Result<Vec<_>>>()?;
    let comparison_errors = record
        .errors
        .iter()
        .map(|row| row.iter().map(float_to_number).collect::<Result<Vec<_>>>())
        .collect::<Result<Vec<_>>>()?;
    Ok(BundleRecord {
        coefficients,
        comparison_errors,
        coordinates: record.point.iter().map(format_rational).collect(),
        dimension: record.family.dimension(),
        input_verified_digits: number("input_verified_digits").unwrap_or(record.verified_digits),
        label,
        leading_power: 0,
        mass,
        origin_identity: fields
            .get("origin_identity")
            .map_or_else(String::new, |value| (*value).to_owned()),
        permutation: number("permutation").unwrap_or(0),
        provenance: text.to_owned(),
        root_sheets: record
            .root_sheets
            .iter()
            .enumerate()
            .map(|(k, &opposite)| (format!("root{}", k + 1), if opposite { -1 } else { 1 }))
            .collect(),
        topology: family_name(record.family).to_owned(),
        verified_digits: number("verified_digits").unwrap_or(record.verified_digits),
        working_bits: super::record_bits(record),
    })
}

/// Read a seed bundle from JSON text.
pub fn read_bundle(reader: impl Read) -> Result<Vec<BoundaryRecord>> {
    let bundle: Bundle = serde_json::from_reader(std::io::BufReader::new(reader))
        .map_err(|error| invalid(format!("malformed JSON: {error}")))?;
    if bundle.schema != BUNDLE_SCHEMA || bundle.encoding != BUNDLE_ENCODING {
        return Err(invalid(format!(
            "unsupported schema '{}' or encoding '{}'",
            bundle.schema, bundle.encoding
        )));
    }
    bundle.boundaries.iter().map(record_from_bundle).collect()
}

/// Read a seed bundle file, gzip-compressed (as shipped in `data/seeds`) or plain.
pub fn read_bundle_file(path: impl AsRef<Path>) -> Result<Vec<BoundaryRecord>> {
    let bytes = std::fs::read(path.as_ref())?;
    if bytes.starts_with(&[0x1f, 0x8b]) {
        read_bundle(flate2::read::GzDecoder::new(bytes.as_slice()))
    } else {
        read_bundle(bytes.as_slice())
    }
}

/// What was written by [`write_bundle`].
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BundleSummary {
    /// Number of records.
    pub records: usize,
    /// Number of complex coefficients.
    pub complex_coefficients: usize,
    /// Smallest `verified_digits` among the records (0 for an empty bundle).
    pub verified_digits: u32,
    /// Largest `working_bits` among the records.
    pub working_bits: u32,
}

/// Write records as a seed bundle in JSON. `description` goes into the `origin` object
/// of the bundle. Records are written one at a time, so a large bank can be exported
/// without holding its decoded records in memory.
pub fn write_bundle(
    records: impl IntoIterator<Item = Result<Arc<BoundaryRecord>>>,
    mut writer: impl Write,
    description: &str,
) -> Result<BundleSummary> {
    let json = |error: serde_json::Error| Error::Io(std::io::Error::other(error));
    let mut summary = BundleSummary::default();
    writer.write_all(b"{\"boundaries\": [")?;
    for (index, record) in records.into_iter().enumerate() {
        let record = record?;
        let entry = record_to_bundle(&record, index)?;
        if index > 0 {
            writer.write_all(b", ")?;
        }
        serde_json::to_writer(&mut writer, &entry).map_err(json)?;
        summary.records += 1;
        summary.complex_coefficients += EPSILON_ORDERS * entry.dimension;
        summary.verified_digits = if index == 0 {
            entry.verified_digits
        } else {
            summary.verified_digits.min(entry.verified_digits)
        };
        summary.working_bits = summary.working_bits.max(entry.working_bits);
    }
    writer.write_all(b"], \"encoding\": ")?;
    serde_json::to_writer(&mut writer, BUNDLE_ENCODING).map_err(json)?;
    writer.write_all(b", \"origin\": ")?;
    serde_json::to_writer(
        &mut writer,
        &serde_json::json!({ "description": description }),
    )
    .map_err(json)?;
    writer.write_all(b", \"schema\": ")?;
    serde_json::to_writer(&mut writer, BUNDLE_SCHEMA).map_err(json)?;
    writer.write_all(b"}\n")?;
    writer.flush()?;
    Ok(summary)
}

/// Write a seed bundle file, gzip-compressed when the file name ends in `.gz`, and next
/// to it, when `manifest` is given, a manifest with the SHA-256 of the bundle file and
/// the mathematical fingerprints of the two families.
pub fn write_bundle_file(
    path: impl AsRef<Path>,
    records: impl IntoIterator<Item = Result<Arc<BoundaryRecord>>>,
    description: &str,
    manifest: Option<&Path>,
) -> Result<BundleSummary> {
    let path = path.as_ref();
    let file = std::io::BufWriter::new(std::fs::File::create(path)?);
    let summary = if path.extension().is_some_and(|e| e == "gz") {
        let mut encoder = flate2::write::GzEncoder::new(file, flate2::Compression::best());
        let summary = write_bundle(records, &mut encoder, description)?;
        encoder.finish()?.flush()?;
        summary
    } else {
        write_bundle(records, file, description)?
    };
    if let Some(manifest) = manifest {
        let bytes = std::fs::read(path)?;
        let document = serde_json::json!({
            "schema": MANIFEST_SCHEMA,
            "sha256": hex(&Sha256::digest(&bytes)),
            "mathematical_fingerprints": {
                "planar": PLANAR_FINGERPRINT,
                "nonplanar": NONPLANAR_FINGERPRINT,
            },
            "origin": { "description": description },
            "configurations": summary.records,
            "complex_coefficients": summary.complex_coefficients,
            "epsilon_range": [0, EPSILON_ORDERS - 1],
            "verified_digits": summary.verified_digits,
            "working_bits": summary.working_bits,
            "compressed_bytes": bytes.len(),
        });
        let mut text = serde_json::to_string_pretty(&document)
            .map_err(|error| Error::Io(std::io::Error::other(error)))?;
        text.push('\n');
        std::fs::write(manifest, text)?;
    }
    Ok(summary)
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|byte| format!("{byte:02x}")).collect()
}

/// Check a bundle file against its manifest: schema tag, SHA-256 of the file and the
/// mathematical fingerprints of both families. A mismatch is an [`Error::Cache`].
pub fn check_manifest(manifest: impl AsRef<Path>, bundle: impl AsRef<Path>) -> Result<()> {
    let text = std::fs::read_to_string(manifest.as_ref())?;
    let document: serde_json::Value = serde_json::from_str(&text)
        .map_err(|error| invalid(format!("malformed manifest: {error}")))?;
    if document["schema"] != MANIFEST_SCHEMA {
        return Err(Error::Cache(
            "unsupported seed-bundle manifest schema".into(),
        ));
    }
    let digest = hex(&Sha256::digest(std::fs::read(bundle.as_ref())?));
    if document["sha256"] != digest.as_str() {
        return Err(Error::Cache(format!(
            "seed bundle checksum mismatch: manifest {}, file {digest}",
            document["sha256"]
        )));
    }
    for family in FAMILIES {
        if document["mathematical_fingerprints"][family_name(family)] != super::fingerprint(family)
        {
            return Err(Error::Cache(format!(
                "seed bundle was made for another {} system (fingerprint mismatch)",
                family_name(family)
            )));
        }
    }
    Ok(())
}
