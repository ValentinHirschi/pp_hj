//! The shipped seed bundle and a simple in-memory boundary store.
//!
//! `data/seeds/boundaries.json.gz` holds sixteen natively generated boundary values
//! (W and Z mass ratios, both families, four crossings, 40 verified digits) at the old
//! grid point nearest to `sqrt(s) = 1 TeV`. The bundle is authenticated twice before a
//! single number is used: its bytes against the sha256 of the manifest, and the
//! mathematics it was generated for (equations, ordered basis, normalisation, root-sheet
//! convention) against
//! [`HiggsJetIntegralSystem::mathematical_fingerprint`](symbolica_amflow::gg_hg::HiggsJetIntegralSystem::mathematical_fingerprint)
//! of the systems of the running build.
//!
//! All sixteen seeds sit on the side `4 - b + s < 0` of the non-planar branch surface in
//! the two crossings where it matters, so on their own they serve physical points with
//! `|t|` and `|u|` above `(4 - b) mV^2` (see [`super::germ`]).

use std::collections::BTreeMap;
use std::io::Read;
use std::sync::{Arc, RwLock};

use serde::Deserialize;
use sha2::{Digest, Sha256};
use symbolica::domains::float::{Complex, Float};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;
use symbolica_amflow::gg_hg::HiggsJetIntegralSystem;

use super::germ::{Chamber, family_of, physical_root_sheets};
use super::transport::MassRatio;
use super::{BoundaryRecord, BoundarySource, Family};
use crate::{Error, Result};

/// Manifest of the shipped seed bundle (`data/seeds/boundaries-manifest.json`).
pub const SEED_MANIFEST: &str = include_str!("../../../../data/seeds/boundaries-manifest.json");

/// The shipped seed bundle (`data/seeds/boundaries.json.gz`).
pub const SEED_BUNDLE: &[u8] = include_bytes!("../../../../data/seeds/boundaries.json.gz");

const MANIFEST_SCHEMA: &str = "higgs-jet-boundary-bundle-v1";
const BUNDLE_SCHEMA: &str = "higgs-jet-supplied-boundaries-v1";
const BUNDLE_ENCODING: &str = "exact-integer-ratio-with-binary-precision";
/// Number of epsilon orders (0..=4) every record carries.
pub const EPSILON_ORDERS: usize = 5;

#[derive(Deserialize)]
struct Manifest {
    schema: String,
    sha256: String,
    mathematical_fingerprints: Fingerprints,
    configurations: usize,
    complex_coefficients: usize,
    epsilon_range: [i32; 2],
    verified_digits: u32,
    working_bits: u32,
}

#[derive(Deserialize)]
struct Fingerprints {
    planar: String,
    nonplanar: String,
}

#[derive(Deserialize)]
struct Bundle {
    schema: String,
    encoding: String,
    boundaries: Vec<Record>,
}

/// `[numerator, denominator, binary precision]` of an exact binary rational.
type Number = (String, String, u32);

#[derive(Deserialize)]
struct Record {
    label: String,
    topology: String,
    mass: String,
    permutation: usize,
    dimension: usize,
    coordinates: Vec<String>,
    root_sheets: BTreeMap<String, i8>,
    verified_digits: u32,
    input_verified_digits: u32,
    working_bits: u32,
    leading_power: i32,
    coefficients: Vec<Vec<(Number, Number)>>,
    comparison_errors: Vec<Vec<Number>>,
    provenance: String,
    origin_identity: String,
}

fn invalid(message: impl Into<String>) -> Error {
    Error::Cache(format!("seed bundle: {}", message.into()))
}

fn integer(text: &str) -> Result<Integer> {
    if text.len() > 4096 {
        return Err(invalid("integer literal too long"));
    }
    text.parse::<Integer>()
        .map_err(|_| invalid(format!("invalid integer literal '{text}'")))
}

/// Parse `"p/q"` or `"p"` into an exact rational.
pub fn parse_rational(text: &str) -> Result<Rational> {
    let (numerator, denominator) = text.split_once('/').unwrap_or((text, "1"));
    let (numerator, denominator) = (integer(numerator.trim())?, integer(denominator.trim())?);
    if denominator.is_zero() {
        return Err(invalid(format!("zero denominator in '{text}'")));
    }
    Ok(Rational::from((numerator, denominator)))
}

/// Decode one number of the bundle: the exact value must be representable at the
/// recorded binary precision, so nothing is rounded on the way in.
fn number((numerator, denominator, bits): &Number) -> Result<Float> {
    if !(2..=4096).contains(bits) {
        return Err(invalid("invalid binary precision"));
    }
    let (numerator, denominator) = (integer(numerator)?, integer(denominator)?);
    if denominator.is_zero() || denominator.is_negative() {
        return Err(invalid("non-positive denominator"));
    }
    let exact = Rational::from((numerator, denominator));
    let value = exact.to_multi_prec_float(*bits);
    if value.to_rational() != exact {
        return Err(invalid(
            "a value is not an exact binary rational at its recorded precision",
        ));
    }
    Ok(value)
}

/// Verify and decode a seed bundle.
///
/// `fingerprints` are the mathematical fingerprints of the planar and the non-planar
/// system of the running build, in that order.
///
/// # Errors
/// [`Error::Cache`] when the checksum, a fingerprint, the schema, a root sheet or the
/// shape of a record does not match.
pub fn parse_bundle(
    manifest: &str,
    packed: &[u8],
    fingerprints: [&str; 2],
) -> Result<Vec<BoundaryRecord>> {
    let manifest: Manifest =
        serde_json::from_str(manifest).map_err(|e| invalid(format!("manifest: {e}")))?;
    if manifest.schema != MANIFEST_SCHEMA {
        return Err(invalid(format!(
            "unsupported manifest schema '{}'",
            manifest.schema
        )));
    }
    let digest: String = Sha256::digest(packed)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect();
    if digest != manifest.sha256 {
        return Err(invalid(format!(
            "sha256 mismatch: manifest {}, data {digest}",
            manifest.sha256
        )));
    }
    for (name, expected, actual) in [
        (
            "planar",
            &manifest.mathematical_fingerprints.planar,
            fingerprints[0],
        ),
        (
            "nonplanar",
            &manifest.mathematical_fingerprints.nonplanar,
            fingerprints[1],
        ),
    ] {
        if expected != actual {
            return Err(invalid(format!(
                "the {name} seeds were generated for mathematics {expected}, this build uses {actual}"
            )));
        }
    }
    if manifest.epsilon_range != [0, EPSILON_ORDERS as i32 - 1] {
        return Err(invalid("unsupported epsilon range"));
    }
    let mut text = String::new();
    flate2::read::GzDecoder::new(packed)
        .read_to_string(&mut text)
        .map_err(|e| invalid(format!("decompression: {e}")))?;
    let bundle: Bundle = serde_json::from_str(&text).map_err(|e| invalid(format!("data: {e}")))?;
    if bundle.schema != BUNDLE_SCHEMA || bundle.encoding != BUNDLE_ENCODING {
        return Err(invalid("unsupported data schema or number encoding"));
    }
    if bundle.boundaries.len() != manifest.configurations {
        return Err(invalid("number of records differs from the manifest"));
    }
    let mut labels = std::collections::BTreeSet::new();
    let mut complex_coefficients = 0;
    let mut records = Vec::with_capacity(bundle.boundaries.len());
    for record in bundle.boundaries {
        let label = record.label.clone();
        let bad = |what: &str| invalid(format!("{label}: {what}"));
        if !labels.insert(label.clone()) {
            return Err(bad("duplicate label"));
        }
        let family = match record.topology.as_str() {
            "planar" => Family::Planar,
            "nonplanar" => Family::Nonplanar,
            _ => return Err(bad("unknown topology")),
        };
        if record.dimension != family.dimension() || record.leading_power != 0 {
            return Err(bad("dimension or leading epsilon power mismatch"));
        }
        let point: [Rational; 3] = record
            .coordinates
            .iter()
            .map(|text| parse_rational(text))
            .collect::<Result<Vec<_>>>()?
            .try_into()
            .map_err(|_| bad("expected three coordinates"))?;
        // The point must be regular, its mass label must match b and its permutation
        // the signs of the crossed invariants.
        let chamber = Chamber::of(family, &point)
            .map_err(|e| bad(&format!("the point is not a regular point: {e}")))?;
        let expected_b = match record.mass.as_str() {
            "W" => MassRatio::W.value(),
            "Z" => MassRatio::Z.value(),
            _ => return Err(bad("unknown mass label")),
        };
        if point[2] != expected_b {
            return Err(bad("the mass ratio differs from the mass label"));
        }
        use super::germ::Sign::{Negative, Positive};
        let expected_signs = match record.permutation {
            1 | 2 => (Positive, Negative, Negative),
            3 => (Negative, Negative, Positive),
            4 => (Negative, Positive, Negative),
            _ => return Err(bad("unknown permutation")),
        };
        if (chamber.s, chamber.t, chamber.u) != expected_signs {
            return Err(bad("the signs of s, t, u differ from the permutation"));
        }
        let mut root_sheets = Vec::with_capacity(family.roots());
        for index in 1..=family.roots() {
            root_sheets.push(match record.root_sheets.get(&format!("root{index}")) {
                Some(1) => false,
                Some(-1) => true,
                _ => return Err(bad("missing or invalid root sheet")),
            });
        }
        let physical = physical_root_sheets(family, &point)
            .map_err(|e| bad(&format!("no physical root sheets: {e}")))?;
        if record.root_sheets.len() != family.roots() || root_sheets != physical {
            return Err(bad(
                "root sheets differ from the physical convention at the point",
            ));
        }
        // A claim beyond what the stored precision can carry is capped (RustFlow's
        // convention, as in the conversion to its boundary type).
        let mut verified_digits = record.verified_digits.min(record.input_verified_digits);
        while verified_digits > 1
            && symbolica_amflow::Precision::decimal(verified_digits)
                .map_or(true, |p| p.bits > record.working_bits)
        {
            verified_digits -= 1;
        }
        if verified_digits < manifest.verified_digits
            || record.working_bits != manifest.working_bits
        {
            return Err(bad(
                "accuracy or working precision differs from the manifest",
            ));
        }
        if record.coefficients.len() != EPSILON_ORDERS
            || record.comparison_errors.len() != EPSILON_ORDERS
            || record
                .coefficients
                .iter()
                .any(|row| row.len() != family.dimension())
            || record
                .comparison_errors
                .iter()
                .any(|row| row.len() != family.dimension())
        {
            return Err(bad("coefficient or error table has the wrong shape"));
        }
        let coefficients = record
            .coefficients
            .iter()
            .map(|row| {
                row.iter()
                    .map(|(re, im)| {
                        let value = Complex::new(number(re)?, number(im)?);
                        if value.re.prec() != record.working_bits
                            || value.im.prec() != record.working_bits
                        {
                            return Err(bad("coefficient precision differs from the record"));
                        }
                        Ok(value)
                    })
                    .collect::<Result<Vec<_>>>()
            })
            .collect::<Result<Vec<_>>>()?;
        let errors = record
            .comparison_errors
            .iter()
            .map(|row| {
                row.iter()
                    .map(|error| {
                        let error = number(error)?;
                        if error.is_negative() {
                            return Err(bad("negative error estimate"));
                        }
                        Ok(error)
                    })
                    .collect::<Result<Vec<_>>>()
            })
            .collect::<Result<Vec<_>>>()?;
        complex_coefficients += EPSILON_ORDERS * family.dimension();
        records.push(BoundaryRecord {
            family,
            point,
            root_sheets,
            coefficients,
            errors,
            verified_digits,
            provenance: format!(
                "shipped seed {} (mass {}, crossing {}); bundle sha256={digest}; original native boundary identity={}; {}",
                record.label,
                record.mass,
                record.permutation,
                record.origin_identity,
                record.provenance
            ),
        });
    }
    if complex_coefficients != manifest.complex_coefficients {
        return Err(invalid("number of coefficients differs from the manifest"));
    }
    Ok(records)
}

/// Load the shipped seed bundle for the two systems of the running build. It uses no
/// restricted Symbolica state: without a licence it works on any thread.
///
/// # Errors
/// [`Error::InvalidInput`] when the systems are not the planar and the non-planar one in
/// this order; otherwise as [`parse_bundle`].
pub fn load_seeds(
    planar: &HiggsJetIntegralSystem,
    nonplanar: &HiggsJetIntegralSystem,
) -> Result<Vec<BoundaryRecord>> {
    if family_of(planar) != Family::Planar || family_of(nonplanar) != Family::Nonplanar {
        return Err(Error::InvalidInput(
            "load_seeds expects the planar and the non-planar system, in this order".into(),
        ));
    }
    parse_bundle(
        SEED_MANIFEST,
        SEED_BUNDLE,
        [
            &planar.mathematical_fingerprint(),
            &nonplanar.mathematical_fingerprint(),
        ],
    )
}

/// Check that a record has the shape [`BoundaryRecord`] documents.
///
/// # Errors
/// [`Error::InvalidInput`] naming the first violated property.
pub fn validate_record(record: &BoundaryRecord) -> Result<()> {
    let n = record.family.dimension();
    let bad = |what: &str| Error::InvalidInput(format!("boundary record: {what}"));
    if record.root_sheets.len() != record.family.roots() {
        return Err(bad("wrong number of root sheets"));
    }
    if record.coefficients.len() != EPSILON_ORDERS || record.errors.len() != EPSILON_ORDERS {
        return Err(bad("five epsilon orders are required"));
    }
    if record.coefficients.iter().any(|row| row.len() != n)
        || record.errors.iter().any(|row| row.len() != n)
    {
        return Err(bad("row length differs from the number of masters"));
    }
    if record.verified_digits == 0 {
        return Err(bad("zero verified digits"));
    }
    if record
        .coefficients
        .iter()
        .flatten()
        .any(|value| !value.re.is_finite() || !value.im.is_finite())
        || record
            .errors
            .iter()
            .flatten()
            .any(|error| !error.is_finite() || error.is_negative())
    {
        return Err(bad("non-finite value or negative error"));
    }
    Ok(())
}

/// Distance used to rank stored points against a target of the same chamber:
/// the Euclidean norm of the logarithms of the ratios of `s`, `t`, `u = b - s - t` and
/// `b`, with the `b` term weighted by [`MASS_RATIO_WEIGHT`].
///
/// Logarithms make the measure scale-free (the number of expansion steps RustFlow needs
/// grows with the ratio of the invariants, not with their difference) and well defined,
/// since points of one chamber agree in the signs of all four quantities. The weight
/// makes a stored point with the same mass ratio win over one that would also have to be
/// transported in `b`.
pub fn transport_distance(source: &[Rational; 3], target: &[Rational; 3]) -> f64 {
    let invariants = |point: &[Rational; 3]| {
        let [s, t, b] = [point[0].to_f64(), point[1].to_f64(), point[2].to_f64()];
        [s, t, b - s - t, b]
    };
    let (source, target) = (invariants(source), invariants(target));
    let mut sum = 0.0;
    for (index, (a, b)) in source.iter().zip(&target).enumerate() {
        let term = (a / b).abs().ln();
        let weight = if index == 3 { MASS_RATIO_WEIGHT } else { 1.0 };
        sum += (weight * term).powi(2);
    }
    sum.sqrt()
}

/// Weight of `ln(b_source / b_target)` in [`transport_distance`].
pub const MASS_RATIO_WEIGHT: f64 = 100.0;

struct Entry {
    record: Arc<BoundaryRecord>,
    chamber: Chamber,
}

/// A thread-safe in-memory [`BoundarySource`] with linear search, for tests and small
/// banks.
///
/// [`BoundarySource::nearest`] returns only records in the same [`Chamber`] as the
/// target. For the non-planar family that is finer than the five invariant signs: a
/// record on the other side of `4 - b + s = 0` cannot be transported to the target and is
/// never offered. Records are ranked by [`transport_distance`]; ties go to the more
/// accurate record.
#[derive(Default)]
pub struct MemoryBoundarySource {
    entries: RwLock<Vec<Entry>>,
}

impl MemoryBoundarySource {
    /// An empty store.
    pub fn new() -> Self {
        Self::default()
    }

    /// A store holding `records`.
    ///
    /// # Errors
    /// As [`BoundarySource::insert`].
    pub fn with_records(records: impl IntoIterator<Item = BoundaryRecord>) -> Result<Self> {
        let source = Self::new();
        for record in records {
            source.insert(record)?;
        }
        Ok(source)
    }

    /// All stored records of `family`, in insertion order.
    pub fn records(&self, family: Family) -> Vec<Arc<BoundaryRecord>> {
        self.entries
            .read()
            .map(|entries| {
                entries
                    .iter()
                    .filter(|entry| entry.record.family == family)
                    .map(|entry| entry.record.clone())
                    .collect()
            })
            .unwrap_or_default()
    }
}

fn poisoned<T>(_: T) -> Error {
    Error::Cache("the in-memory boundary store was poisoned by a panicking writer".into())
}

impl BoundarySource for MemoryBoundarySource {
    fn nearest(
        &self,
        family: Family,
        target: &[Rational; 3],
        limit: usize,
    ) -> Result<Vec<Arc<BoundaryRecord>>> {
        let chamber = Chamber::of(family, target)?;
        let entries = self.entries.read().map_err(poisoned)?;
        let mut candidates: Vec<(f64, &Arc<BoundaryRecord>)> = entries
            .iter()
            .filter(|entry| entry.chamber == chamber)
            .map(|entry| {
                (
                    transport_distance(&entry.record.point, target),
                    &entry.record,
                )
            })
            .collect();
        candidates.sort_by(|left, right| {
            left.0
                .total_cmp(&right.0)
                .then(right.1.verified_digits.cmp(&left.1.verified_digits))
        });
        Ok(candidates
            .into_iter()
            .take(limit)
            .map(|(_, record)| record.clone())
            .collect())
    }

    /// Add a record. A record at an already stored point with the same root sheets
    /// replaces the stored one only when it has strictly more verified digits.
    fn insert(&self, record: BoundaryRecord) -> Result<()> {
        validate_record(&record)?;
        let chamber = Chamber::of(record.family, &record.point)?;
        let mut entries = self.entries.write().map_err(poisoned)?;
        if let Some(existing) = entries.iter_mut().find(|entry| {
            entry.record.family == record.family
                && entry.record.point == record.point
                && entry.record.root_sheets == record.root_sheets
        }) {
            if record.verified_digits > existing.record.verified_digits {
                existing.record = Arc::new(record);
            }
        } else {
            entries.push(Entry {
                record: Arc::new(record),
                chamber,
            });
        }
        Ok(())
    }

    fn len(&self, family: Family) -> usize {
        self.entries
            .read()
            .map(|entries| {
                entries
                    .iter()
                    .filter(|entry| entry.record.family == family)
                    .count()
            })
            .unwrap_or(0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ew::germ::plugin_kind;
    use symbolica::domains::float::RealLike;

    fn systems() -> (HiggsJetIntegralSystem, HiggsJetIntegralSystem) {
        crate::data::install();
        (
            HiggsJetIntegralSystem::load(plugin_kind(Family::Planar), "pp_hj").unwrap(),
            HiggsJetIntegralSystem::load(plugin_kind(Family::Nonplanar), "pp_hj").unwrap(),
        )
    }

    #[test]
    fn shipped_bundle_is_authentic_and_complete() {
        let (planar, nonplanar) = systems();
        let records = load_seeds(&planar, &nonplanar).unwrap();
        assert_eq!(records.len(), 16);
        for family in [Family::Planar, Family::Nonplanar] {
            let of_family: Vec<_> = records.iter().filter(|r| r.family == family).collect();
            assert_eq!(of_family.len(), 8);
            for record in of_family {
                validate_record(record).unwrap();
                assert_eq!(record.verified_digits, 40);
                assert!(
                    record
                        .coefficients
                        .iter()
                        .flatten()
                        .all(|value| value.re.prec() == 415 && value.im.prec() == 415)
                );
                // error <= 10^-40 max(1, |value|) for every coefficient
                for (value, error) in record
                    .coefficients
                    .iter()
                    .flatten()
                    .zip(record.errors.iter().flatten())
                {
                    let norm = (value.re.to_f64().powi(2) + value.im.to_f64().powi(2)).sqrt();
                    assert!(error.to_f64() <= 1e-40 * norm.max(1.0));
                }
            }
        }
        // The first W planar seed is the old grid point at s/mW^2 = 156.085...
        let first = &records[0];
        assert_eq!(first.point[0], Rational::from((7971503245i64, 51071474i64)));
        assert_eq!(first.point[2], Rational::from((13074, 5399)));
        assert!(load_seeds(&nonplanar, &planar).is_err());
    }

    #[test]
    fn tampering_is_detected() {
        let (planar, nonplanar) = systems();
        let fingerprints = [
            planar.mathematical_fingerprint(),
            nonplanar.mathematical_fingerprint(),
        ];
        let good = [fingerprints[0].as_str(), fingerprints[1].as_str()];
        let mut corrupted = SEED_BUNDLE.to_vec();
        let middle = corrupted.len() / 2;
        corrupted[middle] ^= 1;
        let error = parse_bundle(SEED_MANIFEST, &corrupted, good).unwrap_err();
        assert!(
            matches!(&error, Error::Cache(m) if m.contains("sha256 mismatch")),
            "{error}"
        );
        let error = parse_bundle(SEED_MANIFEST, SEED_BUNDLE, [good[1], good[1]]).unwrap_err();
        assert!(
            matches!(&error, Error::Cache(m) if m.contains("mathematics")),
            "{error}"
        );
        let manifest = SEED_MANIFEST.replace(MANIFEST_SCHEMA, "another-schema");
        assert!(parse_bundle(&manifest, SEED_BUNDLE, good).is_err());
    }

    /// Re-pack the shipped bundle with `change` applied to its JSON and the manifest's
    /// checksum recomputed, so that only the record checks can reject it.
    fn repacked(
        change: impl FnOnce(&mut serde_json::Value, &mut serde_json::Value),
    ) -> (String, Vec<u8>) {
        use std::io::Write;
        let mut text = String::new();
        flate2::read::GzDecoder::new(SEED_BUNDLE)
            .read_to_string(&mut text)
            .unwrap();
        let mut bundle: serde_json::Value = serde_json::from_str(&text).unwrap();
        let mut manifest: serde_json::Value = serde_json::from_str(SEED_MANIFEST).unwrap();
        change(&mut bundle, &mut manifest);
        let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        encoder
            .write_all(serde_json::to_string(&bundle).unwrap().as_bytes())
            .unwrap();
        let packed = encoder.finish().unwrap();
        let digest: String = Sha256::digest(&packed)
            .iter()
            .map(|byte| format!("{byte:02x}"))
            .collect();
        manifest["sha256"] = serde_json::Value::String(digest);
        (serde_json::to_string(&manifest).unwrap(), packed)
    }

    /// The record checks of `parse_bundle` (mass label, permutation signs, regular
    /// point, root sheets, digit cap), each on an otherwise authentic bundle.
    #[test]
    fn parse_bundle_checks_every_record() {
        let (planar, nonplanar) = systems();
        let fingerprints = [
            planar.mathematical_fingerprint(),
            nonplanar.mathematical_fingerprint(),
        ];
        let good = [fingerprints[0].as_str(), fingerprints[1].as_str()];
        // The re-packing itself keeps the bundle valid.
        let (manifest, packed) = repacked(|_, _| {});
        assert_eq!(parse_bundle(&manifest, &packed, good).unwrap().len(), 16);
        let first = |bundle: &mut serde_json::Value| -> serde_json::Value {
            bundle["boundaries"][0].clone()
        };
        let original = {
            let mut bundle = serde_json::Value::Null;
            repacked(|b, _| bundle = first(b));
            bundle
        };
        assert_eq!(original["mass"], "W");
        let permutation = original["permutation"].as_u64().unwrap();
        type Change = Box<dyn FnOnce(&mut serde_json::Value)>;
        let cases: Vec<(&str, Change)> = vec![
            (
                "the mass ratio differs from the mass label",
                Box::new(|r| r["mass"] = "Z".into()),
            ),
            ("unknown mass label", Box::new(|r| r["mass"] = "H".into())),
            (
                "the signs of s, t, u differ from the permutation",
                Box::new(move |r| {
                    r["permutation"] =
                        serde_json::Value::from(if permutation == 3 { 4 } else { 3 });
                }),
            ),
            (
                "unknown permutation",
                Box::new(|r| r["permutation"] = 7.into()),
            ),
            (
                "the point is not a regular point",
                Box::new(|r| r["coordinates"][1] = "0".into()),
            ),
            (
                "missing or invalid root sheet",
                Box::new(|r| r["root_sheets"]["root1"] = 5.into()),
            ),
            (
                "expected three coordinates",
                Box::new(|r| {
                    r["coordinates"].as_array_mut().unwrap().pop();
                }),
            ),
        ];
        for (expected, change) in cases {
            let (manifest, packed) = repacked(|bundle, _| change(&mut bundle["boundaries"][0]));
            let error = parse_bundle(&manifest, &packed, good).unwrap_err();
            assert!(
                matches!(&error, Error::Cache(m) if m.contains(expected)),
                "{expected}: {error}"
            );
        }
        // A claim beyond what the stored precision carries is capped, not trusted.
        let (manifest, packed) = repacked(|bundle, _| {
            bundle["boundaries"][0]["verified_digits"] = 400.into();
            bundle["boundaries"][0]["input_verified_digits"] = 400.into();
        });
        let records = parse_bundle(&manifest, &packed, good).unwrap();
        let bits = original["working_bits"].as_u64().unwrap() as u32;
        let capped = records[0].verified_digits;
        assert!(capped > 40 && capped < 400, "{capped}");
        assert!(symbolica_amflow::Precision::decimal(capped).unwrap().bits <= bits);
        assert!(
            symbolica_amflow::Precision::decimal(capped + 1)
                .unwrap()
                .bits
                > bits
        );
        // The capped claim must still reach the manifest's.
        let (manifest, packed) = repacked(|bundle, manifest| {
            bundle["boundaries"][0]["verified_digits"] = 400.into();
            bundle["boundaries"][0]["input_verified_digits"] = 400.into();
            manifest["verified_digits"] = (capped + 1).into();
        });
        let error = parse_bundle(&manifest, &packed, good).unwrap_err();
        assert!(
            matches!(&error, Error::Cache(m) if m.contains("accuracy or working precision")),
            "{error}"
        );
    }

    #[test]
    fn number_decoding_is_exact() {
        let three_quarters = ("3".to_owned(), "4".to_owned(), 8);
        assert_eq!(number(&three_quarters).unwrap().to_f64(), 0.75);
        assert_eq!(number(&three_quarters).unwrap().prec(), 8);
        assert_eq!(number(&("0".into(), "1".into(), 64)).unwrap().to_f64(), 0.0);
        // 1/3 is not a binary rational; 257 needs nine bits.
        assert!(number(&("1".into(), "3".into(), 64)).is_err());
        assert!(number(&("257".into(), "1".into(), 8)).is_err());
        assert!(number(&("1".into(), "0".into(), 8)).is_err());
        assert!(number(&("1".into(), "2".into(), 1)).is_err());
        assert_eq!(parse_rational("-6/4").unwrap(), Rational::from((-3, 2)));
        assert_eq!(parse_rational("7").unwrap(), Rational::from(7));
        assert!(parse_rational("1/0").is_err());
        assert!(parse_rational("x/2").is_err());
    }

    #[test]
    fn memory_source_ranks_within_the_chamber() {
        let (planar, nonplanar) = systems();
        let source =
            MemoryBoundarySource::with_records(load_seeds(&planar, &nonplanar).unwrap()).unwrap();
        assert_eq!(source.len(Family::Planar), 8);
        assert_eq!(source.len(Family::Nonplanar), 8);
        let w = Rational::from((13074, 5399));
        let z = Rational::from((14631, 7775));
        let r = |value: i64| Rational::from(value);
        // A physical-region W target: both the W and the Z seed of crossings 1 and 2 are
        // in its chamber, the two W seeds come first.
        let target = [r(150), r(-80), w.clone()];
        let found = source.nearest(Family::Planar, &target, 10).unwrap();
        assert_eq!(found.len(), 4);
        assert_eq!(found[0].point[2], w);
        assert_eq!(found[1].point[2], w);
        assert_eq!(found[2].point[2], z);
        assert!(found[0].provenance.contains("W-Planar_EW1-2"));
        assert_eq!(source.nearest(Family::Planar, &target, 1).unwrap().len(), 1);
        // Crossing (u, t, b) with |u| below 4 - b: the planar seeds serve it, the
        // non-planar ones are across the branch surface.
        let low = [r(-1), r(-149), w.clone()];
        assert_eq!(source.nearest(Family::Planar, &low, 10).unwrap().len(), 2);
        assert!(
            source
                .nearest(Family::Nonplanar, &low, 10)
                .unwrap()
                .is_empty()
        );
        let high = [r(-60), r(-90), w.clone()];
        assert_eq!(
            source.nearest(Family::Nonplanar, &high, 10).unwrap().len(),
            2
        );
        // Re-inserting an equally accurate record does not duplicate or replace it.
        let again = (*found[0]).clone();
        source.insert(again.clone()).unwrap();
        assert_eq!(source.len(Family::Planar), 8);
        let mut better = again;
        better.verified_digits = 41;
        better.provenance = "replacement".into();
        source.insert(better).unwrap();
        assert_eq!(source.len(Family::Planar), 8);
        let found = source.nearest(Family::Planar, &target, 1).unwrap();
        assert_eq!(found[0].provenance, "replacement");
        // Malformed records are refused.
        let mut broken = (*found[0]).clone();
        broken.root_sheets.pop();
        assert!(matches!(source.insert(broken), Err(Error::InvalidInput(_))));
        assert_eq!(transport_distance(&target, &target), 0.0);
    }
}
