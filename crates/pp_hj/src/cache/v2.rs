//! Point-bank files of schema version 2: any family, any number of coordinates, any
//! range of epsilon orders.
//!
//! Version 1 (the rest of [`crate::cache`]) is tied to the two electroweak families: three
//! coordinates `(s, t, b)`, the orders `eps^0..eps^4` and the electroweak chambers.
//! Version 2 keeps the frame layout, the exact number encodings and the integrity checks of
//! version 1, and makes the shape a property of the family (`docs/cache-format.md`,
//! section 14):
//!
//! * the header names the family by a 16-bit code of a registry ([`Layout::for_code`]):
//!   `16` the one-loop QCD basis (`qcd-1l`), `17` the two-loop QCD basis (`qcd-2l`);
//!   codes `1` and `2` stay reserved for the electroweak families of version 1;
//! * the header states the number of coordinates, of square roots, of masters, the leading
//!   power of `eps` and the number of orders, and the family's mathematical fingerprint;
//!   a reader refuses a file whose shape or fingerprint differs from its own build's;
//! * a record carries `coordinates` exact rationals, its root sheets, and its *cell*: the
//!   signs of the family's cell polynomials at the point. For the QCD families these are
//!   the factors of the system's singular set ([`crate::masters::singular`]: the
//!   denominators of the matrices and the radicands), whose identity the header records,
//!   so that candidate sources can be matched to targets by cell without decoding
//!   payloads (equal cells are necessary for a straight transport segment, not
//!   sufficient: [`crate::masters::singular::select_source`] also tests the segment);
//! * the coefficient and error tables are `orders x masters`.
//!
//! Version-1 files are untouched and remain readable by [`crate::cache::PointBank`]; a
//! version-1 reader refuses a version-2 file by its schema number.
//!
//! Files are written once, sequentially ([`Writer`]), to a temporary file renamed into place
//! when sealed, and read lazily ([`BankFile`]): opening reads header, trailer and footer
//! (the index); a record's payload is read and checked when it is requested.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use symbolica::domains::float::{Complex, Float};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;

use super::codec::{
    Reader, canonical_rational, corrupt, dyadic_of, float_of, index_width, pack_indices,
    provenance_hash, put_dyadic, put_rational, put_varint, put_zigzag, read_dyadic,
    read_rational, read_verified_digits, unpack_indices, upper_f64, MAX_BITS, MAX_EXPONENT,
    MAX_VERIFIED_DIGITS, MIN_BITS,
};
use super::format::{
    END_MAGIC, FRAME_FOOTER, FRAME_OVERHEAD, FRAME_RECORD, FRAME_STRING, HEADER_LEN, MAGIC,
    MAX_FRAME_LEN, TRAILER_LEN, frame_check,
};
use crate::{Error, Result};

/// The schema version written by this module.
pub const SCHEMA_VERSION: u32 = 2;

/// Registry code of the one-loop QCD basis.
pub const CODE_QCD_ONE_LOOP: u16 = 16;
/// Registry code of the two-loop QCD basis.
pub const CODE_QCD_TWO_LOOP: u16 = 17;

/// The shape and identity of a family as a version-2 file declares it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Layout {
    /// Registry code.
    pub code: u16,
    /// Short name, e.g. `qcd-2l`.
    pub name: String,
    /// Names of the coordinates, in record order.
    pub coordinates: Vec<String>,
    /// Number of registered square roots.
    pub roots: usize,
    /// Number of masters.
    pub masters: usize,
    /// Power of `eps` of the first stored order.
    pub leading: i8,
    /// Number of stored orders.
    pub orders: usize,
    /// Number of cell polynomials (signs stored per record).
    pub cell_polynomials: usize,
    /// Identity of the cell polynomials: the first 8 bytes of their fingerprint
    /// ([`crate::masters::singular::SingularSet::cell_id`]).
    pub cell_set: [u8; 8],
    /// Mathematical fingerprint (64 hexadecimal digits).
    pub fingerprint: String,
}

impl Layout {
    /// The layout of a QCD system: coordinates `pp4, s, t`, `eps^0..eps^5`, the factors
    /// of the system's singular set as cell polynomials.
    pub fn qcd(system: crate::masters::System) -> Result<Layout> {
        let document = system.document()?;
        let singular = crate::masters::singular::SingularSet::of(system)?;
        Ok(Layout {
            code: match system {
                crate::masters::System::OneLoop => CODE_QCD_ONE_LOOP,
                crate::masters::System::TwoLoop => CODE_QCD_TWO_LOOP,
            },
            name: system.name().to_owned(),
            coordinates: document.variables.clone(),
            roots: document.roots.len(),
            masters: document.masters.len(),
            leading: 0,
            orders: document.orders,
            cell_polynomials: singular.len(),
            cell_set: singular.cell_id(),
            fingerprint: system.fingerprint()?.to_owned(),
        })
    }

    /// The layout registered under `code` in this build.
    pub fn for_code(code: u16) -> Result<Layout> {
        match code {
            CODE_QCD_ONE_LOOP => Layout::qcd(crate::masters::System::OneLoop),
            CODE_QCD_TWO_LOOP => Layout::qcd(crate::masters::System::TwoLoop),
            1 | 2 => Err(Error::Unsupported(
                "the electroweak families are stored in schema version 1".into(),
            )),
            _ => Err(Error::Cache(format!("unknown family code {code}"))),
        }
    }

    fn sheet_bytes(&self) -> usize {
        self.roots.div_ceil(8)
    }

    fn cell_bytes(&self) -> usize {
        (2 * self.cell_polynomials).div_ceil(8)
    }

    /// The 128-byte header of a file of this family.
    pub fn header(&self) -> Result<[u8; HEADER_LEN as usize]> {
        if self.fingerprint.len() > 64
            || self.coordinates.len() > 255
            || self.roots > 255
            || self.masters > usize::from(u16::MAX)
            || self.orders > 255
            || self.cell_polynomials > 255
        {
            return Err(Error::InvalidInput(format!("layout of {} does not fit a header", self.name)));
        }
        let mut header = [0u8; HEADER_LEN as usize];
        header[..8].copy_from_slice(MAGIC);
        header[8..12].copy_from_slice(&SCHEMA_VERSION.to_le_bytes());
        header[12..14].copy_from_slice(&self.code.to_le_bytes());
        header[14] = self.coordinates.len() as u8;
        header[15] = self.roots as u8;
        header[16..18].copy_from_slice(&(self.masters as u16).to_le_bytes());
        header[18] = self.leading as u8;
        header[19] = self.orders as u8;
        header[20..22].copy_from_slice(&(self.fingerprint.len() as u16).to_le_bytes());
        header[22..22 + self.fingerprint.len()].copy_from_slice(self.fingerprint.as_bytes());
        header[86..94].copy_from_slice(&self.cell_set);
        header[95] = self.cell_polynomials as u8;
        Ok(finish_header(header))
    }
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

/// Write the BLAKE3 of bytes `0..96` at `96..128`.
fn finish_header(mut header: [u8; HEADER_LEN as usize]) -> [u8; HEADER_LEN as usize] {
    let digest = blake3::hash(&header[..96]);
    header[96..].copy_from_slice(digest.as_bytes());
    header
}

/// Parse a version-2 header and return the layout it declares, checked against this
/// build's registry.
pub fn parse_header(header: &[u8]) -> Result<Layout> {
    let bad = |what: &str| Error::Cache(format!("bank header: {what}"));
    if header.len() < HEADER_LEN as usize || &header[..8] != MAGIC {
        return Err(bad("not a pp_hj point bank"));
    }
    let version = u32::from_le_bytes(header[8..12].try_into().expect("four bytes"));
    if version != SCHEMA_VERSION {
        return Err(bad(&format!("schema version {version}, expected {SCHEMA_VERSION}")));
    }
    if blake3::hash(&header[..96]).as_bytes() != &header[96..128] {
        return Err(bad("header hash mismatch"));
    }
    let code = u16::from_le_bytes([header[12], header[13]]);
    let expected = Layout::for_code(code)?;
    let length = usize::from(u16::from_le_bytes([header[20], header[21]]));
    if length > 64 {
        return Err(bad("fingerprint too long"));
    }
    let fingerprint = std::str::from_utf8(&header[22..22 + length]).map_err(|_| bad("fingerprint"))?;
    if header[22 + length..86].iter().any(|&b| b != 0) || header[94] != 0 {
        return Err(bad("non-zero padding"));
    }
    let declared = Layout {
        code,
        name: expected.name.clone(),
        coordinates: expected.coordinates.clone(),
        roots: usize::from(header[15]),
        masters: usize::from(u16::from_le_bytes([header[16], header[17]])),
        leading: header[18] as i8,
        orders: usize::from(header[19]),
        cell_polynomials: usize::from(header[95]),
        cell_set: header[86..94].try_into().expect("eight bytes"),
        fingerprint: fingerprint.to_owned(),
    };
    if usize::from(header[14]) != expected.coordinates.len() || declared != expected {
        let cells = if (declared.cell_polynomials, declared.cell_set) != (expected.cell_polynomials, expected.cell_set) {
            format!(
                "; its {} cell polynomials ({}) are not this build's {} ({}): convert it again",
                declared.cell_polynomials,
                hex(&declared.cell_set),
                expected.cell_polynomials,
                hex(&expected.cell_set)
            )
        } else {
            String::new()
        };
        return Err(bad(&format!(
            "the file declares a {} layout or fingerprint other than this build's ({} masters, \
             {} roots, fingerprint {}){cells}",
            expected.name, expected.masters, expected.roots, expected.fingerprint
        )));
    }
    Ok(declared)
}

/// One record: the coefficients of `orders` powers of `eps` of every master at one point.
#[derive(Clone, Debug, PartialEq)]
pub struct Record {
    /// The point, one exact rational per coordinate of the layout.
    pub point: Vec<Rational>,
    /// Per registered root: `true` if on the sheet opposite to the principal one.
    pub root_sheets: Vec<bool>,
    /// Per cell polynomial: its sign at the point (`-1, 0, 1`).
    pub cell: Vec<i8>,
    /// `coefficients[k][i]`: coefficient of `eps^(leading + k)` of master `i`.
    pub coefficients: Vec<Vec<Complex<Float>>>,
    /// Absolute error estimates, same shape.
    pub errors: Vec<Vec<Float>>,
    /// `d` with `error <= 10^-d max(1, |value|)` for every coefficient.
    pub verified_digits: u32,
    /// Free text.
    pub provenance: String,
}

/// The metadata of a record kept in the index.
#[derive(Clone, Debug, PartialEq)]
pub struct Head {
    /// The point.
    pub point: Vec<Rational>,
    /// Root sheets, packed.
    pub sheets: Vec<u8>,
    /// Cell signs, packed (two bits per polynomial: sign + 1).
    pub cell: Vec<u8>,
    /// Verified digits.
    pub verified_digits: u32,
    /// Hash of the provenance text.
    pub provenance: u64,
    /// Binary precision of every coefficient part.
    pub bits: u32,
    /// Upper bound of the largest error, in double precision.
    pub max_error: f64,
}

impl Head {
    /// The cell signs.
    pub fn cell_signs(&self, layout: &Layout) -> Vec<i8> {
        unpack_cell(&self.cell, layout.cell_polynomials)
    }
}

fn pack_bits(values: impl Iterator<Item = u8>, width: u32, bytes: usize) -> Vec<u8> {
    let mut out = vec![0u8; bytes];
    for (position, value) in values.enumerate() {
        let bit = position * width as usize;
        out[bit / 8] |= value << (bit % 8);
    }
    out
}

fn unpack_cell(bytes: &[u8], count: usize) -> Vec<i8> {
    (0..count)
        .map(|k| ((bytes[2 * k / 8] >> (2 * k % 8)) & 3) as i8 - 1)
        .collect()
}

fn pack_sheets(layout: &Layout, sheets: &[bool]) -> Vec<u8> {
    pack_bits(sheets.iter().map(|&s| u8::from(s)), 1, layout.sheet_bytes())
}

fn pack_cell(layout: &Layout, cell: &[i8]) -> Vec<u8> {
    pack_bits(cell.iter().map(|&s| (s + 1) as u8), 2, layout.cell_bytes())
}

fn read_identity(reader: &mut Reader<'_>, layout: &Layout) -> Result<(Vec<Rational>, Vec<u8>, Vec<u8>)> {
    let point = (0..layout.coordinates.len())
        .map(|_| read_rational(reader))
        .collect::<Result<Vec<_>>>()?;
    let sheets = reader.bytes(layout.sheet_bytes())?.to_vec();
    let used = layout.roots % 8;
    if used != 0 && sheets.last().is_some_and(|&b| b >> used != 0) {
        return Err(corrupt("root-sheet bits beyond the number of roots"));
    }
    let cell = reader.bytes(layout.cell_bytes())?.to_vec();
    for k in 0..layout.cell_polynomials {
        if (cell[2 * k / 8] >> (2 * k % 8)) & 3 == 3 {
            return Err(corrupt("invalid cell sign"));
        }
    }
    let used = (2 * layout.cell_polynomials) % 8;
    if used != 0 && cell.last().is_some_and(|&b| b >> used != 0) {
        return Err(corrupt("cell bits beyond the number of cell polynomials"));
    }
    Ok((point, sheets, cell))
}

fn put_head(out: &mut Vec<u8>, head: &Head) {
    for coordinate in &head.point {
        put_rational(out, coordinate);
    }
    out.extend_from_slice(&head.sheets);
    out.extend_from_slice(&head.cell);
    put_varint(out, u64::from(head.verified_digits));
    out.extend_from_slice(&head.provenance.to_le_bytes());
    put_varint(out, u64::from(head.bits));
    out.extend_from_slice(&head.max_error.to_le_bytes());
}

fn read_head(reader: &mut Reader<'_>, layout: &Layout) -> Result<Head> {
    let (point, sheets, cell) = read_identity(reader, layout)?;
    let verified_digits = read_verified_digits(reader)?;
    let provenance = u64::from_le_bytes(reader.array()?);
    let bits = reader.varint_u32()?;
    let max_error = f64::from_le_bytes(reader.array()?);
    if !(MIN_BITS..=MAX_BITS).contains(&bits) {
        return Err(corrupt(format!("unsupported binary precision {bits}")));
    }
    if !max_error.is_finite() || max_error < 0.0 {
        return Err(corrupt("invalid error bound in the index"));
    }
    Ok(Head {
        point,
        sheets,
        cell,
        verified_digits,
        provenance,
        bits,
        max_error,
    })
}

/// The 8-byte key under which a provenance text is interned in a file.
pub fn provenance_key(text: &str) -> u64 {
    provenance_hash(text)
}

/// Check the shape of a record against a layout.
pub fn validate_shape(layout: &Layout, record: &Record) -> Result<()> {
    let bad = |what: String| Err(Error::InvalidInput(format!("{} record: {what}", layout.name)));
    if record.point.len() != layout.coordinates.len() {
        return bad(format!("{} coordinates", record.point.len()));
    }
    if record.root_sheets.len() != layout.roots {
        return bad(format!("{} root sheets", record.root_sheets.len()));
    }
    if record.cell.len() != layout.cell_polynomials || record.cell.iter().any(|s| !(-1..=1).contains(s)) {
        return bad("cell signs".into());
    }
    if record.coefficients.len() != layout.orders
        || record.coefficients.iter().any(|row| row.len() != layout.masters)
        || record.errors.len() != layout.orders
        || record.errors.iter().any(|row| row.len() != layout.masters)
    {
        return bad(format!("tables must be {} x {}", layout.orders, layout.masters));
    }
    if record.verified_digits > MAX_VERIFIED_DIGITS {
        return bad(format!("{} verified digits claimed", record.verified_digits));
    }
    Ok(())
}

/// Check `error <= 10^-verified_digits * max(1, |value|)` for every coefficient, exactly.
pub fn validate_accuracy(record: &Record) -> Result<()> {
    let scale = Rational::from(Integer::from(10u64).pow(u64::from(record.verified_digits)));
    let one = Rational::one();
    let mut accepted: Option<Float> = None;
    for (order, (values, errors)) in record.coefficients.iter().zip(&record.errors).enumerate() {
        for (master, (value, error)) in values.iter().zip(errors).enumerate() {
            if accepted.as_ref().is_some_and(|bound| error <= bound) && !error.is_negative() {
                continue;
            }
            let exact = error
                .try_to_rational()
                .ok_or_else(|| Error::InvalidInput("an error estimate is not finite".into()))?;
            if exact.is_negative() {
                return Err(Error::InvalidInput(format!(
                    "negative error estimate at order {order}, master {}",
                    master + 1
                )));
            }
            let scaled = &exact * &scale;
            if scaled <= one {
                if accepted.as_ref().is_none_or(|bound| error > bound) {
                    accepted = Some(error.clone());
                }
                continue;
            }
            let part = |x: &Float| {
                x.try_to_rational()
                    .ok_or_else(|| Error::InvalidInput("a coefficient is not finite".into()))
            };
            let (re, im) = (part(&value.re)?, part(&value.im)?);
            if &scaled * &scaled > &(&re * &re) + &(&im * &im) {
                return Err(Error::Accuracy(format!(
                    "error estimate at order {order}, master {} exceeds the claimed {} verified digits",
                    master + 1,
                    record.verified_digits
                )));
            }
        }
    }
    Ok(())
}

/// Encode a record (its coefficient parts are written at their largest precision).
pub fn encode(layout: &Layout, record: &Record) -> Result<(Vec<u8>, Head)> {
    validate_shape(layout, record)?;
    let bits = record
        .coefficients
        .iter()
        .flatten()
        .map(|z| z.re.prec().max(z.im.prec()))
        .max()
        .unwrap_or(MIN_BITS)
        .max(MIN_BITS);
    if bits > MAX_BITS {
        return Err(Error::InvalidInput(format!("precision of {bits} bits is not supported")));
    }
    let mut palette: Vec<Vec<u8>> = Vec::new();
    let mut lookup: HashMap<Vec<u8>, u32> = HashMap::new();
    let mut indices = Vec::with_capacity(layout.orders * layout.masters);
    let mut max_error = 0f64;
    for error in record.errors.iter().flatten() {
        let dyadic = dyadic_of(error)?;
        if dyadic.negative && !dyadic.is_zero() {
            return Err(Error::InvalidInput("error estimates must not be negative".into()));
        }
        if !(MIN_BITS..=MAX_BITS).contains(&error.prec()) {
            return Err(Error::InvalidInput("unsupported error precision".into()));
        }
        let mut entry = Vec::with_capacity(dyadic.mantissa.len() + 8);
        put_varint(&mut entry, u64::from(error.prec()));
        put_zigzag(&mut entry, dyadic.exponent);
        put_dyadic(&mut entry, &dyadic, dyadic.exponent);
        let next = palette.len() as u32;
        let index = *lookup.entry(entry.clone()).or_insert_with(|| {
            palette.push(entry);
            max_error = max_error.max(upper_f64(error));
            next
        });
        indices.push(index);
    }
    let mut parts = Vec::with_capacity(2 * layout.orders * layout.masters);
    for value in record.coefficients.iter().flatten() {
        parts.push(dyadic_of(&value.re)?);
        parts.push(dyadic_of(&value.im)?);
    }
    for part in &parts {
        if !part.is_zero() && 8 * part.mantissa.len() as u64 > u64::from(bits) + 7 {
            return Err(Error::InvalidInput("a mantissa exceeds the record precision".into()));
        }
    }
    let exponent_base = parts
        .iter()
        .filter(|d| !d.is_zero())
        .map(|d| d.exponent)
        .min()
        .unwrap_or(0);
    let head = Head {
        point: record.point.iter().map(canonical_rational).collect(),
        sheets: pack_sheets(layout, &record.root_sheets),
        cell: pack_cell(layout, &record.cell),
        verified_digits: record.verified_digits,
        provenance: provenance_hash(&record.provenance),
        bits,
        max_error,
    };
    let mut out = Vec::with_capacity(parts.iter().map(|d| d.mantissa.len() + 2).sum::<usize>() + 256);
    for coordinate in &head.point {
        put_rational(&mut out, coordinate);
    }
    out.extend_from_slice(&head.sheets);
    out.extend_from_slice(&head.cell);
    put_varint(&mut out, u64::from(head.verified_digits));
    out.extend_from_slice(&head.provenance.to_le_bytes());
    put_varint(&mut out, u64::from(bits));
    put_varint(&mut out, palette.len() as u64);
    for entry in &palette {
        out.extend_from_slice(entry);
    }
    pack_indices(&mut out, &indices, index_width(palette.len()));
    put_zigzag(&mut out, exponent_base);
    for part in &parts {
        put_dyadic(&mut out, part, exponent_base);
    }
    Ok((out, head))
}

struct ErrorSection {
    palette: Vec<Float>,
    indices: Vec<u32>,
    max_error: f64,
}

fn read_errors(reader: &mut Reader<'_>, count: usize) -> Result<ErrorSection> {
    let palette_len = usize::try_from(reader.varint()?).map_err(|_| corrupt("error palette too long"))?;
    if palette_len == 0 || palette_len > count {
        return Err(corrupt("invalid error palette length"));
    }
    let mut palette = Vec::with_capacity(palette_len);
    let mut max_error = 0f64;
    for _ in 0..palette_len {
        let bits = reader.varint_u32()?;
        let exponent = reader.zigzag()?;
        let (negative, mantissa, absolute) = read_dyadic(reader, exponent)?;
        if absolute != if mantissa.is_empty() { 0 } else { exponent }
            || (mantissa.is_empty() && exponent != 0)
        {
            return Err(corrupt("error exponent is not canonical"));
        }
        if negative && !mantissa.is_empty() {
            return Err(corrupt("negative error estimate"));
        }
        let value = float_of(negative, mantissa, exponent, bits)?;
        max_error = max_error.max(upper_f64(&value));
        palette.push(value);
    }
    let indices = unpack_indices(reader, count, index_width(palette_len))?;
    let mut used = vec![false; palette_len];
    let mut next_new = 0usize;
    for &index in &indices {
        let index = index as usize;
        if index >= palette_len {
            return Err(corrupt("error index outside the palette"));
        }
        if !used[index] {
            if index != next_new {
                return Err(corrupt("error palette is not in order of first use"));
            }
            used[index] = true;
            next_new += 1;
        }
    }
    if next_new != palette_len {
        return Err(corrupt("unused entry in the error palette"));
    }
    Ok(ErrorSection {
        palette,
        indices,
        max_error,
    })
}

/// Decode the metadata of a payload.
pub fn decode_head(layout: &Layout, payload: &[u8]) -> Result<Head> {
    let mut reader = Reader::new(payload);
    let (point, sheets, cell) = read_identity(&mut reader, layout)?;
    let verified_digits = read_verified_digits(&mut reader)?;
    let provenance = u64::from_le_bytes(reader.array()?);
    let bits = reader.varint_u32()?;
    if !(MIN_BITS..=MAX_BITS).contains(&bits) {
        return Err(corrupt(format!("unsupported binary precision {bits}")));
    }
    let errors = read_errors(&mut reader, layout.orders * layout.masters)?;
    Ok(Head {
        point,
        sheets,
        cell,
        verified_digits,
        provenance,
        bits,
        max_error: errors.max_error,
    })
}

/// Decode a payload; `provenance` resolves the provenance hash.
pub fn decode(layout: &Layout, payload: &[u8], provenance: &dyn Fn(u64) -> Option<String>) -> Result<Record> {
    let mut reader = Reader::new(payload);
    let (point, sheets, cell) = read_identity(&mut reader, layout)?;
    let verified_digits = read_verified_digits(&mut reader)?;
    let provenance_key = u64::from_le_bytes(reader.array()?);
    let bits = reader.varint_u32()?;
    if !(MIN_BITS..=MAX_BITS).contains(&bits) {
        return Err(corrupt(format!("unsupported binary precision {bits}")));
    }
    let section = read_errors(&mut reader, layout.orders * layout.masters)?;
    let errors = section
        .indices
        .chunks(layout.masters)
        .map(|row| row.iter().map(|&i| section.palette[i as usize].clone()).collect())
        .collect();
    let exponent_base = reader.zigzag()?;
    if exponent_base.abs() > MAX_EXPONENT {
        return Err(corrupt("binary exponent out of range"));
    }
    let mut minimum: Option<i64> = None;
    let mut coefficients = Vec::with_capacity(layout.orders);
    for _ in 0..layout.orders {
        let mut row = Vec::with_capacity(layout.masters);
        for _ in 0..layout.masters {
            let mut part = || -> Result<Float> {
                let (negative, mantissa, exponent) = read_dyadic(&mut reader, exponent_base)?;
                if !mantissa.is_empty() {
                    minimum = Some(minimum.map_or(exponent, |m| m.min(exponent)));
                }
                float_of(negative, mantissa, exponent, bits)
            };
            let re = part()?;
            let im = part()?;
            row.push(Complex::new(re, im));
        }
        coefficients.push(row);
    }
    if minimum.unwrap_or(0) != exponent_base {
        return Err(corrupt("exponent base is not canonical"));
    }
    if !reader.is_finished() {
        return Err(corrupt("trailing bytes after the coefficients"));
    }
    let provenance = provenance(provenance_key).ok_or_else(|| {
        Error::Cache(format!("provenance text {provenance_key:016x} is not defined in the bank"))
    })?;
    Ok(Record {
        point,
        root_sheets: (0..layout.roots).map(|k| sheets[k / 8] >> (k % 8) & 1 == 1).collect(),
        cell: unpack_cell(&cell, layout.cell_polynomials),
        coefficients,
        errors,
        verified_digits,
        provenance,
    })
}

/// One entry of the index of a file.
#[derive(Clone, Debug)]
pub struct IndexEntry {
    /// Offset of the payload in the file.
    pub offset: u64,
    /// Length of the payload.
    pub length: u32,
    /// Frame check (content identity) of the payload.
    pub check: [u8; 16],
    /// Metadata.
    pub head: Head,
}

fn footer_payload(strings: &[(u64, String)], records: &[IndexEntry]) -> Vec<u8> {
    let mut out = Vec::new();
    put_varint(&mut out, strings.len() as u64);
    for (hash, text) in strings {
        out.extend_from_slice(&hash.to_le_bytes());
        put_varint(&mut out, text.len() as u64);
        out.extend_from_slice(text.as_bytes());
    }
    put_varint(&mut out, records.len() as u64);
    let mut end = HEADER_LEN;
    for record in records {
        let start = record.offset - 1 - 4;
        put_varint(&mut out, start - end);
        put_varint(&mut out, u64::from(record.length));
        out.extend_from_slice(&record.check);
        put_head(&mut out, &record.head);
        end = record.offset + u64::from(record.length) + 16;
    }
    out
}

/// Summary of a written file.
#[derive(Clone, Debug, serde::Serialize)]
pub struct WriteReport {
    /// The file.
    pub path: PathBuf,
    /// Records written.
    pub records: usize,
    /// File size in bytes.
    pub bytes: u64,
}

/// A sequential writer of a new file. Records are appended in the order given; the file
/// appears under its name only when [`Writer::finish`] seals it.
pub struct Writer {
    layout: Layout,
    header: [u8; HEADER_LEN as usize],
    path: PathBuf,
    temporary: PathBuf,
    out: BufWriter<File>,
    offset: u64,
    strings: Vec<(u64, String)>,
    known: HashMap<u64, String>,
    records: Vec<IndexEntry>,
    identities: HashMap<Vec<u8>, usize>,
}

impl Writer {
    /// Start a new file at `path` (written to `<path>.tmp-<pid>` until sealed).
    pub fn create(path: &Path, layout: &Layout) -> Result<Writer> {
        let header = layout.header()?;
        let temporary = path.with_extension(format!(
            "{}.tmp-{}",
            path.extension().and_then(|e| e.to_str()).unwrap_or(""),
            std::process::id()
        ));
        let file = File::create(&temporary)?;
        let mut out = BufWriter::with_capacity(1 << 22, file);
        out.write_all(&header)?;
        Ok(Writer {
            layout: layout.clone(),
            header,
            path: path.to_owned(),
            temporary,
            out,
            offset: HEADER_LEN,
            strings: Vec::new(),
            known: HashMap::new(),
            records: Vec::new(),
            identities: HashMap::new(),
        })
    }

    /// The layout of the file.
    pub fn layout(&self) -> &Layout {
        &self.layout
    }

    fn frame(&mut self, kind: u8, payload: &[u8]) -> Result<(u64, [u8; 16])> {
        if payload.len() as u64 > u64::from(MAX_FRAME_LEN) {
            return Err(Error::InvalidInput("record too large for a frame".into()));
        }
        let check = frame_check(kind, payload);
        self.out.write_all(&[kind])?;
        self.out.write_all(&(payload.len() as u32).to_le_bytes())?;
        let start = self.offset + 1 + 4;
        self.out.write_all(payload)?;
        self.out.write_all(&check)?;
        self.offset += FRAME_OVERHEAD + payload.len() as u64;
        Ok((start, check))
    }

    /// Append an encoded record ([`encode`]) with its provenance text. A second record at
    /// the same point and root sheets is refused.
    pub fn add_encoded(&mut self, payload: &[u8], head: Head, provenance: &str) -> Result<()> {
        let hash = provenance_hash(provenance);
        if head.provenance != hash {
            return Err(Error::InvalidInput("provenance text does not match the record".into()));
        }
        let mut identity = Vec::new();
        for coordinate in &head.point {
            put_rational(&mut identity, coordinate);
        }
        identity.extend_from_slice(&head.sheets);
        if self.identities.contains_key(&identity) {
            return Err(Error::InvalidInput(format!(
                "two records at the point ({})",
                head.point.iter().map(|v| v.to_string()).collect::<Vec<_>>().join(", ")
            )));
        }
        match self.known.get(&hash) {
            Some(text) if text != provenance => {
                return Err(Error::InvalidInput("provenance hash collision".into()));
            }
            Some(_) => {}
            None => {
                self.frame(FRAME_STRING, provenance.as_bytes())?;
                self.known.insert(hash, provenance.to_owned());
                self.strings.push((hash, provenance.to_owned()));
            }
        }
        let (offset, check) = self.frame(FRAME_RECORD, payload)?;
        self.identities.insert(identity, self.records.len());
        self.records.push(IndexEntry {
            offset,
            length: payload.len() as u32,
            check,
            head,
        });
        Ok(())
    }

    /// Encode and append a record.
    pub fn add(&mut self, record: &Record) -> Result<()> {
        let (payload, head) = encode(&self.layout, record)?;
        self.add_encoded(&payload, head, &record.provenance)
    }

    /// Number of records written so far.
    pub fn len(&self) -> usize {
        self.records.len()
    }

    /// Whether no record was written yet.
    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    /// Write footer and trailer, sync, and rename the file into place.
    pub fn finish(mut self) -> Result<WriteReport> {
        let footer = footer_payload(&self.strings, &self.records);
        let footer_offset = self.offset;
        self.out.write_all(&[FRAME_FOOTER])?;
        self.out.write_all(&(footer.len() as u64).to_le_bytes())?;
        self.out.write_all(&footer)?;
        let mut hasher = blake3::Hasher::new();
        hasher.update(&self.header);
        hasher.update(&footer);
        self.out.write_all(&footer_offset.to_le_bytes())?;
        self.out.write_all(hasher.finalize().as_bytes())?;
        self.out.write_all(END_MAGIC)?;
        let file = self.out.into_inner().map_err(|e| Error::Io(e.into_error()))?;
        file.sync_all()?;
        let bytes = file.metadata()?.len();
        drop(file);
        std::fs::rename(&self.temporary, &self.path)?;
        Ok(WriteReport {
            path: self.path,
            records: self.records.len(),
            bytes,
        })
    }
}

/// Where the bytes of a sealed file are: a file on disk, or bytes inside the library (the
/// embedded QCD node banks, [`super::lookup::embedded_qcd_files`]).
enum Source {
    File(File),
    Static(&'static [u8]),
}

fn read_at(source: &Source, buffer: &mut [u8], offset: u64) -> Result<()> {
    let truncated = || Error::Cache(format!("bank file truncated at offset {offset}"));
    match source {
        Source::File(file) => {
            use std::os::unix::fs::FileExt;
            file.read_exact_at(buffer, offset).map_err(|error| {
                if error.kind() == std::io::ErrorKind::UnexpectedEof { truncated() } else { Error::Io(error) }
            })
        }
        Source::Static(bytes) => {
            let start = usize::try_from(offset).map_err(|_| truncated())?;
            let end = start.checked_add(buffer.len()).ok_or_else(truncated)?;
            buffer.copy_from_slice(bytes.get(start..end).ok_or_else(truncated)?);
            Ok(())
        }
    }
}

/// A sealed version-2 file, opened lazily.
pub struct BankFile {
    /// The layout declared by the file (equal to this build's).
    pub layout: Layout,
    /// The index, in file order.
    pub index: Vec<IndexEntry>,
    strings: HashMap<u64, String>,
    file: Source,
    path: PathBuf,
    size: u64,
    footer_offset: u64,
}

impl BankFile {
    /// Open a file: read and verify header, trailer and footer. A path that names an
    /// embedded QCD node bank ([`super::lookup::embedded_qcd_file`]) opens that one, from
    /// the bytes inside the library.
    pub fn open(path: &Path) -> Result<BankFile> {
        if let Some(bytes) = super::lookup::embedded_qcd_file(path) {
            return Self::from_static(bytes, path);
        }
        let file = File::open(path)?;
        let size = file.metadata()?.len();
        Self::from_source(Source::File(file), size, path)
    }

    /// Open a sealed file held in memory for the lifetime of the program; `label` stands
    /// for its path in messages.
    pub fn from_static(bytes: &'static [u8], label: &Path) -> Result<BankFile> {
        Self::from_source(Source::Static(bytes), bytes.len() as u64, label)
    }

    fn from_source(file: Source, size: u64, path: &Path) -> Result<BankFile> {
        if size < HEADER_LEN + 9 + TRAILER_LEN {
            return Err(Error::Cache(format!("{}: too short for a sealed bank", path.display())));
        }
        let mut header = [0u8; HEADER_LEN as usize];
        read_at(&file, &mut header, 0)?;
        let layout = parse_header(&header)?;
        let mut trailer = [0u8; TRAILER_LEN as usize];
        read_at(&file, &mut trailer, size - TRAILER_LEN)?;
        if &trailer[40..] != END_MAGIC {
            return Err(Error::Cache(format!("{}: not sealed (no trailer)", path.display())));
        }
        let footer_offset = u64::from_le_bytes(trailer[..8].try_into().expect("eight bytes"));
        if footer_offset < HEADER_LEN || footer_offset + 9 > size - TRAILER_LEN {
            return Err(Error::Cache(format!("{}: footer offset out of range", path.display())));
        }
        let mut prefix = [0u8; 9];
        read_at(&file, &mut prefix, footer_offset)?;
        let length = u64::from_le_bytes(prefix[1..].try_into().expect("eight bytes"));
        if prefix[0] != FRAME_FOOTER || footer_offset + 9 + length != size - TRAILER_LEN {
            return Err(Error::Cache(format!("{}: damaged footer frame", path.display())));
        }
        let length = usize::try_from(length)
            .map_err(|_| Error::Cache(format!("{}: footer too large for this platform", path.display())))?;
        let mut footer = vec![0u8; length];
        read_at(&file, &mut footer, footer_offset + 9)?;
        let mut hasher = blake3::Hasher::new();
        hasher.update(&header);
        hasher.update(&footer);
        if hasher.finalize().as_bytes() != &trailer[8..40] {
            return Err(Error::Cache(format!("{}: footer hash mismatch", path.display())));
        }
        let mut reader = Reader::new(&footer);
        let string_count = reader.varint()?;
        let mut strings = HashMap::new();
        for _ in 0..string_count {
            let hash = u64::from_le_bytes(reader.array()?);
            let length = usize::try_from(reader.varint()?).map_err(|_| corrupt("string length"))?;
            let text = std::str::from_utf8(reader.bytes(length)?)
                .map_err(|_| corrupt("provenance text is not UTF-8"))?
                .to_owned();
            if provenance_hash(&text) != hash {
                return Err(corrupt("provenance hash mismatch"));
            }
            strings.insert(hash, text);
        }
        let record_count = reader.varint()?;
        let mut index = Vec::with_capacity(record_count.min(1 << 24) as usize);
        let mut end = HEADER_LEN;
        for _ in 0..record_count {
            let gap = reader.varint()?;
            let length = reader.varint_u32()?;
            // the writer's bound; with it the frame length fits the address space of every
            // platform
            if length > MAX_FRAME_LEN {
                return Err(corrupt("record frame longer than the format allows"));
            }
            let check: [u8; 16] = reader.array()?;
            let head = read_head(&mut reader, &layout)?;
            let start = end
                .checked_add(gap)
                .ok_or_else(|| corrupt("record offset overflows"))?;
            let offset = start + 1 + 4;
            let next = offset + u64::from(length) + 16;
            if next > footer_offset {
                return Err(corrupt("record frame beyond the footer"));
            }
            if !strings.contains_key(&head.provenance) {
                return Err(corrupt("record refers to an unknown provenance text"));
            }
            index.push(IndexEntry {
                offset,
                length,
                check,
                head,
            });
            end = next;
        }
        if !reader.is_finished() {
            return Err(corrupt("trailing bytes in the footer"));
        }
        Ok(BankFile {
            layout,
            index,
            strings,
            file,
            path: path.to_owned(),
            size,
            footer_offset,
        })
    }

    /// Number of records.
    pub fn len(&self) -> usize {
        self.index.len()
    }

    /// Whether the file holds no record.
    pub fn is_empty(&self) -> bool {
        self.index.is_empty()
    }

    /// File size in bytes.
    pub fn size(&self) -> u64 {
        self.size
    }

    /// The provenance texts of the file.
    pub fn provenance_texts(&self) -> impl Iterator<Item = &str> {
        self.strings.values().map(String::as_str)
    }

    /// The payload of record `i`, checked against the index.
    pub fn payload(&self, i: usize) -> Result<Vec<u8>> {
        let entry = &self.index[i];
        let mut frame = vec![0u8; 5 + entry.length as usize + 16];
        read_at(&self.file, &mut frame, entry.offset - 5)?;
        if frame[0] != FRAME_RECORD
            || u32::from_le_bytes(frame[1..5].try_into().expect("four bytes")) != entry.length
        {
            return Err(Error::Cache(format!("{}: record frame {i} does not match the index", self.path.display())));
        }
        let payload = frame[5..5 + entry.length as usize].to_vec();
        if frame_check(FRAME_RECORD, &payload) != entry.check || frame[5 + entry.length as usize..] != entry.check {
            return Err(Error::Cache(format!("{}: record {i} fails its check", self.path.display())));
        }
        Ok(payload)
    }

    /// Record `i`, decoded; its head must equal the index entry.
    pub fn record(&self, i: usize) -> Result<Record> {
        let payload = self.payload(i)?;
        let head = decode_head(&self.layout, &payload)?;
        if head != self.index[i].head {
            return Err(Error::Cache(format!("{}: record {i} disagrees with the index", self.path.display())));
        }
        decode(&self.layout, &payload, &|hash| self.strings.get(&hash).cloned())
    }

    /// The index of the first record at `point` (points only; the root sheets of a
    /// record are not compared).
    pub fn find(&self, point: &[Rational]) -> Option<usize> {
        self.index.iter().position(|entry| entry.head.point == point)
    }

    /// The records with the same first coordinate as `target` (the mass ratio `pp4` for
    /// the QCD families) and, if `cell` is given, the same cell, nearest first by the
    /// Euclidean distance of `asinh` of the other coordinates (a logarithmic scale away
    /// from zero), with that distance. For the QCD families (coordinates `pp4, s, t`) the
    /// third Mandelstam invariant `u = pp4 - s - t` counts as well, so the distance is
    /// symmetric in `t` and `u` and a record near in energy but at a very different angle
    /// (near `z -> 1`, where `u -> 0`) is not taken for a near one.
    ///
    /// This is an ordering of candidates, not a choice of transport source: equal cells
    /// do not guarantee that the straight segment avoids the singular set. For the QCD
    /// families, [`crate::masters::singular::select_source`] makes the choice.
    pub fn candidates(&self, target: &[Rational], cell: Option<&[i8]>) -> Vec<(usize, f64)> {
        let with_u = self.layout.coordinates.iter().map(String::as_str).eq(["pp4", "s", "t"]);
        let scaled = |point: &[Rational]| -> Vec<f64> {
            let mut x: Vec<f64> = point[1..].iter().map(|v| v.to_f64().asinh()).collect();
            if with_u && point.len() == 3 {
                x.push((&(&point[0] - &point[1]) - &point[2]).to_f64().asinh());
            }
            x
        };
        let goal = scaled(target);
        let packed = cell.map(|c| pack_cell(&self.layout, c));
        let mut candidates: Vec<(usize, f64)> = self
            .index
            .iter()
            .enumerate()
            .filter(|(_, entry)| entry.head.point[0] == target[0])
            .filter(|(_, entry)| packed.as_ref().is_none_or(|p| &entry.head.cell == p))
            .map(|(i, entry)| {
                let x = scaled(&entry.head.point);
                let distance = x.iter().zip(&goal).map(|(a, b)| (a - b) * (a - b)).sum::<f64>().sqrt();
                (i, distance)
            })
            .collect();
        candidates.sort_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)));
        candidates
    }

    /// Read the provenance frames from `position` up to `end`; each must be listed in the
    /// footer and appear once.
    fn read_string_frames(&self, position: &mut u64, end: u64, before: &str, seen: &mut HashSet<u64>) -> Result<()> {
        while *position < end {
            if *position + 5 > end {
                return Err(corrupt(format!("stray bytes {before}")));
            }
            let mut prefix = [0u8; 5];
            read_at(&self.file, &mut prefix, *position)?;
            let length = u32::from_le_bytes(prefix[1..].try_into().expect("four bytes")) as u64;
            if prefix[0] != FRAME_STRING {
                return Err(corrupt(format!("unexpected frame kind {} {before}", prefix[0])));
            }
            if *position + FRAME_OVERHEAD + length > end {
                return Err(corrupt(format!("a provenance frame overlaps the next frame {before}")));
            }
            let mut body = vec![0u8; length as usize + 16];
            read_at(&self.file, &mut body, *position + 5)?;
            let text = &body[..length as usize];
            if frame_check(FRAME_STRING, text) != body[length as usize..] {
                return Err(corrupt("provenance frame fails its check"));
            }
            let text = std::str::from_utf8(text).map_err(|_| corrupt("provenance text is not UTF-8"))?;
            let hash = provenance_hash(text);
            if self.strings.get(&hash).map(String::as_str) != Some(text) {
                return Err(corrupt(format!("a provenance frame {before} is not in the footer")));
            }
            if !seen.insert(hash) {
                return Err(corrupt(format!("a provenance text is written twice ({before})")));
            }
            *position += FRAME_OVERHEAD + length;
        }
        Ok(())
    }

    /// Read every frame in order, compare it with the index, decode every record and check
    /// its accuracy claim. Every byte between the header and the footer must belong to a
    /// record frame of the index or to a provenance frame whose text the footer lists, and
    /// every text the footer lists must have its frame, before the first record that uses
    /// it.
    pub fn verify(&self) -> Result<VerifyReport> {
        let mut digits: BTreeMap<u32, usize> = BTreeMap::new();
        let mut position = HEADER_LEN;
        let mut seen: HashSet<u64> = HashSet::new();
        for (i, entry) in self.index.iter().enumerate() {
            let start = entry.offset - 5;
            self.read_string_frames(&mut position, start, &format!("before record {i}"), &mut seen)?;
            if position != start {
                return Err(corrupt(format!("record {i} does not start where the index says")));
            }
            if !seen.contains(&entry.head.provenance) {
                return Err(corrupt(format!("record {i} precedes the frame of its provenance text")));
            }
            let record = self.record(i)?;
            validate_shape(&self.layout, &record)?;
            validate_accuracy(&record)?;
            *digits.entry(record.verified_digits).or_insert(0) += 1;
            position = entry.offset + u64::from(entry.length) + 16;
        }
        // Nothing but provenance frames of the footer may follow the last record.
        self.read_string_frames(&mut position, self.footer_offset, "after the last record", &mut seen)?;
        if position != self.footer_offset {
            return Err(corrupt("the frames do not end where the footer starts"));
        }
        if seen.len() != self.strings.len() {
            return Err(corrupt(format!(
                "the footer lists {} provenance texts, the file has frames for {}",
                self.strings.len(),
                seen.len()
            )));
        }
        Ok(VerifyReport {
            records: self.index.len(),
            provenance_texts: seen.len(),
            verified_digits: digits,
        })
    }
}

/// The result of [`BankFile::verify`].
#[derive(Clone, Debug, serde::Serialize)]
pub struct VerifyReport {
    /// Records checked.
    pub records: usize,
    /// Provenance frames checked.
    pub provenance_texts: usize,
    /// Number of records per verified-digit count.
    pub verified_digits: BTreeMap<u32, usize>,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn layout() -> Layout {
        Layout::qcd(crate::masters::System::OneLoop).unwrap()
    }

    /// A sealed file read from memory gives what the same file gives from disk, record by
    /// record, and a truncated one is refused: the shipped one-loop top bank.
    #[test]
    fn a_bank_in_memory_reads_like_the_file() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/cache/qcd/qcd-1l-top.pphj");
        let on_disk = BankFile::open(&path).unwrap();
        let bytes: &'static [u8] = Box::leak(std::fs::read(&path).unwrap().into_boxed_slice());
        let in_memory = BankFile::from_static(bytes, Path::new("memory:qcd-1l-top.pphj")).unwrap();
        assert_eq!((in_memory.len(), in_memory.size()), (on_disk.len(), on_disk.size()));
        assert_eq!(in_memory.len(), 44);
        for i in 0..on_disk.len() {
            assert_eq!(in_memory.index[i].head, on_disk.index[i].head);
            assert_eq!(in_memory.payload(i).unwrap(), on_disk.payload(i).unwrap());
            let (a, b) = (in_memory.record(i).unwrap(), on_disk.record(i).unwrap());
            assert_eq!((&a.point, &a.root_sheets, &a.cell), (&b.point, &b.root_sheets, &b.cell));
            assert_eq!(a.coefficients, b.coefficients);
            assert_eq!(a.errors, b.errors);
            assert_eq!((a.verified_digits, &a.provenance), (b.verified_digits, &b.provenance));
        }
        in_memory.verify().unwrap();
        // every cut of the bytes is refused, with a message that names the label
        for cut in [0, 10, bytes.len() / 2, bytes.len() - 1] {
            let Err(error) = BankFile::from_static(&bytes[..cut], Path::new("memory:cut.pphj")) else {
                panic!("a bank cut at {cut} bytes opened")
            };
            assert!(matches!(error, Error::Cache(_)), "{error}");
        }
        let mut buffer = [0u8; 8];
        assert!(read_at(&Source::Static(bytes), &mut buffer, bytes.len() as u64 - 8).is_ok());
        assert!(read_at(&Source::Static(bytes), &mut buffer, bytes.len() as u64 - 7).is_err());
        assert!(read_at(&Source::Static(bytes), &mut buffer, u64::MAX).is_err());
    }

    /// The embedded QCD node banks (cargo feature `embedded-qcd-bank`) open by their label
    /// and equal the files of the source tree byte for byte.
    #[test]
    fn the_embedded_qcd_banks_open_by_their_label() {
        use crate::cache::{EMBEDDED_QCD_BANK, EMBEDDED_QCD_DIRECTORY, embedded_qcd_file, embedded_qcd_files};
        let files = embedded_qcd_files();
        assert_eq!(files.len(), if EMBEDDED_QCD_BANK { 4 } else { 0 });
        let shipped = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/cache/qcd");
        for (name, bytes) in files {
            assert_eq!(*bytes, &std::fs::read(shipped.join(name)).unwrap()[..], "{name}");
            let label = Path::new(EMBEDDED_QCD_DIRECTORY).join(name);
            assert_eq!(embedded_qcd_file(&label), Some(*bytes));
            let bank = BankFile::open(&label).unwrap();
            assert_eq!(bank.len(), 44, "{name}");
            bank.record(0).unwrap();
        }
        // other paths are files of the file system
        for other in ["embedded:data/cache/qcd/other.pphj", "embedded:data/cache/qcd", "qcd-1l-top.pphj"] {
            assert_eq!(embedded_qcd_file(Path::new(other)), None, "{other}");
        }
        assert!(BankFile::open(Path::new("embedded:data/cache/qcd/other.pphj")).is_err());
    }

    fn float(n: i64, exponent: i64, bits: u32) -> Float {
        let value = if exponent >= 0 {
            Rational::from(Integer::from(n) << exponent as u64)
        } else {
            Rational::from_int_unchecked(Integer::from(n), Integer::one() << (-exponent) as u64)
        };
        Float::from_rational_round(&value, bits, symbolica::domains::backend::float::RoundingDirection::Nearest)
    }

    fn record(seed: i64, s: i64) -> Record {
        let layout = layout();
        let bits = 96;
        let coefficients = (0..layout.orders)
            .map(|k| {
                (0..layout.masters)
                    .map(|i| {
                        if (i + k) % 4 == 0 {
                            Complex::new(float(0, 0, bits), float(0, 0, bits))
                        } else {
                            let n = 1 + 2 * (seed * 7919 + (i as i64) * 104729 + (k as i64) * 13);
                            Complex::new(float(n, -40, bits), float(-(n + 2), -41, bits))
                        }
                    })
                    .collect()
            })
            .collect();
        let errors = (0..layout.orders)
            .map(|k| {
                (0..layout.masters)
                    .map(|i| if (i + k) % 4 == 0 { float(0, 0, 2) } else { float(3, -90, 8) })
                    .collect()
            })
            .collect();
        Record {
            point: vec![Rational::from((12, 23)), Rational::from((s, 7)), Rational::from((-3, 11))],
            root_sheets: (0..layout.roots).map(|k| k == 3).collect(),
            cell: (0..layout.cell_polynomials).map(|k| (k % 3) as i8 - 1).collect(),
            coefficients,
            errors,
            verified_digits: 20,
            provenance: format!("test record {seed}"),
        }
    }

    fn scratch(name: &str) -> PathBuf {
        let directory = std::env::temp_dir().join(format!("pp_hj_v2_{}_{name}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        directory
    }

    #[test]
    fn header_round_trip_and_rejections() {
        let layout = layout();
        let header = layout.header().unwrap();
        assert_eq!(parse_header(&header).unwrap(), layout);
        let mut wrong = header;
        wrong[8] = 1;
        assert!(parse_header(&wrong).is_err(), "schema 1 is not a v2 header");
        let mut tampered = header;
        tampered[30] ^= 1;
        assert!(parse_header(&tampered).is_err(), "header hash");
        let mut other = layout.clone();
        other.fingerprint = "0".repeat(64);
        assert!(parse_header(&other.header().unwrap()).is_err(), "foreign fingerprint");
        let mut code = layout.clone();
        code.code = 99;
        assert!(parse_header(&code.header().unwrap()).is_err(), "unknown family");
        // A file whose cells are another set of polynomials (e.g. converted by an older
        // build) is refused with a clear message.
        let mut cells = layout.clone();
        cells.cell_set[0] ^= 1;
        let message = parse_header(&cells.header().unwrap()).unwrap_err().to_string();
        assert!(message.contains("cell polynomials"), "{message}");
        let mut count = layout.clone();
        count.cell_polynomials = 35;
        assert!(parse_header(&count.header().unwrap()).is_err(), "cell count");
        assert!(Layout::for_code(1).is_err());
    }

    /// The candidate distance counts `u = pp4 - s - t` as well: of two records, the one
    /// nearer in `(s, t)` alone is farther once `u` counts (it lies near `u = 0`, the
    /// target does not), and the order follows `(s, t, u)`.
    #[test]
    fn candidates_count_the_third_invariant() {
        let layout = layout();
        let directory = scratch("candidates_u");
        let path = directory.join("bank.pphj");
        let at = |s: Rational, t: Rational| {
            let mut r = record(1, 9);
            r.point = vec![Rational::from((1, 2)), s, t];
            r
        };
        // target (s, t, u) = (10, -17/2, -1); A = (10, -47/5, -1/10); B = (11, -19/2, -1)
        let a = at(Rational::from(10), Rational::from((-47, 5)));
        let b = at(Rational::from(11), Rational::from((-19, 2)));
        let mut writer = Writer::create(&path, &layout).unwrap();
        writer.add(&a).unwrap();
        writer.add(&b).unwrap();
        writer.finish().unwrap();
        let bank = BankFile::open(&path).unwrap();
        let target = vec![Rational::from((1, 2)), Rational::from(10), Rational::from((-17, 2))];
        let index_a = bank.find(&a.point).unwrap();
        let index_b = bank.find(&b.point).unwrap();
        // in (s, t) alone A is the nearer
        let distance = |p: &[Rational], with_u: bool| -> f64 {
            let mut x: Vec<f64> = p[1..].iter().map(|v| v.to_f64().asinh()).collect();
            let mut y: Vec<f64> = target[1..].iter().map(|v| v.to_f64().asinh()).collect();
            if with_u {
                x.push((&(&p[0] - &p[1]) - &p[2]).to_f64().asinh());
                y.push((&(&target[0] - &target[1]) - &target[2]).to_f64().asinh());
            }
            x.iter().zip(&y).map(|(a, b)| (a - b) * (a - b)).sum::<f64>().sqrt()
        };
        assert!(distance(&a.point, false) < distance(&b.point, false));
        assert!(distance(&a.point, true) > distance(&b.point, true));
        let candidates = bank.candidates(&target, None);
        assert_eq!(candidates.iter().map(|c| c.0).collect::<Vec<_>>(), vec![index_b, index_a]);
        assert!((candidates[0].1 - distance(&b.point, true)).abs() < 1e-12);
        std::fs::remove_dir_all(&directory).unwrap();
    }

    #[test]
    fn records_round_trip_exactly() {
        let layout = layout();
        let original = record(3, 41);
        validate_accuracy(&original).unwrap();
        let (payload, head) = encode(&layout, &original).unwrap();
        assert_eq!(decode_head(&layout, &payload).unwrap(), head);
        let text = original.provenance.clone();
        let decoded = decode(&layout, &payload, &|_| Some(text.clone())).unwrap();
        assert_eq!(decoded, original);
        assert_eq!(head.cell_signs(&layout), original.cell);
        // Same record, same bytes.
        assert_eq!(encode(&layout, &decoded).unwrap().0, payload);
        // An over-claim is refused by the accuracy check.
        let mut claim = original.clone();
        claim.verified_digits = 40;
        assert!(validate_accuracy(&claim).is_err());
        // Wrong shapes are refused.
        let mut shape = original;
        shape.coefficients.pop();
        assert!(encode(&layout, &shape).is_err());
    }

    #[test]
    fn files_round_trip_verify_and_detect_damage() {
        let layout = layout();
        let directory = scratch("files");
        let path = directory.join("bank.pphj");
        let mut writer = Writer::create(&path, &layout).unwrap();
        let records: Vec<Record> = (0..5).map(|i| record(i, 40 + i)).collect();
        for r in &records {
            writer.add(r).unwrap();
        }
        assert!(writer.add(&records[2]).is_err(), "a second record at a point is refused");
        let report = writer.finish().unwrap();
        assert_eq!(report.records, 5);
        let bank = BankFile::open(&path).unwrap();
        assert_eq!(bank.len(), 5);
        for (i, r) in records.iter().enumerate() {
            assert_eq!(&bank.record(i).unwrap(), r);
            assert_eq!(bank.find(&r.point), Some(i));
        }
        let verified = bank.verify().unwrap();
        assert_eq!(verified.records, 5);
        assert_eq!(verified.provenance_texts, 5);
        let target = vec![Rational::from((12, 23)), Rational::from((42, 7)), Rational::from((-3, 11))];
        let candidates = bank.candidates(&target, None);
        assert_eq!(candidates.len(), 5);
        assert_eq!(candidates[0].0, 2);
        assert!(candidates.windows(2).all(|w| w[0].1 <= w[1].1));
        assert!(bank.candidates(&target, Some(&vec![0; layout.cell_polynomials])).is_empty(), "no record in that cell");
        assert_eq!(bank.candidates(&target, Some(&records[0].cell)).len(), 5);
        // Writing the same records again gives the same bytes.
        let again = directory.join("again.pphj");
        let mut writer = Writer::create(&again, &layout).unwrap();
        for r in &records {
            writer.add(r).unwrap();
        }
        writer.finish().unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), std::fs::read(&again).unwrap());
        // A flipped bit in a payload is found when the record is read.
        let mut bytes = std::fs::read(&path).unwrap();
        let offset = bank.index[1].offset as usize + 10;
        bytes[offset] ^= 0x10;
        let damaged = directory.join("damaged.pphj");
        std::fs::write(&damaged, &bytes).unwrap();
        let opened = BankFile::open(&damaged).unwrap();
        assert!(opened.record(1).is_err());
        assert!(opened.verify().is_err());
        // A truncated file is refused at once.
        std::fs::write(&damaged, &bytes[..bytes.len() - 3]).unwrap();
        assert!(BankFile::open(&damaged).is_err());
        // The version-1 reader refuses a version-2 file.
        let v1 = crate::cache::PointBank::new();
        assert!(v1.load(&path).is_err());
        std::fs::remove_dir_all(&directory).unwrap();
    }
    #[test]
    fn verify_accounts_for_every_byte_and_every_provenance_text() {
        let layout = layout();
        let directory = scratch("gaps");
        let records: Vec<Record> = (0..3).map(|i| record(i, 40 + i)).collect();
        // A provenance frame after the last record that the footer does not list.
        let path = directory.join("stray.pphj");
        let mut writer = Writer::create(&path, &layout).unwrap();
        for r in &records {
            writer.add(r).unwrap();
        }
        writer.frame(FRAME_STRING, b"orphan text").unwrap();
        writer.finish().unwrap();
        let bank = BankFile::open(&path).unwrap();
        let message = bank.verify().unwrap_err().to_string();
        assert!(message.contains("after the last record"), "{message}");
        // A text in the footer without its frame.
        let path = directory.join("missing.pphj");
        let mut writer = Writer::create(&path, &layout).unwrap();
        for r in &records {
            writer.add(r).unwrap();
        }
        writer.strings.push((provenance_hash("never written"), "never written".to_owned()));
        writer.finish().unwrap();
        let bank = BankFile::open(&path).unwrap();
        let message = bank.verify().unwrap_err().to_string();
        assert!(message.contains("provenance texts"), "{message}");
        // Bytes that are no frame between the last record and the footer.
        let path = directory.join("junk.pphj");
        let mut writer = Writer::create(&path, &layout).unwrap();
        for r in &records {
            writer.add(r).unwrap();
        }
        writer.out.write_all(&[0u8; 7]).unwrap();
        writer.offset += 7;
        writer.finish().unwrap();
        assert!(BankFile::open(&path).unwrap().verify().is_err());
        std::fs::remove_dir_all(&directory).unwrap();
    }
}
