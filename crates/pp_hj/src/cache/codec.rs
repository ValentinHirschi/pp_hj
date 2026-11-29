//! Byte-level encoding of integers, rationals, dyadic floating-point numbers and whole
//! records. The layout is specified in `docs/cache-format.md`; every multi-byte quantity
//! is little-endian and nothing depends on the platform or on the arbitrary-precision
//! backend.

use std::collections::HashMap;

use symbolica::domains::backend::float::RoundingDirection;
use symbolica::domains::backend::integer::{from_lsf_bytes, write_lsf_bytes};
use symbolica::domains::float::{Complex, Float, RealLike};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;

use super::EPSILON_ORDERS;
use crate::ew::{BoundaryRecord, Family};
use crate::{Error, Result};

/// Smallest and largest binary precision a stored number may declare.
pub(crate) const MIN_BITS: u32 = 2;
pub(crate) const MAX_BITS: u32 = 1 << 20;
/// Largest absolute binary exponent of the odd mantissa of a stored number.
pub(crate) const MAX_EXPONENT: i64 = 1 << 20;
/// Largest byte length of an integer of a stored rational coordinate.
pub(crate) const MAX_INTEGER_BYTES: usize = 1 << 16;
/// Largest number of verified digits a record may claim (see
/// [`super::MAX_VERIFIED_DIGITS`]).
pub(crate) const MAX_VERIFIED_DIGITS: u32 = 4096;

/// Read the verified-digits field of a head, rejecting claims beyond the bound.
pub(crate) fn read_verified_digits(reader: &mut Reader<'_>) -> Result<u32> {
    let digits = reader.varint_u32()?;
    if digits > MAX_VERIFIED_DIGITS {
        return Err(corrupt(format!(
            "{digits} verified digits claimed, more than the limit of {MAX_VERIFIED_DIGITS}"
        )));
    }
    Ok(digits)
}

pub(crate) fn corrupt(what: impl AsRef<str>) -> Error {
    Error::Cache(format!("corrupt record: {}", what.as_ref()))
}

/// Append an unsigned LEB128 integer.
pub(crate) fn put_varint(out: &mut Vec<u8>, mut value: u64) {
    while value >= 0x80 {
        out.push((value as u8) | 0x80);
        value >>= 7;
    }
    out.push(value as u8);
}

/// Append a signed integer in zigzag LEB128 form.
pub(crate) fn put_zigzag(out: &mut Vec<u8>, value: i64) {
    put_varint(out, ((value << 1) ^ (value >> 63)) as u64);
}

/// A bounds-checked cursor over a byte slice.
pub(crate) struct Reader<'a> {
    data: &'a [u8],
    position: usize,
}

impl<'a> Reader<'a> {
    pub(crate) fn new(data: &'a [u8]) -> Self {
        Reader { data, position: 0 }
    }

    pub(crate) fn is_finished(&self) -> bool {
        self.position == self.data.len()
    }

    pub(crate) fn u8(&mut self) -> Result<u8> {
        let byte = *self
            .data
            .get(self.position)
            .ok_or_else(|| corrupt("unexpected end of data"))?;
        self.position += 1;
        Ok(byte)
    }

    pub(crate) fn bytes(&mut self, count: usize) -> Result<&'a [u8]> {
        let end = self
            .position
            .checked_add(count)
            .filter(|&end| end <= self.data.len())
            .ok_or_else(|| corrupt("unexpected end of data"))?;
        let slice = &self.data[self.position..end];
        self.position = end;
        Ok(slice)
    }

    pub(crate) fn array<const N: usize>(&mut self) -> Result<[u8; N]> {
        let mut out = [0u8; N];
        out.copy_from_slice(self.bytes(N)?);
        Ok(out)
    }

    pub(crate) fn varint(&mut self) -> Result<u64> {
        let mut value = 0u64;
        for shift in (0..64).step_by(7) {
            let byte = self.u8()?;
            let chunk = (byte & 0x7f) as u64;
            if shift == 63 && chunk > 1 {
                return Err(corrupt("variable-length integer overflows 64 bits"));
            }
            value |= chunk << shift;
            if byte & 0x80 == 0 {
                if byte == 0 && shift > 0 {
                    return Err(corrupt("variable-length integer is not minimal"));
                }
                return Ok(value);
            }
        }
        Err(corrupt("variable-length integer is too long"))
    }

    pub(crate) fn varint_u32(&mut self) -> Result<u32> {
        u32::try_from(self.varint()?).map_err(|_| corrupt("integer field exceeds 32 bits"))
    }

    pub(crate) fn zigzag(&mut self) -> Result<i64> {
        let raw = self.varint()?;
        Ok(((raw >> 1) as i64) ^ -((raw & 1) as i64))
    }
}

/// Append the magnitude of `value` as little-endian bytes without leading zero bytes and
/// return whether the value is negative. Zero appends nothing.
fn magnitude_bytes(value: &Integer, out: &mut Vec<u8>) -> bool {
    let start = out.len();
    let negative = match value {
        Integer::Single(n) => {
            out.extend_from_slice(&n.unsigned_abs().to_le_bytes());
            *n < 0
        }
        Integer::Double(n) => {
            let n = n.get();
            out.extend_from_slice(&n.unsigned_abs().to_le_bytes());
            n < 0
        }
        Integer::Large(n) => {
            write_lsf_bytes(n, out);
            n.is_negative()
        }
    };
    while out.len() > start && out[out.len() - 1] == 0 {
        out.pop();
    }
    negative
}

/// The integer with the given little-endian magnitude and sign.
fn integer_from_magnitude(bytes: &[u8], negative: bool) -> Integer {
    let magnitude = if bytes.len() <= 16 {
        let mut buffer = [0u8; 16];
        buffer[..bytes.len()].copy_from_slice(bytes);
        Integer::from(u128::from_le_bytes(buffer))
    } else {
        Integer::from(from_lsf_bytes(bytes))
    };
    if negative { -magnitude } else { magnitude }
}

fn put_signed_integer(out: &mut Vec<u8>, value: &Integer) {
    let mut bytes = Vec::new();
    let negative = magnitude_bytes(value, &mut bytes);
    put_varint(out, ((bytes.len() as u64) << 1) | u64::from(negative));
    out.extend_from_slice(&bytes);
}

fn read_signed_integer(reader: &mut Reader<'_>) -> Result<Integer> {
    let header = reader.varint()?;
    let negative = header & 1 == 1;
    let length = usize::try_from(header >> 1).map_err(|_| corrupt("integer too long"))?;
    if length > MAX_INTEGER_BYTES {
        return Err(corrupt("integer too long"));
    }
    let bytes = reader.bytes(length)?;
    if length == 0 && negative {
        return Err(corrupt("negative zero integer"));
    }
    if bytes.last() == Some(&0) {
        return Err(corrupt("integer has leading zero bytes"));
    }
    Ok(integer_from_magnitude(bytes, negative))
}

/// Append an exact rational in lowest terms: signed numerator, positive denominator.
pub(crate) fn put_rational(out: &mut Vec<u8>, value: &Rational) {
    put_signed_integer(out, value.numerator_ref());
    let mut bytes = Vec::new();
    magnitude_bytes(value.denominator_ref(), &mut bytes);
    put_varint(out, bytes.len() as u64);
    out.extend_from_slice(&bytes);
}

/// Read a rational written by [`put_rational`], rejecting non-canonical forms so that
/// equal points always have equal encodings.
pub(crate) fn read_rational(reader: &mut Reader<'_>) -> Result<Rational> {
    let numerator = read_signed_integer(reader)?;
    let length = usize::try_from(reader.varint()?).map_err(|_| corrupt("denominator too long"))?;
    if length == 0 || length > MAX_INTEGER_BYTES {
        return Err(corrupt("denominator of a coordinate is zero or too long"));
    }
    let bytes = reader.bytes(length)?;
    if bytes.last() == Some(&0) {
        return Err(corrupt("denominator has leading zero bytes"));
    }
    let denominator = integer_from_magnitude(bytes, false);
    let value = Rational::new(numerator.clone(), denominator.clone());
    if value.numerator_ref() != &numerator || value.denominator_ref() != &denominator {
        return Err(corrupt("coordinate is not in lowest terms"));
    }
    Ok(value)
}

/// Return `value` in lowest terms with a positive denominator.
pub(crate) fn canonical_rational(value: &Rational) -> Rational {
    Rational::new(value.numerator(), value.denominator())
}

/// An exact binary floating-point value `(-1)^negative * mantissa * 2^exponent` with an
/// odd mantissa (little-endian bytes); an empty mantissa is zero.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct Dyadic {
    pub negative: bool,
    pub mantissa: Vec<u8>,
    pub exponent: i64,
}

impl Dyadic {
    pub(crate) fn is_zero(&self) -> bool {
        self.mantissa.is_empty()
    }

    /// Number of significant bits of the mantissa.
    #[cfg(test)]
    pub(crate) fn mantissa_bits(&self) -> u64 {
        match self.mantissa.last() {
            None => 0,
            Some(top) => 8 * (self.mantissa.len() as u64 - 1) + u64::from(8 - top.leading_zeros()),
        }
    }
}

/// The exact dyadic form of a finite floating-point number.
pub(crate) fn dyadic_of(value: &Float) -> Result<Dyadic> {
    let rational = value
        .try_to_rational()
        .ok_or_else(|| Error::InvalidInput("a stored number must be finite".into()))?;
    if rational.is_zero() {
        return Ok(Dyadic {
            negative: value.is_sign_negative(),
            mantissa: Vec::new(),
            exponent: 0,
        });
    }
    let mut mantissa = Vec::new();
    let negative = magnitude_bytes(rational.numerator_ref(), &mut mantissa);
    let denominator = rational.denominator_ref();
    let denominator_shift = denominator.significant_bits() - 1;
    debug_assert!(*denominator == Integer::one() << denominator_shift);
    // An odd mantissa makes the representation unique. Only an integer value can have an
    // even numerator.
    let mut trailing = 0u64;
    for byte in &mantissa {
        if *byte == 0 {
            trailing += 8;
        } else {
            trailing += u64::from(byte.trailing_zeros());
            break;
        }
    }
    if trailing > 0 {
        let whole = (trailing / 8) as usize;
        let bits = (trailing % 8) as u32;
        mantissa.drain(..whole);
        if bits > 0 {
            let mut carry = 0u8;
            for byte in mantissa.iter_mut().rev() {
                let next = *byte << (8 - bits);
                *byte = (*byte >> bits) | carry;
                carry = next;
            }
            if mantissa.last() == Some(&0) {
                mantissa.pop();
            }
        }
    }
    let exponent = trailing as i64 - denominator_shift as i64;
    if exponent.abs() > MAX_EXPONENT {
        return Err(Error::InvalidInput(format!(
            "binary exponent {exponent} of a stored number is outside the supported range"
        )));
    }
    Ok(Dyadic {
        negative,
        mantissa,
        exponent,
    })
}

/// The floating-point number of precision `bits` with the exact value of a dyadic.
pub(crate) fn float_of(negative: bool, mantissa: &[u8], exponent: i64, bits: u32) -> Result<Float> {
    if !(MIN_BITS..=MAX_BITS).contains(&bits) {
        return Err(corrupt(format!("unsupported binary precision {bits}")));
    }
    if mantissa.is_empty() {
        let zero = Float::with_val(bits, 0);
        return Ok(if negative { -zero } else { zero });
    }
    let top = mantissa[mantissa.len() - 1];
    if top == 0 || mantissa[0] & 1 == 0 {
        return Err(corrupt("mantissa is not in canonical odd form"));
    }
    let mantissa_bits = 8 * (mantissa.len() as u64 - 1) + u64::from(8 - top.leading_zeros());
    if mantissa_bits > u64::from(bits) {
        return Err(corrupt("mantissa exceeds the declared precision"));
    }
    if exponent.abs() > MAX_EXPONENT {
        return Err(corrupt("binary exponent out of range"));
    }
    let integer = integer_from_magnitude(mantissa, negative);
    let rational = if exponent >= 0 {
        Rational::from_int_unchecked(integer << exponent as u64, Integer::one())
    } else {
        Rational::from_int_unchecked(integer, Integer::one() << (-exponent) as u64)
    };
    Ok(Float::from_rational_round(
        &rational,
        bits,
        RoundingDirection::Nearest,
    ))
}

/// Append a dyadic whose exponent is written relative to `exponent_base` (which must not
/// exceed the exponent of any non-zero value written with it).
pub(crate) fn put_dyadic(out: &mut Vec<u8>, value: &Dyadic, exponent_base: i64) {
    if value.is_zero() {
        out.push(u8::from(value.negative));
        return;
    }
    let length = value.mantissa.len();
    let sign = u8::from(value.negative);
    if length <= 126 {
        out.push(2 + 2 * (length as u8 - 1) + sign);
    } else {
        out.push(254 + sign);
        put_varint(out, length as u64);
    }
    put_varint(out, (value.exponent - exponent_base) as u64);
    out.extend_from_slice(&value.mantissa);
}

/// Read a dyadic written by [`put_dyadic`]: sign, mantissa bytes, absolute exponent.
pub(crate) fn read_dyadic<'a>(reader: &mut Reader<'a>, exponent_base: i64) -> Result<(bool, &'a [u8], i64)> {
    let tag = reader.u8()?;
    if tag < 2 {
        return Ok((tag == 1, &[], 0));
    }
    let negative = tag & 1 == 1;
    let length = if tag >= 254 {
        let length = usize::try_from(reader.varint()?).map_err(|_| corrupt("mantissa too long"))?;
        if length <= 126 || length > (MAX_BITS as usize).div_ceil(8) {
            return Err(corrupt("mantissa length is not canonical or too long"));
        }
        length
    } else {
        usize::from((tag - 2) / 2) + 1
    };
    let offset = i64::try_from(reader.varint()?).map_err(|_| corrupt("exponent out of range"))?;
    let exponent = exponent_base
        .checked_add(offset)
        .ok_or_else(|| corrupt("exponent out of range"))?;
    Ok((negative, reader.bytes(length)?, exponent))
}

/// Metadata of a record that is available without decoding its coefficients.
#[derive(Clone, Debug)]
pub(crate) struct RecordHead {
    /// `(s, t, b)` in lowest terms.
    pub point: [Rational; 3],
    /// Bit `k` is set when root `k + 1` is on the sheet opposite to the principal one.
    pub sheets: u32,
    pub verified_digits: u32,
    /// [`provenance_hash`] of the provenance text.
    pub provenance: u64,
    /// Binary precision of every coefficient part.
    pub bits: u32,
    /// An upper bound, in double precision, of the largest error estimate of the record.
    pub max_error: f64,
}

/// The 8-byte content hash under which a provenance text is interned.
pub(crate) fn provenance_hash(text: &str) -> u64 {
    let mut hasher = blake3::Hasher::new();
    hasher.update(b"pp_hj point bank provenance\0");
    hasher.update(text.as_bytes());
    let digest = hasher.finalize();
    u64::from_le_bytes(digest.as_bytes()[..8].try_into().expect("eight bytes"))
}

/// Pack root sheets into a bit mask, bit `k` for root `k + 1`.
pub(crate) fn sheets_mask(sheets: &[bool]) -> u32 {
    sheets
        .iter()
        .enumerate()
        .fold(0u32, |mask, (k, &opposite)| {
            mask | (u32::from(opposite) << k)
        })
}

/// Unpack a bit mask into the sheets of the `family` roots.
pub(crate) fn sheets_vector(family: Family, mask: u32) -> Vec<bool> {
    (0..family.roots()).map(|k| mask >> k & 1 == 1).collect()
}

fn sheet_bytes(family: Family) -> usize {
    family.roots().div_ceil(8)
}

/// Append the part of the head that identifies a record: point and root sheets. Records
/// with equal identity bytes are at the same point.
pub(crate) fn put_identity(out: &mut Vec<u8>, family: Family, point: &[Rational; 3], sheets: u32) {
    for coordinate in point {
        put_rational(out, coordinate);
    }
    out.extend_from_slice(&sheets.to_le_bytes()[..sheet_bytes(family)]);
}

fn read_identity(reader: &mut Reader<'_>, family: Family) -> Result<([Rational; 3], u32)> {
    let point = [
        read_rational(reader)?,
        read_rational(reader)?,
        read_rational(reader)?,
    ];
    let mut buffer = [0u8; 4];
    let count = sheet_bytes(family);
    buffer[..count].copy_from_slice(reader.bytes(count)?);
    let sheets = u32::from_le_bytes(buffer);
    if family.roots() < 32 && sheets >> family.roots() != 0 {
        return Err(corrupt("root-sheet bits beyond the number of roots"));
    }
    Ok((point, sheets))
}

/// Append the index form of a head (used in the file footer).
pub(crate) fn put_head(out: &mut Vec<u8>, family: Family, head: &RecordHead) {
    put_identity(out, family, &head.point, head.sheets);
    put_varint(out, u64::from(head.verified_digits));
    out.extend_from_slice(&head.provenance.to_le_bytes());
    put_varint(out, u64::from(head.bits));
    out.extend_from_slice(&head.max_error.to_le_bytes());
}

/// Read a head written by [`put_head`].
pub(crate) fn read_head(reader: &mut Reader<'_>, family: Family) -> Result<RecordHead> {
    let (point, sheets) = read_identity(reader, family)?;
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
    Ok(RecordHead {
        point,
        sheets,
        verified_digits,
        provenance,
        bits,
        max_error,
    })
}

/// Whether two heads describe the same record metadata.
pub(crate) fn heads_equal(a: &RecordHead, b: &RecordHead) -> bool {
    a.point == b.point
        && a.sheets == b.sheets
        && a.verified_digits == b.verified_digits
        && a.provenance == b.provenance
        && a.bits == b.bits
        && a.max_error.to_bits() == b.max_error.to_bits()
}

/// An upper bound of a non-negative finite number in double precision.
pub(crate) fn upper_f64(value: &Float) -> f64 {
    let nearest = value.to_f64();
    if !nearest.is_finite() {
        return f64::MAX;
    }
    if Float::with_val(64, nearest) < *value {
        nearest.next_up()
    } else {
        nearest
    }
}

/// Check the shape of a record: five rows of `dimension` coefficients and errors, and one
/// sheet per root.
pub(crate) fn validate_shape(record: &BoundaryRecord) -> Result<()> {
    let dimension = record.family.dimension();
    if record.coefficients.len() != EPSILON_ORDERS
        || record.coefficients.iter().any(|row| row.len() != dimension)
    {
        return Err(Error::InvalidInput(format!(
            "a {:?} record needs {EPSILON_ORDERS} rows of {dimension} coefficients",
            record.family
        )));
    }
    if record.errors.len() != EPSILON_ORDERS
        || record.errors.iter().any(|row| row.len() != dimension)
    {
        return Err(Error::InvalidInput(format!(
            "a {:?} record needs {EPSILON_ORDERS} rows of {dimension} error estimates",
            record.family
        )));
    }
    if record.root_sheets.len() != record.family.roots() {
        return Err(Error::InvalidInput(format!(
            "a {:?} record needs {} root sheets, got {}",
            record.family,
            record.family.roots(),
            record.root_sheets.len()
        )));
    }
    if record.verified_digits > MAX_VERIFIED_DIGITS {
        return Err(Error::InvalidInput(format!(
            "a record may claim at most {MAX_VERIFIED_DIGITS} verified digits, not {}",
            record.verified_digits
        )));
    }
    Ok(())
}

/// Check `error <= 10^-verified_digits * max(1, |value|)` for every coefficient, exactly.
pub(crate) fn validate_accuracy(record: &BoundaryRecord) -> Result<()> {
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
                    "negative error estimate at epsilon order {order}, master {}",
                    master + 1
                )));
            }
            let scaled = &exact * &scale;
            if scaled <= one {
                // Any smaller error passes as well; remember the largest accepted one.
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
            let norm_squared = &(&re * &re) + &(&im * &im);
            if &scaled * &scaled > norm_squared {
                return Err(Error::Accuracy(format!(
                    "error estimate at epsilon order {order}, master {} exceeds the claimed {} verified digits",
                    master + 1,
                    record.verified_digits
                )));
            }
        }
    }
    Ok(())
}

/// Number of bits per entry of the packed error-palette index.
pub(crate) fn index_width(palette: usize) -> u32 {
    match palette {
        0 | 1 => 0,
        2 => 1,
        3..=4 => 2,
        5..=16 => 4,
        17..=256 => 8,
        257..=65536 => 16,
        _ => 32,
    }
}

pub(crate) fn pack_indices(out: &mut Vec<u8>, indices: &[u32], width: u32) {
    match width {
        0 => {}
        1 | 2 | 4 => {
            let per_byte = (8 / width) as usize;
            for chunk in indices.chunks(per_byte) {
                let mut byte = 0u8;
                for (slot, index) in chunk.iter().enumerate() {
                    byte |= (*index as u8) << (slot as u32 * width);
                }
                out.push(byte);
            }
        }
        8 => out.extend(indices.iter().map(|&i| i as u8)),
        16 => indices
            .iter()
            .for_each(|&i| out.extend_from_slice(&(i as u16).to_le_bytes())),
        _ => indices
            .iter()
            .for_each(|&i| out.extend_from_slice(&i.to_le_bytes())),
    }
}

pub(crate) fn unpack_indices(reader: &mut Reader<'_>, count: usize, width: u32) -> Result<Vec<u32>> {
    let mut indices = Vec::with_capacity(count);
    match width {
        0 => indices.resize(count, 0),
        1 | 2 | 4 => {
            let per_byte = (8 / width) as usize;
            let mask = (1u8 << width) - 1;
            let bytes = reader.bytes(count.div_ceil(per_byte))?;
            for position in 0..count {
                let byte = bytes[position / per_byte];
                indices.push(u32::from(
                    byte >> ((position % per_byte) as u32 * width) & mask,
                ));
            }
            let used = count % per_byte;
            if used != 0 && bytes[bytes.len() - 1] >> (used as u32 * width) != 0 {
                return Err(corrupt("padding bits of the error index are not zero"));
            }
        }
        8 => indices.extend(reader.bytes(count)?.iter().map(|&b| u32::from(b))),
        16 => {
            for pair in reader.bytes(2 * count)?.chunks_exact(2) {
                indices.push(u32::from(u16::from_le_bytes([pair[0], pair[1]])));
            }
        }
        _ => {
            for quad in reader.bytes(4 * count)?.chunks_exact(4) {
                indices.push(u32::from_le_bytes([quad[0], quad[1], quad[2], quad[3]]));
            }
        }
    }
    Ok(indices)
}

/// Encode a record. The record must have a valid shape; its coefficients are written with
/// the common precision [`super::record_bits`].
pub(crate) fn encode_record(record: &BoundaryRecord) -> Result<(Vec<u8>, RecordHead)> {
    validate_shape(record)?;
    let family = record.family;
    let point = [
        canonical_rational(&record.point[0]),
        canonical_rational(&record.point[1]),
        canonical_rational(&record.point[2]),
    ];
    let bits = super::record_bits(record);
    if !(MIN_BITS..=MAX_BITS).contains(&bits) {
        return Err(Error::InvalidInput(format!(
            "coefficient precision of {bits} bits is not supported"
        )));
    }

    // Error palette: distinct (precision, value) pairs in order of first appearance.
    let mut palette: Vec<Vec<u8>> = Vec::new();
    let mut palette_lookup: HashMap<Vec<u8>, u32> = HashMap::new();
    let mut indices = Vec::with_capacity(EPSILON_ORDERS * family.dimension());
    let mut max_error = 0f64;
    for error in record.errors.iter().flatten() {
        let dyadic = dyadic_of(error)?;
        if dyadic.negative && !dyadic.is_zero() {
            return Err(Error::InvalidInput(
                "error estimates must not be negative".into(),
            ));
        }
        if !(MIN_BITS..=MAX_BITS).contains(&error.prec()) {
            return Err(Error::InvalidInput(format!(
                "error precision of {} bits is not supported",
                error.prec()
            )));
        }
        let mut entry = Vec::with_capacity(dyadic.mantissa.len() + 8);
        put_varint(&mut entry, u64::from(error.prec()));
        put_zigzag(&mut entry, dyadic.exponent);
        put_dyadic(&mut entry, &dyadic, dyadic.exponent);
        let next = palette.len() as u32;
        let index = *palette_lookup.entry(entry.clone()).or_insert_with(|| {
            palette.push(entry);
            max_error = max_error.max(upper_f64(error));
            next
        });
        indices.push(index);
    }

    let mut parts = Vec::with_capacity(2 * EPSILON_ORDERS * family.dimension());
    for value in record.coefficients.iter().flatten() {
        parts.push(dyadic_of(&value.re)?);
        parts.push(dyadic_of(&value.im)?);
    }
    let exponent_base = parts
        .iter()
        .filter(|d| !d.is_zero())
        .map(|d| d.exponent)
        .min()
        .unwrap_or(0);

    let head = RecordHead {
        point,
        sheets: sheets_mask(&record.root_sheets),
        verified_digits: record.verified_digits,
        provenance: provenance_hash(&record.provenance),
        bits,
        max_error,
    };

    let mantissa_total: usize = parts.iter().map(|d| d.mantissa.len() + 2).sum();
    let mut out = Vec::with_capacity(mantissa_total + 256);
    put_identity(&mut out, family, &head.point, head.sheets);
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

/// The error section of a record: the distinct error values and, per coefficient, the
/// index of its value.
struct ErrorSection {
    palette: Vec<Float>,
    indices: Vec<u32>,
    max_error: f64,
}

fn read_errors(reader: &mut Reader<'_>, family: Family) -> Result<ErrorSection> {
    let count = EPSILON_ORDERS * family.dimension();
    let palette_len =
        usize::try_from(reader.varint()?).map_err(|_| corrupt("error palette too long"))?;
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
            // Entries are numbered in order of first appearance, which makes the encoding
            // of a record unique.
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

/// Decode only the metadata of an encoded record.
pub(crate) fn decode_head(family: Family, payload: &[u8]) -> Result<RecordHead> {
    let mut reader = Reader::new(payload);
    let (point, sheets) = read_identity(&mut reader, family)?;
    let verified_digits = read_verified_digits(&mut reader)?;
    let provenance = u64::from_le_bytes(reader.array()?);
    let bits = reader.varint_u32()?;
    if !(MIN_BITS..=MAX_BITS).contains(&bits) {
        return Err(corrupt(format!("unsupported binary precision {bits}")));
    }
    let errors = read_errors(&mut reader, family)?;
    Ok(RecordHead {
        point,
        sheets,
        verified_digits,
        provenance,
        bits,
        max_error: errors.max_error,
    })
}

/// Decode a complete record. `provenance` is the text interned under the hash stored in
/// the record.
pub(crate) fn decode_record(
    family: Family,
    payload: &[u8],
    provenance: &dyn Fn(u64) -> Option<String>,
) -> Result<BoundaryRecord> {
    let mut reader = Reader::new(payload);
    let (point, sheets) = read_identity(&mut reader, family)?;
    let verified_digits = read_verified_digits(&mut reader)?;
    let provenance_key = u64::from_le_bytes(reader.array()?);
    let bits = reader.varint_u32()?;
    if !(MIN_BITS..=MAX_BITS).contains(&bits) {
        return Err(corrupt(format!("unsupported binary precision {bits}")));
    }
    let error_section = read_errors(&mut reader, family)?;
    let dimension = family.dimension();
    let errors = error_section
        .indices
        .chunks(dimension)
        .map(|row| {
            row.iter()
                .map(|&index| error_section.palette[index as usize].clone())
                .collect()
        })
        .collect();

    let exponent_base = reader.zigzag()?;
    if exponent_base.abs() > MAX_EXPONENT {
        return Err(corrupt("binary exponent out of range"));
    }
    let mut minimum: Option<i64> = None;
    let mut coefficients = Vec::with_capacity(EPSILON_ORDERS);
    for _ in 0..EPSILON_ORDERS {
        let mut row = Vec::with_capacity(dimension);
        for _ in 0..dimension {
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
        Error::Cache(format!(
            "provenance text {provenance_key:016x} of a record is not defined in the bank"
        ))
    })?;
    Ok(BoundaryRecord {
        family,
        point,
        root_sheets: sheets_vector(family, sheets),
        coefficients,
        errors,
        verified_digits,
        provenance,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn varints_round_trip_and_reject_non_minimal_forms() {
        for value in [0u64, 1, 127, 128, 300, u32::MAX as u64, u64::MAX] {
            let mut bytes = Vec::new();
            put_varint(&mut bytes, value);
            let mut reader = Reader::new(&bytes);
            assert_eq!(reader.varint().unwrap(), value);
            assert!(reader.is_finished());
        }
        for value in [0i64, 1, -1, 63, -64, i64::MAX, i64::MIN] {
            let mut bytes = Vec::new();
            put_zigzag(&mut bytes, value);
            assert_eq!(Reader::new(&bytes).zigzag().unwrap(), value);
        }
        assert!(Reader::new(&[0x80, 0x00]).varint().is_err());
        assert!(Reader::new(&[0x80]).varint().is_err());
    }

    #[test]
    fn rationals_round_trip_in_canonical_form() {
        let big: Integer = "-123456789012345678901234567890123456789012345678901234567890"
            .parse()
            .unwrap();
        let values = [
            Rational::zero(),
            Rational::from((-7i64, 3i64)),
            Rational::from((13074i64, 5399i64)),
            Rational::new(big, Integer::from(1u64 << 40)),
        ];
        for value in &values {
            let mut bytes = Vec::new();
            put_rational(&mut bytes, value);
            let mut reader = Reader::new(&bytes);
            assert_eq!(&read_rational(&mut reader).unwrap(), value);
            assert!(reader.is_finished());
        }
        // 2/4 is rejected: numerator one byte (value 2), denominator one byte (value 4).
        assert!(read_rational(&mut Reader::new(&[2, 2, 1, 4])).is_err());
    }

    #[test]
    fn dyadics_reproduce_value_precision_and_signed_zero() {
        let third = Rational::from((1i64, 3i64));
        let cases = [
            Float::with_val(53, 0),
            -Float::with_val(53, 0),
            Float::with_val(64, 1),
            Float::with_val(64, -6),
            Float::with_val(113, 0.5),
            Float::from_rational_round(&third, 415, RoundingDirection::Nearest),
            -Float::from_rational_round(&third, 128, RoundingDirection::Nearest),
            Float::with_val(53, 1.0e-300),
            Float::with_val(53, 3.0e300),
        ];
        for value in &cases {
            let dyadic = dyadic_of(value).unwrap();
            assert!(dyadic.mantissa_bits() <= u64::from(value.prec()));
            let mut bytes = Vec::new();
            put_dyadic(&mut bytes, &dyadic, dyadic.exponent - 3);
            let mut reader = Reader::new(&bytes);
            let (negative, mantissa, exponent) =
                read_dyadic(&mut reader, dyadic.exponent - 3).unwrap();
            assert!(reader.is_finished());
            let back = float_of(negative, mantissa, exponent, value.prec()).unwrap();
            assert!(
                super::super::float_identical(value, &back),
                "{value:?} != {back:?}"
            );
        }
        assert!(dyadic_of(&Float::with_val(53, f64::NAN)).is_err());
        assert!(dyadic_of(&Float::with_val(53, f64::INFINITY)).is_err());
    }

    /// A small valid planar record: zero coefficients, zero errors, 24 digits.
    fn zero_record(verified_digits: u32) -> BoundaryRecord {
        let family = Family::Planar;
        BoundaryRecord {
            family,
            point: [
                Rational::from(30),
                Rational::from(-10),
                Rational::from((13074i64, 5399i64)),
            ],
            root_sheets: vec![false, true],
            coefficients: vec![
                vec![
                    Complex::new(Float::with_val(64, 0), Float::with_val(64, 0));
                    family.dimension()
                ];
                EPSILON_ORDERS
            ],
            errors: vec![vec![Float::with_val(53, 0); family.dimension()]; EPSILON_ORDERS],
            verified_digits,
            provenance: "zero test record".into(),
        }
    }

    #[test]
    fn verified_digits_beyond_the_limit_are_refused_everywhere() {
        // In memory: a claim above the limit is malformed input, at the limit it is
        // accepted (all errors are zero) and cheap to check.
        assert!(matches!(
            validate_shape(&zero_record(MAX_VERIFIED_DIGITS + 1)),
            Err(Error::InvalidInput(_))
        ));
        assert!(matches!(
            encode_record(&zero_record(u32::MAX)),
            Err(Error::InvalidInput(_))
        ));
        let started = std::time::Instant::now();
        let at_limit = zero_record(MAX_VERIFIED_DIGITS);
        validate_shape(&at_limit).unwrap();
        validate_accuracy(&at_limit).unwrap();
        assert!(started.elapsed().as_secs_f64() < 1.0);

        // In a file: a payload and an index entry that claim too many digits are corrupt.
        let record = zero_record(24);
        let (payload, head) = encode_record(&record).unwrap();
        decode_head(record.family, &payload).unwrap();
        let mut identity = Vec::new();
        put_identity(&mut identity, record.family, &head.point, head.sheets);
        assert_eq!(&payload[..identity.len()], &identity[..]);
        assert_eq!(payload[identity.len()], 24);
        for forged_digits in [MAX_VERIFIED_DIGITS + 1, 4_000_000, u32::MAX] {
            let mut forged = identity.clone();
            put_varint(&mut forged, u64::from(forged_digits));
            forged.extend_from_slice(&payload[identity.len() + 1..]);
            assert!(matches!(
                decode_head(record.family, &forged),
                Err(Error::Cache(_))
            ));
            assert!(matches!(
                decode_record(record.family, &forged, &|_| Some("zero test record".into())),
                Err(Error::Cache(_))
            ));
            let mut entry = Vec::new();
            put_head(
                &mut entry,
                record.family,
                &RecordHead {
                    verified_digits: forged_digits,
                    ..head.clone()
                },
            );
            assert!(matches!(
                read_head(&mut Reader::new(&entry), record.family),
                Err(Error::Cache(_))
            ));
        }
        let mut entry = Vec::new();
        put_head(&mut entry, record.family, &head);
        assert_eq!(
            read_head(&mut Reader::new(&entry), record.family)
                .unwrap()
                .verified_digits,
            24
        );
    }
}
