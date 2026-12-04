//! Portable point bank: build-independent storage of boundary values of the two-loop
//! master integrals, with nearest-neighbour search.
//!
//! RustFlow's own binary cache is bound to the exact source tree and dependency graph of
//! the build that wrote it, so it cannot be downloaded, shared between users or kept
//! across a dependency bump. The point bank defined here is owned by `pp_hj` and depends
//! only on the mathematics of the canonical systems: a file states the family and the
//! family's mathematical fingerprint, and stores every number as an exact binary rational.
//!
//! * [`default_banks`] assembles the bank every computation should use: explicit paths,
//!   then every `*.pphj` file of `$PP_HJ_CACHE_DIR`, then the shipped bank embedded in
//!   the library (cargo feature `embedded-bank`, on by default).
//! * [`PointBank`] is the in-memory store. It implements
//!   [`BoundarySource`](crate::ew::BoundarySource), answers concurrent searches through an
//!   `f64` k-d tree per kinematic [`Chamber`] and value of `b` with an exact rational final
//!   ranking ([`SourceQuery`], [`Ranking`]; the trait method ranks by mass ratio first),
//!   and accepts concurrent inserts.
//! * [`PointBank::load`], [`PointBank::save`], [`PointBank::append`] and
//!   [`PointBank::compact_file`] read and write the on-disk format, which is specified in
//!   `docs/cache-format.md`; advisory file locks let several processes share a file
//!   (where a file system has no locks, reads go ahead without them and say so, while
//!   appends and compactions refuse). Files are created and replaced atomically, killed
//!   writers never leave a file that later loads reject, and
//!   [`PointBank::clean_temporaries`] removes their temporary files. A bank path that is a
//!   symbolic link stands for the file it points to (writers keep the link); paths that
//!   name no regular file are refused at once.
//!   Loading is lazy: only the index is read, record payloads are fetched and verified
//!   when a query returns them. Banks can also be loaded from memory
//!   ([`PointBank::load_bytes`], [`PointBank::load_shared`], [`PointBank::load_static`]).
//! * [`grid`] parses the boundary grid of the old Mathematica implementation and converts
//!   it into bank records (the provenance of the shipped and of the full grid).
//! * [`thin`] selects a subset of a bank by farthest-point sampling of complete crossing
//!   groups, which is how the bank shipped in `data/cache` is produced.
//! * [`manifest`] describes and verifies downloadable banks (the full grid).
//! * [`json`] converts to and from the JSON seed bundle of `data/seeds`.
//!
//! # What a record is
//!
//! A record is a [`BoundaryRecord`]: the `5 x N` complex
//! epsilon coefficients of all masters of one family at one exact rational point
//! `(s, t, b)`, the sheet of every registered square root, absolute error estimates and
//! a count of verified digits. Two records are *at the same point* when their coordinates
//! and their root sheets agree; the bank then keeps the more accurate one.
//!
//! # Exactness
//!
//! Coefficients and errors are stored as exact dyadic numbers together with their binary
//! precision, so that a record read back from a file is bit-for-bit the record that was
//! inserted, with one normalisation: all coefficient parts of a record carry the largest
//! precision found among them (raising the precision of a binary floating-point number
//! does not change its value). [`normalize_precision`] applies the same normalisation to
//! a record in memory.

#![warn(missing_docs)]

use std::fmt;

use symbolica::domains::float::{Complex, Float};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;

use crate::ew::{BoundaryRecord, Family};
use crate::{Error, Result};

mod bank;
mod codec;
mod format;
pub mod grid;
pub mod json;
mod kdtree;
mod lookup;
pub mod manifest;
pub mod thin;
pub mod v2;

pub use bank::{
    AppendReport, BankStats, CleanReport, CompactReport, InsertOutcome, LoadReport, MergeReport,
    PointBank, Query, Ranking, RecordInfo, SaveReport, SkippedFile, SourceQuery, VerifyReport,
};
pub use format::{FILE_EXTENSION, SCHEMA_VERSION, other_schema};
pub(crate) use bank::lock_unsupported;
pub use lookup::{
    DefaultBanks, EMBEDDED_BANK, EMBEDDED_QCD_BANK, EMBEDDED_QCD_DIRECTORY, default_banks, default_banks_with,
    embedded_files, embedded_qcd_file, embedded_qcd_files, load_embedded,
};

/// Largest number of verified digits a record may claim. A record that claims more is
/// refused on insert ([`Error::InvalidInput`]) and treated as corrupt in a file
/// ([`Error::Cache`]). The bound keeps the exact accuracy check cheap (it computes
/// `10^digits`) and is far above what any computation of this crate produces (the
/// native seeds carry 40 digits).
pub const MAX_VERIFIED_DIGITS: u32 = codec::MAX_VERIFIED_DIGITS;

/// Mathematical fingerprint of the planar canonical system (48 masters), as computed by
/// RustFlow's `HiggsJetIntegralSystem::mathematical_fingerprint`.
pub const PLANAR_FINGERPRINT: &str =
    "b77f8d97fadc07001ebf3cd87e68ed5338b40a4b0d58fb06a8636956fbd87dc8";

/// Mathematical fingerprint of the non-planar canonical system (61 masters).
pub const NONPLANAR_FINGERPRINT: &str =
    "ab5364501a91e2e7c0960f2f8b84fe14f039321153145e62e55c75ecc4521958";

/// Number of epsilon orders stored per master: the coefficients of `epsilon^0..=epsilon^4`.
pub const EPSILON_ORDERS: usize = 5;

/// Name of the environment variable that overrides [`default_bank_dir`].
pub const BANK_DIR_VARIABLE: &str = "PP_HJ_CACHE_DIR";

/// The directory named by the environment variable `PP_HJ_CACHE_DIR` if it is set and not
/// empty (as for the grid, [`crate::grids::active_dir`]), otherwise `data/cache` of the source
/// tree this crate was built from, which holds the thinned bank shipped with the repository.
///
/// The second path is fixed at compile time and exists only where the source tree does (in
/// the WebAssembly build, which has no source tree, it is the relative path `data/cache`).
/// Use [`default_banks`] to obtain the banks every computation should use: it also finds
/// the shipped bank embedded in the library, so it works without the source tree.
pub fn default_bank_dir() -> std::path::PathBuf {
    match std::env::var_os(BANK_DIR_VARIABLE).filter(|directory| !directory.is_empty()) {
        Some(directory) => directory.into(),
        None => match crate::platform::source_tree() {
            Some(crate_directory) => crate_directory.join("../../data/cache"),
            None => "data/cache".into(),
        },
    }
}

/// The mathematical fingerprint a bank file of `family` must carry.
///
/// The fingerprint identifies the basis, its normalisation, the differential equations
/// and the root-sheet convention; it does not depend on the build.
pub fn fingerprint(family: Family) -> &'static str {
    match family {
        Family::Planar => PLANAR_FINGERPRINT,
        Family::Nonplanar => NONPLANAR_FINGERPRINT,
    }
}

/// Short lower-case name of a family, used in file names and on the command line.
pub fn family_name(family: Family) -> &'static str {
    match family {
        Family::Planar => "planar",
        Family::Nonplanar => "nonplanar",
    }
}

/// Parse a family name: `planar`, `nonplanar`, or the names of the old implementation
/// (`Planar_EW1`, `NP_EW1`), ignoring case.
pub fn parse_family(name: &str) -> Result<Family> {
    match name.to_ascii_lowercase().as_str() {
        "planar" | "planar_ew1" => Ok(Family::Planar),
        "nonplanar" | "non-planar" | "np" | "np_ew1" => Ok(Family::Nonplanar),
        _ => Err(Error::InvalidInput(format!(
            "unknown family '{name}' (expected planar or nonplanar)"
        ))),
    }
}

/// Both families, in the order used for per-family arrays.
pub const FAMILIES: [Family; 2] = [Family::Planar, Family::Nonplanar];

/// A private pool of `threads` rayon worker threads; zero threads is an
/// [`Error::InvalidInput`]. `None` on a platform without threads
/// ([`crate::platform::THREADS`]): no pool can be started there, not even one of a single
/// worker, and the work runs on the calling thread whatever `threads` says. Its loops then
/// must not go to rayon either, whose global pool would try to start its threads first: they
/// ask [`crate::platform::THREADS`] as well.
pub(crate) fn worker_pool(threads: usize) -> Result<Option<rayon::ThreadPool>> {
    if threads == 0 {
        return Err(Error::InvalidInput(
            "at least one worker thread is needed".into(),
        ));
    }
    if !crate::platform::THREADS {
        return Ok(None);
    }
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map(Some)
        .map_err(|error| Error::InvalidInput(format!("cannot start worker threads: {error}")))
}

/// Run `work` on [`worker_pool`]`(threads)`, or on the calling thread where there is none.
pub(crate) fn on_workers<R: Send>(threads: usize, work: impl FnOnce() -> R + Send) -> Result<R> {
    Ok(match worker_pool(threads)? {
        Some(pool) => pool.install(work),
        None => work(),
    })
}

pub(crate) fn family_index(family: Family) -> usize {
    match family {
        Family::Planar => 0,
        Family::Nonplanar => 1,
    }
}

/// Sign of an exact rational: `-1`, `0` or `1`.
pub(crate) fn sign(value: &Rational) -> i8 {
    if value.is_zero() {
        0
    } else if value.is_negative() {
        -1
    } else {
        1
    }
}

/// Parse an exact rational written as `a/b` or as an integer `a` (decimal digits with an
/// optional leading minus sign; the denominator must be positive).
pub fn parse_rational(text: &str) -> Result<Rational> {
    let integer = |digits: &str| -> Result<Integer> {
        let unsigned = digits.strip_prefix('-').unwrap_or(digits);
        if unsigned.is_empty()
            || unsigned.len() > 1 << 16
            || !unsigned.bytes().all(|c| c.is_ascii_digit())
        {
            return Err(Error::InvalidInput(format!(
                "'{text}' is not an exact rational number"
            )));
        }
        digits
            .parse::<Integer>()
            .map_err(|_| Error::InvalidInput(format!("'{text}' is not an exact rational number")))
    };
    let (numerator, denominator) = match text.split_once('/') {
        Some((n, d)) => (integer(n.trim())?, integer(d.trim())?),
        None => (integer(text.trim())?, Integer::one()),
    };
    if denominator.is_zero() || denominator.is_negative() {
        return Err(Error::InvalidInput(format!(
            "'{text}' has a non-positive denominator"
        )));
    }
    Ok(Rational::new(numerator, denominator))
}

/// Write an exact rational as `a/b`, or as `a` when it is an integer.
pub fn format_rational(value: &Rational) -> String {
    if value.is_integer() {
        value.numerator_ref().to_string()
    } else {
        format!("{}/{}", value.numerator_ref(), value.denominator_ref())
    }
}

/// A kinematic chamber: the region of constant sign of the invariants in which a boundary
/// value can be transported along a straight path.
///
/// The key is the sign pattern of `(s, t, u = b - s - t, b, 4 - b)` and, for the
/// non-planar family only, also the sign of `4 - b + s`. The last surface is the zero of
/// the radicand of root 6 of the non-planar system; it lies inside the physical region
/// for the crossings whose first coordinate is negative and cannot be crossed on a
/// straight path, so the two sides are separate chambers. A point that lies exactly on
/// one of the surfaces has sign `0` there and forms a chamber of its own.
#[derive(Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Chamber(u16);

impl Chamber {
    /// The chamber of `point = (s, t, b)` for `family`.
    pub fn of(family: Family, point: &[Rational; 3]) -> Chamber {
        let [s, t, b] = point;
        let u = &(b - s) - t;
        let four_minus_b = &Rational::from(4) - b;
        let mut signs = [sign(s), sign(t), sign(&u), sign(b), sign(&four_minus_b), 0];
        let has_sixth = family == Family::Nonplanar;
        if has_sixth {
            signs[5] = sign(&(&four_minus_b + s));
        }
        let mut key = 0u16;
        for (position, value) in signs.iter().enumerate() {
            let code = if position == 5 && !has_sixth {
                3
            } else {
                (value + 1) as u16
            };
            key |= code << (2 * position);
        }
        Chamber(key)
    }

    /// The signs of `(s, t, u, b, 4 - b)` and, for the non-planar family, of `4 - b + s`.
    pub fn signs(self) -> ([i8; 5], Option<i8>) {
        let digit = |position: usize| (self.0 >> (2 * position)) & 3;
        let mut first = [0i8; 5];
        for (position, slot) in first.iter_mut().enumerate() {
            *slot = digit(position) as i8 - 1;
        }
        let sixth = match digit(5) {
            3 => None,
            code => Some(code as i8 - 1),
        };
        (first, sixth)
    }

    /// The compact integer key (two bits per sign), stable across versions of the format.
    pub fn key(self) -> u16 {
        self.0
    }

    /// The key ([`Chamber::key`]) of the chamber of `point = (s, t, b)` for `family`:
    /// bits `2k, 2k+1` hold `sign + 1` of the `k`-th of `(s, t, u, b, 4 - b, 4 - b + s)`
    /// (`0` negative, `1` zero, `2` positive), and `3` in the last position for the
    /// planar family, which has no sixth sign. Code that groups points by chamber should
    /// use this function (or [`Chamber::of`]) so that it agrees with the bank.
    pub fn key_of(family: Family, point: &[Rational; 3]) -> u16 {
        Chamber::of(family, point).key()
    }

    /// The chamber with the given key, or `None` if no point of either family lies in a
    /// chamber with this key: a key beyond 12 bits, a sign code `3` in one of the first
    /// five positions, or a sign pattern that no point has, such as `b < 0` with
    /// `4 - b < 0`, `s, t, u > 0` with `b <= 0` (since `s + t + u = b`), or a planar key
    /// with a sixth sign. `from_key(k)` is `Some` exactly for the keys
    /// [`Chamber::key_of`] returns.
    pub fn from_key(key: u16) -> Option<Chamber> {
        (usize::from(key) < CHAMBER_KEYS && realizable_keys()[usize::from(key)])
            .then_some(Chamber(key))
    }

    /// Whether this is one of the three chambers reached by the crossings of a physical
    /// `g g -> H g` point with `0 < b < 4`: exactly one of `s`, `t`, `u` positive.
    pub fn is_physical(self) -> bool {
        let (signs, _) = self.signs();
        let positive = signs[..3].iter().filter(|&&x| x > 0).count();
        let negative = signs[..3].iter().filter(|&&x| x < 0).count();
        positive == 1 && negative == 2 && signs[3] > 0 && signs[4] > 0
    }
}

/// Number of 12-bit chamber keys.
const CHAMBER_KEYS: usize = 1 << 12;

/// Which 12-bit keys are the key of the chamber of some point of some family.
///
/// The six linear forms `s, t, u = b - s - t, b, 4 - b, 4 - b + s` cut `(s, t, b)` space
/// into cells of constant sign pattern. They are enumerated exactly, one sample point per
/// cell, by deciding `b` first, then `s`, then `t`: the sign pattern depends on `b` only
/// through the signs of `b` and `4 - b` (five cells: `b < 0, b = 0, 0 < b < 4, b = 4,
/// b > 4`, sampled by `-1, 0, 2, 4, 5`); for fixed `b`, it depends on `s` only through
/// its position relative to the break points `0`, `b - 4` (the zero of `4 - b + s`) and
/// `b` (where `b - s`, the zero of `u` in `t`, changes sign); for fixed `b` and `s`, it
/// depends on `t` only through its position relative to `0` and `b - s`. Each set of
/// break points is sampled at the points themselves, between neighbours and beyond both
/// ends.
fn realizable_keys() -> &'static [bool; CHAMBER_KEYS] {
    static TABLE: std::sync::OnceLock<Box<[bool; CHAMBER_KEYS]>> = std::sync::OnceLock::new();
    TABLE.get_or_init(|| {
        let samples = |mut breaks: Vec<Rational>| -> Vec<Rational> {
            breaks.sort();
            breaks.dedup();
            let mut out = Vec::new();
            out.push(&breaks[0] - &Rational::one());
            for (index, point) in breaks.iter().enumerate() {
                out.push(point.clone());
                if let Some(next) = breaks.get(index + 1) {
                    out.push(&(point + next) / &Rational::from(2));
                }
            }
            out.push(&breaks[breaks.len() - 1] + &Rational::one());
            out
        };
        let mut table = Box::new([false; CHAMBER_KEYS]);
        for b in [-1i64, 0, 2, 4, 5].map(Rational::from) {
            let four = Rational::from(4);
            for s in samples(vec![Rational::zero(), &b - &four, b.clone()]) {
                for t in samples(vec![Rational::zero(), &b - &s]) {
                    let point = [s.clone(), t, b.clone()];
                    for family in FAMILIES {
                        table[usize::from(Chamber::of(family, &point).key())] = true;
                    }
                }
            }
        }
        table
    })
}

impl fmt::Display for Chamber {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let symbol = |x: i8| match x {
            -1 => '-',
            0 => '0',
            _ => '+',
        };
        let (signs, sixth) = self.signs();
        write!(
            f,
            "s{} t{} u{} b{} (4-b){}",
            symbol(signs[0]),
            symbol(signs[1]),
            symbol(signs[2]),
            symbol(signs[3]),
            symbol(signs[4])
        )?;
        if let Some(sixth) = sixth {
            write!(f, " (4-b+s){}", symbol(sixth))?;
        }
        Ok(())
    }
}

impl fmt::Debug for Chamber {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Chamber({self})")
    }
}

/// The largest binary precision found among the coefficient parts of `record`.
pub fn record_bits(record: &BoundaryRecord) -> u32 {
    record
        .coefficients
        .iter()
        .flatten()
        .map(|z| z.re.prec().max(z.im.prec()))
        .max()
        .unwrap_or(0)
}

/// Give every coefficient part of `record` the precision [`record_bits`], which is the
/// form in which the bank stores and returns records. Values are unchanged.
pub fn normalize_precision(record: &mut BoundaryRecord) {
    let bits = record_bits(record);
    for value in record.coefficients.iter_mut().flatten() {
        if value.re.prec() != bits {
            value.re.set_prec(bits);
        }
        if value.im.prec() != bits {
            value.im.set_prec(bits);
        }
    }
}

/// Whether two floating-point numbers are identical: same value, same precision and, for
/// zeros, the same sign.
pub fn float_identical(a: &Float, b: &Float) -> bool {
    a.prec() == b.prec()
        && a.is_finite()
        && b.is_finite()
        && a == b
        && a.is_sign_negative() == b.is_sign_negative()
}

/// Whether two records are bit-for-bit identical in every field.
pub fn records_identical(a: &BoundaryRecord, b: &BoundaryRecord) -> bool {
    let complex_identical = |x: &Complex<Float>, y: &Complex<Float>| {
        float_identical(&x.re, &y.re) && float_identical(&x.im, &y.im)
    };
    a.family == b.family
        && a.point == b.point
        && a.root_sheets == b.root_sheets
        && a.verified_digits == b.verified_digits
        && a.provenance == b.provenance
        && a.coefficients.len() == b.coefficients.len()
        && a.errors.len() == b.errors.len()
        && a.coefficients.iter().zip(&b.coefficients).all(|(x, y)| {
            x.len() == y.len() && x.iter().zip(y).all(|(p, q)| complex_identical(p, q))
        })
        && a.errors
            .iter()
            .zip(&b.errors)
            .all(|(x, y)| x.len() == y.len() && x.iter().zip(y).all(|(p, q)| float_identical(p, q)))
}

/// Replace every error estimate of `record` by an upper bound with a mantissa of at most
/// `mantissa_bits` bits (rounded upward), which makes the error table of a stored record
/// small when the estimates differ from coefficient to coefficient.
///
/// The bank itself never alters errors; callers that produce records with full-precision
/// error estimates may apply this before inserting. `mantissa_bits` must be at least 2.
pub fn compact_errors(record: &mut BoundaryRecord, mantissa_bits: u32) -> Result<()> {
    if mantissa_bits < 2 {
        return Err(Error::InvalidInput(
            "compact_errors needs a mantissa of at least 2 bits".into(),
        ));
    }
    for error in record.errors.iter_mut().flatten() {
        let exact = error
            .try_to_rational()
            .ok_or_else(|| Error::InvalidInput("error estimate is not a finite number".into()))?;
        *error = Float::from_rational_round(
            &exact,
            mantissa_bits,
            symbolica::domains::backend::float::RoundingDirection::Up,
        );
    }
    Ok(())
}

/// Reduce the stored precision of `record` to what its error estimates justify.
///
/// Every coefficient part is rounded to the binary grid `2^-q` with
/// `q = guard_bits - floor(log2(E))`, where `E` is the largest error estimate of the
/// record: `guard_bits` binary digits are kept below the largest error. The error
/// estimate of every coefficient that the rounding changed is increased by one grid step
/// (which bounds the displacement of the complex value) and rounded upward to 53 bits.
/// If an increased error contradicts the claimed verified digits, the claim is lowered.
/// The coefficients get the smallest multiple of 64 bits of precision that holds them.
///
/// This is the rule by which the grid of the old implementation is stored (see
/// [`grid`]); applied to a transport result it shrinks a stored record from its
/// working precision to about `(guard_bits + log2(|value| / E)) / 8` bytes per part.
/// Returns `q`, or `None` when all error estimates are zero and nothing was changed.
pub fn round_to_error(record: &mut BoundaryRecord, guard_bits: u32) -> Result<Option<i64>> {
    use symbolica::domains::backend::float::RoundingDirection;

    codec::validate_shape(record)?;
    let finite = |value: &Float| {
        value
            .try_to_rational()
            .ok_or_else(|| Error::InvalidInput("a stored number must be finite".into()))
    };
    let mut largest = Rational::zero();
    for error in record.errors.iter().flatten() {
        let error = finite(error)?;
        if error.is_negative() {
            return Err(Error::InvalidInput(
                "error estimates must not be negative".into(),
            ));
        }
        if error > largest {
            largest = error;
        }
    }
    if largest.is_zero() {
        return Ok(None);
    }
    let grid_bits = i64::from(guard_bits) - grid::floor_log2(&largest);
    let scale = |value: &Rational| -> (Integer, bool) {
        let mut numerator = value.numerator();
        let mut denominator = value.denominator();
        if grid_bits >= 0 {
            numerator = numerator << grid_bits as u64;
        } else {
            denominator = denominator << grid_bits.unsigned_abs();
        }
        let rounded = grid::round_quotient(&numerator, &denominator);
        let exact = &rounded * &denominator == numerator;
        (rounded, exact)
    };
    let on_grid = |n: &Integer| -> Rational {
        if grid_bits >= 0 {
            Rational::new(n.clone(), Integer::one() << grid_bits as u64)
        } else {
            Rational::from(n << grid_bits.unsigned_abs())
        }
    };
    let step = on_grid(&Integer::one());

    let mut rounded = Vec::new();
    let mut widest = 0u64;
    for value in record.coefficients.iter().flatten() {
        let (re, re_exact) = scale(&finite(&value.re)?);
        let (im, im_exact) = scale(&finite(&value.im)?);
        widest = widest.max(re.significant_bits()).max(im.significant_bits());
        rounded.push((re, im, re_exact && im_exact));
    }
    let bits = u32::try_from(widest.div_ceil(64).max(1) * 64)
        .map_err(|_| Error::InvalidInput("coefficient too large to round".into()))?;
    let mut parts = rounded.into_iter();
    for (value, error) in record
        .coefficients
        .iter_mut()
        .flatten()
        .zip(record.errors.iter_mut().flatten())
    {
        let (re, im, unchanged) = parts.next().expect("one entry per coefficient");
        value.re = Float::from_rational_round(&on_grid(&re), bits, RoundingDirection::Nearest);
        value.im = Float::from_rational_round(&on_grid(&im), bits, RoundingDirection::Nearest);
        if !unchanged {
            *error =
                Float::from_rational_round(&(&finite(error)? + &step), 53, RoundingDirection::Up);
        }
    }
    loop {
        match codec::validate_accuracy(record) {
            Err(Error::Accuracy(_)) if record.verified_digits > 0 => record.verified_digits -= 1,
            other => return other.map(|()| Some(grid_bits)),
        }
    }
}

/// Check that `record` is well formed and that its accuracy claim is consistent:
/// five rows of [`Family::dimension`] finite coefficients and non-negative errors,
/// [`Family::roots`] sheets, and `error <= 10^-verified_digits * max(1, |value|)` for
/// every coefficient, which is the convention of [`BoundaryRecord::verified_digits`].
pub fn validate_record(record: &BoundaryRecord) -> Result<()> {
    codec::validate_shape(record)?;
    codec::validate_accuracy(record)
}
