//! Projection of the transported masters onto the four electroweak form factors with a
//! compiled Symbolica evaluator, and propagation of every error to the amplitude.
//!
//! # What is evaluated
//!
//! RustFlow's `generic-form-factors.json` (embedded through [`crate::data`]) writes each
//! form factor as `F_i = N sum_w c_w(s, t, b, r_1..r_14) m_w`, where `m_w` is one
//! epsilon coefficient of one master of the planar family at crossing 1..4 or of the
//! non-planar family at crossing 2..4, the 2,470 coefficients `c_w` are rational
//! functions of the physical point and of 14 square roots `r_k` (with an `i0` side
//! rule), and `N = -1 / (mV^4 (4 pi)^4)`. [`Projection`] parses the coefficients once,
//! compiles them into one Symbolica [`ExpressionEvaluator`] and evaluates it in
//! double-double arithmetic ([`Arithmetic::Double`]) or MPFR ([`Arithmetic::Multiple`]);
//! no symbolic work happens per call. The square roots are evaluated from radicands
//! computed exactly in rational arithmetic, with the side rule of RustFlow's projector
//! (principal root; negated when the radicand is negative and its `i0` slope is
//! negative).
//!
//! # Errors
//!
//! Three contributions are bounded per form factor and per helicity class:
//!
//! * **masters**: `|N| sum_m |sum_i w_ci c_im| err_m`, with `err_m` the absolute error
//!   estimate of each master value (the transport's, including that of its stored source)
//!   and `w_ci` the helicity-class weights of [`crate::tensor::helicity_weights`];
//! * **coefficients**: the rounding of the compiled evaluation. In double-double it is
//!   estimated from a binary64 evaluation of the same program: rounding errors scale with
//!   the unit roundoff, so `|c_64 - c_dd| 2^-53` (times a safety factor
//!   [`ROUNDING_SAFETY`]) estimates the double-double error. When the binary64 value is
//!   meaningless (relative difference above 1e-2, i.e. a condition number beyond 1e14),
//!   the coefficient is flagged ill-conditioned and its error is taken as its own size,
//!   which forces an MPFR projection when it matters. In MPFR at `p` bits the evaluation
//!   at `p / 2` bits (double-double below 213 bits) plays the role of the binary64 one;
//! * **accumulation**: `(n + 2) u sum_w |c_w m_w|` for the sums.
//!
//! The amplitude error in the helicity-summed Gram norm is
//! `sqrt(sum_class dH_c^2) / sqrt(sum_class |H_c|^2)` with `H_c = sum_i w_ci F_i`
//! (`||A||^2 = (s t u / 4) sum_c |H_c|^2`), which is what
//! [`crate::matrix_element::FormFactorProvider::form_factors_estimated`] reports.
//!
//! # Cached evaluator
//!
//! Parsing and optimising the coefficients takes about 7 s. [`Projection::shared`]
//! therefore stores the optimised evaluator (Symbolica's serde encoding, through
//! bincode) in a cache directory ([`evaluator_cache_dir`]: `$PP_HJ_EVALUATOR_CACHE`, or
//! `$XDG_CACHE_HOME/pp_hj`, or `~/.cache/pp_hj`) under a key made of the digest of the
//! form-factor document, the Symbolica and pp_hj versions, the build recipe and the
//! Horner iterations, and loads it in later processes. The recipe is the digest of this
//! source file as compiled in ([`RECIPE_DIGEST`]): the file holds everything that decides
//! how the evaluator is built (parsing, the order of coefficients and parameters, the
//! optimisation settings), so a changed recipe never loads an evaluator built by an older
//! one. A loaded evaluator is accepted only if the file's digest matches and it
//! reproduces, bit for bit, the binary64 values of all coefficients at a fixed test point
//! recorded when it was built; otherwise (or when the directory cannot be read or
//! written) the evaluator is rebuilt. `PP_HJ_EVALUATOR_CACHE=off` disables the cache.
//! A loaded file is touched (its modification time set to now); when a new evaluator is
//! stored, files of other keys (other versions or recipes, about 4 MB each) that no
//! process has loaded for [`STALE_EVALUATOR_AGE`], and temporary files of interrupted
//! writers older than a day, are removed.
//!
//! # Memory
//!
//! Each compiled evaluator holds its own copy of the program (314k instructions) and its
//! stack, so the number of evaluators, not the number of threads, sets the projection's
//! memory. Evaluators are pooled and created on demand up to a limit
//! ([`Projection::set_evaluator_limit`]: double-double and binary64 each, and MPFR, all bit
//! widths together, half of it); a projection that finds none idle at the limit waits for
//! one.

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, OnceLock};
use std::time::{Duration, Instant};

use serde::Deserialize;
use symbolica::atom::{Atom, AtomCore};
use symbolica::domains::float::{Complex, DoubleFloat, Float, Real, RealLike};
use symbolica::domains::rational::Rational;
use symbolica::evaluate::ExpressionEvaluator;

use super::cell::{SingularPolynomial, polynomial_from_atom};
use crate::binary64::nearest_f64;
use crate::kinematics::Mandelstam;
use crate::tensor::helicity_weights;
use crate::{Error, Result};

/// RustFlow's form-factor document, embedded a second time because `crate::data` keeps
/// its copy private to the installation into RustFlow.
const DOCUMENT: &str = include_str!("../../../../data/gg_hg/generic-form-factors.json");

/// The source of this file, which is the build recipe of the compiled evaluator: its
/// digest is part of the evaluator cache key, so any change here invalidates the cached
/// evaluators.
const RECIPE_SOURCE: &str = include_str!("projection.rs");

/// Symbolica namespace of the parsed coefficients (separate from the systems').
const PARSE_NAMESPACE: &str = "pp_hj_projection";

/// Horner iterations of the evaluator optimisation. Four iterations cut the operation
/// count and the double-double evaluation time by about a quarter against one, for a
/// one-time construction of a few seconds.
pub const HORNER_ITERATIONS: usize = 4;

/// Number of master vectors the projection reads, in the order of
/// [`super::transport::NEEDED`].
pub const SLOTS: usize = 7;

/// Unit roundoff of double-double arithmetic (106-bit significand).
const DOUBLE_DOUBLE_UNIT: f64 = 1.232595164407831e-32; // 2^-106
/// Unit roundoff of binary64.
const BINARY64_UNIT: f64 = f64::EPSILON / 2.0;
/// Safety factor on rounding estimates obtained from comparing two precisions. The
/// difference of the two evaluations estimates the rounding of the lower one; scaled by
/// the ratio of the unit roundoffs it estimates that of the higher one only up to the
/// different accumulation of the two runs. Calibrated against MPFR references (true
/// over estimated rounding at most 0.51 with a factor 8 on 600 points of the old table,
/// all of them rounding-dominated), it keeps a margin of 8 above the largest ratio seen.
pub const ROUNDING_SAFETY: f64 = 32.0;

#[derive(Deserialize)]
struct Document {
    schema: String,
    coordinates: Vec<String>,
    normalization: String,
    crossings: Vec<Vec<String>>,
    roots: Vec<RootRecord>,
    rows: Vec<Vec<WeightRecord>>,
}

#[derive(Deserialize)]
struct RootRecord {
    name: String,
    radicand: String,
    i0_slope: String,
}

#[derive(Deserialize)]
struct WeightRecord {
    family: String,
    permutation: usize,
    index: usize,
    epsilon: usize,
    coefficient: String,
}

/// One coefficient of the projection: form factor `row` gets `c * m[slot][epsilon][index]`.
#[derive(Clone, Copy, Debug)]
struct Weight {
    row: usize,
    slot: usize,
    epsilon: usize,
    index: usize,
}

/// A distinct master value and the coefficients that multiply it.
#[derive(Clone, Debug)]
struct MasterUse {
    slot: usize,
    epsilon: usize,
    index: usize,
    weights: Vec<usize>,
}

/// A square root of the coefficients with its side rule.
#[derive(Clone, Debug)]
struct CoefficientRoot {
    radicand: SingularPolynomial,
    negative_slope: bool,
}

/// Working arithmetic of a projection.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Arithmetic {
    /// Double-double (106-bit significand), the production arithmetic.
    Double,
    /// MPFR with the given number of bits (at least 107).
    Multiple(u32),
}

/// The master values of one family at one crossing, as stored in a RustFlow boundary:
/// `coefficients[epsilon][index]` and absolute error estimates of the same shape.
#[derive(Clone, Copy, Debug)]
pub struct MasterValues<'a> {
    /// Values, epsilon orders 0..=4.
    pub coefficients: &'a [Vec<Complex<Float>>],
    /// Absolute error estimates of the values.
    pub errors: &'a [Vec<Float>],
}

/// The form factors at one point and the composition of their error estimate.
#[derive(Clone, Debug)]
pub struct Projected {
    /// `F1..F4` in the normalisation of the old `expew.wls` (see [`crate::types`]), at
    /// the precision of the arithmetic used.
    pub values: [Complex<Float>; 4],
    /// Estimated absolute error of each form factor (masters plus arithmetic).
    pub absolute_errors: [f64; 4],
    /// The part of `absolute_errors` due to the master errors.
    pub master_errors: [f64; 4],
    /// The part of `absolute_errors` due to the arithmetic of the projection.
    pub rounding_errors: [f64; 4],
    /// Estimated relative error of the amplitude in the helicity-summed Gram norm.
    pub relative_error: f64,
    /// The part of `relative_error` due to the master errors.
    pub master_relative_error: f64,
    /// The part of `relative_error` due to the arithmetic of the projection.
    pub rounding_relative_error: f64,
    /// The master part of the relative error from each of the seven master vectors.
    pub slot_relative_errors: [f64; SLOTS],
    /// `log10(sum_w |c_w m_w| / |F_i|)`: decimal digits lost to cancellation in each sum.
    pub cancellation_digits: [f64; 4],
    /// Whether some coefficient's rounding could not be estimated in this arithmetic.
    pub ill_conditioned: bool,
    /// Bits of the arithmetic (106 for double-double).
    pub bits: u32,
}

/// Where the compiled evaluator of a [`Projection`] came from.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum EvaluatorOrigin {
    /// Parsed and optimised in this process; stored in the cache file if one is named.
    Built {
        /// The cache file written, if any.
        stored: Option<PathBuf>,
        /// Why the cache was not used or not written, if it was not.
        note: Option<String>,
    },
    /// Loaded from this cache file.
    Loaded(PathBuf),
}

/// The compiled projection. Construction parses and compiles the 2,470 coefficients
/// (seconds) or loads them from the cache; evaluation is numerical only and safe from
/// any number of threads.
pub struct Projection {
    weights: Vec<Weight>,
    masters: Vec<MasterUse>,
    roots: Vec<CoefficientRoot>,
    template: ExpressionEvaluator<Complex<Rational>>,
    binary64: Pool<ExpressionEvaluator<Complex<f64>>>,
    double: Pool<ExpressionEvaluator<Complex<DoubleFloat>>>,
    evaluator_limit: AtomicUsize,
    multiple: WidthPool<ExpressionEvaluator<Complex<Float>>>,
    build_time: Duration,
    operations: usize,
    origin: EvaluatorOrigin,
}

static SHARED: OnceLock<std::result::Result<Arc<Projection>, String>> = OnceLock::new();

/// Environment variable naming the directory of the evaluator cache (`off`, `0` or an
/// empty value disables it).
pub const EVALUATOR_CACHE_VARIABLE: &str = "PP_HJ_EVALUATOR_CACHE";

/// First bytes of a cache file.
const CACHE_MAGIC: &[u8] = b"pp_hj compiled projection v1\n";

/// The directory of the evaluator cache: `$PP_HJ_EVALUATOR_CACHE` if set (`None` when it
/// is `off`, `0` or empty), else `$XDG_CACHE_HOME/pp_hj` (absolute paths only), else
/// `$HOME/.cache/pp_hj`; `None` when neither is available.
pub fn evaluator_cache_dir() -> Option<PathBuf> {
    if let Some(value) = std::env::var_os(EVALUATOR_CACHE_VARIABLE) {
        if value.is_empty() || value == "off" || value == "0" {
            return None;
        }
        return Some(PathBuf::from(value));
    }
    if let Some(xdg) = std::env::var_os("XDG_CACHE_HOME").map(PathBuf::from)
        && xdg.is_absolute()
    {
        return Some(xdg.join("pp_hj"));
    }
    std::env::var_os("HOME")
        .map(PathBuf::from)
        .filter(|home| home.is_absolute())
        .map(|home| home.join(".cache").join("pp_hj"))
}

/// The blake3 digest (hexadecimal) of the evaluator's build recipe, this source file as
/// compiled in; part of the evaluator cache key.
pub static RECIPE_DIGEST: std::sync::LazyLock<String> =
    std::sync::LazyLock::new(|| blake3::hash(RECIPE_SOURCE.as_bytes()).to_hex().to_string());

/// The cache key of the evaluator built with `horner_iterations`.
fn cache_key(horner_iterations: usize) -> String {
    cache_key_with(horner_iterations, &RECIPE_DIGEST)
}

/// The cache key of the evaluator built with `horner_iterations` by the recipe with
/// digest `recipe`: it covers the document, the Symbolica and pp_hj versions, the recipe,
/// the Horner iterations and the architecture.
fn cache_key_with(horner_iterations: usize, recipe: &str) -> String {
    let mut hasher = blake3::Hasher::new();
    hasher.update(CACHE_MAGIC);
    hasher.update(DOCUMENT.as_bytes());
    hasher.update(symbolica::license::LicenseManager::get_version().as_bytes());
    hasher.update(env!("CARGO_PKG_VERSION").as_bytes());
    hasher.update(recipe.as_bytes());
    hasher.update(&(horner_iterations as u64).to_le_bytes());
    hasher.update(std::env::consts::ARCH.as_bytes());
    hasher.finalize().to_hex()[..32].to_owned()
}

/// The fixed parameters (s, t, b and the 14 roots) at which a cached evaluator must
/// reproduce the binary64 values recorded when it was built.
fn check_parameters() -> Vec<Complex<f64>> {
    let mut params = vec![
        Complex::new(7.0 / 3.0, 0.0),
        Complex::new(-5.0 / 11.0, 0.0),
        Complex::new(2.4215, 0.0),
    ];
    for k in 0..14 {
        let x = 1.0 + 0.1 * k as f64;
        params.push(if k % 3 == 0 {
            Complex::new(0.0, x)
        } else {
            Complex::new(x, 0.0)
        });
    }
    params
}

fn check_values(template: &ExpressionEvaluator<Complex<Rational>>, n: usize) -> Vec<Complex<f64>> {
    let mut evaluator = template
        .clone()
        .map_coeff(&|c| Complex::new(c.re.to_f64(), c.im.to_f64()));
    let mut out = vec![Complex::new(0.0, 0.0); n];
    evaluator.evaluate(&check_parameters(), &mut out);
    out
}

fn encode_check(values: &[Complex<f64>]) -> Vec<u8> {
    let mut bytes = Vec::with_capacity(16 * values.len());
    for value in values {
        bytes.extend_from_slice(&value.re.to_bits().to_le_bytes());
        bytes.extend_from_slice(&value.im.to_bits().to_le_bytes());
    }
    bytes
}

/// Read and verify a cache file; `Ok(None)` when it does not exist.
fn load_template(
    path: &Path,
    key: &str,
    n: usize,
) -> std::result::Result<Option<ExpressionEvaluator<Complex<Rational>>>, String> {
    let bytes = match std::fs::read(path) {
        Ok(bytes) => bytes,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(error) => return Err(format!("{}: {error}", path.display())),
    };
    let body_end = bytes.len().checked_sub(32).ok_or("cache file too short")?;
    let (body, digest) = bytes.split_at(body_end);
    if blake3::hash(body).as_bytes() != digest {
        return Err("cache file digest mismatch".into());
    }
    let mut rest = body
        .strip_prefix(CACHE_MAGIC)
        .ok_or("not a pp_hj evaluator cache file")?;
    let (stored_key, tail) = rest.split_at(key.len().min(rest.len()));
    if stored_key != key.as_bytes() {
        return Err("cache key mismatch".into());
    }
    rest = tail;
    fn take<'a>(rest: &mut &'a [u8], count: usize) -> std::result::Result<&'a [u8], String> {
        if rest.len() < count {
            return Err("truncated cache file".into());
        }
        let (head, tail) = rest.split_at(count);
        *rest = tail;
        Ok(head)
    }
    let length = u64::from_le_bytes(take(&mut rest, 8)?.try_into().expect("eight bytes")) as usize;
    let payload = take(&mut rest, length)?;
    let check = take(&mut rest, 16 * n)?.to_vec();
    if !rest.is_empty() {
        return Err("trailing bytes in the cache file".into());
    }
    let (template, _): (ExpressionEvaluator<Complex<Rational>>, usize) =
        bincode::serde::decode_from_slice(payload, bincode::config::standard())
            .map_err(|e| format!("cache payload: {e}"))?;
    if encode_check(&check_values(&template, n)) != check {
        return Err("the cached evaluator does not reproduce its recorded values".into());
    }
    Ok(Some(template))
}

/// Cache files of other keys that were not loaded (touched) for this long are removed
/// when a new evaluator is stored: 30 days.
pub const STALE_EVALUATOR_AGE: Duration = Duration::from_secs(30 * 24 * 3600);

/// Mark a cache file as in use (its modification time is what [`prune_stale`] reads);
/// failures (a read-only directory) are ignored.
fn touch(path: &Path) {
    if let Ok(file) = std::fs::OpenOptions::new().append(true).open(path) {
        let _ = file.set_modified(std::time::SystemTime::now());
    }
}

/// Remove the cache files of `directory` other than `current` that were not touched for
/// `age` (`projection-*.bin`), and temporary files of interrupted writers older than a
/// day. Returns the removed paths; errors are ignored (another process may remove the
/// same file).
fn prune_stale(directory: &Path, current: &Path, age: Duration) -> Vec<PathBuf> {
    let now = std::time::SystemTime::now();
    let Ok(entries) = std::fs::read_dir(directory) else {
        return Vec::new();
    };
    let mut removed = Vec::new();
    for entry in entries.flatten() {
        let path = entry.path();
        let Some(name) = path.file_name().and_then(|name| name.to_str()) else {
            continue;
        };
        let limit = if name.starts_with("projection-") && name.ends_with(".bin") {
            age
        } else if name.starts_with(".projection-") && name.ends_with(".tmp") {
            Duration::from_secs(24 * 3600)
        } else {
            continue;
        };
        if path == current {
            continue;
        }
        let stale = entry
            .metadata()
            .and_then(|metadata| metadata.modified())
            .ok()
            .and_then(|modified| now.duration_since(modified).ok())
            .is_some_and(|elapsed| elapsed > limit);
        if stale && std::fs::remove_file(&path).is_ok() {
            removed.push(path);
        }
    }
    removed
}

/// Write a cache file atomically (temporary file, then rename).
fn store_template(
    directory: &Path,
    path: &Path,
    key: &str,
    template: &ExpressionEvaluator<Complex<Rational>>,
    n: usize,
) -> std::result::Result<(), String> {
    std::fs::create_dir_all(directory).map_err(|e| format!("{}: {e}", directory.display()))?;
    let payload = bincode::serde::encode_to_vec(template, bincode::config::standard())
        .map_err(|e| format!("encoding the evaluator: {e}"))?;
    let mut body = Vec::with_capacity(payload.len() + 16 * n + 128);
    body.extend_from_slice(CACHE_MAGIC);
    body.extend_from_slice(key.as_bytes());
    body.extend_from_slice(&(payload.len() as u64).to_le_bytes());
    body.extend_from_slice(&payload);
    body.extend_from_slice(&encode_check(&check_values(template, n)));
    let digest = blake3::hash(&body);
    body.extend_from_slice(digest.as_bytes());
    let stamp = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_nanos());
    let temporary = directory.join(format!(
        ".{}.{}.{stamp}.tmp",
        path.file_name()
            .and_then(|name| name.to_str())
            .unwrap_or("projection"),
        std::process::id()
    ));
    std::fs::write(&temporary, &body).map_err(|e| format!("{}: {e}", temporary.display()))?;
    std::fs::rename(&temporary, path).map_err(|e| {
        let _ = std::fs::remove_file(&temporary);
        format!("{}: {e}", path.display())
    })
}

/// Check on the embedded document that no form-factor coefficient refers to the first
/// non-planar crossing, whose masters are therefore never transported.
///
/// # Errors
/// [`Error::Unsupported`] when one does, or the document cannot be read.
pub fn check_first_nonplanar_crossing_unused() -> Result<()> {
    #[derive(Deserialize)]
    struct Rows {
        rows: Vec<Vec<Reference>>,
    }
    #[derive(Deserialize)]
    struct Reference {
        family: String,
        permutation: usize,
    }
    let rows: Rows = serde_json::from_str(DOCUMENT)
        .map_err(|e| Error::Unsupported(format!("form-factor document: {e}")))?;
    let used = rows
        .rows
        .iter()
        .flatten()
        .filter(|w| w.family == "NP_EW1" && w.permutation == 1)
        .count();
    if used > 0 {
        return Err(Error::Unsupported(format!(
            "{used} form-factor coefficients refer to the first non-planar crossing, which is \
             not transported"
        )));
    }
    Ok(())
}

/// Evaluators of one arithmetic, created on demand up to a limit. Each holds its own
/// copy of the 314k instructions (about 25 MB) and its stack, so their number, not the
/// number of threads, sets the projection's memory; a projection that finds none idle
/// and the limit reached waits for one.
struct Pool<E> {
    state: Mutex<PoolState<E>>,
    returned: Condvar,
}

struct PoolState<E> {
    idle: Vec<E>,
    created: usize,
}

impl<E> Pool<E> {
    fn new() -> Self {
        Self {
            state: Mutex::new(PoolState {
                idle: Vec::new(),
                created: 0,
            }),
            returned: Condvar::new(),
        }
    }

    fn created(&self) -> usize {
        self.state.lock().map_or(0, |state| state.created)
    }

    fn take(&self, limit: usize, make: impl FnOnce() -> E) -> Pooled<'_, E> {
        let (evaluator, reserved) = match self.state.lock() {
            Ok(mut state) => loop {
                if let Some(evaluator) = state.idle.pop() {
                    break (Some(evaluator), false);
                }
                if state.created < limit.max(1) {
                    state.created += 1;
                    break (None, true);
                }
                state = match self.returned.wait(state) {
                    Ok(state) => state,
                    Err(_) => break (None, false),
                };
            },
            Err(_) => (None, false),
        };
        let evaluator = match evaluator {
            Some(evaluator) => evaluator,
            None => {
                // A slot reserved for `make` is given back if it panics.
                let reservation = Reservation {
                    release: reserved.then_some(|| {
                        if let Ok(mut state) = self.state.lock() {
                            state.created -= 1;
                            self.returned.notify_one();
                        }
                    }),
                };
                let evaluator = make();
                reservation.keep();
                evaluator
            }
        };
        Pooled {
            pool: self,
            evaluator: Some(evaluator),
        }
    }
}

/// A slot of a pool counted for an evaluator that is being made: `release` runs (giving
/// the slot back) unless the evaluator was made ([`Reservation::keep`]), i.e. when `make`
/// panics, so that the pool's limit does not shrink.
struct Reservation<F: FnOnce()> {
    release: Option<F>,
}

impl<F: FnOnce()> Reservation<F> {
    fn keep(mut self) {
        self.release = None;
    }
}

impl<F: FnOnce()> Drop for Reservation<F> {
    fn drop(&mut self) {
        if let Some(release) = self.release.take() {
            release();
        }
    }
}

/// A borrowed evaluator that returns to its pool when dropped.
struct Pooled<'a, E> {
    pool: &'a Pool<E>,
    evaluator: Option<E>,
}

impl<E> Pooled<'_, E> {
    fn get(&mut self) -> &mut E {
        self.evaluator.as_mut().expect("present until dropped")
    }
}

impl<E> Drop for Pooled<'_, E> {
    fn drop(&mut self) {
        if let Some(evaluator) = self.evaluator.take()
            && let Ok(mut state) = self.pool.state.lock()
        {
            state.idle.push(evaluator);
            self.pool.returned.notify_one();
        }
    }
}

/// Evaluators of several bit widths (MPFR) under one limit on the number alive at once.
/// A request for a width with no idle evaluator, at the limit, replaces an idle evaluator
/// of another width, or waits for one to be returned.
struct WidthPool<E> {
    state: Mutex<WidthState<E>>,
    returned: Condvar,
}

struct WidthState<E> {
    idle: Vec<(u32, E)>,
    /// Evaluators alive (idle or in use).
    alive: usize,
    /// Largest number alive at once.
    peak: usize,
    /// Evaluators created so far.
    created: usize,
}

impl<E> WidthPool<E> {
    fn new() -> Self {
        Self {
            state: Mutex::new(WidthState {
                idle: Vec::new(),
                alive: 0,
                peak: 0,
                created: 0,
            }),
            returned: Condvar::new(),
        }
    }

    fn statistics(&self) -> (usize, usize) {
        self.state
            .lock()
            .map_or((0, 0), |state| (state.created, state.peak))
    }

    fn take(&self, bits: u32, limit: usize, make: impl FnOnce() -> E) -> WidthPooled<'_, E> {
        let (found, reserved) = match self.state.lock() {
            Ok(mut state) => loop {
                if let Some(position) = state.idle.iter().position(|(b, _)| *b == bits) {
                    break (Some(state.idle.swap_remove(position).1), false);
                }
                if state.alive < limit.max(1) {
                    state.alive += 1;
                    state.peak = state.peak.max(state.alive);
                    state.created += 1;
                    break (None, true);
                }
                if !state.idle.is_empty() {
                    // Replace an idle evaluator of another width (its slot passes to the
                    // new one); it is dropped outside the lock.
                    let replaced = state.idle.swap_remove(0);
                    state.created += 1;
                    drop(state);
                    drop(replaced);
                    break (None, true);
                }
                state = match self.returned.wait(state) {
                    Ok(state) => state,
                    Err(_) => break (None, false),
                };
            },
            Err(_) => (None, false),
        };
        let evaluator = match found {
            Some(evaluator) => evaluator,
            None => {
                // A slot reserved for `make` is given back if it panics.
                let reservation = Reservation {
                    release: reserved.then_some(|| {
                        if let Ok(mut state) = self.state.lock() {
                            state.alive -= 1;
                            state.created -= 1;
                            self.returned.notify_one();
                        }
                    }),
                };
                let evaluator = make();
                reservation.keep();
                evaluator
            }
        };
        WidthPooled {
            pool: self,
            bits,
            evaluator: Some(evaluator),
        }
    }
}

/// A borrowed evaluator of one width that returns to its pool when dropped.
struct WidthPooled<'a, E> {
    pool: &'a WidthPool<E>,
    bits: u32,
    evaluator: Option<E>,
}

impl<E> WidthPooled<'_, E> {
    fn get(&mut self) -> &mut E {
        self.evaluator.as_mut().expect("present until dropped")
    }
}

impl<E> Drop for WidthPooled<'_, E> {
    fn drop(&mut self) {
        if let Some(evaluator) = self.evaluator.take()
            && let Ok(mut state) = self.pool.state.lock()
        {
            state.idle.push((self.bits, evaluator));
            self.pool.returned.notify_one();
        }
    }
}

/// Default of [`Projection::set_evaluator_limit`].
pub const DEFAULT_EVALUATOR_LIMIT: usize = 6;

/// Largest number of MPFR evaluators (all bit widths together) alive at once for a
/// [`Projection::evaluator_limit`] of `evaluator_limit`: half of it, at least one. An
/// MPFR evaluator holds more than a double-double one, and MPFR projections are rare
/// (escalations only).
fn multiple_limit(evaluator_limit: usize) -> usize {
    evaluator_limit.div_ceil(2).max(1)
}

fn magnitude_dd(value: &Complex<DoubleFloat>) -> f64 {
    value.re.to_f64().hypot(value.im.to_f64())
}

fn magnitude_float(value: &Complex<Float>) -> f64 {
    value.re.to_f64().hypot(value.im.to_f64())
}

impl Projection {
    /// The process-wide projection, built (or loaded from the evaluator cache, see the
    /// module documentation) on first use by the calling thread.
    ///
    /// # Errors
    /// As [`Projection::new`]; a failed construction is remembered (a refusal of
    /// [`crate::symbolic_guard`] is not: it happens before the construction).
    pub fn shared() -> Result<Arc<Projection>> {
        if SHARED.get().is_none() {
            crate::symbolic_guard::enter("building the compiled projection")?;
        }
        SHARED
            .get_or_init(|| {
                Projection::with_cache(HORNER_ITERATIONS, evaluator_cache_dir().as_deref())
                    .map(Arc::new)
                    .map_err(|e| e.to_string())
            })
            .clone()
            .map_err(Error::Unsupported)
    }

    /// Whether the process-wide projection of [`Self::shared`] is built (or its
    /// construction failed for good): `shared` then returns at once.
    pub fn shared_is_built() -> bool {
        SHARED.get().is_some()
    }

    /// Whether the evaluator cache holds a file of the compiled evaluator of
    /// [`Self::shared`], which then reads it instead of compiling (and compiles all the same
    /// if the file fails its checks). `false` without a cache directory.
    pub fn in_cache() -> bool {
        evaluator_cache_dir().is_some_and(|directory| directory.join(format!("projection-{}.bin", cache_key(HORNER_ITERATIONS))).is_file())
    }

    /// Parse and compile the projection with the given number of Horner iterations,
    /// without the evaluator cache.
    ///
    /// Building (and loading) the evaluator uses Symbolica's symbolic kernel: without a
    /// licence only on the owner thread of [`crate::symbolic_guard`]. Evaluating a built
    /// projection ([`Projection::evaluate`]) does not, and works on any thread.
    ///
    /// # Errors
    /// [`Error::Unsupported`] when the embedded document does not have the expected
    /// schema, coordinates, normalisation or crossings, refers to the first non-planar
    /// crossing (whose masters are not computed), or cannot be compiled; also without a
    /// Symbolica licence on a thread that may not use it ([`crate::symbolic_guard::enter`]).
    pub fn new(horner_iterations: usize) -> Result<Self> {
        Self::with_cache(horner_iterations, None)
    }

    /// The projection with the evaluator loaded from `cache` (a directory) when a valid
    /// file for this build is there, else built and stored there. Problems with the
    /// cache never fail the construction: they are reported in
    /// [`Projection::origin`].
    ///
    /// # Errors
    /// As [`Projection::new`].
    pub fn with_cache(horner_iterations: usize, cache: Option<&Path>) -> Result<Self> {
        crate::symbolic_guard::enter("building the compiled projection")?;
        let watch = Instant::now();
        let document: Document = serde_json::from_str(DOCUMENT)
            .map_err(|e| Error::Unsupported(format!("form-factor document: {e}")))?;
        if document.schema != "rustflow-gg-hg-generic-form-factors-v1"
            || document.coordinates != ["s", "t", "b"]
            || document.normalization != "-1/(mV2^2*(4*pi)^4)"
            || document.rows.len() != 4
            || document.roots.len() != 14
            || document.crossings
                != [
                    ["s", "b-s-t", "b"],
                    ["s", "t", "b"],
                    ["b-s-t", "t", "b"],
                    ["t", "s", "b"],
                ]
        {
            return Err(Error::Unsupported(
                "the embedded form-factor document has an unexpected layout".into(),
            ));
        }
        let parse = |text: &str| {
            Atom::parse(text, PARSE_NAMESPACE.to_owned(), Default::default())
                .map_err(|e| Error::Unsupported(format!("form-factor coefficient: {e}")))
        };
        let symbol = |name: &str| -> Result<symbolica::atom::Symbol> {
            match parse(name)?.as_view() {
                symbolica::atom::AtomView::Var(v) => Ok(v.get_symbol()),
                _ => Err(Error::Unsupported(format!("{name} is not a symbol"))),
            }
        };
        let coordinates = [symbol("s")?, symbol("t")?, symbol("b")?];
        let mut params: Vec<Atom> = coordinates.iter().map(|&c| Atom::var(c)).collect();
        let mut roots = Vec::with_capacity(14);
        for (k, root) in document.roots.iter().enumerate() {
            if root.name != format!("ffroot{}", k + 1) {
                return Err(Error::Unsupported(format!(
                    "unexpected root name {}",
                    root.name
                )));
            }
            params.push(Atom::var(symbol(&root.name)?));
            let radicand = polynomial_from_atom(&parse(&root.radicand)?, &coordinates, false)?;
            let negative_slope = match root.i0_slope.as_str() {
                "-1" => true,
                "0" => false,
                other => {
                    return Err(Error::Unsupported(format!(
                        "unexpected i0 slope {other} of {}",
                        root.name
                    )));
                }
            };
            roots.push(CoefficientRoot {
                radicand,
                negative_slope,
            });
        }
        let mut weights = Vec::new();
        for (row, records) in document.rows.iter().enumerate() {
            for record in records {
                let slot = match (record.family.as_str(), record.permutation) {
                    ("Planar_EW1", p @ 1..=4) => p - 1,
                    ("NP_EW1", p @ 2..=4) => p + 2,
                    ("NP_EW1", 1) => {
                        return Err(Error::Unsupported(
                            "the form factors depend on the first non-planar crossing, whose \
                             masters are not computed"
                                .into(),
                        ));
                    }
                    (family, permutation) => {
                        return Err(Error::Unsupported(format!(
                            "unknown master {family} permutation {permutation}"
                        )));
                    }
                };
                let dimension = if slot < 4 { 48 } else { 61 };
                if record.index >= dimension || record.epsilon > 4 {
                    return Err(Error::Unsupported(
                        "form-factor master index out of range".into(),
                    ));
                }
                weights.push(Weight {
                    row,
                    slot,
                    epsilon: record.epsilon,
                    index: record.index,
                });
            }
        }
        let mut masters: Vec<MasterUse> = Vec::new();
        let mut position = std::collections::HashMap::new();
        for (w, weight) in weights.iter().enumerate() {
            let key = (weight.slot, weight.epsilon, weight.index);
            let entry = *position.entry(key).or_insert_with(|| {
                masters.push(MasterUse {
                    slot: weight.slot,
                    epsilon: weight.epsilon,
                    index: weight.index,
                    weights: Vec::new(),
                });
                masters.len() - 1
            });
            masters[entry].weights.push(w);
        }
        let n = weights.len();
        let key = cache_key(horner_iterations);
        let file = cache.map(|directory| directory.join(format!("projection-{key}.bin")));
        let mut note = None;
        let loaded = match &file {
            Some(path) => match load_template(path, &key, n) {
                Ok(found) => found,
                Err(problem) => {
                    note = Some(format!("cache file not used: {problem}"));
                    None
                }
            },
            None => None,
        };
        let (template, origin) = match loaded {
            Some(template) => {
                let path = file.clone().expect("loaded from a file");
                touch(&path);
                (template, EvaluatorOrigin::Loaded(path))
            }
            None => {
                let imaginary = parse("imaginary_unit")?;
                let mut coefficients = Vec::with_capacity(n);
                for record in document.rows.iter().flatten() {
                    coefficients.push(
                        parse(&record.coefficient)?
                            .replace(imaginary.clone())
                            .with(Atom::i()),
                    );
                }
                let template = Atom::evaluator_multiple(&coefficients, &params)
                    .horner_iterations(horner_iterations)
                    .cores(1)
                    .build()
                    .map_err(|e| Error::Unsupported(format!("form-factor evaluator: {e:?}")))?;
                let stored = match (&file, cache) {
                    (Some(path), Some(directory)) => {
                        match store_template(directory, path, &key, &template, n) {
                            Ok(()) => {
                                prune_stale(directory, path, STALE_EVALUATOR_AGE);
                                Some(path.clone())
                            }
                            Err(problem) => {
                                note = Some(match note {
                                    Some(earlier) => {
                                        format!("{earlier}; cache file not written: {problem}")
                                    }
                                    None => format!("cache file not written: {problem}"),
                                });
                                None
                            }
                        }
                    }
                    _ => None,
                };
                (template, EvaluatorOrigin::Built { stored, note })
            }
        };
        let count = template.count_operations();
        let operations = count.additions + count.multiplications + count.inversions;
        Ok(Self {
            weights,
            masters,
            roots,
            template,
            binary64: Pool::new(),
            double: Pool::new(),
            evaluator_limit: AtomicUsize::new(DEFAULT_EVALUATOR_LIMIT),
            multiple: WidthPool::new(),
            build_time: watch.elapsed(),
            operations,
            origin,
        })
    }

    /// Where the compiled evaluator came from (built or loaded from the cache).
    pub fn origin(&self) -> &EvaluatorOrigin {
        &self.origin
    }

    /// Largest number of double-double (and, separately, binary64) evaluators the
    /// projection creates, default [`DEFAULT_EVALUATOR_LIMIT`]; MPFR evaluators (all bit
    /// widths together) are limited to half of it, at least one. Each holds about 30 MB
    /// (more in MPFR); projections beyond the limit wait for an idle one. A projection
    /// takes about a quarter of a point's time, so with 16 threads about 4 run at once on
    /// average.
    pub fn set_evaluator_limit(&self, limit: usize) {
        self.evaluator_limit.store(limit.max(1), Ordering::Relaxed);
    }

    /// The limit of [`Projection::set_evaluator_limit`].
    pub fn evaluator_limit(&self) -> usize {
        self.evaluator_limit.load(Ordering::Relaxed)
    }

    /// Evaluators created so far: `(double-double, binary64)`.
    pub fn evaluators_created(&self) -> (usize, usize) {
        (self.double.created(), self.binary64.created())
    }

    /// MPFR evaluators: `(created so far, largest number alive at once)`. The second is at
    /// most half of [`Projection::evaluator_limit`] (at least one) at the time.
    pub fn multiple_evaluators(&self) -> (usize, usize) {
        self.multiple.statistics()
    }

    /// Number of coefficients.
    pub fn len(&self) -> usize {
        self.weights.len()
    }

    /// Whether there are no coefficients (never for the embedded document).
    pub fn is_empty(&self) -> bool {
        self.weights.is_empty()
    }

    /// Wall time of the construction (including loading or storing the cache file).
    pub fn build_time(&self) -> Duration {
        self.build_time
    }

    /// Arithmetic operations of the compiled program.
    pub fn operations(&self) -> usize {
        self.operations
    }

    fn make_binary64(&self) -> ExpressionEvaluator<Complex<f64>> {
        self.template
            .clone()
            .map_coeff(&|c| Complex::new(c.re.to_f64(), c.im.to_f64()))
    }

    fn make_double(&self) -> ExpressionEvaluator<Complex<DoubleFloat>> {
        self.template
            .clone()
            .map_coeff(&|c| Complex::new(DoubleFloat::from(&c.re), DoubleFloat::from(&c.im)))
    }

    fn make_multiple(&self, bits: u32) -> ExpressionEvaluator<Complex<Float>> {
        self.template.clone().map_coeff_with_prec(
            &|c| {
                Complex::new(
                    c.re.to_multi_prec_float(bits),
                    c.im.to_multi_prec_float(bits),
                )
            },
            bits,
        )
    }

    /// Exact radicands of the 14 coefficient roots at `point`.
    fn radicands(&self, point: &[Rational; 3]) -> Result<Vec<Rational>> {
        self.roots
            .iter()
            .map(|root| {
                let value = root.radicand.evaluate(point);
                if value.is_zero() {
                    Err(Error::Kinematics(format!(
                        "the form-factor root sqrt({}) has a branch point at (s, t, b) = \
                         ({:.6e}, {:.6e}, {:.6e})",
                        root.radicand.text(),
                        point[0].to_f64(),
                        point[1].to_f64(),
                        point[2].to_f64()
                    )))
                } else {
                    Ok(value)
                }
            })
            .collect()
    }

    /// The 2,470 coefficients at `point = (s, t, b)` in double-double and in binary64
    /// (the latter for the rounding estimate).
    fn coefficients_double(
        &self,
        point: &[Rational; 3],
        radicands: &[Rational],
    ) -> (Vec<Complex<DoubleFloat>>, Vec<Complex<f64>>) {
        let zero_dd = DoubleFloat::from(0.0);
        let mut params: Vec<Complex<DoubleFloat>> = point
            .iter()
            .map(|x| Complex::new(DoubleFloat::from(x), zero_dd))
            .collect();
        for (root, radicand) in self.roots.iter().zip(radicands) {
            let magnitude = DoubleFloat::from(&radicand.abs()).sqrt();
            let value = if radicand.is_negative() {
                let imaginary = if root.negative_slope {
                    -magnitude
                } else {
                    magnitude
                };
                Complex::new(zero_dd, imaginary)
            } else {
                Complex::new(magnitude, zero_dd)
            };
            params.push(value);
        }
        let params64: Vec<Complex<f64>> = params
            .iter()
            .map(|c| Complex::new(c.re.to_f64(), c.im.to_f64()))
            .collect();
        let n = self.weights.len();
        let mut double = vec![Complex::new(zero_dd, zero_dd); n];
        let mut binary = vec![Complex::new(0.0, 0.0); n];
        let limit = self.evaluator_limit.load(Ordering::Relaxed);
        self.double
            .take(limit, || self.make_double())
            .get()
            .evaluate(&params, &mut double);
        self.binary64
            .take(limit, || self.make_binary64())
            .get()
            .evaluate(&params64, &mut binary);
        (double, binary)
    }

    fn coefficients_multiple(
        &self,
        point: &[Rational; 3],
        radicands: &[Rational],
        bits: u32,
    ) -> Vec<Complex<Float>> {
        let zero = Float::new(bits);
        let mut params: Vec<Complex<Float>> = point
            .iter()
            .map(|x| Complex::new(x.to_multi_prec_float(bits), zero.clone()))
            .collect();
        for (root, radicand) in self.roots.iter().zip(radicands) {
            let magnitude = radicand.abs().to_multi_prec_float(bits).sqrt();
            let value = if radicand.is_negative() {
                let imaginary = if root.negative_slope {
                    -magnitude
                } else {
                    magnitude
                };
                Complex::new(zero.clone(), imaginary)
            } else {
                Complex::new(magnitude, zero.clone())
            };
            params.push(value);
        }
        let n = self.weights.len();
        let mut out = vec![Complex::new(zero.clone(), zero.clone()); n];
        // MPFR evaluators are cheap to rebuild (tens of milliseconds) but hold tens of MB
        // each: at most `multiple_limit` exist at once, whatever the number of threads.
        let limit = multiple_limit(self.evaluator_limit.load(Ordering::Relaxed));
        self.multiple
            .take(bits, limit, || self.make_multiple(bits))
            .get()
            .evaluate(&params, &mut out);
        out
    }

    /// The form factors at the physical point `point = (s, t, b)` (units of `mV^2`) for
    /// `mV^2 = mv2` GeV^2 from the master values of the seven needed vectors, with the
    /// error composition described in the module documentation.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for masters of the wrong shape or a non-positive `mv2` or
    /// too few MPFR bits, [`Error::Kinematics`] when a coefficient root has a branch point
    /// at the point or the point is degenerate.
    pub fn evaluate(
        &self,
        point: &[Rational; 3],
        mv2: &Rational,
        masters: &[MasterValues<'_>; SLOTS],
        arithmetic: Arithmetic,
    ) -> Result<Projected> {
        for (slot, values) in masters.iter().enumerate() {
            let dimension = if slot < 4 { 48 } else { 61 };
            if values.coefficients.len() < 5
                || values.errors.len() < 5
                || values.coefficients[..5]
                    .iter()
                    .any(|row| row.len() != dimension)
                || values.errors[..5].iter().any(|row| row.len() != dimension)
            {
                return Err(Error::InvalidInput(format!(
                    "master vector {slot} does not hold five epsilon orders of {dimension} masters"
                )));
            }
        }
        if mv2.is_zero() || mv2.is_negative() {
            return Err(Error::InvalidInput("mV^2 must be positive".into()));
        }
        let [s, t, b] = point;
        let u = &(b - s) - t;
        let (s64, t64, u64) = (s.to_f64(), t.to_f64(), u.to_f64());
        if !(s64 * t64 * u64).is_normal() {
            return Err(Error::Kinematics(format!(
                "degenerate point (s, t, u) = ({s64:.6e}, {t64:.6e}, {u64:.6e}) for the projection"
            )));
        }
        let classes = helicity_weights(&Mandelstam {
            s: s64,
            t: t64,
            u: u64,
            mh2: b.to_f64(),
        });
        let radicands = self.radicands(point)?;
        let (double, binary) = self.coefficients_double(point, &radicands);
        let n = self.weights.len();
        // Coefficient values in the working arithmetic, their magnitudes and rounding
        // estimates.
        let mut magnitudes = vec![0.0f64; n];
        let mut rounding = vec![0.0f64; n];
        let mut ill_conditioned = false;
        let (bits, unit, multiple) = match arithmetic {
            Arithmetic::Double => {
                for w in 0..n {
                    let size = magnitude_dd(&double[w]);
                    let difference = (binary[w].re - double[w].re.to_f64())
                        .hypot(binary[w].im - double[w].im.to_f64());
                    magnitudes[w] = size;
                    rounding[w] = if !difference.is_finite() || difference > 1e-2 * size {
                        ill_conditioned = true;
                        size
                    } else {
                        (difference * ROUNDING_SAFETY * (DOUBLE_DOUBLE_UNIT / BINARY64_UNIT))
                            .max(size * DOUBLE_DOUBLE_UNIT)
                    };
                }
                (106, DOUBLE_DOUBLE_UNIT, None)
            }
            Arithmetic::Multiple(bits) => {
                if bits < 107 {
                    return Err(Error::InvalidInput(format!(
                        "MPFR projection needs more than 106 bits, got {bits}"
                    )));
                }
                let values = self.coefficients_multiple(point, &radicands, bits);
                let unit = 2f64.powi(-(bits as i32));
                // The rounding is estimated against half the precision (double-double
                // below 213 bits): near threshold the double-double coefficients can be
                // meaningless while 128 bits are not.
                let half = bits / 2;
                let reference: Option<Vec<Complex<Float>>> =
                    (half > 106).then(|| self.coefficients_multiple(point, &radicands, half));
                let reference_unit = if half > 106 {
                    2f64.powi(-(half as i32))
                } else {
                    DOUBLE_DOUBLE_UNIT
                };
                let ratio = unit / reference_unit;
                for w in 0..n {
                    let size = magnitude_float(&values[w]);
                    let difference = match &reference {
                        Some(lower) => (lower[w].re.clone() - &values[w].re)
                            .to_f64()
                            .hypot((lower[w].im.clone() - &values[w].im).to_f64()),
                        None => (Float::from(double[w].re) - &values[w].re)
                            .to_f64()
                            .hypot((Float::from(double[w].im) - &values[w].im).to_f64()),
                    };
                    magnitudes[w] = size;
                    rounding[w] = if !difference.is_finite() || difference > 1e-2 * size {
                        ill_conditioned = true;
                        size
                    } else {
                        (difference * ROUNDING_SAFETY * ratio).max(size * unit)
                    };
                }
                (bits, unit, Some(values))
            }
        };
        // Normalisation -1 / (mV^4 (4 pi)^4).
        let pi = DoubleFloat::from(0.0).pi();
        let four_pi = pi * DoubleFloat::from(4.0);
        let mv2_dd = DoubleFloat::from(mv2);
        let normalization_dd =
            -(DoubleFloat::from(1.0) / (mv2_dd * mv2_dd * four_pi * four_pi * four_pi * four_pi));
        let normalization = normalization_dd.to_f64().abs();
        // Sums.
        let mut sum_magnitude = [0.0f64; 4];
        let mut counts = [0usize; 4];
        let mut coefficient_rounding = [0.0f64; 4];
        let values: [Complex<Float>; 4] = match &multiple {
            None => {
                let zero = DoubleFloat::from(0.0);
                let mut sums = [Complex::new(zero, zero); 4];
                for (w, weight) in self.weights.iter().enumerate() {
                    let master = &masters[weight.slot].coefficients[weight.epsilon][weight.index];
                    let m = master.to_double_float();
                    let product = double[w] * m;
                    let size_m = magnitude_dd(&m);
                    sums[weight.row] += product;
                    sum_magnitude[weight.row] += magnitudes[w] * size_m;
                    coefficient_rounding[weight.row] += rounding[w] * size_m;
                    counts[weight.row] += 1;
                }
                std::array::from_fn(|i| {
                    let value = sums[i] * Complex::new(normalization_dd, zero);
                    Complex::new(Float::from(value.re), Float::from(value.im))
                })
            }
            Some(coefficients) => {
                let zero = Float::new(bits);
                let mut sums: [Complex<Float>; 4] =
                    std::array::from_fn(|_| Complex::new(zero.clone(), zero.clone()));
                for (w, weight) in self.weights.iter().enumerate() {
                    let master = &masters[weight.slot].coefficients[weight.epsilon][weight.index];
                    let product = coefficients[w].clone() * master;
                    let size_m = magnitude_float(master);
                    sums[weight.row] += product;
                    sum_magnitude[weight.row] += magnitudes[w] * size_m;
                    coefficient_rounding[weight.row] += rounding[w] * size_m;
                    counts[weight.row] += 1;
                }
                let pi = zero.pi();
                let four_pi = pi * Float::with_val(bits, 4);
                let mv2_mp = mv2.to_multi_prec_float(bits);
                let denominator =
                    mv2_mp.clone() * &mv2_mp * &four_pi * &four_pi * &four_pi * &four_pi;
                let factor = -(Float::with_val(bits, 1) / denominator);
                std::array::from_fn(|i| {
                    let c = sums[i].clone();
                    Complex::new(c.re * &factor, c.im * &factor)
                })
            }
        };
        let mut rounding_errors = [0.0f64; 4];
        let mut cancellation_digits = [0.0f64; 4];
        for i in 0..4 {
            let accumulation = (counts[i] as f64 + 2.0) * unit * sum_magnitude[i];
            rounding_errors[i] = normalization * (coefficient_rounding[i] + accumulation)
                + 4.0 * unit * magnitude_float(&values[i]);
            let size = magnitude_float(&values[i]);
            cancellation_digits[i] = if size > 0.0 {
                (normalization * sum_magnitude[i] / size).log10().max(0.0)
            } else {
                f64::INFINITY
            };
        }
        // Master errors, per form factor and per helicity class and slot.
        let mut master_errors = [0.0f64; 4];
        let mut class_master = [0.0f64; 4];
        let mut slot_class = [[0.0f64; 4]; SLOTS];
        for master in &self.masters {
            let error = nearest_f64(&masters[master.slot].errors[master.epsilon][master.index]);
            if error == 0.0 {
                continue;
            }
            let mut by_row = [Complex::new(0.0f64, 0.0f64); 4];
            for &w in &master.weights {
                let row = self.weights[w].row;
                let c = match &multiple {
                    None => Complex::new(double[w].re.to_f64(), double[w].im.to_f64()),
                    Some(values) => Complex::new(values[w].re.to_f64(), values[w].im.to_f64()),
                };
                by_row[row] = Complex::new(by_row[row].re + c.re, by_row[row].im + c.im);
            }
            for row in 0..4 {
                master_errors[row] += normalization * by_row[row].re.hypot(by_row[row].im) * error;
            }
            for class in 0..4 {
                let mut re = 0.0;
                let mut im = 0.0;
                for row in 0..4 {
                    re += classes[class][row] * by_row[row].re;
                    im += classes[class][row] * by_row[row].im;
                }
                let contribution = normalization * re.hypot(im) * error;
                class_master[class] += contribution;
                slot_class[master.slot][class] += contribution;
            }
        }
        let mut class_rounding = [0.0f64; 4];
        let mut class_norm = 0.0f64;
        for class in 0..4 {
            let mut re = 0.0;
            let mut im = 0.0;
            for row in 0..4 {
                class_rounding[class] += classes[class][row].abs() * rounding_errors[row];
                re += classes[class][row] * values[row].re.to_f64();
                im += classes[class][row] * values[row].im.to_f64();
            }
            class_norm += re * re + im * im;
        }
        let norm = class_norm.sqrt();
        let relative = |parts: &[f64; 4]| -> f64 {
            let total = parts.iter().map(|x| x * x).sum::<f64>().sqrt();
            if norm > 0.0 {
                total / norm
            } else {
                f64::INFINITY
            }
        };
        let total: [f64; 4] = std::array::from_fn(|c| class_master[c] + class_rounding[c]);
        Ok(Projected {
            absolute_errors: std::array::from_fn(|i| master_errors[i] + rounding_errors[i]),
            master_errors,
            rounding_errors,
            relative_error: relative(&total),
            master_relative_error: relative(&class_master),
            rounding_relative_error: relative(&class_rounding),
            slot_relative_errors: std::array::from_fn(|slot| relative(&slot_class[slot])),
            cancellation_digits,
            ill_conditioned,
            bits,
            values,
        })
    }
}

impl std::fmt::Debug for Projection {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Projection")
            .field("coefficients", &self.weights.len())
            .field("operations", &self.operations)
            .field("build_time", &self.build_time)
            .finish()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The cache key covers the build recipe: another recipe digest gives another key,
    /// and a file stored under another recipe's key is refused even under this key's
    /// file name.
    #[test]
    fn cache_key_covers_the_build_recipe() {
        assert_eq!(
            *RECIPE_DIGEST,
            blake3::hash(RECIPE_SOURCE.as_bytes()).to_hex().to_string()
        );
        assert!(RECIPE_SOURCE.contains("fn cache_key_covers_the_build_recipe"));
        let key = cache_key(HORNER_ITERATIONS);
        assert_eq!(key, cache_key_with(HORNER_ITERATIONS, &RECIPE_DIGEST));
        let older = cache_key_with(HORNER_ITERATIONS, "an older recipe");
        assert_ne!(key, older);
        assert_ne!(key, cache_key(HORNER_ITERATIONS + 1));
        // A file written by the older recipe, renamed to this key's file name.
        let mut body = Vec::new();
        body.extend_from_slice(CACHE_MAGIC);
        body.extend_from_slice(older.as_bytes());
        body.extend_from_slice(&0u64.to_le_bytes());
        body.extend_from_slice(blake3::hash(&body).as_bytes());
        let directory =
            std::env::temp_dir().join(format!("pp_hj_recipe_key_{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let path = directory.join(format!("projection-{key}.bin"));
        std::fs::write(&path, &body).unwrap();
        let outcome = load_template(&path, &key, 1);
        std::fs::remove_dir_all(&directory).unwrap();
        assert!(
            matches!(&outcome, Err(message) if message.contains("cache key mismatch")),
            "{:?}",
            outcome.map(|t| t.is_some())
        );
    }

    /// The MPFR pool never holds more evaluators than its limit, whatever the number of
    /// concurrent requests and bit widths, and reuses idle ones of the right width.
    #[test]
    fn mpfr_pool_is_bounded() {
        let pool: WidthPool<Vec<u8>> = WidthPool::new();
        let made = AtomicUsize::new(0);
        std::thread::scope(|scope| {
            for thread in 0..8u32 {
                let (pool, made) = (&pool, &made);
                scope.spawn(move || {
                    for round in 0..50u32 {
                        let bits = [128, 256, 512][((thread + round) % 3) as usize];
                        let mut taken = pool.take(bits, 2, || {
                            made.fetch_add(1, Ordering::Relaxed);
                            vec![0u8; 1024]
                        });
                        taken.get()[0] = 1;
                        std::thread::yield_now();
                    }
                });
            }
        });
        let (created, peak) = pool.statistics();
        assert!(peak <= 2, "{peak}");
        assert_eq!(created, made.load(Ordering::Relaxed));
        assert!(pool.state.lock().unwrap().idle.len() <= 2);
        // One width only: evaluators are reused, not recreated.
        let single: WidthPool<u32> = WidthPool::new();
        for _ in 0..10 {
            let _ = single.take(128, 3, || 0).get();
        }
        assert_eq!(single.statistics(), (1, 1));
        assert_eq!(multiple_limit(DEFAULT_EVALUATOR_LIMIT), 3);
        assert_eq!(multiple_limit(1), 1);
    }

    /// Cache files of other keys are removed once they were not loaded for the stale age;
    /// recent ones, the current one and unrelated files stay.
    #[test]
    fn stale_cache_files_are_pruned() {
        let directory = std::env::temp_dir().join(format!("pp_hj_prune_{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let write = |name: &str, days: u64| {
            let path = directory.join(name);
            std::fs::write(&path, b"x").unwrap();
            let file = std::fs::OpenOptions::new()
                .append(true)
                .open(&path)
                .unwrap();
            let when = std::time::SystemTime::now() - Duration::from_secs(days * 24 * 3600);
            file.set_modified(when).unwrap();
            path
        };
        let current = write("projection-current.bin", 90);
        let old = write("projection-old.bin", 40);
        let recent = write("projection-recent.bin", 5);
        let interrupted = write(".projection-x.bin.1.2.tmp", 2);
        let unrelated = write("notes.txt", 400);
        let mut removed = prune_stale(&directory, &current, STALE_EVALUATOR_AGE);
        removed.sort();
        let mut expected = vec![old, interrupted];
        expected.sort();
        assert_eq!(removed, expected);
        assert!(current.exists() && recent.exists() && unrelated.exists());
        // A touched file is in use again.
        touch(&current);
        let age = std::fs::metadata(&current).unwrap().modified().unwrap();
        assert!(age.elapsed().unwrap() < Duration::from_secs(3600));
        std::fs::remove_dir_all(&directory).unwrap();
    }

    /// A slot reserved for an evaluator whose construction panics is given back: the
    /// pools' limits do not shrink (at limit 1 the next request would otherwise wait
    /// forever).
    #[test]
    fn a_panicking_construction_keeps_the_pool_limit() {
        let pool: WidthPool<u32> = WidthPool::new();
        // A new slot (none alive), then the replacement of the idle evaluator of another
        // width that the first round leaves.
        for bits in [128, 256] {
            let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                pool.take(bits, 1, || panic!("construction fails"));
            }));
            assert!(outcome.is_err());
            assert_eq!(pool.state.lock().unwrap().alive, 0, "{bits}");
            assert_eq!(*pool.take(bits, 1, || bits).get(), bits);
            assert_eq!(pool.state.lock().unwrap().alive, 1, "{bits}");
        }
        assert_eq!(pool.statistics(), (2, 1));
        let plain: Pool<u32> = Pool::new();
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            plain.take(1, || panic!("construction fails"));
        }));
        assert!(outcome.is_err());
        assert_eq!(plain.created(), 0);
        assert_eq!(*plain.take(1, || 3).get(), 3);
    }
}
