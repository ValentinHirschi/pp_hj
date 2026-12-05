//! On-disk cache of the compiled QCD coefficient evaluators.
//!
//! Compiling the two-loop `g g > H g` coefficients takes about 20 s; the optimised
//! evaluator (Symbolica's serde encoding through bincode) is stored in the evaluator cache
//! directory of pp_hj ([`crate::ew::projection::evaluator_cache_dir`]:
//! `$PP_HJ_EVALUATOR_CACHE`, `$XDG_CACHE_HOME/pp_hj` or `~/.cache/pp_hj`; `off` disables it)
//! as `qcd-<name>-<key>.bin`. The key covers the embedded data, the Symbolica and pp_hj
//! versions, the build recipe (the source of [`super::coefficients`] and of this file), the
//! piece and the architecture. The file holds the compact program
//! ([`super::numeric::Program`], exported from the compiled evaluator) rather than the
//! evaluator, so that loading needs no export (Symbolica's takes about 10 s for the
//! two-loop `g g > H g` program). A program built here must reproduce Symbolica's own
//! evaluator, bit for bit in binary64, at a fixed parameter point, else the build fails;
//! the values at that point are stored with it. A loaded program is accepted only if the
//! file's digest matches, it is well formed and it reproduces the stored values bit for
//! bit; otherwise it is rebuilt.

use std::path::{Path, PathBuf};

use symbolica::domains::float::Complex;
use symbolica::domains::rational::Rational;
use symbolica::evaluate::ExpressionEvaluator;

use super::numeric::Program;
use crate::{Error, Result};

const MAGIC: &[u8] = b"pp_hj compiled qcd program v1\n";
const RECIPE: &str = concat!(include_str!("coefficients.rs"), include_str!("evaluator_cache.rs"), include_str!("numeric.rs"));

/// Where a compiled evaluator came from.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Origin {
    Built { stored: Option<PathBuf>, note: Option<String> },
    Loaded(PathBuf),
}

/// The cache key of an evaluator built from `data` for `name` with `horner` iterations.
pub fn key(data: &[u8], name: &str, horner: usize) -> String {
    let mut h = blake3::Hasher::new();
    h.update(MAGIC);
    h.update(data);
    h.update(symbolica::license::LicenseManager::get_version().as_bytes());
    h.update(env!("CARGO_PKG_VERSION").as_bytes());
    h.update(RECIPE.as_bytes());
    h.update(name.as_bytes());
    h.update(&(horner as u64).to_le_bytes());
    h.update(std::env::consts::ARCH.as_bytes());
    h.finalize().to_hex()[..32].to_owned()
}

fn check_parameters(n: usize) -> Vec<Complex<f64>> {
    (0..n)
        .map(|k| {
            let x = 1.0 + 0.137 * k as f64;
            if k % 3 == 0 { Complex::new(0.3, x) } else { Complex::new(x, -0.1) }
        })
        .collect()
}

/// Check that `program` reproduces Symbolica's evaluator `template`, bit for bit in
/// binary64, at the check parameters (the interpreter of [`Program`] follows the
/// evaluator's instructions; this makes the identity a fact of every build, not only of
/// the unit tests).
fn check_against_symbolica(
    program: &Program,
    template: ExpressionEvaluator<Complex<Rational>>,
    n_params: usize,
    n_outputs: usize,
) -> Result<()> {
    let mut reference = template.map_coeff(&|c| Complex::new(c.re.to_f64(), c.im.to_f64()));
    let params = check_parameters(n_params);
    let mut want = vec![Complex::new(0.0f64, 0.0); n_outputs];
    reference.evaluate(&params, &mut want);
    let got = program.evaluate_once(&0.0f64, &params);
    let same = |a: &Complex<f64>, b: &Complex<f64>| {
        let bits = |x: f64, y: f64| x.to_bits() == y.to_bits() || (x.is_nan() && y.is_nan());
        bits(a.re, b.re) && bits(a.im, b.im)
    };
    if got.len() != want.len() {
        return Err(Error::Unsupported(format!(
            "QCD coefficients: the exported program has {} outputs, Symbolica's evaluator {}",
            got.len(),
            want.len()
        )));
    }
    if let Some(i) = (0..got.len()).find(|&i| !same(&got[i], &want[i])) {
        return Err(Error::Unsupported(format!(
            "QCD coefficients: the exported program does not reproduce Symbolica's evaluator at the check \
             point (output {i}: {:?} against {:?})",
            got[i], want[i]
        )));
    }
    Ok(())
}

fn check_bytes(program: &Program, n_params: usize, n_outputs: usize) -> Vec<u8> {
    let out = program.evaluate_once(&0.0f64, &check_parameters(n_params));
    let mut bytes = Vec::with_capacity(16 * n_outputs);
    for v in out {
        bytes.extend_from_slice(&v.re.to_bits().to_le_bytes());
        bytes.extend_from_slice(&v.im.to_bits().to_le_bytes());
    }
    bytes
}

/// A compiled program with the operation count of its evaluator.
pub struct Compiled {
    pub program: Program,
    /// Additions, multiplications and inversions of the evaluator.
    pub operations: usize,
}

fn compiled(template: &ExpressionEvaluator<Complex<Rational>>) -> Result<Compiled> {
    let count = template.count_operations();
    Ok(Compiled {
        program: Program::new(template)?,
        operations: count.additions + count.multiplications + count.inversions,
    })
}

fn load(path: &Path, key: &str, n_params: usize, n_outputs: usize) -> std::result::Result<Option<Compiled>, String> {
    let bytes = match std::fs::read(path) {
        Ok(b) => b,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(format!("{}: {e}", path.display())),
    };
    let end = bytes.len().checked_sub(32).ok_or("cache file too short")?;
    let (body, digest) = bytes.split_at(end);
    if blake3::hash(body).as_bytes() != digest {
        return Err("cache file digest mismatch".into());
    }
    let rest = body.strip_prefix(MAGIC).ok_or("not a QCD evaluator cache file")?;
    let rest = rest.strip_prefix(key.as_bytes()).ok_or("cache key mismatch")?;
    if rest.len() < 8 {
        return Err("truncated cache file".into());
    }
    let (len, rest) = rest.split_at(8);
    let len = u64::from_le_bytes(len.try_into().expect("eight bytes")) as usize;
    if rest.len() < len {
        return Err("truncated cache file".into());
    }
    let (payload, check) = rest.split_at(len);
    let ((operations, program), _): ((u64, Program), usize) =
        bincode::serde::decode_from_slice(payload, bincode::config::standard()).map_err(|e| format!("cache payload: {e}"))?;
    program.validate().map_err(|e| e.to_string())?;
    let compiled = Compiled {
        program,
        operations: operations as usize,
    };
    if compiled.program.params() != n_params
        || compiled.program.outputs() != n_outputs
        || check_bytes(&compiled.program, n_params, n_outputs) != check
    {
        return Err("the cached evaluator does not reproduce its recorded values".into());
    }
    Ok(Some(compiled))
}

fn store(dir: &Path, path: &Path, key: &str, compiled: &Compiled, n_params: usize, n_outputs: usize) -> std::result::Result<(), String> {
    std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let payload = bincode::serde::encode_to_vec((compiled.operations as u64, &compiled.program), bincode::config::standard())
        .map_err(|e| format!("encoding the program: {e}"))?;
    let program = &compiled.program;
    let mut body = Vec::with_capacity(payload.len() + 16 * n_outputs + 128);
    body.extend_from_slice(MAGIC);
    body.extend_from_slice(key.as_bytes());
    body.extend_from_slice(&(payload.len() as u64).to_le_bytes());
    body.extend_from_slice(&payload);
    body.extend_from_slice(&check_bytes(program, n_params, n_outputs));
    let digest = blake3::hash(&body);
    body.extend_from_slice(digest.as_bytes());
    let stamp = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_nanos());
    let tmp = dir.join(format!(".qcd.{}.{stamp}.tmp", std::process::id()));
    std::fs::write(&tmp, &body).map_err(|e| format!("{}: {e}", tmp.display()))?;
    std::fs::rename(&tmp, path).map_err(|e| {
        let _ = std::fs::remove_file(&tmp);
        format!("{}: {e}", path.display())
    })
}

/// The file of `name` with `key` in the cache directory `dir`.
fn file_of(dir: &Path, name: &str, key: &str) -> PathBuf {
    dir.join(format!("qcd-{name}-{key}.bin"))
}

/// Whether the cache directory holds a file for the program of `name` built from `data`
/// with `horner` iterations: [`cached`] then reads it instead of compiling (and compiles
/// all the same if the file fails its checks). `false` without a cache directory.
pub fn is_stored(data: &[u8], name: &str, horner: usize) -> bool {
    crate::ew::projection::evaluator_cache_dir().is_some_and(|dir| file_of(&dir, name, &key(data, name, horner)).is_file())
}

/// The program of `name` from the cache directory, or built with `build` and stored.
/// Cache problems never fail: they are reported in the [`Origin`].
pub fn cached(
    data: &[u8],
    name: &str,
    horner: usize,
    n_params: usize,
    n_outputs: usize,
    build: impl FnOnce() -> Result<ExpressionEvaluator<Complex<Rational>>>,
) -> Result<(Compiled, Origin)> {
    let dir = crate::ew::projection::evaluator_cache_dir();
    let key = key(data, name, horner);
    let file = dir.as_ref().map(|d| file_of(d, name, &key));
    let mut note = None;
    if let Some(path) = &file {
        match load(path, &key, n_params, n_outputs) {
            Ok(Some(t)) => {
                if let Ok(f) = std::fs::OpenOptions::new().append(true).open(path) {
                    let _ = f.set_modified(std::time::SystemTime::now());
                }
                return Ok((t, Origin::Loaded(path.clone())));
            }
            Ok(None) => {}
            Err(problem) => note = Some(format!("cache file not used: {problem}")),
        }
    }
    let template = build()?;
    let result = compiled(&template)?;
    check_against_symbolica(&result.program, template, n_params, n_outputs)?;
    let stored = match (&dir, &file) {
        (Some(d), Some(path)) => match store(d, path, &key, &result, n_params, n_outputs) {
            Ok(()) => Some(path.clone()),
            Err(problem) => {
                note = Some(format!("cache file not written: {problem}"));
                None
            }
        },
        _ => None,
    };
    Ok((result, Origin::Built { stored, note }))
}

/// Error for an evaluator that cannot be compiled.
pub fn compile_error(e: impl std::fmt::Debug) -> Error {
    Error::Unsupported(format!("QCD coefficients: {e:?}"))
}
