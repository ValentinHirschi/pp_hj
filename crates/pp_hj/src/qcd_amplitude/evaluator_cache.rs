//! On-disk cache of the compiled QCD coefficient evaluators.
//!
//! Compiling the two-loop `g g > H g` coefficients takes about 20 s; the optimised
//! evaluator (Symbolica's serde encoding through bincode) is stored in the evaluator cache
//! directory of pp_hj ([`crate::ew::projection::evaluator_cache_dir`]:
//! `$PP_HJ_EVALUATOR_CACHE`, `$XDG_CACHE_HOME/pp_hj` or `~/.cache/pp_hj`; `off` disables it)
//! as `qcd-<name>-<key>.bin`. The key covers the embedded data, the Symbolica and pp_hj
//! versions, the build recipe (the source of [`super::coefficients`] and of this file), the
//! piece and the architecture. A loaded evaluator is accepted only if the file's digest
//! matches and it reproduces, bit for bit, the binary64 values of all outputs at a fixed
//! parameter point recorded when it was built; otherwise it is rebuilt.

use std::path::{Path, PathBuf};

use symbolica::domains::float::Complex;
use symbolica::domains::rational::Rational;
use symbolica::evaluate::ExpressionEvaluator;

use crate::{Error, Result};

const MAGIC: &[u8] = b"pp_hj compiled qcd coefficients v1\n";
const RECIPE: &str = concat!(include_str!("coefficients.rs"), include_str!("evaluator_cache.rs"));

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

fn check_bytes(template: &ExpressionEvaluator<Complex<Rational>>, n_params: usize, n_outputs: usize) -> Vec<u8> {
    let mut e = template
        .clone()
        .map_coeff(&|c| Complex::new(c.re.to_f64(), c.im.to_f64()));
    let mut out = vec![Complex::new(0.0, 0.0); n_outputs];
    e.evaluate(&check_parameters(n_params), &mut out);
    let mut bytes = Vec::with_capacity(16 * n_outputs);
    for v in out {
        bytes.extend_from_slice(&v.re.to_bits().to_le_bytes());
        bytes.extend_from_slice(&v.im.to_bits().to_le_bytes());
    }
    bytes
}

fn load(path: &Path, key: &str, n_params: usize, n_outputs: usize) -> std::result::Result<Option<ExpressionEvaluator<Complex<Rational>>>, String> {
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
    let (template, _): (ExpressionEvaluator<Complex<Rational>>, usize) =
        bincode::serde::decode_from_slice(payload, bincode::config::standard()).map_err(|e| format!("cache payload: {e}"))?;
    if check_bytes(&template, n_params, n_outputs) != check {
        return Err("the cached evaluator does not reproduce its recorded values".into());
    }
    Ok(Some(template))
}

fn store(dir: &Path, path: &Path, key: &str, template: &ExpressionEvaluator<Complex<Rational>>, n_params: usize, n_outputs: usize) -> std::result::Result<(), String> {
    std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let payload = bincode::serde::encode_to_vec(template, bincode::config::standard()).map_err(|e| format!("encoding the evaluator: {e}"))?;
    let mut body = Vec::with_capacity(payload.len() + 16 * n_outputs + 128);
    body.extend_from_slice(MAGIC);
    body.extend_from_slice(key.as_bytes());
    body.extend_from_slice(&(payload.len() as u64).to_le_bytes());
    body.extend_from_slice(&payload);
    body.extend_from_slice(&check_bytes(template, n_params, n_outputs));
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

/// The evaluator of `name` from the cache directory, or built with `build` and stored.
/// Cache problems never fail: they are reported in the [`Origin`].
pub fn cached(
    data: &[u8],
    name: &str,
    horner: usize,
    n_params: usize,
    n_outputs: usize,
    build: impl FnOnce() -> Result<ExpressionEvaluator<Complex<Rational>>>,
) -> Result<(ExpressionEvaluator<Complex<Rational>>, Origin)> {
    let dir = crate::ew::projection::evaluator_cache_dir();
    let key = key(data, name, horner);
    let file = dir.as_ref().map(|d| d.join(format!("qcd-{name}-{key}.bin")));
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
    let stored = match (&dir, &file) {
        (Some(d), Some(path)) => match store(d, path, &key, &template, n_params, n_outputs) {
            Ok(()) => Some(path.clone()),
            Err(problem) => {
                note = Some(format!("cache file not written: {problem}"));
                None
            }
        },
        _ => None,
    };
    Ok((template, Origin::Built { stored, note }))
}

/// Error for an evaluator that cannot be compiled.
pub fn compile_error(e: impl std::fmt::Debug) -> Error {
    Error::Unsupported(format!("QCD coefficients: {e:?}"))
}
