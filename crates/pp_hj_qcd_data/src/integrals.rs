//! Conversion of the old cache's DiffExp vectors (`Integrals/*.m`, grid `DataPoints/*.m`,
//! or the JSON export of the O2 chain) and processed `MS` values into plain JSON test
//! data (decimal strings, exact rational points).

use std::path::Path;

use pp_hj::qcd_amplitude::data::{DiffExpVectorRecord, MasterValuesRecord};
use symbolica::domains::rational::Rational;

use crate::mma::{self, Expr};

fn exact(e: &Expr) -> Result<Rational, String> {
    // the point association may hold unevaluated rational arithmetic
    crate::masters::eval(e, &[])
}

/// A complex number as `(re, im)` decimal strings.
fn complex(e: &Expr) -> Result<(String, String), String> {
    fn real(e: &Expr) -> Option<String> {
        e.number_text()
    }
    match e {
        Expr::Int(_) | Expr::Real { .. } => Ok((real(e).unwrap(), "0".into())),
        Expr::Neg(a) => {
            let (r, i) = complex(a)?;
            let neg = |x: String| if x == "0" { x } else if let Some(y) = x.strip_prefix('-') { y.to_string() } else { format!("-{x}") };
            Ok((neg(r), neg(i)))
        }
        Expr::Mul(v) if v.len() == 2 && v[1] == Expr::Sym("I".into()) => Ok(("0".into(), real(&v[0]).ok_or("bad imaginary part")?)),
        Expr::Sym(s) if s == "I" => Ok(("0".into(), "1".into())),
        Expr::Add(v) if v.len() == 2 => {
            let zero = |x: &str| x.parse::<f64>().map(|y| y == 0.0).unwrap_or(false);
            let (r1, i1) = complex(&v[0])?;
            let (r2, i2) = complex(&v[1])?;
            if (!zero(&r1) && !zero(&r2)) || (!zero(&i1) && !zero(&i2)) {
                return Err("sum of two numbers on the same axis".into());
            }
            let pick = |a: String, b: String| if zero(&a) { b } else { a };
            Ok((pick(r1, r2), pick(i1, i2)))
        }
        other => Err(format!("not a number: {other:?}")),
    }
}

fn point_of(assoc: &Expr) -> Result<[String; 3], String> {
    let mut out = [String::new(), String::new(), String::new()];
    for rule in assoc.args() {
        let Expr::Rule(k, v) = rule else { return Err("bad point".into()) };
        let Expr::Sym(name) = k.as_ref() else { return Err("bad point key".into()) };
        let slot = match name.as_str() {
            "s" => 0,
            "t" => 1,
            "pp4" => 2,
            other => return Err(format!("unexpected coordinate {other}")),
        };
        out[slot] = exact(v)?.to_string();
    }
    Ok(out)
}

/// Convert one DiffExp record file.
pub fn convert(path: &Path) -> Result<DiffExpVectorRecord, String> {
    let text = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    if path.extension().is_some_and(|e| e == "json") {
        return convert_json(&text);
    }
    let e = mma::parse(&text)?;
    let parts = e.args();
    if parts.len() < 2 {
        return Err("expected {point, results, errors}".into());
    }
    let point = point_of(&parts[0])?;
    let values = parts[1]
        .args()
        .iter()
        .map(|row| row.args().iter().map(complex).collect::<Result<Vec<_>, _>>())
        .collect::<Result<Vec<_>, _>>()?;
    let errors = match parts.get(2) {
        Some(errs) => errs
            .args()
            .iter()
            .map(|row| row.args().iter().map(|x| x.number_text().ok_or("bad error".to_string())).collect::<Result<Vec<_>, _>>())
            .collect::<Result<Vec<_>, _>>()?,
        None => Vec::new(),
    };
    Ok(DiffExpVectorRecord { point, values, errors })
}

fn wolfram_number(v: &serde_json::Value) -> Result<(String, String), String> {
    match v {
        serde_json::Value::String(s) => complex(&mma::parse(s)?),
        serde_json::Value::Array(a) if a.len() == 2 => {
            let re = complex(&mma::parse(a[0].as_str().ok_or("bad re")?)?)?.0;
            let im = complex(&mma::parse(a[1].as_str().ok_or("bad im")?)?)?.0;
            Ok((re, im))
        }
        other => Err(format!("bad number {other}")),
    }
}

fn convert_json(text: &str) -> Result<DiffExpVectorRecord, String> {
    let v: serde_json::Value = serde_json::from_str(text).map_err(|e| e.to_string())?;
    let p = &v["point"];
    let get = |k: &str| -> Result<String, String> {
        let s = p[k].as_str().ok_or("point")?;
        Ok(exact(&mma::parse(s)?)?.to_string())
    };
    let point = [get("s")?, get("t")?, get("pp4")?];
    let values = v["results"]
        .as_array()
        .ok_or("results")?
        .iter()
        .map(|row| row.as_array().ok_or("row".to_string())?.iter().map(wolfram_number).collect::<Result<Vec<_>, _>>())
        .collect::<Result<Vec<_>, _>>()?;
    let errors = v["errors"]
        .as_array()
        .ok_or("errors")?
        .iter()
        .map(|row| {
            row.as_array()
                .ok_or("row".to_string())?
                .iter()
                .map(|x| Ok(wolfram_number(x)?.0))
                .collect::<Result<Vec<_>, String>>()
        })
        .collect::<Result<Vec<_>, _>>()?;
    Ok(DiffExpVectorRecord { point, values, errors })
}

/// Convert an exported processed file (O2 `Processed/*.json`) into `MS` values.
pub fn convert_processed(path: &Path) -> Result<MasterValuesRecord, String> {
    let text = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    let v: serde_json::Value = serde_json::from_str(&text).map_err(|e| e.to_string())?;
    let mut values = Vec::new();
    for entry in v["values"].as_array().ok_or("values")? {
        let a = entry.as_array().ok_or("entry")?;
        let label = a[0].as_str().ok_or("label")?;
        let label = label.trim_start_matches("MS(").trim_end_matches(')').to_string();
        let (re, im) = wolfram_number(&a[1])?;
        values.push((label, re, im));
    }
    Ok(MasterValuesRecord { values })
}

/// One coefficient of a cached form factor: form factor `ff` (1-based), piece (the
/// plugin switch without `inc`), powers of `eps`, `log(mu)`, `nq`, `Kmos`, `Kyos`, value.
#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct CachedTerm {
    pub ff: u8,
    pub piece: String,
    pub eps: i32,
    pub log_mu: u32,
    pub nq: u32,
    pub kmos: u32,
    pub kyos: u32,
    pub re: f64,
    pub im: f64,
}

/// Split at top-level occurrences of `sep`.
fn split_top(text: &str, sep: char) -> Vec<String> {
    let mut out = Vec::new();
    let mut depth = 0i32;
    let mut cur = String::new();
    let chars: Vec<char> = text.chars().collect();
    for (k, &c) in chars.iter().enumerate() {
        match c {
            '(' => depth += 1,
            ')' => depth -= 1,
            _ => {}
        }
        // a '+' inside a number exponent (e-11) is never at depth 0 here: numbers are in parentheses
        if c == sep && depth == 0 && !(sep == '+' && k > 0 && (chars[k - 1] == 'e' || chars[k - 1] == 'E')) {
            out.push(std::mem::take(&mut cur));
        } else {
            cur.push(c);
        }
    }
    out.push(cur);
    out
}

/// Parse the cached form factors of the old exact mode (`formfactors/*.json` of the export).
pub fn convert_formfactors(path: &Path) -> Result<Vec<CachedTerm>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    let v: serde_json::Value = serde_json::from_str(&text).map_err(|e| e.to_string())?;
    let mut out = Vec::new();
    for (k, ff) in v["form_factors"].as_array().ok_or("form_factors")?.iter().enumerate() {
        let ff = ff.as_str().ok_or("form factor text")?;
        for term in split_top(ff, '+') {
            let factors = split_top(&term, '*');
            let num = factors[0].trim();
            let inner = num.strip_prefix('(').and_then(|x| x.strip_suffix(')')).ok_or("numeric factor")?;
            // re+(im)*𝑖
            let parts = split_top(inner, '+');
            if parts.len() != 2 {
                return Err(format!("bad complex number {num}"));
            }
            let re: f64 = parts[0].parse().map_err(|_| format!("bad real part {}", parts[0]))?;
            let im_text = parts[1].strip_suffix("*𝑖").ok_or("imaginary unit")?;
            let im: f64 = im_text.trim_start_matches('(').trim_end_matches(')').parse().map_err(|_| format!("bad imaginary part {im_text}"))?;
            let mut t = CachedTerm { ff: (k + 1) as u8, piece: String::new(), eps: 0, log_mu: 0, nq: 0, kmos: 0, kyos: 0, re, im };
            for f in &factors[1..] {
                let (base, power) = match f.split_once('^') {
                    Some((b, p)) => {
                        let p = p.trim_start_matches('(').trim_end_matches(')');
                        (b.to_string(), p.parse::<i32>().map_err(|_| format!("bad power {f}"))?)
                    }
                    None => (f.to_string(), 1),
                };
                match base.as_str() {
                    "eps" => t.eps = power,
                    "log(mu)" => t.log_mu = power as u32,
                    "nq" => t.nq = power as u32,
                    "Kmos" => t.kmos = power as u32,
                    "Kyos" => t.kyos = power as u32,
                    "yt" | "yb" => {}
                    s if s.starts_with("incy") => t.piece = s.trim_start_matches("inc").to_string(),
                    other => return Err(format!("unexpected factor {other}")),
                }
            }
            out.push(t);
        }
    }
    Ok(out)
}
