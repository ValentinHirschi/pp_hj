//! Evaluator #2 data: the final amplitude files `FFs1Loop`/`FFs2Loop` decomposed into
//! coefficients of the master values.
//!
//! Every form factor is a sum of terms
//! `switch * yukawa * kernel(eps) * eps^p * ln(mu^2)^n * nq^a Kmos^b Kyos^c * c(s,t,u,pp4,m,r) * MS(label, k)`,
//! where the kernel collects all non-polynomial `eps` dependence:
//! `pi^j exp(eps (x1 ln2 + x2 gamma_E + x3 ln pi + x4 ln mt^2 + x5 ln mb^2 + x6 ln mu^2)) Gamma(1-eps)^g`.
//! The decomposition never expands the kinematic coefficients `c`; it only distributes
//! the structural factors (switches, Yukawas, kernels, `eps`, `ln mu`, `nq`, `Kmos`,
//! `Kyos`, masters). Terms carrying an `ORDER(..)` marker lie beyond the stored order and
//! are checked and dropped.
//!
//! The pieces `ytqcd`, `ytmt` (two loops) and `top` (one loop) are taken from the
//! top-only file; the bottom pieces `ybqcd`, `ybmb`, `bottom` are the same expressions
//! with the loop mass `mt -> mb` (checked against the top-bottom file at a rational point
//! in MPFR at [`CHECK_BITS`] bits, to [`CHECK_TOLERANCE`]); the two-mass pieces `ytmb`,
//! `ybmt` come from the top-bottom file.

use std::collections::{BTreeMap, HashMap};
use std::path::Path;

use pp_hj::qcd_amplitude::data::{AMPLITUDE_SCHEMA, AmplitudeRecord, AmplitudeTermRecord, KernelRecord};
use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::domains::float::{Complex, Float, Real, RealLike};
use symbolica::domains::rational::Rational;

use crate::masters::parse_atom;

/// The six logarithms of a kernel: `ln 2, gamma_E, ln pi, ln mt^2, ln mb^2, ln mu^2`.
const LN2: usize = 0;
const GAMMA_E: usize = 1;
const LNPI: usize = 2;
const LNMT2: usize = 3;
const LNMB2: usize = 4;
const LNMU2: usize = 5;

#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Default)]
struct Kernel {
    pi_power: i64,
    exponents: [Rational; 6],
    gamma: u32,
}

impl Kernel {
    fn times(&self, other: &Kernel) -> Kernel {
        let mut exponents = self.exponents.clone();
        for (a, b) in exponents.iter_mut().zip(&other.exponents) {
            *a = &*a + b;
        }
        Kernel {
            pi_power: self.pi_power + other.pi_power,
            exponents,
            gamma: self.gamma + other.gamma,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Default)]
struct Key {
    piece: Option<String>,
    yukawa: Option<String>,
    kernel: Kernel,
    eps: i64,
    log: u32,
    nq: u32,
    kmos: u32,
    kyos: u32,
    master: Option<(String, u8)>,
    order_marker: bool,
}

impl Key {
    fn times(&self, other: &Key) -> Result<Key, String> {
        let one = |a: &Option<String>, b: &Option<String>, what: &str| -> Result<Option<String>, String> {
            match (a, b) {
                (Some(_), Some(_)) => Err(format!("two {what} factors in one term")),
                (Some(x), None) | (None, Some(x)) => Ok(Some(x.clone())),
                (None, None) => Ok(None),
            }
        };
        let master = match (&self.master, &other.master) {
            (Some(_), Some(_)) => return Err("product of two masters".into()),
            (Some(x), None) | (None, Some(x)) => Some(x.clone()),
            (None, None) => None,
        };
        Ok(Key {
            piece: one(&self.piece, &other.piece, "switch")?,
            yukawa: one(&self.yukawa, &other.yukawa, "Yukawa")?,
            kernel: self.kernel.times(&other.kernel),
            eps: self.eps + other.eps,
            log: self.log + other.log,
            nq: self.nq + other.nq,
            kmos: self.kmos + other.kmos,
            kyos: self.kyos + other.kyos,
            master,
            order_marker: self.order_marker || other.order_marker,
        })
    }
}

/// A sum of terms: key and the product of kinematic factors.
type Terms = Vec<(Key, Vec<Atom>)>;

fn short(name: &str) -> &str {
    name.rsplit("::").next().unwrap_or(name)
}

fn is_structural_symbol(name: &str) -> bool {
    matches!(
        name,
        "eps" | "mu" | "nq" | "Kmos" | "Kyos" | "yt" | "yb" | "EulerGamma"
    ) || name.starts_with("incy")
}

/// Whether a subexpression contains anything structural.
fn structural(a: AtomView) -> bool {
    let mut found = false;
    a.visitor(&mut |x| {
        if found {
            return false;
        }
        match x {
            AtomView::Var(v) => {
                let n = v.get_symbol().get_name().to_string();
                let n = short(&n);
                if is_structural_symbol(n) || n == "𝜋" || n == "𝑒" {
                    found = true;
                }
            }
            AtomView::Fun(f) => {
                let n = f.get_symbol().get_name().to_string();
                let n = short(&n);
                if matches!(n, "MS" | "ORDER" | "Gamma") {
                    found = true;
                }
            }
            _ => {}
        }
        !found
    });
    found
}

/// Logarithm of a positive kinematic base as a kernel exponent vector (`PowerExpand`).
fn log_of(base: AtomView, scale: &Rational, out: &mut [Rational; 6]) -> Result<(), String> {
    match base {
        AtomView::Num(n) => {
            let text = base.to_string();
            match text.as_str() {
                "2" => out[LN2] = &out[LN2] + scale,
                "1" => {}
                _ => return Err(format!("logarithm of the number {text}")),
            }
            let _ = n;
        }
        AtomView::Var(v) => {
            let name = v.get_symbol().get_name().to_string();
            match short(&name) {
                "𝜋" => out[LNPI] = &out[LNPI] + scale,
                "𝑒" => {}
                "mt" => out[LNMT2] = &out[LNMT2] + &(scale * &Rational::new(1, 2)),
                "mb" => out[LNMB2] = &out[LNMB2] + &(scale * &Rational::new(1, 2)),
                "mu" => out[LNMU2] = &out[LNMU2] + &(scale * &Rational::new(1, 2)),
                other => return Err(format!("logarithm of {other}")),
            }
        }
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            let k = rational_of(e).ok_or_else(|| format!("logarithm of a power with exponent {e}"))?;
            log_of(b, &(scale * &k), out)?;
        }
        AtomView::Mul(m) => {
            for x in m.iter() {
                log_of(x, scale, out)?;
            }
        }
        other => return Err(format!("logarithm of {other}")),
    }
    Ok(())
}

fn rational_of(a: AtomView) -> Option<Rational> {
    match a {
        AtomView::Num(_) => {
            let s = a.to_string();
            let s = s.trim_start_matches('(').trim_end_matches(')');
            pp_hj::cache::parse_rational(s).ok()
        }
        _ => None,
    }
}

/// Split `e` into `a + b eps` with `a, b` free of `eps`; `b` returned as an atom.
fn linear_in_eps(e: AtomView, eps: symbolica::atom::Symbol) -> Result<(Atom, Atom), String> {
    let expanded = e.expand();
    let list = expanded.coefficient_list::<i8>(&[Atom::var(eps)]);
    let mut a = Atom::num(0);
    let mut b = Atom::num(0);
    for (power, coef) in list {
        if power == Atom::num(1) {
            a = coef;
        } else if power == Atom::var(eps) {
            b = coef;
        } else {
            return Err(format!("exponent {e} is not linear in eps"));
        }
    }
    Ok((a, b))
}

struct Context {
    eps: symbolica::atom::Symbol,
    /// Kinematic replacement of `log(mt^-2)` etc.
    lnmt2: Atom,
    lnmb2: Atom,
}

fn constant_key() -> Key {
    Key::default()
}

fn product(a: Terms, b: Terms) -> Result<Terms, String> {
    let mut out = Vec::with_capacity(a.len() * b.len());
    for (ka, fa) in &a {
        for (kb, fb) in &b {
            let mut f = fa.clone();
            f.extend(fb.iter().cloned());
            out.push((ka.times(kb)?, f));
        }
    }
    Ok(out)
}

fn decompose(a: AtomView, cx: &Context) -> Result<Terms, String> {
    if !structural(a) {
        // log(mt^-2), log(mb^-2) are kinematic but need rewriting
        return Ok(vec![(constant_key(), vec![kinematic(a, cx)?])]);
    }
    match a {
        AtomView::Var(v) => {
            let name = v.get_symbol().get_name().to_string();
            let n = short(&name);
            let mut k = constant_key();
            match n {
                "eps" => k.eps = 1,
                "nq" => k.nq = 1,
                "Kmos" => k.kmos = 1,
                "Kyos" => k.kyos = 1,
                "yt" | "yb" => k.yukawa = Some(n.to_string()),
                "𝜋" => k.kernel.pi_power = 1,
                s if s.starts_with("incy") => k.piece = Some(s.trim_start_matches("inc").to_string()),
                other => return Err(format!("unexpected structural symbol {other}")),
            }
            Ok(vec![(k, vec![])])
        }
        AtomView::Fun(f) => {
            let name = f.get_symbol().get_name().to_string();
            match short(&name) {
                "MS" => {
                    let args: Vec<String> = f.iter().map(|x| x.to_string()).collect();
                    if args.len() != 5 {
                        return Err(format!("MS with {} arguments", args.len()));
                    }
                    let order: u8 = args[4].parse().map_err(|_| "MS order")?;
                    let label = args[..4].join(",");
                    let mut k = constant_key();
                    k.master = Some((label, order));
                    Ok(vec![(k, vec![])])
                }
                "ORDER" => {
                    let mut k = constant_key();
                    k.order_marker = true;
                    Ok(vec![(k, vec![])])
                }
                "Gamma" => {
                    let arg = f.iter().next().ok_or("Gamma without argument")?;
                    let check = (arg.to_owned() - (Atom::num(1) - Atom::var(cx.eps))).expand();
                    if !check.is_zero() {
                        return Err(format!("Gamma({arg}) is not Gamma(1-eps)"));
                    }
                    let mut k = constant_key();
                    k.kernel.gamma = 1;
                    Ok(vec![(k, vec![])])
                }
                "log" => {
                    let arg = f.iter().next().ok_or("log without argument")?;
                    let mut ex: [Rational; 6] = Default::default();
                    log_of(arg, &Rational::one(), &mut ex)?;
                    // log(mu) -> ln(mu^2)/2 (structural), log(mt..) kinematic
                    let mut out = Vec::new();
                    let lmu = ex[LNMU2].clone();
                    if !lmu.is_zero() {
                        let mut k = constant_key();
                        k.log = 1;
                        out.push((k, vec![Atom::num(lmu)]));
                    }
                    let mut kin = Atom::num(0);
                    if !ex[LNMT2].is_zero() {
                        kin = kin + Atom::num(ex[LNMT2].clone()) * &cx.lnmt2;
                    }
                    if !ex[LNMB2].is_zero() {
                        kin = kin + Atom::num(ex[LNMB2].clone()) * &cx.lnmb2;
                    }
                    if !ex[LN2].is_zero() || !ex[LNPI].is_zero() {
                        return Err(format!("log({arg}) with a numeric argument"));
                    }
                    if !kin.is_zero() {
                        out.push((constant_key(), vec![kin]));
                    }
                    Ok(out)
                }
                other => Err(format!("unexpected function {other}")),
            }
        }
        AtomView::Pow(p) => {
            let (base, exp) = p.get_base_exp();
            let exp_structural = structural(exp);
            if exp_structural {
                // base^(a + b eps): kinematic/numeric base^a times a kernel
                let (a0, b) = linear_in_eps(exp, cx.eps)?;
                let mut k = constant_key();
                let base_name = match base {
                    AtomView::Var(v) => short(&v.get_symbol().get_name().to_string()).to_string(),
                    _ => String::new(),
                };
                if base_name == "𝑒" {
                    // e^(b eps): b must be a rational multiple of EulerGamma
                    let gamma = parse_atom("EulerGamma")?;
                    let c = (b.clone() / &gamma).expand();
                    let r = rational_of(c.as_view()).ok_or_else(|| format!("e^({exp}) is not exp(c gamma_E eps)"))?;
                    k.kernel.exponents[GAMMA_E] = r;
                    if !a0.is_zero() {
                        return Err("e^(a + b eps) with a != 0".into());
                    }
                    return Ok(vec![(k, vec![])]);
                }
                let r = rational_of(b.as_view()).ok_or_else(|| format!("eps coefficient {b} of an exponent is not rational"))?;
                log_of(base, &r, &mut k.kernel.exponents)?;
                let mut out = vec![(k, vec![])];
                if !a0.is_zero() {
                    let rest = base.to_owned().pow(&a0);
                    out = product(out, decompose(rest.as_view(), cx)?)?;
                }
                return Ok(out);
            }
            if let AtomView::Var(v) = base {
                let name = v.get_symbol().get_name().to_string();
                let n = short(&name);
                if n == "eps" || n == "𝜋" {
                    let k_int = rational_of(exp).ok_or("non-numeric power of eps or pi")?;
                    if !k_int.is_integer() {
                        return Err("fractional power of eps or pi".into());
                    }
                    let mut k = constant_key();
                    let kk = k_int.to_f64() as i64;
                    if n == "eps" {
                        k.eps = kk;
                    } else {
                        k.kernel.pi_power = kk;
                    }
                    return Ok(vec![(k, vec![])]);
                }
            }
            let n = rational_of(exp).ok_or_else(|| format!("power {exp} of a structural expression"))?;
            if !n.is_integer() || n.is_negative() {
                return Err(format!("power {n} of a structural expression {base}"));
            }
            let n = n.to_f64() as u32;
            let inner = decompose(base, cx)?;
            let mut acc = vec![(constant_key(), vec![])];
            for _ in 0..n {
                acc = product(acc, inner.clone())?;
            }
            Ok(acc)
        }
        AtomView::Mul(m) => {
            let mut kin: Vec<Atom> = Vec::new();
            let mut acc: Terms = vec![(constant_key(), vec![])];
            for x in m.iter() {
                if structural(x) {
                    acc = product(acc, decompose(x, cx)?)?;
                } else {
                    kin.push(kinematic(x, cx)?);
                }
            }
            if !kin.is_empty() {
                let mut factor = Atom::num(1);
                for k in kin {
                    factor = factor * k;
                }
                for (_, f) in acc.iter_mut() {
                    f.push(factor.clone());
                }
            }
            Ok(acc)
        }
        AtomView::Add(s) => {
            let mut out = Vec::new();
            for x in s.iter() {
                out.extend(decompose(x, cx)?);
            }
            Ok(out)
        }
        AtomView::Num(_) => unreachable!("numbers are not structural"),
    }
}

/// A kinematic subexpression, with logarithms of masses replaced by parameters.
fn kinematic(a: AtomView, cx: &Context) -> Result<Atom, String> {
    let mut failure = None;
    let out = a.replace_map(&mut |x: AtomView, _ctx: &symbolica::id::Context, out: &mut symbolica::utils::Settable<'_, Atom>| {
        if let AtomView::Fun(f) = x {
            let name = f.get_symbol().get_name().to_string();
            if short(&name) == "log" {
                let arg = f.iter().next().expect("argument");
                let mut ex: [Rational; 6] = Default::default();
                match log_of(arg, &Rational::one(), &mut ex) {
                    Ok(()) => {
                        if !ex[LN2].is_zero() || !ex[LNPI].is_zero() || !ex[LNMU2].is_zero() {
                            failure = Some(format!("unexpected logarithm {x}"));
                        }
                        **out = Atom::num(ex[LNMT2].clone()) * &cx.lnmt2 + Atom::num(ex[LNMB2].clone()) * &cx.lnmb2;
                    }
                    Err(e) => failure = Some(e),
                }
            } else {
                failure = Some(format!("unexpected function {name} in a coefficient"));
            }
        }
    });
    if let Some(e) = failure {
        return Err(e);
    }
    Ok(out.to_owned())
}

/// The decomposed form factor: key -> coefficient (sum of the term products).
type Decomposed = BTreeMap<Key, Vec<Atom>>;

fn decompose_file(path: &Path, cx: &Context, max_order: i64) -> Result<Decomposed, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let atom = parse_atom(&text)?;
    let terms = decompose(atom.as_view(), cx)?;
    let mut out: Decomposed = BTreeMap::new();
    let mut dropped = 0usize;
    for (key, factors) in terms {
        if key.order_marker {
            if key.eps <= max_order || key.master.is_some() {
                return Err(format!("{}: ORDER term at eps^{}", path.display(), key.eps));
            }
            dropped += 1;
            continue;
        }
        let mut c = Atom::num(1);
        for f in factors {
            c = c * f;
        }
        out.entry(key).or_default().push(c);
    }
    eprintln!("{}: {} keys ({} ORDER terms dropped)", path.display(), out.len(), dropped);
    Ok(out)
}

/// The radicand table of the export: `r<n>` -> radicand text.
fn radicands(dir: &Path) -> Result<Vec<(String, String)>, String> {
    let v: serde_json::Value = serde_json::from_str(
        &std::fs::read_to_string(dir.join("radicands.json")).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    Ok(v["radicands"]
        .as_array()
        .ok_or("radicands")?
        .iter()
        .map(|r| (r["symbol"].as_str().unwrap_or("").to_string(), r["radicand"].as_str().unwrap_or("").to_string()))
        .collect())
}

fn symbols_in(a: &Atom) -> Vec<String> {
    let mut out = std::collections::BTreeSet::new();
    a.visitor(&mut |x| {
        if let AtomView::Var(v) = x {
            out.insert(short(&v.get_symbol().get_name().to_string()).to_string());
        }
        true
    });
    out.into_iter().collect()
}

/// Numerical values of the parameters at a test point (GeV units), for checks.
fn test_values(params: &[String], roots: &HashMap<String, String>, swap_masses: bool) -> Result<Vec<Complex<f64>>, String> {
    let (s, t, pp4) = (713.0 * 713.0, -251_000.3, 15625.0);
    let u = pp4 - s - t;
    let (mut mt, mut mb) = (173.0546638107932, 4.2);
    if swap_masses {
        std::mem::swap(&mut mt, &mut mb);
    }
    let base = |name: &str| -> Option<f64> {
        Some(match name {
            "s" => s,
            "t" => t,
            "u" => u,
            "pp4" => pp4,
            "mt" => mt,
            "mb" => mb,
            "lnmt2" => (mt * mt).ln(),
            "lnmb2" => (mb * mb).ln(),
            _ => return None,
        })
    };
    params
        .iter()
        .map(|p| {
            if let Some(v) = base(p) {
                return Ok(Complex::new(v, 0.0));
            }
            let radicand = roots.get(p).ok_or_else(|| format!("unknown parameter {p}"))?;
            let atom = parse_atom(radicand)?;
            let mut map = HashMap::new();
            for name in ["s", "t", "u", "pp4", "mt", "mb"] {
                map.insert(parse_atom(name)?, base(name).unwrap());
            }
            let value: f64 = atom
                .evaluate(&map)
                .map_err(|e| format!("{radicand}: {e:?}"))?;
            Ok(if value >= 0.0 { Complex::new(value.sqrt(), 0.0) } else { Complex::new(0.0, (-value).sqrt()) })
        })
        .collect()
}

/// Precision of the identity checks between the amplitude files (bits).
pub const CHECK_BITS: u32 = 256;
/// Largest relative difference the identity checks accept (in exact arithmetic the
/// compared expressions are equal).
pub const CHECK_TOLERANCE: f64 = 1e-50;

/// The values of the parameters of the identity checks at a rational point, in MPFR at
/// [`CHECK_BITS`] (`swap_masses`: `mt` and `mb` exchanged); roots of the radicands are
/// principal roots of their values at that precision.
fn test_values_mp(params: &[String], roots: &HashMap<String, String>, swap_masses: bool) -> Result<Vec<Complex<Float>>, String> {
    let s = Rational::from(713 * 713);
    let t = Rational::new(-2_510_003, 10);
    let pp4 = Rational::from(15625);
    let u = &(&pp4 - &s) - &t;
    let (mut mt, mut mb) = (Rational::new(3461, 20), Rational::new(21, 5));
    if swap_masses {
        std::mem::swap(&mut mt, &mut mb);
    }
    let f = |x: &Rational| x.to_multi_prec_float(CHECK_BITS);
    let zero = f(&Rational::zero());
    let base_names = ["s", "t", "u", "pp4", "mt", "mb"];
    let base_values = [f(&s), f(&t), f(&u), f(&pp4), f(&mt), f(&mb)];
    let base = |name: &str| -> Option<Float> {
        if let Some(k) = base_names.iter().position(|n| *n == name) {
            return Some(base_values[k].clone());
        }
        match name {
            "lnmt2" => Some(f(&(&mt * &mt)).log()),
            "lnmb2" => Some(f(&(&mb * &mb)).log()),
            _ => None,
        }
    };
    let base_atoms: Vec<Atom> = base_names.iter().map(|n| parse_atom(n)).collect::<Result<_, _>>()?;
    let base_params: Vec<Complex<Float>> = base_values.iter().map(|v| Complex::new(v.clone(), zero.clone())).collect();
    params
        .iter()
        .map(|p| {
            if let Some(v) = base(p) {
                return Ok(Complex::new(v, zero.clone()));
            }
            let radicand = roots.get(p).ok_or_else(|| format!("unknown parameter {p}"))?;
            let value = evaluate_all_mp(&[parse_atom(radicand)?], &base_atoms, &base_params)?.remove(0).re;
            Ok(if value >= zero { Complex::new(value.sqrt(), zero.clone()) } else { Complex::new(zero.clone(), (-value).sqrt()) })
        })
        .collect()
}

fn evaluate_all_mp(coefficients: &[Atom], params: &[Atom], values: &[Complex<Float>]) -> Result<Vec<Complex<Float>>, String> {
    let evaluator = Atom::evaluator_multiple(coefficients, params)
        .horner_iterations(1)
        .build()
        .map_err(|e| format!("{e:?}"))?;
    let mut ev = evaluator.map_coeff_with_prec(
        &|c| Complex::new(c.re.to_multi_prec_float(CHECK_BITS), c.im.to_multi_prec_float(CHECK_BITS)),
        CHECK_BITS,
    );
    let zero = Rational::zero().to_multi_prec_float(CHECK_BITS);
    let mut out = vec![Complex::new(zero.clone(), zero); coefficients.len()];
    ev.evaluate(values, &mut out);
    Ok(out)
}

fn abs_mp(c: &Complex<Float>) -> f64 {
    c.re.to_f64().hypot(c.im.to_f64())
}

fn evaluate_all(coefficients: &[Atom], params: &[String], values: &[Complex<f64>]) -> Result<Vec<Complex<f64>>, String> {
    let param_atoms: Vec<Atom> = params.iter().map(|p| parse_atom(p)).collect::<Result<_, _>>()?;
    let evaluator = Atom::evaluator_multiple(coefficients, &param_atoms)
        .horner_iterations(1)
        .build()
        .map_err(|e| format!("{e:?}"))?;
    let mut ev = evaluator.map_coeff(&|c| Complex::new(c.re.to_f64(), c.im.to_f64()));
    let mut out = vec![Complex::new(0.0, 0.0); coefficients.len()];
    ev.evaluate(values, &mut out);
    Ok(out)
}

pub fn generate(dir: &Path, set: &str, loops: u8) -> Result<AmplitudeRecord, String> {
    let cx = Context {
        eps: match parse_atom("eps")?.as_view() {
            AtomView::Var(v) => v.get_symbol(),
            _ => unreachable!(),
        },
        lnmt2: parse_atom("lnmt2")?,
        lnmb2: parse_atom("lnmb2")?,
    };
    let max_order: i64 = if loops == 1 { 2 } else { 0 };
    let n_ff: u8 = if set == "gghg" { 4 } else { 2 };
    let radicand_table = radicands(dir)?;
    let root_map: HashMap<String, String> = radicand_table.iter().cloned().collect();

    let mut kernels: Vec<Kernel> = Vec::new();
    let mut coefficient_atoms: Vec<Atom> = Vec::new();
    let mut terms: Vec<AmplitudeTermRecord> = Vec::new();
    let mut checks: Vec<String> = Vec::new();

    for ff in 1..=n_ff {
        let top = decompose_file(&dir.join(format!("{set}-top/ff{loops}l_{ff}.sym")), &cx, max_order)?;
        let both = decompose_file(&dir.join(format!("{set}-topbottom/ff{loops}l_{ff}.sym")), &cx, max_order)?;
        let mut selected: Vec<(Key, Atom)> = Vec::new();
        let top_pieces: &[&str] = if loops == 1 { &["ytqcd"] } else { &["ytqcd", "ytmt"] };
        for (key, cs) in &top {
            let piece = key.piece.as_deref().ok_or("term without switch")?;
            if !top_pieces.contains(&piece) || key.yukawa.as_deref() != Some("yt") {
                return Err(format!("top file: unexpected piece {piece} / {:?}", key.yukawa));
            }
            selected.push((key.clone(), Atom::num(0) + cs.iter().fold(Atom::num(0), |a, b| a + b)));
        }
        if loops == 2 {
            for (key, cs) in &both {
                let piece = key.piece.as_deref().ok_or("term without switch")?;
                let expected = match piece {
                    "ytmb" => "yt",
                    "ybmt" => "yb",
                    _ => continue,
                };
                if key.yukawa.as_deref() != Some(expected) {
                    return Err(format!("piece {piece} with Yukawa {:?}", key.yukawa));
                }
                selected.push((key.clone(), cs.iter().fold(Atom::num(0), |a, b| a + b)));
            }
        }
        // ---- numerical checks against the top-bottom file
        let sum = |d: &Decomposed, k: &Key| d.get(k).map(|cs| cs.iter().fold(Atom::num(0), |a, b| a + b));
        let mut compare: Vec<(String, Atom, Atom, bool)> = Vec::new();
        for (key, cs) in &top {
            let c_top = cs.iter().fold(Atom::num(0), |a, b| a + b);
            // same top piece in the top-bottom file
            let c_both = sum(&both, key).unwrap_or_else(|| Atom::num(0));
            compare.push((format!("{key:?} top-vs-topbottom"), c_top.clone(), c_both, false));
            // bottom piece: mt -> mb, MS(.,top) -> MS(.,bottom), yt -> yb
            let mut kb = key.clone();
            kb.piece = kb.piece.map(|p| p.replace("yt", "yb").replace("ybmt", "ybmb"));
            kb.yukawa = Some("yb".into());
            if let Some((label, order)) = &kb.master {
                kb.master = Some((label.replace(",top,", ",bottom,"), *order));
            }
            let mut ex = kb.kernel.exponents.clone();
            ex.swap(LNMT2, LNMB2);
            kb.kernel.exponents = ex;
            let c_bottom = sum(&both, &kb).unwrap_or_else(|| Atom::num(0));
            compare.push((format!("{key:?} bottom"), c_top, c_bottom, true));
        }
        // keys of the top-bottom file not covered
        for (key, _) in &both {
            let piece = key.piece.as_deref().unwrap_or("");
            if matches!(piece, "ytmb" | "ybmt") {
                continue;
            }
            let mut kt = key.clone();
            if piece.starts_with("yb") {
                kt.piece = kt.piece.map(|p| p.replace("ybmb", "ytmt").replace("yb", "yt"));
                kt.yukawa = Some("yt".into());
                if let Some((label, order)) = &kt.master {
                    kt.master = Some((label.replace(",bottom,", ",top,"), *order));
                }
                let mut ex = kt.kernel.exponents.clone();
                ex.swap(LNMT2, LNMB2);
                kt.kernel.exponents = ex;
            }
            if !top.contains_key(&kt) {
                checks.push(format!("ff{ff}: top-bottom key without top counterpart: {key:?}"));
            }
        }
        // evaluate the comparisons numerically
        let mut atoms: Vec<Atom> = Vec::new();
        let mut params_set = std::collections::BTreeSet::new();
        for (_, a, b, _) in &compare {
            for x in [a, b] {
                for s in symbols_in(x) {
                    params_set.insert(s);
                }
            }
        }
        let params: Vec<String> = params_set.into_iter().filter(|s| s != "𝑖").collect();
        let mut swapped_atoms: Vec<Atom> = Vec::new();
        for (_, a, b, bottom) in &compare {
            atoms.push(a.clone());
            swapped_atoms.push(if *bottom { a.clone() } else { Atom::num(0) });
            atoms.push(b.clone());
        }
        // in MPFR at a rational point (CHECK_BITS)
        let param_atoms: Vec<Atom> = params.iter().map(|p| parse_atom(p)).collect::<Result<_, _>>()?;
        let plain = test_values_mp(&params, &root_map, false)?;
        let values = evaluate_all_mp(&atoms, &param_atoms, &plain)?;
        // top coefficients with mt -> mb: evaluate the top expressions with swapped masses
        let swapped = test_values_mp(&params, &swapped_root_map(&root_map), true)?;
        let values_swapped = evaluate_all_mp(&swapped_atoms, &param_atoms, &swapped)?;
        let mut worst_top = 0.0f64;
        let mut worst_bottom = 0.0f64;
        for (k, (name, _, _, bottom)) in compare.iter().enumerate() {
            let reference = &values[2 * k + 1];
            let ours = if *bottom { &values_swapped[k] } else { &values[2 * k] };
            let scale = abs_mp(reference).max(abs_mp(ours));
            if scale == 0.0 {
                continue;
            }
            let rel = abs_mp(&(ours.clone() - reference.clone())) / scale;
            if *bottom {
                worst_bottom = worst_bottom.max(rel);
            } else {
                worst_top = worst_top.max(rel);
            }
            if !(rel <= CHECK_TOLERANCE) {
                checks.push(format!("ff{ff}: {name}: relative difference {rel:.3e}"));
            }
        }
        eprintln!(
            "ff{ff}: top vs top-bottom worst {worst_top:.2e}; bottom = top(mt->mb) worst {worst_bottom:.2e} ({CHECK_BITS}-bit MPFR, rational point)"
        );

        for (key, coefficient) in selected {
            let kernel = match kernels.iter().position(|k| *k == key.kernel) {
                Some(i) => i,
                None => {
                    kernels.push(key.kernel.clone());
                    kernels.len() - 1
                }
            };
            let (master, order) = key.master.clone().unwrap_or_default();
            coefficient_atoms.push(coefficient);
            terms.push(AmplitudeTermRecord {
                ff,
                piece: if loops == 1 { "top".into() } else { key.piece.clone().unwrap() },
                kernel,
                eps_power: key.eps as i32,
                log_power: key.log,
                nq: key.nq,
                kmos: key.kmos,
                kyos: key.kyos,
                master,
                order,
                coefficient: coefficient_atoms.len() - 1,
            });
        }
    }
    if !checks.is_empty() {
        for c in &checks {
            eprintln!("CHECK: {c}");
        }
        return Err(format!("{} consistency checks failed", checks.len()));
    }
    let mut used = std::collections::BTreeSet::new();
    for a in &coefficient_atoms {
        for s in symbols_in(a) {
            used.insert(s);
        }
    }
    let base = ["s", "t", "u", "pp4", "mt", "mb", "lnmt2", "lnmb2"];
    let mut parameters: Vec<String> = base.iter().map(|s| s.to_string()).collect();
    let mut roots = Vec::new();
    for (name, radicand) in &radicand_table {
        if used.contains(name) {
            parameters.push(name.clone());
            roots.push((name.clone(), radicand.clone()));
        }
    }
    for s in &used {
        if s != "𝑖" && !parameters.contains(s) {
            return Err(format!("coefficient symbol {s} is not a parameter"));
        }
    }
    Ok(AmplitudeRecord {
        schema: AMPLITUDE_SCHEMA.into(),
        provenance: format!(
            "Generated by pp_hj_qcd_data from the final amplitude files {set}-top.mx and {set}-topbottom.mx of the \
             linlo_pp_hj plugin (plain-text export, Symbolica syntax)."
        ),
        set: set.into(),
        loops,
        form_factors: n_ff,
        parameters,
        roots,
        kernels: kernels
            .iter()
            .map(|k| KernelRecord {
                pi_power: k.pi_power as i32,
                exponents: std::array::from_fn(|i| k.exponents[i].to_string()),
                gamma: k.gamma,
            })
            .collect(),
        coefficients: coefficient_atoms.iter().map(|a| crate::masters::plain(a)).collect(),
        terms,
    })
}

/// The radicand table with `mt` and `mb` exchanged (to evaluate top expressions at the
/// bottom mass by swapping the mass values).
fn swapped_root_map(m: &HashMap<String, String>) -> HashMap<String, String> {
    m.clone()
}

fn abs(c: Complex<f64>) -> f64 {
    c.re.hypot(c.im)
}

/// Compare `qqhg3` with `qqhg2` with the two form factors exchanged, key by key (top-only
/// files): returns the keys that differ (numerically, at a test point).
pub fn check_qqhg3(dir: &Path, loops: u8) -> Result<Vec<String>, String> {
    let cx = Context {
        eps: match parse_atom("eps")?.as_view() {
            AtomView::Var(v) => v.get_symbol(),
            _ => unreachable!(),
        },
        lnmt2: parse_atom("lnmt2")?,
        lnmb2: parse_atom("lnmb2")?,
    };
    let max_order: i64 = if loops == 1 { 2 } else { 0 };
    let root_map: HashMap<String, String> = radicands(dir)?.into_iter().collect();
    let mut report = Vec::new();
    for (ff3, ff2) in [(1u8, 2u8), (2, 1)] {
        let a = decompose_file(&dir.join(format!("qqhg3-top/ff{loops}l_{ff3}.sym")), &cx, max_order)?;
        let b = decompose_file(&dir.join(format!("qqhg2-top/ff{loops}l_{ff2}.sym")), &cx, max_order)?;
        let mut keys: Vec<&Key> = a.keys().chain(b.keys()).collect();
        keys.sort();
        keys.dedup();
        let sum = |d: &Decomposed, k: &Key| d.get(k).map_or(Atom::num(0), |cs| cs.iter().fold(Atom::num(0), |x, y| x + y));
        let atoms: Vec<Atom> = keys.iter().map(|k| sum(&a, k) - sum(&b, k)).collect();
        let scale_atoms: Vec<Atom> = keys.iter().map(|k| sum(&b, k)).collect();
        let mut params = std::collections::BTreeSet::new();
        for x in atoms.iter().chain(&scale_atoms) {
            params.extend(symbols_in(x));
        }
        let params: Vec<String> = params.into_iter().filter(|s| s != "𝑖").collect();
        let values = test_values(&params, &root_map, false)?;
        let diffs = evaluate_all(&atoms, &params, &values)?;
        let scales = evaluate_all(&scale_atoms, &params, &values)?;
        for ((k, d), s) in keys.iter().zip(&diffs).zip(&scales) {
            let rel = abs(*d) / abs(*s).max(1e-300);
            if rel > 1e-8 {
                report.push(format!("qqhg3 FF{ff3} vs qqhg2 FF{ff2}: {:?} {:?} eps^{}: relative difference {rel:.3e}", k.piece, k.master, k.eps));
            }
        }
    }
    Ok(report)
}

fn nodes(a: &Atom) -> usize {
    let mut n = 0usize;
    a.visitor(&mut |_| {
        n += 1;
        true
    });
    n
}

/// Experiment: node counts of a sample of coefficients before and after `together` and
/// `cancel` (top-only file, first form factor).
pub fn simplify_sample(dir: &Path, set: &str, loops: u8, count: usize) -> Result<(), String> {
    let cx = Context {
        eps: match parse_atom("eps")?.as_view() {
            AtomView::Var(v) => v.get_symbol(),
            _ => unreachable!(),
        },
        lnmt2: parse_atom("lnmt2")?,
        lnmb2: parse_atom("lnmb2")?,
    };
    let max_order: i64 = if loops == 1 { 2 } else { 0 };
    let d = decompose_file(&dir.join(format!("{set}-top/ff{loops}l_1.sym")), &cx, max_order)?;
    let mut total = [0usize; 3];
    let watch = std::time::Instant::now();
    let mut all: Vec<Atom> = d.values().map(|cs| cs.iter().fold(Atom::num(0), |a, b| a + b)).collect();
    all.sort_by_key(|a| std::cmp::Reverse(nodes(a)));
    eprintln!("{} coefficients, {} nodes in all", all.len(), all.iter().map(nodes).sum::<usize>());
    for (k, c) in all.into_iter().take(count).enumerate() {
        let t = c.together();
        let n = [nodes(&c), nodes(&t), 0];
        total[0] += n[0];
        total[1] += n[1];
        if k < 5 {
            eprintln!("coefficient {k}: {} nodes, together {}", n[0], n[1]);
        }
    }
    eprintln!(
        "{count} coefficients: {} nodes as given, {} after together ({:.1} s)",
        total[0],
        total[1],
        watch.elapsed().as_secs_f64()
    );
    Ok(())
}
