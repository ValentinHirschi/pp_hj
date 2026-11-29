//! Evaluator #1 data: from the old code's DiffExp basis vectors to the `MS` values of the
//! amplitudes (`1LoopProcessing.m`, `2LoopProcessing.m`, `ExactMode.wls`).
//!
//! * **Phases.** DiffExp returns the masters with `+i0` on every square root; the basis
//!   definitions use roots such as `Sqrt[-s]` of the opposite prescription. The old code
//!   multiplies by `ratio = m / (m /. RootFlips)` evaluated at the point with principal
//!   roots, where `RootFlips` rewrites every half-integer power `a^b` as
//!   `a^(b - 1/2) (Sqrt[Expand[a]] /. flips)`. Each half-integer power of a master thus
//!   contributes `Sqrt[a] / F(a)`, with `F(a)` the flipped root (`Sqrt[a]` when no flip
//!   matches). With principal roots `Sqrt[x] = |x|^(1/2) i^n(x)` (`n(x) = 1` for `x < 0`),
//!   that ratio is `i^(constant + sum_j e_j n(R_j))` for the radicands `R_j` of `a` and
//!   `F(a)`; it is stored in this form and evaluated exactly at run time.
//!   One loop: the ratio of each of the 54 final integrals multiplies its value
//!   (`OLRootsRestore`); two loops: the ratio of each of the 447 basis elements multiplies
//!   its DiffExp vector (`RootsRestore`).
//! * **Rule maps.** One loop: `1LRules.m` (relabelling). Two loops: `AToAf.m` then
//!   `HjalteRulesProcessed.m`, whose coefficients are algebraic in principal roots and
//!   rational in `eps`; they are expanded to `eps^5` here.

use std::collections::{BTreeMap, HashMap};
use std::path::Path;

use pp_hj::qcd_amplitude::data::*;
use pp_hj::qcd_amplitude::labels::{Family, Perm};
use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::domains::integer::Z;
use symbolica::domains::rational::{Q, Rational};
use symbolica::parser::ParseSettings;
use symbolica::poly::PolyVariable;

use crate::mma::{self, Expr};

pub const NAMESPACE: &str = "qcdgen";

/// Exact test points `(s, t, pp4)` for comparing rational functions by value.
fn test_points() -> Vec<[Rational; 5]> {
    vec![
        [Rational::new(7, 3), Rational::new(-5, 11), Rational::new(13, 17), Rational::new(2, 7), Rational::new(31, 3)],
        [Rational::new(-19, 7), Rational::new(23, 5), Rational::new(3, 29), Rational::new(5, 13), Rational::new(17, 2)],
        [Rational::new(101, 13), Rational::new(-37, 3), Rational::new(59, 41), Rational::new(1, 19), Rational::new(43, 7)],
    ]
}

fn parse_int(d: &str) -> Rational {
    pp_hj::cache::parse_rational(d).expect("integer")
}

/// Exact value of a root-free rational expression.
pub fn eval(e: &Expr, env: &[Rational]) -> Result<Rational, String> {
    Ok(match e {
        Expr::Int(d) => parse_int(d),
        Expr::Sym(s) => match s.as_str() {
            "s" => env[0].clone(),
            "t" => env[1].clone(),
            "pp4" => env[2].clone(),
            "u" => &(&env[2] - &env[0]) - &env[1],
            "mmb" if env.len() > 3 => env[3].clone(),
            "mmt" if env.len() > 4 => env[4].clone(),
            "mt" | "m" | "mm" => Rational::one(),
            other => return Err(format!("symbol {other} in a radicand")),
        },
        Expr::Add(v) => {
            let mut acc = Rational::zero();
            for x in v {
                acc = &acc + &eval(x, env)?;
            }
            acc
        }
        Expr::Mul(v) => {
            let mut acc = Rational::one();
            for x in v {
                acc = &acc * &eval(x, env)?;
            }
            acc
        }
        Expr::Div(a, b) => {
            let d = eval(b, env)?;
            if d.is_zero() {
                return Err("division by zero at a test point".into());
            }
            &eval(a, env)? / &d
        }
        Expr::Neg(a) => -eval(a, env)?,
        Expr::Pow(a, b) => {
            let k = rational_exponent(b).ok_or("non-numeric exponent")?;
            if !k.is_integer() {
                return Err("half-integer power in a radicand".into());
            }
            let k = k.to_f64() as i64;
            let x = eval(a, env)?;
            if k >= 0 { x.pow(k as u64) } else { x.inv().pow((-k) as u64) }
        }
        other => return Err(format!("unsupported in a radicand: {other:?}")),
    })
}

/// The value of a numeric exponent (`2`, `-1`, `1/2`, `-3/2`).
fn rational_exponent(e: &Expr) -> Option<Rational> {
    match e {
        Expr::Int(d) => Some(parse_int(d)),
        Expr::Neg(a) => rational_exponent(a).map(|x| -x),
        Expr::Div(a, b) => Some(&rational_exponent(a)? / &rational_exponent(b)?),
        _ => None,
    }
}

fn fingerprint(e: &Expr) -> Result<String, String> {
    let mut key = String::new();
    for p in test_points() {
        key.push_str(&eval(e, &p)?.to_string());
        key.push(';');
    }
    Ok(key)
}

/// Apply a permutation of `(s, t)` to an expression (simultaneously).
pub fn permute(e: &Expr, perm: Perm) -> Expr {
    use pp_hj::qcd_amplitude::labels::Invariant;
    let image = |x: Invariant| match x {
        Invariant::S => Expr::Sym("s".into()),
        Invariant::T => Expr::Sym("t".into()),
        Invariant::U => Expr::Add(vec![
            Expr::Sym("pp4".into()),
            Expr::Neg(Box::new(Expr::Sym("s".into()))),
            Expr::Neg(Box::new(Expr::Sym("t".into()))),
        ]),
    };
    let (is, it) = perm.images();
    fn go(e: &Expr, s: &Expr, t: &Expr) -> Expr {
        match e {
            Expr::Sym(x) if x == "s" => s.clone(),
            Expr::Sym(x) if x == "t" => t.clone(),
            Expr::Add(v) => Expr::Add(v.iter().map(|x| go(x, s, t)).collect()),
            Expr::Mul(v) => Expr::Mul(v.iter().map(|x| go(x, s, t)).collect()),
            Expr::List(v) => Expr::List(v.iter().map(|x| go(x, s, t)).collect()),
            Expr::Div(a, b) => Expr::Div(Box::new(go(a, s, t)), Box::new(go(b, s, t))),
            Expr::Pow(a, b) => Expr::Pow(Box::new(go(a, s, t)), Box::new(go(b, s, t))),
            Expr::Neg(a) => Expr::Neg(Box::new(go(a, s, t))),
            Expr::Call(h, v) => Expr::Call(h.clone(), v.iter().map(|x| go(x, s, t)).collect()),
            other => other.clone(),
        }
    }
    go(e, &image(is), &image(it))
}

fn contains_root(e: &Expr) -> bool {
    match e {
        Expr::Call(_, v) => e.head() == Some("Sqrt") || v.iter().any(contains_root),
        Expr::Add(v) | Expr::Mul(v) | Expr::List(v) => v.iter().any(contains_root),
        Expr::Div(a, b) => contains_root(a) || contains_root(b),
        Expr::Pow(a, b) => {
            contains_root(a)
                || contains_root(b)
                || rational_exponent(b).is_some_and(|k| !k.is_integer())
        }
        Expr::Neg(a) => contains_root(a),
        _ => false,
    }
}

/// The half-integer power factors of a product-like expression: fingerprint ->
/// (radicand, net exponent in halves).
type RootFactors = BTreeMap<String, (Expr, i64)>;

fn root_factors(e: &Expr) -> Result<RootFactors, String> {
    let merge = |acc: &mut RootFactors, other: RootFactors, sign: i64| {
        for (k, (x, n)) in other {
            acc.entry(k).or_insert((x, 0)).1 += sign * n;
        }
    };
    let odd = |f: RootFactors| -> RootFactors { f.into_iter().filter(|(_, (_, n))| n % 2 != 0).collect() };
    Ok(match e {
        Expr::Int(_) | Expr::Sym(_) | Expr::Str(_) => RootFactors::new(),
        Expr::Call(_, args) => {
            if e.head() == Some("Sqrt") {
                if contains_root(&args[0]) {
                    return Err("nested root".into());
                }
                let mut f = RootFactors::new();
                f.insert(fingerprint(&args[0])?, (args[0].clone(), 1));
                f
            } else {
                if args.iter().any(contains_root) {
                    return Err(format!("root inside a function argument: {e:?}"));
                }
                RootFactors::new()
            }
        }
        Expr::Neg(a) => root_factors(a)?,
        Expr::Mul(v) => {
            let mut acc = RootFactors::new();
            for x in v {
                merge(&mut acc, root_factors(x)?, 1);
            }
            acc
        }
        Expr::Div(a, b) => {
            let mut acc = root_factors(a)?;
            merge(&mut acc, root_factors(b)?, -1);
            acc
        }
        Expr::Pow(a, b) => {
            let k = rational_exponent(b).ok_or_else(|| format!("symbolic exponent in {e:?}"))?;
            if k.is_integer() {
                let k = k.to_f64() as i64;
                root_factors(a)?.into_iter().map(|(key, (x, n))| (key, (x, n * k))).collect()
            } else {
                let twice = &k * &Rational::from(2);
                if !twice.is_integer() {
                    return Err("power that is not a half-integer".into());
                }
                if contains_root(a) {
                    return Err("nested root".into());
                }
                let mut f = RootFactors::new();
                f.insert(fingerprint(a)?, (a.as_ref().clone(), twice.to_f64() as i64));
                f
            }
        }
        Expr::Add(v) => {
            let mut first: Option<RootFactors> = None;
            for x in v {
                let f = odd(root_factors(x)?);
                match &first {
                    None => first = Some(f),
                    Some(g) => {
                        let same = g.len() == f.len()
                            && g.iter().zip(&f).all(|((ka, (_, na)), (kb, (_, nb)))| {
                                ka == kb && (na - nb) % 2 == 0
                            });
                        if !same {
                            return Err(format!(
                                "terms of a sum with different root factors: {:?} / {:?}",
                                g.keys().collect::<Vec<_>>(),
                                f.keys().collect::<Vec<_>>()
                            ));
                        }
                    }
                }
            }
            first.unwrap_or_default()
        }
        other => return Err(format!("unsupported construct {other:?}")),
    })
}

/// A flip rule `Sqrt[X] -> Y` of `RootFlips.m`, as the phase `Sqrt[X] / Y`.
struct Flip {
    /// Power of `i` of `1/c` (`Y = c * prod_j Sqrt[R_j]^e_j * prod_k W_k^w_k`).
    constant: i64,
    /// `(radicand, exponent)`: `Sqrt[R]^e` factors of `Y` and the rational `W^w` factors
    /// (stored as `(W, 2 w)` since `sign(W) = i^(2 n(W))`).
    factors: Vec<(Expr, i64)>,
}

/// Decompose `Y` into its constant power of `i`, root factors and rational factors.
fn decompose(y: &Expr, i_power: &mut i64, factors: &mut Vec<(Expr, i64)>, sign: i64) -> Result<(), String> {
    match y {
        Expr::Neg(a) => {
            *i_power += 2 * sign;
            decompose(a, i_power, factors, sign)
        }
        Expr::Sym(x) if x == "I" => {
            *i_power += sign;
            Ok(())
        }
        Expr::Int(_) => Ok(()),
        Expr::Mul(v) => {
            for x in v {
                decompose(x, i_power, factors, sign)?;
            }
            Ok(())
        }
        Expr::Div(a, b) => {
            decompose(a, i_power, factors, sign)?;
            decompose(b, i_power, factors, -sign)
        }
        Expr::Call(_, args) if y.head() == Some("Sqrt") => {
            factors.push((args[0].clone(), sign));
            Ok(())
        }
        Expr::Pow(a, b) => {
            let k = rational_exponent(b).ok_or("symbolic exponent")?;
            let twice = &k * &Rational::from(2);
            if !k.is_integer() {
                factors.push((a.as_ref().clone(), sign * twice.to_f64() as i64));
                Ok(())
            } else if contains_root(a) {
                Err("power of a root expression".into())
            } else {
                factors.push((a.as_ref().clone(), sign * 2 * (k.to_f64() as i64)));
                Ok(())
            }
        }
        other => {
            if contains_root(other) {
                return Err(format!("unexpected root structure {other:?}"));
            }
            factors.push((other.clone(), 2 * sign));
            Ok(())
        }
    }
}

fn load_flips(path: &Path) -> Result<HashMap<String, Flip>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    let e = mma::parse(&text)?;
    // RuleDelayed[Condition[a^b, ...], a^(b-1/2) * (Sqrt[...] /. {rules})]
    let Expr::RuleDelayed(_, rhs) = e else { return Err("RootFlips: not a delayed rule".into()) };
    let mut list = None;
    fn find_list(e: &Expr, out: &mut Option<Vec<Expr>>) {
        match e {
            Expr::ReplaceAll(_, r) => {
                if let Expr::List(v) = r.as_ref() {
                    *out = Some(v.clone());
                }
            }
            Expr::Mul(v) | Expr::Add(v) => v.iter().for_each(|x| find_list(x, out)),
            _ => {}
        }
    }
    find_list(&rhs, &mut list);
    let list = list.ok_or("RootFlips: no rule list")?;
    let mut flips = HashMap::new();
    for rule in list {
        let Expr::Rule(lhs, rhs) = rule else { return Err("RootFlips: not a rule".into()) };
        if lhs.head() != Some("Sqrt") {
            return Err("RootFlips: left side is not Sqrt".into());
        }
        let x = lhs.args()[0].clone();
        let mut i_power = 0;
        let mut factors = Vec::new();
        decompose(&rhs, &mut i_power, &mut factors, 1)?;
        // Check |Y|^2 = |X| and Y^2 = X: (i^p)^2 prod R^e prod W^(2w) = X.
        for p in test_points() {
            let mut y2 = if i_power.rem_euclid(2) == 0 { Rational::one() } else { -Rational::one() };
            if i_power.rem_euclid(4) == 2 {
                // (-1)^2 = 1: i^2 squared is 1
            }
            for (r, e) in &factors {
                let v = eval(r, &p)?;
                y2 = if *e >= 0 { &y2 * &v.pow(*e as u64) } else { &y2 * &v.inv().pow((-*e) as u64) };
            }
            let xv = eval(&x, &p)?;
            if y2 != xv {
                return Err(format!("RootFlips rule is not a square root of its argument: {x:?}"));
            }
        }
        let key = fingerprint(&x)?;
        // Mathematica uses the first matching rule of the list.
        if flips.contains_key(&key) {
            eprintln!("RootFlips: duplicate rule for {x:?} (the first one applies)");
            continue;
        }
        flips.insert(key, Flip { constant: -i_power, factors });
    }
    Ok(flips)
}

/// Registry of the rational functions whose signs enter the phases, and of the roots
/// used by the rule coefficients.
#[derive(Default)]
pub struct Registry {
    by_key: HashMap<String, usize>,
    pub functions: Vec<Expr>,
}

impl Registry {
    pub fn id(&mut self, e: &Expr) -> Result<usize, String> {
        let key = fingerprint(e)?;
        if let Some(&id) = self.by_key.get(&key) {
            return Ok(id);
        }
        self.functions.push(e.clone());
        self.by_key.insert(key, self.functions.len() - 1);
        Ok(self.functions.len() - 1)
    }
}

/// The phase `m / (m /. RootFlips)` of a (permuted) master definition.
fn phase_of(master: &Expr, flips: &HashMap<String, Flip>, signs: &mut Registry) -> Result<PhaseRecord, String> {
    let factors = root_factors(master)?;
    let mut constant = 0i64;
    let mut terms: BTreeMap<usize, i64> = BTreeMap::new();
    for (key, (radicand, halves)) in factors {
        if halves % 2 == 0 {
            continue;
        }
        if let Some(flip) = flips.get(&key) {
            constant += flip.constant;
            *terms.entry(signs.id(&radicand)?).or_default() += 1;
            for (r, e) in &flip.factors {
                *terms.entry(signs.id(r)?).or_default() -= e;
            }
        }
    }
    Ok(PhaseRecord {
        constant: constant.rem_euclid(4) as u8,
        factors: terms
            .into_iter()
            .filter(|(_, e)| e.rem_euclid(4) != 0)
            .map(|(k, e)| (k, e.rem_euclid(4) as i32))
            .collect(),
    })
}

/// A `SWAPMAS[fam, index, perm]` label (`perm` as a number or as a pair).
fn swapmas(e: &Expr) -> Option<(String, u16, Perm)> {
    if e.head() != Some("SWAPMAS") {
        return None;
    }
    let a = e.args();
    let Expr::Str(fam) = &a[0] else { return None };
    let Expr::Int(index) = &a[1] else { return None };
    let perm = match &a[2] {
        Expr::Int(n) => Perm::from_number(n.parse().ok()?).ok()?,
        Expr::List(v) => {
            let name = |x: &Expr| match x {
                Expr::Sym(s) => Some(s.clone()),
                _ => None,
            };
            Perm::parse(&format!("{}{}", name(&v[0])?, name(&v[1])?)).ok()?
        }
        _ => return None,
    };
    Some((fam.clone(), index.parse().ok()?, perm))
}

fn read_list(path: &Path) -> Result<Vec<Expr>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    match mma::parse(&text)? {
        Expr::List(v) => Ok(v),
        _ => Err(format!("{}: not a list", path.display())),
    }
}

fn read_rules(path: &Path) -> Result<Vec<((String, u16, Perm), Expr)>, String> {
    read_list(path)?
        .into_iter()
        .map(|r| match r {
            Expr::Rule(l, rhs) => Ok((swapmas(&l).ok_or("rule with a non-SWAPMAS left side")?, *rhs)),
            _ => Err("not a rule".into()),
        })
        .collect()
}

/// `e` as a linear combination of `SWAPMAS` labels.
fn linear_terms(e: &Expr) -> Result<Vec<(Expr, (String, u16, Perm))>, String> {
    if let Some(label) = swapmas(e) {
        return Ok(vec![(Expr::Int("1".into()), label)]);
    }
    fn has_swapmas(e: &Expr) -> bool {
        match e {
            Expr::Call(_, v) => e.head() == Some("SWAPMAS") || v.iter().any(has_swapmas),
            Expr::Add(v) | Expr::Mul(v) | Expr::List(v) => v.iter().any(has_swapmas),
            Expr::Div(a, b) | Expr::Pow(a, b) => has_swapmas(a) || has_swapmas(b),
            Expr::Neg(a) => has_swapmas(a),
            _ => false,
        }
    }
    Ok(match e {
        Expr::Add(v) => {
            let mut out = Vec::new();
            for x in v {
                out.extend(linear_terms(x)?);
            }
            out
        }
        Expr::Neg(a) => linear_terms(a)?
            .into_iter()
            .map(|(c, l)| (Expr::Neg(Box::new(c)), l))
            .collect(),
        Expr::Mul(v) => {
            let (lin, rest): (Vec<&Expr>, Vec<&Expr>) = v.iter().partition(|x| has_swapmas(x));
            if lin.len() != 1 {
                return Err("non-linear product of masters".into());
            }
            linear_terms(lin[0])?
                .into_iter()
                .map(|(c, l)| {
                    let mut f: Vec<Expr> = rest.iter().map(|x| (*x).clone()).collect();
                    f.push(c);
                    (Expr::Mul(f), l)
                })
                .collect()
        }
        Expr::Div(a, b) => {
            if has_swapmas(b) {
                return Err("master in a denominator".into());
            }
            linear_terms(a)?
                .into_iter()
                .map(|(c, l)| (Expr::Div(Box::new(c), b.clone()), l))
                .collect()
        }
        other => return Err(format!("not linear in the masters: {other:?}")),
    })
}

/// Replace every `SWAPMAS` node by its rule (once, as `ReplaceAll`).
fn replace_swapmas(e: &Expr, rules: &HashMap<(String, u16, Perm), Expr>) -> Expr {
    if let Some(label) = swapmas(e) {
        return rules.get(&label).cloned().unwrap_or_else(|| e.clone());
    }
    match e {
        Expr::Add(v) => Expr::Add(v.iter().map(|x| replace_swapmas(x, rules)).collect()),
        Expr::Mul(v) => Expr::Mul(v.iter().map(|x| replace_swapmas(x, rules)).collect()),
        Expr::Div(a, b) => Expr::Div(Box::new(replace_swapmas(a, rules)), Box::new(replace_swapmas(b, rules))),
        Expr::Neg(a) => Expr::Neg(Box::new(replace_swapmas(a, rules))),
        Expr::Pow(a, b) => Expr::Pow(Box::new(replace_swapmas(a, rules)), b.clone()),
        other => other.clone(),
    }
}

pub fn parse_atom(text: &str) -> Result<Atom, String> {
    Atom::parse(text, NAMESPACE.to_owned(), ParseSettings::symbolica()).map_err(|e| format!("{e}: {}", &text[..text.len().min(200)]))
}

fn polynomial_record(p: &symbolica::poly::polynomial::MultivariatePolynomial<symbolica::domains::integer::IntegerRing, u16>, vars: &[symbolica::atom::Symbol]) -> Result<PolynomialRecord, String> {
    let slots: Vec<usize> = p
        .get_vars_ref()
        .iter()
        .map(|v| match v {
            PolyVariable::Symbol(s) => vars.iter().position(|x| x == s).ok_or("unknown variable".to_string()),
            _ => Err("non-symbol variable".to_string()),
        })
        .collect::<Result<_, _>>()?;
    let mut out = Vec::new();
    for m in p.into_iter() {
        let mut e = [0u32; 3];
        for (slot, &x) in slots.iter().zip(m.exponents) {
            e[*slot] += u32::from(x);
        }
        out.push((m.coefficient.to_string(), e[0], e[1], e[2]));
    }
    Ok(PolynomialRecord(out))
}

fn symbol(name: &str) -> symbolica::atom::Symbol {
    match parse_atom(name).expect("symbol").as_view() {
        AtomView::Var(v) => v.get_symbol(),
        _ => panic!("not a symbol"),
    }
}

/// A rational function record of a root-free expression in `s, t, pp4`.
pub fn rational_function(e: &Expr) -> Result<RationalFunctionRecord, String> {
    let text = e.to_symbolica(&|_| None, &|s| s.to_string())?;
    let atom = parse_atom(&text)?;
    let vars = [symbol("s"), symbol("t"), symbol("pp4")];
    let var_map = std::sync::Arc::new(vars.iter().map(|s| PolyVariable::Symbol(*s)).collect::<Vec<_>>());
    let rp: symbolica::domains::rational_polynomial::RationalPolynomial<symbolica::domains::integer::IntegerRing, u16> =
        atom.to_rational_polynomial(&Q, &Z, Some(var_map));
    let canonical = plain(&atom.together());
    let record = RationalFunctionRecord {
        text: canonical,
        numerator: polynomial_record(&rp.numerator, &vars)?,
        denominator: polynomial_record(&rp.denominator, &vars)?,
    };
    // Check against the exact evaluator.
    let f = pp_hj::qcd_amplitude::data::RationalFunction::from_record(&record).map_err(|e| e.to_string())?;
    for p in test_points() {
        let p3 = [p[0].clone(), p[1].clone(), p[2].clone()];
        if f.evaluate(&p3).map_err(|e| e.to_string())? != eval(e, &p)? {
            return Err(format!("rational function conversion mismatch for {text}"));
        }
    }
    Ok(record)
}

/// The He factorisation table (DATA workstream, verified on 2,592 MS series with the old
/// processing code): `He_k = sign * O(first mass)_i * O(second mass)_j`.
pub const HE_FACTORS: [(u16, i8, u16, u16); 12] = [
    (1, 1, 1, 1),
    (2, -1, 2, 1),
    (3, 1, 6, 1),
    (4, -1, 1, 2),
    (5, 1, 2, 2),
    (6, -1, 6, 2),
    (7, -1, 1, 4),
    (8, 1, 2, 4),
    (9, -1, 6, 4),
    (10, 1, 1, 8),
    (11, -1, 2, 8),
    (12, 1, 6, 8),
];

pub fn generate(dependencies: &Path) -> Result<MastersRecord, String> {
    let bases = dependencies.join("Bases");
    let flips = load_flips(&dependencies.join("RootFlips.m"))?;
    eprintln!("RootFlips: {} rules", flips.len());
    let mut signs = Registry::default();

    // ---- one loop
    let family_1l = read_list(&bases.join("Family1L.m"))?;
    let basis_1l: Vec<(String, u16, Perm)> = read_list(&bases.join("1LCombined.m"))?
        .iter()
        .map(|e| swapmas(e).ok_or("1LCombined: bad label".to_string()))
        .collect::<Result<_, _>>()?;
    let rules_1l = read_rules(&dependencies.join("1LRules.m"))?;
    let mut targets_1l = Vec::new();
    for (label, rhs) in &rules_1l {
        let terms = linear_terms(rhs)?;
        if terms.len() != 1 {
            return Err("1LRules: rule with several terms".into());
        }
        let (c, b) = &terms[0];
        let c = eval(c, &test_points()[0])?;
        let basis = basis_1l.iter().position(|x| x == b).ok_or("1LRules: target not in the basis")?;
        let master = permute(&family_1l[usize::from(label.1) - 1], label.2);
        let phase = phase_of(&master, &flips, &mut signs)?;
        targets_1l.push(OneLoopTargetRecord {
            index: label.1,
            perm: label.2.label().into(),
            basis,
            coefficient: c.to_string(),
            phase,
        });
    }
    if targets_1l.len() != 54 {
        return Err(format!("1LRules: {} rules, expected 54", targets_1l.len()));
    }
    eprintln!("one loop: {} targets", targets_1l.len());

    // ---- two loops: basis and its phases
    let basis_2l: Vec<(String, u16, Perm)> = read_list(&bases.join("2LCombined.m"))?
        .iter()
        .map(|e| swapmas(e).ok_or("2LCombined: bad label".to_string()))
        .collect::<Result<_, _>>()?;
    let mut family_defs: HashMap<String, Vec<Expr>> = HashMap::new();
    for fam in ["Af", "Bs", "C", "D", "F", "G"] {
        family_defs.insert(fam.into(), read_list(&bases.join(format!("Family{fam}.m")))?);
    }
    let mut basis_phases = Vec::new();
    for (fam, index, perm) in &basis_2l {
        let def = &family_defs[fam][usize::from(*index) - 1];
        basis_phases.push(phase_of(&permute(def, *perm), &flips, &mut signs).map_err(|e| format!("{fam} {index} {perm}: {e}"))?);
    }
    eprintln!(
        "two loops: {} basis elements, {} with a non-trivial phase",
        basis_2l.len(),
        basis_phases.iter().filter(|p| p.constant != 0 || !p.factors.is_empty()).count()
    );

    // ---- two loops: rule maps
    let a_to_af: HashMap<_, _> = read_rules(&dependencies.join("AToAf.m"))?.into_iter().collect();
    let hjalte: HashMap<_, _> = read_rules(&dependencies.join("HjalteRulesProcessed.m"))?.into_iter().collect();
    eprintln!("AToAf {} rules, Hjalte {} rules", a_to_af.len(), hjalte.len());
    let mut roots = Registry::default();
    let mut coefficient_index: HashMap<String, usize> = HashMap::new();
    let mut coefficients: Vec<String> = Vec::new();
    let eps = symbol("eps");
    let mut targets_2l = Vec::new();
    for family in Family::TWO_LOOP {
        let fam = family.label();
        for index in 1..=family.size() {
            for perm in Perm::ALL {
                let label = (fam.to_string(), index, perm);
                let start = Expr::Call(
                    Box::new(Expr::Sym("SWAPMAS".into())),
                    vec![
                        Expr::Str(fam.into()),
                        Expr::Int(index.to_string()),
                        Expr::Int(perm.number().to_string()),
                    ],
                );
                let after_a = if family == Family::A {
                    a_to_af.get(&label).cloned().ok_or_else(|| format!("AToAf: no rule for {label:?}"))?
                } else {
                    start
                };
                let expr = replace_swapmas(&after_a, &hjalte);
                let mut grouped: BTreeMap<usize, Vec<Expr>> = BTreeMap::new();
                for (c, b) in linear_terms(&expr)? {
                    let basis = basis_2l
                        .iter()
                        .position(|x| *x == b)
                        .ok_or_else(|| format!("{label:?}: {b:?} is not a basis element"))?;
                    grouped.entry(basis).or_default().push(c);
                }
                let mut terms = Vec::new();
                for (basis, cs) in grouped {
                    let sum = Expr::Add(cs);
                    // roots -> registered symbols q<k>
                    let mut failure = None;
                    let mut reg = |x: &Expr| -> String {
                        match roots.id(x) {
                            Ok(k) => format!("q{}", k + 1),
                            Err(e) => {
                                failure = Some(e);
                                "0".into()
                            }
                        }
                    };
                    let text = to_text_with_roots(&sum, &mut reg)?;
                    if let Some(e) = failure {
                        return Err(e);
                    }
                    let atom = parse_atom(&text)?;
                    let series = atom
                        .series(eps, Atom::num(0), 5)
                        .map_err(|e| format!("series of {text}: {e:?}"))?;
                    let mut orders = Vec::new();
                    if series.get_trailing_exponent() < Rational::zero() {
                        return Err(format!("{label:?}: coefficient with a pole in eps"));
                    }
                    for k in 0..=5i64 {
                        let c = series
                            .coefficient(Rational::from(k))
                            .ok_or_else(|| format!("{label:?}: series too short"))?;
                        let c = c.together();
                        if let Some(r) = rational_constant(&c) {
                            orders.push(r);
                        } else {
                            let s = plain(&c);
                            let n = coefficients.len();
                            let id = *coefficient_index.entry(s.clone()).or_insert_with(|| {
                                coefficients.push(s);
                                n
                            });
                            orders.push(format!("#{id}"));
                        }
                    }
                    terms.push(TwoLoopTermRecord { basis, orders });
                }
                targets_2l.push(TwoLoopTargetRecord {
                    family: fam.into(),
                    index,
                    perm: perm.label().into(),
                    terms,
                });
            }
        }
    }
    eprintln!(
        "two loops: {} targets, {} distinct non-constant coefficients, {} roots",
        targets_2l.len(),
        coefficients.len(),
        roots.functions.len()
    );

    let sign_functions = signs.functions.iter().map(rational_function).collect::<Result<Vec<_>, _>>()?;
    let root_records = roots
        .functions
        .iter()
        .enumerate()
        .map(|(k, e)| Ok(RootRecord { name: format!("q{}", k + 1), radicand: rational_function(e)? }))
        .collect::<Result<Vec<_>, String>>()?;
    Ok(MastersRecord {
        schema: MASTERS_SCHEMA.into(),
        provenance: "Generated by pp_hj_qcd_data from the plain-text rule files of the linlo_pp_hj plugin \
                     (ComputationFormFac_PPHJ_Shared/Dependencies/Dependencies: Bases/*.m, 1LRules.m, AToAf.m, \
                     HjalteRulesProcessed.m, RootFlips.m); He factorisation table verified against the old \
                     processing code."
            .into(),
        sign_functions,
        roots: root_records,
        one_loop: OneLoopRecord {
            basis: basis_1l
                .iter()
                .map(|(f, i, p)| BasisLabelRecord { family: f.clone(), index: *i, perm: p.label().into() })
                .collect(),
            targets: targets_1l,
        },
        two_loop: TwoLoopRecord {
            basis: basis_2l
                .iter()
                .map(|(f, i, p)| BasisLabelRecord { family: f.clone(), index: *i, perm: p.label().into() })
                .collect(),
            basis_phases,
            coefficients,
            targets: targets_2l,
        },
        he: HE_FACTORS
            .iter()
            .map(|&(index, sign, first, second)| HeFactorRecord { index, sign, first, second })
            .collect(),
    })
}

/// Symbolica text of a rule coefficient with every root replaced by its symbol.
fn to_text_with_roots(e: &Expr, reg: &mut dyn FnMut(&Expr) -> String) -> Result<String, String> {
    Ok(match e {
        Expr::Int(d) => d.clone(),
        Expr::Sym(s) => match s.as_str() {
            "I" => "𝑖".into(),
            "u" => "(pp4-s-t)".into(),
            "s" | "t" | "pp4" | "eps" => s.clone(),
            other => return Err(format!("unexpected symbol {other} in a rule coefficient")),
        },
        Expr::Call(_, args) if e.head() == Some("Sqrt") => reg(&args[0]),
        Expr::Add(v) => format!(
            "({})",
            v.iter().map(|x| to_text_with_roots(x, reg)).collect::<Result<Vec<_>, _>>()?.join("+")
        ),
        Expr::Mul(v) => format!(
            "({})",
            v.iter().map(|x| to_text_with_roots(x, reg)).collect::<Result<Vec<_>, _>>()?.join("*")
        ),
        Expr::Div(a, b) => format!("(({})/({}))", to_text_with_roots(a, reg)?, to_text_with_roots(b, reg)?),
        Expr::Neg(a) => format!("(-({}))", to_text_with_roots(a, reg)?),
        Expr::Pow(a, b) => {
            let k = rational_exponent(b).ok_or("symbolic exponent")?;
            if k.is_integer() {
                format!("(({})^({}))", to_text_with_roots(a, reg)?, k)
            } else {
                let twice = &k * &Rational::from(2);
                format!("(({})^({}))", reg(a), twice)
            }
        }
        other => return Err(format!("unsupported in a rule coefficient: {other:?}")),
    })
}

/// The value of a rational constant atom, as `p/q`.
pub fn rational_constant(a: &Atom) -> Option<String> {
    match a.as_view() {
        AtomView::Num(n) => {
            let c = n.get_coeff_view();
            let s = a.to_string();
            if c.is_real() { Some(s.trim_start_matches('(').trim_end_matches(')').replace(' ', "")) } else { None }
        }
        _ => None,
    }
}

/// Symbolica input text without namespaces or colours.
pub fn plain(a: &Atom) -> String {
    format!("{}", a.printer(symbolica::printer::PrintOptions::file_no_namespace()))
}
