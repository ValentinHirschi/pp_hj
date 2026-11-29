//! Evaluator #1: from the transported DiffExp basis vectors to the `MS` values that the
//! amplitudes use.
//!
//! The old code (`1LoopProcessing.m`, `2LoopProcessing.m`, `ExactMode.wls`) does three
//! things, reproduced here exactly:
//!
//! 1. **Root conventions.** DiffExp gives every square root `+i0`; the master definitions
//!    use roots such as `Sqrt[-s]` with the opposite prescription. The value is multiplied
//!    by the ratio `m / (m /. RootFlips)` at the point, with principal roots. That ratio is
//!    a fourth root of unity that depends only on the signs of a few rational functions; it
//!    is stored as `i^(c + sum_j e_j n(R_j))`, `n(R) = 1` where `R < 0`, and evaluated
//!    from exact signs. One loop: the ratio of every final integral; two loops: the ratio
//!    of every basis element.
//! 2. **Rule maps.** One loop: each of the 54 integrals (9 masters x 6 permutations) is a
//!    basis element of the 14-element DiffExp basis. Two loops: each of the 2,052 integrals
//!    of the families `A, Bs, C, D, F, G` (x 6 permutations) is a combination of the 447
//!    basis elements with coefficients algebraic in principal roots and rational in `eps`,
//!    expanded to `eps^5` when the data was generated (`AToAf.m`, `HjalteRulesProcessed.m`).
//!    The series are convolved here: `MS_k = sum_j c_j v_{k-j}`.
//! 3. **He.** The two-mass family factorises into one-loop masters of both masses:
//!    `MS(He, topbottom, k, p) = sign_k MS(O, bottom, i_k, p) MS(O, top, j_k, p) (mb^2/mt^2)^(-eps)`
//!    and `MS(He, bottomtop, k, p) = sign_k MS(O, top, i_k, p) MS(O, bottom, j_k, p) (mt^2/mb^2)^(-eps)`,
//!    the old code's convention (points normalised by the mass of the Higgs-coupled loop).
//!
//! Masters are functions of `(s, t, pp4)` in units of the loop mass squared. A master
//! with permutation `p` at the point `(s, u)` is the master with permutation
//! `p.swap_tu()` at `(s, t)` ([`MasterValues::swap_tu`]).

use std::collections::HashMap;
use std::io::Read;
use std::sync::{Arc, OnceLock};

use symbolica::atom::{Atom, AtomCore};
use symbolica::domains::float::Complex;
use symbolica::domains::rational::Rational;

use super::data::*;
use super::labels::{Family, MassLabel, MasterLabel, Perm};
use super::numeric::{EvaluatorCache, QcdReal, magnitude, principal_sqrt, real, times_i_power};
use crate::cache::parse_rational;
use crate::{Error, Result};

/// The generated data of this module (`data/qcd/masters.json.gz`).
const DATA: &[u8] = include_bytes!("../../../../data/qcd/masters.json.gz");

/// Number of `eps` orders of every master (`eps^0..eps^5`).
pub const ORDERS: usize = 6;

/// Symbolica namespace of the parsed rule coefficients.
const NAMESPACE: &str = "pp_hj_qcd_masters";

/// A truncated series `eps^0..eps^5`.
pub type Series<T> = [Complex<T>; ORDERS];

#[derive(Clone, Debug)]
struct Phase {
    constant: u8,
    factors: Vec<(usize, i32)>,
}

impl Phase {
    fn from_record(r: &PhaseRecord) -> Phase {
        Phase {
            constant: r.constant,
            factors: r.factors.clone(),
        }
    }

    fn power(&self, negative: &[bool]) -> u8 {
        let mut k = i64::from(self.constant);
        for &(f, e) in &self.factors {
            if negative[f] {
                k += i64::from(e);
            }
        }
        k.rem_euclid(4) as u8
    }
}

#[derive(Clone, Debug)]
enum Coefficient {
    Zero,
    Exact(Rational),
    Compiled(usize),
}

#[derive(Clone, Debug)]
struct OneLoopTarget {
    index: u16,
    perm: Perm,
    basis: usize,
    coefficient: Rational,
    phase: Phase,
}

#[derive(Clone, Debug)]
struct TwoLoopTarget {
    family: Family,
    index: u16,
    perm: Perm,
    terms: Vec<(usize, Vec<Coefficient>)>,
}

/// A DiffExp basis vector at one point.
#[derive(Clone, Debug)]
pub struct DiffExpVector<T: QcdReal> {
    /// `(s, t, pp4)` in units of the loop mass squared.
    pub point: [Rational; 3],
    /// `values[i][k]`: `eps^k` coefficient of basis master `i`.
    pub values: Vec<Series<T>>,
    /// Absolute error estimates of `values`.
    pub errors: Vec<[f64; ORDERS]>,
}

impl<T: QcdReal> DiffExpVector<T> {
    /// Parse a [`DiffExpVectorRecord`] in the arithmetic of `prototype`.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for malformed numbers or shapes.
    pub fn from_record(record: &DiffExpVectorRecord, prototype: &T) -> Result<Self> {
        let point = [
            parse_rational(&record.point[0])?,
            parse_rational(&record.point[1])?,
            parse_rational(&record.point[2])?,
        ];
        let mut values = Vec::with_capacity(record.values.len());
        for row in &record.values {
            if row.len() != ORDERS {
                return Err(Error::InvalidInput(format!(
                    "a DiffExp row has {} orders, expected {ORDERS}",
                    row.len()
                )));
            }
            let mut series: Vec<Complex<T>> = Vec::with_capacity(ORDERS);
            for (re, im) in row {
                series.push(Complex::new(
                    T::parse_decimal(prototype, re)?,
                    T::parse_decimal(prototype, im)?,
                ));
            }
            values.push(series.try_into().expect("six orders"));
        }
        let errors = if record.errors.is_empty() {
            vec![[0.0; ORDERS]; values.len()]
        } else {
            record
                .errors
                .iter()
                .map(|row| {
                    let mut out = [0.0; ORDERS];
                    for (k, e) in row.iter().enumerate().take(ORDERS) {
                        out[k] = e.parse::<f64>().map_err(|_| {
                            Error::InvalidInput(format!("bad error estimate {e}"))
                        })?;
                    }
                    Ok(out)
                })
                .collect::<Result<Vec<_>>>()?
        };
        Ok(Self {
            point,
            values,
            errors,
        })
    }
}

/// `MS` values (all six `eps` orders) of a set of masters, with absolute error estimates.
#[derive(Clone, Debug)]
pub struct MasterValues<T: QcdReal> {
    pub values: HashMap<MasterLabel, Series<T>>,
    pub errors: HashMap<MasterLabel, [f64; ORDERS]>,
}

impl<T: QcdReal> Default for MasterValues<T> {
    fn default() -> Self {
        Self {
            values: HashMap::new(),
            errors: HashMap::new(),
        }
    }
}

impl<T: QcdReal> MasterValues<T> {
    /// The value of `MS(label, order)`, if present.
    pub fn get(&self, label: &MasterLabel, order: usize) -> Option<&Complex<T>> {
        self.values.get(label).and_then(|s| s.get(order))
    }

    /// The error estimate of `MS(label, order)` (zero when unknown).
    pub fn error(&self, label: &MasterLabel, order: usize) -> f64 {
        self.errors.get(label).map_or(0.0, |e| e[order])
    }

    /// The same masters labelled for the point with `t` and `u` exchanged.
    pub fn swap_tu(&self) -> Self {
        Self {
            values: self
                .values
                .iter()
                .map(|(l, v)| (l.swap_tu(), v.clone()))
                .collect(),
            errors: self.errors.iter().map(|(l, e)| (l.swap_tu(), *e)).collect(),
        }
    }

    /// The same values in another arithmetic (rounded; errors unchanged).
    pub fn convert<U: QcdReal>(&self, prototype: &U) -> MasterValues<U>
    where
        T: Into<symbolica::domains::float::Float> + Clone,
    {
        let c = |z: &Complex<T>| {
            Complex::new(
                U::from_float(prototype, &z.re.clone().into()),
                U::from_float(prototype, &z.im.clone().into()),
            )
        };
        MasterValues {
            values: self
                .values
                .iter()
                .map(|(l, s)| (*l, s.clone().map(|z| c(&z))))
                .collect(),
            errors: self.errors.clone(),
        }
    }

    /// Add the masters of `other` (labels must not overlap).
    pub fn extend(&mut self, other: MasterValues<T>) {
        self.values.extend(other.values);
        self.errors.extend(other.errors);
    }

    /// The `He` masters of both orientations from the one-loop masters of the top and the
    /// bottom loop, with `mt2`, `mb2` the squared masses (GeV^2), in the old code's
    /// normalisation ([`HeNormalisation::HiggsLoopMass`]).
    pub fn he(
        top: &MasterValues<T>,
        bottom: &MasterValues<T>,
        mt2: &Rational,
        mb2: &Rational,
        factors: &[HeFactorRecord],
    ) -> Result<MasterValues<T>> {
        Self::he_with(top, bottom, mt2, mb2, factors, HeNormalisation::HiggsLoopMass)
    }

    /// As [`MasterValues::he`] in the given normalisation.
    pub fn he_with(
        top: &MasterValues<T>,
        bottom: &MasterValues<T>,
        mt2: &Rational,
        mb2: &Rational,
        factors: &[HeFactorRecord],
        normalisation: HeNormalisation,
    ) -> Result<MasterValues<T>> {
        let prototype = top
            .values
            .values()
            .next()
            .map(|s| s[0].re.zero())
            .ok_or_else(|| Error::InvalidInput("no one-loop masters".into()))?;
        let mut out = MasterValues::default();
        // (mb^2/mt^2)^(-eps) = exp(-eps ln(mb^2/mt^2))
        let ln = prototype.from_rational(&(mb2 / mt2)).log();
        let scale = |sign: f64| -> Series<T> {
            let mut s: Vec<Complex<T>> = Vec::with_capacity(ORDERS);
            let mut term = prototype.one();
            let x = if sign > 0.0 { -ln.clone() } else { ln.clone() };
            for k in 0..ORDERS {
                if k > 0 {
                    term = term * &x / &prototype.from_i64(k as i64);
                }
                s.push(Complex::new(term.clone(), prototype.zero()));
            }
            s.try_into().expect("six orders")
        };
        let mut scale_tb = scale(1.0); // (mb^2/mt^2)^(-eps)
        let mut scale_bt = scale(-1.0); // (mt^2/mb^2)^(-eps)
        if normalisation == HeNormalisation::Absolute {
            // (mt^2 mb^2)^(-eps) for both orientations: times (mt^2)^(-2 eps), (mb^2)^(-2 eps)
            let power = |m2: &Rational| -> Series<T> {
                let x = -(prototype.from_i64(2) * prototype.from_rational(m2).log());
                let mut s: Vec<Complex<T>> = Vec::with_capacity(ORDERS);
                let mut term = prototype.one();
                for k in 0..ORDERS {
                    if k > 0 {
                        term = term * &x / &prototype.from_i64(k as i64);
                    }
                    s.push(Complex::new(term.clone(), prototype.zero()));
                }
                s.try_into().expect("six orders")
            };
            scale_tb = multiply(&scale_tb, &power(mt2));
            scale_bt = multiply(&scale_bt, &power(mb2));
        }
        for perm in Perm::ALL {
            for f in factors {
                for (mass, first, second, scale) in [
                    (MassLabel::TopBottom, bottom, top, &scale_tb),
                    (MassLabel::BottomTop, top, bottom, &scale_bt),
                ] {
                    let first_mass = if mass == MassLabel::TopBottom { MassLabel::Bottom } else { MassLabel::Top };
                    let second_mass = if mass == MassLabel::TopBottom { MassLabel::Top } else { MassLabel::Bottom };
                    let la = MasterLabel { family: Family::OneLoop, mass: first_mass, index: f.first, perm };
                    let lb = MasterLabel { family: Family::OneLoop, mass: second_mass, index: f.second, perm };
                    let (Some(a), Some(b)) = (first.values.get(&la), second.values.get(&lb)) else {
                        return Err(Error::InvalidInput(format!("missing one-loop master {la} or {lb}")));
                    };
                    let ea = first.errors.get(&la).copied().unwrap_or([0.0; ORDERS]);
                    let eb = second.errors.get(&lb).copied().unwrap_or([0.0; ORDERS]);
                    let ab = multiply(a, b);
                    let mut value = multiply(&ab, scale);
                    if f.sign < 0 {
                        for v in value.iter_mut() {
                            *v = -v.clone();
                        }
                    }
                    let mut err = [0.0; ORDERS];
                    for k in 0..ORDERS {
                        let mut e = 0.0;
                        for j in 0..=k {
                            e += magnitude(&a[j]) * eb[k - j] + ea[j] * magnitude(&b[k - j]);
                        }
                        // the scale series has coefficients below |ln|^k/k!
                        err[k] = e;
                    }
                    let mut err_scaled = [0.0; ORDERS];
                    for k in 0..ORDERS {
                        for j in 0..=k {
                            err_scaled[k] += err[j] * magnitude(&scale[k - j]);
                        }
                    }
                    let label = MasterLabel { family: Family::He, mass, index: f.index, perm };
                    out.values.insert(label, value);
                    out.errors.insert(label, err_scaled);
                }
            }
        }
        Ok(out)
    }
}

/// The normalisation of the two-mass (`He`) masters.
///
/// The amplitude files multiply the He masters by `(mu^2)^(2 eps)` with `mu` in GeV, i.e.
/// they expect the masters of the dimensionful integrals, `He = s_k O_i O_j (mb^2 mt^2)^(-eps)`
/// with the masses in GeV ([`HeNormalisation::Absolute`]; the old code until May 2022
/// evaluated He at the point in GeV^2). The current old code evaluates He at the point
/// divided by the squared mass of the Higgs-coupled loop, `(mb^2/mt^2)^(-eps)` for
/// `topbottom` ([`HeNormalisation::HiggsLoopMass`]). Where the He block of a piece has an
/// `eps` pole (the quark channels' `ytmb`, `ybmt`), the two differ in the finite part by
/// `2 P ln(m^2/GeV^2)`, and only the absolute normalisation respects dimensional analysis
/// (test `qcd_form_factors::dimensional_analysis_of_the_pieces`). `g g > H g` is the same in
/// both.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum HeNormalisation {
    /// As the current old code (plugin-equivalent output).
    #[default]
    HiggsLoopMass,
    /// Masters of the dimensionful integrals, masses in GeV (dimensionally consistent).
    Absolute,
}

/// Product of two truncated series.
pub fn multiply<T: QcdReal>(a: &Series<T>, b: &Series<T>) -> Series<T> {
    let zero = a[0].re.zero();
    let mut out: Vec<Complex<T>> = vec![Complex::new(zero.clone(), zero); ORDERS];
    for i in 0..ORDERS {
        for j in 0..ORDERS - i {
            out[i + j] = out[i + j].clone() + a[i].clone() * b[j].clone();
        }
    }
    out.try_into().expect("six orders")
}

/// The rule maps and phases of evaluator #1.
pub struct MasterRules {
    signs: Vec<RationalFunction>,
    roots: Vec<RationalFunction>,
    one_loop_basis: usize,
    one_loop: Vec<OneLoopTarget>,
    two_loop_basis: usize,
    basis_phases: Vec<Phase>,
    two_loop: Vec<TwoLoopTarget>,
    coefficients: EvaluatorCache,
    he: Vec<HeFactorRecord>,
}

static SHARED: OnceLock<std::result::Result<Arc<MasterRules>, String>> = OnceLock::new();

/// The parsed data record (no symbolic work).
pub fn record() -> Result<MastersRecord> {
    let mut text = String::new();
    flate2::read::GzDecoder::new(DATA)
        .read_to_string(&mut text)
        .map_err(|e| Error::Unsupported(format!("masters data: {e}")))?;
    let record: MastersRecord = serde_json::from_str(&text)
        .map_err(|e| Error::Unsupported(format!("masters data: {e}")))?;
    if record.schema != MASTERS_SCHEMA {
        return Err(Error::Unsupported(format!(
            "masters data has schema {}, expected {MASTERS_SCHEMA}",
            record.schema
        )));
    }
    Ok(record)
}

impl MasterRules {
    /// The process-wide rules, built on first use (parses the 4,304 rule coefficients and
    /// compiles them; Symbolica's symbolic kernel, see [`crate::symbolic_guard`]).
    pub fn shared() -> Result<Arc<MasterRules>> {
        if SHARED.get().is_none() {
            crate::symbolic_guard::enter("building the QCD master rules")?;
        }
        SHARED
            .get_or_init(|| MasterRules::new().map(Arc::new).map_err(|e| e.to_string()))
            .clone()
            .map_err(Error::Unsupported)
    }

    /// Parse and compile the rule maps.
    pub fn new() -> Result<MasterRules> {
        crate::symbolic_guard::enter("building the QCD master rules")?;
        let record = record()?;
        let signs = record
            .sign_functions
            .iter()
            .map(RationalFunction::from_record)
            .collect::<Result<Vec<_>>>()?;
        let roots = record
            .roots
            .iter()
            .map(|r| RationalFunction::from_record(&r.radicand))
            .collect::<Result<Vec<_>>>()?;
        let one_loop = record
            .one_loop
            .targets
            .iter()
            .map(|t| {
                Ok(OneLoopTarget {
                    index: t.index,
                    perm: Perm::parse(&t.perm)?,
                    basis: t.basis,
                    coefficient: parse_rational(&t.coefficient)?,
                    phase: Phase::from_record(&t.phase),
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let parse_coefficient = |c: &str| -> Result<Coefficient> {
            if let Some(n) = c.strip_prefix('#') {
                Ok(Coefficient::Compiled(n.parse().map_err(|_| {
                    Error::Unsupported(format!("bad coefficient reference {c}"))
                })?))
            } else {
                let r = parse_rational(c)?;
                Ok(if r.is_zero() { Coefficient::Zero } else { Coefficient::Exact(r) })
            }
        };
        let two_loop = record
            .two_loop
            .targets
            .iter()
            .map(|t| {
                Ok(TwoLoopTarget {
                    family: Family::parse(&t.family)?,
                    index: t.index,
                    perm: Perm::parse(&t.perm)?,
                    terms: t
                        .terms
                        .iter()
                        .map(|term| {
                            Ok((
                                term.basis,
                                term.orders.iter().map(|c| parse_coefficient(c)).collect::<Result<Vec<_>>>()?,
                            ))
                        })
                        .collect::<Result<Vec<_>>>()?,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        // compile the coefficients
        let parse = |text: &str| {
            Atom::parse(text, NAMESPACE.to_owned(), Default::default())
                .map_err(|e| Error::Unsupported(format!("rule coefficient {text}: {e}")))
        };
        let mut params = vec![parse("s")?, parse("t")?, parse("pp4")?];
        for r in &record.roots {
            params.push(parse(&r.name)?);
        }
        let atoms = record
            .two_loop
            .coefficients
            .iter()
            .map(|c| parse(c))
            .collect::<Result<Vec<_>>>()?;
        let template = Atom::evaluator_multiple(&atoms, &params)
            .horner_iterations(1)
            .build()
            .map_err(|e| Error::Unsupported(format!("rule coefficients: {e:?}")))?;
        Ok(MasterRules {
            signs,
            roots,
            one_loop_basis: record.one_loop.basis.len(),
            one_loop,
            two_loop_basis: record.two_loop.basis.len(),
            basis_phases: record.two_loop.basis_phases.iter().map(Phase::from_record).collect(),
            two_loop,
            coefficients: EvaluatorCache::new(template, atoms.len()),
            he: record.he,
        })
    }

    /// The He factorisation table.
    pub fn he_factors(&self) -> &[HeFactorRecord] {
        &self.he
    }

    /// `n(R)` of every sign function at `point`.
    fn negative(&self, point: &[Rational; 3]) -> Result<Vec<bool>> {
        self.signs
            .iter()
            .map(|f| {
                let v = f.evaluate(point)?;
                if v.is_zero() {
                    return Err(Error::InvalidInput(format!(
                        "the point lies on the singular surface {} = 0 of the masters",
                        f.text
                    )));
                }
                Ok(v.is_negative())
            })
            .collect()
    }

    /// The one-loop `MS` values (`O`, all 54 integrals) from a 14-element DiffExp vector.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for a vector of the wrong size or a point on a singular
    /// surface.
    pub fn one_loop<T: QcdReal>(&self, v: &DiffExpVector<T>, mass: MassLabel) -> Result<MasterValues<T>> {
        if v.values.len() != self.one_loop_basis {
            return Err(Error::InvalidInput(format!(
                "one-loop DiffExp vector of {} masters, expected {}",
                v.values.len(),
                self.one_loop_basis
            )));
        }
        let negative = self.negative(&v.point)?;
        let mut out = MasterValues::default();
        for t in &self.one_loop {
            let k = t.phase.power(&negative);
            let p = v.values[0][0].re.zero();
            let c = real(&p, &t.coefficient);
            let value: Vec<Complex<T>> = v.values[t.basis]
                .iter()
                .map(|x| times_i_power(&(x.clone() * c.clone()), k))
                .collect();
            let scale = t.coefficient.to_f64().abs();
            let label = MasterLabel {
                family: Family::OneLoop,
                mass,
                index: t.index,
                perm: t.perm,
            };
            out.values.insert(label, value.try_into().expect("six orders"));
            out.errors.insert(label, v.errors[t.basis].map(|e| e * scale));
        }
        Ok(out)
    }

    /// The two-loop `MS` values (`A, Bs, C, D, F, G`, all permutations) from a
    /// 447-element DiffExp vector, in the arithmetic of the vector.
    ///
    /// # Errors
    /// As [`MasterRules::one_loop`].
    pub fn two_loop<T: QcdReal>(&self, v: &DiffExpVector<T>, mass: MassLabel) -> Result<MasterValues<T>> {
        if v.values.len() != self.two_loop_basis {
            return Err(Error::InvalidInput(format!(
                "two-loop DiffExp vector of {} masters, expected {}",
                v.values.len(),
                self.two_loop_basis
            )));
        }
        let p = v.values[0][0].re.zero();
        let negative = self.negative(&v.point)?;
        // phase-corrected basis
        let basis: Vec<Series<T>> = v
            .values
            .iter()
            .zip(&self.basis_phases)
            .map(|(s, ph)| {
                let k = ph.power(&negative);
                s.clone().map(|x| times_i_power(&x, k))
            })
            .collect();
        // coefficient values
        let mut params = vec![real(&p, &v.point[0]), real(&p, &v.point[1]), real(&p, &v.point[2])];
        for r in &self.roots {
            params.push(principal_sqrt(&p, &r.evaluate(&v.point)?));
        }
        let compiled = self.coefficients.evaluate(&p, &params);
        let zero = Complex::new(p.zero(), p.zero());
        let unit = p.unit();
        let mut out = MasterValues::default();
        for t in &self.two_loop {
            let mut value: Vec<Complex<T>> = vec![zero.clone(); ORDERS];
            let mut err = [0.0f64; ORDERS];
            let mut size = [0.0f64; ORDERS];
            for (b, orders) in &t.terms {
                let coefficient: Vec<Option<Complex<T>>> = orders
                    .iter()
                    .map(|c| match c {
                        Coefficient::Zero => None,
                        Coefficient::Exact(r) => Some(real(&p, r)),
                        Coefficient::Compiled(n) => Some(compiled[*n].clone()),
                    })
                    .collect();
                for k in 0..ORDERS {
                    for j in 0..=k {
                        if let Some(c) = &coefficient[j] {
                            let term = c.clone() * basis[*b][k - j].clone();
                            let c_abs = magnitude(c);
                            err[k] += c_abs * v.errors[*b][k - j];
                            size[k] += magnitude(&term);
                            value[k] = value[k].clone() + term;
                        }
                    }
                }
            }
            let label = MasterLabel {
                family: t.family,
                mass,
                index: t.index,
                perm: t.perm,
            };
            for k in 0..ORDERS {
                // rounding of the coefficients and the sums
                err[k] += 64.0 * unit * size[k];
            }
            out.values.insert(label, value.try_into().expect("six orders"));
            out.errors.insert(label, err);
        }
        Ok(out)
    }
}

/// Parse `fam,mass,index,perm,k` into a label and an order.
pub fn parse_ms(text: &str) -> Result<(MasterLabel, usize)> {
    let parts: Vec<&str> = text.split(',').map(str::trim).collect();
    if parts.len() != 5 {
        return Err(Error::InvalidInput(format!("bad MS label {text}")));
    }
    let label = MasterLabel::parse_arguments(&parts[..4])?;
    let order: usize = parts[4]
        .parse()
        .map_err(|_| Error::InvalidInput(format!("bad MS order in {text}")))?;
    Ok((label, order))
}
