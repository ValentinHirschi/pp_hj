//! The singular set of a QCD system, the cells it cuts out, the exact test of a straight
//! transport segment, and the choice of transport sources in a point bank.
//!
//! # Singular set
//!
//! The matrices `A_v^(k)` of a system ([`super::systems`]) are rational functions of
//! `pp4, s, t` and of the registered roots `r_n = sqrt(R_n)`. They can be singular only
//! where a denominator vanishes or on a branch locus `R_n = 0`. The *singular set* of a
//! system is the list of the distinct irreducible polynomial factors (over the integers,
//! primitive, first term positive in the lexicographic order `pp4 > s > t`) of
//!
//! * every base of a negative power in every entry of every `A_v^(k)` (no denominator of
//!   the shipped systems contains a root), and
//! * every radicand `R_n`.
//!
//! The one-loop system has 14 such factors (13 of them in denominators), the two-loop
//! system 56 (50 in denominators, as an independent count also finds; 6 divide only a
//! radicand). The plugin solver's 35 `+i0` prescription polynomials are the two-loop
//! radicands: they miss 21 of the denominator factors, among them loci inside the
//! physical region, so they cannot serve as cells.
//!
//! The set is derived from the system with Symbolica ([`derive`](fn@derive)) and shipped as exact
//! data (`data/qcd/systems/{1l,2l}-singular.json`, embedded in the library), so cells,
//! segment tests and source selection need no symbolic work and no licence. A test checks
//! that the shipped set equals the one derived from the shipped system.
//!
//! # Cells
//!
//! The [`cell`](SingularSet::signs) of a point is the sign vector of all factors. The
//! schema-v2 banks store it per record ([`crate::cache::v2`]), with the set's identity in
//! the file header. Two points in different cells cannot be joined by any real path that
//! avoids the singular set. Two points in the same cell usually can be joined by the
//! straight segment, but a factor of degree two or more may vanish twice on it, and a
//! factor may vanish on it without changing sign; so the straight segment is admitted
//! only after [`SingularSet::check_segment`]: for every factor, the restriction to the
//! segment `x(lambda) = a + lambda (b - a)` is a univariate polynomial with rational
//! coefficients, and it must not vanish at either end nor have a real root in
//! `0 < lambda < 1` (Sturm sequences in exact arithmetic). This takes milliseconds; the
//! engine runs it on every segment of a plan before any transport
//! ([`super::engine::MasterEngine`]; [`super::transport::GeneralRoute`] runs it again
//! before its exact work).
//!
//! # Sources
//!
//! [`select_source`] returns, for a target point, the nearest bank record (log-scaled
//! distance, same mass ratio) in the target's cell whose straight segment passes the
//! test. If none does, it looks for a two-segment path through a waypoint of the same
//! cell (at the energy of one end and the angle of the other); if there is no record in
//! the target's cell at all, the target can be reached only along a path through complex
//! kinematics (a prescribed `+i0` contour around the locus), which neither transport (the
//! kernel, the general route) provides, and the error names the loci that separate the
//! target from the nearest records.
//!
//! # Loci inside the grid
//!
//! In the physical region of the plugin's grid (`sqrt(s) = 129..30099 GeV`,
//! `z = -t/(s - mH^2) = 0.005..0.995`, `u = mH^2 - s - t`; `pp4 = mH^2/m^2`, the
//! polynomials in units of `m^2`) these factors change sign between grid records
//! (`pp_hj_cache qcd cells`). At fixed `pp4` every one of them is a line or a pair of lines
//! in the `(s, t)` plane:
//!
//! | factor | locus | crosses the grid |
//! |---|---|---|
//! | `s - 4` (both systems) | `s = 4 m^2` | top: between `sqrt(s) = 345` and `348` GeV |
//! | `pp4 - s - 2*t` | `t = u`, `z = 1/2` | both masses, every energy, between `m = 10` and `11` |
//! | `pp4^2 - 2*pp4*s - 6*pp4*t + s^2 + 6*s*t + 6*t^2` | `(s - mH^2)^2 (1 - 6z + 6z^2) = 0`, `z = (3 -+ sqrt 3)/6` | both masses, every energy, between `m = 4, 5` and `16, 17` |
//! | `pp4 - t - 4`, `s + t - 4` | `t = mH^2 - 4 m^2`, `u = mH^2 - 4 m^2` (top: `-1.04e5 GeV^2`) | top |
//! | `pp4^2 - pp4*t + t`, `pp4*s + pp4*t + pp4 - s - t` | `t = mH^4/(mH^2 - m^2)`, the same in `u` (top: `-1.70e4 GeV^2`) | top |
//! | `pp4^2 - 2*pp4*t + t^2 + 16*t`, `16*pp4 + s^2 + 2*s*t - 16*s + t^2 - 16*t` | `(t - mH^2)^2 + 16 m^2 t = 0`, the same in `u` (top: `-545` and `-4.47e5 GeV^2`) | top |
//!
//! (all but `s - 4` are two-loop factors). The one-loop bottom bank is a single cell, the
//! one-loop top bank has 2 cells, the two-loop bottom bank 4 and the two-loop top bank 50
//! (from 1 to 9,362 records each). Cells without a record exist below the grid's lowest
//! energy, `sqrt(s) = 129 GeV` (two-loop top: where `z > 0.79` and `t > -545 GeV^2`, or
//! `z < 0.21` and `u > -545 GeV^2`, i.e. below `sqrt(s)` = 127.2-127.7 GeV depending on `z`),
//! and in thin slivers just above the top threshold at the edge angles; two of these
//! slivers reach into the grid's range (`sqrt(s)` from 346.11 to 346.90 GeV at
//! `z < 0.00524` and `z > 0.99476`), where source selection returns an error naming the
//! locus instead of a source. Records on two sides of a
//! locus have different cells, and the straight segment between them is refused (the
//! matrices have poles there, even though the masters are presumably regular on these
//! physical loci); a transport engine takes its source on the target's side
//! ([`select_source`]), or goes around the locus in complex kinematics. A factor that is a
//! pair of lines has the same sign on both outer sides, so a cell need not be convex: the
//! segment test, not the cell, decides.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fmt;
use std::sync::OnceLock;

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::coefficient::Coefficient;
use symbolica::domains::integer::{IntegerRing, Z};
use symbolica::domains::rational::{Q, Rational};
use symbolica::domains::rational_polynomial::RationalPolynomial;
use symbolica::poly::PolyVariable;
use symbolica::poly::factor::Factorize;
use symbolica::poly::polynomial::MultivariatePolynomial;

use super::systems::{ParsedSystem, System};
use crate::cache::v2::BankFile;
use crate::{Error, Result};

/// Schema name of a shipped singular-set document.
pub const SCHEMA: &str = "pp_hj-qcd-singular-set-v1";

/// One factor of a shipped singular set.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct FactorEntry {
    /// The polynomial as text, e.g. `pp4 - s - 2*t`.
    pub polynomial: String,
    /// Its terms `[coefficient, [power of pp4, power of s, power of t]]`, integer
    /// coefficients, in decreasing lexicographic order of the powers.
    pub terms: Vec<(String, [u32; 3])>,
    /// Number of matrix entries (over all coordinates and orders) with this factor in a
    /// denominator; 0 for a factor that only divides a radicand.
    pub denominator_entries: usize,
    /// The roots whose radicand this factor divides.
    pub radicand_of: Vec<String>,
}

/// The factorisation `R_n = constant * prod factor^multiplicity` of one radicand.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct RadicandEntry {
    /// The root, e.g. `r5`.
    pub root: String,
    /// The rational constant.
    pub constant: String,
    /// `[index of the factor in the set, multiplicity]`.
    pub factors: Vec<(usize, u32)>,
}

/// The content of `data/qcd/systems/{1l,2l}-singular.json`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct SingularSetDocument {
    /// [`SCHEMA`].
    pub schema: String,
    /// The system ([`System::name`]).
    pub system: String,
    /// The fingerprint of the system the set was derived from.
    pub system_fingerprint: String,
    /// What the document holds.
    pub description: String,
    /// The coordinates: `pp4, s, t`.
    pub variables: Vec<String>,
    /// The factors, in the canonical order (total degree, number of terms, terms).
    pub factors: Vec<FactorEntry>,
    /// The factorisation of every radicand, in the order of the roots.
    pub radicands: Vec<RadicandEntry>,
}

const DESCRIPTION: &str = "The singular set of the system: the distinct irreducible factors over the \
integers (primitive, first term positive in the lexicographic order pp4 > s > t) of every base of a \
negative power in the entries of the matrices A_v^(k) and of every radicand. The cell of a point is \
the sign vector of these factors in this order.";

/// One factor, ready for exact and fast evaluation.
#[derive(Clone, Debug)]
pub struct Factor {
    text: String,
    terms: Vec<(Rational, [u32; 3])>,
    terms_f64: Vec<(f64, [u32; 3])>,
    degree: u32,
    denominator_entries: usize,
    radicand_of: Vec<String>,
}

/// Unit roundoff of binary64.
const UNIT: f64 = f64::EPSILON / 2.0;

impl Factor {
    fn new(entry: &FactorEntry) -> Result<Factor> {
        let terms = entry
            .terms
            .iter()
            .map(|(c, e)| {
                let value: Rational = c
                    .parse::<symbolica::domains::integer::Integer>()
                    .map(Rational::from)
                    .map_err(|_| Error::InvalidInput(format!("singular set: bad coefficient '{c}'")))?;
                Ok((value, *e))
            })
            .collect::<Result<Vec<_>>>()?;
        if terms.is_empty() {
            return Err(Error::InvalidInput("singular set: an empty factor".into()));
        }
        Ok(Factor {
            text: entry.polynomial.clone(),
            terms_f64: terms.iter().map(|(c, e)| (c.to_f64(), *e)).collect(),
            degree: terms.iter().map(|(_, e)| e.iter().sum::<u32>()).max().unwrap_or(0),
            terms,
            denominator_entries: entry.denominator_entries,
            radicand_of: entry.radicand_of.clone(),
        })
    }

    /// The polynomial as text.
    pub fn text(&self) -> &str {
        &self.text
    }

    /// Total degree.
    pub fn degree(&self) -> u32 {
        self.degree
    }

    /// Number of matrix entries with this factor in a denominator.
    pub fn denominator_entries(&self) -> usize {
        self.denominator_entries
    }

    /// The roots whose radicand this factor divides.
    pub fn radicand_of(&self) -> &[String] {
        &self.radicand_of
    }

    /// The exact value at `point = (pp4, s, t)`.
    pub fn evaluate(&self, point: &[Rational]) -> Rational {
        let mut powers: [Vec<Rational>; 3] = std::array::from_fn(|_| vec![Rational::one()]);
        let mut total = Rational::zero();
        for (coefficient, exponents) in &self.terms {
            let mut value = coefficient.clone();
            for (variable, &exponent) in exponents.iter().enumerate() {
                if exponent == 0 {
                    continue;
                }
                let table = &mut powers[variable];
                while table.len() <= exponent as usize {
                    let next = table.last().expect("non-empty") * &point[variable];
                    table.push(next);
                }
                value = &value * &table[exponent as usize];
            }
            total = &total + &value;
        }
        total
    }

    /// The binary64 value at `point` and a bound of its rounding error, for coordinates
    /// that are the roundings of exact values.
    pub fn evaluate_f64(&self, point: &[f64; 3]) -> (f64, f64) {
        let mut value = 0.0;
        let mut magnitude = 0.0;
        for (coefficient, exponents) in &self.terms_f64 {
            let mut product = *coefficient;
            for (variable, &exponent) in exponents.iter().enumerate() {
                if exponent > 0 {
                    product *= point[variable].powi(exponent as i32);
                }
            }
            value += product;
            magnitude += product.abs();
        }
        let units = (2 * self.degree + 2) as f64 + self.terms_f64.len() as f64;
        (value, 2.0 * units * UNIT * magnitude)
    }

    /// The exact sign at `point` (`approximate` is its binary64 rounding): binary64 when
    /// the rounding bound decides it, exact arithmetic otherwise.
    pub fn sign(&self, point: &[Rational], approximate: &[f64; 3]) -> i8 {
        let (value, bound) = self.evaluate_f64(approximate);
        if value.is_finite() && bound.is_finite() && value.abs() > bound {
            return if value > 0.0 { 1 } else { -1 };
        }
        crate::cache::sign(&self.evaluate(point))
    }

    /// The restriction to the segment `a + lambda (b - a)`: the coefficients of the
    /// univariate polynomial in `lambda`, lowest power first.
    pub fn restrict(&self, a: &[Rational], b: &[Rational]) -> Vec<Rational> {
        // powers[v][e] = (a_v + lambda d_v)^e as a coefficient list.
        let mut powers: [Vec<Vec<Rational>>; 3] = std::array::from_fn(|_| vec![vec![Rational::one()]]);
        let mut out = vec![Rational::zero(); self.degree as usize + 1];
        for (coefficient, exponents) in &self.terms {
            let mut product = vec![coefficient.clone()];
            for (v, &exponent) in exponents.iter().enumerate() {
                if exponent == 0 {
                    continue;
                }
                let line = [a[v].clone(), &b[v] - &a[v]];
                let table = &mut powers[v];
                while table.len() <= exponent as usize {
                    let next = multiply(table.last().expect("non-empty"), &line);
                    table.push(next);
                }
                product = multiply(&product, &table[exponent as usize]);
            }
            for (k, c) in product.into_iter().enumerate() {
                out[k] = &out[k] + &c;
            }
        }
        trim(&mut out);
        out
    }
}

/// The singular set of one system.
#[derive(Clone, Debug)]
pub struct SingularSet {
    system: System,
    factors: Vec<Factor>,
    radicands: Vec<(String, Rational, Vec<(usize, u32)>)>,
    fingerprint: String,
}

impl SingularSetDocument {
    /// The fingerprint of the cell definition: the SHA-256 (64 hexadecimal digits) of the
    /// schema, the system fingerprint, the coordinates and the terms of every factor in
    /// order. Counts and radicand roles do not enter.
    pub fn fingerprint(&self) -> String {
        let mut hash = Sha256::new();
        let mut put = |text: &str| {
            hash.update((text.len() as u64).to_le_bytes());
            hash.update(text.as_bytes());
        };
        put(&self.schema);
        put(&self.system);
        put(&self.system_fingerprint);
        put(&self.variables.join(","));
        for factor in &self.factors {
            let terms: Vec<String> = factor
                .terms
                .iter()
                .map(|(c, e)| format!("{c}:{}:{}:{}", e[0], e[1], e[2]))
                .collect();
            put(&terms.join(";"));
        }
        hash.finalize().iter().map(|b| format!("{b:02x}")).collect()
    }

    /// The document as pretty JSON with a final newline (deterministic).
    pub fn to_json(&self) -> Result<String> {
        serde_json::to_string_pretty(self)
            .map(|text| text + "\n")
            .map_err(|e| Error::InvalidInput(format!("singular set: {e}")))
    }
}

fn shipped_text(system: System) -> &'static str {
    match system {
        System::OneLoop => include_str!("../../../../data/qcd/systems/1l-singular.json"),
        System::TwoLoop => include_str!("../../../../data/qcd/systems/2l-singular.json"),
    }
}

impl SingularSet {
    /// The shipped singular set of `system` (parsed once per process).
    pub fn of(system: System) -> Result<&'static SingularSet> {
        static ONE: OnceLock<std::result::Result<SingularSet, String>> = OnceLock::new();
        static TWO: OnceLock<std::result::Result<SingularSet, String>> = OnceLock::new();
        let cell = match system {
            System::OneLoop => &ONE,
            System::TwoLoop => &TWO,
        };
        cell.get_or_init(|| {
            let load = || -> Result<SingularSet> {
                let document: SingularSetDocument = serde_json::from_str(shipped_text(system))
                    .map_err(|e| Error::InvalidInput(format!("singular set of {system}: {e}")))?;
                if document.system != system.name() || document.system_fingerprint != system.fingerprint()? {
                    return Err(Error::InvalidInput(format!(
                        "the shipped singular set of {system} belongs to another system"
                    )));
                }
                SingularSet::from_document(system, &document)
            };
            load().map_err(|e| e.to_string())
        })
        .as_ref()
        .map_err(|e| Error::InvalidInput(e.clone()))
    }

    /// Build a set from a document.
    pub fn from_document(system: System, document: &SingularSetDocument) -> Result<SingularSet> {
        if document.schema != SCHEMA || document.variables != ["pp4", "s", "t"] {
            return Err(Error::InvalidInput(format!("singular set of {system}: schema or coordinates")));
        }
        let factors = document.factors.iter().map(Factor::new).collect::<Result<Vec<_>>>()?;
        if factors.len() > 255 {
            return Err(Error::InvalidInput(format!("singular set of {system}: too many factors")));
        }
        let radicands = document
            .radicands
            .iter()
            .map(|r| {
                let constant: Rational = parse_rational(&r.constant)?;
                if r.factors.iter().any(|(k, m)| *k >= factors.len() || *m == 0) || constant.is_zero() {
                    return Err(Error::InvalidInput(format!("singular set of {system}: radicand {}", r.root)));
                }
                Ok((r.root.clone(), constant, r.factors.clone()))
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(SingularSet {
            system,
            factors,
            radicands,
            fingerprint: document.fingerprint(),
        })
    }

    /// The system.
    pub fn system(&self) -> System {
        self.system
    }

    /// The factors, in cell order.
    pub fn factors(&self) -> &[Factor] {
        &self.factors
    }

    /// Number of factors (the length of a cell).
    pub fn len(&self) -> usize {
        self.factors.len()
    }

    /// Whether the set is empty.
    pub fn is_empty(&self) -> bool {
        self.factors.is_empty()
    }

    /// The fingerprint of the cell definition ([`SingularSetDocument::fingerprint`]).
    pub fn fingerprint(&self) -> &str {
        &self.fingerprint
    }

    /// The first 8 bytes of the fingerprint: the identity of the cell definition in a
    /// bank header.
    pub fn cell_id(&self) -> [u8; 8] {
        let mut out = [0u8; 8];
        for (k, byte) in out.iter_mut().enumerate() {
            *byte = u8::from_str_radix(&self.fingerprint[2 * k..2 * k + 2], 16).expect("hexadecimal");
        }
        out
    }

    /// The cell of the exact point `(pp4, s, t)`: the sign of every factor.
    pub fn signs(&self, point: &[Rational]) -> Vec<i8> {
        let approximate = [point[0].to_f64(), point[1].to_f64(), point[2].to_f64()];
        self.factors.iter().map(|f| f.sign(point, &approximate)).collect()
    }

    /// The cell of a binary64 point, `None` where the rounding cannot decide a sign
    /// (for scans; exact points use [`SingularSet::signs`]).
    pub fn signs_f64(&self, point: &[f64; 3]) -> Option<Vec<i8>> {
        self.factors
            .iter()
            .map(|f| {
                let (value, bound) = f.evaluate_f64(point);
                (value.is_finite() && value.abs() > bound).then_some(if value > 0.0 { 1 } else { -1 })
            })
            .collect()
    }

    /// The factors that vanish at the point.
    pub fn vanishing(&self, point: &[Rational]) -> Vec<usize> {
        self.signs(point)
            .iter()
            .enumerate()
            .filter(|(_, s)| **s == 0)
            .map(|(k, _)| k)
            .collect()
    }

    /// The sign of radicand `n` (zero-based) in a cell.
    pub fn radicand_sign(&self, n: usize, cell: &[i8]) -> i8 {
        let (_, constant, factors) = &self.radicands[n];
        let mut sign = crate::cache::sign(constant);
        for (k, multiplicity) in factors {
            if multiplicity % 2 == 1 {
                sign *= cell[*k];
            } else if cell[*k] == 0 {
                sign = 0;
            }
        }
        sign
    }

    /// The root sheets of the grid's values at a real point, relative to the principal
    /// branch: at a real point off every branch locus the `+i0` sheet is the principal
    /// one, so every entry is `false`. A point on a branch locus is an
    /// [`Error::Kinematics`].
    pub fn physical_sheets(&self, point: &[Rational]) -> Result<Vec<bool>> {
        let cell = self.signs(point);
        for (n, (root, _, _)) in self.radicands.iter().enumerate() {
            if self.radicand_sign(n, &cell) == 0 {
                return Err(Error::Kinematics(format!("the point is a branch point of {root}")));
            }
        }
        Ok(vec![false; self.radicands.len()])
    }

    /// Check the straight segment from `a` to `b` exactly: no factor may vanish at either
    /// end or anywhere on the segment. Milliseconds; no symbolic work.
    pub fn check_segment(&self, a: &[Rational], b: &[Rational]) -> std::result::Result<(), Obstruction> {
        let mut crossings = Vec::new();
        for (k, factor) in self.factors.iter().enumerate() {
            if let Some(kind) = segment_crossing(factor, a, b) {
                crossings.push(Crossing {
                    factor: k,
                    text: factor.text.clone(),
                    kind,
                });
            }
        }
        if crossings.is_empty() {
            Ok(())
        } else {
            Err(Obstruction { crossings })
        }
    }

    /// Check a path of straight segments through `points` (at least two).
    pub fn check_path(&self, points: &[[Rational; 3]]) -> std::result::Result<(), Obstruction> {
        for pair in points.windows(2) {
            self.check_segment(&pair[0], &pair[1])?;
        }
        Ok(())
    }
}

fn parse_rational(text: &str) -> Result<Rational> {
    let bad = || Error::InvalidInput(format!("'{text}' is not a rational number"));
    let (n, d) = text.split_once('/').unwrap_or((text, "1"));
    let n: symbolica::domains::integer::Integer = n.trim().parse().map_err(|_| bad())?;
    let d: symbolica::domains::integer::Integer = d.trim().parse().map_err(|_| bad())?;
    if d.is_zero() {
        return Err(bad());
    }
    Ok(&Rational::from(n) / &Rational::from(d))
}

/// How a factor meets a segment.
#[derive(Clone, Debug, PartialEq)]
pub enum CrossingKind {
    /// The factor vanishes on the whole segment.
    Contains,
    /// It vanishes at the start.
    AtStart,
    /// It vanishes at the end.
    AtEnd,
    /// It vanishes inside, `roots` times (distinct real roots), the first near `lambda`.
    Inside {
        /// Number of distinct roots in `0 < lambda < 1`.
        roots: usize,
        /// The first root, to about four digits.
        lambda: f64,
    },
}

/// One factor that a segment meets.
#[derive(Clone, Debug, PartialEq)]
pub struct Crossing {
    /// Index of the factor in the set.
    pub factor: usize,
    /// The factor as text.
    pub text: String,
    /// How it meets the segment.
    pub kind: CrossingKind,
}

/// Why a straight segment is not admitted.
#[derive(Clone, Debug, PartialEq)]
pub struct Obstruction {
    /// The factors that the segment meets.
    pub crossings: Vec<Crossing>,
}

impl fmt::Display for Obstruction {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let parts: Vec<String> = self
            .crossings
            .iter()
            .map(|c| match &c.kind {
                CrossingKind::Contains => format!("lies on {} = 0", c.text),
                CrossingKind::AtStart => format!("starts on {} = 0", c.text),
                CrossingKind::AtEnd => format!("ends on {} = 0", c.text),
                CrossingKind::Inside { roots, lambda } => {
                    format!("crosses {} = 0 at lambda = {lambda:.4}{}", c.text, if *roots > 1 {
                        format!(" ({roots} roots)")
                    } else {
                        String::new()
                    })
                }
            })
            .collect();
        write!(f, "the straight segment {}", parts.join(", "))
    }
}

impl From<Obstruction> for Error {
    fn from(obstruction: Obstruction) -> Error {
        Error::Kinematics(format!("{obstruction}: it meets the singular set of the system"))
    }
}

fn multiply(a: &[Rational], b: &[Rational]) -> Vec<Rational> {
    let mut out = vec![Rational::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        if x.is_zero() {
            continue;
        }
        for (j, y) in b.iter().enumerate() {
            if !y.is_zero() {
                out[i + j] = &out[i + j] + &(x * y);
            }
        }
    }
    out
}

fn trim(p: &mut Vec<Rational>) {
    while p.len() > 1 && p.last().is_some_and(Rational::is_zero) {
        p.pop();
    }
}

fn is_zero_polynomial(p: &[Rational]) -> bool {
    p.iter().all(Rational::is_zero)
}

fn evaluate_univariate(p: &[Rational], x: &Rational) -> Rational {
    let mut value = Rational::zero();
    for c in p.iter().rev() {
        value = &(&value * x) + c;
    }
    value
}

/// The remainder of `a` divided by `b` (`b` non-zero).
fn remainder(a: &[Rational], b: &[Rational]) -> Vec<Rational> {
    let mut r = a.to_vec();
    let db = b.len() - 1;
    let lead = b.last().expect("non-empty").clone();
    while r.len() > db && !is_zero_polynomial(&r) {
        let dr = r.len() - 1;
        let q = r.last().expect("non-empty") / &lead;
        for (k, c) in b.iter().enumerate() {
            r[dr - db + k] = &r[dr - db + k] - &(&q * c);
        }
        r.pop();
        trim(&mut r);
        if r.len() - 1 < db {
            break;
        }
    }
    trim(&mut r);
    r
}

/// Scale by `1/|leading coefficient|` (signs unchanged, smaller numbers).
fn normalise(mut p: Vec<Rational>) -> Vec<Rational> {
    if let Some(lead) = p.iter().rev().find(|c| !c.is_zero()).map(|c| c.abs()) {
        for c in &mut p {
            *c = &*c / &lead;
        }
    }
    p
}

/// The Sturm sequence of `p` (degree >= 1).
fn sturm_sequence(p: &[Rational]) -> Vec<Vec<Rational>> {
    let derivative: Vec<Rational> = p
        .iter()
        .enumerate()
        .skip(1)
        .map(|(k, c)| c * &Rational::from(k as i64))
        .collect();
    let mut sequence = vec![normalise(p.to_vec()), normalise(derivative)];
    loop {
        let n = sequence.len();
        if sequence[n - 1].len() <= 1 {
            break;
        }
        let r = remainder(&sequence[n - 2], &sequence[n - 1]);
        if is_zero_polynomial(&r) {
            break;
        }
        sequence.push(normalise(r.into_iter().map(|c| -c).collect()));
    }
    sequence
}

fn sign_variations(sequence: &[Vec<Rational>], x: &Rational) -> usize {
    let mut last = 0i8;
    let mut count = 0;
    for p in sequence {
        let s = crate::cache::sign(&evaluate_univariate(p, x));
        if s != 0 {
            if last != 0 && s != last {
                count += 1;
            }
            last = s;
        }
    }
    count
}

/// Distinct real roots of `p` in `lo < x <= hi`, for `p(lo) != 0` and `p(hi) != 0`.
fn roots_between(sequence: &[Vec<Rational>], lo: &Rational, hi: &Rational) -> usize {
    sign_variations(sequence, lo).saturating_sub(sign_variations(sequence, hi))
}

fn segment_crossing(factor: &Factor, a: &[Rational], b: &[Rational]) -> Option<CrossingKind> {
    let p = factor.restrict(a, b);
    if is_zero_polynomial(&p) {
        return Some(CrossingKind::Contains);
    }
    let zero = Rational::zero();
    let one = Rational::one();
    if evaluate_univariate(&p, &zero).is_zero() {
        return Some(CrossingKind::AtStart);
    }
    if evaluate_univariate(&p, &one).is_zero() {
        return Some(CrossingKind::AtEnd);
    }
    if p.len() <= 1 {
        return None;
    }
    let sequence = sturm_sequence(&p);
    let roots = roots_between(&sequence, &zero, &one);
    if roots == 0 {
        return None;
    }
    // Locate the first root by bisection on the Sturm count.
    let (mut lo, mut hi) = (zero, one);
    let half = Rational::from((1, 2));
    for _ in 0..14 {
        let mid = &(&lo + &hi) * &half;
        if evaluate_univariate(&p, &mid).is_zero() {
            lo = mid.clone();
            hi = mid;
            break;
        }
        if roots_between(&sequence, &lo, &mid) > 0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    Some(CrossingKind::Inside {
        roots,
        lambda: ((&lo + &hi) * &half).to_f64(),
    })
}

/// A source for a transport to a target: the record, and the path of straight segments
/// from it (waypoints, then the target).
#[derive(Clone, Debug)]
pub struct SourcePlan {
    /// Index of the source record in the bank.
    pub source: usize,
    /// The point of the source record.
    pub start: [Rational; 3],
    /// The points after the source: waypoints, then the target.
    pub path: Vec<[Rational; 3]>,
    /// Log-scaled distance from the source to the target.
    pub distance: f64,
}

/// How far [`select_source`] searches.
#[derive(Clone, Copy, Debug)]
pub struct SourceSearch {
    /// Same-cell candidates whose straight segment is tested, nearest first.
    pub direct: usize,
    /// Same-cell candidates for which two-segment paths are tried.
    pub detour: usize,
}

impl Default for SourceSearch {
    fn default() -> Self {
        SourceSearch {
            direct: 256,
            detour: 32,
        }
    }
}

fn as_point(values: &[Rational]) -> [Rational; 3] {
    [values[0].clone(), values[1].clone(), values[2].clone()]
}

/// The waypoints tried between `source` and `target` (same `pp4`): the energy of one end
/// with the angle `z = -t/(s - pp4)` of the other, and the `s` of one end with the `t` of
/// the other.
fn waypoints(source: &[Rational; 3], target: &[Rational; 3]) -> Vec<[Rational; 3]> {
    let pp4 = &target[0];
    let mut out = Vec::new();
    let z = |p: &[Rational; 3]| -> Option<Rational> {
        let d = &p[1] - pp4;
        (!d.is_zero()).then(|| -(&p[2] / &d))
    };
    if let (Some(z_source), Some(z_target)) = (z(source), z(target)) {
        // Along the energy at the source's angle, then along the angle.
        out.push([pp4.clone(), target[1].clone(), -(&z_source * &(&target[1] - pp4))]);
        // Along the angle at the source's energy, then along the energy.
        out.push([pp4.clone(), source[1].clone(), -(&z_target * &(&source[1] - pp4))]);
    }
    out.push([pp4.clone(), target[1].clone(), source[2].clone()]);
    out.push([pp4.clone(), source[1].clone(), target[2].clone()]);
    out
}

/// Choose the transport source for `target` in `bank` (see the module documentation):
/// the nearest record of the target's cell whose straight segment passes
/// [`SingularSet::check_segment`]; otherwise a two-segment path through a waypoint of
/// the same cell; otherwise an [`Error::Cache`] that names the loci between the target
/// and the nearest records (reaching the target then needs a path through complex
/// kinematics). A target on the singular set is an [`Error::Kinematics`].
///
/// The two-segment branch is a safeguard: in the grid's physical range, at a fixed mass
/// ratio, the loci between the cells are lines, the cells are convex and a record of the
/// target's cell always has a straight segment; it is taken where a curved locus (outside
/// the physical region) separates a record from the target within one cell.
pub fn select_source(
    bank: &BankFile,
    set: &SingularSet,
    target: &[Rational; 3],
    search: SourceSearch,
) -> Result<SourcePlan> {
    if bank.layout.cell_polynomials != set.len() || bank.layout.cell_set != set.cell_id() {
        return Err(Error::Cache(format!(
            "the bank's cells are not those of the singular set of {}",
            set.system()
        )));
    }
    let cell = set.signs(target);
    let on: Vec<&str> = cell
        .iter()
        .enumerate()
        .filter(|(_, s)| **s == 0)
        .map(|(k, _)| set.factors[k].text())
        .collect();
    if !on.is_empty() {
        return Err(Error::Kinematics(format!(
            "the target lies on the singular set of {}: {} = 0",
            set.system(),
            on.join(" = 0, ")
        )));
    }
    let candidates = bank.candidates(target, Some(&cell));
    for (index, distance) in candidates.iter().take(search.direct) {
        let start = as_point(&bank.index[*index].head.point);
        if set.check_segment(&start, target).is_ok() {
            return Ok(SourcePlan {
                source: *index,
                start,
                path: vec![target.clone()],
                distance: *distance,
            });
        }
    }
    for (index, distance) in candidates.iter().take(search.detour) {
        let start = as_point(&bank.index[*index].head.point);
        for waypoint in waypoints(&start, target) {
            if set.signs(&waypoint) != cell {
                continue;
            }
            if set.check_segment(&start, &waypoint).is_ok() && set.check_segment(&waypoint, target).is_ok() {
                return Ok(SourcePlan {
                    source: *index,
                    start,
                    path: vec![waypoint, target.clone()],
                    distance: *distance,
                });
            }
        }
    }
    if !candidates.is_empty() {
        return Err(Error::Cache(format!(
            "no record of the {} bank in the target's cell reaches it by one or two straight \
             segments ({} candidates tried); reaching it needs a longer real path or one through \
             complex kinematics, which the transports do not provide",
            set.system(),
            candidates.len().min(search.direct)
        )));
    }
    // No record in the target's cell: among the nearest records, the one whose cell
    // differs from the target's in the fewest signs names the loci in between.
    let nearest = bank.candidates(target, None);
    let mut best: Option<(usize, Vec<usize>)> = None;
    for (index, _) in nearest.iter().take(64) {
        let other = set.signs(&bank.index[*index].head.point);
        let differing: Vec<usize> = (0..cell.len()).filter(|&k| cell[k] != other[k]).collect();
        if best.as_ref().is_none_or(|(_, d)| differing.len() < d.len()) {
            best = Some((*index, differing));
        }
    }
    let Some((index, differing)) = best else {
        return Err(Error::Cache(format!("the {} bank has no record at this mass ratio", set.system())));
    };
    let point = &bank.index[index].head.point;
    let loci: Vec<String> = differing.iter().map(|k| format!("{} = 0", set.factors[*k].text())).collect();
    Err(Error::Cache(format!(
        "no record of the {} bank lies in the cell of the target (s, t) = ({:.6}, {:.6}) m^2; the \
         nearby record closest in cell, at (s, t) = ({:.6}, {:.6}) m^2, is on the other side of {}. \
         Reaching the target needs a path around these loci through complex kinematics (a \
         prescribed +i0 contour), which the transports do not provide",
        set.system(),
        target[1].to_f64(),
        target[2].to_f64(),
        point[1].to_f64(),
        point[2].to_f64(),
        loci.join(", ")
    )))
}

/// The number of bank records per cell, and which factors vary over the bank.
#[derive(Clone, Debug, Serialize)]
pub struct CellCensus {
    /// The factors whose sign is not the same at every record: `(index, text)`.
    pub varying: Vec<(usize, String)>,
    /// Per cell: the signs of the varying factors (`+`, `-`), the number of records, and
    /// the range of `sqrt(s)` (GeV) and `z` of its records.
    pub cells: Vec<CellCount>,
}

/// One cell of a [`CellCensus`].
#[derive(Clone, Debug, Serialize)]
pub struct CellCount {
    /// Signs of the varying factors, in the order of [`CellCensus::varying`].
    pub signs: String,
    /// Records in the cell.
    pub records: usize,
    /// `sqrt(s)` range of the records in GeV.
    pub sqrt_s_gev: (f64, f64),
    /// `z = -t/(s - pp4)` range of the records.
    pub z: (f64, f64),
}

fn sign_char(s: i8) -> char {
    match s {
        1 => '+',
        -1 => '-',
        _ => '0',
    }
}

/// Count the records of a bank per cell, from the cells stored in its index.
/// `mass_squared` converts `s` to GeV^2.
pub fn census(bank: &BankFile, mass_squared: &Rational) -> CellCensus {
    let cells: Vec<Vec<i8>> = bank.index.iter().map(|e| e.head.cell_signs(&bank.layout)).collect();
    let n = bank.layout.cell_polynomials;
    let varying: Vec<usize> = (0..n)
        .filter(|&k| cells.iter().any(|c| c[k] != cells[0][k]))
        .collect();
    let mut groups: BTreeMap<String, (usize, (f64, f64), (f64, f64))> = BTreeMap::new();
    let m2 = mass_squared.to_f64();
    for (entry, cell) in bank.index.iter().zip(&cells) {
        let key: String = varying.iter().map(|&k| sign_char(cell[k])).collect();
        let point = &entry.head.point;
        let sqrt_s = (point[1].to_f64() * m2).sqrt();
        let z = -(point[2].to_f64() / (point[1].to_f64() - point[0].to_f64()));
        let slot = groups
            .entry(key)
            .or_insert((0, (f64::INFINITY, 0.0), (f64::INFINITY, f64::NEG_INFINITY)));
        slot.0 += 1;
        slot.1 = (slot.1.0.min(sqrt_s), slot.1.1.max(sqrt_s));
        slot.2 = (slot.2.0.min(z), slot.2.1.max(z));
    }
    let set = System::parse(&bank.layout.name).ok().and_then(|s| SingularSet::of(s).ok());
    CellCensus {
        varying: varying
            .iter()
            .map(|&k| (k, set.map_or_else(String::new, |s| s.factors[k].text().to_owned())))
            .collect(),
        cells: groups
            .into_iter()
            .map(|(signs, (records, sqrt_s_gev, z))| CellCount {
                signs,
                records,
                sqrt_s_gev,
                z,
            })
            .collect(),
    }
}

/// The cells met by a fine binary64 scan of the physical region that hold no record of
/// the census (cells a transport can reach only through complex kinematics), with the
/// range of the scan points in each. `pp4` and `mass_squared` give the mass; the scan
/// covers `sqrt(s)` in `range_gev` on a logarithmic grid of `energies` lines and
/// `0 < z < 1` with `angles` lines (`z = (j + 1/2)/angles`).
pub fn empty_cells(
    set: &SingularSet,
    census: &CellCensus,
    pp4: f64,
    mass_squared: f64,
    range_gev: (f64, f64),
    energies: usize,
    angles: usize,
) -> Vec<CellCount> {
    let known: HashSet<&str> = census.cells.iter().map(|c| c.signs.as_str()).collect();
    let varying: Vec<usize> = census.varying.iter().map(|(k, _)| *k).collect();
    let mut found: BTreeMap<String, (usize, (f64, f64), (f64, f64))> = BTreeMap::new();
    let mut constant: Option<Vec<i8>> = None;
    let (lo, hi) = (range_gev.0.ln(), range_gev.1.ln());
    for i in 0..energies {
        let sqrt_s = (lo + (hi - lo) * i as f64 / (energies.max(2) - 1) as f64).exp();
        let s = sqrt_s * sqrt_s / mass_squared;
        for j in 0..angles {
            let z = (j as f64 + 0.5) / angles as f64;
            let t = -z * (s - pp4);
            let Some(cell) = set.signs_f64(&[pp4, s, t]) else { continue };
            // Factors that do not vary over the bank must keep their value too.
            let reference = constant.get_or_insert_with(|| cell.clone());
            let other_changed = (0..cell.len()).any(|k| !varying.contains(&k) && cell[k] != reference[k]);
            let key: String = varying.iter().map(|&k| sign_char(cell[k])).collect();
            if !other_changed && known.contains(key.as_str()) {
                continue;
            }
            let key = if other_changed {
                format!("{key} (and {})", (0..cell.len())
                    .filter(|k| !varying.contains(k) && cell[*k] != reference[*k])
                    .map(|k| set.factors[k].text().to_owned())
                    .collect::<Vec<_>>()
                    .join(", "))
            } else {
                key
            };
            let slot = found
                .entry(key)
                .or_insert((0, (f64::INFINITY, 0.0), (f64::INFINITY, f64::NEG_INFINITY)));
            slot.0 += 1;
            slot.1 = (slot.1.0.min(sqrt_s), slot.1.1.max(sqrt_s));
            slot.2 = (slot.2.0.min(z), slot.2.1.max(z));
        }
    }
    found
        .into_iter()
        .map(|(signs, (records, sqrt_s_gev, z))| CellCount {
            signs,
            records,
            sqrt_s_gev,
            z,
        })
        .collect()
}

// ---------------------------------------------------------------------------------------
// Derivation from the system (Symbolica).

/// Collect the bases of the negative powers in `view`.
fn negative_power_bases(view: AtomView<'_>, out: &mut HashSet<Atom>) {
    match view {
        AtomView::Pow(p) => {
            let (base, exponent) = p.get_base_exp();
            if let AtomView::Num(n) = exponent
                && let Coefficient::Complex(c) = n.get_coeff_view().to_owned()
                && c.im.is_zero()
                && c.re.is_negative()
            {
                out.insert(base.to_owned());
            }
            negative_power_bases(base, out);
            negative_power_bases(exponent, out);
        }
        AtomView::Mul(m) => {
            for x in m.iter() {
                negative_power_bases(x, out);
            }
        }
        AtomView::Add(a) => {
            for x in a.iter() {
                negative_power_bases(x, out);
            }
        }
        AtomView::Fun(f) => {
            for x in f.iter() {
                negative_power_bases(x, out);
            }
        }
        _ => {}
    }
}

type Terms = Vec<(Rational, [u32; 3])>;

/// The canonical terms of an integer polynomial in `pp4, s, t`: decreasing lexicographic
/// powers, primitive, first coefficient positive. Returns the terms and the factor `c`
/// with `polynomial = c * canonical`.
fn canonical_terms(
    polynomial: &MultivariatePolynomial<IntegerRing, u16>,
    coordinates: &[Symbol],
) -> Result<(Terms, Rational)> {
    let slots: Vec<usize> = polynomial
        .get_vars_ref()
        .iter()
        .map(|variable| match variable {
            PolyVariable::Symbol(symbol) => coordinates.iter().position(|c| c == symbol).ok_or_else(|| {
                Error::Unsupported(format!(
                    "a singular factor depends on {} (roots in denominators are not supported)",
                    Atom::var(*symbol)
                ))
            }),
            _ => Err(Error::Unsupported("a singular factor in a non-symbol variable".into())),
        })
        .collect::<Result<_>>()?;
    let mut terms: Terms = Vec::new();
    for monomial in polynomial.into_iter() {
        let mut exponents = [0u32; 3];
        for (slot, &e) in slots.iter().zip(monomial.exponents) {
            if e > 0 {
                exponents[*slot] += u32::from(e);
            }
        }
        terms.push((Rational::from(monomial.coefficient.clone()), exponents));
    }
    terms.sort_by(|a, b| b.1.cmp(&a.1));
    let mut gcd = symbolica::domains::integer::Integer::zero();
    for (c, _) in &terms {
        gcd = symbolica::domains::integer::Integer::gcd(&gcd, &c.numerator());
    }
    let mut scale = Rational::from(gcd);
    if terms.first().is_some_and(|t| t.0.is_negative()) {
        scale = -scale;
    }
    for term in &mut terms {
        term.0 = &term.0 / &scale;
    }
    Ok((terms, scale))
}

fn terms_text(terms: &Terms) -> String {
    let names = ["pp4", "s", "t"];
    let mut out = String::new();
    for (k, (c, e)) in terms.iter().enumerate() {
        let negative = c.is_negative();
        let magnitude = c.abs();
        let mut monomial = Vec::new();
        for (name, &p) in names.iter().zip(e) {
            match p {
                0 => {}
                1 => monomial.push((*name).to_owned()),
                _ => monomial.push(format!("{name}^{p}")),
            }
        }
        let body = if monomial.is_empty() {
            magnitude.to_string()
        } else if magnitude.is_one() {
            monomial.join("*")
        } else {
            format!("{magnitude}*{}", monomial.join("*"))
        };
        if k == 0 {
            out.push_str(&if negative { format!("-{body}") } else { body });
        } else {
            out.push_str(if negative { " - " } else { " + " });
            out.push_str(&body);
        }
    }
    out
}

fn terms_key(terms: &Terms) -> Vec<(String, [u32; 3])> {
    terms.iter().map(|(c, e)| (c.to_string(), *e)).collect()
}

/// The irreducible factors (canonical) of a polynomial or rational function with their
/// multiplicities, and the constant left over.
fn factorise(atom: &Atom, coordinates: &[Symbol]) -> Result<(Vec<(Terms, u32)>, Rational)> {
    let fraction: RationalPolynomial<IntegerRing, u16> = atom
        .try_to_rational_polynomial(&Q, &Z, coordinates.to_vec())
        .map_err(|e| Error::Unsupported(format!("{atom} is not rational: {e}")))?;
    let mut out = Vec::new();
    let mut constant = Rational::one();
    for (part, sign) in [(&fraction.numerator, 1i32), (&fraction.denominator, -1i32)] {
        for (factor, multiplicity) in part.factor() {
            if factor.is_constant() {
                let value = Rational::from(factor.lcoeff());
                for _ in 0..multiplicity {
                    constant = if sign > 0 { &constant * &value } else { &constant / &value };
                }
                continue;
            }
            let (terms, scale) = canonical_terms(&factor, coordinates)?;
            for _ in 0..multiplicity {
                constant = if sign > 0 { &constant * &scale } else { &constant / &scale };
            }
            out.push((terms, multiplicity as u32));
        }
    }
    Ok((out, constant))
}

/// Derive the singular set of a parsed system (Symbolica; seconds for the two-loop
/// system). The result is in the canonical order and is what the shipped document holds.
pub fn derive(system: &ParsedSystem) -> Result<SingularSetDocument> {
    crate::symbolic_guard::enter("deriving the singular set of a QCD system")?;
    let coordinates = system.variables.clone();
    let root_symbols: HashSet<Symbol> = system.roots.iter().map(|r| r.symbol).collect();
    // Factor keys per base, and the bases of every entry.
    let mut factors_of_base: HashMap<Atom, Vec<Vec<(String, [u32; 3])>>> = HashMap::new();
    let mut all: BTreeMap<Vec<(String, [u32; 3])>, (Terms, usize, BTreeSet<String>)> = BTreeMap::new();
    for orders in &system.entries {
        for entries in orders {
            for (_, _, value) in entries {
                let mut bases = HashSet::new();
                negative_power_bases(value.as_view(), &mut bases);
                let mut keys: BTreeSet<Vec<(String, [u32; 3])>> = BTreeSet::new();
                for base in bases {
                    if let AtomView::Var(v) = base.as_view()
                        && root_symbols.contains(&v.get_symbol())
                    {
                        continue;
                    }
                    if !factors_of_base.contains_key(&base) {
                        let (factors, _) = factorise(&base, &coordinates)?;
                        let mut list = Vec::new();
                        for (terms, _) in factors {
                            let key = terms_key(&terms);
                            all.entry(key.clone()).or_insert((terms, 0, BTreeSet::new()));
                            list.push(key);
                        }
                        factors_of_base.insert(base.clone(), list);
                    }
                    keys.extend(factors_of_base[&base].iter().cloned());
                }
                for key in keys {
                    all.get_mut(&key).expect("registered").1 += 1;
                }
            }
        }
    }
    let mut radicand_factors = Vec::new();
    for root in &system.roots {
        let (factors, constant) = factorise(&root.radicand, &coordinates)?;
        let name = Atom::var(root.symbol).to_string();
        let name = name.rsplit("::").next().unwrap_or(&name).to_owned();
        let mut list = Vec::new();
        for (terms, multiplicity) in factors {
            let key = terms_key(&terms);
            all.entry(key.clone())
                .or_insert((terms, 0, BTreeSet::new()))
                .2
                .insert(name.clone());
            list.push((key, multiplicity));
        }
        radicand_factors.push((name, constant, list));
    }
    // Canonical order: total degree, number of terms, then the terms.
    let mut entries: Vec<(Terms, usize, BTreeSet<String>)> = all.into_values().collect();
    entries.sort_by(|a, b| {
        let degree = |t: &Terms| t.iter().map(|(_, e)| e.iter().sum::<u32>()).max().unwrap_or(0);
        degree(&a.0)
            .cmp(&degree(&b.0))
            .then(a.0.len().cmp(&b.0.len()))
            .then_with(|| {
                let ka: Vec<([u32; 3], Rational)> = a.0.iter().map(|(c, e)| (*e, c.clone())).collect();
                let kb: Vec<([u32; 3], Rational)> = b.0.iter().map(|(c, e)| (*e, c.clone())).collect();
                for (x, y) in ka.iter().zip(&kb) {
                    let o = y.0.cmp(&x.0).then(x.1.partial_cmp(&y.1).unwrap_or(std::cmp::Ordering::Equal));
                    if o != std::cmp::Ordering::Equal {
                        return o;
                    }
                }
                std::cmp::Ordering::Equal
            })
    });
    let index: HashMap<Vec<(String, [u32; 3])>, usize> =
        entries.iter().enumerate().map(|(k, e)| (terms_key(&e.0), k)).collect();
    let sort_roots = |names: &BTreeSet<String>| -> Vec<String> {
        let mut v: Vec<String> = names.iter().cloned().collect();
        v.sort_by_key(|n| n.trim_start_matches('r').parse::<u32>().unwrap_or(u32::MAX));
        v
    };
    let factors: Vec<FactorEntry> = entries
        .iter()
        .map(|(terms, count, roots)| FactorEntry {
            polynomial: terms_text(terms),
            terms: terms_key(terms),
            denominator_entries: *count,
            radicand_of: sort_roots(roots),
        })
        .collect();
    let radicands = radicand_factors
        .into_iter()
        .map(|(root, constant, list)| RadicandEntry {
            root,
            constant: constant.to_string(),
            factors: list.into_iter().map(|(key, m)| (index[&key], m)).collect(),
        })
        .collect();
    Ok(SingularSetDocument {
        schema: SCHEMA.to_owned(),
        system: system.system.name().to_owned(),
        system_fingerprint: system.system.fingerprint()?.to_owned(),
        description: DESCRIPTION.to_owned(),
        variables: vec!["pp4".into(), "s".into(), "t".into()],
        factors,
        radicands,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::masters::banks::Mass;
    use crate::masters::release::grid_point;

    fn r(n: i64, d: i64) -> Rational {
        Rational::from((n, d))
    }

    fn find(set: &SingularSet, text: &str) -> usize {
        set.factors()
            .iter()
            .position(|f| f.text() == text)
            .unwrap_or_else(|| panic!("{text} is not a factor of {}", set.system()))
    }

    #[test]
    fn shipped_sets_have_the_expected_size_and_contain_the_known_loci() {
        let one = SingularSet::of(System::OneLoop).unwrap();
        let two = SingularSet::of(System::TwoLoop).unwrap();
        assert_eq!(one.len(), 14);
        assert_eq!(two.len(), 56);
        assert_eq!(two.factors().iter().filter(|f| f.denominator_entries() > 0).count(), 50);
        assert_eq!(one.factors().iter().filter(|f| f.denominator_entries() > 0).count(), 13);
        for set in [one, two] {
            find(set, "s - 4");
            find(set, "t");
        }
        // The loci of the review: t = u, and (s - mH^2)^2 (1 - 6z + 6z^2) = 0.
        find(two, "pp4 - s - 2*t");
        find(two, "pp4^2 - 2*pp4*s - 6*pp4*t + s^2 + 6*s*t + 6*t^2");
        find(two, "pp4^2 - pp4*t + t");
        find(two, "pp4*s + pp4*t + pp4 - s - t");
        assert_ne!(one.fingerprint(), two.fingerprint());
    }

    #[test]
    fn radicand_signs_follow_from_the_cell() {
        let set = SingularSet::of(System::TwoLoop).unwrap();
        // r3 = sqrt(t): t < 0 in the physical region.
        let point = grid_point(Mass::Top, 999, 6);
        let cell = set.signs(&point);
        assert_eq!(set.radicand_sign(2, &cell), -1);
        assert_eq!(set.radicand_sign(1, &cell), 1);
        assert_eq!(set.physical_sheets(&point).unwrap(), vec![false; 35]);
        let mut branch = point.clone();
        branch[2] = Rational::zero();
        assert!(matches!(set.physical_sheets(&branch), Err(Error::Kinematics(_))));
    }

    #[test]
    fn segments_across_the_two_loop_loci_are_refused() {
        let set = SingularSet::of(System::TwoLoop).unwrap();
        for mass in Mass::ALL {
            // The review's pair: sqrt(s) = 2001 GeV, m = 10 -> 11 crosses t = u (z = 1/2).
            let a = grid_point(mass, 2001, 10);
            let b = grid_point(mass, 2001, 11);
            let obstruction = set.check_segment(&a, &b).unwrap_err();
            let k = find(set, "pp4 - s - 2*t");
            assert!(obstruction.crossings.iter().any(|c| c.factor == k
                && matches!(c.kind, CrossingKind::Inside { roots: 1, lambda } if (lambda - 0.5).abs() < 1e-3)));
            assert_ne!(set.signs(&a), set.signs(&b));
            // The two lines z = (3 -+ sqrt 3)/6 of (s - mH^2)^2 (1 - 6z + 6z^2).
            let quadric = find(set, "pp4^2 - 2*pp4*s - 6*pp4*t + s^2 + 6*s*t + 6*t^2");
            for (m, n) in [(4, 5), (16, 17)] {
                let a = grid_point(mass, 2001, m);
                let b = grid_point(mass, 2001, n);
                let obstruction = set.check_segment(&a, &b).unwrap_err();
                assert!(obstruction.crossings.iter().any(|c| c.factor == quadric), "{m} -> {n}");
                assert_ne!(set.signs(&a)[quadric], set.signs(&b)[quadric]);
            }
            // A segment from m = 4 to m = 17 crosses that quadric twice: equal signs at the
            // ends, two roots inside.
            let a = grid_point(mass, 2001, 4);
            let b = grid_point(mass, 2001, 17);
            assert_eq!(set.signs(&a)[quadric], set.signs(&b)[quadric]);
            let obstruction = set.check_segment(&a, &b).unwrap_err();
            assert!(obstruction.crossings.iter().any(
                |c| c.factor == quadric && matches!(c.kind, CrossingKind::Inside { roots: 2, .. })
            ));
            // Neighbours on one side pass, in energy and in angle.
            assert!(set.check_segment(&grid_point(mass, 2001, 11), &grid_point(mass, 2004, 11)).is_ok());
            assert!(set.check_segment(&grid_point(mass, 2001, 6), &grid_point(mass, 2001, 7)).is_ok());
            assert!(set.check_segment(&grid_point(mass, 999, 6), &grid_point(mass, 1002, 6)).is_ok());
        }
        // The one-loop system has no locus at z = 1/2.
        let one = SingularSet::of(System::OneLoop).unwrap();
        assert!(one.check_segment(&grid_point(Mass::Top, 2001, 10), &grid_point(Mass::Top, 2001, 11)).is_ok());
    }

    #[test]
    fn threshold_and_endpoints() {
        let set = SingularSet::of(System::OneLoop).unwrap();
        // s = 4 m^2 lies between sqrt(s) = 345 and 348 GeV for the top quark.
        let below = grid_point(Mass::Top, 345, 6);
        let above = grid_point(Mass::Top, 348, 6);
        let error = set.check_segment(&below, &above).unwrap_err();
        assert_eq!(error.crossings.len(), 1);
        assert_eq!(error.crossings[0].text, "s - 4");
        // A segment that ends on the threshold.
        let on = [Mass::Top.pp4(), r(4, 1), r(-1, 1)];
        let error = set.check_segment(&below, &on).unwrap_err();
        assert!(error.crossings.iter().any(|c| c.kind == CrossingKind::AtEnd));
        let error = set.check_segment(&on, &below).unwrap_err();
        assert!(error.crossings.iter().any(|c| c.kind == CrossingKind::AtStart));
        // A segment inside the locus t = 0.
        let a = [Mass::Top.pp4(), r(5, 1), Rational::zero()];
        let b = [Mass::Top.pp4(), r(6, 1), Rational::zero()];
        let error = set.check_segment(&a, &b).unwrap_err();
        assert!(error.crossings.iter().any(|c| c.kind == CrossingKind::Contains));
        assert!(error.to_string().contains("lies on t = 0"));
    }

    #[test]
    fn sturm_counts_distinct_roots() {
        // (x - 1/3)^2 (x - 1/2) (x - 2): two distinct roots in (0, 1), a double one.
        let p = multiply(
            &multiply(&multiply(&[r(-1, 3), r(1, 1)], &[r(-1, 3), r(1, 1)]), &[r(-1, 2), r(1, 1)]),
            &[r(-2, 1), r(1, 1)],
        );
        let sequence = sturm_sequence(&p);
        assert_eq!(roots_between(&sequence, &Rational::zero(), &Rational::one()), 2);
        assert_eq!(roots_between(&sequence, &r(1, 4), &r(2, 5)), 1);
        // x^2 + 1: none.
        let q = [r(1, 1), r(0, 1), r(1, 1)];
        assert_eq!(roots_between(&sturm_sequence(&q), &r(-5, 1), &r(5, 1)), 0);
    }

    #[test]
    fn restriction_matches_evaluation() {
        let set = SingularSet::of(System::TwoLoop).unwrap();
        let a = grid_point(Mass::Bottom, 501, 3);
        let b = grid_point(Mass::Bottom, 30099, 19);
        let lambda = r(3, 7);
        let x: Vec<Rational> = (0..3).map(|v| &a[v] + &(&lambda * &(&b[v] - &a[v]))).collect();
        for factor in set.factors() {
            let p = factor.restrict(&a, &b);
            assert_eq!(evaluate_univariate(&p, &lambda), factor.evaluate(&x), "{}", factor.text());
            assert_eq!(evaluate_univariate(&p, &Rational::zero()), factor.evaluate(&a));
        }
    }

    #[test]
    fn one_loop_set_is_derived_from_the_system() {
        crate::masters::test_support::symbolic(|| {
            let parsed = ParsedSystem::load(System::OneLoop, "pp_hj_qcd_singular_test_1l").unwrap();
            let derived = derive(&parsed).unwrap();
            let shipped: SingularSetDocument = serde_json::from_str(shipped_text(System::OneLoop)).unwrap();
            assert_eq!(derived, shipped);
            assert_eq!(derived.to_json().unwrap(), shipped_text(System::OneLoop));
        });
    }

    /// About 3 s in a release build (parsing the two-loop system).
    #[test]
    fn two_loop_set_is_derived_from_the_system() {
        crate::masters::test_support::symbolic(|| {
            let parsed = ParsedSystem::load(System::TwoLoop, "pp_hj_qcd_singular_test_2l").unwrap();
            let derived = derive(&parsed).unwrap();
            assert_eq!(derived.to_json().unwrap(), shipped_text(System::TwoLoop));
        });
    }
}
