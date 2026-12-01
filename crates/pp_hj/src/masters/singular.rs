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
//! cell (at the energy of one end and the angle of the other). If there is no record in
//! the target's cell at all, the target can be reached only along a path through complex
//! kinematics, and [`select_source`] plans one ([`complex_path`], below); where none can be
//! planned, the error names the loci that separate the target from the nearest records.
//!
//! # Complex kinematics
//!
//! The masters of the physical amplitude are the boundary values of functions analytic
//! where the Symanzik polynomial `F` of every integral has a negative imaginary part: the
//! Feynman `+i0`, equivalently `m^2 - i0` at real invariants, or every invariant
//! `s, t, u, mH^2 + i0`. In the coordinates `x = (pp4, s, t)` (the invariants over `m^2`)
//! both are directions of complex `x`: `Im x = eta x` (the mass), and `Im (pp4, s, t) =
//! (3, 1, 1) eta` (the invariants with equal parts). A target in a cell without records is
//! reached from a nearby record ([`complex_path`]) whose straight segment crosses the loci
//! in between at simple, distinct points (at most [`MAX_BRIDGES`]). Around each crossing a
//! bridge leaves the real section between two real points with short decimal
//! coordinates on either side of the locus (`w`, `w2`), passes through the complex vertex
//! `w + (1/2 + i eta)(w2 - w)` and returns: on the complex line of its base every factor is
//! a polynomial in one complex `lambda` with rational coefficients, and
//!
//! * the side: near the crossing the factor's imaginary part is its slope along the base
//!   times `Im lambda`, and the sign of `eta` makes it the sign that `m^2 - i0` gives it at
//!   the crossing (`sum_v x_v dF/dx_v`, exactly at the algebraic crossing point), or, where
//!   the locus does not move with the mass there, the sign that the invariants' `+i0`
//!   gives it ([`SideRule`]). Both directions lie in the domain of analyticity, so they
//!   select the same side of every locus where the integrals are singular; where they
//!   disagree the locus is a pole of the differential equations only, and either side gives
//!   the same values. The side is decided by the prescription, not by trial;
//! * the homotopy: the triangle `0, 1, 1/2 + i eta` holds no other zero of any factor
//!   (certified in exact arithmetic with Gerschgorin disks of the Weierstrass corrections
//!   around approximate roots), so the bridge is the `+i0` continuation across that locus
//!   alone; the height is reduced until it holds;
//! * the roots: across a branch locus `R_n = 0` the prescribed side gives `R_n` the
//!   imaginary part of the `+i0` prescription, and the root arrives on the principal (`+i0`)
//!   sheet of the other side, the grid's convention; the transports require it there.
//!
//! Every segment, complex ones included, passes the exact test
//! ([`SingularSet::check_complex_segment`]). The kernel transports such a path
//! ([`super::kernel`], "Complex kinematics"), and so does the general route
//! ([`super::transport`]).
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
//! `z < 0.00524` and `z > 0.99476`); beyond the grid's angles the two-loop bottom system has
//! cells without records too (`z (1 - z) < MB^2/mH^2`, i.e. `z < 0.00113` or `z > 0.99887`).
//! Targets there are reached through complex kinematics ("Complex kinematics"). Records on
//! two sides of a locus have different cells, and the straight segment between them is
//! refused (the matrices have poles there, even where the masters are regular); a
//! transport engine takes its source on the target's side ([`select_source`]), or goes
//! around the locus in complex kinematics. A factor that is a pair of lines has the same
//! sign on both outer sides, so a cell need not be convex: the segment test, not the cell,
//! decides.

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
        restrict_terms(&self.terms, self.degree, a, b)
    }

    /// The restriction to the segment `a + lambda (b - a)` between points of complex
    /// kinematics, each given as `(real parts, imaginary parts)`: the real and imaginary
    /// parts of the univariate polynomial in real `lambda`, lowest power first.
    pub fn restrict_complex(
        &self,
        a: (&[Rational], &[Rational]),
        b: (&[Rational], &[Rational]),
    ) -> (Vec<Rational>, Vec<Rational>) {
        let zero = || (Rational::zero(), Rational::zero());
        let mut powers: [Vec<Vec<Gaussian>>; 3] = std::array::from_fn(|_| vec![vec![(Rational::one(), Rational::zero())]]);
        let mut out = vec![zero(); self.degree as usize + 1];
        for (coefficient, exponents) in &self.terms {
            let mut product = vec![(coefficient.clone(), Rational::zero())];
            for (v, &exponent) in exponents.iter().enumerate() {
                if exponent == 0 {
                    continue;
                }
                let line = [(a.0[v].clone(), a.1[v].clone()), (&b.0[v] - &a.0[v], &b.1[v] - &a.1[v])];
                let table = &mut powers[v];
                while table.len() <= exponent as usize {
                    let next = gaussian_multiply(table.last().expect("non-empty"), &line);
                    table.push(next);
                }
                product = gaussian_multiply(&product, &table[exponent as usize]);
            }
            for (k, (re, im)) in product.into_iter().enumerate() {
                out[k].0 = &out[k].0 + &re;
                out[k].1 = &out[k].1 + &im;
            }
        }
        let (mut re, mut im): (Vec<Rational>, Vec<Rational>) = out.into_iter().unzip();
        trim(&mut re);
        trim(&mut im);
        (re, im)
    }

    /// The terms of `sum_v x_v dF/dx_v`: the derivative along `x -> (1 + eta) x`, the change
    /// of the loop mass alone (`x = (pp4, s, t)` are the invariants over `m^2`).
    fn euler_terms(&self) -> Vec<(Rational, [u32; 3])> {
        self.terms
            .iter()
            .filter_map(|(c, e)| {
                let degree = e.iter().sum::<u32>();
                (degree > 0).then(|| (c * &Rational::from(i64::from(degree)), *e))
            })
            .collect()
    }

    /// The terms of `sum_v w_v dF/dx_v`.
    fn directional_terms(&self, w: [i64; 3]) -> Vec<(Rational, [u32; 3])> {
        let mut out: BTreeMap<[u32; 3], Rational> = BTreeMap::new();
        for (c, e) in &self.terms {
            for v in 0..3 {
                if e[v] == 0 || w[v] == 0 {
                    continue;
                }
                let mut lowered = *e;
                lowered[v] -= 1;
                let add = c * &Rational::from(i64::from(e[v]) * w[v]);
                let slot = out.entry(lowered).or_insert_with(Rational::zero);
                *slot = &*slot + &add;
            }
        }
        out.into_iter().filter(|(_, c)| !c.is_zero()).map(|(e, c)| (c, e)).collect()
    }
}

/// A complex rational `(real part, imaginary part)`.
type Gaussian = (Rational, Rational);

/// The restriction of a polynomial in `pp4, s, t` (its terms, total degree at most
/// `degree`) to the segment `a + lambda (b - a)`, lowest power first.
fn restrict_terms(terms: &[(Rational, [u32; 3])], degree: u32, a: &[Rational], b: &[Rational]) -> Vec<Rational> {
    // powers[v][e] = (a_v + lambda d_v)^e as a coefficient list.
    let mut powers: [Vec<Vec<Rational>>; 3] = std::array::from_fn(|_| vec![vec![Rational::one()]]);
    let mut out = vec![Rational::zero(); degree as usize + 1];
    for (coefficient, exponents) in terms {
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

/// The product of two polynomials with complex rational coefficients.
fn gaussian_multiply(a: &[Gaussian], b: &[Gaussian]) -> Vec<Gaussian> {
    let mut out = vec![(Rational::zero(), Rational::zero()); a.len() + b.len() - 1];
    for (i, (ar, ai)) in a.iter().enumerate() {
        if ar.is_zero() && ai.is_zero() {
            continue;
        }
        for (j, (br, bi)) in b.iter().enumerate() {
            if br.is_zero() && bi.is_zero() {
                continue;
            }
            out[i + j].0 = &out[i + j].0 + &(&(ar * br) - &(ai * bi));
            out[i + j].1 = &out[i + j].1 + &(&(ar * bi) + &(ai * br));
        }
    }
    out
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

    /// Check the straight segment between two points of complex kinematics exactly, each
    /// given by its real and imaginary parts: no factor may vanish at either end or
    /// anywhere on the segment. On the segment `x(lambda)` a factor is `P(lambda) + i
    /// Q(lambda)` with real `P`, `Q` in real `lambda`; it vanishes exactly at the real roots
    /// of their greatest common divisor, which are counted with Sturm sequences. A segment
    /// between real points is checked by [`SingularSet::check_segment`].
    pub fn check_complex_segment(
        &self,
        a: (&[Rational], &[Rational]),
        b: (&[Rational], &[Rational]),
    ) -> std::result::Result<(), Obstruction> {
        if a.1.iter().chain(b.1).all(Rational::is_zero) {
            return self.check_segment(a.0, b.0);
        }
        let mut crossings = Vec::new();
        for (k, factor) in self.factors.iter().enumerate() {
            let (re, im) = factor.restrict_complex(a, b);
            let kind = if is_zero_polynomial(&re) && is_zero_polynomial(&im) {
                Some(CrossingKind::Contains)
            } else {
                crossing_of(&gcd(&re, &im))
            };
            if let Some(kind) = kind {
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

    /// Check a path of straight segments from `start` through `path`, whose points have
    /// the imaginary parts `imaginary` (empty for a real path): every segment by
    /// [`SingularSet::check_complex_segment`].
    pub fn check_complex_path(
        &self,
        start: &[Rational; 3],
        path: &[[Rational; 3]],
        imaginary: &[[Rational; 3]],
    ) -> std::result::Result<(), Obstruction> {
        let zero: [Rational; 3] = std::array::from_fn(|_| Rational::zero());
        let im = |k: usize| imaginary.get(k).unwrap_or(&zero);
        let mut previous = (start, &zero);
        for (k, point) in path.iter().enumerate() {
            self.check_complex_segment((previous.0, previous.1), (point, im(k)))?;
            previous = (point, im(k));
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

/// The greatest common divisor of two univariate polynomials, normalised (`[1]` for
/// coprime ones; zero only when both are zero).
fn gcd(a: &[Rational], b: &[Rational]) -> Vec<Rational> {
    let mut x = a.to_vec();
    trim(&mut x);
    let mut y = b.to_vec();
    trim(&mut y);
    loop {
        if is_zero_polynomial(&y) {
            return normalise(x);
        }
        if y.len() == 1 {
            // a non-zero constant
            return vec![Rational::one()];
        }
        let r = remainder(&x, &y);
        x = std::mem::replace(&mut y, r);
    }
}

fn segment_crossing(factor: &Factor, a: &[Rational], b: &[Rational]) -> Option<CrossingKind> {
    crossing_of(&factor.restrict(a, b))
}

/// How a univariate polynomial vanishes on `0 <= lambda <= 1`.
fn crossing_of(p: &[Rational]) -> Option<CrossingKind> {
    if is_zero_polynomial(p) {
        return Some(CrossingKind::Contains);
    }
    let zero = Rational::zero();
    let one = Rational::one();
    if evaluate_univariate(p, &zero).is_zero() {
        return Some(CrossingKind::AtStart);
    }
    if evaluate_univariate(p, &one).is_zero() {
        return Some(CrossingKind::AtEnd);
    }
    if p.len() <= 1 {
        return None;
    }
    let sequence = sturm_sequence(p);
    let roots = roots_between(&sequence, &zero, &one);
    if roots == 0 {
        return None;
    }
    // Locate the first root by bisection on the Sturm count.
    let (mut lo, mut hi) = (zero, one);
    let half = Rational::from((1, 2));
    for _ in 0..14 {
        let mid = &(&lo + &hi) * &half;
        if evaluate_univariate(p, &mid).is_zero() {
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
    /// The points after the source: waypoints, then the target (their real parts).
    pub path: Vec<[Rational; 3]>,
    /// The imaginary parts of the points of `path`: empty for a real path; for a path
    /// through complex kinematics one per point (zero at real points; the target is real).
    pub imaginary: Vec<[Rational; 3]>,
    /// The loci the path passes through complex kinematics, in order (empty for a real
    /// path).
    pub bridges: Vec<Bridge>,
    /// Log-scaled distance from the source to the target.
    pub distance: f64,
}

impl SourcePlan {
    /// A plan along real straight segments.
    pub fn real(source: usize, start: [Rational; 3], path: Vec<[Rational; 3]>, distance: f64) -> SourcePlan {
        SourcePlan {
            source,
            start,
            path,
            imaginary: Vec::new(),
            bridges: Vec::new(),
            distance,
        }
    }

    /// Whether the path leaves the real section.
    pub fn is_complex(&self) -> bool {
        !self.imaginary.is_empty()
    }

    /// Append a real point to the path.
    pub fn push_real(&mut self, point: [Rational; 3]) {
        if self.is_complex() {
            self.imaginary.push(std::array::from_fn(|_| Rational::zero()));
        }
        self.path.push(point);
    }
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
/// the same cell. Where no record shares the target's cell: a path through complex
/// kinematics from one of the nearest records ([`complex_path`], module documentation
/// "Complex kinematics"); where none can be planned, an [`Error::Cache`] that names the loci
/// between the target and the nearest records and why. A target on the singular set is an
/// [`Error::Kinematics`].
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
            return Ok(SourcePlan::real(*index, start, vec![target.clone()], *distance));
        }
    }
    for (index, distance) in candidates.iter().take(search.detour) {
        let start = as_point(&bank.index[*index].head.point);
        for waypoint in waypoints(&start, target) {
            if set.signs(&waypoint) != cell {
                continue;
            }
            if set.check_segment(&start, &waypoint).is_ok() && set.check_segment(&waypoint, target).is_ok() {
                return Ok(SourcePlan::real(*index, start, vec![waypoint, target.clone()], *distance));
            }
        }
    }
    if !candidates.is_empty() {
        return Err(Error::Cache(format!(
            "no record of the {} bank in the target's cell reaches it by one or two straight \
             segments ({} candidates tried); reaching it needs a longer real path, which the \
             planner does not search",
            set.system(),
            candidates.len().min(search.direct)
        )));
    }
    // No record in the target's cell: a path through complex kinematics around the loci
    // in between, from a nearby record.
    let why = match complex_plan(bank, set, target, search) {
        Ok(plan) => return Ok(plan),
        Err(why) => why,
    };
    // Otherwise, among the nearest records, the one whose cell differs from the target's in
    // the fewest signs names the loci in between.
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
         nearby record closest in cell, at (s, t) = ({:.6}, {:.6}) m^2, is on the other side of {}, \
         and no path around the loci in between through complex kinematics could be planned \
         ({why})",
        set.system(),
        target[1].to_f64(),
        target[2].to_f64(),
        point[1].to_f64(),
        point[2].to_f64(),
        loci.join(", ")
    )))
}

// ---------------------------------------------------------------------------------------
// Paths through complex kinematics.

/// How the `+i0` side of a crossed locus was decided ([`complex_path`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub enum SideRule {
    /// The loop mass, `m^2 - i0`: `Im x = eta x` for `x = (pp4, s, t)`.
    Mass,
    /// The invariants, `s, t, u, mH^2 + i0` with equal imaginary parts
    /// (`Im (pp4, s, t) = (3, 1, 1) eta`), where the locus does not move with the mass at the
    /// crossing.
    Invariants,
}

impl SideRule {
    /// The prescription as text.
    pub fn text(self) -> &'static str {
        match self {
            SideRule::Mass => "m^2 - i0",
            SideRule::Invariants => "s, t, u, mH^2 + i0",
        }
    }
}

/// The imaginary direction of `s, t, u, mH^2 + i0` with equal parts, in `(pp4, s, t)`.
const INVARIANTS_DIRECTION: [i64; 3] = [3, 1, 1];

/// One locus that a path passes through complex kinematics.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct Bridge {
    /// Index of the factor in the set.
    pub factor: usize,
    /// The factor as text.
    pub text: String,
    /// The sign of the factor's imaginary part where the detour passes it: the side that
    /// the `+i0` prescription selects.
    pub side: i8,
    /// Which prescription decided the side.
    pub rule: SideRule,
    /// The roots whose radicand the factor divides (their sheets change across it).
    pub radicand_of: Vec<String>,
}

impl fmt::Display for Bridge {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{} = 0 on its side Im {} 0 ({})",
            self.text,
            if self.side > 0 { ">" } else { "<" },
            self.rule.text()
        )
    }
}

/// The most loci one path passes through complex kinematics.
pub const MAX_BRIDGES: usize = 2;

/// Significant decimal digits tried for the real ends of a bridge, fewest first: short
/// exact numbers keep the restriction of a system to its complex segments small.
const BRIDGE_DIGITS: [usize; 6] = [3, 4, 5, 6, 8, 10];

/// Heights of a detour tried (each a quarter of the one before) before a bridge is given up.
const BRIDGE_HEIGHTS: usize = 8;

/// Lengths of a bridge's base tried along one coordinate (each a quarter of the one before).
const BRIDGE_LENGTHS: i32 = 6;

/// A path from a real point to a real target through complex kinematics.
#[derive(Clone, Debug)]
pub struct ComplexPath {
    /// The points after the start (real parts): for every bridge its real ends and its
    /// complex vertex, then the target.
    pub path: Vec<[Rational; 3]>,
    /// The imaginary parts of the points of `path` (zero at the real points).
    pub imaginary: Vec<[Rational; 3]>,
    /// The loci passed, in order.
    pub bridges: Vec<Bridge>,
}

/// The derivative of a univariate polynomial.
fn derivative(p: &[Rational]) -> Vec<Rational> {
    let mut out: Vec<Rational> = p
        .iter()
        .enumerate()
        .skip(1)
        .map(|(k, c)| c * &Rational::from(k as i64))
        .collect();
    if out.is_empty() {
        out.push(Rational::zero());
    }
    out
}

/// Whether `p` vanishes on `0 <= lambda <= 1` exactly once, at a simple root inside.
fn is_simple_crossing(p: &[Rational]) -> bool {
    if p.len() <= 1 {
        return false;
    }
    let (zero, one) = (Rational::zero(), Rational::one());
    let (a, b) = (
        crate::cache::sign(&evaluate_univariate(p, &zero)),
        crate::cache::sign(&evaluate_univariate(p, &one)),
    );
    if a == 0 || b == 0 || a == b || roots_between(&sturm_sequence(p), &zero, &one) != 1 {
        return false;
    }
    // odd multiplicity; simple unless it is also a root of p'
    let common = gcd(p, &derivative(p));
    common.len() <= 1 || roots_between(&sturm_sequence(&common), &zero, &one) == 0
}

/// The simple root of `p` in `0 < lambda < 1` ([`is_simple_crossing`]): an interval that
/// holds it, `lo == hi` when it is found exactly, else of width `2^-bits`.
fn isolate(p: &[Rational], bits: u32) -> (Rational, Rational) {
    let half = Rational::from((1, 2));
    let (mut lo, mut hi) = (Rational::zero(), Rational::one());
    let low = crate::cache::sign(&evaluate_univariate(p, &lo));
    for _ in 0..bits {
        let mid = &(&lo + &hi) * &half;
        match crate::cache::sign(&evaluate_univariate(p, &mid)) {
            0 => return (mid.clone(), mid),
            s if s == low => lo = mid,
            _ => hi = mid,
        }
    }
    (lo, hi)
}

/// The sign of `h` at the simple root of `p` that `root` isolates, exactly: zero when the
/// root is a common root of `p` and `h`, otherwise the sign of `h` on an interval around the
/// root narrowed until `h` has no root in it.
fn sign_at_root(p: &[Rational], root: &(Rational, Rational), h: &[Rational]) -> i8 {
    let sign = |q: &[Rational], x: &Rational| crate::cache::sign(&evaluate_univariate(q, x));
    if is_zero_polynomial(h) {
        return 0;
    }
    let (mut lo, mut hi) = root.clone();
    if lo == hi || h.len() == 1 {
        return sign(h, &lo);
    }
    let common = gcd(p, h);
    if common.len() > 1 && roots_between(&sturm_sequence(&common), &lo, &hi) > 0 {
        return 0;
    }
    let sequence = sturm_sequence(h);
    let low = sign(p, &lo);
    let half = Rational::from((1, 2));
    // h(root) != 0: the bisection ends
    for _ in 0..4096 {
        let (a, b) = (sign(h, &lo), sign(h, &hi));
        if a != 0 && b != 0 && roots_between(&sequence, &lo, &hi) == 0 {
            return a;
        }
        let mid = &(&lo + &hi) * &half;
        match sign(p, &mid) {
            0 => return sign(h, &mid),
            s if s == low => lo = mid,
            _ => hi = mid,
        }
    }
    0
}

/// The side of the `+i0` prescription at the simple crossing of `factor` with the straight
/// segment from `a` to `b` (`p` the factor on it, `root` an interval that isolates the
/// crossing): the sign of the factor's imaginary part when the loop mass takes `m^2 - i0`,
/// `Im x = eta x` with `x = (pp4, s, t)`; where that direction is tangent to the locus at the
/// crossing (a locus that does not move with the mass there), the sign when the invariants
/// `s, t, u, mH^2` take `+i0` with equal parts. Both directions lie in the domain where the
/// Feynman integrals are analytic (their Symanzik polynomial gets a negative imaginary
/// part), so they select the same side of every locus on which the integrals are singular;
/// where they differ the locus is a pole of the differential equations only and either
/// side gives the same values. `None` when neither decides.
fn prescribed_side(
    factor: &Factor,
    a: &[Rational],
    b: &[Rational],
    p: &[Rational],
    root: &(Rational, Rational),
) -> Option<(i8, SideRule)> {
    let mass = restrict_terms(&factor.euler_terms(), factor.degree, a, b);
    match sign_at_root(p, root, &mass) {
        0 => {}
        side => return Some((side, SideRule::Mass)),
    }
    let invariants = restrict_terms(&factor.directional_terms(INVARIANTS_DIRECTION), factor.degree, a, b);
    match sign_at_root(p, root, &invariants) {
        0 => None,
        side => Some((side, SideRule::Invariants)),
    }
}

/// A binary64 complex number.
type C64 = (f64, f64);

fn c_mul(a: C64, b: C64) -> C64 {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}

fn c_div(a: C64, b: C64) -> C64 {
    let d = b.0 * b.0 + b.1 * b.1;
    ((a.0 * b.0 + a.1 * b.1) / d, (a.1 * b.0 - a.0 * b.1) / d)
}

/// Approximate roots of a polynomial with binary64 coefficients (lowest first, degree at
/// least one, leading coefficient non-zero), by Aberth's iteration; empty when it fails.
fn approximate_roots(p: &[f64]) -> Vec<C64> {
    let n = p.len() - 1;
    let a: Vec<f64> = p.iter().map(|c| c / p[n]).collect();
    if n == 1 {
        return vec![(-a[0], 0.0)];
    }
    // Fujiwara's bound of the moduli, and starting points inside it
    let bound = (0..n)
        .map(|k| {
            let c = if k == 0 { a[0].abs() / 2.0 } else { a[k].abs() };
            c.powf(1.0 / (n - k) as f64)
        })
        .fold(0.0, f64::max)
        * 2.0;
    let radius = if bound > 0.0 && bound.is_finite() { bound / 2.0 } else { 1.0 };
    let mut z: Vec<C64> = (0..n)
        .map(|k| {
            let angle = 2.0 * std::f64::consts::PI * k as f64 / n as f64 + 0.4;
            (radius * angle.cos(), radius * angle.sin())
        })
        .collect();
    let evaluate = |x: C64| -> (C64, C64) {
        let (mut value, mut slope) = ((0.0, 0.0), (0.0, 0.0));
        for c in a.iter().rev() {
            slope = c_mul(slope, x);
            slope = (slope.0 + value.0, slope.1 + value.1);
            value = c_mul(value, x);
            value = (value.0 + c, value.1);
        }
        (value, slope)
    };
    for _ in 0..500 {
        let mut largest = 0.0f64;
        for k in 0..n {
            let (value, slope) = evaluate(z[k]);
            if value == (0.0, 0.0) {
                continue;
            }
            let ratio = c_div(value, slope);
            let mut sum = (0.0, 0.0);
            for j in 0..n {
                if j != k {
                    let inverse = c_div((1.0, 0.0), (z[k].0 - z[j].0, z[k].1 - z[j].1));
                    sum = (sum.0 + inverse.0, sum.1 + inverse.1);
                }
            }
            let product = c_mul(ratio, sum);
            let step = c_div(ratio, (1.0 - product.0, -product.1));
            z[k] = (z[k].0 - step.0, z[k].1 - step.1);
            largest = largest.max(step.0.hypot(step.1) / z[k].0.hypot(z[k].1).max(f64::MIN_POSITIVE));
        }
        if largest < 1e-17 {
            break;
        }
    }
    if z.iter().any(|x| !x.0.is_finite() || !x.1.is_finite()) {
        return Vec::new();
    }
    z
}

/// `|z|^2` of a complex rational.
fn norm2(z: &Gaussian) -> Rational {
    &(&z.0 * &z.0) + &(&z.1 * &z.1)
}

/// A real polynomial at a complex rational point (Horner).
fn evaluate_at(p: &[Rational], z: &Gaussian) -> Gaussian {
    let mut value = (Rational::zero(), Rational::zero());
    for c in p.iter().rev() {
        value = (&(&(&value.0 * &z.0) - &(&value.1 * &z.1)) + c, &(&value.0 * &z.1) + &(&value.1 * &z.0));
    }
    value
}

/// The squared distance from `z` to the segment from `a` to `b` of the plane.
fn segment_distance2(z: &Gaussian, a: &Gaussian, b: &Gaussian) -> Rational {
    let d = (&b.0 - &a.0, &b.1 - &a.1);
    let w = (&z.0 - &a.0, &z.1 - &a.1);
    let length2 = norm2(&d);
    let along = &(&w.0 * &d.0) + &(&w.1 * &d.1);
    let fraction = if length2.is_zero() || along <= Rational::zero() {
        Rational::zero()
    } else if along >= length2 {
        Rational::one()
    } else {
        &along / &length2
    };
    norm2(&(&w.0 - &(&fraction * &d.0), &w.1 - &(&fraction * &d.1)))
}

/// The squared distance from `z` to the closed triangle with the given vertices (zero
/// inside).
fn triangle_distance2(z: &Gaussian, triangle: &[Gaussian; 3]) -> Rational {
    let cross = |a: &Gaussian, b: &Gaussian| -> i8 {
        let value = &(&(&b.0 - &a.0) * &(&z.1 - &a.1)) - &(&(&b.1 - &a.1) * &(&z.0 - &a.0));
        crate::cache::sign(&value)
    };
    let signs = [
        cross(&triangle[0], &triangle[1]),
        cross(&triangle[1], &triangle[2]),
        cross(&triangle[2], &triangle[0]),
    ];
    if signs.iter().all(|&s| s >= 0) || signs.iter().all(|&s| s <= 0) {
        return Rational::zero();
    }
    (0..3)
        .map(|k| segment_distance2(z, &triangle[k], &triangle[(k + 1) % 3]))
        .reduce(|a, b| if a < b { a } else { b })
        .expect("three edges")
}

/// The quotient of two complex rationals (`b` non-zero).
fn gaussian_divide(a: &Gaussian, b: &Gaussian) -> Gaussian {
    let d = norm2(b);
    (
        &(&(&a.0 * &b.0) + &(&a.1 * &b.1)) / &d,
        &(&(&a.1 * &b.0) - &(&a.0 * &b.1)) / &d,
    )
}

/// Whether the closed triangle with the vertices `0`, `1` and `1/2 + i eta` of the plane
/// of `lambda` holds no root of `p` (rational coefficients), apart from the simple real
/// root that `crossing` isolates (when given). Certified in exact rational arithmetic
/// around approximate roots `z_j` (distinct): the roots of `p` are the eigenvalues of
/// `diag(z) - 1 w^T` with the Weierstrass corrections `w_j = p(z_j) / (a_n prod_(k != j)
/// (z_j - z_k))`, so they lie in the disks of centre `z_j - w_j` and radius `(n - 1) |w_j|`
/// (Gerschgorin, by columns), and every group of `m` disks apart from the others holds `m`
/// roots. The crossing must be the only root of the one group that meets its interval, and
/// every other disk must miss the triangle.
fn triangle_is_clear(p: &[Rational], eta: &Rational, crossing: Option<&(Rational, Rational)>) -> bool {
    let mut p = p.to_vec();
    trim(&mut p);
    if is_zero_polynomial(&p) {
        return false;
    }
    let n = p.len() - 1;
    if n == 0 {
        return true;
    }
    let approximate: Vec<f64> = p.iter().map(Rational::to_f64).collect();
    if approximate.iter().any(|x| !x.is_finite()) || approximate[n] == 0.0 {
        return false;
    }
    let roots = approximate_roots(&approximate);
    if roots.len() != n {
        return false;
    }
    let mut z: Vec<Gaussian> = Vec::with_capacity(n);
    for (x, y) in roots {
        let (Ok(x), Ok(y)) = (Rational::try_from(x), Rational::try_from(y)) else {
            return false;
        };
        z.push((x, y));
    }
    let lead = (p[n].clone(), Rational::zero());
    let spread = Rational::from(((n - 1) * (n - 1)) as i64);
    // (centre, squared radius) of every disk
    let mut disks: Vec<(Gaussian, Rational)> = Vec::with_capacity(n);
    for j in 0..n {
        let mut product = lead.clone();
        for k in 0..n {
            if k != j {
                let d = (&z[j].0 - &z[k].0, &z[j].1 - &z[k].1);
                product = (
                    &(&product.0 * &d.0) - &(&product.1 * &d.1),
                    &(&product.0 * &d.1) + &(&product.1 * &d.0),
                );
            }
        }
        if norm2(&product).is_zero() {
            return false;
        }
        let w = gaussian_divide(&evaluate_at(&p, &z[j]), &product);
        let radius2 = &spread * &norm2(&w);
        disks.push(((&z[j].0 - &w.0, &z[j].1 - &w.1), radius2));
    }
    // groups of disks that may meet (union-find; disjoint for sure when the distance of the
    // centres exceeds the sum of the radii, which follows from |c_j - c_k|^2 > 2 (r_j^2 + r_k^2))
    let mut group: Vec<usize> = (0..n).collect();
    fn find(group: &mut [usize], j: usize) -> usize {
        let mut root = j;
        while group[root] != root {
            root = group[root];
        }
        group[j] = root;
        root
    }
    let two = Rational::from(2);
    for j in 0..n {
        for k in j + 1..n {
            let gap = norm2(&(&disks[j].0.0 - &disks[k].0.0, &disks[j].0.1 - &disks[k].0.1));
            if gap <= &two * &(&disks[j].1 + &disks[k].1) {
                let (a, b) = (find(&mut group, j), find(&mut group, k));
                group[a] = b;
            }
        }
    }
    let groups: Vec<usize> = (0..n).map(|j| find(&mut group, j)).collect();
    let skip = match crossing {
        None => None,
        Some((lo, hi)) => {
            let ends = ((lo.clone(), Rational::zero()), (hi.clone(), Rational::zero()));
            let mut meeting: Vec<usize> = (0..n)
                .filter(|&j| segment_distance2(&disks[j].0, &ends.0, &ends.1) <= disks[j].1)
                .map(|j| groups[j])
                .collect();
            meeting.sort_unstable();
            meeting.dedup();
            if meeting.len() != 1 || groups.iter().filter(|&&g| g == meeting[0]).count() != 1 {
                return false;
            }
            Some(meeting[0])
        }
    };
    let triangle = [
        (Rational::zero(), Rational::zero()),
        (Rational::one(), Rational::zero()),
        (Rational::from((1, 2)), eta.clone()),
    ];
    (0..n)
        .filter(|&j| Some(groups[j]) != skip)
        .all(|j| triangle_distance2(&disks[j].0, &triangle) > disks[j].1)
}

/// A decimal with at most `digits` significant digits next to `x`.
fn short_decimal(x: &Rational, digits: usize) -> Rational {
    let value = x.to_f64();
    if value == 0.0 || !value.is_finite() {
        return x.clone();
    }
    crate::params::decimal(&format!("{:.*e}", digits.max(1) - 1, value)).unwrap_or_else(|_| x.clone())
}

/// The bridge over the simple crossing of factor `k` with the straight segment from `w` to
/// `w2` (its base): the complex vertex `m = w + (1/2 + i eta) (w2 - w)` (real and imaginary
/// parts) and the locus. The segments `w -> m -> w2` lie in the complex line of the base,
/// where every factor is a polynomial in one complex `lambda` with rational coefficients:
/// the side of `eta` follows from the prescription ([`prescribed_side`]: near the crossing
/// the factor's imaginary part is its slope along the base times `Im lambda`), and the
/// triangle `0, 1, 1/2 + i eta` must hold no other zero of any factor ([`triangle_is_clear`]),
/// so that the detour is the `+i0` continuation across that locus alone. Both complex
/// segments pass the exact test.
fn bridge_over(
    set: &SingularSet,
    k: usize,
    w: &[Rational; 3],
    w2: &[Rational; 3],
) -> std::result::Result<([Rational; 3], [Rational; 3], Bridge), String> {
    let factor = &set.factors[k];
    let mut base = Vec::with_capacity(set.len());
    for (j, other) in set.factors.iter().enumerate() {
        let p = other.restrict(w, w2);
        if j == k {
            if !is_simple_crossing(&p) {
                return Err(format!("the base of the bridge over {} = 0 does not cross it once", factor.text));
            }
        } else if crossing_of(&p).is_some() {
            return Err(format!("the base of the bridge over {} = 0 also meets {} = 0", factor.text, other.text));
        }
        base.push(p);
    }
    let root = isolate(&base[k], 64);
    let (side, rule) = prescribed_side(factor, w, w2, &base[k], &root).ok_or_else(|| {
        format!("neither m^2 - i0 nor s, t, u, mH^2 + i0 decides the side of {} = 0", factor.text)
    })?;
    // the factor rises along the base through its root when it is positive at the far end
    let rising = crate::cache::sign(&evaluate_univariate(&base[k], &Rational::one())) > 0;
    let upward = (side > 0) == rising;
    let quarter = Rational::from((1, 4));
    let mut height = Rational::from((1, 2));
    for _ in 0..BRIDGE_HEIGHTS {
        let eta = if upward { height.clone() } else { -height.clone() };
        if base.iter().enumerate().all(|(j, p)| triangle_is_clear(p, &eta, (j == k).then_some(&root))) {
            let half = Rational::from((1, 2));
            let m: [Rational; 3] = std::array::from_fn(|v| &(&w[v] + &w2[v]) * &half);
            let m_im: [Rational; 3] = std::array::from_fn(|v| &eta * &(&w2[v] - &w[v]));
            let zeros: [Rational; 3] = std::array::from_fn(|_| Rational::zero());
            set.check_complex_segment((w, &zeros), (&m, &m_im))
                .and_then(|()| set.check_complex_segment((&m, &m_im), (w2, &zeros)))
                .map_err(|obstruction| format!("the bridge over {} = 0: {obstruction}", factor.text))?;
            return Ok((
                m,
                m_im,
                Bridge {
                    factor: k,
                    text: factor.text.clone(),
                    side,
                    rule,
                    radicand_of: factor.radicand_of.clone(),
                },
            ));
        }
        height = &height * &quarter;
    }
    Err(format!("no detour over {} = 0 encloses that locus alone", factor.text))
}

/// A path from the real point `start` to the real target through complex kinematics: the
/// straight segment between them must cross the singular set at simple, distinct points of
/// at most `max_bridges` factors (each a locus between their cells); around each crossing
/// a bridge ([`bridge_over`]) leaves the real section between two real points with short
/// decimal coordinates on either side of the locus and returns to it on the side of the
/// `+i0` prescription, and real straight segments join the start, the bridges and the
/// target. A bridge's base runs along `t` at a fixed `s` where it can (its systems then
/// depend on `t` alone and are about half as costly to restrict and prepare), else along `s`,
/// each as long as the segment's own extent in that coordinate or a power of a quarter of it,
/// else along the segment, with as few digits as the exact tests allow. Every segment passes
/// the exact test. The error says why no such path exists.
pub fn complex_path(
    set: &SingularSet,
    start: &[Rational; 3],
    target: &[Rational; 3],
    max_bridges: usize,
) -> std::result::Result<ComplexPath, String> {
    let (zero, one) = (Rational::zero(), Rational::one());
    let mut crossings: Vec<(usize, (Rational, Rational))> = Vec::new();
    for (k, factor) in set.factors.iter().enumerate() {
        let p = factor.restrict(start, target);
        match crossing_of(&p) {
            None => {}
            Some(CrossingKind::Inside { .. }) if is_simple_crossing(&p) => crossings.push((k, isolate(&p, 64))),
            Some(_) => {
                return Err(format!(
                    "the straight segment from the record meets {} = 0 other than at one simple crossing",
                    factor.text
                ));
            }
        }
    }
    if crossings.is_empty() {
        return Err("the straight segment from the record meets no locus".into());
    }
    if crossings.len() > max_bridges {
        return Err(format!(
            "the straight segment from the record crosses {} loci (at most {max_bridges} are bridged)",
            crossings.len()
        ));
    }
    crossings.sort_by(|a, b| a.1.0.partial_cmp(&b.1.0).expect("rationals are ordered"));
    if crossings.windows(2).any(|pair| pair[0].1.1 >= pair[1].1.0) {
        return Err("two loci cross the straight segment from the record at the same point".into());
    }
    let half = Rational::from((1, 2));
    let zeros = || -> [Rational; 3] { std::array::from_fn(|_| Rational::zero()) };
    let mut out = ComplexPath {
        path: Vec::new(),
        imaginary: Vec::new(),
        bridges: Vec::new(),
    };
    let last = crossings.len() - 1;
    let mut previous = start.clone();
    for (i, (k, (lo, hi))) in crossings.iter().enumerate() {
        let factor = &set.factors[*k];
        let below = if i == 0 { zero.clone() } else { crossings[i - 1].1.1.clone() };
        let above = crossings.get(i + 1).map_or_else(|| one.clone(), |c| c.1.0.clone());
        let middle = &(lo + hi) * &half;
        let (left, right) = (&middle - &below, &above - &middle);
        let room = &(if left < right { left } else { right }) * &half;
        let centre: [Rational; 3] = std::array::from_fn(|v| &start[v] + &(&middle * &(&target[v] - &start[v])));
        let along: [Rational; 3] = std::array::from_fn(|v| &room * &(&target[v] - &start[v]));
        // half-bases: along t, then along s, each shortened by quarters (next to the collinear
        // edges a base as long as the segment's extent would cross u = 0 or t = 0), then along
        // the segment
        let mut bases: Vec<[Rational; 3]> = Vec::new();
        for v in [2, 1] {
            let mut length = along[v].abs();
            for _ in 0..BRIDGE_LENGTHS {
                let mut base: [Rational; 3] = std::array::from_fn(|_| Rational::zero());
                base[v] = length.clone();
                bases.push(base);
                length = &length * &Rational::from((1, 4));
            }
        }
        bases.push(along.clone());
        let side_of_start = crate::cache::sign(&factor.evaluate(start));
        let mut chosen = None;
        let mut why = None;
        'search: for base in &bases {
            if base.iter().all(Rational::is_zero) {
                continue;
            }
            for digits in BRIDGE_DIGITS {
                let end = |sign: i8| -> [Rational; 3] {
                    std::array::from_fn(|v| {
                        let x = if sign > 0 { &centre[v] + &base[v] } else { &centre[v] - &base[v] };
                        if v == 0 { x } else { short_decimal(&x, digits) }
                    })
                };
                let (mut w, mut w2) = (end(-1), end(1));
                if crate::cache::sign(&factor.evaluate(&w)) != side_of_start {
                    std::mem::swap(&mut w, &mut w2);
                }
                if set.check_segment(&previous, &w).is_err() || (i == last && set.check_segment(&w2, target).is_err()) {
                    continue;
                }
                match bridge_over(set, *k, &w, &w2) {
                    Ok(bridge) => {
                        chosen = Some((w, w2, bridge));
                        break 'search;
                    }
                    Err(reason) => {
                        why.get_or_insert(reason);
                    }
                }
            }
        }
        let Some((w, w2, (m, m_im, bridge))) = chosen else {
            return Err(why.unwrap_or_else(|| format!("no bridge over {} = 0 joins the record and the target", factor.text)));
        };
        out.path.extend([w, m, w2.clone()]);
        out.imaginary.extend([zeros(), m_im, zeros()]);
        out.bridges.push(bridge);
        previous = w2;
    }
    set.check_segment(&previous, target)
        .map_err(|obstruction| format!("the way from the last bridge to the target: {obstruction}"))?;
    out.path.push(target.clone());
    out.imaginary.push(zeros());
    Ok(out)
}

/// The plan through complex kinematics for a target whose cell holds no record of the
/// bank: from the nearest of the [`SourceSearch::detour`] nearest records (any cell) whose
/// [`complex_path`] passes one locus, else two.
fn complex_plan(
    bank: &BankFile,
    set: &SingularSet,
    target: &[Rational; 3],
    search: SourceSearch,
) -> std::result::Result<SourcePlan, String> {
    let candidates = bank.candidates(target, None);
    let mut first: Option<String> = None;
    for bridges in 1..=MAX_BRIDGES {
        for (index, distance) in candidates.iter().take(search.detour) {
            let start = as_point(&bank.index[*index].head.point);
            match complex_path(set, &start, target, bridges) {
                Ok(found) if found.bridges.len() == bridges => {
                    return Ok(SourcePlan {
                        source: *index,
                        start,
                        path: found.path,
                        imaginary: found.imaginary,
                        bridges: found.bridges,
                        distance: *distance,
                    });
                }
                Ok(_) => {}
                Err(why) => {
                    first.get_or_insert(why);
                }
            }
        }
    }
    Err(first.unwrap_or_else(|| "the bank has no record at this mass ratio".into()))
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

    /// `(pp4, s, t)` at `sqrt(s)` (GeV, a decimal) and `z` (a decimal) for the grid mass.
    fn at(mass: Mass, sqrt_s: &str, z: &str) -> [Rational; 3] {
        let root = crate::params::decimal(sqrt_s).unwrap();
        let s = &(&root * &root) / &mass.mass_squared();
        let z = crate::params::decimal(z).unwrap();
        let t = -(&z * &(&s - &mass.pp4()));
        [mass.pp4(), s, t]
    }

    #[test]
    fn complex_segments_are_tested_exactly() {
        let set = SingularSet::of(System::OneLoop).unwrap();
        let pp4 = Mass::Top.pp4();
        let zero = [r(0, 1), r(0, 1), r(0, 1)];
        let below = [pp4.clone(), r(39, 10), r(-1, 1)];
        let above = [pp4.clone(), r(41, 10), r(-1, 1)];
        // the real segment meets s = 4; a complex one gives the real segment's verdict
        assert!(set.check_complex_segment((&below, &zero), (&above, &zero)).is_err());
        // around it through s = 4 + i/10
        let vertex = [pp4.clone(), r(4, 1), r(-1, 1)];
        let up = [r(0, 1), r(1, 10), r(0, 1)];
        let down = [r(0, 1), r(-1, 10), r(0, 1)];
        assert!(set.check_complex_path(&below, &[vertex.clone(), above.clone()], &[up.clone(), zero.clone()]).is_ok());
        // from s = 4 - i/10 to 4 + i/10 at real t: through s = 4 at lambda = 1/2
        let error = set.check_complex_segment((&vertex, &down), (&vertex, &up)).unwrap_err();
        assert!(error.crossings.iter().any(|c| c.text == "s - 4"
            && matches!(c.kind, CrossingKind::Inside { roots: 1, lambda } if (lambda - 0.5).abs() < 1e-3)));
        // a complex segment that ends on s = 4, t = -1 (both parts of s - 4 vanish there)
        let error = set.check_complex_segment((&vertex, &up), (&vertex, &zero)).unwrap_err();
        assert!(error.crossings.iter().any(|c| c.text == "s - 4" && c.kind == CrossingKind::AtEnd));
        // the restriction to a complex segment matches the evaluation at a complex point
        let two = SingularSet::of(System::TwoLoop).unwrap();
        let a = (grid_point(Mass::Bottom, 501, 3), [r(0, 1), r(3, 7), r(-2, 9)]);
        let b = (grid_point(Mass::Bottom, 30099, 19), [r(0, 1), r(-5, 3), r(1, 4)]);
        let lambda = r(2, 5);
        let x: Vec<Gaussian> = (0..3)
            .map(|v| {
                (&a.0[v] + &(&lambda * &(&b.0[v] - &a.0[v])), &a.1[v] + &(&lambda * &(&b.1[v] - &a.1[v])))
            })
            .collect();
        for factor in two.factors() {
            let (re, im) = factor.restrict_complex((&a.0, &a.1), (&b.0, &b.1));
            // the factor at x by its terms in complex arithmetic
            let mut value = (Rational::zero(), Rational::zero());
            for (c, e) in &factor.terms {
                let mut term = (c.clone(), Rational::zero());
                for v in 0..3 {
                    for _ in 0..e[v] {
                        term = (&(&term.0 * &x[v].0) - &(&term.1 * &x[v].1), &(&term.0 * &x[v].1) + &(&term.1 * &x[v].0));
                    }
                }
                value = (&value.0 + &term.0, &value.1 + &term.1);
            }
            assert_eq!(evaluate_univariate(&re, &lambda), value.0, "{}", factor.text());
            assert_eq!(evaluate_univariate(&im, &lambda), value.1, "{}", factor.text());
        }
    }

    #[test]
    fn the_prescription_selects_the_side_of_every_bridged_locus() {
        let two = SingularSet::of(System::TwoLoop).unwrap();
        let one = SingularSet::of(System::OneLoop).unwrap();
        // (set, from, to, the locus, Im of the factor on the detour, the rule that decided)
        let cases = [
            // z(1 - z) = mB^2/mH^2 next to the collinear edge (bottom): a pole of the equations
            (two, at(Mass::Bottom, "224.7877", "0.005"), at(Mass::Bottom, "224.7877", "0.000118311"),
             "pp4^2*t - pp4^2 - pp4*s*t + 2*pp4*s - pp4*t^2 - s^2", 1, SideRule::Mass),
            // (u - mH^2)^2 + 16 MT^2 u = 0, the branch locus of r20 (top)
            (two, at(Mass::Top, "1265.7334", "0.995"), at(Mass::Top, "1265.7334", "0.999882386"),
             "16*pp4 + s^2 + 2*s*t - 16*s + t^2 - 16*t", 1, SideRule::Mass),
            // s = mH^4/(mH^2 - mB^2) below the grid (bottom)
            (two, at(Mass::Bottom, "125.1", "0.25"), at(Mass::Bottom, "125.0211", "0.25"),
             "pp4^2 - pp4*s + s", -1, SideRule::Mass),
            // 1 - 6z + 6z^2 = 0: independent of the mass, decided by the invariants (top)
            (two, at(Mass::Top, "125.1782", "0.45"), at(Mass::Top, "125.1782", "0.054448431"),
             "pp4^2 - 2*pp4*s - 6*pp4*t + s^2 + 6*s*t + 6*t^2", 1, SideRule::Invariants),
            // the top threshold s = 4 MT^2: s + i0
            (one, at(Mass::Top, "345", "0.005"), at(Mass::Top, "348", "0.005"), "s - 4", 1, SideRule::Mass),
        ];
        for (set, from, to, text, side, rule) in cases {
            let found = complex_path(set, &from, &to, 1).unwrap_or_else(|e| panic!("{text}: {e}"));
            assert_eq!(found.bridges.len(), 1, "{text}");
            let bridge = &found.bridges[0];
            assert_eq!((bridge.text.as_str(), bridge.side, bridge.rule), (text, side, rule));
            // the real ends, the complex vertex, the target; the vertex above the base's
            // midpoint, its imaginary part along the base
            assert_eq!(found.path.len(), 4);
            assert_eq!(found.path[3], to);
            let real = |p: &[Rational; 3]| p.iter().all(Rational::is_zero);
            assert!(real(&found.imaginary[0]) && real(&found.imaginary[2]) && real(&found.imaginary[3]));
            assert!(!real(&found.imaginary[1]) && found.imaginary[1][0].is_zero());
            set.check_complex_path(&from, &found.path, &found.imaginary).unwrap();
            // near the crossing the factor's imaginary part is its slope along the base times
            // Im lambda: on the prescribed side
            let (w, w2) = (&found.path[0], &found.path[2]);
            let k = set.factors().iter().position(|f| f.text() == text).unwrap();
            let p = set.factors()[k].restrict(w, w2);
            let rising = crate::cache::sign(&evaluate_univariate(&p, &Rational::one()));
            let v = if w[1] != w2[1] { 1 } else { 2 };
            let eta = &found.imaginary[1][v] / &(&w2[v] - &w[v]);
            assert_eq!(crate::cache::sign(&eta) * rising, side, "{text}");
            // the cells: the bridge crosses that locus only
            let (cw, cw2) = (set.signs(w), set.signs(w2));
            let differing: Vec<usize> = (0..set.len()).filter(|&j| cw[j] != cw2[j]).collect();
            assert_eq!(differing, vec![k]);
            assert_eq!(set.signs(&from), cw);
            assert_eq!(set.signs(&to), cw2);
        }
    }

    #[test]
    fn detour_triangles_are_certified() {
        // (l - 1/2) (l - 1/2 - i/4) (l - 1/2 + i/4) = (l - 1/2) ((l - 1/2)^2 + 1/16)
        let p = multiply(&[r(-1, 2), r(1, 1)], &[r(5, 16), r(-1, 1), r(1, 1)]);
        let isolated = isolate(&p, 64);
        assert!(is_simple_crossing(&p));
        // the triangle of height 1/2 holds 1/2 + i/4, the one of height 1/8 does not, below
        // the axis the conjugate root
        assert!(!triangle_is_clear(&p, &r(1, 2), Some(&isolated)));
        assert!(triangle_is_clear(&p, &r(1, 8), Some(&isolated)));
        assert!(!triangle_is_clear(&p, &r(-1, 2), Some(&isolated)));
        // without the crossing named, its root on the base is not allowed
        assert!(!triangle_is_clear(&p, &r(1, 8), None));
        // a cluster of two roots far away (l = 3 -+ 1e-6 i) does not hinder
        let tiny = r(1, 1_000_000_000_000);
        let q = multiply(&[r(-1, 2), r(1, 1)], &[&r(9, 1) + &tiny, r(-6, 1), r(1, 1)]);
        assert!(triangle_is_clear(&q, &r(1, 2), Some(&isolate(&q, 64))));
        // a double root inside the triangle does
        let d = multiply(&[r(-1, 2), r(1, 1)], &multiply(&[r(-1, 4), r(1, 1)], &[r(-1, 4), r(1, 1)]));
        assert!(!triangle_is_clear(&d, &r(1, 2), None));
        // the side of a locus at a crossing: exact, also where it vanishes
        let h = [r(-1, 2), r(1, 1)];
        assert_eq!(sign_at_root(&p, &isolated, &h), 0);
        assert_eq!(sign_at_root(&p, &isolated, &[r(-1, 3), r(1, 1)]), 1);
        assert_eq!(sign_at_root(&p, &isolated, &[r(2, 3), r(-1, 1)]), 1);
        assert_eq!(sign_at_root(&p, &isolated, &[r(-3, 5), r(1, 1)]), -1);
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
