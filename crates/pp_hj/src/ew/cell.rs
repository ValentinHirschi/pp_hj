//! Singular surfaces of the canonical systems, the cells they cut out, and the cost
//! coordinates used to rank stored boundaries as transport sources.
//!
//! # Singular surfaces
//!
//! RustFlow's canonical kernel transports along the straight segment between a stored
//! boundary and the target. It refuses a segment that meets a zero of any irreducible
//! factor of the system's retained nonzero conditions (the zeros contain every singular
//! point of the connection on every sheet), and a start or end point on such a zero.
//! [`SingularSet`] extracts exactly these factors from the loaded system with Symbolica
//! (17 for the planar family, 29 for the non-planar one at the pinned data), so the set
//! the transport is checked against is the set the kernel uses.
//!
//! # Cells
//!
//! A [`Cell`] is the sign vector of all singular factors at a point. Two points with
//! different cells cannot be joined by an admitted straight segment (some factor changes
//! sign in between); two points with equal cells usually can, but a factor of degree two
//! or more may still vanish twice on the segment, which the kernel detects and refuses.
//! In the physical region of `g g -> H g` and its crossings with `0 < b < 4`, the cell of
//! a point coincides with its [`Chamber`](super::germ::Chamber) (signs of `s`, `t`, `u`,
//! `b`, `4 - b` and, non-planar only, `4 - b + s`); the tests check this on the old Monte
//! Carlo sample and on the full legacy banks. The cell is nevertheless the criterion used
//! for source selection, so that any further surface of the systems is honoured.
//!
//! # Cost coordinates
//!
//! The kernel's step is a quarter of the distance to the nearest singular point of the
//! segment, so the number of charts of a transport from `x` to `y` is about four times
//! `integral dl / dist(l)`, and for a linear factor `P` that integral is exactly
//! `|ln P(y) - ln P(x)|`. [`SingularSet::log_coordinates`] returns `ln |P_k|` for every
//! factor; [`transport_cost`] is the largest difference over the factors, a lower bound of
//! the integral and the predictor the source selection minimises (its accuracy as a cost
//! predictor is measured by `examples/ew_kernel_bench.rs`).

use std::collections::BTreeSet;
use std::fmt;

use symbolica::atom::AtomCore;
use symbolica::domains::integer::IntegerRing;
use symbolica::domains::integer::Z;
use symbolica::domains::rational::{Q, Rational};
use symbolica::domains::rational_polynomial::RationalPolynomial;
use symbolica::poly::PolyVariable;
use symbolica::poly::factor::Factorize;
use symbolica::poly::polynomial::MultivariatePolynomial;
use symbolica_amflow::gg_hg::HiggsJetIntegralSystem;

use super::Family;
use super::germ::family_of;
use crate::{Error, Result};

/// One monomial `coefficient * s^a t^b b^c`.
#[derive(Clone, Debug)]
struct Term {
    coefficient: Rational,
    coefficient_f64: f64,
    exponents: [u32; 3],
}

/// An irreducible singular polynomial of a canonical system, in `(s, t, b)`.
#[derive(Clone, Debug)]
pub struct SingularPolynomial {
    terms: Vec<Term>,
    degree: u32,
    text: String,
}

/// Unit roundoff of binary64.
const UNIT: f64 = f64::EPSILON / 2.0;

impl SingularPolynomial {
    /// Total degree.
    pub fn degree(&self) -> u32 {
        self.degree
    }

    /// The polynomial as text, in Symbolica's notation.
    pub fn text(&self) -> &str {
        &self.text
    }

    /// Exact value at `point = (s, t, b)`.
    pub fn evaluate(&self, point: &[Rational; 3]) -> Rational {
        let mut powers: [Vec<Rational>; 3] = std::array::from_fn(|_| vec![Rational::one()]);
        let mut total = Rational::zero();
        for term in &self.terms {
            let mut value = term.coefficient.clone();
            for (variable, &exponent) in term.exponents.iter().enumerate() {
                let table = &mut powers[variable];
                while table.len() <= exponent as usize {
                    let next = table.last().expect("non-empty") * &point[variable];
                    table.push(next);
                }
                if exponent > 0 {
                    value = &value * &table[exponent as usize];
                }
            }
            total = &total + &value;
        }
        total
    }

    /// Binary64 value at `point` and a bound on its rounding error, for a point whose
    /// coordinates are the binary64 roundings of exact values.
    pub fn evaluate_f64(&self, point: &[f64; 3]) -> (f64, f64) {
        let mut value = 0.0;
        let mut magnitude = 0.0;
        for term in &self.terms {
            let mut product = term.coefficient_f64;
            for (variable, &exponent) in term.exponents.iter().enumerate() {
                if exponent > 0 {
                    product *= point[variable].powi(exponent as i32);
                }
            }
            value += product;
            magnitude += product.abs();
        }
        // Input rounding and the products cost at most 2 degree + 2 units per term, the
        // sum one unit per term; a factor two covers powi and the bound's own rounding.
        let units = (2 * self.degree + 2) as f64 + self.terms.len() as f64;
        (value, 2.0 * units * UNIT * magnitude)
    }

    /// Sign of the polynomial at the exact `point` (`f64` is its rounding): `Some(true)`
    /// for positive, `Some(false)` for negative, `None` on the surface.
    pub fn sign(&self, point: &[Rational; 3], approximate: &[f64; 3]) -> Option<bool> {
        let (value, bound) = self.evaluate_f64(approximate);
        if value.is_finite() && bound.is_finite() && value.abs() > bound {
            return Some(value > 0.0);
        }
        let exact = self.evaluate(point);
        if exact.is_zero() {
            None
        } else {
            Some(!exact.is_negative())
        }
    }

    /// `ln |P(point)|`, from the binary64 value when it is reliable and from the exact
    /// value otherwise. `-inf` on the surface.
    pub fn log_abs(&self, point: &[Rational; 3], approximate: &[f64; 3]) -> f64 {
        let (value, bound) = self.evaluate_f64(approximate);
        if value.is_finite() && bound.is_finite() && value.abs() > 8.0 * bound {
            return value.abs().ln();
        }
        log_abs_rational(&self.evaluate(point))
    }
}

/// `ln |x|` of an exact rational without overflow or underflow of binary64.
pub(crate) fn log_abs_rational(value: &Rational) -> f64 {
    if value.is_zero() {
        return f64::NEG_INFINITY;
    }
    let as_f64 = value.to_f64().abs();
    if as_f64.is_normal() {
        return as_f64.ln();
    }
    // Outside the binary64 range: logarithms of numerator and denominator separately.
    let log_integer = |text: String| -> f64 {
        let digits = text.trim_start_matches('-');
        let lead: f64 = digits[..digits.len().min(17)].parse().unwrap_or(1.0);
        lead.ln() + (digits.len().saturating_sub(17)) as f64 * std::f64::consts::LN_10
    };
    log_integer(value.numerator().to_string()) - log_integer(value.denominator().to_string())
}

/// The singular polynomials of one family.
#[derive(Clone, Debug)]
pub struct SingularSet {
    family: Family,
    polynomials: Vec<SingularPolynomial>,
}

/// The cell of a point: the signs of all singular polynomials of its family.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Cell {
    /// Family of the point.
    pub family: Family,
    /// Bit `k` set when polynomial `k` of the [`SingularSet`] is positive.
    pub signs: u64,
}

impl fmt::Display for Cell {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:?}/{:#x}", self.family, self.signs)
    }
}

impl SingularSet {
    /// Extract the singular polynomials of `system`: the distinct irreducible factors of
    /// the numerators and denominators of its nonzero conditions, normalised to a
    /// positive first coefficient.
    ///
    /// It works on the atoms the loaded system holds and uses no restricted Symbolica
    /// state: without a licence it works on any thread (measured: no abort on a thread
    /// that is not the owner of [`crate::symbolic_guard`]).
    ///
    /// # Errors
    /// [`Error::Unsupported`] when a condition is not a rational function of the three
    /// coordinates, or when there are more than 64 factors.
    pub fn of_system(system: &HiggsJetIntegralSystem) -> Result<Self> {
        let family = family_of(system);
        let coordinates = system.basis_map().coordinates;
        let canonical = system.canonical_system();
        if canonical.variables() != coordinates {
            return Err(Error::Unsupported(
                "the canonical system's variables differ from the plugin coordinates".into(),
            ));
        }
        let mut seen = BTreeSet::new();
        let mut polynomials = Vec::new();
        for condition in canonical.nonzero_conditions() {
            let fraction: RationalPolynomial<IntegerRing, u16> = condition
                .try_to_rational_polynomial(&Q, &Z, coordinates.to_vec())
                .map_err(|e| {
                    Error::Unsupported(format!(
                        "singular condition {condition} is not rational: {e}"
                    ))
                })?;
            for part in [&fraction.numerator, &fraction.denominator] {
                for (factor, _) in part.factor() {
                    if factor.is_constant() {
                        continue;
                    }
                    let polynomial = convert(&factor, &coordinates, true)?;
                    let key: Vec<(String, [u32; 3])> = polynomial
                        .terms
                        .iter()
                        .map(|t| (t.coefficient.to_string(), t.exponents))
                        .collect();
                    if seen.insert(key) {
                        polynomials.push(polynomial);
                    }
                }
            }
        }
        if polynomials.len() > 64 {
            return Err(Error::Unsupported(format!(
                "{} singular polynomials do not fit a 64-bit cell label",
                polynomials.len()
            )));
        }
        Ok(Self {
            family,
            polynomials,
        })
    }

    /// Family of the set.
    pub fn family(&self) -> Family {
        self.family
    }

    /// The polynomials, in the order of the bits of [`Cell::signs`] and of
    /// [`SingularSet::log_coordinates`].
    pub fn polynomials(&self) -> &[SingularPolynomial] {
        &self.polynomials
    }

    /// Number of polynomials.
    pub fn len(&self) -> usize {
        self.polynomials.len()
    }

    /// Whether the set is empty (never for the shipped systems).
    pub fn is_empty(&self) -> bool {
        self.polynomials.is_empty()
    }

    /// The cell of `point = (s, t, b)`.
    ///
    /// # Errors
    /// [`Error::Kinematics`] when the point lies on a singular surface, naming it.
    pub fn cell(&self, point: &[Rational; 3]) -> Result<Cell> {
        let approximate = point.clone().map(|x| x.to_f64());
        let mut signs = 0u64;
        for (index, polynomial) in self.polynomials.iter().enumerate() {
            match polynomial.sign(point, &approximate) {
                Some(true) => signs |= 1 << index,
                Some(false) => {}
                None => {
                    return Err(Error::Kinematics(format!(
                        "(s, t, b) = ({:.6e}, {:.6e}, {:.6e}) lies on the singular surface {} = 0 \
                         of the {:?} family",
                        approximate[0],
                        approximate[1],
                        approximate[2],
                        polynomial.text,
                        self.family
                    )));
                }
            }
        }
        Ok(Cell {
            family: self.family,
            signs,
        })
    }

    /// `ln |P_k(point)|` for every polynomial `k`.
    pub fn log_coordinates(&self, point: &[Rational; 3]) -> Vec<f64> {
        let approximate = point.clone().map(|x| x.to_f64());
        self.polynomials
            .iter()
            .map(|polynomial| polynomial.log_abs(point, &approximate))
            .collect()
    }
}

/// The source-selection cost of a transport between two points of one cell given by
/// their [`SingularSet::log_coordinates`]: `max_k |ln P_k(x) - ln P_k(y)|`.
pub fn transport_cost(a: &[f64], b: &[f64]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).abs())
        .fold(0.0, f64::max)
}

/// [`transport_cost`] that stops as soon as the cost exceeds `bound` (and then returns a
/// value above `bound`).
pub fn transport_cost_bounded(a: &[f64], b: &[f64], bound: f64) -> f64 {
    let mut worst = 0.0f64;
    for (x, y) in a.iter().zip(b) {
        worst = worst.max((x - y).abs());
        if worst > bound {
            return worst;
        }
    }
    worst
}

/// An exact polynomial in `(s, t, b)` with integer coefficients from an expression, kept
/// with its sign (used for the radicands of the projection's square roots).
///
/// # Errors
/// [`Error::Unsupported`] when the expression is not a polynomial in the coordinates.
pub(crate) fn polynomial_from_atom(
    atom: &symbolica::atom::Atom,
    coordinates: &[symbolica::atom::Symbol; 3],
    normalize: bool,
) -> Result<SingularPolynomial> {
    let polynomial: MultivariatePolynomial<IntegerRing, u16> = atom
        .try_to_polynomial(&Z, coordinates.to_vec())
        .map_err(|e| Error::Unsupported(format!("{atom} is not a polynomial: {e}")))?;
    if polynomial.get_vars_ref().len() > 3 {
        return Err(Error::Unsupported(format!(
            "{atom} depends on symbols other than s, t, b"
        )));
    }
    convert(&polynomial, coordinates, normalize)
}

fn convert(
    factor: &MultivariatePolynomial<IntegerRing, u16>,
    coordinates: &[symbolica::atom::Symbol; 3],
    normalize: bool,
) -> Result<SingularPolynomial> {
    let slots: Vec<usize> = factor
        .get_vars_ref()
        .iter()
        .map(|variable| match variable {
            PolyVariable::Symbol(symbol) => coordinates
                .iter()
                .position(|c| c == symbol)
                .ok_or_else(|| Error::Unsupported("singular factor in an unknown symbol".into())),
            _ => Err(Error::Unsupported(
                "singular factor in a non-symbol variable".into(),
            )),
        })
        .collect::<Result<_>>()?;
    let mut terms: Vec<Term> = factor
        .into_iter()
        .map(|monomial| {
            let mut exponents = [0u32; 3];
            for (slot, &exponent) in slots.iter().zip(monomial.exponents) {
                exponents[*slot] += u32::from(exponent);
            }
            let coefficient = Rational::from(monomial.coefficient.clone());
            Term {
                coefficient_f64: coefficient.to_f64(),
                coefficient,
                exponents,
            }
        })
        .collect();
    terms.sort_by(|a, b| b.exponents.cmp(&a.exponents));
    if normalize && terms.first().is_some_and(|t| t.coefficient.is_negative()) {
        for term in &mut terms {
            term.coefficient = -term.coefficient.clone();
            term.coefficient_f64 = -term.coefficient_f64;
        }
    }
    let degree = terms
        .iter()
        .map(|t| t.exponents.iter().sum::<u32>())
        .max()
        .unwrap_or(0);
    let names = ["s", "t", "b"];
    let text = terms
        .iter()
        .map(|t| {
            let mut parts = vec![t.coefficient.to_string()];
            for (name, &e) in names.iter().zip(&t.exponents) {
                match e {
                    0 => {}
                    1 => parts.push((*name).to_owned()),
                    _ => parts.push(format!("{name}^{e}")),
                }
            }
            parts.join("*")
        })
        .collect::<Vec<_>>()
        .join(" + ");
    Ok(SingularPolynomial {
        terms,
        degree,
        text,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ew::germ::{Chamber, plugin_kind};
    use crate::ew::transport::NAMESPACE;

    fn r(n: i64, d: i64) -> Rational {
        Rational::from((n, d))
    }

    #[test]
    fn singular_sets_match_the_kernel_and_the_chambers() {
        crate::data::install();
        for (family, count) in [(Family::Planar, 17), (Family::Nonplanar, 29)] {
            let system = HiggsJetIntegralSystem::load(plugin_kind(family), NAMESPACE).unwrap();
            let set = SingularSet::of_system(&system).unwrap();
            let kernel = system.canonical_system().kernel().unwrap();
            assert_eq!(set.len(), kernel.singular_polynomials());
            assert_eq!(set.len(), count);
            let mut degrees: Vec<usize> = set
                .polynomials()
                .iter()
                .map(|p| p.degree() as usize)
                .collect();
            let mut theirs = kernel.singular_degrees();
            degrees.sort_unstable();
            theirs.sort_unstable();
            assert_eq!(degrees, theirs);
            // Physical points of the four crossings at both mass ratios: equal chambers
            // imply equal cells on a grid of points.
            for b in [r(13074, 5399), r(14631, 7775)] {
                let mut by_chamber = std::collections::BTreeMap::new();
                for &s in &[3.0f64, 4.5, 12.0, 155.0, 1000.0, 20000.0] {
                    for &x in &[1e-9, 1e-4, 0.01, 0.3, 0.5, 0.7, 0.99, 1.0 - 1e-6] {
                        let s = Rational::try_from(s).unwrap();
                        if s <= b {
                            continue;
                        }
                        let span = &s - &b;
                        let t = -(&span * &Rational::try_from(x).unwrap());
                        let u = &(&b - &s) - &t;
                        let crossed = [
                            [s.clone(), u.clone(), b.clone()],
                            [s.clone(), t.clone(), b.clone()],
                            [u.clone(), t.clone(), b.clone()],
                            [t.clone(), s.clone(), b.clone()],
                        ];
                        for point in &crossed {
                            let chamber = Chamber::of(family, point).unwrap();
                            let cell = set.cell(point).unwrap();
                            let previous = by_chamber.entry(chamber).or_insert(cell);
                            assert_eq!(*previous, cell, "{family:?} {point:?}");
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn exact_and_binary_evaluation_agree() {
        crate::data::install();
        let system =
            HiggsJetIntegralSystem::load(plugin_kind(Family::Nonplanar), NAMESPACE).unwrap();
        let set = SingularSet::of_system(&system).unwrap();
        let point = [
            r(7971503245, 51071474),
            r(-2233407629, 25953770),
            r(13074, 5399),
        ];
        let approximate = point.clone().map(|x| x.to_f64());
        for polynomial in set.polynomials() {
            let exact = polynomial.evaluate(&point).to_f64();
            let (value, bound) = polynomial.evaluate_f64(&approximate);
            assert!((value - exact).abs() <= bound, "{}", polynomial.text());
            assert_eq!(polynomial.sign(&point, &approximate), Some(exact > 0.0));
        }
        // On the surface 4 - b + s = 0 the cell does not exist.
        let surface = [&r(13074, 5399) - &r(4, 1), r(-86, 1), r(13074, 5399)];
        assert!(matches!(set.cell(&surface), Err(Error::Kinematics(_))));
        assert_eq!(transport_cost(&[0.0, 1.0], &[0.5, -1.0]), 2.0);
        assert!(transport_cost_bounded(&[0.0, 1.0, 9.0], &[0.5, -1.0, 0.0], 1.5) > 1.5);
        assert!((log_abs_rational(&r(-3, 7)) - (3.0f64 / 7.0).ln()).abs() < 1e-15);
    }
}
