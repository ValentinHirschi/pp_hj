//! The generated data files of the QCD amplitudes (written by the `pp_hj_qcd_data` tool
//! from the plain-text export of the old implementation; see `data/qcd/README.md`), and
//! exact rational functions of the master coordinates.

use serde::{Deserialize, Serialize};
use symbolica::domains::rational::Rational;

use crate::cache::parse_rational;
use crate::{Error, Result};

/// A polynomial in the master coordinates `(s, t, pp4)` (in units of the loop mass
/// squared), as monomials `[coefficient, a, b, c]` meaning `coefficient s^a t^b pp4^c`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PolynomialRecord(pub Vec<(String, u32, u32, u32)>);

/// A rational function of `(s, t, pp4)`, with its text for reference.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RationalFunctionRecord {
    pub text: String,
    pub numerator: PolynomialRecord,
    pub denominator: PolynomialRecord,
}

/// A polynomial with exact coefficients, evaluated exactly.
#[derive(Clone, Debug)]
pub struct Polynomial {
    terms: Vec<(Rational, [u32; 3])>,
}

impl Polynomial {
    pub fn from_record(record: &PolynomialRecord) -> Result<Polynomial> {
        let terms = record
            .0
            .iter()
            .map(|(c, a, b, d)| Ok((parse_rational(c)?, [*a, *b, *d])))
            .collect::<Result<Vec<_>>>()?;
        Ok(Polynomial { terms })
    }

    /// The exact value at `(s, t, pp4)`.
    pub fn evaluate(&self, point: &[Rational; 3]) -> Rational {
        let mut total = Rational::zero();
        for (coefficient, exponents) in &self.terms {
            let mut value = coefficient.clone();
            for (x, &e) in point.iter().zip(exponents) {
                if e > 0 {
                    value = &value * &x.pow(u64::from(e));
                }
            }
            total = &total + &value;
        }
        total
    }
}

/// A rational function of `(s, t, pp4)`, evaluated exactly.
#[derive(Clone, Debug)]
pub struct RationalFunction {
    pub text: String,
    numerator: Polynomial,
    denominator: Polynomial,
}

impl RationalFunction {
    pub fn from_record(record: &RationalFunctionRecord) -> Result<RationalFunction> {
        Ok(RationalFunction {
            text: record.text.clone(),
            numerator: Polynomial::from_record(&record.numerator)?,
            denominator: Polynomial::from_record(&record.denominator)?,
        })
    }

    /// The exact value at `(s, t, pp4)`.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] at a pole.
    pub fn evaluate(&self, point: &[Rational; 3]) -> Result<Rational> {
        let d = self.denominator.evaluate(point);
        if d.is_zero() {
            return Err(Error::InvalidInput(format!(
                "the point lies on a pole of {}",
                self.text
            )));
        }
        Ok(&self.numerator.evaluate(point) / &d)
    }
}

/// A phase `i^(constant + sum_j exponent_j n(R_j))` with `n(R) = 1` where the rational
/// function `R` is negative and `0` where it is positive (the ratio of principal square
/// roots that restores the root conventions of the masters, see
/// [`super::masters`]).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct PhaseRecord {
    /// The constant power of `i` (0..=3).
    pub constant: u8,
    /// `(index into the sign functions, exponent)`.
    pub factors: Vec<(usize, i32)>,
}

/// A label `(family, index, permutation)` of a master of the old code's DiffExp basis.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BasisLabelRecord {
    pub family: String,
    pub index: u16,
    pub perm: String,
}

/// A one-loop master value: `phase * coefficient * basis[basis]`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct OneLoopTargetRecord {
    pub index: u16,
    pub perm: String,
    pub basis: usize,
    pub coefficient: String,
    pub phase: PhaseRecord,
}

/// One term of a two-loop master value: `sum_j eps^j c_j` times the phase-corrected
/// basis vector `basis`. `c_j` is an exact rational `p/q` or `#n`, the `n`-th entry of
/// [`TwoLoopRecord::coefficients`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TwoLoopTermRecord {
    pub basis: usize,
    pub orders: Vec<String>,
}

/// A two-loop master value.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TwoLoopTargetRecord {
    pub family: String,
    pub index: u16,
    pub perm: String,
    pub terms: Vec<TwoLoopTermRecord>,
}

/// A principal square root `name = Sqrt[radicand]` used by the rule coefficients.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RootRecord {
    pub name: String,
    pub radicand: RationalFunctionRecord,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct OneLoopRecord {
    pub basis: Vec<BasisLabelRecord>,
    pub targets: Vec<OneLoopTargetRecord>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TwoLoopRecord {
    pub basis: Vec<BasisLabelRecord>,
    pub basis_phases: Vec<PhaseRecord>,
    /// Coefficient expressions in Symbolica syntax, in `s, t, pp4` and the root names.
    pub coefficients: Vec<String>,
    pub targets: Vec<TwoLoopTargetRecord>,
}

/// `MS(He, ., k, p) = sign * MS(O, first, i, p) * MS(O, second, j, p) * (m_first^2/m_second^2)^(-eps)`
/// with `first, second = bottom, top` for `topbottom` and `top, bottom` for `bottomtop`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HeFactorRecord {
    pub index: u16,
    pub sign: i8,
    pub first: u16,
    pub second: u16,
}

/// The data of evaluator #1 (DiffExp vectors to the `MS` values of the amplitudes).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MastersRecord {
    pub schema: String,
    pub provenance: String,
    pub sign_functions: Vec<RationalFunctionRecord>,
    pub roots: Vec<RootRecord>,
    pub one_loop: OneLoopRecord,
    pub two_loop: TwoLoopRecord,
    pub he: Vec<HeFactorRecord>,
}

/// The schema name of [`MastersRecord`].
pub const MASTERS_SCHEMA: &str = "pp_hj-qcd-masters-v1";

/// The scale and phase kernel `pi^pi_power exp(eps sum_i n_i L_i) Gamma(1 - eps)^gamma`
/// with `L = (ln 2, gamma_E, ln pi, ln m_t^2, ln m_b^2, ln mu^2)` (masses and `mu` in GeV)
/// that multiplies a group of terms of an amplitude.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub struct KernelRecord {
    pub pi_power: i32,
    /// Exact rationals `p/q`: multiples of `ln 2, gamma_E, ln pi, ln mt^2, ln mb^2, ln mu^2`.
    pub exponents: [String; 6],
    pub gamma: u32,
}

/// One coefficient of an amplitude: form factor `ff` of `piece` gets
/// `kernel(eps) * eps^eps_power * ln(mu^2)^log_power * nq^nq * Kmos^kmos * Kyos^kyos * c * MS(master, order)`,
/// where `c` is the `coefficient`-th output of the compiled coefficients.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AmplitudeTermRecord {
    pub ff: u8,
    pub piece: String,
    pub kernel: usize,
    pub eps_power: i32,
    pub log_power: u32,
    pub nq: u32,
    pub kmos: u32,
    pub kyos: u32,
    /// `fam,mass,index,perm` (empty for a term without master).
    pub master: String,
    pub order: u8,
    pub coefficient: usize,
}

/// The amplitude of one channel at one loop order.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AmplitudeRecord {
    pub schema: String,
    pub provenance: String,
    pub set: String,
    pub loops: u8,
    pub form_factors: u8,
    /// Evaluator inputs, in order (`s, t, u, pp4, mt, mb, lmt, lmb` and root names).
    pub parameters: Vec<String>,
    /// Roots: `(name, radicand)` with radicands in `s, t, u, pp4, mt, mb` (GeV).
    pub roots: Vec<(String, String)>,
    pub kernels: Vec<KernelRecord>,
    /// Coefficient expressions in Symbolica syntax.
    pub coefficients: Vec<String>,
    pub terms: Vec<AmplitudeTermRecord>,
}

/// The schema name of [`AmplitudeRecord`].
pub const AMPLITUDE_SCHEMA: &str = "pp_hj-qcd-amplitude-v1";

/// A DiffExp vector of the old cache or grid at one point (test data): `values[i][k]` is
/// the `eps^k` coefficient of basis master `i` as decimal `(re, im)`, `errors` the old
/// solver's estimates (may be empty).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DiffExpVectorRecord {
    /// `s, t, pp4` in units of the loop mass squared, exact.
    pub point: [String; 3],
    pub values: Vec<Vec<(String, String)>>,
    pub errors: Vec<Vec<String>>,
}

/// `MS` values computed by the old code (test data): `(fam,mass,index,perm,k, re, im)`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MasterValuesRecord {
    pub values: Vec<(String, String, String)>,
}
