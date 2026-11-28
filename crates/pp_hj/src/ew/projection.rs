//! Projection of the transported masters onto the four electroweak form factors with a
//! compiled Symbolica evaluator, and propagation of every error to the amplitude.
//!
//! # What is evaluated
//!
//! RustFlow's `generic-form-factors.json` (embedded through [`crate::data`]) writes each
//! form factor as `F_i = N sum_w c_w(s, t, b, r_1..r_14) m_w`, where `m_w` is one
//! epsilon coefficient of one master of the planar family at crossing 1..4 or of the
//! non-planar family at crossing 2..4, the 2,470 coefficients `c_w` are rational
//! functions of the physical point and of 14 square roots `r_k` (with an `i0` side
//! rule), and `N = -1 / (mV^4 (4 pi)^4)`. [`Projection`] parses the coefficients once,
//! compiles them into one Symbolica [`ExpressionEvaluator`] and evaluates it in
//! double-double arithmetic ([`Arithmetic::Double`]) or MPFR ([`Arithmetic::Multiple`]);
//! no symbolic work happens per call. The square roots are evaluated from radicands
//! computed exactly in rational arithmetic, with the side rule of RustFlow's projector
//! (principal root; negated when the radicand is negative and its `i0` slope is
//! negative).
//!
//! # Errors
//!
//! Three contributions are bounded per form factor and per helicity class:
//!
//! * **masters**: `|N| sum_m |sum_i w_ci c_im| err_m`, with `err_m` the absolute error
//!   estimate of each master value (the transport's, including that of its stored source)
//!   and `w_ci` the helicity-class weights of [`crate::tensor::helicity_weights`];
//! * **coefficients**: the rounding of the compiled evaluation. In double-double it is
//!   estimated from a binary64 evaluation of the same program: rounding errors scale with
//!   the unit roundoff, so `|c_64 - c_dd| 2^-53` (times a safety factor 8) estimates the
//!   double-double error. When the binary64 value is meaningless (relative difference
//!   above 1e-2, i.e. a condition number beyond 1e14), the coefficient is flagged
//!   ill-conditioned and its error is taken as its own size, which forces an MPFR
//!   projection when it matters. In MPFR at `p` bits the evaluation at `p / 2` bits
//!   (double-double below 213 bits) plays the role of the binary64 one;
//! * **accumulation**: `(n + 2) u sum_w |c_w m_w|` for the sums.
//!
//! The amplitude error in the helicity-summed Gram norm is
//! `sqrt(sum_class dH_c^2) / sqrt(sum_class |H_c|^2)` with `H_c = sum_i w_ci F_i`
//! (`||A||^2 = (s t u / 4) sum_c |H_c|^2`), which is what
//! [`crate::matrix_element::FormFactorProvider::form_factors_estimated`] reports.

use std::sync::{Arc, Mutex, OnceLock};
use std::time::{Duration, Instant};

use serde::Deserialize;
use symbolica::atom::{Atom, AtomCore};
use symbolica::domains::float::{Complex, DoubleFloat, Float, Real, RealLike};
use symbolica::domains::rational::Rational;
use symbolica::evaluate::ExpressionEvaluator;

use super::cell::{SingularPolynomial, polynomial_from_atom};
use crate::kinematics::Mandelstam;
use crate::tensor::helicity_weights;
use crate::{Error, Result};

/// RustFlow's form-factor document, embedded a second time because `crate::data` keeps
/// its copy private to the installation into RustFlow.
const DOCUMENT: &str = include_str!("../../../../data/gg_hg/generic-form-factors.json");

/// Symbolica namespace of the parsed coefficients (separate from the systems').
const PARSE_NAMESPACE: &str = "pp_hj_projection";

/// Horner iterations of the evaluator optimisation. Four iterations cut the operation
/// count and the double-double evaluation time by about a quarter against one, for a
/// one-time construction of a few seconds.
pub const HORNER_ITERATIONS: usize = 4;

/// Number of master vectors the projection reads, in the order of
/// [`super::transport::NEEDED`].
pub const SLOTS: usize = 7;

/// Unit roundoff of double-double arithmetic (106-bit significand).
const DOUBLE_DOUBLE_UNIT: f64 = 1.232595164407831e-32; // 2^-106
/// Unit roundoff of binary64.
const BINARY64_UNIT: f64 = f64::EPSILON / 2.0;
/// MPFR evaluators kept for reuse (each holds tens of MB; a new one costs tens of ms).
const MULTIPLE_POOL: usize = 4;
/// Safety factor on rounding estimates obtained from comparing two precisions.
const ROUNDING_SAFETY: f64 = 8.0;

#[derive(Deserialize)]
struct Document {
    schema: String,
    coordinates: Vec<String>,
    normalization: String,
    crossings: Vec<Vec<String>>,
    roots: Vec<RootRecord>,
    rows: Vec<Vec<WeightRecord>>,
}

#[derive(Deserialize)]
struct RootRecord {
    name: String,
    radicand: String,
    i0_slope: String,
}

#[derive(Deserialize)]
struct WeightRecord {
    family: String,
    permutation: usize,
    index: usize,
    epsilon: usize,
    coefficient: String,
}

/// One coefficient of the projection: form factor `row` gets `c * m[slot][epsilon][index]`.
#[derive(Clone, Copy, Debug)]
struct Weight {
    row: usize,
    slot: usize,
    epsilon: usize,
    index: usize,
}

/// A distinct master value and the coefficients that multiply it.
#[derive(Clone, Debug)]
struct MasterUse {
    slot: usize,
    epsilon: usize,
    index: usize,
    weights: Vec<usize>,
}

/// A square root of the coefficients with its side rule.
#[derive(Clone, Debug)]
struct CoefficientRoot {
    radicand: SingularPolynomial,
    negative_slope: bool,
}

/// Working arithmetic of a projection.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Arithmetic {
    /// Double-double (106-bit significand), the production arithmetic.
    Double,
    /// MPFR with the given number of bits (at least 107).
    Multiple(u32),
}

/// The master values of one family at one crossing, as stored in a RustFlow boundary:
/// `coefficients[epsilon][index]` and absolute error estimates of the same shape.
#[derive(Clone, Copy, Debug)]
pub struct MasterValues<'a> {
    /// Values, epsilon orders 0..=4.
    pub coefficients: &'a [Vec<Complex<Float>>],
    /// Absolute error estimates of the values.
    pub errors: &'a [Vec<Float>],
}

/// The form factors at one point and the composition of their error estimate.
#[derive(Clone, Debug)]
pub struct Projected {
    /// `F1..F4` in the normalisation of the old `expew.wls` (see [`crate::types`]), at
    /// the precision of the arithmetic used.
    pub values: [Complex<Float>; 4],
    /// Estimated absolute error of each form factor (masters plus arithmetic).
    pub absolute_errors: [f64; 4],
    /// The part of `absolute_errors` due to the master errors.
    pub master_errors: [f64; 4],
    /// The part of `absolute_errors` due to the arithmetic of the projection.
    pub rounding_errors: [f64; 4],
    /// Estimated relative error of the amplitude in the helicity-summed Gram norm.
    pub relative_error: f64,
    /// The part of `relative_error` due to the master errors.
    pub master_relative_error: f64,
    /// The part of `relative_error` due to the arithmetic of the projection.
    pub rounding_relative_error: f64,
    /// The master part of the relative error from each of the seven master vectors.
    pub slot_relative_errors: [f64; SLOTS],
    /// `log10(sum_w |c_w m_w| / |F_i|)`: decimal digits lost to cancellation in each sum.
    pub cancellation_digits: [f64; 4],
    /// Whether some coefficient's rounding could not be estimated in this arithmetic.
    pub ill_conditioned: bool,
    /// Bits of the arithmetic (106 for double-double).
    pub bits: u32,
}

/// The compiled projection. Construction parses and compiles the 2,470 coefficients
/// (seconds); evaluation is numerical only and safe from any number of threads.
pub struct Projection {
    weights: Vec<Weight>,
    masters: Vec<MasterUse>,
    roots: Vec<CoefficientRoot>,
    template: ExpressionEvaluator<Complex<Rational>>,
    binary64: Mutex<Vec<ExpressionEvaluator<Complex<f64>>>>,
    double: Mutex<Vec<ExpressionEvaluator<Complex<DoubleFloat>>>>,
    multiple: Mutex<Vec<(u32, ExpressionEvaluator<Complex<Float>>)>>,
    build_time: Duration,
    operations: usize,
}

static SHARED: OnceLock<std::result::Result<Arc<Projection>, String>> = OnceLock::new();

/// Check on the embedded document that no form-factor coefficient refers to the first
/// non-planar crossing, whose masters are therefore never transported.
///
/// # Errors
/// [`Error::Unsupported`] when one does, or the document cannot be read.
pub fn check_first_nonplanar_crossing_unused() -> Result<()> {
    #[derive(Deserialize)]
    struct Rows {
        rows: Vec<Vec<Reference>>,
    }
    #[derive(Deserialize)]
    struct Reference {
        family: String,
        permutation: usize,
    }
    let rows: Rows = serde_json::from_str(DOCUMENT)
        .map_err(|e| Error::Unsupported(format!("form-factor document: {e}")))?;
    let used = rows
        .rows
        .iter()
        .flatten()
        .filter(|w| w.family == "NP_EW1" && w.permutation == 1)
        .count();
    if used > 0 {
        return Err(Error::Unsupported(format!(
            "{used} form-factor coefficients refer to the first non-planar crossing, which is \
             not transported"
        )));
    }
    Ok(())
}

/// A borrowed evaluator that returns to its pool when dropped.
struct Pooled<'a, E> {
    pool: &'a Mutex<Vec<E>>,
    evaluator: Option<E>,
}

impl<E> Drop for Pooled<'_, E> {
    fn drop(&mut self) {
        if let Some(evaluator) = self.evaluator.take()
            && let Ok(mut pool) = self.pool.lock()
        {
            pool.push(evaluator);
        }
    }
}

fn take<'a, E>(pool: &'a Mutex<Vec<E>>, make: impl FnOnce() -> E) -> Pooled<'a, E> {
    let existing = pool.lock().ok().and_then(|mut p| p.pop());
    Pooled {
        pool,
        evaluator: Some(existing.unwrap_or_else(make)),
    }
}

fn magnitude_dd(value: &Complex<DoubleFloat>) -> f64 {
    value.re.to_f64().hypot(value.im.to_f64())
}

fn magnitude_float(value: &Complex<Float>) -> f64 {
    value.re.to_f64().hypot(value.im.to_f64())
}

impl Projection {
    /// The process-wide projection, built on first use by the calling thread.
    ///
    /// # Errors
    /// As [`Projection::new`]; a failed construction is remembered.
    pub fn shared() -> Result<Arc<Projection>> {
        SHARED
            .get_or_init(|| {
                Projection::new(HORNER_ITERATIONS)
                    .map(Arc::new)
                    .map_err(|e| e.to_string())
            })
            .clone()
            .map_err(Error::Unsupported)
    }

    /// Parse and compile the projection with the given number of Horner iterations.
    ///
    /// # Errors
    /// [`Error::Unsupported`] when the embedded document does not have the expected
    /// schema, coordinates, normalisation or crossings, refers to the first non-planar
    /// crossing (whose masters are not computed), or cannot be compiled.
    pub fn new(horner_iterations: usize) -> Result<Self> {
        let watch = Instant::now();
        let document: Document = serde_json::from_str(DOCUMENT)
            .map_err(|e| Error::Unsupported(format!("form-factor document: {e}")))?;
        if document.schema != "rustflow-gg-hg-generic-form-factors-v1"
            || document.coordinates != ["s", "t", "b"]
            || document.normalization != "-1/(mV2^2*(4*pi)^4)"
            || document.rows.len() != 4
            || document.roots.len() != 14
            || document.crossings
                != [
                    ["s", "b-s-t", "b"],
                    ["s", "t", "b"],
                    ["b-s-t", "t", "b"],
                    ["t", "s", "b"],
                ]
        {
            return Err(Error::Unsupported(
                "the embedded form-factor document has an unexpected layout".into(),
            ));
        }
        let parse = |text: &str| {
            Atom::parse(text, PARSE_NAMESPACE.to_owned(), Default::default())
                .map_err(|e| Error::Unsupported(format!("form-factor coefficient: {e}")))
        };
        let symbol = |name: &str| -> Result<symbolica::atom::Symbol> {
            match parse(name)?.as_view() {
                symbolica::atom::AtomView::Var(v) => Ok(v.get_symbol()),
                _ => Err(Error::Unsupported(format!("{name} is not a symbol"))),
            }
        };
        let coordinates = [symbol("s")?, symbol("t")?, symbol("b")?];
        let mut params: Vec<Atom> = coordinates.iter().map(|&c| Atom::var(c)).collect();
        let mut roots = Vec::with_capacity(14);
        for (k, root) in document.roots.iter().enumerate() {
            if root.name != format!("ffroot{}", k + 1) {
                return Err(Error::Unsupported(format!(
                    "unexpected root name {}",
                    root.name
                )));
            }
            params.push(Atom::var(symbol(&root.name)?));
            let radicand = polynomial_from_atom(&parse(&root.radicand)?, &coordinates, false)?;
            let negative_slope = match root.i0_slope.as_str() {
                "-1" => true,
                "0" => false,
                other => {
                    return Err(Error::Unsupported(format!(
                        "unexpected i0 slope {other} of {}",
                        root.name
                    )));
                }
            };
            roots.push(CoefficientRoot {
                radicand,
                negative_slope,
            });
        }
        let imaginary = parse("imaginary_unit")?;
        let mut weights = Vec::new();
        let mut coefficients = Vec::new();
        for (row, records) in document.rows.iter().enumerate() {
            for record in records {
                let slot = match (record.family.as_str(), record.permutation) {
                    ("Planar_EW1", p @ 1..=4) => p - 1,
                    ("NP_EW1", p @ 2..=4) => p + 2,
                    ("NP_EW1", 1) => {
                        return Err(Error::Unsupported(
                            "the form factors depend on the first non-planar crossing, whose \
                             masters are not computed"
                                .into(),
                        ));
                    }
                    (family, permutation) => {
                        return Err(Error::Unsupported(format!(
                            "unknown master {family} permutation {permutation}"
                        )));
                    }
                };
                let dimension = if slot < 4 { 48 } else { 61 };
                if record.index >= dimension || record.epsilon > 4 {
                    return Err(Error::Unsupported(
                        "form-factor master index out of range".into(),
                    ));
                }
                weights.push(Weight {
                    row,
                    slot,
                    epsilon: record.epsilon,
                    index: record.index,
                });
                coefficients.push(
                    parse(&record.coefficient)?
                        .replace(imaginary.clone())
                        .with(Atom::i()),
                );
            }
        }
        let mut masters: Vec<MasterUse> = Vec::new();
        let mut position = std::collections::HashMap::new();
        for (w, weight) in weights.iter().enumerate() {
            let key = (weight.slot, weight.epsilon, weight.index);
            let entry = *position.entry(key).or_insert_with(|| {
                masters.push(MasterUse {
                    slot: weight.slot,
                    epsilon: weight.epsilon,
                    index: weight.index,
                    weights: Vec::new(),
                });
                masters.len() - 1
            });
            masters[entry].weights.push(w);
        }
        let template = Atom::evaluator_multiple(&coefficients, &params)
            .horner_iterations(horner_iterations)
            .cores(1)
            .build()
            .map_err(|e| Error::Unsupported(format!("form-factor evaluator: {e:?}")))?;
        let count = template.count_operations();
        let operations = count.additions + count.multiplications + count.inversions;
        Ok(Self {
            weights,
            masters,
            roots,
            template,
            binary64: Mutex::new(Vec::new()),
            double: Mutex::new(Vec::new()),
            multiple: Mutex::new(Vec::new()),
            build_time: watch.elapsed(),
            operations,
        })
    }

    /// Number of coefficients.
    pub fn len(&self) -> usize {
        self.weights.len()
    }

    /// Whether there are no coefficients (never for the embedded document).
    pub fn is_empty(&self) -> bool {
        self.weights.is_empty()
    }

    /// Wall time of the construction.
    pub fn build_time(&self) -> Duration {
        self.build_time
    }

    /// Arithmetic operations of the compiled program.
    pub fn operations(&self) -> usize {
        self.operations
    }

    fn make_binary64(&self) -> ExpressionEvaluator<Complex<f64>> {
        self.template
            .clone()
            .map_coeff(&|c| Complex::new(c.re.to_f64(), c.im.to_f64()))
    }

    fn make_double(&self) -> ExpressionEvaluator<Complex<DoubleFloat>> {
        self.template
            .clone()
            .map_coeff(&|c| Complex::new(DoubleFloat::from(&c.re), DoubleFloat::from(&c.im)))
    }

    fn make_multiple(&self, bits: u32) -> ExpressionEvaluator<Complex<Float>> {
        self.template.clone().map_coeff_with_prec(
            &|c| {
                Complex::new(
                    c.re.to_multi_prec_float(bits),
                    c.im.to_multi_prec_float(bits),
                )
            },
            bits,
        )
    }

    /// Exact radicands of the 14 coefficient roots at `point`.
    fn radicands(&self, point: &[Rational; 3]) -> Result<Vec<Rational>> {
        self.roots
            .iter()
            .map(|root| {
                let value = root.radicand.evaluate(point);
                if value.is_zero() {
                    Err(Error::Kinematics(format!(
                        "the form-factor root sqrt({}) has a branch point at (s, t, b) = \
                         ({:.6e}, {:.6e}, {:.6e})",
                        root.radicand.text(),
                        point[0].to_f64(),
                        point[1].to_f64(),
                        point[2].to_f64()
                    )))
                } else {
                    Ok(value)
                }
            })
            .collect()
    }

    /// The 2,470 coefficients at `point = (s, t, b)` in double-double and in binary64
    /// (the latter for the rounding estimate).
    fn coefficients_double(
        &self,
        point: &[Rational; 3],
        radicands: &[Rational],
    ) -> (Vec<Complex<DoubleFloat>>, Vec<Complex<f64>>) {
        let zero_dd = DoubleFloat::from(0.0);
        let mut params: Vec<Complex<DoubleFloat>> = point
            .iter()
            .map(|x| Complex::new(DoubleFloat::from(x), zero_dd))
            .collect();
        for (root, radicand) in self.roots.iter().zip(radicands) {
            let magnitude = DoubleFloat::from(&radicand.abs()).sqrt();
            let value = if radicand.is_negative() {
                let imaginary = if root.negative_slope {
                    -magnitude
                } else {
                    magnitude
                };
                Complex::new(zero_dd, imaginary)
            } else {
                Complex::new(magnitude, zero_dd)
            };
            params.push(value);
        }
        let params64: Vec<Complex<f64>> = params
            .iter()
            .map(|c| Complex::new(c.re.to_f64(), c.im.to_f64()))
            .collect();
        let n = self.weights.len();
        let mut double = vec![Complex::new(zero_dd, zero_dd); n];
        let mut binary = vec![Complex::new(0.0, 0.0); n];
        {
            let mut evaluator = take(&self.double, || self.make_double());
            evaluator
                .evaluator
                .as_mut()
                .expect("present until dropped")
                .evaluate(&params, &mut double);
        }
        {
            let mut evaluator = take(&self.binary64, || self.make_binary64());
            evaluator
                .evaluator
                .as_mut()
                .expect("present until dropped")
                .evaluate(&params64, &mut binary);
        }
        (double, binary)
    }

    fn coefficients_multiple(
        &self,
        point: &[Rational; 3],
        radicands: &[Rational],
        bits: u32,
    ) -> Vec<Complex<Float>> {
        let zero = Float::new(bits);
        let mut params: Vec<Complex<Float>> = point
            .iter()
            .map(|x| Complex::new(x.to_multi_prec_float(bits), zero.clone()))
            .collect();
        for (root, radicand) in self.roots.iter().zip(radicands) {
            let magnitude = radicand.abs().to_multi_prec_float(bits).sqrt();
            let value = if radicand.is_negative() {
                let imaginary = if root.negative_slope {
                    -magnitude
                } else {
                    magnitude
                };
                Complex::new(zero.clone(), imaginary)
            } else {
                Complex::new(magnitude, zero.clone())
            };
            params.push(value);
        }
        let n = self.weights.len();
        let mut out = vec![Complex::new(zero.clone(), zero.clone()); n];
        let existing = self.multiple.lock().ok().and_then(|mut pool| {
            pool.iter()
                .position(|(b, _)| *b == bits)
                .map(|position| pool.swap_remove(position).1)
        });
        let mut evaluator = existing.unwrap_or_else(|| self.make_multiple(bits));
        evaluator.evaluate(&params, &mut out);
        // MPFR evaluators are cheap to rebuild (tens of milliseconds) but hold tens of
        // MB each; keep only a few.
        if let Ok(mut pool) = self.multiple.lock()
            && pool.len() < MULTIPLE_POOL
        {
            pool.push((bits, evaluator));
        }
        out
    }

    /// The form factors at the physical point `point = (s, t, b)` (units of `mV^2`) for
    /// `mV^2 = mv2` GeV^2 from the master values of the seven needed vectors, with the
    /// error composition described in the module documentation.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for masters of the wrong shape or a non-positive `mv2` or
    /// too few MPFR bits, [`Error::Kinematics`] when a coefficient root has a branch point
    /// at the point or the point is degenerate.
    pub fn evaluate(
        &self,
        point: &[Rational; 3],
        mv2: &Rational,
        masters: &[MasterValues<'_>; SLOTS],
        arithmetic: Arithmetic,
    ) -> Result<Projected> {
        for (slot, values) in masters.iter().enumerate() {
            let dimension = if slot < 4 { 48 } else { 61 };
            if values.coefficients.len() < 5
                || values.errors.len() < 5
                || values.coefficients[..5]
                    .iter()
                    .any(|row| row.len() != dimension)
                || values.errors[..5].iter().any(|row| row.len() != dimension)
            {
                return Err(Error::InvalidInput(format!(
                    "master vector {slot} does not hold five epsilon orders of {dimension} masters"
                )));
            }
        }
        if mv2.is_zero() || mv2.is_negative() {
            return Err(Error::InvalidInput("mV^2 must be positive".into()));
        }
        let [s, t, b] = point;
        let u = &(b - s) - t;
        let (s64, t64, u64) = (s.to_f64(), t.to_f64(), u.to_f64());
        if !(s64 * t64 * u64).is_normal() {
            return Err(Error::Kinematics(format!(
                "degenerate point (s, t, u) = ({s64:.6e}, {t64:.6e}, {u64:.6e}) for the projection"
            )));
        }
        let classes = helicity_weights(&Mandelstam {
            s: s64,
            t: t64,
            u: u64,
            mh2: b.to_f64(),
        });
        let radicands = self.radicands(point)?;
        let (double, binary) = self.coefficients_double(point, &radicands);
        let n = self.weights.len();
        // Coefficient values in the working arithmetic, their magnitudes and rounding
        // estimates.
        let mut magnitudes = vec![0.0f64; n];
        let mut rounding = vec![0.0f64; n];
        let mut ill_conditioned = false;
        let (bits, unit, multiple) = match arithmetic {
            Arithmetic::Double => {
                for w in 0..n {
                    let size = magnitude_dd(&double[w]);
                    let difference = (binary[w].re - double[w].re.to_f64())
                        .hypot(binary[w].im - double[w].im.to_f64());
                    magnitudes[w] = size;
                    rounding[w] = if !difference.is_finite() || difference > 1e-2 * size {
                        ill_conditioned = true;
                        size
                    } else {
                        (difference * ROUNDING_SAFETY * (DOUBLE_DOUBLE_UNIT / BINARY64_UNIT))
                            .max(size * DOUBLE_DOUBLE_UNIT)
                    };
                }
                (106, DOUBLE_DOUBLE_UNIT, None)
            }
            Arithmetic::Multiple(bits) => {
                if bits < 107 {
                    return Err(Error::InvalidInput(format!(
                        "MPFR projection needs more than 106 bits, got {bits}"
                    )));
                }
                let values = self.coefficients_multiple(point, &radicands, bits);
                let unit = 2f64.powi(-(bits as i32));
                // The rounding is estimated against half the precision (double-double
                // below 213 bits): near threshold the double-double coefficients can be
                // meaningless while 128 bits are not.
                let half = bits / 2;
                let reference: Option<Vec<Complex<Float>>> =
                    (half > 106).then(|| self.coefficients_multiple(point, &radicands, half));
                let reference_unit = if half > 106 {
                    2f64.powi(-(half as i32))
                } else {
                    DOUBLE_DOUBLE_UNIT
                };
                let ratio = unit / reference_unit;
                for w in 0..n {
                    let size = magnitude_float(&values[w]);
                    let difference = match &reference {
                        Some(lower) => (lower[w].re.clone() - &values[w].re)
                            .to_f64()
                            .hypot((lower[w].im.clone() - &values[w].im).to_f64()),
                        None => (Float::from(double[w].re) - &values[w].re)
                            .to_f64()
                            .hypot((Float::from(double[w].im) - &values[w].im).to_f64()),
                    };
                    magnitudes[w] = size;
                    rounding[w] = if !difference.is_finite() || difference > 1e-2 * size {
                        ill_conditioned = true;
                        size
                    } else {
                        (difference * ROUNDING_SAFETY * ratio).max(size * unit)
                    };
                }
                (bits, unit, Some(values))
            }
        };
        // Normalisation -1 / (mV^4 (4 pi)^4).
        let pi = DoubleFloat::from(0.0).pi();
        let four_pi = pi * DoubleFloat::from(4.0);
        let mv2_dd = DoubleFloat::from(mv2);
        let normalization_dd =
            -(DoubleFloat::from(1.0) / (mv2_dd * mv2_dd * four_pi * four_pi * four_pi * four_pi));
        let normalization = normalization_dd.to_f64().abs();
        // Sums.
        let mut sum_magnitude = [0.0f64; 4];
        let mut counts = [0usize; 4];
        let mut coefficient_rounding = [0.0f64; 4];
        let values: [Complex<Float>; 4] = match &multiple {
            None => {
                let zero = DoubleFloat::from(0.0);
                let mut sums = [Complex::new(zero, zero); 4];
                for (w, weight) in self.weights.iter().enumerate() {
                    let master = &masters[weight.slot].coefficients[weight.epsilon][weight.index];
                    let m = master.to_double_float();
                    let product = double[w] * m;
                    let size_m = magnitude_dd(&m);
                    sums[weight.row] += product;
                    sum_magnitude[weight.row] += magnitudes[w] * size_m;
                    coefficient_rounding[weight.row] += rounding[w] * size_m;
                    counts[weight.row] += 1;
                }
                std::array::from_fn(|i| {
                    let value = sums[i] * Complex::new(normalization_dd, zero);
                    Complex::new(Float::from(value.re), Float::from(value.im))
                })
            }
            Some(coefficients) => {
                let zero = Float::new(bits);
                let mut sums: [Complex<Float>; 4] =
                    std::array::from_fn(|_| Complex::new(zero.clone(), zero.clone()));
                for (w, weight) in self.weights.iter().enumerate() {
                    let master = &masters[weight.slot].coefficients[weight.epsilon][weight.index];
                    let product = coefficients[w].clone() * master;
                    let size_m = magnitude_float(master);
                    sums[weight.row] += product;
                    sum_magnitude[weight.row] += magnitudes[w] * size_m;
                    coefficient_rounding[weight.row] += rounding[w] * size_m;
                    counts[weight.row] += 1;
                }
                let pi = zero.pi();
                let four_pi = pi * Float::with_val(bits, 4);
                let mv2_mp = mv2.to_multi_prec_float(bits);
                let denominator =
                    mv2_mp.clone() * &mv2_mp * &four_pi * &four_pi * &four_pi * &four_pi;
                let factor = -(Float::with_val(bits, 1) / denominator);
                std::array::from_fn(|i| {
                    let c = sums[i].clone();
                    Complex::new(c.re * &factor, c.im * &factor)
                })
            }
        };
        let mut rounding_errors = [0.0f64; 4];
        let mut cancellation_digits = [0.0f64; 4];
        for i in 0..4 {
            let accumulation = (counts[i] as f64 + 2.0) * unit * sum_magnitude[i];
            rounding_errors[i] = normalization * (coefficient_rounding[i] + accumulation)
                + 4.0 * unit * magnitude_float(&values[i]);
            let size = magnitude_float(&values[i]);
            cancellation_digits[i] = if size > 0.0 {
                (normalization * sum_magnitude[i] / size).log10().max(0.0)
            } else {
                f64::INFINITY
            };
        }
        // Master errors, per form factor and per helicity class and slot.
        let mut master_errors = [0.0f64; 4];
        let mut class_master = [0.0f64; 4];
        let mut slot_class = [[0.0f64; 4]; SLOTS];
        for master in &self.masters {
            let error = masters[master.slot].errors[master.epsilon][master.index].to_f64();
            if error == 0.0 {
                continue;
            }
            let mut by_row = [Complex::new(0.0f64, 0.0f64); 4];
            for &w in &master.weights {
                let row = self.weights[w].row;
                let c = match &multiple {
                    None => Complex::new(double[w].re.to_f64(), double[w].im.to_f64()),
                    Some(values) => Complex::new(values[w].re.to_f64(), values[w].im.to_f64()),
                };
                by_row[row] = Complex::new(by_row[row].re + c.re, by_row[row].im + c.im);
            }
            for row in 0..4 {
                master_errors[row] += normalization * by_row[row].re.hypot(by_row[row].im) * error;
            }
            for class in 0..4 {
                let mut re = 0.0;
                let mut im = 0.0;
                for row in 0..4 {
                    re += classes[class][row] * by_row[row].re;
                    im += classes[class][row] * by_row[row].im;
                }
                let contribution = normalization * re.hypot(im) * error;
                class_master[class] += contribution;
                slot_class[master.slot][class] += contribution;
            }
        }
        let mut class_rounding = [0.0f64; 4];
        let mut class_norm = 0.0f64;
        for class in 0..4 {
            let mut re = 0.0;
            let mut im = 0.0;
            for row in 0..4 {
                class_rounding[class] += classes[class][row].abs() * rounding_errors[row];
                re += classes[class][row] * values[row].re.to_f64();
                im += classes[class][row] * values[row].im.to_f64();
            }
            class_norm += re * re + im * im;
        }
        let norm = class_norm.sqrt();
        let relative = |parts: &[f64; 4]| -> f64 {
            let total = parts.iter().map(|x| x * x).sum::<f64>().sqrt();
            if norm > 0.0 {
                total / norm
            } else {
                f64::INFINITY
            }
        };
        let total: [f64; 4] = std::array::from_fn(|c| class_master[c] + class_rounding[c]);
        Ok(Projected {
            absolute_errors: std::array::from_fn(|i| master_errors[i] + rounding_errors[i]),
            master_errors,
            rounding_errors,
            relative_error: relative(&total),
            master_relative_error: relative(&class_master),
            rounding_relative_error: relative(&class_rounding),
            slot_relative_errors: std::array::from_fn(|slot| relative(&slot_class[slot])),
            cancellation_digits,
            ill_conditioned,
            bits,
            values,
        })
    }
}

impl std::fmt::Debug for Projection {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Projection")
            .field("coefficients", &self.weights.len())
            .field("operations", &self.operations)
            .field("build_time", &self.build_time)
            .finish()
    }
}
