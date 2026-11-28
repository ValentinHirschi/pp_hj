//! Assembly of squared matrix elements of `g g -> H g` from per-contribution form
//! factors.
//!
//! # What is computed
//!
//! Each contribution `c` has tensor coefficients `C^c_i = prefactor_c * F^c_i`
//! ([`tensor_coefficients`]) and the colour-stripped helicity amplitudes
//! `A^c(l1, l2, l4) = sum_i C^c_i S_i(l1, l2, l4)` of [`crate::tensor`]; the full
//! amplitude is `f^{abc} A^c`. All results are built from the Hermitian product
//!
//! ```text
//! <a, b> = (24/256) Re sum_{l1 l2 l4} A^a conj(A^b) ,
//! ```
//!
//! where 24 is `f^{abc} f^{abc}` and 256 averages over the 2 x 2 helicities and 8 x 8
//! colours of the incoming gluons. For sets `L` and `R` of contributions, with
//! `A^L = sum_{c in L} A^c`, a [`Term`] evaluates to
//!
//! ```text
//! |A^L|^2 = <L, L>                  if L = R   (e.g. |EW|^2 with EW = {EwW, EwZ}),
//! 2 Re(A^L conj(A^R)) = 2 <L, R>    otherwise  (e.g. 2 Re(EW conj(HEFT))).
//! ```
//!
//! These are the entries the old plugin printed per squared coupling order, e.g.
//! `(GGGHEW=2)`, `(GGGHEW=1, GGGHEFT=1)` and `(GGGHEFT=2)`.
//!
//! # Helicity-resolved results
//!
//! With [`HelicitySelection::Configuration`] the sum over helicities is restricted to one
//! configuration, with the same factor 24/256. Summing the eight configurations therefore
//! reproduces [`HelicitySelection::Summed`]. (The old code's per-helicity entry point
//! multiplied the result by 4, i.e. it averaged over colours only.) The value depends on
//! the helicities only through the [`crate::tensor::HelicityClass`], and parity-conjugate
//! configurations give equal values.
//!
//! # Evaluation routes
//!
//! * [`product`] uses the helicity classes: `<a, b> = (3/32) (s t u / 4) sum_class
//!   Re(H^a conj(H^b))`, a sum of four terms and the production path;
//! * [`product_from_gram`] contracts the tensor coefficients with the Gram matrix;
//! * [`product_from_amplitudes`] sums explicit helicity amplitudes built from polarisation
//!   vectors.
//!
//! The three agree to rounding (tested). The first needs invariants only, also for a
//! single helicity configuration. The complex amplitudes themselves, with HELAS phases,
//! are available from [`MatrixElement::helicity_amplitudes`].
//!
//! # Batches
//!
//! [`MatrixElement`] holds the parameters and one [`FormFactorProvider`] per contribution.
//! [`MatrixElement::amplitudes`] asks each provider once for a whole batch and
//! [`AmplitudeBatch::evaluate`] turns the result into any number of terms, in parallel
//! over the points. The strong coupling may be given per point ([`AlphaS`]).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use rayon::prelude::*;
use symbolica::domains::float::{Complex, FloatLike};

use crate::heft::HeftFormFactors;
use crate::kinematics::{
    KinematicsBatch, Mandelstam, MomentumBatch, Scalar, at_point, c_add, c_mul, re_mul_conj,
};
use crate::params::Parameters;
use crate::tensor::{
    HelicityAmplitudes, HelicityConfiguration, gram_matrix, helicity_amplitudes,
    helicity_coefficients,
};
use crate::{Contribution, Error, FormFactors, Result};

/// Colour factor `f^{abc} f^{abc}` of the squared amplitude.
pub const COLOUR_FACTOR: u32 = 24;

/// Average over the initial state: 2 x 2 helicities times 8 x 8 colours.
pub const INITIAL_STATE_AVERAGE: u32 = 256;

/// The two electroweak contributions, whose coherent sum is the old plugin's `GGGHEW`.
pub const EW: [Contribution; 2] = [Contribution::EwW, Contribution::EwZ];

/// Smallest number of points handed to one rayon task by the assembly. A point costs
/// some tens of nanoseconds, so smaller tasks would be dominated by scheduling; batches
/// below this size run on the calling thread.
const MIN_PARALLEL_CHUNK: usize = 1 << 15;

/// Smallest number of points per rayon task where explicit helicity amplitudes are built
/// (about a microsecond per point).
const MIN_PARALLEL_CHUNK_AMPLITUDES: usize = 1 << 10;

/// A source of form factors for one or more contributions.
///
/// `form_factors` returns one [`FormFactors`] per point of the batch, in the
/// normalisation documented in [`crate::types`] (before the coupling prefactor). The
/// scalar type defaults to binary64, which is what [`MatrixElement`] consumes; providers
/// may additionally implement the trait for higher-precision types.
pub trait FormFactorProvider<T: FloatLike = f64>: Send + Sync {
    /// The form factors `F1..F4` of `contribution` at every point of `points`.
    fn form_factors(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<T>,
    ) -> Result<Vec<FormFactors<T>>>;

    /// The form factors of `contribution` at every point of `points`, computed to a
    /// requested accuracy and returned with an estimate of the accuracy reached.
    ///
    /// Accuracy is measured on the amplitude in the helicity-summed Gram norm: with
    /// `A = sum_i F_i T_i` and `||A||^2 = sum_ij F_i conj(F_j) G_ij` (the Gram matrix of
    /// [`crate::tensor::gram_matrix`]), the provider aims at
    /// `||delta A|| <= tolerance[i] * ||A||` at point `i` and reports its own estimate of
    /// `||delta A|| / ||A||` in [`EstimatedFormFactors::relative_error`]. A provider that
    /// cannot reach the tolerance at a point returns its best value there with the larger
    /// estimate (never a worse value with a smaller estimate); it returns `Err` only when
    /// it cannot produce a value at all. `tolerance` has one entry per point.
    ///
    /// The default implementation suits closed-form providers whose only error is
    /// rounding of the working type: it returns [`FormFactorProvider::form_factors`] with
    /// `relative_error = 0.0`, which means "rounding only, no estimate".
    fn form_factors_estimated(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<T>,
        tolerance: &[f64],
    ) -> Result<Vec<EstimatedFormFactors<T>>> {
        if tolerance.len() != points.len() {
            return Err(Error::InvalidInput(format!(
                "{} tolerances for {} points",
                tolerance.len(),
                points.len()
            )));
        }
        Ok(self
            .form_factors(contribution, points)?
            .into_iter()
            .map(|form_factors| EstimatedFormFactors {
                form_factors,
                relative_error: 0.0,
            })
            .collect())
    }
}

/// Form factors together with the provider's estimate of their accuracy, see
/// [`FormFactorProvider::form_factors_estimated`].
#[derive(Clone, Debug)]
pub struct EstimatedFormFactors<T: FloatLike = f64> {
    /// `F1..F4`, normalisation of [`crate::types`].
    pub form_factors: FormFactors<T>,
    /// Estimated `||delta A|| / ||A||` in the helicity-summed Gram norm; `0.0` means that
    /// only rounding of the working type is expected.
    pub relative_error: f64,
}

/// Adapter that turns a closure into a [`FormFactorProvider`].
pub struct FnProvider<F>(pub F);

impl<T, F> FormFactorProvider<T> for FnProvider<F>
where
    T: FloatLike,
    F: Fn(Contribution, &KinematicsBatch<T>) -> Result<Vec<FormFactors<T>>> + Send + Sync,
{
    fn form_factors(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<T>,
    ) -> Result<Vec<FormFactors<T>>> {
        (self.0)(contribution, points)
    }
}

/// Helicity sum or one helicity configuration.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum HelicitySelection {
    /// Sum over the eight physical helicity configurations.
    Summed,
    /// One configuration `(l1, l2, l4)`, normalised so that the eight configurations add
    /// up to [`HelicitySelection::Summed`].
    Configuration(HelicityConfiguration),
}

/// The tensor coefficients `C_i = prefactor * F_i` of one contribution.
#[inline]
pub fn tensor_coefficients<T: FloatLike>(
    prefactor: &Complex<T>,
    form_factors: &FormFactors<T>,
) -> [Complex<T>; 4] {
    std::array::from_fn(|i| c_mul(prefactor, &form_factors.values[i]))
}

/// `24/256` in the scalar type of `representative`.
fn colour_average<T: FloatLike>(representative: &T) -> T {
    representative.from_usize(COLOUR_FACTOR as usize)
        / &representative.from_usize(INITIAL_STATE_AVERAGE as usize)
}

/// The Hermitian product `<a, b>` of the module documentation from the helicity
/// coefficients `H[class]` of the two amplitudes ([`helicity_coefficients`]).
#[inline]
pub fn product_from_helicity_coefficients<T: FloatLike>(
    a: &[Complex<T>; 4],
    b: &[Complex<T>; 4],
    k: &Mandelstam<T>,
    helicity: HelicitySelection,
) -> T {
    let stu = k.s.clone() * &k.t * &k.u;
    let norm = colour_average(&k.s);
    match helicity {
        HelicitySelection::Summed => {
            let mut sum = re_mul_conj(&a[0], &b[0]);
            for class in 1..4 {
                sum += re_mul_conj(&a[class], &b[class]);
            }
            norm * &stu * &sum / &k.s.from_usize(4)
        }
        HelicitySelection::Configuration(configuration) => {
            let class = configuration.class() as usize;
            norm * &stu * &re_mul_conj(&a[class], &b[class]) / &k.s.from_usize(8)
        }
    }
}

/// The Hermitian product `<a, b>` of two amplitudes given by their tensor coefficients
/// `C_i`. `|a|^2` is `product(a, a, ..)` and the interference `2 Re(a conj(b))` is
/// `2 product(a, b, ..)`.
#[inline]
pub fn product<T: FloatLike>(
    a: &[Complex<T>; 4],
    b: &[Complex<T>; 4],
    k: &Mandelstam<T>,
    helicity: HelicitySelection,
) -> T {
    product_from_helicity_coefficients(
        &helicity_coefficients(a, k),
        &helicity_coefficients(b, k),
        k,
        helicity,
    )
}

/// The helicity-summed Hermitian product through the Gram matrix:
/// `(24/256) Re sum_ij a_i conj(b_j) G_ij`.
pub fn product_from_gram<T: FloatLike>(
    a: &[Complex<T>; 4],
    b: &[Complex<T>; 4],
    k: &Mandelstam<T>,
) -> T {
    let gram = gram_matrix(k);
    let mut sum = k.s.zero();
    for i in 0..4 {
        for j in 0..4 {
            sum += re_mul_conj(&a[i], &b[j]) * &gram[i][j];
        }
    }
    colour_average(&k.s) * &sum
}

/// The Hermitian product from explicit helicity amplitudes:
/// `(24/256) Re sum_hel (sum_i a_i S_i) conj(sum_j b_j S_j)`, restricted to one
/// configuration if requested.
pub fn product_from_amplitudes<T: Scalar>(
    a: &[Complex<T>; 4],
    b: &[Complex<T>; 4],
    amplitudes: &HelicityAmplitudes<T>,
    helicity: HelicitySelection,
) -> T {
    let one = |configuration: HelicityConfiguration| {
        re_mul_conj(
            &amplitudes.amplitude(a, configuration),
            &amplitudes.amplitude(b, configuration),
        )
    };
    let sum = match helicity {
        HelicitySelection::Summed => {
            let mut sum = one(HelicityConfiguration::ALL[0]);
            for configuration in &HelicityConfiguration::ALL[1..] {
                sum += one(*configuration);
            }
            sum
        }
        HelicitySelection::Configuration(configuration) => one(configuration),
    };
    colour_average(&sum) * &sum
}

/// A squared amplitude or an interference between two sets of contributions (see the
/// module documentation).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Term {
    left: BTreeSet<Contribution>,
    right: BTreeSet<Contribution>,
}

impl Term {
    /// `|sum of the given contributions|^2`.
    pub fn squared(contributions: &[Contribution]) -> Result<Self> {
        Self::interference(contributions, contributions)
    }

    /// `2 Re[(sum of left) conj(sum of right)]`, or `|sum|^2` if the two sets are equal.
    pub fn interference(left: &[Contribution], right: &[Contribution]) -> Result<Self> {
        if left.is_empty() || right.is_empty() {
            return Err(Error::InvalidInput(
                "a matrix-element term needs at least one contribution on each side".into(),
            ));
        }
        Ok(Self {
            left: left.iter().copied().collect(),
            right: right.iter().copied().collect(),
        })
    }

    /// `|a|^2` if `a == b`, else `2 Re(a conj(b))`.
    pub fn pair(a: Contribution, b: Contribution) -> Self {
        Self {
            left: BTreeSet::from([a]),
            right: BTreeSet::from([b]),
        }
    }

    /// `|HEFT|^2`, the old `GGGHEFT^2==2`.
    pub fn heft_squared() -> Self {
        Self::pair(Contribution::Heft, Contribution::Heft)
    }

    /// `|top loop|^2`, the old `GGGHQCD^2==2`.
    pub fn top_loop_squared() -> Self {
        Self::pair(Contribution::TopLoop, Contribution::TopLoop)
    }

    /// `|EwW + EwZ|^2`, the old `GGGHEW^2==2`.
    pub fn ew_squared() -> Self {
        Self {
            left: BTreeSet::from(EW),
            right: BTreeSet::from(EW),
        }
    }

    /// `2 Re[(EwW + EwZ) conj(HEFT)]`, the old `GGGHEFT^2==1 GGGHEW^2==1`.
    pub fn ew_heft_interference() -> Self {
        Self {
            left: BTreeSet::from(EW),
            right: BTreeSet::from([Contribution::Heft]),
        }
    }

    /// The contributions summed on the left.
    pub fn left(&self) -> &BTreeSet<Contribution> {
        &self.left
    }

    /// The contributions summed on the right (complex conjugated).
    pub fn right(&self) -> &BTreeSet<Contribution> {
        &self.right
    }

    /// Whether both sides are the same set, i.e. the term is a modulus squared.
    pub fn is_square(&self) -> bool {
        self.left == self.right
    }

    /// All contributions the term needs.
    pub fn contributions(&self) -> BTreeSet<Contribution> {
        self.left.union(&self.right).copied().collect()
    }
}

/// The strong coupling to use for a batch.
#[derive(Clone, Copy, Debug)]
pub enum AlphaS<'a> {
    /// The reference value of the [`Parameters`].
    Reference,
    /// One value for all points.
    Constant(f64),
    /// One value per point, in batch order.
    PerPoint(&'a [f64]),
}

impl AlphaS<'_> {
    /// Check the values and the length against a batch of `points` points.
    fn validate(&self, points: usize) -> Result<()> {
        let positive = |value: f64| value > 0.0 && value.is_finite();
        match self {
            AlphaS::Reference => Ok(()),
            AlphaS::Constant(value) if positive(*value) => Ok(()),
            AlphaS::Constant(value) => Err(Error::InvalidInput(format!(
                "the strong coupling must be positive and finite, got {value}"
            ))),
            AlphaS::PerPoint(values) if values.len() != points => {
                Err(Error::InvalidInput(format!(
                    "{} values of the strong coupling were given for {points} points",
                    values.len()
                )))
            }
            AlphaS::PerPoint(values) => match values.iter().position(|value| !positive(*value)) {
                None => Ok(()),
                Some(index) => Err(Error::InvalidInput(format!(
                    "point {index}: the strong coupling must be positive and finite, got {}",
                    values[index]
                ))),
            },
        }
    }

    /// `aS^(3/2)` at point `index`.
    #[inline]
    fn power(&self, reference: f64, index: usize) -> f64 {
        let value = match self {
            AlphaS::Reference => reference,
            AlphaS::Constant(value) => *value,
            AlphaS::PerPoint(values) => values[index],
        };
        value * value.sqrt()
    }
}

/// Helicity coefficients (coupling prefactors included) of a set of contributions over a
/// batch of points: the stage between form factors and squared matrix elements.
#[derive(Clone, Debug)]
pub struct AmplitudeBatch {
    contributions: Vec<Contribution>,
    /// `coefficients[contribution][point]`: `H[class]` of [`helicity_coefficients`].
    coefficients: Vec<Vec<[Complex<f64>; 4]>>,
    /// `s t u` of every point.
    stu: Vec<f64>,
}

impl AmplitudeBatch {
    /// Build the batch from form factors that were obtained elsewhere (for example
    /// reference numbers): one slice of [`FormFactors`] per listed contribution, each with
    /// one entry per point.
    pub fn from_form_factors(
        parameters: &Parameters,
        points: &KinematicsBatch<f64>,
        alpha_s: AlphaS<'_>,
        form_factors: &[(Contribution, &[FormFactors<f64>])],
    ) -> Result<Self> {
        points.check_physical()?;
        alpha_s.validate(points.len())?;
        let mut contributions = Vec::with_capacity(form_factors.len());
        let mut coefficients = Vec::with_capacity(form_factors.len());
        for (contribution, values) in form_factors {
            if contributions.contains(contribution) {
                return Err(Error::InvalidInput(format!(
                    "form factors of {contribution:?} were given twice"
                )));
            }
            if values.len() != points.len() {
                return Err(Error::InvalidInput(format!(
                    "{} form factors of {contribution:?} were given for {} points",
                    values.len(),
                    points.len()
                )));
            }
            let stripped = parameters.stripped_prefactor(*contribution);
            let reference = parameters.alpha_s();
            let column: Vec<[Complex<f64>; 4]> = (0..points.len())
                .into_par_iter()
                .with_min_len(MIN_PARALLEL_CHUNK)
                .map(|index| {
                    let power = alpha_s.power(reference, index);
                    let prefactor = Complex::new(stripped.re * power, stripped.im * power);
                    let tensor = tensor_coefficients(&prefactor, &values[index]);
                    helicity_coefficients(&tensor, &points.get(index))
                })
                .collect();
            contributions.push(*contribution);
            coefficients.push(column);
        }
        let stu = (0..points.len())
            .map(|index| points.s[index] * points.t[index] * points.u[index])
            .collect();
        Ok(Self {
            contributions,
            coefficients,
            stu,
        })
    }

    /// Number of points.
    pub fn len(&self) -> usize {
        self.stu.len()
    }

    /// Whether the batch holds no point.
    pub fn is_empty(&self) -> bool {
        self.stu.is_empty()
    }

    /// The contributions held, in the order they were requested.
    pub fn contributions(&self) -> &[Contribution] {
        &self.contributions
    }

    fn column(&self, contribution: Contribution) -> Result<&Vec<[Complex<f64>; 4]>> {
        self.contributions
            .iter()
            .position(|held| *held == contribution)
            .map(|position| &self.coefficients[position])
            .ok_or_else(|| {
                Error::InvalidInput(format!(
                    "the amplitude batch does not hold the contribution {contribution:?}"
                ))
            })
    }

    /// The helicity coefficients `H[class]` of one contribution at every point, coupling
    /// prefactor included; the squared modulus of a helicity amplitude is
    /// `(s t u / 8) |H[class]|^2`.
    pub fn helicity_coefficients(
        &self,
        contribution: Contribution,
    ) -> Result<&[[Complex<f64>; 4]]> {
        self.column(contribution).map(Vec::as_slice)
    }

    /// Evaluate one term at every point.
    pub fn evaluate(&self, term: &Term, helicity: HelicitySelection) -> Result<Vec<f64>> {
        let columns = |set: &BTreeSet<Contribution>| -> Result<Vec<&Vec<[Complex<f64>; 4]>>> {
            set.iter().map(|c| self.column(*c)).collect()
        };
        let left = columns(&term.left)?;
        let square = term.is_square();
        let right = if square {
            Vec::new()
        } else {
            columns(&term.right)?
        };
        let weight = if square { 1.0 } else { 2.0 };
        let average = f64::from(COLOUR_FACTOR) / f64::from(INITIAL_STATE_AVERAGE);
        let sum = |columns: &[&Vec<[Complex<f64>; 4]>], index: usize| -> [Complex<f64>; 4] {
            let mut total = columns[0][index];
            for column in &columns[1..] {
                for class in 0..4 {
                    total[class] = c_add(&total[class], &column[index][class]);
                }
            }
            total
        };
        Ok((0..self.len())
            .into_par_iter()
            .with_min_len(MIN_PARALLEL_CHUNK)
            .map(|index| {
                let a = sum(&left, index);
                let b = if square { a } else { sum(&right, index) };
                let scale = weight * average * self.stu[index];
                match helicity {
                    HelicitySelection::Summed => {
                        let mut total = 0.0;
                        for class in 0..4 {
                            total += re_mul_conj(&a[class], &b[class]);
                        }
                        scale * total / 4.0
                    }
                    HelicitySelection::Configuration(configuration) => {
                        let class = configuration.class() as usize;
                        scale * re_mul_conj(&a[class], &b[class]) / 8.0
                    }
                }
            })
            .collect())
    }
}

/// The matrix-element evaluator: parameters plus one form-factor provider per
/// contribution. HEFT is built in; the electroweak and top-loop providers are registered
/// with [`Self::with_provider`].
#[derive(Clone)]
pub struct MatrixElement {
    parameters: Parameters,
    providers: BTreeMap<Contribution, Arc<dyn FormFactorProvider>>,
}

impl std::fmt::Debug for MatrixElement {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("MatrixElement")
            .field("parameters", &self.parameters)
            .field("providers", &self.providers.keys().collect::<Vec<_>>())
            .finish()
    }
}

impl MatrixElement {
    /// An evaluator with the HEFT provider registered.
    pub fn new(parameters: Parameters) -> Self {
        let mut providers: BTreeMap<Contribution, Arc<dyn FormFactorProvider>> = BTreeMap::new();
        providers.insert(Contribution::Heft, Arc::new(HeftFormFactors));
        Self {
            parameters,
            providers,
        }
    }

    /// Register (or replace) the provider of one contribution.
    pub fn with_provider(
        mut self,
        contribution: Contribution,
        provider: Arc<dyn FormFactorProvider>,
    ) -> Self {
        self.providers.insert(contribution, provider);
        self
    }

    /// Whether a provider is registered for the contribution.
    pub fn has_provider(&self, contribution: Contribution) -> bool {
        self.providers.contains_key(&contribution)
    }

    /// The parameters.
    pub fn parameters(&self) -> &Parameters {
        &self.parameters
    }

    /// Mutable access to the parameters, e.g. to change the reference strong coupling.
    /// Providers are not informed: they own the masses they were built with.
    pub fn parameters_mut(&mut self) -> &mut Parameters {
        &mut self.parameters
    }

    /// The form factors of one contribution over a batch, from its provider.
    pub fn form_factors(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
    ) -> Result<Vec<FormFactors<f64>>> {
        let provider = self.providers.get(&contribution).ok_or_else(|| {
            Error::Unsupported(format!(
                "no form-factor provider is registered for {contribution:?}"
            ))
        })?;
        let values = provider.form_factors(contribution, points)?;
        if values.len() != points.len() {
            return Err(Error::InvalidInput(format!(
                "the provider of {contribution:?} returned {} form factors for {} points",
                values.len(),
                points.len()
            )));
        }
        Ok(values)
    }

    /// Ask the providers of the listed contributions for their form factors and convert
    /// them into helicity coefficients. Every point must be in the physical region.
    pub fn amplitudes(
        &self,
        contributions: &[Contribution],
        points: &KinematicsBatch<f64>,
        alpha_s: AlphaS<'_>,
    ) -> Result<AmplitudeBatch> {
        points.check_physical()?;
        let unique: BTreeSet<Contribution> = contributions.iter().copied().collect();
        let form_factors = unique
            .iter()
            .map(|contribution| Ok((*contribution, self.form_factors(*contribution, points)?)))
            .collect::<Result<Vec<_>>>()?;
        let borrowed: Vec<(Contribution, &[FormFactors<f64>])> = form_factors
            .iter()
            .map(|(contribution, values)| (*contribution, values.as_slice()))
            .collect();
        AmplitudeBatch::from_form_factors(&self.parameters, points, alpha_s, &borrowed)
    }

    /// Evaluate several terms over a batch of invariants. The providers are called once
    /// per contribution, whatever the number of terms. Returns one vector per term.
    pub fn evaluate(
        &self,
        terms: &[Term],
        points: &KinematicsBatch<f64>,
        alpha_s: AlphaS<'_>,
        helicity: HelicitySelection,
    ) -> Result<Vec<Vec<f64>>> {
        let needed: Vec<Contribution> = terms
            .iter()
            .flat_map(Term::contributions)
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let amplitudes = self.amplitudes(&needed, points, alpha_s)?;
        terms
            .iter()
            .map(|term| amplitudes.evaluate(term, helicity))
            .collect()
    }

    /// [`Self::evaluate`] for a batch of momenta, which are validated with the relative
    /// `tolerance` of [`crate::kinematics::PhaseSpacePoint::validate`]. The squared Higgs
    /// mass is the one of the parameters.
    pub fn evaluate_momenta(
        &self,
        terms: &[Term],
        momenta: &MomentumBatch<f64>,
        alpha_s: AlphaS<'_>,
        helicity: HelicitySelection,
        tolerance: f64,
    ) -> Result<Vec<Vec<f64>>> {
        let points = momenta.mandelstam(&self.parameters.mh2(), &tolerance)?;
        self.evaluate(terms, &points, alpha_s, helicity)
    }

    /// One term at one point.
    pub fn evaluate_point(
        &self,
        term: &Term,
        point: &Mandelstam<f64>,
        alpha_s: AlphaS<'_>,
        helicity: HelicitySelection,
    ) -> Result<f64> {
        let mut batch = KinematicsBatch::new(point.mh2);
        batch.push(point)?;
        let values = self.evaluate(std::slice::from_ref(term), &batch, alpha_s, helicity)?;
        Ok(values[0][0])
    }

    /// The colour-stripped complex helicity amplitudes `A(l1, l2, l4)` of the coherent sum
    /// of the listed contributions at every point, indexed by
    /// [`HelicityConfiguration::index`]. The full amplitude is `f^{abc} A`; phases follow
    /// the HELAS polarisation vectors of [`crate::tensor`].
    pub fn helicity_amplitudes(
        &self,
        contributions: &[Contribution],
        momenta: &MomentumBatch<f64>,
        alpha_s: AlphaS<'_>,
        tolerance: f64,
    ) -> Result<Vec<[Complex<f64>; 8]>> {
        let points = momenta.mandelstam(&self.parameters.mh2(), &tolerance)?;
        alpha_s.validate(points.len())?;
        let unique: BTreeSet<Contribution> = contributions.iter().copied().collect();
        if unique.is_empty() {
            return Err(Error::InvalidInput(
                "helicity amplitudes need at least one contribution".into(),
            ));
        }
        let form_factors = unique
            .iter()
            .map(|contribution| Ok((*contribution, self.form_factors(*contribution, &points)?)))
            .collect::<Result<Vec<_>>>()?;
        let reference = self.parameters.alpha_s();
        (0..points.len())
            .into_par_iter()
            .with_min_len(MIN_PARALLEL_CHUNK_AMPLITUDES)
            .map(|index| {
                let power = alpha_s.power(reference, index);
                let zero = Complex::new(0.0, 0.0);
                let mut total = [zero; 4];
                for (contribution, values) in &form_factors {
                    let stripped = self.parameters.stripped_prefactor(*contribution);
                    let prefactor = Complex::new(stripped.re * power, stripped.im * power);
                    let tensor = tensor_coefficients(&prefactor, &values[index]);
                    for i in 0..4 {
                        total[i] = c_add(&total[i], &tensor[i]);
                    }
                }
                let structures = helicity_amplitudes(&momenta.get(index), &points.get(index))
                    .map_err(|error| at_point(index, error))?;
                Ok(std::array::from_fn(|h| {
                    structures.amplitude(&total, HelicityConfiguration::ALL[h])
                }))
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::heft;
    use crate::kinematics::PhaseSpacePoint;
    use symbolica::domains::rational::Rational;

    fn close(a: f64, b: f64, tolerance: f64) -> bool {
        (a - b).abs() <= tolerance * a.abs().max(b.abs())
    }

    /// Generic complex coefficients for algebraic identities.
    fn rational_coefficients(seed: i64) -> [Complex<Rational>; 4] {
        std::array::from_fn(|i| {
            let i = i as i64;
            Complex::new(
                Rational::from((3 + seed * (2 * i + 1), 7 + i)),
                Rational::from((seed - 4 * i, 5 + 2 * i)),
            )
        })
    }

    #[test]
    fn helicity_classes_and_gram_matrix_give_the_same_product_exactly() {
        let r = |n: i64, d: i64| Rational::from((n, d));
        let k = Mandelstam {
            s: r(41, 3),
            t: r(-13, 7),
            u: r(-9, 4),
            mh2: r(41, 3) + r(-13, 7) + r(-9, 4),
        };
        let (a, b) = (rational_coefficients(1), rational_coefficients(-3));
        let summed = product(&a, &b, &k, HelicitySelection::Summed);
        assert_eq!(summed, product_from_gram(&a, &b, &k));
        // The eight configurations add up to the sum, and parity conjugates are equal.
        let mut total = r(0, 1);
        for configuration in HelicityConfiguration::ALL {
            let one = product(&a, &b, &k, HelicitySelection::Configuration(configuration));
            assert_eq!(
                one,
                product(
                    &a,
                    &b,
                    &k,
                    HelicitySelection::Configuration(configuration.parity_conjugate())
                )
            );
            total += one;
        }
        assert_eq!(total, summed);
        // Hermiticity.
        assert_eq!(summed, product(&b, &a, &k, HelicitySelection::Summed));
    }

    #[test]
    fn explicit_helicity_amplitudes_reproduce_every_configuration() {
        let mh2 = 125.09_f64 * 125.09;
        let point = PhaseSpacePoint::new(
            [500.0, 0.0, 0.0, 500.0],
            [500.0, 0.0, 0.0, -500.0],
            [507.8238, 109.1886, 437.8703, -196.4304],
            [492.1762, -109.1886, -437.8703, 196.4304],
        );
        let k = point.mandelstam(&mh2).unwrap();
        let amplitudes = helicity_amplitudes(&point, &k).unwrap();
        let a: [Complex<f64>; 4] =
            std::array::from_fn(|i| Complex::new(0.3 + i as f64, 1.0 - 0.7 * i as f64));
        let b: [Complex<f64>; 4] =
            std::array::from_fn(|i| Complex::new(-1.1 + 0.4 * i as f64, 0.2 * i as f64));
        let mut selections = vec![HelicitySelection::Summed];
        selections.extend(HelicityConfiguration::ALL.map(HelicitySelection::Configuration));
        let scale = product(&a, &a, &k, HelicitySelection::Summed)
            + product(&b, &b, &k, HelicitySelection::Summed);
        for selection in selections {
            for (x, y) in [(&a, &a), (&a, &b), (&b, &a)] {
                let fast = product(x, y, &k, selection);
                let explicit = product_from_amplitudes(x, y, &amplitudes, selection);
                assert!(
                    (fast - explicit).abs() <= 1e-12 * scale,
                    "{selection:?}: {fast} vs {explicit}"
                );
            }
        }
        assert!(close(
            product(&a, &b, &k, HelicitySelection::Summed),
            product_from_gram(&a, &b, &k),
            1e-12
        ));
    }

    #[test]
    fn evaluator_can_be_shared_between_threads() {
        fn shared<T: Send + Sync + Clone>() {}
        shared::<MatrixElement>();
        shared::<AmplitudeBatch>();
        shared::<Parameters>();
    }

    #[test]
    fn terms_follow_the_square_or_interference_rule() {
        assert!(Term::heft_squared().is_square());
        assert!(Term::ew_squared().is_square());
        assert!(!Term::ew_heft_interference().is_square());
        assert_eq!(Term::squared(&EW).unwrap(), Term::ew_squared());
        assert_eq!(
            Term::interference(
                &[Contribution::EwZ, Contribution::EwW],
                &[Contribution::Heft]
            )
            .unwrap(),
            Term::ew_heft_interference()
        );
        assert_eq!(
            Term::pair(Contribution::Heft, Contribution::Heft),
            Term::heft_squared()
        );
        assert_eq!(Term::ew_heft_interference().contributions().len(), 3);
        assert!(Term::squared(&[]).is_err());
    }

    #[test]
    fn batch_evaluation_matches_pointwise_products_and_checks_its_input() {
        let parameters = Parameters::default();
        let mh2 = parameters.mh2();
        let engine = MatrixElement::new(parameters.clone());
        let s: Vec<f64> = (0..70_000)
            .map(|i| mh2 * (1.5 + 0.001 * i as f64))
            .collect();
        let t: Vec<f64> = s
            .iter()
            .enumerate()
            .map(|(i, s)| -(s - mh2) * (0.05 + 0.9 * (i % 97) as f64 / 97.0))
            .collect();
        let points = KinematicsBatch::from_s_t(s, t, mh2).unwrap();
        let alpha_s: Vec<f64> = (0..points.len()).map(|i| 0.1 + 1e-5 * i as f64).collect();
        let values = engine
            .evaluate(
                &[Term::heft_squared()],
                &points,
                AlphaS::PerPoint(&alpha_s),
                HelicitySelection::Summed,
            )
            .unwrap();
        for index in [0, 1, MIN_PARALLEL_CHUNK - 1, MIN_PARALLEL_CHUNK, 69_999] {
            let k = points.get(index);
            let closed = heft::squared_closed_form(&k, &alpha_s[index], &parameters.vev());
            assert!(close(values[0][index], closed, 4e-15), "point {index}");
        }
        // A provider that is not registered, and malformed input.
        assert!(matches!(
            engine.evaluate(&[Term::ew_squared()], &points, AlphaS::Reference, HelicitySelection::Summed),
            Err(Error::Unsupported(m)) if m.contains("EwW")
        ));
        assert!(
            engine
                .evaluate(
                    &[Term::heft_squared()],
                    &points,
                    AlphaS::PerPoint(&alpha_s[1..]),
                    HelicitySelection::Summed
                )
                .is_err()
        );
        assert!(
            engine
                .evaluate(
                    &[Term::heft_squared()],
                    &points,
                    AlphaS::Constant(-0.1),
                    HelicitySelection::Summed
                )
                .is_err()
        );
        let mut unphysical = points.clone();
        unphysical.t[17] = 3.0;
        let error = engine
            .evaluate(
                &[Term::heft_squared()],
                &unphysical,
                AlphaS::Reference,
                HelicitySelection::Summed,
            )
            .unwrap_err();
        assert!(error.to_string().contains("point 17"), "{error}");
        // A provider returning the wrong number of points is caught.
        let short = FnProvider(
            |_: Contribution, _: &KinematicsBatch<f64>| -> Result<Vec<FormFactors<f64>>> {
                Ok(Vec::new())
            },
        );
        let broken =
            MatrixElement::new(parameters).with_provider(Contribution::TopLoop, Arc::new(short));
        assert!(broken.has_provider(Contribution::TopLoop));
        assert!(
            broken
                .evaluate(
                    &[Term::top_loop_squared()],
                    &points,
                    AlphaS::Reference,
                    HelicitySelection::Summed
                )
                .is_err()
        );
    }
}
