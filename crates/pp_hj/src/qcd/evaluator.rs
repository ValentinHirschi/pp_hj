//! Squared matrix elements of the QCD pieces for every subprocess and output mode.
//!
//! [`QcdEvaluator`] evaluates [`Term`]s whose contributions are HEFT and the QCD pieces
//! for any [`Subprocess`] and any [`QcdOutput`]. The `g g > H g` terms with one-loop and
//! HEFT pieces at `eps^0` (and the electroweak ones) are evaluated with precision control by
//! [`crate::matrix_element::MatrixElement`]; [`crate::calculator::Calculator`] routes every
//! other request here.
//!
//! # Assembly
//!
//! A contribution `c` at order `eps^k` has the tensor coefficients
//! `C_c^(k) = prefactor_c F_c^(k)` (pp_hj's form factors, [`super::one_loop`]). For
//! `g g > H g` the Hermitian product is that of [`crate::matrix_element::product`]
//! (colour 24, average 256); for a quark subprocess it is
//! `<a, b> = (4 / IDEN) Re sum_k a_k conj(b_k) G_kk` with the Gram matrix of
//! [`super::quark_tensor`]. A square `|A_L|^2` is `<L, L>` and an interference is
//! `2 <L, R>`, at the orders the output mode selects:
//!
//! * [`QcdOutput::AmplitudeOrders`] `{a, b}`: every one-loop amplitude at `eps^a`, every
//!   two-loop amplitude at `eps^b`, HEFT at `eps^0`;
//! * [`QcdOutput::Laurent`] `{k}`: `sum_j <A^(j), A^(k-j)>` over the orders that
//!   contribute (an order that is needed but not available is an error, e.g. the one-loop
//!   amplitude beyond `eps^2`);
//! * [`QcdOutput::FiniteRemainder`]: terms of one-loop and HEFT pieces only, at `eps^0`
//!   (the two-loop remainder needs the two-loop amplitudes).
//!
//! # Errors
//!
//! Every value comes with a bound on its absolute error from the bounds on the form
//! factors (triangle and Cauchy-Schwarz inequalities in the Gram norm), with
//! `||delta A|| <= sum_k |delta C_k| sqrt(G_kk)`.

use std::sync::Arc;

use symbolica::domains::float::Complex;

use super::one_loop::{self, OneLoopInputs};
use super::options::{QcdOptions, QcdOutput};
use super::provider::{QcdFormFactorProvider, TwoLoopInputs, TwoLoopUnavailable};
use super::quark_tensor::{configuration_weights, gram_diagonal};
use super::subprocess::Subprocess;
use crate::heft::HeftFormFactors;
use crate::kinematics::{DEFAULT_TOLERANCE, KinematicsBatch, Mandelstam};
use crate::matrix_element::{
    AlphaS, FormFactorProvider, HelicitySelection, MH2_TOLERANCE, Term, product,
};
use crate::params::{Parameters, alpha_s_power};
use crate::tensor::gram_matrix;
use crate::{Contribution, Error, Result};

type C = Complex<f64>;

/// The values and error bounds of terms over a batch.
#[derive(Clone, Debug, PartialEq)]
pub struct QcdEvaluation {
    /// `values[term][point]` (NaN where the point failed).
    pub values: Vec<Vec<f64>>,
    /// Bounds on the absolute errors (infinite where the point failed).
    pub errors: Vec<Vec<f64>>,
    /// The scale of each value for relative errors: `|value|` for a square, the larger of
    /// `|value|` and `1e-2 * 2 ||A_L|| ||A_R||` for an interference.
    pub scales: Vec<Vec<f64>>,
    /// The failure at every point, if any.
    pub failures: Vec<Option<String>>,
}

/// One contribution at one order and one point: pp_hj's form factors and their bounds.
type Amplitude = ([C; 4], [f64; 4]);

/// The evaluator of the QCD pieces (module documentation).
#[derive(Clone)]
pub struct QcdEvaluator {
    parameters: Parameters,
    options: QcdOptions,
    two_loop: Arc<dyn QcdFormFactorProvider>,
}

impl std::fmt::Debug for QcdEvaluator {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("QcdEvaluator")
            .field("parameters", &self.parameters)
            .field("options", &self.options)
            .finish()
    }
}

/// The orders `(lowest, highest)` in `eps` at which a contribution's amplitude is known.
fn order_range(contribution: Contribution) -> (i8, i8) {
    match contribution {
        Contribution::Heft => (0, 0),
        Contribution::TopLoop | Contribution::BottomLoop => (0, 2),
        _ => (-2, 0),
    }
}

impl QcdEvaluator {
    /// An evaluator for the given parameters (masses, Yukawa couplings, reference `aS`)
    /// and options, without two-loop form factors ([`TwoLoopUnavailable`]).
    ///
    /// # Errors
    /// Invalid options ([`QcdOptions::validate`]).
    pub fn new(parameters: Parameters, options: QcdOptions) -> Result<Self> {
        options.validate()?;
        Ok(Self {
            parameters,
            options,
            two_loop: Arc::new(TwoLoopUnavailable),
        })
    }

    /// The same evaluator with a source of the two-loop form factors.
    pub fn with_two_loop(mut self, provider: Arc<dyn QcdFormFactorProvider>) -> Self {
        self.two_loop = provider;
        self
    }

    /// The parameters.
    pub fn parameters(&self) -> &Parameters {
        &self.parameters
    }

    /// The options.
    pub fn options(&self) -> &QcdOptions {
        &self.options
    }

    /// The renormalisation scale in GeV.
    pub fn mu_r(&self) -> f64 {
        self.options.mu_r_or(self.parameters.mh())
    }

    fn one_loop_inputs(&self) -> OneLoopInputs {
        OneLoopInputs::new(&self.parameters, self.mu_r())
    }

    fn two_loop_inputs(&self) -> TwoLoopInputs {
        let values = self.parameters.values();
        TwoLoopInputs {
            mh2: self.parameters.mh2(),
            mt: values.mt,
            mb: values.mb,
            yt: values.yt,
            yb: values.yb,
            nf: self.options.nf,
            mass_scheme: self.options.mass_scheme,
            yukawa_scheme: self.options.yukawa_scheme,
        }
    }

    /// Check a batch: physical, closed, at the Higgs mass of the parameters.
    fn check(&self, points: &KinematicsBatch<f64>) -> Result<()> {
        points.check_physical()?;
        let mh2 = self.parameters.mh2();
        if !((points.mh2 - mh2).abs() <= MH2_TOLERANCE * mh2) {
            return Err(Error::InvalidInput(format!(
                "the batch has mh2 = {} GeV^2 but the parameters have MH^2 = {mh2} GeV^2",
                points.mh2
            )));
        }
        points.check_closure(&DEFAULT_TOLERANCE)
    }

    /// pp_hj's form factors (normalisation of [`crate::types`] and [`super::one_loop`])
    /// of `contribution` for `subprocess` at `eps^order` at every point, with bounds on
    /// their absolute errors. Points are closed (`s = mH^2 - t - u`) first.
    ///
    /// # Errors
    /// Invalid points; a contribution or order that is not available (the outer error
    /// for the whole batch, per point failures inside).
    pub fn form_factors(
        &self,
        contribution: Contribution,
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        order: i8,
    ) -> Result<Vec<Result<Amplitude>>> {
        self.check(points)?;
        let points = points.closed();
        let mut table = self.amplitudes(contribution, subprocess, &points, order, order)?;
        Ok(table.pop().expect("one order"))
    }

    /// The plugin's returned form factors (its normalisation, the Yukawa coupling and its
    /// overall factor included; two of them for a quark channel) of a QCD contribution at
    /// `eps^order`, with absolute error bounds.
    ///
    /// # Errors
    /// As [`Self::form_factors`]; HEFT has no plugin normalisation.
    pub fn plugin_form_factors(
        &self,
        contribution: Contribution,
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        order: i8,
    ) -> Result<Vec<Result<Amplitude>>> {
        let y = match contribution.yukawa() {
            Some(crate::types::HeavyQuark::Top) => self.parameters.values().yt,
            Some(crate::types::HeavyQuark::Bottom) => self.parameters.values().yb,
            None => {
                return Err(Error::Unsupported(format!(
                    "{contribution:?} is not one of the plugin's QCD pieces"
                )));
            }
        };
        self.check(points)?;
        let closed = points.closed();
        let table = self.amplitudes(contribution, subprocess, &closed, order, order)?;
        Ok(table
            .into_iter()
            .next()
            .expect("one order")
            .into_iter()
            .enumerate()
            .map(|(index, result)| {
                result.map(|(values, errors)| {
                    let k = closed.get(index);
                    let converted = one_loop::to_plugin(subprocess, &values, k.s, k.t, k.u, y);
                    // Scale the bounds with the same factors (component by component).
                    let unit = [C::new(1.0, 0.0); 4];
                    let factors = one_loop::to_plugin(subprocess, &unit, k.s, k.t, k.u, y);
                    let bounds = std::array::from_fn(|i| errors[i] * factors[i].re.abs());
                    (converted, bounds)
                })
            })
            .collect())
    }

    /// The amplitudes of one contribution at the orders `low..=high` over a closed batch:
    /// `table[order - low][point]`.
    fn amplitudes(
        &self,
        contribution: Contribution,
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        low: i8,
        high: i8,
    ) -> Result<Vec<Vec<Result<Amplitude>>>> {
        let n = points.len();
        let zero = C::new(0.0, 0.0);
        let orders: Vec<i8> = (low..=high).collect();
        match contribution {
            Contribution::Heft => {
                let values: Vec<[C; 4]> = if subprocess.has_quarks() {
                    (0..n)
                        .map(|i| {
                            let k = points.get(i);
                            one_loop::heft_quark_form_factors(subprocess, k.s, k.t, k.u)
                                .expect("a quark subprocess")
                        })
                        .collect()
                } else {
                    FormFactorProvider::<f64>::form_factors(&HeftFormFactors, contribution, points)?
                        .into_iter()
                        .map(|f| f.values)
                        .collect()
                };
                Ok(orders
                    .iter()
                    .map(|&order| {
                        values
                            .iter()
                            .map(|v| {
                                let value = if order == 0 { *v } else { [zero; 4] };
                                let bound = std::array::from_fn(|i| {
                                    4.0 * f64::EPSILON * value[i].re.hypot(value[i].im)
                                });
                                Ok((value, bound))
                            })
                            .collect()
                    })
                    .collect())
            }
            Contribution::TopLoop | Contribution::BottomLoop => {
                if low < 0 || high > 2 {
                    return Err(Error::Unsupported(format!(
                        "the one-loop QCD amplitude ({}) is available at eps^0..eps^2, not \
                         eps^{low}..eps^{high}",
                        contribution.plugin_switch().unwrap_or("?")
                    )));
                }
                let inputs = self.one_loop_inputs();
                let mut table: Vec<Vec<Result<Amplitude>>> =
                    orders.iter().map(|_| Vec::with_capacity(n)).collect();
                for i in 0..n {
                    let k = points.get(i);
                    match one_loop::form_factors_all_orders(
                        contribution,
                        subprocess,
                        k.s,
                        k.t,
                        k.u,
                        &inputs,
                        high as u8,
                    ) {
                        Ok(all) => {
                            for (slot, &order) in orders.iter().enumerate() {
                                let f = &all[order as usize];
                                table[slot].push(Ok((f.values, f.errors)));
                            }
                        }
                        Err(error @ Error::Unsupported(_)) => return Err(error),
                        Err(error) => {
                            let message = error.to_string();
                            for row in table.iter_mut() {
                                row.push(Err(Error::Accuracy(message.clone())));
                            }
                        }
                    }
                }
                Ok(table)
            }
            Contribution::EwW | Contribution::EwZ => Err(Error::Unsupported(format!(
                "{contribution:?} is evaluated by the g g > H g evaluator only, at eps^0"
            ))),
            _ => {
                if low < -2 || high > 0 {
                    return Err(Error::Unsupported(format!(
                        "the two-loop QCD amplitudes are defined at eps^-2..eps^0, not \
                         eps^{low}..eps^{high}"
                    )));
                }
                let results = self.two_loop.two_loop(
                    contribution,
                    subprocess,
                    points,
                    &self.two_loop_inputs(),
                )?;
                if results.len() != n {
                    return Err(Error::InvalidInput(format!(
                        "the two-loop provider returned {} results for {n} points",
                        results.len()
                    )));
                }
                let log = (self.mu_r() * self.mu_r() / self.parameters.mh2()).ln();
                Ok(orders
                    .iter()
                    .map(|&order| {
                        results
                            .iter()
                            .map(|result| match result {
                                Ok(laurent) => laurent.at(order, log).ok_or_else(|| {
                                    Error::Unsupported(format!(
                                        "the two-loop provider has no eps^{order} coefficient"
                                    ))
                                }),
                                Err(error) => Err(Error::Accuracy(error.to_string())),
                            })
                            .collect()
                    })
                    .collect())
            }
        }
    }

    /// The orders at which each contribution of the terms enters, for the output mode:
    /// `(contribution, lowest, highest)` of the needed orders.
    fn needed_orders(&self, terms: &[Term]) -> Result<Vec<(Contribution, i8, i8)>> {
        let mut needed: Vec<(Contribution, i8, i8)> = Vec::new();
        for term in terms {
            for ((a, oa), (b, ob)) in self.order_pairs(term)? {
                for (c, o) in [(a, oa), (b, ob)] {
                    match needed.iter_mut().find(|(x, _, _)| *x == c) {
                        Some(entry) => {
                            entry.1 = entry.1.min(o);
                            entry.2 = entry.2.max(o);
                        }
                        None => needed.push((c, o, o)),
                    }
                }
            }
        }
        Ok(needed)
    }

    /// Evaluate terms over a batch of invariants (pp_hj's convention for every subprocess,
    /// module documentation of [`super::subprocess`]), summed over the helicities or for
    /// one configuration `(l1, l2, l4)` of the parton helicities of `p1`, `p2`, `p4`
    /// (normalised so that the eight configurations add up to the sum; for a quark
    /// subprocess [`super::quark_tensor::configuration_weights`]).
    ///
    /// # Errors
    /// Invalid points or options, an electroweak contribution, or a contribution or order
    /// that is not available; failures at single points are reported in
    /// [`QcdEvaluation::failures`].
    pub fn evaluate(
        &self,
        subprocess: Subprocess,
        terms: &[Term],
        points: &KinematicsBatch<f64>,
        alpha_s: AlphaS<'_>,
        helicity: HelicitySelection,
    ) -> Result<QcdEvaluation> {
        if terms.is_empty() {
            return Err(Error::InvalidInput("no term requested".into()));
        }
        self.check(points)?;
        alpha_s.check(points.len())?;
        let points = points.closed();
        let points = points.as_ref();
        let n = points.len();
        let needed = self.needed_orders(terms)?;
        // amplitude[contribution] = (low, table[order - low][point]).
        let mut tables = Vec::with_capacity(needed.len());
        for &(contribution, low, high) in &needed {
            tables.push((
                contribution,
                low,
                self.amplitudes(contribution, subprocess, points, low, high)?,
            ));
        }
        let find = |contribution: Contribution| {
            tables
                .iter()
                .find(|(c, _, _)| *c == contribution)
                .expect("every contribution of the terms was evaluated")
        };
        let reference = self.parameters.alpha_s();
        let mut evaluation = QcdEvaluation {
            values: vec![vec![f64::NAN; n]; terms.len()],
            errors: vec![vec![f64::INFINITY; n]; terms.len()],
            scales: vec![vec![f64::NAN; n]; terms.len()],
            failures: vec![None; n],
        };
        for i in 0..n {
            let k = points.get(i);
            let colour = subprocess.colour_factor() / subprocess.initial_state_average();
            let slots = subprocess.slot_invariants(k.s, k.t, k.u);
            let norms: [f64; 4] = match &slots {
                Some(slots) => {
                    let g = gram_diagonal(slots);
                    [g[0].sqrt(), g[1].sqrt(), 0.0, 0.0]
                }
                None => {
                    let g = gram_matrix(&k);
                    std::array::from_fn(|j| g[j][j].max(0.0).sqrt())
                }
            };
            let coefficients = |contribution: Contribution, order: i8| -> Result<Option<Amplitude>> {
                let (_, low, table) = find(contribution);
                let (lowest, highest) = order_range(contribution);
                if order < lowest || (order > highest && contribution != Contribution::Heft) {
                    return Ok(None);
                }
                if contribution == Contribution::Heft && order != 0 {
                    return Ok(None);
                }
                let index = usize::try_from(order - low).ok();
                let Some(row) = index.and_then(|index| table.get(index)) else {
                    return Ok(None);
                };
                let (values, errors) = match &row[i] {
                    Ok(amplitude) => amplitude.clone(),
                    Err(error) => {
                        return Err(Error::Accuracy(format!(
                            "{contribution:?} at eps^{order}: {error}"
                        )));
                    }
                };
                let stripped = self.parameters.stripped_prefactor(contribution);
                let power = alpha_s_power(alpha_s.value(reference, i), contribution.alpha_s_power_halves());
                let prefactor = C::new(stripped.re * power, stripped.im * power);
                let modulus = prefactor.re.hypot(prefactor.im);
                Ok(Some((
                    std::array::from_fn(|j| prefactor * values[j]),
                    std::array::from_fn(|j| modulus * errors[j]),
                )))
            };
            let quark_weights = slots.as_ref().map(|slots| match helicity {
                HelicitySelection::Summed => gram_diagonal(slots),
                HelicitySelection::Configuration(configuration) => {
                    configuration_weights(subprocess, configuration, slots)
                }
            });
            let bilinear = |a: &[C; 4], b: &[C; 4]| -> f64 {
                match &quark_weights {
                    Some(g) => {
                        colour * ((a[0].re * b[0].re + a[0].im * b[0].im) * g[0]
                            + (a[1].re * b[1].re + a[1].im * b[1].im) * g[1])
                    }
                    None => product(a, b, &k, helicity),
                }
            };
            let norm = |a: &[C; 4]| bilinear(a, a).max(0.0).sqrt();
            let delta_norm = |e: &[f64; 4]| colour.sqrt() * (0..4).map(|j| e[j] * norms[j]).sum::<f64>();
            let result: Result<Vec<(f64, f64, f64)>> = terms
                .iter()
                .map(|term| {
                    let mut value = 0.0;
                    let mut error = 0.0;
                    let mut bound = 0.0;
                    let pairs = self.order_pairs(term)?;
                    for ((a, oa), (b, ob)) in pairs {
                        let (Some(x), Some(y)) = (coefficients(a, oa)?, coefficients(b, ob)?) else {
                            continue;
                        };
                        let weight = if term.is_square() { 1.0 } else { 2.0 };
                        value += weight * bilinear(&x.0, &y.0);
                        let (nx, ny) = (norm(&x.0), norm(&y.0));
                        let (dx, dy) = (delta_norm(&x.1), delta_norm(&y.1));
                        error += weight * (dx * ny + nx * dy + dx * dy);
                        bound += weight * nx * ny;
                    }
                    let rounding = 16.0 * f64::EPSILON * bound;
                    let scale = if term.is_square() {
                        value.abs()
                    } else {
                        value.abs().max(1e-2 * bound)
                    };
                    Ok((value, error + rounding, scale))
                })
                .collect();
            match result {
                Ok(list) => {
                    for (t, (value, error, scale)) in list.into_iter().enumerate() {
                        evaluation.values[t][i] = value;
                        evaluation.errors[t][i] = error;
                        evaluation.scales[t][i] = scale;
                    }
                }
                Err(error) => evaluation.failures[i] = Some(format!("point {i}: {error}")),
            }
        }
        Ok(evaluation)
    }

    /// The products `((a, order_a), (b, order_b))` a term adds up for the output mode,
    /// each counted once with the term's weight (a square sums over ordered pairs of its
    /// side, an interference over the pairs of its two sides).
    fn order_pairs(&self, term: &Term) -> Result<Vec<((Contribution, i8), (Contribution, i8))>> {
        let left: Vec<Contribution> = term.left().iter().copied().collect();
        let right: Vec<Contribution> = term.right().iter().copied().collect();
        let mut pairs = Vec::new();
        for &a in &left {
            for &b in &right {
                match self.options.output {
                    QcdOutput::AmplitudeOrders { one_loop, two_loop } => {
                        let order = |c: Contribution| match c.loops() {
                            0 => 0,
                            1 => one_loop,
                            _ => two_loop,
                        };
                        pairs.push(((a, order(a)), (b, order(b))));
                    }
                    QcdOutput::Laurent { order } => {
                        let (low_a, high_a) = order_range(a);
                        let (low_b, high_b) = order_range(b);
                        for oa in low_a..=(order - low_b) {
                            let ob = order - oa;
                            for (c, o, high) in [(a, oa, high_a), (b, ob, high_b)] {
                                if o > high && c != Contribution::Heft {
                                    return Err(Error::Unsupported(format!(
                                        "the eps^{order} coefficient of {} needs {} at \
                                         eps^{o}, which is not available",
                                        crate::calculator::terms::term_name(term),
                                        c.plugin_switch().unwrap_or("HEFT")
                                    )));
                                }
                            }
                            if oa > high_a || ob > high_b {
                                // A HEFT amplitude beyond eps^0 vanishes.
                                continue;
                            }
                            pairs.push(((a, oa), (b, ob)));
                        }
                    }
                    QcdOutput::FiniteRemainder => {
                        if a.is_qcd_two_loop() || b.is_qcd_two_loop() {
                            return Err(Error::Unsupported(
                                "the finite remainder of the two-loop QCD terms is not yet \
                                 available: it needs the two-loop amplitudes"
                                    .into(),
                            ));
                        }
                        pairs.push(((a, 0), (b, 0)))
                    }
                }
            }
        }
        Ok(pairs)
    }
}

/// The Gram norm of a `g g > H g` amplitude given by its tensor coefficients (helper for
/// tests and diagnostics).
pub fn gg_norm(coefficients: &[C; 4], k: &Mandelstam<f64>) -> f64 {
    product(coefficients, coefficients, k, crate::matrix_element::HelicitySelection::Summed)
        .max(0.0)
        .sqrt()
}
