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
//! * [`QcdOutput::FiniteRemainder`]: every two-loop amplitude replaced by its finite
//!   remainder [`super::ir::finite_remainder`] (which needs the one-loop amplitude of the
//!   same Yukawa coupling at `eps^0..eps^2`), every other amplitude at `eps^0`; `|A2|^2`
//!   and interferences of two two-loop pieces are refused.
//!
//! The one-loop `g g > H g` amplitude beyond `eps^0` comes from the two-loop source
//! ([`QcdFormFactorProvider::one_loop`], the one-loop master integrals at the point); its
//! `eps^0` coefficient and every order of the quark channels from the closed forms of
//! [`super::one_loop`].
//!
//! # Errors and precision
//!
//! Every value comes with a bound on its absolute error from the bounds on the form
//! factors (triangle and Cauchy-Schwarz inequalities in the Gram norm), with
//! `||delta A|| <= sum_k |delta C_k| sqrt(G_kk)`. The one-loop amplitudes are evaluated to
//! the evaluator's tolerance ([`QcdEvaluator::with_tolerance`], relative to each
//! amplitude): the quark channels escalate from binary64 to double-double and MPFR
//! ([`super::one_loop::QuarkLoop`]), `g g > H g` through [`crate::top_loop::TopLoop`].
//! HEFT carries only its rounding; the two-loop bounds are the provider's.
//!
//! # Renormalisation scale
//!
//! The scale is [`QcdOptions::mu_r`] (default `MH`) or one value per point
//! ([`RenormalisationScale::PerPoint`]); it enters the one-loop amplitudes beyond `eps^0`
//! and the two-loop amplitudes. The MSbar masses and Yukawa couplings are taken at
//! [`QcdOptions::mu_m`] (default: the same scale): where it differs, the `eps^0`
//! coefficient of `ytqcd` and `ybqcd` moves by the difference of the on-shell and MSbar
//! counterterms, which is linear in the logarithm of the scale,
//! `F2^(0)(L, L_m) = F2^(0)(L) - D_1 (L_m - L)` with `D_1` the `L^1` coefficient of
//! `F2^(0)[on-shell] - F2^(0)[options' schemes]` (one more evaluation of the two-loop
//! source, at the same masses).

use std::sync::Arc;

use symbolica::domains::float::Complex;

use super::ir::{self, CataniOperator};
use super::one_loop::{self, OneLoopInputs, QuarkLoop};
use super::options::{QcdOptions, QcdOutput, RenormalisationScale, Scheme};
use super::provider::{LaurentFormFactors, QcdFormFactorProvider, TwoLoopInputs, TwoLoopUnavailable};
use super::quark_tensor::{configuration_weights, gram_diagonal};
use super::subprocess::Subprocess;
use crate::heft::HeftFormFactors;
use crate::kinematics::{DEFAULT_TOLERANCE, KinematicsBatch, Mandelstam, RECONSTRUCTION_SENSITIVITY};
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
    /// `values[term][point]` (NaN where the term failed at the point; the other terms of
    /// the point keep their values).
    pub values: Vec<Vec<f64>>,
    /// Bounds on the absolute errors (infinite where the term failed, or where no
    /// estimate could be formed).
    pub errors: Vec<Vec<f64>>,
    /// The scale of each value for relative errors: `|value|` for a square, the larger of
    /// `|value|` and `1e-2 * 2 ||A_L|| ||A_R||` for an interference.
    pub scales: Vec<Vec<f64>>,
    /// The failure at every point, if any.
    pub failures: Vec<Option<String>>,
    /// The kind of the error behind each failure ([`crate::ErrorKind::with_message`]
    /// raises it again).
    pub failure_kinds: Vec<Option<crate::ErrorKind>>,
}

/// One contribution at one order and one point: pp_hj's form factors and their bounds.
pub type Amplitude = ir::Amplitude;

/// A table of amplitudes: `table[order - low][point]`.
type Table = Vec<Vec<Result<Amplitude>>>;

/// The default amplitude tolerance of [`QcdEvaluator`]: `0.25` times pp_hj's default
/// precision target, the share the generic evaluator asks its providers for.
pub const DEFAULT_AMPLITUDE_TOLERANCE: f64 = 0.25 * crate::matrix_element::DEFAULT_PRECISION_TARGET;

/// The evaluator of the QCD pieces (module documentation).
#[derive(Clone)]
pub struct QcdEvaluator {
    parameters: Parameters,
    options: QcdOptions,
    two_loop: Arc<dyn QcdFormFactorProvider>,
    tolerance: f64,
}

impl std::fmt::Debug for QcdEvaluator {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("QcdEvaluator")
            .field("parameters", &self.parameters)
            .field("options", &self.options)
            .field("tolerance", &self.tolerance)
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
            tolerance: DEFAULT_AMPLITUDE_TOLERANCE,
        })
    }

    /// The same evaluator with another amplitude tolerance: the relative error to which
    /// the one-loop amplitudes are evaluated (default [`DEFAULT_AMPLITUDE_TOLERANCE`];
    /// `f64::INFINITY` takes the first binary64 value).
    ///
    /// # Errors
    /// [`Error::InvalidInput`] unless positive.
    pub fn with_tolerance(mut self, tolerance: f64) -> Result<Self> {
        if !(tolerance > 0.0) {
            return Err(Error::InvalidInput(format!(
                "the amplitude tolerance must be positive, got {tolerance}"
            )));
        }
        self.tolerance = tolerance;
        Ok(self)
    }

    /// The amplitude tolerance.
    pub fn tolerance(&self) -> f64 {
        self.tolerance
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

    /// The inputs of the two-loop source for `contribution`: the schemes of the quark it
    /// couples to ([`QcdOptions::schemes`]).
    fn two_loop_inputs_for(&self, contribution: Contribution) -> TwoLoopInputs {
        let mut inputs = self.two_loop_inputs();
        if let Some(quark) = contribution.yukawa() {
            (inputs.mass_scheme, inputs.yukawa_scheme) = self.options.schemes(quark);
        }
        inputs
    }

    fn two_loop_inputs(&self) -> TwoLoopInputs {
        let values = self.parameters.values();
        let inputs = self.parameters.inputs();
        TwoLoopInputs {
            mh2: self.parameters.mh2(),
            mt: values.mt,
            mb: values.mb,
            yt: values.yt,
            yb: values.yb,
            nf: self.options.nf,
            mass_scheme: self.options.mass_scheme,
            yukawa_scheme: self.options.yukawa_scheme,
            top_on_grid: inputs.top_on_qcd_grid(),
            bottom_on_grid: inputs.bottom_on_qcd_grid(),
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
        let mut table = self.amplitudes(
            contribution,
            subprocess,
            &points,
            order,
            order,
            RenormalisationScale::Reference,
        )?;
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
        let y = self.yukawa(contribution)?;
        self.check(points)?;
        let closed = points.closed();
        let table = self.amplitudes(
            contribution,
            subprocess,
            &closed,
            order,
            order,
            RenormalisationScale::Reference,
        )?;
        let column = table.into_iter().next().expect("one order");
        Ok(to_plugin_column(subprocess, &closed, column, y))
    }

    /// The Yukawa coupling of a QCD piece.
    fn yukawa(&self, contribution: Contribution) -> Result<f64> {
        match contribution.yukawa() {
            Some(crate::types::HeavyQuark::Top) => Ok(self.parameters.values().yt),
            Some(crate::types::HeavyQuark::Bottom) => Ok(self.parameters.values().yb),
            None => Err(Error::Unsupported(format!(
                "{contribution:?} is not one of the plugin's QCD pieces"
            ))),
        }
    }

    /// The finite remainder of a contribution's amplitude ([`super::ir`]) at every point
    /// of the batch, at the scale of the options: for a two-loop piece
    /// `[F2 - Ihat F1 / (8 pi^2)]_(eps^0)` with `F1` the one-loop amplitude of the same
    /// Yukawa coupling (the finite pieces: `F2^(0)`), for one-loop pieces and HEFT their
    /// `eps^0` form factors; pp_hj's normalisation, or the plugin's with `plugin` (QCD pieces
    /// only). Points are closed first.
    ///
    /// # Errors
    /// As [`Self::form_factors`].
    pub fn finite_remainder(
        &self,
        contribution: Contribution,
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        plugin: bool,
    ) -> Result<Vec<Result<Amplitude>>> {
        let y = if plugin { Some(self.yukawa(contribution)?) } else { None };
        self.check(points)?;
        let closed = points.closed();
        let column = if contribution.is_qcd_two_loop() {
            self.remainder_column(contribution, subprocess, &closed, RenormalisationScale::Reference, None)?
        } else {
            let table = self.amplitudes(contribution, subprocess, &closed, 0, 0, RenormalisationScale::Reference)?;
            table.into_iter().next().expect("one order")
        };
        Ok(match y {
            Some(y) => to_plugin_column(subprocess, &closed, column, y),
            None => column,
        })
    }

    /// The poles `eps^-2`, `eps^-1` of a two-loop piece against those predicted by Catani's
    /// operator from the one-loop amplitude of the same Yukawa coupling (zero for the
    /// pieces with a closed heavy-quark loop), at every point, at the scale of the options
    /// ([`super::ir::check_poles`]).
    ///
    /// # Errors
    /// As [`Self::form_factors`]; a contribution that is not a two-loop piece.
    pub fn infrared_poles(
        &self,
        contribution: Contribution,
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
    ) -> Result<Vec<Result<ir::PoleCheck>>> {
        if !contribution.is_qcd_two_loop() {
            return Err(Error::InvalidInput(format!("{contribution:?} is not a two-loop QCD piece")));
        }
        self.check(points)?;
        let closed = points.closed();
        let scale = RenormalisationScale::Reference;
        let two = self.amplitudes(contribution, subprocess, &closed, -2, 0, scale)?;
        let partner = ir::infrared_partner(contribution);
        let one = match partner {
            Some(p) => Some(self.amplitudes(p, subprocess, &closed, 0, 1, scale)?),
            None => None,
        };
        let reference_mu = self.mu_r();
        Ok((0..closed.len())
            .map(|i| {
                let two = column_at(&two, i)?;
                let one = match &one {
                    Some(table) => Some(column_at(table, i)?),
                    None => None,
                };
                let op = self.operator(subprocess, &closed, i, scale.value(reference_mu, i))?;
                Ok(ir::check_poles(&two, one.as_deref(), &op))
            })
            .collect())
    }

    /// Catani's operator at point `i` of a closed batch.
    fn operator(&self, subprocess: Subprocess, points: &KinematicsBatch<f64>, i: usize, mu: f64) -> Result<CataniOperator> {
        let k = points.get(i);
        CataniOperator::new(subprocess, k.s, k.t, k.u, mu, self.options.nf)
    }

    /// The finite remainders of a two-loop piece over a closed batch; `tables` gives the
    /// already evaluated amplitudes (`(contribution, low, table)`), else they are evaluated.
    fn remainder_column(
        &self,
        contribution: Contribution,
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        scale: RenormalisationScale<'_>,
        tables: Option<&[(Contribution, i8, Table)]>,
    ) -> Result<Vec<Result<Amplitude>>> {
        let partner = ir::infrared_partner(contribution);
        let lookup = |c: Contribution, low: i8, high: i8| -> Result<Table> {
            if let Some(found) = tables.and_then(|t| t.iter().find(|(x, _, _)| *x == c)) {
                let (_, have, table) = found;
                let from = usize::try_from(low - have).expect("the tables hold the orders of the remainder");
                return Ok(table[from..from + (high - low + 1) as usize]
                    .iter()
                    .map(|row| row.iter().map(|r| r.as_ref().map(|a| *a).map_err(|e| e.kind().with_message(e.message()))).collect())
                    .collect());
            }
            self.amplitudes(c, subprocess, points, low, high, scale)
        };
        let two = lookup(contribution, -2, 0)?;
        let one = match partner {
            Some(p) => Some(lookup(p, 0, 2)?),
            None => None,
        };
        let reference_mu = self.mu_r();
        Ok((0..points.len())
            .map(|i| {
                let two = column_at(&two, i)?;
                let one = match &one {
                    Some(table) => Some(column_at(table, i)?),
                    None => None,
                };
                let op = self.operator(subprocess, points, i, scale.value(reference_mu, i))?;
                ir::finite_remainder(&two, one.as_deref(), &op)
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
        scale: RenormalisationScale<'_>,
    ) -> Result<Vec<Vec<Result<Amplitude>>>> {
        scale.check(points.len())?;
        let reference_mu = self.mu_r();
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
                let (m, _) = inputs.loop_of(contribution)?;
                let mut table: Vec<Vec<Result<Amplitude>>> =
                    orders.iter().map(|_| Vec::with_capacity(n)).collect();
                // g g > H g beyond eps^0: the one-loop masters of the two-loop source
                let higher: Option<Vec<Result<LaurentFormFactors>>> =
                    if !subprocess.has_quarks() && high > 0 && m > 0.0 {
                        let results =
                            self.two_loop.one_loop(contribution, subprocess, points, &self.two_loop_inputs_for(contribution))?;
                        if results.len() != n {
                            return Err(Error::InvalidInput(format!(
                                "the one-loop source returned {} results for {n} points",
                                results.len()
                            )));
                        }
                        Some(results)
                    } else {
                        None
                    };
                // One kernel per batch: the quark loop's integrals at mH^2/m^2, or one
                // top-loop evaluator.
                let quark = subprocess.has_quarks().then(|| QuarkLoop::new(m, points.mh2));
                let mut top_loop = if subprocess.has_quarks() {
                    None
                } else {
                    Some(crate::top_loop::TopLoop::new()?)
                };
                for i in 0..n {
                    let k = points.get(i);
                    let result = match (&quark, top_loop.as_mut()) {
                        (Some(quark), _) => {
                            let slots = subprocess.slot_invariants(k.s, k.t, k.u).expect("a quark subprocess");
                            // The closure s = mH^2 - t - u rounds s by up to an ulp of
                            // |t| + |u| (the other invariants are inputs or derived alike).
                            let uncertainty = 2.0 * f64::EPSILON * (k.s.abs() + k.t.abs() + k.u.abs());
                            quark
                                .form_factors(
                                    slots.s12,
                                    uncertainty,
                                    scale.value(reference_mu, i),
                                    high as u8,
                                    self.tolerance,
                                )
                                .map(|(list, _)| one_loop::quark_list(&list))
                        }
                        // both transfers as given (the point is (mH^2, t, u)): a
                        // supplied u is not re-derived from s and t
                        (None, Some(top_loop)) => one_loop::gg_form_factors(
                            contribution,
                            top_loop,
                            k.t,
                            k.u,
                            points.mh2,
                            m,
                            0,
                            self.tolerance,
                        )
                        .and_then(|mut list| {
                            let zero = one_loop::OneLoopFormFactors {
                                values: [C::new(0.0, 0.0); 4],
                                errors: [0.0; 4],
                            };
                            for order in 1..=high.max(0) {
                                let value = match &higher {
                                    Some(results) => {
                                        let laurent = results[i]
                                            .as_ref()
                                            .map_err(|e| e.kind().with_message(e.message()))?;
                                        let mu = scale.value(reference_mu, i);
                                        let (values, errors) = laurent
                                            .at(order, (mu * mu / points.mh2).ln())
                                            .ok_or_else(|| {
                                                Error::Unsupported(format!(
                                                    "the one-loop source has no eps^{order} coefficient"
                                                ))
                                            })?;
                                        one_loop::OneLoopFormFactors { values, errors }
                                    }
                                    // a massless loop: no amplitude
                                    None => zero.clone(),
                                };
                                list.push(value);
                            }
                            Ok(list)
                        }),
                        (None, None) => unreachable!("a kernel per subprocess"),
                    };
                    match result {
                        Ok(all) => {
                            for (slot, &order) in orders.iter().enumerate() {
                                let f = &all[order as usize];
                                table[slot].push(Ok((f.values, f.errors)));
                            }
                        }
                        Err(error @ (Error::Unsupported(_) | Error::InvalidInput(_))) => return Err(error),
                        Err(error) => {
                            let (kind, message) = (error.kind(), error.message());
                            for row in table.iter_mut() {
                                row.push(Err(kind.with_message(message.clone())));
                            }
                        }
                    }
                }
                Ok(table)
            }
            Contribution::EwW | Contribution::EwZ => Err(Error::Unsupported(format!(
                "{contribution:?} (two-loop mixed QCD-electroweak) is evaluated by pp_hj's generic \
                 g g > H g evaluator, at eps^0, and cannot share a call with terms that need the QCD \
                 evaluator (quark subprocesses, two-loop QCD pieces, other QCD output modes): \
                 evaluate it in a separate call"
            ))),
            _ => {
                if low < -2 || high > 0 {
                    return Err(Error::Unsupported(format!(
                        "the two-loop QCD amplitudes are defined at eps^-2..eps^0, not \
                         eps^{low}..eps^{high}"
                    )));
                }
                if contribution.has_massive_bottom() && !(self.parameters.mb() > 0.0) {
                    return Err(Error::InvalidInput(format!(
                        "the two-loop QCD piece {} has a massive bottom loop and needs a \
                         positive bottom mass MB (got MB = 0)",
                        contribution.plugin_switch().unwrap_or("?")
                    )));
                }
                let inputs = self.two_loop_inputs_for(contribution);
                let results = self.two_loop.two_loop(contribution, subprocess, points, &inputs)?;
                if results.len() != n {
                    return Err(Error::InvalidInput(format!(
                        "the two-loop provider returned {} results for {n} points",
                        results.len()
                    )));
                }
                // a separate scale of the MSbar masses and Yukawa couplings: the difference
                // of the on-shell and MSbar counterterms (module documentation)
                let on_shell = match self.options.mu_m {
                    Some(_)
                        if ir::infrared_partner(contribution).is_some()
                            && contribution.yukawa().is_some_and(|q| self.options.has_running_masses(q)) =>
                    {
                        let os = TwoLoopInputs {
                            mass_scheme: Scheme::OnShell,
                            yukawa_scheme: Scheme::OnShell,
                            ..inputs
                        };
                        let list = self.two_loop.two_loop(contribution, subprocess, points, &os)?;
                        if list.len() != n {
                            return Err(Error::InvalidInput(format!(
                                "the two-loop provider returned {} results for {n} points",
                                list.len()
                            )));
                        }
                        Some(list)
                    }
                    _ => None,
                };
                let mh2 = points.mh2;
                Ok(orders
                    .iter()
                    .map(|&order| {
                        results
                            .iter()
                            .enumerate()
                            .map(|(i, result)| {
                                let laurent = result.as_ref().map_err(|e| e.kind().with_message(e.message()))?;
                                let mu = scale.value(reference_mu, i);
                                let log = (mu * mu / mh2).ln();
                                let (mut values, mut errors) = laurent.at(order, log).ok_or_else(|| {
                                    Error::Unsupported(format!(
                                        "the two-loop provider has no eps^{order} coefficient"
                                    ))
                                })?;
                                if let (Some(list), Some(mu_m), 0) = (&on_shell, self.options.mu_m, order) {
                                    let os = list[i].as_ref().map_err(|e| e.kind().with_message(e.message()))?;
                                    let shift = (mu_m * mu_m / mh2).ln() - log;
                                    let (d, e) = mass_scale_slope(laurent, os)?;
                                    for j in 0..4 {
                                        values[j] = values[j] - C::new(d[j].re * shift, d[j].im * shift);
                                        errors[j] += e[j] * shift.abs();
                                    }
                                }
                                Ok((values, errors))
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
        let mut add = |c: Contribution, low: i8, high: i8| match needed.iter_mut().find(|(x, _, _)| *x == c) {
            Some(entry) => {
                entry.1 = entry.1.min(low);
                entry.2 = entry.2.max(high);
            }
            None => needed.push((c, low, high)),
        };
        let remainder = self.options.output == QcdOutput::FiniteRemainder;
        for term in terms {
            for ((a, oa), (b, ob)) in self.order_pairs(term)? {
                for (c, o) in [(a, oa), (b, ob)] {
                    if remainder && c.is_qcd_two_loop() {
                        // the remainder: the two-loop orders and the partner's eps^0..eps^2
                        add(c, -2, 0);
                        if let Some(partner) = ir::infrared_partner(c) {
                            add(partner, 0, 2);
                        }
                    } else {
                        add(c, o, o);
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
    /// subprocess [`super::quark_tensor::configuration_weights`]), at the renormalisation
    /// scale `mu_r` (module documentation).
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
        mu_r: RenormalisationScale<'_>,
        helicity: HelicitySelection,
    ) -> Result<QcdEvaluation> {
        if terms.is_empty() {
            return Err(Error::InvalidInput("no term requested".into()));
        }
        self.check(points)?;
        alpha_s.check(points.len())?;
        mu_r.check(points.len())?;
        // a u reconstructed from s and t is uncertain by its rounding: propagated below
        let kinematic = points.reconstruction_uncertainties(self.parameters.mh2_parts());
        let points = points.closed();
        let points = points.as_ref();
        let n = points.len();
        let needed = self.needed_orders(terms)?;
        // Announce the pieces whose master integrals the source computes (every two-loop
        // piece; the one-loop g g > H g beyond eps^0), so that it obtains them all at once.
        let announced: Vec<Contribution> = needed
            .iter()
            .filter(|(c, _, high)| {
                c.is_qcd_two_loop()
                    || (!subprocess.has_quarks()
                        && matches!(c, Contribution::TopLoop | Contribution::BottomLoop)
                        && *high > 0)
            })
            .map(|(c, _, _)| *c)
            .collect();
        if !announced.is_empty() {
            self.two_loop.prepare(&announced, subprocess, points, &self.two_loop_inputs())?;
        }
        // amplitude[contribution] = (low, table[order - low][point]).
        let mut tables = Vec::with_capacity(needed.len());
        for &(contribution, low, high) in &needed {
            tables.push((
                contribution,
                low,
                self.amplitudes(contribution, subprocess, points, low, high, mu_r)?,
            ));
        }
        // the finite remainders of the two-loop pieces
        let remainders: Vec<(Contribution, Vec<Result<Amplitude>>)> = if self.options.output == QcdOutput::FiniteRemainder {
            needed
                .iter()
                .filter(|(c, _, _)| c.is_qcd_two_loop())
                .map(|&(c, _, _)| Ok((c, self.remainder_column(c, subprocess, points, mu_r, Some(&tables))?)))
                .collect::<Result<_>>()?
        } else {
            Vec::new()
        };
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
            failure_kinds: vec![None; n],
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
                let remainder = remainders.iter().find(|(c, _)| *c == contribution);
                let index = usize::try_from(order - low).ok();
                let row = match remainder {
                    Some((_, column)) => column,
                    None => match index.and_then(|index| table.get(index)) {
                        Some(row) => row,
                        None => return Ok(None),
                    },
                };
                let (values, errors) = match &row[i] {
                    Ok(amplitude) => amplitude.clone(),
                    Err(error) => {
                        return Err(error
                            .kind()
                            .with_message(format!("{contribution:?} at eps^{order}: {}", error.message())));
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
            // a configuration that a quark channel's helicity rules exclude (every class
            // weight zero) has an amplitude that vanishes whatever the form factors: its
            // values are exact zeros, without error
            let vanishing = quark_weights.is_some_and(|w| w.iter().all(|&x| x == 0.0));
            let delta_norm = |e: &[f64; 4]| {
                if vanishing { 0.0 } else { colour.sqrt() * (0..4).map(|j| e[j] * norms[j]).sum::<f64>() }
            };
            // Each term on its own: a term that fails leaves its value NaN and makes the
            // point fail (with the first failure's reason), the other terms keep theirs.
            let mut first_failure: Option<Error> = None;
            for (slot, term) in terms.iter().enumerate() {
                let result = (|| -> Result<(f64, f64, f64)> {
                    let mut value = 0.0;
                    let mut error = 0.0;
                    let mut bound = 0.0;
                    let pairs = self.order_pairs(term)?;
                    for ((a, oa), (b, ob)) in pairs {
                        let (Some(x), Some(y)) = (coefficients(a, oa)?, coefficients(b, ob)?) else {
                            continue;
                        };
                        let finite = |c: &[C; 4]| c.iter().all(|z| z.re.is_finite() && z.im.is_finite());
                        if !(finite(&x.0) && finite(&y.0)) {
                            return Err(Error::Accuracy(format!(
                                "the amplitudes {:?} and {:?} are not finite at (s, t, u) = \
                                 ({:e}, {:e}, {:e}) GeV^2",
                                term.left(),
                                term.right(),
                                k.s,
                                k.t,
                                k.u
                            )));
                        }
                        let weight = if term.is_square() { 1.0 } else { 2.0 };
                        value += weight * bilinear(&x.0, &y.0);
                        let (nx, ny) = (norm(&x.0), norm(&y.0));
                        let (dx, dy) = (delta_norm(&x.1), delta_norm(&y.1));
                        error += weight * (dx * ny + nx * dy + dx * dy);
                        bound += weight * nx * ny;
                    }
                    let mut rounding = 16.0 * f64::EPSILON * bound;
                    // each amplitude moves by at most RECONSTRUCTION_SENSITIVITY times the
                    // relative uncertainty of a reconstructed u, to first order
                    if let Some(kinematic) = &kinematic {
                        rounding += 2.0 * RECONSTRUCTION_SENSITIVITY * kinematic[i] * bound;
                    }
                    let scale = if term.is_square() {
                        value.abs()
                    } else {
                        value.abs().max(1e-2 * bound)
                    };
                    // finite amplitudes (checked above) whose products leave the range of
                    // binary64 (points extremely close to a collinear or soft limit): a
                    // failure with its reason, not a value without one. A non-finite error estimate is no
                    // estimate (the value is kept and misses the target), not an overflow.
                    if !(value.is_finite() && bound.is_finite()) {
                        return Err(Error::Accuracy(format!(
                            "the product of the amplitudes {:?} and {:?} or its bound (the product of \
                             their norms) overflows binary64 at (s, t, u) = ({:e}, {:e}, {:e}) GeV^2 \
                             (beyond 1.8e308: the point is extremely close to a collinear or soft limit)",
                            term.left(),
                            term.right(),
                            k.s,
                            k.t,
                            k.u
                        )));
                    }
                    Ok((value, error + rounding, scale))
                })();
                match result {
                    Ok((value, error, scale)) => {
                        evaluation.values[slot][i] = value;
                        evaluation.errors[slot][i] = if error.is_nan() { f64::INFINITY } else { error };
                        evaluation.scales[slot][i] = scale;
                    }
                    Err(error) => {
                        first_failure.get_or_insert(error);
                    }
                }
            }
            if let Some(error) = first_failure {
                evaluation.failures[i] = Some(format!("point {i}: {error}"));
                evaluation.failure_kinds[i] = Some(error.kind());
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
                        if a.is_qcd_two_loop() && b.is_qcd_two_loop() {
                            return Err(Error::Unsupported(format!(
                                "the finite remainder of {} is not defined at this order: it \
                                 multiplies two two-loop amplitudes ({} and {}); the remainder \
                                 is defined for the one-loop squares and the interferences of \
                                 two-loop with one-loop or HEFT amplitudes",
                                crate::calculator::terms::term_name(term),
                                a.plugin_switch().unwrap_or("?"),
                                b.plugin_switch().unwrap_or("?")
                            )));
                        }
                        pairs.push(((a, 0), (b, 0)))
                    }
                }
            }
        }
        Ok(pairs)
    }
}

/// The amplitudes of one point in a table (`table[order][point]`), or the first failure.
fn column_at(table: &Table, i: usize) -> Result<Vec<Amplitude>> {
    table
        .iter()
        .map(|row| row[i].as_ref().map(|a| *a).map_err(|e| e.kind().with_message(e.message())))
        .collect()
}

/// pp_hj's form factors over a closed batch converted to the plugin's (bounds scaled by
/// the same factors, component by component).
fn to_plugin_column(
    subprocess: Subprocess,
    points: &KinematicsBatch<f64>,
    column: Vec<Result<Amplitude>>,
    y: f64,
) -> Vec<Result<Amplitude>> {
    column
        .into_iter()
        .enumerate()
        .map(|(index, result)| {
            result.map(|(values, errors)| {
                let k = points.get(index);
                let converted = one_loop::to_plugin(subprocess, &values, k.s, k.t, k.u, y);
                let unit = [C::new(1.0, 0.0); 4];
                let factors = one_loop::to_plugin(subprocess, &unit, k.s, k.t, k.u, y);
                let bounds = std::array::from_fn(|i| errors[i] * factors[i].re.abs());
                (converted, bounds)
            })
        })
        .collect()
}

/// The `L^1` coefficient of `eps^0` of `on_shell - msbar` (the slope of the counterterm
/// difference in `L`), with a bound.
fn mass_scale_slope(msbar: &LaurentFormFactors, on_shell: &LaurentFormFactors) -> Result<Amplitude> {
    let get = |f: &LaurentFormFactors| -> Result<([C; 4], [f64; 4])> {
        let k = usize::try_from(-f.leading_order)
            .ok()
            .filter(|&k| k < f.coefficients.len())
            .ok_or_else(|| Error::Unsupported("the two-loop provider has no eps^0 coefficient".into()))?;
        Ok((f.coefficients[k][1], f.errors[k][1]))
    };
    let (a, ea) = get(msbar)?;
    let (b, eb) = get(on_shell)?;
    Ok((std::array::from_fn(|j| b[j] - a[j]), std::array::from_fn(|j| ea[j] + eb[j])))
}

/// The Gram norm of a `g g > H g` amplitude given by its tensor coefficients (helper for
/// tests and diagnostics).
pub fn gg_norm(coefficients: &[C; 4], k: &Mandelstam<f64>) -> f64 {
    product(coefficients, coefficients, k, crate::matrix_element::HelicitySelection::Summed)
        .max(0.0)
        .sqrt()
}
