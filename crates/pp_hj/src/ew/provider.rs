//! [`EwProvider`]: the electroweak form factors as a
//! [`FormFactorProvider`](crate::matrix_element::FormFactorProvider) for
//! [`MatrixElement`](crate::matrix_element::MatrixElement).
//!
//! ```no_run
//! use std::sync::Arc;
//! use pp_hj::Contribution;
//! use pp_hj::ew::engine::EngineOptions;
//! use pp_hj::ew::provider::EwProvider;
//! use pp_hj::matrix_element::{MatrixElement, Term};
//! use pp_hj::params::Parameters;
//!
//! let parameters = Parameters::default();
//! let provider = Arc::new(EwProvider::new(&parameters, EngineOptions::default()).unwrap());
//! let engine = MatrixElement::new(parameters)
//!     .with_provider(Contribution::EwW, provider.clone())
//!     .with_provider(Contribution::EwZ, provider);
//! // engine.evaluate(&[Term::ew_squared(), Term::ew_heft_interference()], &points, ..)
//! # let _ = (engine, Term::ew_squared());
//! ```
//!
//! The provider owns an [`EwEngine`] and the boson masses of the [`Parameters`] it was
//! built with; the Higgs mass is the batch's `mh2` (which [`MatrixElement`] takes from the
//! same parameters). For each point of a [`KinematicsBatch`] it builds the exact point
//! with [`EwPoint::from_invariants`] (the batch's `t` and `u` are kept, so soft and
//! collinear points are not degraded by `u = mH^2 - s - t`), snapping `mH^2 / mV^2` to the
//! nearest stored ratio within [`EngineOptions::mass_ratio_tolerance`] and transporting in
//! `b` otherwise. [`SnapConvention::KeepST`] instead keeps `s` and `t` as the old code
//! did ([`EwPoint::from_rationals`]).
//!
//! [`MatrixElement`]: crate::matrix_element::MatrixElement

use std::path::Path;
use std::sync::Arc;

use symbolica::domains::rational::Rational;

use super::engine::{EngineOptions, EwEngine, EwEstimate, SnapConvention};
use super::transport::EwPoint;
use crate::cache::{PointBank, default_bank_dir};
use crate::kinematics::KinematicsBatch;
use crate::matrix_element::{EstimatedFormFactors, FormFactorProvider};
use crate::params::Parameters;
use crate::{Contribution, Error, FormFactors, Result};

/// Electroweak form-factor provider for [`Contribution::EwW`] and [`Contribution::EwZ`].
#[derive(Debug, Clone)]
pub struct EwProvider {
    engine: Arc<EwEngine>,
    mw2: f64,
    mz2: f64,
}

impl EwProvider {
    /// A provider on the bank shipped with the repository ([`default_bank_dir`]: the
    /// `PP_HJ_CACHE_DIR` variable or `data/cache` of the source tree; every `*.pphj`
    /// file there is loaded, so the full legacy banks can simply be added to it).
    ///
    /// # Errors
    /// [`Error::Cache`] or [`Error::Io`] when the bank cannot be loaded, and as
    /// [`EwEngine::new`].
    pub fn new(parameters: &Parameters, options: EngineOptions) -> Result<Self> {
        Self::from_bank_files(parameters, &[default_bank_dir()], options)
    }

    /// A provider on the bank files or directories given (directories contribute every
    /// `*.pphj` file they hold), loaded lazily into one [`PointBank`].
    ///
    /// # Errors
    /// As [`EwProvider::new`]; [`Error::InvalidInput`] for an empty list.
    pub fn from_bank_files(
        parameters: &Parameters,
        paths: &[impl AsRef<Path>],
        options: EngineOptions,
    ) -> Result<Self> {
        if paths.is_empty() {
            return Err(Error::InvalidInput(
                "no bank file or directory given".into(),
            ));
        }
        let bank = PointBank::new();
        for path in paths {
            let path = path.as_ref();
            if path.is_dir() {
                bank.load_dir(path)?;
            } else {
                bank.load(path)?;
            }
        }
        Self::from_bank(parameters, Arc::new(bank), options)
    }

    /// A provider on an existing bank (shared, e.g. with other providers or a writer).
    ///
    /// # Errors
    /// As [`EwEngine::new`].
    pub fn from_bank(
        parameters: &Parameters,
        bank: Arc<PointBank>,
        options: EngineOptions,
    ) -> Result<Self> {
        Ok(Self::with_engine(
            parameters,
            Arc::new(EwEngine::new(bank, options)?),
        ))
    }

    /// A provider on an existing engine, with the boson masses of `parameters`.
    pub fn with_engine(parameters: &Parameters, engine: Arc<EwEngine>) -> Self {
        Self {
            engine,
            mw2: parameters.mw() * parameters.mw(),
            mz2: parameters.mz() * parameters.mz(),
        }
    }

    /// The engine.
    pub fn engine(&self) -> &Arc<EwEngine> {
        &self.engine
    }

    /// `mV^2` in GeV^2 of the boson of `contribution`.
    ///
    /// # Errors
    /// [`Error::Unsupported`] for a contribution other than `EwW` or `EwZ`.
    pub fn mass_squared(&self, contribution: Contribution) -> Result<f64> {
        match contribution {
            Contribution::EwW => Ok(self.mw2),
            Contribution::EwZ => Ok(self.mz2),
            other => Err(Error::Unsupported(format!(
                "the electroweak provider does not compute {other:?}"
            ))),
        }
    }

    /// The exact points of a batch for the boson of `contribution`, one result per point.
    ///
    /// # Errors
    /// As [`EwProvider::mass_squared`]; per point as [`EwPoint::from_invariants`].
    pub fn points(
        &self,
        contribution: Contribution,
        batch: &KinematicsBatch<f64>,
    ) -> Result<Vec<Result<EwPoint>>> {
        let mv2 = self.mass_squared(contribution)?;
        if batch.s.len() != batch.t.len() || batch.s.len() != batch.u.len() {
            return Err(Error::InvalidInput(
                "the s, t and u columns of the batch differ in length".into(),
            ));
        }
        let tolerance = self.engine.options().mass_ratio_tolerance;
        let convention = self.engine.options().snap_convention;
        Ok((0..batch.len())
            .map(|i| match convention {
                SnapConvention::KeepTU => EwPoint::from_invariants(
                    batch.s[i], batch.t[i], batch.u[i], batch.mh2, mv2, tolerance,
                ),
                SnapConvention::KeepST => {
                    let exact = |name: &str, value: f64| {
                        Rational::try_from(value).map_err(|_| {
                            Error::InvalidInput(format!("{name} = {value} is not finite"))
                        })
                    };
                    EwPoint::from_rationals(
                        exact("s", batch.s[i])?,
                        exact("t", batch.t[i])?,
                        exact("mH^2", batch.mh2)?,
                        exact("mV^2", mv2)?,
                        tolerance,
                    )
                }
            })
            .collect())
    }

    /// The form factors of `contribution` over a batch with one tolerance per point,
    /// with everything the engine reports. Points whose kinematics are invalid fail
    /// individually.
    ///
    /// # Errors
    /// As [`EwProvider::points`] and [`EwEngine::evaluate`].
    pub fn evaluate(
        &self,
        contribution: Contribution,
        batch: &KinematicsBatch<f64>,
        tolerance: &[f64],
    ) -> Result<Vec<Result<EwEstimate>>> {
        if tolerance.len() != batch.len() {
            return Err(Error::InvalidInput(format!(
                "{} tolerances for {} points",
                tolerance.len(),
                batch.len()
            )));
        }
        let points = self.points(contribution, batch)?;
        let mut valid = Vec::with_capacity(points.len());
        let mut valid_tolerance = Vec::with_capacity(points.len());
        let mut slots = Vec::with_capacity(points.len());
        for (i, point) in points.into_iter().enumerate() {
            match point {
                Ok(point) => {
                    slots.push(Ok(valid.len()));
                    valid.push(point);
                    valid_tolerance.push(tolerance[i]);
                }
                Err(error) => slots.push(Err(error)),
            }
        }
        let mut results: Vec<Option<Result<EwEstimate>>> = self
            .engine
            .evaluate(&valid, &valid_tolerance)?
            .into_iter()
            .map(Some)
            .collect();
        Ok(slots
            .into_iter()
            .map(|slot| match slot {
                Ok(index) => results[index].take().expect("each result is taken once"),
                Err(error) => Err(error),
            })
            .collect())
    }
}

fn at_point(index: usize, error: Error) -> Error {
    match error {
        Error::InvalidInput(m) => Error::InvalidInput(format!("point {index}: {m}")),
        Error::Kinematics(m) => Error::Kinematics(format!("point {index}: {m}")),
        Error::Cache(m) => Error::Cache(format!("point {index}: {m}")),
        Error::Accuracy(m) => Error::Accuracy(format!("point {index}: {m}")),
        Error::Unsupported(m) => Error::Unsupported(format!("point {index}: {m}")),
        other => other,
    }
}

impl FormFactorProvider<f64> for EwProvider {
    /// The form factors at the engine's default tolerance
    /// ([`EngineOptions::tolerance`]). With [`EngineOptions::strict`] a point that misses
    /// the tolerance is an [`Error::Accuracy`]; any failing point fails the batch with
    /// an error naming it (use [`EwProvider::evaluate`] for per-point results).
    fn form_factors(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
    ) -> Result<Vec<FormFactors<f64>>> {
        let tolerance = vec![self.engine.options().tolerance; points.len()];
        let strict = self.engine.options().strict;
        self.evaluate(contribution, points, &tolerance)?
            .into_iter()
            .enumerate()
            .map(|(index, result)| {
                let estimate = result.map_err(|e| at_point(index, e))?;
                if strict && !estimate.met {
                    return Err(Error::Accuracy(format!(
                        "point {index}: the {contribution:?} form factors reach a relative \
                         amplitude error of {:.3e}, above the tolerance {:.3e} (escalation: {})",
                        estimate.relative_error(),
                        estimate.tolerance,
                        estimate.escalations.join("; ")
                    )));
                }
                Ok(estimate.form_factors)
            })
            .collect()
    }

    /// The form factors with the engine's estimate of the amplitude's relative error in
    /// the helicity-summed Gram norm, escalating per point until `tolerance` is met or
    /// the ladder ends (then the best value with its larger estimate). A point for which
    /// no value can be produced fails the batch with an error naming it.
    fn form_factors_estimated(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
        tolerance: &[f64],
    ) -> Result<Vec<EstimatedFormFactors<f64>>> {
        self.evaluate(contribution, points, tolerance)?
            .into_iter()
            .enumerate()
            .map(|(index, result)| {
                let estimate = result.map_err(|e| at_point(index, e))?;
                Ok(EstimatedFormFactors {
                    relative_error: estimate.relative_error(),
                    form_factors: estimate.form_factors,
                })
            })
            .collect()
    }
}
