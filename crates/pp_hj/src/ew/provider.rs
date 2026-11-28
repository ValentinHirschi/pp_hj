//! [`EwProvider`]: the electroweak form factors as a [`FormFactorProvider`] for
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
//! with [`EwPoint::from_invariants`]: the batch's `t` and `u` are kept, so soft and
//! collinear points are not degraded by `u = mH^2 - s - t`, and by default
//! ([`SnapConvention::Exact`]) the mass ratio is the requested one exactly, the kernel
//! transporting in `b` from sources at the nearest stored ratio. The snapping conventions
//! [`SnapConvention::KeepTU`] and [`SnapConvention::KeepST`] (the old code's, through
//! [`EwPoint::from_rationals`]) reproduce numbers computed at the stored ratio: the
//! snapped point is then the target of the estimate, and the shift to the requested
//! masses is reported for information ([`EwEstimate::displacement`]).
//!
//! # Threads
//!
//! Without a Symbolica licence the provider follows the rule of
//! [`crate::symbolic_guard`]: it is built and evaluates only on the owner thread of the
//! process's restricted Symbolica state (the first thread that derived [`Parameters`] or
//! built or ran an engine, until it exits; [`EwProvider::thread_affinity`]). On any
//! other thread its constructors and every method that evaluates return
//! [`Error::Unsupported`] instead of letting Symbolica abort the process.
//! [`MatrixElement`] keeps an evaluation that needs it on the calling thread
//! ([`FormFactorProvider::claim_calling_thread`]). With a licence nothing is restricted
//! and the engine uses its own pool of [`EngineOptions::threads`].
//!
//! [`MatrixElement`]: crate::matrix_element::MatrixElement

use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::thread::ThreadId;

use symbolica::domains::rational::Rational;

use super::engine::{EngineOptions, EwEngine, EwEstimate, SnapConvention};
use super::transport::EwPoint;
use crate::cache::{LoadReport, PointBank, default_banks};
use crate::kinematics::KinematicsBatch;
#[cfg(doc)]
use crate::matrix_element::MatrixElement;
use crate::matrix_element::{EstimatedFormFactors, FormFactorProvider};
use crate::params::Parameters;
use crate::{Contribution, Error, FormFactors, Result};

/// Electroweak form-factor provider for [`Contribution::EwW`] and [`Contribution::EwZ`].
#[derive(Debug, Clone)]
pub struct EwProvider {
    engine: Arc<EwEngine>,
    mw2: f64,
    mz2: f64,
    sources: Arc<Vec<LoadReport>>,
}

impl EwProvider {
    /// A provider on the banks every computation should use
    /// ([`crate::cache::default_banks`]): every `*.pphj` file of the directory named by
    /// `PP_HJ_CACHE_DIR` (where downloaded banks such as the converted grid of the old
    /// code, and banks grown by earlier runs, belong) merged with the shipped bank
    /// embedded in the library. What was loaded is listed by [`EwProvider::sources`].
    ///
    /// # Errors
    /// [`Error::Cache`], [`Error::InvalidInput`] or [`Error::Io`] when a bank cannot be
    /// loaded, and as [`EwEngine::new`].
    pub fn new(parameters: &Parameters, options: EngineOptions) -> Result<Self> {
        let banks = default_banks(&[])?;
        let mut provider = Self::from_bank(parameters, Arc::new(banks.bank), options)?;
        provider.sources = Arc::new(banks.sources);
        Ok(provider)
    }

    /// A provider on the bank files or directories given (directories contribute every
    /// `*.pphj` file they hold), loaded lazily into one [`PointBank`]. Neither
    /// `PP_HJ_CACHE_DIR` nor the embedded bank is added.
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
        let mut sources = Vec::new();
        for path in paths {
            let path = path.as_ref();
            if path.is_dir() {
                sources.extend(bank.load_dir(path)?);
            } else {
                sources.push(bank.load(path)?);
            }
        }
        let mut provider = Self::from_bank(parameters, Arc::new(bank), options)?;
        provider.sources = Arc::new(sources);
        Ok(provider)
    }

    /// A provider on [`crate::cache::default_banks`] with `explicit` bank files or
    /// directories loaded first.
    ///
    /// # Errors
    /// As [`EwProvider::new`].
    pub fn with_default_banks(
        parameters: &Parameters,
        explicit: &[PathBuf],
        options: EngineOptions,
    ) -> Result<Self> {
        let banks = default_banks(explicit)?;
        let mut provider = Self::from_bank(parameters, Arc::new(banks.bank), options)?;
        provider.sources = Arc::new(banks.sources);
        Ok(provider)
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
            sources: Arc::new(Vec::new()),
        }
    }

    /// The engine.
    pub fn engine(&self) -> &Arc<EwEngine> {
        &self.engine
    }

    /// The bank files and buffers this provider's constructor loaded (empty for
    /// [`EwProvider::from_bank`] and [`EwProvider::with_engine`]).
    pub fn sources(&self) -> &[LoadReport] {
        &self.sources
    }

    /// Without a Symbolica licence, the thread that may call this provider now (the owner
    /// of the restricted state, [`EwEngine::owner_thread`]); `None` with a licence, and
    /// while no live thread owns it (the next caller becomes the owner). A caller that
    /// runs providers on a pool of threads must call this one on the calling thread
    /// ([`FormFactorProvider::claim_calling_thread`]).
    pub fn thread_affinity(&self) -> Option<ThreadId> {
        self.engine.owner_thread()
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
                SnapConvention::Exact => EwPoint::from_invariants(
                    batch.s[i], batch.t[i], batch.u[i], batch.mh2, mv2, 0.0,
                ),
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
    /// As [`EwProvider::points`] and [`EwEngine::evaluate`] (including
    /// [`Error::Unsupported`] without a licence on a thread that may not use Symbolica,
    /// [`EwProvider::thread_affinity`]).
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
    /// With a licence `Ok(false)`; without one the evaluation stays on the calling thread,
    /// which must be allowed to use Symbolica ([`EwEngine::claim_calling_thread`]).
    fn claim_calling_thread(&self) -> Result<bool> {
        self.engine.claim_calling_thread()
    }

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
    /// no value can be produced fails the batch with an error naming it; use
    /// [`FormFactorProvider::form_factors_estimated_per_point`] to keep the others.
    fn form_factors_estimated(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
        tolerance: &[f64],
    ) -> Result<Vec<EstimatedFormFactors<f64>>> {
        self.form_factors_estimated_per_point(contribution, points, tolerance)?
            .into_iter()
            .enumerate()
            .map(|(index, result)| result.map_err(|e| at_point(index, e)))
            .collect()
    }

    /// One result per point from a single evaluation of the batch: a point for which no
    /// value can be produced (invalid kinematics, outside the supported region, beyond
    /// the bank's reach) fails alone. The outer `Err` is returned only for a tolerance
    /// list of the wrong length, a contribution other than `EwW` and `EwZ`, mismatched
    /// batch columns, or a call without a Symbolica licence from a thread that may not use
    /// it ([`EwProvider::thread_affinity`]).
    fn form_factors_estimated_per_point(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
        tolerance: &[f64],
    ) -> Result<Vec<Result<EstimatedFormFactors<f64>>>> {
        Ok(self
            .evaluate(contribution, points, tolerance)?
            .into_iter()
            .map(|result| {
                result.map(|estimate| EstimatedFormFactors {
                    relative_error: estimate.relative_error(),
                    form_factors: estimate.form_factors,
                })
            })
            .collect())
    }
}
