//! The finite-top one-loop form factors as a [`FormFactorProvider`] for
//! [`crate::matrix_element::MatrixElement`], which registers it by default.
//!
//! The provider reads `t`, `u` and `mh2` of a [`KinematicsBatch`]
//! ([`Point::MassAndTransfers`], so that neither a small invariant nor the Higgs mass is
//! obtained by a cancelling subtraction) and the top mass `MT` of the [`Parameters`] it was
//! built with. Its error estimate is the top loop's own bound on the relative error of
//! the amplitude in the Gram norm, which is what
//! [`FormFactorProvider::form_factors_estimated`] asks for, so the per-point tolerance is
//! passed on unchanged ([`TopLoop::evaluate_with`]).
//!
//! Besides that estimate it returns the top loop's bounds on the absolute errors of the
//! single form factors ([`Evaluation::form_factor_errors`]) through
//! [`FormFactorProvider::form_factors_bounded_per_point`], from which the matrix element
//! bounds single helicity amplitudes far more tightly than through the Gram norm.
//!
//! The OneLoopMaster kernels need one evaluator per thread: the provider builds one
//! evaluator on first use and clones it (about a microsecond) for every call and, in a
//! parallel call, for every worker. A call made inside a rayon pool spreads batches of at
//! least 64 points over that pool, unless it comes from a
//! [`crate::matrix_element::MatrixElement`] that evaluates serially
//! ([`crate::matrix_element::provider_may_parallelise`]); a call made outside any pool runs
//! on the calling thread and never starts rayon's global pool.

use std::sync::OnceLock;
use std::sync::atomic::{AtomicU64, Ordering};

use rayon::prelude::*;

use super::{Evaluation, Options, Point, Precision, TopLoop};
use crate::kinematics::{KinematicsBatch, at_point};
use crate::matrix_element::{
    BoundedFormFactors, EstimatedFormFactors, FormFactorProvider, provider_may_parallelise,
};
use crate::params::Parameters;
use crate::{Contribution, Error, FormFactors, Result};
use symbolica::domains::float::Complex;

/// Smallest batch that a provider call spreads over the current rayon pool.
const PARALLEL_POINTS: usize = 64;

/// Counts of the evaluations a [`TopLoopProvider`] performed, by the arithmetic of the
/// returned value.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct TopLoopStatistics {
    /// Points returned from binary64 arithmetic.
    pub double: u64,
    /// Points returned from double-double arithmetic.
    pub double_double: u64,
    /// Points returned from MPFR arithmetic.
    pub multi: u64,
    /// Points returned with an estimate above the requested tolerance (best value after
    /// the whole escalation); also counted under their arithmetic.
    pub not_met: u64,
    /// Points for which no value could be produced.
    pub failed: u64,
}

impl TopLoopStatistics {
    /// Points for which a value was returned.
    pub fn evaluated(&self) -> u64 {
        self.double + self.double_double + self.multi
    }

    /// Points that needed more than binary64.
    pub fn escalated(&self) -> u64 {
        self.double_double + self.multi
    }
}

#[derive(Default)]
struct Counters {
    double: AtomicU64,
    double_double: AtomicU64,
    multi: AtomicU64,
    not_met: AtomicU64,
    failed: AtomicU64,
}

/// [`FormFactorProvider`] of [`Contribution::TopLoop`] (module documentation).
pub struct TopLoopProvider {
    mt: f64,
    options: Options,
    template: OnceLock<std::result::Result<TopLoop, String>>,
    counters: Counters,
}

impl std::fmt::Debug for TopLoopProvider {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("TopLoopProvider")
            .field("mt", &self.mt)
            .field("options", &self.options)
            .field("statistics", &self.statistics())
            .finish()
    }
}

impl TopLoopProvider {
    /// The provider for the top mass `MT` of `parameters`, with the default [`Options`]
    /// (whose tolerance applies to [`FormFactorProvider::form_factors`]; the estimated
    /// entry points take the tolerance per point). The kernels are built on first use.
    pub fn new(parameters: &Parameters) -> Self {
        Self {
            mt: parameters.mt(),
            options: Options::default(),
            template: OnceLock::new(),
            counters: Counters::default(),
        }
    }

    /// The provider of the bottom loop ([`Contribution::BottomLoop`]): the same form
    /// factors with the bottom mass `MB` of `parameters` in the loop (the normalisation of
    /// [`crate::types`] with `mt -> mb`).
    pub fn bottom(parameters: &Parameters) -> Self {
        Self {
            mt: parameters.mb(),
            options: Options::default(),
            template: OnceLock::new(),
            counters: Counters::default(),
        }
    }

    /// The provider for a top mass `mt` in GeV (positive and finite) and the given
    /// options ([`Options::validate`]).
    pub fn with_options(mt: f64, options: Options) -> Result<Self> {
        if !(mt > 0.0 && mt.is_finite()) {
            return Err(Error::InvalidInput(format!(
                "the top-quark mass must be positive and finite, got {mt}"
            )));
        }
        options.validate()?;
        Ok(Self {
            mt,
            options,
            template: OnceLock::new(),
            counters: Counters::default(),
        })
    }

    /// The top mass in GeV.
    pub fn mt(&self) -> f64 {
        self.mt
    }

    /// The options.
    pub fn options(&self) -> &Options {
        &self.options
    }

    /// The evaluations performed so far, by arithmetic.
    pub fn statistics(&self) -> TopLoopStatistics {
        let load = |counter: &AtomicU64| counter.load(Ordering::Relaxed);
        TopLoopStatistics {
            double: load(&self.counters.double),
            double_double: load(&self.counters.double_double),
            multi: load(&self.counters.multi),
            not_met: load(&self.counters.not_met),
            failed: load(&self.counters.failed),
        }
    }

    /// Set the counters of [`Self::statistics`] to zero.
    pub fn reset_statistics(&self) {
        for counter in [
            &self.counters.double,
            &self.counters.double_double,
            &self.counters.multi,
            &self.counters.not_met,
            &self.counters.failed,
        ] {
            counter.store(0, Ordering::Relaxed);
        }
    }

    fn template(&self) -> Result<&TopLoop> {
        self.template
            .get_or_init(|| TopLoop::with_options(self.options).map_err(|e| e.to_string()))
            .as_ref()
            .map_err(|message| Error::Unsupported(message.clone()))
    }

    fn record(&self, result: &Result<Evaluation>, tolerance: f64) {
        let counter = match result {
            Ok(evaluation) => {
                if !(evaluation.relative_error <= tolerance) {
                    self.counters.not_met.fetch_add(1, Ordering::Relaxed);
                }
                match evaluation.precision {
                    Precision::Double => &self.counters.double,
                    Precision::DoubleDouble => &self.counters.double_double,
                    Precision::Multi(_) => &self.counters.multi,
                }
            }
            Err(_) => &self.counters.failed,
        };
        counter.fetch_add(1, Ordering::Relaxed);
    }

    /// The top-loop evaluation at every point of `points` with one tolerance per point
    /// ([`TopLoop::evaluate_with`]): one result per point, with the arithmetic used and the
    /// per-form-factor bounds. The outer error concerns the whole call (mismatched
    /// lengths, kernels that cannot be built); per-point errors do not name the point.
    ///
    /// Batches of at least 64 points are spread over the current rayon pool when
    /// [`provider_may_parallelise`] allows it (module documentation).
    pub fn evaluate(
        &self,
        points: &KinematicsBatch<f64>,
        tolerance: &[f64],
    ) -> Result<Vec<Result<Evaluation>>> {
        let n = points.len();
        if points.t.len() != n || points.u.len() != n || tolerance.len() != n {
            return Err(Error::InvalidInput(format!(
                "a top-loop batch needs equal numbers of s, t, u and tolerances, got {}, {}, {} and {}",
                n,
                points.t.len(),
                points.u.len(),
                tolerance.len()
            )));
        }
        if self.mt == 0.0 {
            // A massless loop (MB = 0 for the bottom loop) gives no amplitude: the heavy-quark
            // loop needs a mass insertion, its form factors vanish like m log^2 m.
            let zero = FormFactors {
                values: [Complex::new(0.0, 0.0); 4],
            };
            return Ok((0..n)
                .map(|_| {
                    Ok(Evaluation {
                        form_factors: zero.clone(),
                        relative_error: 0.0,
                        form_factor_errors: [0.0; 4],
                        precision: Precision::Double,
                    })
                })
                .collect());
        }
        let template = self.template()?;
        let point = |index: usize| Point::MassAndTransfers {
            mh2: points.mh2,
            t: points.t[index],
            u: points.u[index],
        };
        let evaluate = |evaluator: &mut TopLoop, index: usize| {
            let result = evaluator.evaluate_with(point(index), self.mt, tolerance[index]);
            self.record(&result, tolerance[index]);
            result
        };
        Ok(if n >= PARALLEL_POINTS && provider_may_parallelise() {
            (0..n)
                .into_par_iter()
                .with_min_len(16)
                .map_init(|| template.clone(), evaluate)
                .collect()
        } else {
            let mut evaluator = template.clone();
            (0..n)
                .map(|index| evaluate(&mut evaluator, index))
                .collect()
        })
    }

    fn check(contribution: Contribution) -> Result<()> {
        // The provider serves the one-loop heavy-quark loop of its mass: the top loop, or
        // the bottom loop when built with the bottom mass ([`Self::bottom`]).
        if matches!(contribution, Contribution::TopLoop | Contribution::BottomLoop) {
            Ok(())
        } else {
            Err(Error::Unsupported(format!(
                "the top-loop provider has no form factors for {contribution:?}"
            )))
        }
    }
}

impl FormFactorProvider<f64> for TopLoopProvider {
    /// The form factors to the tolerance of the provider's [`Options`] (default 1e-10); a
    /// point that misses it, or fails, fails the batch with an error naming it.
    fn form_factors(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
    ) -> Result<Vec<FormFactors<f64>>> {
        Self::check(contribution)?;
        let tolerance = vec![self.options.tolerance; points.len()];
        self.evaluate(points, &tolerance)?
            .into_iter()
            .enumerate()
            .map(|(index, result)| {
                let evaluation = result.map_err(|e| at_point(index, e))?;
                if !(evaluation.relative_error <= self.options.tolerance) {
                    return Err(Error::Accuracy(format!(
                        "point {index}: the top-loop form factors reach an estimated relative \
                         error of {:.3e}, above the tolerance {:.3e}",
                        evaluation.relative_error, self.options.tolerance
                    )));
                }
                Ok(evaluation.form_factors)
            })
            .collect()
    }

    /// The form factors with the top loop's error estimate, per-point tolerance; the best
    /// value where the tolerance cannot be reached. A point without any value fails the
    /// batch with an error naming it.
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

    /// Native per-point results ([`TopLoopProvider::evaluate`]).
    fn form_factors_estimated_per_point(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
        tolerance: &[f64],
    ) -> Result<Vec<Result<EstimatedFormFactors<f64>>>> {
        Self::check(contribution)?;
        Ok(self
            .evaluate(points, tolerance)?
            .into_iter()
            .map(|result| {
                result.map(|evaluation| EstimatedFormFactors {
                    form_factors: evaluation.form_factors,
                    relative_error: evaluation.relative_error,
                })
            })
            .collect())
    }

    /// Native per-point results with the per-form-factor bounds
    /// [`Evaluation::form_factor_errors`].
    fn form_factors_bounded_per_point(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
        tolerance: &[f64],
    ) -> Option<Result<Vec<Result<BoundedFormFactors<f64>>>>> {
        let evaluate = || -> Result<_> {
            Self::check(contribution)?;
            Ok(self
                .evaluate(points, tolerance)?
                .into_iter()
                .map(|result| {
                    result.map(|evaluation| BoundedFormFactors {
                        estimated: EstimatedFormFactors {
                            form_factors: evaluation.form_factors,
                            relative_error: evaluation.relative_error,
                        },
                        absolute_errors: Some(evaluation.form_factor_errors),
                    })
                })
                .collect())
        };
        Some(evaluate())
    }
}
