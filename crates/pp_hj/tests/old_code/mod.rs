//! The inputs of the old code (the MadGraph plugin `higgsew`), rebuilt for the tests that
//! compare with its numbers. Nothing here is part of the library, which evaluates every
//! point at the masses it is given.
//!
//! * [`card`]: the inputs of the old plugin's `param_card.dat`: the masses of
//!   [`SmInputs::electroweak_reference`] (`MH = 125.09`, `MT = ymt = 173`) with `aEWM1`
//!   truncated to `132.2319` (`MW = 80.38499404477372`); the old reference numbers were
//!   produced with it.
//! * [`grid_point`]: the electroweak point the old code evaluated. Its boundary grid sits
//!   at the mass ratios `13074/5399` (W) and `14631/7775` (Z), and it replaced a requested
//!   `mH^2 / mV^2` within [`GRID_RATIO_TOLERANCE`] of one of them by that ratio, keeping
//!   `s / mV^2`, `t / mV^2` and the overall `mV^-4` (`u` absorbs the shift). That is the
//!   exact point of the Higgs mass `mH'^2 = b_grid mV^2` at the same `s`, `t` and `mV`,
//!   which the tests evaluate through the exact API ([`EwPoint::from_rationals`]).
//! * [`invariants`]: the invariants the old code formed from momenta.
//! * [`GridPointProvider`]: the electroweak form factors at the old code's points, as a
//!   provider for [`MatrixElement`](pp_hj::matrix_element::MatrixElement).

#![allow(dead_code)]

use std::sync::Arc;

use pp_hj::ew::engine::{EwEngine, EwEstimate};
use pp_hj::ew::transport::{EwPoint, KinematicsPolicy, MassRatio};
use pp_hj::kinematics::{KinematicsBatch, PhaseSpacePoint, minkowski_dot};
use pp_hj::matrix_element::{EstimatedFormFactors, FormFactorProvider};
use pp_hj::params::{Parameters, SmInputs, decimal};
use pp_hj::symbolica::domains::rational::Rational;
use pp_hj::{Contribution, Error, FormFactors, Invariants, Result};

/// W mass of the old plugin's `param_card.dat` ([`card`]).
pub const MW: f64 = 80.38499404477372;

/// The largest distance of a requested `mH^2 / mV^2` from a ratio of the old grid that
/// the old code replaced by the grid's ratio (its `Rationalize` tolerance).
pub const GRID_RATIO_TOLERANCE: f64 = 1e-4;

/// The inputs of the old plugin's `param_card.dat`: [`SmInputs::electroweak_reference`]
/// (`MH = 125.09`, `MT = ymt = 173`) with `aEWM1` truncated to `132.2319`.
pub fn card() -> SmInputs {
    SmInputs {
        aewm1: decimal("132.2319").expect("a decimal"),
        ..SmInputs::electroweak_reference()
    }
}

/// The parameters of [`card`].
pub fn parameters() -> Parameters {
    Parameters::new(card()).expect("the old param_card gives valid parameters")
}

/// The ratio of the old grid that the old code used for `mH^2 / mV^2`: the grid's W or Z
/// ratio within [`GRID_RATIO_TOLERANCE`], if any.
pub fn grid_ratio(mh2: &Rational, mv2: &Rational) -> Option<Rational> {
    let requested = mh2 / mv2;
    let tolerance = Rational::try_from(GRID_RATIO_TOLERANCE).expect("finite");
    MassRatio::ALL
        .into_iter()
        .map(MassRatio::value)
        .find(|ratio| (&requested - ratio).abs() <= tolerance)
}

/// The point the old code evaluated for `(s, t)` at `mH^2`, `mV^2` (GeV^2, exact): its
/// grid's mass ratio with `s`, `t` and `mV^2` kept, i.e. the exact point at
/// `mH'^2 = b_grid mV^2`; the requested point itself when no grid ratio is near.
///
/// # Errors
/// As [`EwPoint::from_rationals`] (a point outside the physical region).
pub fn try_grid_point(
    s: Rational,
    t: Rational,
    mh2: Rational,
    mv2: Rational,
) -> pp_hj::Result<EwPoint> {
    let higgs = match grid_ratio(&mh2, &mv2) {
        Some(ratio) => &ratio * &mv2,
        None => mh2,
    };
    EwPoint::from_rationals(s, t, higgs, mv2)
}

/// [`try_grid_point`] for a physical point.
pub fn grid_point(s: Rational, t: Rational, mh2: Rational, mv2: Rational) -> EwPoint {
    try_grid_point(s, t, mh2, mv2).expect("a physical point")
}

/// [`try_grid_point`] from the exact binary values of `f64` invariants.
///
/// # Errors
/// [`pp_hj::Error::InvalidInput`] for non-finite input; as [`try_grid_point`].
pub fn try_grid_point_f64(s: f64, t: f64, mh2: f64, mv2: f64) -> pp_hj::Result<EwPoint> {
    let r = |name: &str, x: f64| {
        Rational::try_from(x)
            .map_err(|_| pp_hj::Error::InvalidInput(format!("{name} = {x} is not finite")))
    };
    try_grid_point(r("s", s)?, r("t", t)?, r("mH^2", mh2)?, r("mV^2", mv2)?)
}

/// [`try_grid_point_f64`] for a physical point.
pub fn grid_point_f64(s: f64, t: f64, mh2: f64, mv2: f64) -> EwPoint {
    try_grid_point_f64(s, t, mh2, mv2).expect("a physical point")
}

/// [`grid_point`] with `s / mV^2` and `t / mV^2` rationalised as the old `expew.wls` did
/// (the simplest rational within a relative `1e-16`, as [`EwPoint::from_f64`] with the
/// default [`KinematicsPolicy`]).
pub fn grid_point_rationalised(s: f64, t: f64, mh2: f64, mv2: f64) -> EwPoint {
    let rationalised =
        EwPoint::from_f64(s, t, mh2, mv2, &KinematicsPolicy::default()).expect("a physical point");
    let mv2 = rationalised.mv2().clone();
    let [s_over, t_over, _] = rationalised.point();
    let mh2 = Rational::try_from(mh2).expect("finite");
    grid_point(s_over * &mv2, t_over * &mv2, mh2, mv2)
}

/// The point of the shift that keeps `t` and `u` instead (`s` absorbs it): the exact
/// point at `mH'^2 = b_grid mV^2` with `s' = mH'^2 - t - u`.
pub fn grid_point_keeping_t_u(t: f64, u: f64, mh2: f64, mv2: f64) -> EwPoint {
    let r = |x: f64| Rational::try_from(x).expect("finite");
    let (t, u, mv2) = (r(t), r(u), r(mv2));
    let higgs = match grid_ratio(&r(mh2), &mv2) {
        Some(ratio) => &ratio * &mv2,
        None => r(mh2),
    };
    let s = &(&higgs - &t) - &u;
    EwPoint::from_rationals(s, t, higgs, mv2).expect("a physical point")
}

/// The invariants exactly as the old plugin formed them from momenta: `s = (p1 + p2)^2`
/// and `t = (p1 - pg)^2` from all four components, `u` implied by `mh2 - s - t`
/// (inaccurate near the collinear limits; for reproducing old numbers digit by digit).
pub fn invariants(point: &PhaseSpacePoint<f64>, mh2: f64) -> Invariants<f64> {
    let [p1, p2, _, pg] = point.momenta;
    let sum: [f64; 4] = std::array::from_fn(|k| p1[k] + p2[k]);
    let difference: [f64; 4] = std::array::from_fn(|k| p1[k] - pg[k]);
    Invariants {
        s: minkowski_dot(&sum, &sum),
        t: minkowski_dot(&difference, &difference),
        mh2,
    }
}

/// Electroweak form factors for `EwW` and `EwZ` from an [`EwEngine`] at the points the old
/// code evaluated ([`try_grid_point_f64`] with the batch's `s`, `t` and `mH^2` and the
/// boson masses of the parameters), so that tests can reproduce the old numbers through
/// [`MatrixElement`](pp_hj::matrix_element::MatrixElement).
pub struct GridPointProvider {
    engine: Arc<EwEngine>,
    mw2: f64,
    mz2: f64,
}

impl GridPointProvider {
    /// A provider on `engine` with the W and Z masses of `parameters`.
    pub fn new(engine: Arc<EwEngine>, parameters: &Parameters) -> Self {
        Self {
            engine,
            mw2: parameters.mw() * parameters.mw(),
            mz2: parameters.mz() * parameters.mz(),
        }
    }

    /// The engine's results at the old code's points, one per point of `batch`.
    pub fn evaluate(
        &self,
        contribution: Contribution,
        batch: &KinematicsBatch<f64>,
        tolerance: &[f64],
    ) -> Result<Vec<Result<EwEstimate>>> {
        let mv2 = match contribution {
            Contribution::EwW => self.mw2,
            Contribution::EwZ => self.mz2,
            other => {
                return Err(Error::Unsupported(format!(
                    "the grid-point provider does not compute {other:?}"
                )));
            }
        };
        let mut valid = Vec::new();
        let mut valid_tolerance = Vec::new();
        let mut slots = Vec::new();
        for i in 0..batch.len() {
            match try_grid_point_f64(batch.s[i], batch.t[i], batch.mh2, mv2) {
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

impl FormFactorProvider<f64> for GridPointProvider {
    fn claim_calling_thread(&self) -> Result<bool> {
        self.engine.claim_calling_thread()
    }

    /// At the engine's tolerance; a point that misses it is an error when the engine is
    /// strict.
    fn form_factors(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
    ) -> Result<Vec<FormFactors<f64>>> {
        let tolerance = vec![self.engine.options().tolerance; points.len()];
        let strict = self.engine.options().strict;
        self.evaluate(contribution, points, &tolerance)?
            .into_iter()
            .map(|result| {
                let estimate = result?;
                if strict && !estimate.met {
                    return Err(Error::Accuracy(format!(
                        "{contribution:?}: relative error {:.3e} above {:.3e}",
                        estimate.relative_error(),
                        estimate.tolerance
                    )));
                }
                Ok(estimate.form_factors)
            })
            .collect()
    }

    fn form_factors_estimated(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
        tolerance: &[f64],
    ) -> Result<Vec<EstimatedFormFactors<f64>>> {
        self.form_factors_estimated_per_point(contribution, points, tolerance)?
            .into_iter()
            .collect()
    }

    fn form_factors_estimated_per_point(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
        tolerance: &[f64],
    ) -> Result<Vec<Result<EstimatedFormFactors<f64>>>> {
        if tolerance.len() != points.len() {
            return Err(Error::InvalidInput(format!(
                "{} tolerances for {} points",
                tolerance.len(),
                points.len()
            )));
        }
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
