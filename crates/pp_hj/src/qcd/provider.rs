//! The interface of the two-loop QCD form factors.
//!
//! The six two-loop pieces need the two-loop master integrals of the QCD boundary grid
//! (at its nodes, or transported) and the plugin's coefficients; they are supplied by an
//! implementation of [`QcdFormFactorProvider`]: [`super::grid_provider::GridProvider`],
//! which the [`crate::calculator::Calculator`] registers by default. A
//! [`super::evaluator::QcdEvaluator`] built without one ([`TwoLoopUnavailable`]) and the
//! generic `g g > H g` evaluator ([`TwoLoopPlaceholder`]) refuse the two-loop pieces with
//! [`Error::Unsupported`] ([`unavailable`]).

use symbolica::domains::float::Complex;

use super::options::Scheme;
use super::subprocess::Subprocess;
use crate::kinematics::KinematicsBatch;
use crate::matrix_element::FormFactorProvider;
use crate::{Contribution, Error, FormFactors, Result};

/// What a two-loop request depends on besides the point.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TwoLoopInputs {
    /// Squared Higgs mass in GeV^2.
    pub mh2: f64,
    /// Top-quark mass in GeV.
    pub mt: f64,
    /// Bottom-quark mass in GeV (positive for the pieces with a massive bottom loop: the
    /// evaluator rejects them at `MB = 0`).
    pub mb: f64,
    /// Top Yukawa coupling.
    pub yt: f64,
    /// Bottom Yukawa coupling.
    pub yb: f64,
    /// Number of light flavours.
    pub nf: u8,
    /// Scheme of the mass of the quark the piece couples to (its mass counterterms; the
    /// evaluator passes the scheme of that quark, [`super::options::QcdOptions::schemes`]).
    pub mass_scheme: Scheme,
    /// Scheme of the Yukawa coupling of the piece.
    pub yukawa_scheme: Scheme,
    /// Whether `mt^2/mH^2` is the QCD grid's `23/12` exactly (to `1e-35`,
    /// [`crate::params::SmInputs::top_on_qcd_grid`]): the grid's top records apply as they
    /// are, although the binary64 `mt` and `mh2` reproduce the ratio only to rounding.
    pub top_on_grid: bool,
    /// Whether `mb^2/mH^2` is the QCD grid's `441/390625` exactly (to `1e-35`).
    pub bottom_on_grid: bool,
}

/// Laurent and logarithm coefficients of one contribution's form factors at one point,
/// in pp_hj's normalisation ([`crate::types`], [`super::one_loop`]).
#[derive(Clone, Debug, PartialEq)]
pub struct LaurentFormFactors {
    /// The power of `eps` of `coefficients[0]` (`-2` for the two-loop pieces).
    pub leading_order: i8,
    /// `coefficients[k][n]`: the form factors (`F1..F4`, or `F1, F2` and zeros for a quark
    /// channel) multiplying `eps^(leading_order + k) L^n`, `L = ln(mu_R^2 / mH^2)`,
    /// `n = 0..=2`.
    pub coefficients: Vec<[[Complex<f64>; 4]; 3]>,
    /// Bounds on the absolute errors of `coefficients`.
    pub errors: Vec<[[f64; 4]; 3]>,
}

impl LaurentFormFactors {
    /// The form factors at `eps^order` for `L = ln(mu_R^2/mH^2)`, with absolute errors,
    /// or `None` outside the stored orders.
    pub fn at(&self, order: i8, log: f64) -> Option<([Complex<f64>; 4], [f64; 4])> {
        let index = usize::try_from(order - self.leading_order).ok()?;
        let coefficients = self.coefficients.get(index)?;
        let errors = &self.errors[index];
        let mut values = [Complex::new(0.0, 0.0); 4];
        let mut bounds = [0.0; 4];
        for (n, (row, error)) in coefficients.iter().zip(errors).enumerate() {
            let weight = log.powi(n as i32);
            if weight == 0.0 {
                // L = 0: only L^0 contributes (an infinite bound times 0 is no error)
                continue;
            }
            for i in 0..4 {
                values[i] = values[i] + Complex::new(row[i].re * weight, row[i].im * weight);
                bounds[i] += error[i] * weight.abs();
            }
        }
        Some((values, bounds))
    }
}

/// A source of the two-loop QCD form factors (implemented with the transported masters in
/// a later version).
pub trait QcdFormFactorProvider: Send + Sync + std::fmt::Debug {
    /// Announce every QCD contribution that an evaluation is about to ask for at the points
    /// of `points` (before the per-contribution calls), so that a source that computes the
    /// master integrals can obtain all of them at once, in parallel. The default does
    /// nothing; errors concern the whole call (a missing bank or licence).
    fn prepare(
        &self,
        _contributions: &[Contribution],
        _subprocess: Subprocess,
        _points: &KinematicsBatch<f64>,
        _inputs: &TwoLoopInputs,
    ) -> Result<()> {
        Ok(())
    }

    /// The form factors of a two-loop piece (one of [`Contribution::QCD_TWO_LOOP`]) for
    /// `subprocess` at every point of `points` (invariants `s, t, u` of pp_hj's convention
    /// at the batch's `mh2`), renormalised and not IR-subtracted, as Laurent coefficients
    /// `eps^-2..eps^0` and polynomials in `L = ln(mu_R^2/mH^2)`. A point at which no value
    /// can be produced is an `Err` in its slot; the outer `Err` concerns the whole call.
    fn two_loop(
        &self,
        contribution: Contribution,
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        inputs: &TwoLoopInputs,
    ) -> Result<Vec<Result<LaurentFormFactors>>>;

    /// The form factors of a one-loop piece ([`Contribution::TopLoop`] or
    /// [`Contribution::BottomLoop`]) at `eps^0..eps^2` from the transported one-loop
    /// masters, as Laurent coefficients (`leading_order` 0) and polynomials in `L`. The
    /// evaluator asks for them where the closed forms of [`super::one_loop`] stop: the
    /// `eps^1` and `eps^2` coefficients of `g g > H g`. The default has none
    /// ([`Error::Unsupported`]).
    fn one_loop(
        &self,
        contribution: Contribution,
        _subprocess: Subprocess,
        _points: &KinematicsBatch<f64>,
        _inputs: &TwoLoopInputs,
    ) -> Result<Vec<Result<LaurentFormFactors>>> {
        Err(Error::Unsupported(format!(
            "the eps^1 and eps^2 coefficients of the one-loop g g > H g amplitude ({}) are not \
             yet available here: they need the one-loop master integrals at the point (a node \
             of the QCD master banks, or their transport)",
            contribution.plugin_switch().unwrap_or("top")
        )))
    }
}

/// The message of a two-loop piece asked of a source that does not provide it
/// ([`TwoLoopUnavailable`], [`TwoLoopPlaceholder`]).
pub fn unavailable(contribution: Contribution) -> Error {
    Error::Unsupported(format!(
        "the two-loop QCD piece {} ({contribution:?}) is not available from this source: pp_hj's \
         default source of the two-loop pieces is qcd::grid_provider::GridProvider (the master \
         integrals of the QCD boundary grid), which the Calculator and the QcdEvaluator use",
        contribution.plugin_switch().unwrap_or("?")
    ))
}

/// A source without the two-loop form factors: every request fails with [`unavailable`]
/// (for callers that want no two-loop pieces, or no transports and no banks at all).
#[derive(Clone, Copy, Debug, Default)]
pub struct TwoLoopUnavailable;

impl QcdFormFactorProvider for TwoLoopUnavailable {
    fn two_loop(
        &self,
        contribution: Contribution,
        _subprocess: Subprocess,
        _points: &KinematicsBatch<f64>,
        _inputs: &TwoLoopInputs,
    ) -> Result<Vec<Result<LaurentFormFactors>>> {
        Err(unavailable(contribution))
    }
}

/// The form-factor provider of the two-loop QCD pieces in the generic `g g > H g`
/// evaluator ([`crate::matrix_element::MatrixElement`]), which does not evaluate them:
/// every request fails with [`unavailable`]. The [`crate::calculator::Calculator`] sends
/// terms with two-loop pieces to the QCD evaluator instead.
#[derive(Clone, Copy, Debug, Default)]
pub struct TwoLoopPlaceholder;

impl FormFactorProvider<f64> for TwoLoopPlaceholder {
    fn form_factors(
        &self,
        contribution: Contribution,
        _points: &KinematicsBatch<f64>,
    ) -> Result<Vec<FormFactors<f64>>> {
        Err(unavailable(contribution))
    }
}
