//! Two-loop mixed QCD-electroweak form factors of `g g -> H g`.
//!
//! The form factors are linear combinations of canonical master integrals of a planar
//! (48 masters) and a non-planar (61 masters) family, each needed at several crossings of
//! the invariants. The masters are obtained by transporting stored boundary values to the
//! requested point with RustFlow. This module fixes the interchange types between the
//! storage of boundary values ([`BoundaryRecord`], [`BoundarySource`]) and the transport.
//!
//! # Layout
//!
//! * [`provider`]: [`provider::EwProvider`], the
//!   [`FormFactorProvider`](crate::matrix_element::FormFactorProvider) for `EwW` and
//!   `EwZ` that [`MatrixElement`](crate::matrix_element::MatrixElement) uses.
//! * [`engine`]: the production evaluator: source selection over a
//!   [`PointBank`](crate::cache::PointBank), RustFlow's canonical kernel, the compiled
//!   projection, precision control by escalation, optional bank growth.
//! * [`projection`]: the 2,470 projection coefficients compiled into one Symbolica
//!   evaluator, with the propagation of all errors to the amplitude.
//! * [`cell`]: singular polynomials of the systems, cells and the source-selection cost.
//! * [`transport`]: exact points ([`transport::EwPoint`]) and RustFlow's checked
//!   transport ([`transport::EwEvaluator`], the escalation's last rung).
//! * [`germ`], [`seeds`], [`timing`]: physical root sheets and chambers, the shipped
//!   native seeds, stage timing.
//!
//! # Without a Symbolica licence
//!
//! Without `SYMBOLICA_LICENSE` only one thread per user may use Symbolica's symbolic
//! kernel ([`crate::symbolic_guard`]). Every public function of this module that uses it
//! passes [`crate::symbolic_guard::enter`] first and returns [`crate::Error::Unsupported`]
//! (the licence error) on any other thread than the owner, instead of letting Symbolica
//! abort the process: building an engine, a provider, a checked evaluator
//! ([`transport::EwEvaluator::new`], [`transport::EwEvaluator::with_seeds`]) or a
//! projection ([`projection::Projection::new`], [`projection::Projection::with_cache`],
//! [`projection::Projection::shared`] before the shared one exists), every evaluation of
//! the engine and of the checked evaluator (its transports and projections), and
//! [`transport::cached_boundary`] (RustFlow's domain test). Each of these aborted the
//! process when called on another thread without the guard. The other helpers work on
//! the data of systems that are already loaded, with exact rational arithmetic, symbol
//! copies or compiled code, and work on any thread (checked without a licence on a
//! thread that is not the owner): [`transport::EwPoint`], [`transport::coordinates`],
//! [`transport::cached_boundary_unchecked`], [`transport::boundary_record`], the
//! root-sheet and chamber functions of [`germ`], [`cell::SingularSet::of_system`] and the
//! cells and costs of [`cell`], [`seeds::load_seeds`] and [`seeds::parse_bundle`], and
//! [`projection::Projection::evaluate`] (`examples/ew_unlicensed_probe.rs` lists the
//! restricted calls of the per-point work).

use std::sync::Arc;

use symbolica::domains::float::{Complex, Float};
use symbolica::domains::rational::Rational;

use crate::Result;

pub mod cell;
pub mod engine;
pub mod germ;
pub mod projection;
pub mod provider;
pub mod seeds;
pub mod timing;
pub mod transport;

/// The two canonical systems of master integrals.
#[derive(
    Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, serde::Serialize, serde::Deserialize,
)]
pub enum Family {
    /// `Planar_EW1`, 48 masters, 2 square roots.
    Planar,
    /// `NP_EW1`, 61 masters, 8 square roots.
    Nonplanar,
}

impl Family {
    /// Number of master integrals.
    pub fn dimension(self) -> usize {
        match self {
            Family::Planar => 48,
            Family::Nonplanar => 61,
        }
    }

    /// Number of registered square roots of the canonical system.
    pub fn roots(self) -> usize {
        match self {
            Family::Planar => 2,
            Family::Nonplanar => 8,
        }
    }
}

/// Values of all masters of one family at one point: the unit stored in caches.
///
/// `point` holds the three coordinates of the canonical system, `(s, t, b)` in units of the
/// vector-boson mass squared with `b = mH^2 / mV^2`, as exact rationals. A crossing of the
/// physical invariants is a different point. `root_sheets[k]` is `true` when root `k + 1`
/// of the system is on the sheet opposite to the principal square root at `point`.
/// `coefficients[n][i]` is the coefficient of `epsilon^n` of master `i`, for `n = 0..=4`,
/// and `errors[n][i]` an estimate of its absolute error.
#[derive(Clone, Debug)]
pub struct BoundaryRecord {
    /// Family the values belong to.
    pub family: Family,
    /// `(s, t, b)` in units of `mV^2`.
    pub point: [Rational; 3],
    /// Sheet of each registered square root; length [`Family::roots`].
    pub root_sheets: Vec<bool>,
    /// `[epsilon order][master]`, five rows of [`Family::dimension`] entries.
    pub coefficients: Vec<Vec<Complex<Float>>>,
    /// Absolute error estimates, same shape as `coefficients`.
    pub errors: Vec<Vec<Float>>,
    /// Decimal digits to which the values are trusted, in the sense
    /// `error <= 10^-digits * max(1, |value|)`.
    pub verified_digits: u32,
    /// Free-text origin of the values.
    pub provenance: String,
}

/// A store of boundary values that the transport draws its starting points from and feeds
/// its verified results back into.
pub trait BoundarySource: Send + Sync {
    /// Up to `limit` records of `family` in the same kinematic chamber as `target`
    /// (same signs of `s`, `t`, `u = b - s - t`, `b` and `4 - b`, and for the
    /// non-planar family of `4 - b + s`, see [`germ::Chamber`]), nearest first.
    /// Implementations may use a coarser label; callers that transport check the full
    /// [`cell::Cell`] themselves.
    fn nearest(
        &self,
        family: Family,
        target: &[Rational; 3],
        limit: usize,
    ) -> Result<Vec<Arc<BoundaryRecord>>>;

    /// Add a record. Implementations decide whether a record at an existing point replaces
    /// the stored one (it should when it is more accurate).
    fn insert(&self, record: BoundaryRecord) -> Result<()>;

    /// Number of stored records of `family`.
    fn len(&self, family: Family) -> usize;
}
