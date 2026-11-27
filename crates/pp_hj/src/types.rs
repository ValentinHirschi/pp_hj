//! Value types and conventions shared by every module.
//!
//! # Conventions
//!
//! The process is `g(p1) g(p2) -> H(p3) g(p4)` with physical momenta (incoming `p1`, `p2`,
//! outgoing `p3`, `p4`), metric `(+,-,-,-)`, energies and masses in GeV. The invariants are
//!
//! ```text
//! s = (p1 + p2)^2,   t = (p1 - p4)^2,   u = (p2 - p4)^2 = mh2 - s - t .
//! ```
//!
//! Every contribution to the amplitude has the colour structure `f^{abc}` and is decomposed
//! on the four transverse tensor structures `T1..T4` of the old `higgsew` MadGraph plugin
//! (`gggHTensStruc1..4`). A [`FormFactors`] value holds the four coefficients in the
//! normalisation in which the old plugin's form-factor providers returned them, i.e. before
//! multiplication by the coupling prefactor of the contribution:
//!
//! * [`Contribution::Heft`]: `F1 = -4/t`, `F2 = 4/s`, `F3 = -4/s`,
//!   `F4 = -4 (s^2 + s t + t^2 - mh2 (s + t)) / (s t (s + t - mh2))`;
//! * [`Contribution::TopLoop`]: the output of the old `exphj1l.wls`, which includes
//!   `i/(16 pi^2)` and `mt^-3`;
//! * [`Contribution::EwW`], [`Contribution::EwZ`]: the output of the old `expew.wls`, which
//!   includes `-1/(4 pi)^4` and `mV^-4`.

use symbolica::domains::float::{Complex, FloatLike};

/// Mandelstam invariants of `g g -> H g` in GeV^2; `u` is `mh2 - s - t`.
#[derive(Clone, Debug, PartialEq)]
pub struct Invariants<T> {
    /// `(p1 + p2)^2`.
    pub s: T,
    /// `(p1 - p4)^2`, with `p4` the outgoing gluon.
    pub t: T,
    /// Squared Higgs mass.
    pub mh2: T,
}

/// Coefficients of the tensor structures `T1..T4` for one contribution (see the module
/// documentation for the normalisation).
#[derive(Clone, Debug, PartialEq)]
pub struct FormFactors<T: FloatLike> {
    /// `F1..F4`.
    pub values: [Complex<T>; 4],
}

/// The amplitude-level contributions to `g g -> H g` that can be squared or interfered.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, serde::Serialize, serde::Deserialize)]
pub enum Contribution {
    /// Infinite-top-mass effective theory at tree level (old coupling order `GGGHEFT`).
    Heft,
    /// One-loop QCD with the exact top-mass dependence (old coupling order `GGGHQCD`).
    TopLoop,
    /// Two-loop mixed QCD-electroweak amplitude with W bosons and massless quarks
    /// (old coupling orders `GGGHEW` and `WW`).
    EwW,
    /// Two-loop mixed QCD-electroweak amplitude with Z bosons and massless quarks
    /// (old coupling orders `GGGHEW` and `ZZ`).
    EwZ,
}
