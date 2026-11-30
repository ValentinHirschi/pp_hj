//! Pure-QCD amplitudes with exact top- and bottom-mass dependence for `p p > H j`: the
//! one- and two-loop pieces of the `linlo_pp_hj` plugin (arXiv:2206.10490) for
//! `g g > H g`, `q q~ > H g` and `q g > H q` with all their orientations and antiquarks.
//!
//! **Status.** Every piece is available at any physical point; off the nodes of the QCD
//! boundary grid the master integrals are transported with RustFlow's single-pass kernel
//! (about half a second per two-loop transport in the bulk of the grid, a few seconds in
//! its corners; RustFlow's general route, minutes per transport, can be selected for
//! validation, [`crate::masters::engine::QcdTransport`]). The one-loop pieces ([`Contribution::TopLoop`],
//! [`Contribution::BottomLoop`]) are available for every subprocess at `eps^0`, and for
//! the quark channels also at `eps^1` and `eps^2`; HEFT is available for every subprocess.
//! The six two-loop pieces (and the one-loop amplitudes to `eps^2`, which `g g > H g`
//! needs beyond `eps^0`) come from a [`provider::QcdFormFactorProvider`]; pp_hj registers
//! [`grid_provider::GridProvider`] by default: the master integrals of the QCD boundary
//! grid at its nodes, transported from the nearest admissible record elsewhere
//! ([`crate::masters::engine`]), turned into the plugin's form factors and pp_hj's
//! normalisation. Without the full grid (`pp_hj_cache qcd fetch`) only the points near
//! the shipped test subset are cheap. [`nodes::NodeProvider`] is the same provider
//! restricted to stored points (bank nodes and given master integrals, no transport). The
//! output modes, the infrared structure and the finite remainder ([`ir`]) and the schemes
//! ([`options`]) work with any provider.
//!
//! # Pieces
//!
//! | contribution                              | name    | plugin switch | loops | coupling |
//! |-------------------------------------------|---------|---------------|-------|----------|
//! | [`Contribution::TopLoop`]                 | `top`   | `*1LQCD_yt`   | 1     | `yt`     |
//! | [`Contribution::BottomLoop`]              | `bottom`| `*1LQCD_yb`   | 1     | `yb`     |
//! | [`Contribution::TopTwoLoopQcd`]           | `ytqcd` | `ytqcd`       | 2     | `yt`     |
//! | [`Contribution::TopTwoLoopTopBubble`]     | `ytmt`  | `ytmt`        | 2     | `yt`     |
//! | [`Contribution::TopTwoLoopBottomBubble`]  | `ytmb`  | `ytmb`        | 2     | `yt`     |
//! | [`Contribution::BottomTwoLoopQcd`]        | `ybqcd` | `ybqcd`       | 2     | `yb`     |
//! | [`Contribution::BottomTwoLoopBottomBubble`] | `ybmb` | `ybmb`       | 2     | `yb`     |
//! | [`Contribution::BottomTwoLoopTopBubble`]  | `ybmt`  | `ybmt`        | 2     | `yb`     |
//!
//! Group names in terms: `qcd1l = top + bottom`, `qcd2l` = the six two-loop pieces,
//! `qcd2lt = ytqcd + ytmt + ytmb`, `qcd2lb = ybqcd + ybmb + ybmt`; so
//! `2Re(qcd2l qcd1l*)` is the plugin's two-loop output with every switch on and
//! `2Re((ytqcd+ytmt) top*)` its validation card ([`crate::calculator::terms`]).
//!
//! # Conventions
//!
//! * Subprocesses, crossings, slots, colour and averaging: [`subprocess`].
//! * Quark tensor structures, Gram matrix, helicity classes: [`quark_tensor`].
//! * The plugin's `g g > H g` basis and normalisation against pp_hj's: [`gg_basis`].
//! * Form-factor normalisations and the one-loop amplitudes: [`one_loop`].
//! * Renormalisation, scales and output modes: [`options`]; assembly: [`evaluator`].
//! * Infrared poles, Catani's operator, the normalisation in `eps` and the finite
//!   remainder: [`ir`].
//! * Form factors at the nodes of the master banks: [`nodes`].
//!
//! The masses are those of [`crate::params::Parameters`]; the one default parameter set of
//! pp_hj ([`crate::params::SmInputs::pp_hj_default`]) has the masses of the QCD boundary
//! grid, `MH = 125`, `MT = ymt = 125 sqrt(23/12)`, `MB = ymb = 4.2`. `MB = 0` removes the
//! bottom loop (its one-loop piece vanishes, the two-loop pieces with a massive bottom loop
//! are refused), `ymb = 0` the bottom Yukawa coupling.
//!
//! The one-loop amplitudes are evaluated to a tolerance, escalating the arithmetic where
//! binary64 does not reach it ([`one_loop`], [`evaluator`]); a bottom-mass piece with
//! `nf = 5` is flagged ([`options::QcdOptions::bottom_counted_twice`]).
//!
//! The finite remainder ([`options::QcdOutput::FiniteRemainder`]) subtracts Catani's
//! operator acting on the full one-loop amplitude; it is the remainder of the MSbar
//! convention with `S_eps = (4 pi)^eps e^(-eps gammaE)` per loop (the plugin's one-loop
//! normalisation, [`one_loop`]); the plugin's two-loop amplitudes carry
//! `e^(-eps gammaE) Gamma(1 - eps)` per extra loop beyond it ([`ir`]).

use crate::Contribution;

pub mod evaluator;
pub mod gg_basis;
pub mod grid_provider;
pub mod integrals;
pub mod ir;
pub mod nodes;
pub mod one_loop;
pub mod options;
pub mod provider;
pub mod quark_tensor;
pub mod subprocess;

pub use evaluator::{QcdEvaluation, QcdEvaluator};
pub use options::{QcdOptions, QcdOutput, RenormalisationScale, Scheme};
pub use provider::{LaurentFormFactors, QcdFormFactorProvider, TwoLoopInputs};
pub use subprocess::{Channel, Subprocess};

/// Whether the generic `g g > H g` evaluator ([`crate::matrix_element::MatrixElement`],
/// with precision control) computes these contributions as the QCD options ask, i.e.
/// whether no QCD-specific evaluation is needed.
pub fn generic_evaluator_suffices(
    subprocess: Subprocess,
    contributions: impl IntoIterator<Item = Contribution>,
    options: &QcdOptions,
) -> bool {
    subprocess == Subprocess::GgHg
        && options.one_loop_at_eps0()
        && contributions.into_iter().all(|c| !c.is_qcd_two_loop())
}
