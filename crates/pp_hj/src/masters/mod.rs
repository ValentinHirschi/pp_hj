//! Master integrals of the pure-QCD amplitudes with exact top- and bottom-mass dependence
//! (the one- and two-loop bases of the `linlo_pp_hj` plugin, arXiv:2206.10490).
//!
//! * [`systems`]: the differential-equation systems of the one-loop (14 masters) and
//!   two-loop (447 masters) bases as exact data (`data/qcd/systems`), their fingerprints,
//!   the RustFlow systems built from them, and the integrability and weight checks.
//! * [`grid`]: a reader of the plugin's boundary-grid record files.
//! * [`banks`]: the conversion of the grid into schema-v2 point banks
//!   ([`crate::cache::v2`]), with the accuracy assigned to its values.
//! * [`release`]: release assets, manifest and checksums, and the shipped test subset.
//! * [`transport`]: one straight-segment transport with RustFlow's general route.
//!
//! The coordinates of both systems are `pp4 = mH^2/m^2`, `s` and `t` in units of the loop
//! mass squared, so one system serves the top and the bottom loop.

pub mod banks;
pub mod grid;
pub mod release;
pub mod systems;
pub mod transport;

pub use systems::{ParsedSystem, System, SystemDocument};
