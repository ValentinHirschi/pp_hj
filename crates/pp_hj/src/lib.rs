//! Two-loop mixed QCD-EW, finite-top one-loop and HEFT amplitudes for `p p > h j`, and the
//! pure-QCD amplitudes with exact top and bottom masses ([`qcd`]; off the nodes of their
//! boundary grid the master integrals are transported with RustFlow's single-pass kernel,
//! about half a second per two-loop transport in the bulk of the grid).
//!
//! The numerical transport of the two-loop master integrals is delegated to RustFlow
//! (`symbolica-amflow`); model information, tensor algebra and polarisation vectors come
//! from HEPKit / FeynKIT; exact algebra and multi-precision arithmetic come from Symbolica.

#[cfg(not(any(feature = "native", feature = "wasm")))]
compile_error!(
    "pp_hj: select one arithmetic configuration: the `native` feature (GMP and MPFR; in the default features) or \
     the `wasm` feature (Symbolica's pure-Rust arithmetic, the configuration of the WebAssembly build). A \
     dependency declared with `default-features = false` names one of them."
);
#[cfg(all(feature = "native", feature = "wasm"))]
compile_error!(
    "pp_hj: the `native` and `wasm` features are mutually exclusive; build with `--no-default-features` to select \
     `wasm`."
);
// The contract of a native dependant: `native` selects `grid-archives` in Cargo.toml, so that
// one which names `native` without the default features has `grids::{fetch, install, pack}`.
#[cfg(all(feature = "native", not(feature = "grid-archives")))]
compile_error!("pp_hj: the `native` feature must select `grid-archives` (crates/pp_hj/Cargo.toml)");

mod binary64;
pub mod cache;
pub mod calculator;
pub mod data;
pub mod error;
pub mod ew;
pub mod ggh;
pub mod grids;
pub mod heft;
pub mod kinematics;
pub mod masters;
pub mod matrix_element;
pub mod params;
pub mod platform;
pub mod progress;
pub mod qcd;
pub mod qcd_amplitude;
pub mod setup;
pub mod symbolic_guard;
pub mod tensor;
pub mod top_loop;
pub mod types;

pub use calculator::{Calculator, CalculatorBuilder, NamedTerm, Points};
pub use error::{Error, ErrorKind, Result};
pub use types::{Contribution, FormFactors, HeavyQuark, Invariants};

pub use symbolica;
pub use symbolica_amflow as rustflow;
