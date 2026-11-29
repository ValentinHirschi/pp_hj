//! Two-loop mixed QCD-EW, finite-top one-loop and HEFT amplitudes for `p p > h j`.
//!
//! The numerical transport of the two-loop master integrals is delegated to RustFlow
//! (`symbolica-amflow`); model information, tensor algebra and polarisation vectors come
//! from HEPKit / FeynKIT; exact algebra and multi-precision arithmetic come from Symbolica.

pub mod cache;
pub mod calculator;
pub mod data;
pub mod error;
pub mod ew;
pub mod ggh;
pub mod heft;
pub mod kinematics;
pub mod matrix_element;
pub mod params;
pub mod qcd_amplitude;
pub mod symbolic_guard;
pub mod tensor;
pub mod top_loop;
pub mod types;

pub use calculator::{Calculator, CalculatorBuilder, NamedTerm, Points};
pub use error::{Error, Result};
pub use types::{Contribution, FormFactors, Invariants};

pub use symbolica;
pub use symbolica_amflow as rustflow;
