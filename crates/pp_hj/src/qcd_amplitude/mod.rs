//! One- and two-loop QCD form factors of `g g > H g`, `q q~ > H g` and `q g > H q` with
//! exact top- and bottom-mass dependence, from the master integrals (in development).
//!
//! * [`labels`]: master labels `MS(family, mass, index, permutation, k)`;
//! * [`data`]: the generated data files (rule maps, phases, amplitude coefficients);
//! * [`numeric`]: the arithmetics (binary64, double-double, MPFR);
//! * [`masters`]: evaluator #1, DiffExp basis vectors to `MS` values.

pub mod data;
pub mod labels;
pub mod masters;
pub mod numeric;
