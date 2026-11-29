//! One- and two-loop QCD form factors of `g g > H g`, `q q~ > H g` and `q g > H q` with
//! exact top- and bottom-mass dependence, from the master integrals (in development).
//!
//! * [`labels`]: master labels `MS(family, mass, index, permutation, k)`;
//! * [`data`]: the generated data files (rule maps, phases, amplitude coefficients);
//! * [`numeric`]: the arithmetics (binary64, double-double, MPFR);
//! * [`masters`]: evaluator #1, DiffExp basis vectors to `MS` values;
//! * [`coefficients`]: evaluator #2, compiled amplitude coefficients and the Laurent and
//!   logarithm assembly;
//! * [`series`]: series in `eps` with logarithmic coefficients, scale kernels;
//! * [`form_factors`]: the interface, [`form_factors::QcdFormFactors`] with error
//!   estimates from a precision ladder.

pub mod coefficients;
pub mod data;
pub mod evaluator_cache;
pub mod form_factors;
pub mod labels;
pub mod masters;
pub mod numeric;
pub mod series;
