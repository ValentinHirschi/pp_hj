//! One- and two-loop QCD form factors of `g g > H g`, `q q~ > H g` and `q g > H q` with
//! exact top- and bottom-mass dependence, from the master integrals (in development).
//!
//! * [`labels`]: master labels `MS(family, mass, index, permutation, k)`;
//! * [`data`]: the generated data files (rule maps, phases, amplitude coefficients);
//! * [`numeric`]: the arithmetics (binary64, double-double, MPFR) and the compiled
//!   programs shared by all threads and arithmetics;
//! * [`masters`]: evaluator #1, DiffExp basis vectors to `MS` values;
//! * [`coefficients`]: evaluator #2, compiled amplitude coefficients and the Laurent and
//!   logarithm assembly;
//! * [`evaluator_cache`]: the on-disk cache of the compiled coefficients;
//! * [`series`]: series in `eps` with logarithmic coefficients, scale kernels;
//! * [`form_factors`]: the interface, [`form_factors::QcdFormFactors`] with error
//!   estimates from a precision ladder and whether they meet the requested target.
//!
//! The coefficients are evaluated at the point in units of `mH^2` (in GeV the two-loop
//! `g g > H g` coefficients leave the exponent range of binary64 and double-double at high
//! energies). The two-mass (He) masters are those of the dimensionful integrals with the
//! masses in GeV, as the amplitude files require; the old code normalises them otherwise
//! since commit `c5a0a74` (2 May 2022), which makes its `ytmb` and `ybmt` of the quark
//! channels depend on the unit of mass (see [`masters`]).
//!
//! # Use
//!
//! ```no_run
//! use pp_hj::qcd_amplitude::coefficients::{AmplitudeSet, CounterTermSettings, QcdPiece, QcdPoint};
//! use pp_hj::qcd_amplitude::form_factors::{QcdFormFactorEvaluator, QcdRequest, masters_from_vectors};
//! use pp_hj::qcd_amplitude::masters::{DiffExpVector, MasterRules};
//! # fn transported() -> [DiffExpVector<pp_hj::symbolica::domains::float::Float>; 4] { unimplemented!() }
//! # fn main() -> pp_hj::Result<()> {
//! let r = |x: &str| pp_hj::cache::parse_rational(x);
//! // the DiffExp vectors at (s, t, mH^2)/mt^2 and /mb^2 (one and two loops), e.g. transported
//! let [top1, top2, bottom1, bottom2] = transported();
//! let point = QcdPoint {
//!     s: r("1000000")?,
//!     t: r("-295752")?,
//!     mh2: r("15625")?,
//!     mt2: r("359375/12")?,
//!     mb2: r("441/25")?,
//! };
//! let rules = MasterRules::shared()?;
//! let masters = masters_from_vectors(
//!     &rules,
//!     (Some(&top1), Some(&top2)),
//!     (Some(&bottom1), Some(&bottom2)),
//!     &point.mt2,
//!     &point.mb2,
//! )?;
//! // q g > H q at (s, t): qqhg2; at (s, u) use masters.swap_tu() and t = u
//! let request = QcdRequest { settings: CounterTermSettings { nf: 5, ..Default::default() }, ..Default::default() };
//! let ff = QcdFormFactorEvaluator.evaluate(AmplitudeSet::Qqhg2, QcdPiece::TopQcd, &point, &masters, &request)?;
//! // eps^0 at mu_R = mH (L = 0): FF_1, FF_2 per unit Yukawa, without the plugin's fudge factor
//! let (values, errors) = ff.at(0, 0.0).unwrap();
//! // false when the ladder ended at request.max_bits short of request.target
//! assert!(ff.target_met);
//! # let _ = (values, errors);
//! # Ok(())
//! # }
//! ```

pub mod coefficients;
pub mod data;
pub mod evaluator_cache;
pub mod form_factors;
pub mod labels;
pub mod masters;
pub mod numeric;
pub mod series;
