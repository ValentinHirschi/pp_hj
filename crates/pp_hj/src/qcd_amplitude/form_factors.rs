//! The interface of the QCD form factors for the rest of pp_hj: [`QcdFormFactors`] per
//! amplitude set, piece and point, produced by [`QcdFormFactorEvaluator`] from the
//! transported masters with a precision ladder.
//!
//! # Normalisation and conventions
//!
//! * The form factors are the plugin's `FF_i` of the final amplitude files, **per unit
//!   Yukawa coupling**, **without the fudge factor** (`1/(2 sqrt 2)` for `g g > H g`,
//!   `1/sqrt 2` for the quark channels) and without the plugin switches: the old worker
//!   returns `y * fudge * FF_i`. `g g > H g` has four form factors (basis `T_212, T_332,
//!   T_311, T_312` of the plugin's UFO model), the quark sets two (`Gamma_1, Gamma_2`).
//!   Values are in GeV units.
//! * The amplitude set is evaluated at its own invariants `(s, t)` ([`QcdPoint`]): the
//!   orientation and the exchange of the quark form factors (`q~ g > H q~` is `qqhg2` with
//!   `FF1 <-> FF2`) are the caller's.
//! * Renormalised (MSbar `alpha_s` with `nf` light flavours; masses and Yukawas MSbar or
//!   on shell) and not IR-subtracted, as the plugin.
//! * One loop: `eps^0..eps^2`; two loops: `eps^-2..eps^0` (`eps^-3` is computed and must
//!   vanish; it is kept as a check). Each order is a polynomial in
//!   `L = ln(mu_R^2 / mH^2)`.
//! * The two-mass (He) masters are those of the dimensionful integrals, masses in GeV
//!   ([`MasterValues::he`]), as the amplitude files require. The old code normalises them
//!   differently since May 2022, which makes its `ytmb` and `ybmt` of the quark channels
//!   depend on the unit of mass (see [`super::masters`]); pp_hj does not reproduce that.
//!
//! # Precision
//!
//! [`QcdFormFactorEvaluator`] evaluates in double-double and binary64 and escalates to MPFR
//! while the two disagree, a value is not finite, or the rounding estimate misses the
//! target. The result says whether the target was met ([`QcdFormFactors::target_met`]):
//! when the ladder ends at [`QcdRequest::max_bits`] without meeting it, the best values are
//! returned with their honest estimate and `target_met = false`, as the electroweak engine
//! does. Values are never non-finite (an evaluation that stays non-finite up to
//! `max_bits` is an [`Error::Accuracy`]); an error estimate is infinite where no
//! estimate could be formed. The rounding estimate of a coefficient, from the difference
//! of two arithmetics, is at least [`ROUNDING_SAFETY`] times the unit of the more precise
//! one on the sum over the masters of `|coefficient x master|` (where both round to the
//! same binary64 value the difference shows nothing). That floor does not see
//! cancellations inside a coefficient's own expression, so it is not a strict bound there:
//! an independent check found the actual rounding up to 4 times above it, at about `1e-27`
//! of the form factor's scale, 12 orders of magnitude below the master errors that
//! dominate the total estimate. Every estimate includes the rounding of the returned
//! binary64 values ([`OUTPUT_FLOOR`] times each value), so a target below `2^-53` is never
//! met and the ladder does not escalate to chase it.
//!
//! In units of `mH^2` the coefficients stay inside the exponent range of binary64 and
//! double-double from `sqrt(s)` = 130 GeV to 100 TeV and `z` = 1e-4 to 1 - 1e-4 (tests
//! `qcd_grid_points`). The cancellations grow towards the collinear edges: up to `z` =
//! 0.995, the grid's edge, the default [`QcdRequest::max_bits`] (424) meets the default
//! target, while at `z = 1 - 1e-4` from about 50 TeV on 424 bits do not suffice (the
//! result is flagged, `target_met = false`, with relative error estimates of 1e2 to 1e5:
//! no correct digit); such points need a larger `max_bits` (the grid provider asks for up
//! to [`crate::qcd::grid_provider::DEFAULT_MAX_BITS`] bits; whether that suffices there has
//! not been measured, and the flag tells). The two-loop `g g > H g` and `q q~ > H g` coefficients of `ytqcd`
//! and `ybqcd` have a spurious singularity at `t = u` (`z = 1/2`): the point is refused
//! with [`Error::Accuracy`] before any evaluation (the test is exact, on the rational
//! invariants); near it the cancellations grow and the ladder escalates. The boundary grid
//! has no point on that surface.

use symbolica::domains::float::{Complex, DoubleFloat, Float};
use symbolica::domains::rational::Rational;

use super::coefficients::{AmplitudeSet, CompiledAmplitude, CounterTermSettings, PieceFormFactors, QcdPiece, QcdPoint, uses_he};
use super::labels::MassLabel;
use super::masters::{DiffExpVector, MasterRules, MasterValues};
use super::numeric::{QcdReal, nan_max};
use crate::{Error, Result};

/// Safety factor of the rounding estimate from comparing two arithmetics (as the
/// electroweak projection, [`crate::ew::projection::ROUNDING_SAFETY`]).
pub const ROUNDING_SAFETY: f64 = 32.0;

/// Largest relative disagreement (on a form factor's scale) of two arithmetics for which
/// the more precise one's rounding is estimated from their difference.
pub const AGREEMENT: f64 = 1e-2;

/// The rounding of the returned binary64 values relative to each value, `2^-53`: every
/// estimate includes it, so a target below it is never met, and the ladder does not
/// escalate to reach below it (as the top loop's precision control).
pub const OUTPUT_FLOOR: f64 = f64::EPSILON / 2.0;

/// The arithmetic that produced a result.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Arithmetic {
    Binary64,
    DoubleDouble,
    Multiple(u32),
}

/// The form factors of one piece of one amplitude set at one point.
#[derive(Clone, Debug)]
pub struct QcdFormFactors {
    pub set: AmplitudeSet,
    pub piece: QcdPiece,
    /// The power of `eps` of `coefficients[0]`.
    pub leading_order: i32,
    /// `coefficients[k][n][i]`: form factor `i` at `eps^(leading_order + k) L^n`,
    /// `L = ln(mu_R^2/mH^2)`; always finite.
    pub coefficients: Vec<Vec<Vec<Complex<f64>>>>,
    /// Absolute error estimates of `coefficients` (master errors plus rounding; infinite
    /// where no rounding estimate could be formed).
    pub errors: Vec<Vec<Vec<f64>>>,
    /// The part of `errors` due to the master errors.
    pub master_errors: Vec<Vec<Vec<f64>>>,
    /// `log10(sum |contributions| / scale)` of each coefficient, with `scale` the largest
    /// coefficient of the same form factor: the digits lost to cancellations on the form
    /// factor's scale (0 without loss).
    pub cancellation_digits: Vec<Vec<Vec<f64>>>,
    /// The arithmetic of the returned values.
    pub arithmetic: Arithmetic,
    /// The requested target ([`QcdRequest::target`]).
    pub target: f64,
    /// Whether the estimate meets the target: [`QcdFormFactors::relative_error`] `<=
    /// target`, with the last two arithmetics of the ladder in agreement. `false` when the
    /// ladder ended at [`QcdRequest::max_bits`] without meeting it (the values are then
    /// the best available) or when the master errors alone exceed the target (the ladder
    /// reduces only the rounding).
    pub target_met: bool,
}

impl QcdFormFactors {
    /// The highest power of `eps` stored.
    pub fn highest_order(&self) -> i32 {
        self.leading_order + self.coefficients.len() as i32 - 1
    }

    /// The form factors at `eps^order` for `L = ln(mu_R^2/mH^2)`, with absolute errors;
    /// `None` outside the stored orders.
    pub fn at(&self, order: i32, log: f64) -> Option<(Vec<Complex<f64>>, Vec<f64>)> {
        let k = usize::try_from(order - self.leading_order).ok()?;
        let rows = self.coefficients.get(k)?;
        let n_ff = rows.first().map_or(0, Vec::len);
        let mut values = vec![Complex::new(0.0, 0.0); n_ff];
        let mut errors = vec![0.0; n_ff];
        for (n, (row, err)) in rows.iter().zip(&self.errors[k]).enumerate() {
            let w = log.powi(n as i32);
            if w == 0.0 {
                // L = 0: only L^0 contributes (an infinite estimate times 0 is no error)
                continue;
            }
            for i in 0..n_ff {
                values[i] = values[i] + Complex::new(row[i].re * w, row[i].im * w);
                errors[i] += err[i] * w.abs();
            }
        }
        Some((values, errors))
    }

    /// The plugin's returned values `y * fudge * FF_i` at `eps^order` and `mu_R`:
    /// `yukawa` is `yt` or `yb`, `mh2` the squared Higgs mass.
    pub fn plugin_values(&self, order: i32, mu_r: f64, mh2: f64, yukawa: f64) -> Option<Vec<Complex<f64>>> {
        let fudge = if self.set == AmplitudeSet::Gghg {
            1.0 / (2.0 * std::f64::consts::SQRT_2)
        } else {
            std::f64::consts::FRAC_1_SQRT_2
        };
        let (values, _) = self.at(order, (mu_r * mu_r / mh2).ln())?;
        Some(
            values
                .into_iter()
                .map(|z| Complex::new(z.re * yukawa * fudge, z.im * yukawa * fudge))
                .collect(),
        )
    }

    /// The largest coefficient outside `eps^lowest..` and `L^0..=max_log`, relative to its
    /// form factor's scale: what a consumer that keeps only those orders drops (the
    /// two-loop `eps^-3` and `L^3`, `L^4` coefficients vanish in exact arithmetic). NaN if
    /// any coefficient is NaN.
    pub fn dropped(&self, lowest: i32, max_log: usize) -> f64 {
        let n_ff = self.coefficients.first().and_then(|r| r.first()).map_or(0, Vec::len);
        let mut worst = 0.0f64;
        for i in 0..n_ff {
            let mut scale = 0.0f64;
            let mut outside = 0.0f64;
            for (k, rows) in self.coefficients.iter().enumerate() {
                for (n, row) in rows.iter().enumerate() {
                    let v = row[i].re.hypot(row[i].im);
                    scale = nan_max(scale, v);
                    if self.leading_order + (k as i32) < lowest || n > max_log {
                        outside = nan_max(outside, v);
                    }
                }
            }
            worst = nan_max(worst, relative(outside, scale));
        }
        worst
    }

    /// The largest error estimate of a coefficient against the largest coefficient of the
    /// same form factor (the form factor's scale), maximised over the form factors. NaN if
    /// any coefficient or estimate is NaN; infinite if an estimate is.
    pub fn relative_error(&self) -> f64 {
        worst_relative(&self.coefficients, &self.errors)
    }

    /// [`QcdFormFactors::relative_error`] of the master errors alone.
    pub fn master_relative_error(&self) -> f64 {
        worst_relative(&self.coefficients, &self.master_errors)
    }
}

/// `error / scale`, NaN-propagating; 0 for a zero scale with a zero error, infinite for a
/// zero scale with a non-zero error.
fn relative(error: f64, scale: f64) -> f64 {
    if error.is_nan() || scale.is_nan() {
        f64::NAN
    } else if scale > 0.0 {
        error / scale
    } else if error > 0.0 {
        f64::INFINITY
    } else {
        0.0
    }
}

/// The largest `errors / scale` per form factor (NaN-propagating).
fn worst_relative(values: &[Vec<Vec<Complex<f64>>>], errors: &[Vec<Vec<f64>>]) -> f64 {
    let n_ff = values.first().and_then(|r| r.first()).map_or(0, Vec::len);
    let mut worst = 0.0f64;
    for i in 0..n_ff {
        let mut scale = 0.0f64;
        let mut error = 0.0f64;
        for (rows, errs) in values.iter().zip(errors) {
            for (row, err) in rows.iter().zip(errs) {
                scale = nan_max(scale, row[i].re.hypot(row[i].im));
                error = nan_max(error, err[i]);
            }
        }
        worst = nan_max(worst, relative(error, scale));
    }
    worst
}

/// Settings of a form-factor request besides the point and the masters.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct QcdRequest {
    pub settings: CounterTermSettings,
    /// Relative precision target: every coefficient's error estimate below `target` times
    /// its form factor's scale. The ladder escalates the arithmetic until its rounding
    /// estimate meets it; the master errors are reported, not reduced.
    pub target: f64,
    /// Largest MPFR precision of the ladder (bits; below 212 the ladder stops at
    /// double-double).
    pub max_bits: u32,
}

impl Default for QcdRequest {
    fn default() -> Self {
        Self {
            settings: CounterTermSettings::default(),
            target: 1e-10,
            max_bits: 424,
        }
    }
}

/// Evaluates [`QcdFormFactors`] with a precision ladder: double-double, its rounding
/// estimated from a binary64 evaluation; MPFR at 212 bits (estimate from double-double)
/// and then doubling bits while the estimate misses the target, the last two arithmetics
/// disagree by more than [`AGREEMENT`] or a value is not finite.
#[derive(Clone, Copy, Debug, Default)]
pub struct QcdFormFactorEvaluator;

type Coefficients = Vec<Vec<Vec<Complex<f64>>>>;
type Bounds = Vec<Vec<Vec<f64>>>;

/// The values of `r` as `out[order - lo_out][n][ff]` in binary64 (zero where not stored).
fn to_f64<T: QcdReal>(r: &PieceFormFactors<T>, lo_out: i32) -> Coefficients {
    let n_ff = r.values.len();
    let hi = r.values[0].hi();
    let degree = r.values[0].c.first().map_or(1, Vec::len);
    let mut out = vec![vec![vec![Complex::new(0.0, 0.0); n_ff]; degree]; (hi - lo_out + 1).max(0) as usize];
    for (i, s) in r.values.iter().enumerate() {
        for order in lo_out..=hi {
            for n in 0..degree {
                if let Some(z) = s.get(order, n) {
                    out[(order - lo_out) as usize][n][i] = Complex::new(z.re.to_f64(), z.im.to_f64());
                }
            }
        }
    }
    out
}

/// Bounds `b[ff][order - lo_in][n]` as `out[order - lo_out][n][ff]`.
fn transpose_bounds(b: &[Vec<Vec<f64>>], lo_in: i32, lo_out: i32) -> Bounds {
    let n_ff = b.len();
    let orders = b[0].len();
    let degree = b[0].first().map_or(1, Vec::len);
    let hi = lo_in + orders as i32 - 1;
    let mut out = vec![vec![vec![0.0; n_ff]; degree]; (hi - lo_out + 1).max(0) as usize];
    for (i, rows) in b.iter().enumerate() {
        for order in lo_out.max(lo_in)..=hi {
            for n in 0..degree {
                out[(order - lo_out) as usize][n][i] = rows[(order - lo_in) as usize][n];
            }
        }
    }
    out
}

fn all_finite(a: &Coefficients) -> bool {
    a.iter().flatten().flatten().all(|z| z.re.is_finite() && z.im.is_finite())
}

impl QcdFormFactorEvaluator {
    /// The form factors of `piece` of `set` at `point` from the master values `masters`
    /// (MPFR, at least 128 bits recommended; all labels the piece needs, see
    /// [`QcdPiece::needs`]; He in GeV units, as [`masters_from_vectors`] gives them).
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for missing masters or singular points;
    /// [`Error::Unsupported`] when the data cannot be compiled (or without a Symbolica
    /// licence on a thread that may not use it); [`Error::Accuracy`] when no arithmetic of
    /// the ladder gives finite values.
    pub fn evaluate(
        &self,
        set: AmplitudeSet,
        piece: QcdPiece,
        point: &QcdPoint,
        masters: &MasterValues<Float>,
        request: &QcdRequest,
    ) -> Result<QcdFormFactors> {
        if piece.loops() == 2
            && matches!(set, AmplitudeSet::Gghg | AmplitudeSet::Qqhg1)
            && matches!(piece, QcdPiece::TopQcd | QcdPiece::BottomQcd)
            && point.t == point.u()
        {
            return Err(Error::Accuracy(format!(
                "the two-loop {} {} coefficients are singular at t = u (a spurious singularity of the \
                 amplitude files): the point t = u = {} is refused",
                set.name(),
                piece.plugin_name(),
                point.t
            )));
        }
        let amp = CompiledAmplitude::shared(set, piece.loops())?;
        let lo_out = if piece.loops() == 1 { 0 } else { -3 };
        // escalate only down to the rounding of the returned binary64 values
        let escalation_target = request.target.max(OUTPUT_FLOOR);
        // evaluation in units of mH^2; He masters converted at the masters' precision
        let unit2 = point.mh2.clone();
        let he = uses_he(piece).then(|| masters.he_in_units(&unit2));
        let p64 = 0.0f64;
        let r64 = amp.evaluate_prepared(
            piece,
            point,
            &masters.convert(&p64),
            he.as_ref().map(|h| h.convert(&p64)).as_ref(),
            &request.settings,
            &p64,
            &unit2,
        )?;
        let pdd = DoubleFloat::from(0.0);
        let rdd = amp.evaluate_prepared(
            piece,
            point,
            &masters.convert(&pdd),
            he.as_ref().map(|h| h.convert(&pdd)).as_ref(),
            &request.settings,
            &pdd,
            &unit2,
        )?;
        let mut previous = (to_f64(&r64, lo_out), p64.unit());
        let mut values = to_f64(&rdd, lo_out);
        let mut unit = pdd.unit();
        let lo_in = rdd.values[0].lo;
        let mut sizes = transpose_bounds(&rdd.sizes, lo_in, lo_out);
        let mut master_errors = transpose_bounds(&rdd.master_errors, lo_in, lo_out);
        let mut arithmetic = Arithmetic::DoubleDouble;
        let (rounding, reliable) = loop {
            let finite = all_finite(&values);
            let comparable = finite && all_finite(&previous.0);
            let reliable = comparable && agreement(&values, &previous.0) < AGREEMENT;
            let rounding = if reliable {
                estimate(&values, &previous.0, unit / previous.1 * ROUNDING_SAFETY)
            } else {
                // the difference itself (infinite where it is not finite)
                estimate(&values, &previous.0, 1.0)
            };
            if reliable && meets(&values, &rounding, escalation_target) {
                break (rounding, true);
            }
            let bits = match arithmetic {
                Arithmetic::Multiple(b) => 2 * b,
                _ => 212,
            };
            if bits > request.max_bits {
                break (rounding, reliable);
            }
            let p = Float::new(bits);
            let rmp = amp.evaluate_prepared(
                piece,
                point,
                &masters.convert(&p),
                he.as_ref().map(|h| h.convert(&p)).as_ref(),
                &request.settings,
                &p,
                &unit2,
            )?;
            previous = (values, unit);
            values = to_f64(&rmp, lo_out);
            unit = p.unit();
            sizes = transpose_bounds(&rmp.sizes, lo_in, lo_out);
            master_errors = transpose_bounds(&rmp.master_errors, lo_in, lo_out);
            arithmetic = Arithmetic::Multiple(bits);
        };
        if values.is_empty() {
            return Err(Error::Unsupported("no orders computed".into()));
        }
        if !all_finite(&values) {
            return Err(Error::Accuracy(format!(
                "the {} {} form factors are not finite in any arithmetic up to {} bits: the point is on \
                 or next to a singular surface of the coefficients (such as t = u for the two-loop \
                 g g > H g and q q~ > H g), or the coefficients leave the exponent range of the \
                 fixed-precision arithmetics (far beyond the grid's energies or angles)",
                set.name(),
                piece.plugin_name(),
                request.max_bits.max(106)
            )));
        }
        let finite_or_infinite = |x: f64| if x.is_finite() { x } else { f64::INFINITY };
        let master_errors: Bounds = master_errors
            .into_iter()
            .map(|rows| rows.into_iter().map(|row| row.into_iter().map(finite_or_infinite).collect()).collect())
            .collect();
        // rounding of the internal arithmetic (at least its unit on the sum over the masters
        // of |coefficient x master|: two arithmetics that round alike show no difference;
        // cancellations inside a coefficient are not seen, module documentation),
        // master errors, and the rounding of the returned binary64 values
        let resolution = ROUNDING_SAFETY * unit;
        let errors: Bounds = rounding
            .iter()
            .zip(&master_errors)
            .zip(&values)
            .zip(&sizes)
            .map(|(((r, m), v), sz)| {
                r.iter()
                    .zip(m)
                    .zip(v)
                    .zip(sz)
                    .map(|(((a, b), c), d)| {
                        a.iter()
                            .zip(b)
                            .zip(c)
                            .zip(d)
                            .map(|(((x, y), z), size)| {
                                finite_or_infinite(nan_max(*x, resolution * size) + y + OUTPUT_FLOOR * z.re.hypot(z.im))
                            })
                            .collect()
                    })
                    .collect()
            })
            .collect();
        // digits lost to cancellations on the scale of each form factor
        let n_ff = values.first().and_then(|r| r.first()).map_or(0, Vec::len);
        let scales: Vec<f64> = (0..n_ff)
            .map(|i| values.iter().flatten().fold(0.0f64, |a, row| nan_max(a, row[i].re.hypot(row[i].im))))
            .collect();
        let cancellation_digits = sizes
            .iter()
            .map(|srows| {
                srows
                    .iter()
                    .map(|size| {
                        size.iter()
                            .zip(&scales)
                            .map(|(s, scale)| if *scale > 0.0 && *s > *scale { (s / scale).log10() } else { 0.0 })
                            .collect()
                    })
                    .collect()
            })
            .collect();
        let relative_error = worst_relative(&values, &errors);
        Ok(QcdFormFactors {
            set,
            piece,
            leading_order: lo_out,
            coefficients: values,
            errors,
            master_errors,
            cancellation_digits,
            arithmetic,
            target: request.target,
            // NaN compares false
            target_met: reliable && relative_error <= request.target,
        })
    }
}

/// `|a - b| * factor` per coefficient (NaN where either is not finite), the rounding
/// estimate of the more precise `a` for `factor = ratio of units * safety`.
fn estimate(a: &Coefficients, b: &Coefficients, factor: f64) -> Bounds {
    a.iter()
        .zip(b)
        .map(|(ra, rb)| {
            ra.iter()
                .zip(rb)
                .map(|(x, y)| {
                    x.iter()
                        .zip(y)
                        .map(|(u, v)| {
                            let d = (u.re - v.re).hypot(u.im - v.im);
                            if d.is_finite() { d * factor } else { f64::NAN }
                        })
                        .collect()
                })
                .collect()
        })
        .collect()
}

/// The largest relative difference of `a` and `b` on each form factor's scale
/// (NaN-propagating).
fn agreement(a: &Coefficients, b: &Coefficients) -> f64 {
    let n_ff = a.first().and_then(|r| r.first()).map_or(0, Vec::len);
    let mut worst = 0.0f64;
    for i in 0..n_ff {
        let mut scale = 0.0f64;
        let mut diff = 0.0f64;
        for (ra, rb) in a.iter().zip(b) {
            for (x, y) in ra.iter().zip(rb) {
                scale = nan_max(scale, x[i].re.hypot(x[i].im));
                diff = nan_max(diff, (x[i].re - y[i].re).hypot(x[i].im - y[i].im));
            }
        }
        worst = nan_max(worst, relative(diff, scale));
    }
    worst
}

/// Whether every rounding estimate is below `target` times its form factor's scale (false
/// for any NaN).
fn meets(values: &Coefficients, rounding: &Bounds, target: f64) -> bool {
    // NaN compares false
    worst_relative(values, rounding) <= target
}

/// The master values of one phase-space point from the transported DiffExp vectors:
/// `top` and `bottom` are the (one-loop, two-loop) vectors at `(s, t, mH^2)` divided by
/// `mt^2` and `mb^2` (either loop may be missing); He follows when both one-loop vectors
/// are given, in GeV units ([`MasterValues::he`]). For the amplitude-set invariants
/// `(s, u)`, use [`MasterValues::swap_tu`].
///
/// # Errors
/// As [`MasterRules::one_loop`]; vectors of one mass at different points.
pub fn masters_from_vectors(
    rules: &MasterRules,
    top: (Option<&DiffExpVector<Float>>, Option<&DiffExpVector<Float>>),
    bottom: (Option<&DiffExpVector<Float>>, Option<&DiffExpVector<Float>>),
    mt2: &Rational,
    mb2: &Rational,
) -> Result<MasterValues<Float>> {
    let mut out = MasterValues::default();
    let mut one = [None, None];
    for (k, (pair, mass)) in [(top, MassLabel::Top), (bottom, MassLabel::Bottom)].into_iter().enumerate() {
        if let (Some(a), Some(b)) = pair
            && a.point != b.point
        {
            return Err(Error::InvalidInput("one- and two-loop vectors of different points".into()));
        }
        if let Some(v) = pair.0 {
            let m = rules.one_loop(v, mass)?;
            one[k] = Some(m.clone());
            out.extend(m);
        }
        if let Some(v) = pair.1 {
            out.extend(rules.two_loop(v, mass)?);
        }
    }
    if let [Some(t), Some(b)] = &one {
        out.extend(MasterValues::he(t, b, mt2, mb2, rules.he_factors())?);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn grid(values: &[f64]) -> Coefficients {
        vec![vec![values.iter().map(|&x| Complex::new(x, 0.0)).collect()]]
    }

    #[test]
    fn error_accessors_propagate_nan() {
        let a = grid(&[1.0, 2.0]);
        let b = grid(&[f64::NAN, 2.0]);
        assert!(agreement(&a, &b).is_nan());
        assert!(agreement(&b, &a).is_nan());
        let rounding = estimate(&a, &b, 1.0);
        assert!(rounding[0][0][0].is_nan());
        assert!(!meets(&a, &rounding, 1.0));
        assert!(!meets(&b, &estimate(&b, &b, 1.0), 1.0));
        let f = QcdFormFactors {
            set: AmplitudeSet::Qqhg1,
            piece: QcdPiece::TopQcd,
            leading_order: 0,
            coefficients: b.clone(),
            errors: vec![vec![vec![0.0, 0.0]]],
            master_errors: vec![vec![vec![0.0, 0.0]]],
            cancellation_digits: vec![vec![vec![0.0, 0.0]]],
            arithmetic: Arithmetic::DoubleDouble,
            target: 1e-10,
            target_met: false,
        };
        assert!(f.relative_error().is_nan());
        assert!(f.dropped(0, 0).is_nan());
        let g = QcdFormFactors {
            coefficients: a.clone(),
            errors: vec![vec![vec![f64::NAN, 0.0]]],
            ..f.clone()
        };
        assert!(g.relative_error().is_nan());
        let h = QcdFormFactors {
            coefficients: a,
            errors: vec![vec![vec![f64::INFINITY, 0.0]]],
            ..f
        };
        assert_eq!(h.relative_error(), f64::INFINITY);
        assert_eq!(relative(0.0, 0.0), 0.0);
        assert_eq!(relative(1.0, 0.0), f64::INFINITY);
    }
}
