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
//! * The amplitude set is evaluated at its own invariants `(s, t)` ([`QcdPoint`]): the
//!   orientation and the exchange of the quark form factors (`q~ g > H q~` is `qqhg2` with
//!   `FF1 <-> FF2`) are the caller's.
//! * Renormalised (MSbar `alpha_s` with `nf` light flavours; masses and Yukawas MSbar or
//!   on shell) and not IR-subtracted, as the plugin.
//! * One loop: `eps^0..eps^2`; two loops: `eps^-2..eps^0` (`eps^-3` is computed and must
//!   vanish; it is kept as a check). Each order is a polynomial in
//!   `L = ln(mu_R^2 / mH^2)`.

use symbolica::domains::float::{Complex, DoubleFloat, Float, Real, SingleFloat};

use super::coefficients::{AmplitudeSet, CompiledAmplitude, CounterTermSettings, PieceFormFactors, QcdPiece, QcdPoint};
use super::labels::MassLabel;
use super::masters::{DiffExpVector, HeNormalisation, MasterRules, MasterValues};
use symbolica::domains::rational::Rational;
use super::numeric::QcdReal;
use crate::{Error, Result};

/// Safety factor of the rounding estimate from comparing two arithmetics (as the
/// electroweak projection, [`crate::ew::projection::ROUNDING_SAFETY`]).
pub const ROUNDING_SAFETY: f64 = 32.0;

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
    /// `L = ln(mu_R^2/mH^2)`.
    pub coefficients: Vec<Vec<Vec<Complex<f64>>>>,
    /// Absolute error estimates of `coefficients` (master errors plus rounding).
    pub errors: Vec<Vec<Vec<f64>>>,
    /// The part of `errors` due to the master errors.
    pub master_errors: Vec<Vec<Vec<f64>>>,
    /// `log10(sum |contributions| / scale)` of each coefficient, with `scale` the largest
    /// coefficient of the same form factor: the digits lost to cancellations on the form
    /// factor's scale (0 without loss).
    pub cancellation_digits: Vec<Vec<Vec<f64>>>,
    /// The arithmetic of the returned values.
    pub arithmetic: Arithmetic,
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
    /// two-loop `eps^-3` and `L^3`, `L^4` coefficients vanish in exact arithmetic).
    pub fn dropped(&self, lowest: i32, max_log: usize) -> f64 {
        let n_ff = self.coefficients.first().and_then(|r| r.first()).map_or(0, Vec::len);
        let mut worst = 0.0f64;
        for i in 0..n_ff {
            let mut scale = 0.0f64;
            let mut outside = 0.0f64;
            for (k, rows) in self.coefficients.iter().enumerate() {
                for (n, row) in rows.iter().enumerate() {
                    let v = row[i].re.hypot(row[i].im);
                    scale = scale.max(v);
                    if self.leading_order + (k as i32) < lowest || n > max_log {
                        outside = outside.max(v);
                    }
                }
            }
            if scale > 0.0 {
                worst = worst.max(outside / scale);
            }
        }
        worst
    }

    /// The largest relative error of a coefficient against the largest coefficient of the
    /// same form factor (the form factor's scale).
    pub fn relative_error(&self) -> f64 {
        let n_ff = self.coefficients.first().and_then(|r| r.first()).map_or(0, Vec::len);
        let mut worst = 0.0f64;
        for i in 0..n_ff {
            let mut scale = 0.0f64;
            let mut error = 0.0f64;
            for (rows, errs) in self.coefficients.iter().zip(&self.errors) {
                for (row, err) in rows.iter().zip(errs) {
                    scale = scale.max(row[i].re.hypot(row[i].im));
                    error = error.max(err[i]);
                }
            }
            if scale > 0.0 {
                worst = worst.max(error / scale);
            }
        }
        worst
    }
}

/// Settings of a form-factor request besides the point and the masters.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct QcdRequest {
    pub settings: CounterTermSettings,
    /// Relative precision target of the arithmetic: the rounding estimate of every
    /// coefficient must stay below `target` times its form factor's scale (the master
    /// errors are reported, not reduced).
    pub target: f64,
    /// Largest MPFR precision of the ladder (bits).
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
/// and then doubling bits while the estimate misses the target.
#[derive(Clone, Copy, Debug, Default)]
pub struct QcdFormFactorEvaluator;

fn to_f64<T: QcdReal>(r: &PieceFormFactors<T>, shift: &T, lo_out: i32) -> (Vec<Vec<Vec<Complex<f64>>>>, i32) {
    // r.values[ff]: LogSeries in l; shift to L; orders lo_out..=hi, zero where not stored
    let shifted: Vec<_> = r.values.iter().map(|s| s.shift_log(shift)).collect();
    let n_ff = shifted.len();
    let hi = shifted[0].hi();
    let degree = shifted[0].c.first().map_or(1, Vec::len);
    let mut out = vec![vec![vec![Complex::new(0.0, 0.0); n_ff]; degree]; (hi - lo_out + 1).max(0) as usize];
    for (i, s) in shifted.iter().enumerate() {
        for order in lo_out..=hi {
            for n in 0..degree {
                if let Some(z) = s.get(order, n) {
                    out[(order - lo_out) as usize][n][i] = Complex::new(z.re.to_f64(), z.im.to_f64());
                }
            }
        }
    }
    (out, lo_out)
}

/// Sizes and master errors (`b[ff][order - lo_in][n]`) moved to `L` (bounded with binomial
/// weights) and to the orders `lo_out..=hi`: `out[order - lo_out][n][ff]`.
fn shift_bounds(b: &[Vec<Vec<f64>>], shift: f64, lo_in: i32, lo_out: i32) -> Vec<Vec<Vec<f64>>> {
    let n_ff = b.len();
    let orders = b[0].len();
    let degree = b[0].first().map_or(1, Vec::len);
    let hi = lo_in + orders as i32 - 1;
    let mut out = vec![vec![vec![0.0; n_ff]; degree]; (hi - lo_out + 1).max(0) as usize];
    for i in 0..n_ff {
        for order in lo_out.max(lo_in)..=hi {
            let k_in = (order - lo_in) as usize;
            let k_out = (order - lo_out) as usize;
            for n in 0..degree {
                // (x + a)^n = sum_m binom(n, m) a^(n-m) x^m
                let mut binom = 1.0;
                for m in 0..=n {
                    if m > 0 {
                        binom = binom * (n - m + 1) as f64 / m as f64;
                    }
                    out[k_out][m][i] += b[i][k_in][n] * binom * shift.abs().powi((n - m) as i32);
                }
            }
        }
    }
    out
}

impl QcdFormFactorEvaluator {
    /// The form factors of `piece` of `set` at `point` from the master values `masters`
    /// (MPFR, at least 128 bits recommended; all labels the piece needs, see
    /// [`QcdPiece::needs`]).
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for missing masters or singular points;
    /// [`Error::Unsupported`] when the data cannot be compiled (or without a Symbolica
    /// licence on a thread that may not use it).
    pub fn evaluate(
        &self,
        set: AmplitudeSet,
        piece: QcdPiece,
        point: &QcdPoint,
        masters: &MasterValues<Float>,
        request: &QcdRequest,
    ) -> Result<QcdFormFactors> {
        let amp = CompiledAmplitude::shared(set, piece.loops())?;
        let lo_out = if piece.loops() == 1 { 0 } else { -3 };
        let mh2 = point.mh2.to_f64();
        // binary64 and double-double
        let p64 = 0.0f64;
        let m64 = masters.convert(&p64);
        let r64 = amp.evaluate(piece, point, &m64, &request.settings, &p64)?;
        let pdd = DoubleFloat::from(0.0);
        let mdd = masters.convert(&pdd);
        let rdd = amp.evaluate(piece, point, &mdd, &request.settings, &pdd)?;
        let (c64, _) = to_f64(&r64, &mh2.ln(), lo_out);
        let (cdd, lo) = to_f64(&rdd, &Real::log(&pdd.from_rational(&point.mh2)), lo_out);
        let mut values = cdd;
        let mut arithmetic = Arithmetic::DoubleDouble;
        let mut rounding = estimate(&values, &c64, pdd.unit() / p64.unit());
        let mut reliable = agreement(&values, &c64) < 1e-2;
        let mut sizes = shift_bounds(&rdd.sizes, mh2.ln(), rdd.values[0].lo, lo_out);
        let master_errors = shift_bounds(&rdd.master_errors, mh2.ln(), rdd.values[0].lo, lo_out);
        let mut bits = 212;
        while !reliable || !meets(&values, &rounding, request.target) {
            if bits > request.max_bits {
                break;
            }
            let p = Float::new(bits);
            let mp = masters.convert(&p);
            let rmp = amp.evaluate(piece, point, &mp, &request.settings, &p)?;
            let (cmp, _) = to_f64(&rmp, &Real::log(&p.from_rational(&point.mh2)), lo_out);
            let lower_unit = if bits == 212 { pdd.unit() } else { 2f64.powi(-((bits / 2) as i32)) };
            rounding = estimate(&cmp, &values, p.unit() / lower_unit);
            reliable = agreement(&cmp, &values) < 1e-2;
            values = cmp;
            sizes = shift_bounds(&rmp.sizes, mh2.ln(), rmp.values[0].lo, lo_out);
            arithmetic = Arithmetic::Multiple(bits);
            bits *= 2;
        }
        let errors: Vec<Vec<Vec<f64>>> = rounding
            .iter()
            .zip(&master_errors)
            .map(|(r, m)| r.iter().zip(m).map(|(a, b)| a.iter().zip(b).map(|(x, y)| x + y).collect()).collect())
            .collect();
        // digits lost to cancellations on the scale of each form factor
        let n_ff = values.first().and_then(|r| r.first()).map_or(0, Vec::len);
        let scales: Vec<f64> = (0..n_ff)
            .map(|i| {
                values
                    .iter()
                    .flatten()
                    .fold(0.0f64, |a, row| a.max(row[i].re.hypot(row[i].im)))
            })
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
        if values.is_empty() {
            return Err(Error::Unsupported("no orders computed".into()));
        }
        Ok(QcdFormFactors {
            set,
            piece,
            leading_order: lo,
            coefficients: values,
            errors,
            master_errors,
            cancellation_digits,
            arithmetic,
        })
    }
}

/// `|a - b| * ratio * safety`, the rounding estimate of the more precise `a`.
fn estimate(a: &[Vec<Vec<Complex<f64>>>], b: &[Vec<Vec<Complex<f64>>>], ratio: f64) -> Vec<Vec<Vec<f64>>> {
    a.iter()
        .zip(b)
        .map(|(ra, rb)| {
            ra.iter()
                .zip(rb)
                .map(|(x, y)| x.iter().zip(y).map(|(u, v)| (u.re - v.re).hypot(u.im - v.im) * ratio * ROUNDING_SAFETY).collect())
                .collect()
        })
        .collect()
}

/// The largest relative difference of `a` and `b` on each form factor's scale.
fn agreement(a: &[Vec<Vec<Complex<f64>>>], b: &[Vec<Vec<Complex<f64>>>]) -> f64 {
    let n_ff = a.first().and_then(|r| r.first()).map_or(0, Vec::len);
    let mut worst = 0.0f64;
    for i in 0..n_ff {
        let mut scale = 0.0f64;
        let mut diff = 0.0f64;
        for (ra, rb) in a.iter().zip(b) {
            for (x, y) in ra.iter().zip(rb) {
                scale = scale.max(x[i].re.hypot(x[i].im));
                diff = diff.max((x[i].re - y[i].re).hypot(x[i].im - y[i].im));
            }
        }
        if scale > 0.0 {
            worst = worst.max(diff / scale);
        }
    }
    worst
}

/// Whether every rounding estimate is below `target` times its form factor's scale.
fn meets(values: &[Vec<Vec<Complex<f64>>>], rounding: &[Vec<Vec<f64>>], target: f64) -> bool {
    let n_ff = values.first().and_then(|r| r.first()).map_or(0, Vec::len);
    (0..n_ff).all(|i| {
        let mut scale = 0.0f64;
        let mut error = 0.0f64;
        for (rows, errs) in values.iter().zip(rounding) {
            for (row, err) in rows.iter().zip(errs) {
                scale = scale.max(row[i].re.hypot(row[i].im));
                error = error.max(err[i]);
            }
        }
        error <= target * scale
    })
}

/// The master values of one phase-space point from the transported DiffExp vectors:
/// `top` and `bottom` are the (one-loop, two-loop) vectors at `(s, t, mH^2)` divided by
/// `mt^2` and `mb^2` (either loop may be missing); He follows when both one-loop vectors
/// are given. For the amplitude-set invariants `(s, u)`, use [`MasterValues::swap_tu`].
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
    masters_from_vectors_with(rules, top, bottom, mt2, mb2, HeNormalisation::default())
}

/// As [`masters_from_vectors`] with the given He normalisation (masses in GeV^2).
///
/// # Errors
/// As [`masters_from_vectors`].
pub fn masters_from_vectors_with(
    rules: &MasterRules,
    top: (Option<&DiffExpVector<Float>>, Option<&DiffExpVector<Float>>),
    bottom: (Option<&DiffExpVector<Float>>, Option<&DiffExpVector<Float>>),
    mt2: &Rational,
    mb2: &Rational,
    normalisation: HeNormalisation,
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
        out.extend(MasterValues::he_with(t, b, mt2, mb2, rules.he_factors(), normalisation)?);
    }
    Ok(out)
}
