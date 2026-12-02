//! Infinite-top-mass effective theory (HEFT) at tree level: the form factors of
//! `g g -> H g` in closed form.
//!
//! The old plugin (`ComputationFormFacHEFT/fortran_bridge_HEFT_ggHg.cpp`) hard-codes
//!
//! ```text
//! F1 = -4/t,   F2 = 4/s,   F3 = -4/s,
//! F4 = -4 (s^2 + s t + t^2 - mh2 (s + t)) / (s t (s + t - mh2)) = -4 (1/s + 1/t + 1/u) ,
//! ```
//!
//! where the second form of `F4` follows from `u = mh2 - s - t`. [`form_factors`] uses the
//! second form, which has no cancellation in the soft and collinear limits;
//! [`form_factors_from_s_t`] is the first form, from `s`, `t` and `mh2` alone.
//!
//! With the coupling prefactor `-CHEFT G / 2` (see [`crate::params`]) the helicity
//! coefficients of [`crate::tensor::helicity_coefficients`] are
//! `-4 k (s^2, mh2^2, -u^2, t^2) / (s t u)` with `k = -CHEFT G / 2`, so that the
//! colour- and helicity-averaged squared matrix element is
//!
//! ```text
//! |M|^2 = aS^3 (mh2^4 + s^4 + t^4 + u^4) / (24 pi vev^2 s t u)
//! ```
//!
//! ([`squared_closed_form`]), the textbook result.
//!
//! # The suppressed helicity class
//!
//! The coefficient of the class `l1 = l2 = -l4`,
//! `K = (s/u) F1 - (u/t) F2 + (t/u) F3 + 2 F4 = -4 (s + t + u)^2 / (s t u)`, vanishes like
//! `mh2^2 / s^2` relative to the others, and forming it from the four form factors cancels
//! about `2 log10(s / mh2)` digits. [`outgoing_opposite_combination`] returns the closed
//! form `-4 mh2^2 / (s t u)` instead, with the batch's `mh2` (the physical Higgs mass,
//! equal to `s + t + u` up to the rounding of the invariants), and the provider passes it
//! to the matrix-element assembly through
//! [`FormFactorProvider::outgoing_opposite_combination`].

use symbolica::domains::float::{Complex, FloatLike};

use crate::kinematics::{KinematicsBatch, Mandelstam, Scalar};
use crate::matrix_element::FormFactorProvider;
use crate::{Contribution, Error, FormFactors, Invariants, Result};

/// The HEFT form factors `F1..F4` at one point, using the explicit `u` of `k`.
#[inline]
pub fn form_factors<T: FloatLike>(k: &Mandelstam<T>) -> FormFactors<T> {
    let zero = k.s.zero();
    let four = k.s.from_usize(4);
    let inv_s = k.s.inv();
    let inv_t = k.t.inv();
    let inv_u = k.u.inv();
    let real = |x: T| Complex::new(x, zero.clone());
    FormFactors {
        values: [
            real(-(four.clone() * &inv_t)),
            real(four.clone() * &inv_s),
            real(-(four.clone() * &inv_s)),
            real(-(four * &(inv_s + &inv_t + &inv_u))),
        ],
    }
}

/// Bounds on the absolute rounding errors of [`form_factors`] in binary64 at `k`.
///
/// With `|x - fl(x)| <= 2^-53 |fl(x)|` for every rounded operation (round to nearest,
/// Higham, *Accuracy and Stability of Numerical Algorithms*, (2.5)) and exact
/// multiplications by 4: `F1..F3` carry one rounding each, `2^-53 |F_i|`; `F4 =
/// -4 ((1/s + 1/t) + 1/u)` that of the three reciprocals and of the two sums,
/// `4 * 2^-53 (|1/s| + |1/t| + |1/u| + |1/s + 1/t| + |(1/s + 1/t) + 1/u|)` in the computed
/// values. Below the normal range each operation adds at most `2^-1075`, covered by
/// `8 * 2^-1074`.
pub fn rounding_errors(k: &Mandelstam<f64>) -> [f64; 4] {
    let unit = f64::EPSILON / 2.0;
    let tiny = 8.0 * f64::from_bits(1);
    let (a, b, c) = (1.0 / k.s, 1.0 / k.t, 1.0 / k.u);
    let ab = a + b;
    let abc = ab + c;
    let f = form_factors(k);
    let one = |i: usize| unit * f.values[i].re.abs() + tiny;
    [
        one(0),
        one(1),
        one(2),
        4.0 * unit * (a.abs() + b.abs() + c.abs() + ab.abs() + abc.abs()) + tiny,
    ]
}

/// Bounds on the absolute errors that the rounding of a closed `s` leaves in
/// [`form_factors`] at `k`, when `k.s` is `mh2 - t - u` in binary64
/// ([`KinematicsBatch::closed`]) and stands for `MH^2 - t - u` with the exact squared Higgs
/// mass of the parameters.
///
/// The two subtractions round a sum of three positive numbers, `2 * 2^-53 s` at most, and
/// the binary64 `mh2 = fl(fl(MH)^2)` differs from `MH^2` by at most `3 * 2^-53 mh2 <=
/// 3 * 2^-53 s`: `s` is known to `5 * 2^-53` relative, 6 with the margin for the second
/// order. `F1 = -4/t` has no `s`; `F2`, `F3 = +-4/s` and the `4/s` of `F4` move by that
/// fraction of `4/s`. These add to [`rounding_errors`].
pub fn closure_errors(k: &Mandelstam<f64>) -> [f64; 4] {
    let moved = 6.0 * (f64::EPSILON / 2.0) * (4.0 / k.s).abs();
    [0.0, moved, moved, moved]
}

/// The coefficient `K = (s/u) F1 - (u/t) F2 + (t/u) F3 + 2 F4` of the helicity class
/// `l1 = l2 = -l4` in closed form, `-4 mh2^2 / (s t u)`, free of the cancellation that
/// forming it from [`form_factors`] suffers at `s >> mh2` (module documentation).
#[inline]
pub fn outgoing_opposite_combination<T: FloatLike>(k: &Mandelstam<T>) -> Complex<T> {
    let mh4 = k.mh2.clone() * &k.mh2;
    let value = -(k.s.from_usize(4) * &mh4) / &(k.s.clone() * &k.t * &k.u);
    Complex::new(value, k.s.zero())
}

/// The HEFT form factors in the first form of the module documentation, from
/// `(s, t, mh2)` alone, operation for operation as the old plugin evaluated them.
pub fn form_factors_from_s_t<T: FloatLike>(invariants: &Invariants<T>) -> FormFactors<T> {
    let (s, t, mh2) = (&invariants.s, &invariants.t, &invariants.mh2);
    let zero = s.zero();
    let four = s.from_usize(4);
    let real = |x: T| Complex::new(x, zero.clone());
    let numerator = s.clone() * s + s.clone() * t + t.clone() * t - mh2.clone() * &(s.clone() + t);
    let denominator = s.clone() * t * &(s.clone() + t - mh2);
    FormFactors {
        values: [
            real(-(four.clone() / t)),
            real(four.clone() / s),
            real(-(four.clone() / s)),
            real(-(four * &numerator) / &denominator),
        ],
    }
}

/// The colour- and helicity-averaged `|HEFT|^2` of `g g -> H g` in closed form:
/// `aS^3 (mh2^4 + s^4 + t^4 + u^4) / (24 pi vev^2 s t u)`.
pub fn squared_closed_form<T: Scalar>(k: &Mandelstam<T>, alpha_s: &T, vev: &T) -> T {
    let fourth = |x: &T| {
        let square = x.clone() * x;
        square.clone() * &square
    };
    let numerator = fourth(&k.mh2) + &fourth(&k.s) + &fourth(&k.t) + &fourth(&k.u);
    let coupling = alpha_s.clone() * alpha_s * alpha_s;
    let denominator = k.s.from_usize(24) * &k.s.pi() * vev * vev * &k.s * &k.t * &k.u;
    coupling * &numerator / &denominator
}

/// The built-in provider of the HEFT form factors.
#[derive(Clone, Copy, Debug, Default)]
pub struct HeftFormFactors;

impl<T: FloatLike + Send + Sync> FormFactorProvider<T> for HeftFormFactors {
    fn form_factors(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<T>,
    ) -> Result<Vec<FormFactors<T>>> {
        if contribution != Contribution::Heft {
            return Err(Error::Unsupported(format!(
                "the HEFT provider has no form factors for {contribution:?}"
            )));
        }
        Ok((0..points.len())
            .map(|index| form_factors(&points.get(index)))
            .collect())
    }

    /// The closed form [`outgoing_opposite_combination`] at every point.
    fn outgoing_opposite_combination(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<T>,
    ) -> Option<Result<Vec<Complex<T>>>> {
        if contribution != Contribution::Heft {
            return None;
        }
        Some(Ok((0..points.len())
            .map(|index| outgoing_opposite_combination(&points.get(index)))
            .collect()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tensor::{bose_image, helicity_coefficients};
    use symbolica::domains::float::RealLike;
    use symbolica::domains::rational::Rational;

    fn rational_point() -> Mandelstam<Rational> {
        let r = |n: i64, d: i64| Rational::from((n, d));
        let (s, t, mh2) = (r(37, 3), r(-11, 5), r(7, 2));
        Mandelstam::from_invariants(&Invariants { s, t, mh2 })
    }

    #[test]
    fn both_forms_of_f4_agree_exactly() {
        let k = rational_point();
        assert_eq!(form_factors(&k), form_factors_from_s_t(&k.invariants()));
    }

    #[test]
    fn helicity_coefficients_are_pure_powers_of_the_invariants() {
        // H = -4 (s^2, mh2^2, -u^2, t^2) / (s t u), exactly.
        let k = rational_point();
        let h = helicity_coefficients(&form_factors(&k).values, &k);
        let stu = k.s.clone() * &k.t * &k.u;
        let minus_four = Rational::from(-4_i64);
        let expected = [
            minus_four.clone() * &k.s * &k.s / &stu,
            minus_four.clone() * &k.mh2 * &k.mh2 / &stu,
            -(minus_four.clone() * &k.u * &k.u / &stu),
            minus_four * &k.t * &k.t / &stu,
        ];
        for (value, expected) in h.iter().zip(expected) {
            assert_eq!(value.re, expected);
            assert!(value.im.is_zero());
        }
    }

    #[test]
    fn closed_form_of_the_suppressed_class_is_the_combination_of_the_form_factors() {
        let k = rational_point();
        let h = helicity_coefficients(&form_factors(&k).values, &k);
        assert_eq!(outgoing_opposite_combination(&k), h[1]);
        // In binary64 at 100 TeV the combination of the form factors has lost most digits
        // while the closed form keeps them: compare both with a 300-bit evaluation.
        let mh2 = 125.09_f64 * 125.09;
        let (s, t) = (1.0e10_f64, -3.0e9_f64);
        let k = Mandelstam::from_invariants(&Invariants { s, t, mh2 });
        let bits = 300;
        let f = |x: f64| symbolica::domains::float::Float::with_val(bits, x);
        let exact = Mandelstam {
            s: f(k.s),
            t: f(k.t),
            u: f(k.u),
            mh2: f(k.mh2),
        };
        let reference = outgoing_opposite_combination(&exact).re.to_f64();
        let closed = outgoing_opposite_combination(&k).re;
        let combined = helicity_coefficients(&form_factors(&k).values, &k)[1].re;
        assert!(
            (closed / reference - 1.0).abs() < 1e-15,
            "{closed} vs {reference}"
        );
        assert!(
            (combined / reference - 1.0).abs() > 1e-10,
            "the cancellation was expected to show: {combined} vs {reference}"
        );
        let batch = KinematicsBatch::from_s_t_u(vec![k.s], vec![k.t], vec![k.u], mh2).unwrap();
        let provided = FormFactorProvider::<f64>::outgoing_opposite_combination(
            &HeftFormFactors,
            Contribution::Heft,
            &batch,
        )
        .unwrap()
        .unwrap();
        assert_eq!(provided[0].re, closed);
        assert!(
            FormFactorProvider::<f64>::outgoing_opposite_combination(
                &HeftFormFactors,
                Contribution::EwW,
                &batch
            )
            .is_none()
        );
    }

    #[test]
    fn form_factors_are_bose_symmetric() {
        let k = rational_point();
        let swapped = form_factors(&k.bose_swapped());
        assert_eq!(bose_image(&swapped.values, &k), form_factors(&k).values);
    }

    #[test]
    fn provider_serves_heft_only() {
        let batch = KinematicsBatch::from_s_t(
            vec![1.0e6, 2.0e5],
            vec![-3.0e5, -1.0e4],
            125.09_f64 * 125.09,
        )
        .unwrap();
        let values = HeftFormFactors
            .form_factors(Contribution::Heft, &batch)
            .unwrap();
        assert_eq!(values.len(), 2);
        assert_eq!(values[1], form_factors(&batch.get(1)));
        assert_eq!(values[0].values[0].re, -4.0 / -3.0e5);
        assert!(matches!(
            FormFactorProvider::<f64>::form_factors(&HeftFormFactors, Contribution::EwW, &batch),
            Err(Error::Unsupported(_))
        ));
    }

    /// [`rounding_errors`] bounds the binary64 rounding of [`form_factors`] against a
    /// 300-bit evaluation at the same binary64 point, in the bulk and next to the soft and
    /// collinear limits (CLOSEOUT-FIX2: the public HEFT form factors report it).
    #[test]
    fn rounding_errors_bound_the_binary64_form_factors() {
        use symbolica::domains::float::Float;
        let mh2 = 125.09_f64 * 125.09;
        let mut worst = 0.0f64;
        for (s, t) in [
            (1.0e6, -2.957458221065934e5),
            (1.0e6, -984351.4919),
            (1.0e6, -1.0e-3),
            (1.69e4, -626.2459499999995),
            (1.0e10, -3.0e9),
            (2.0e5, -1.3e4),
        ] {
            let k = Mandelstam::from_invariants(&Invariants { s, t, mh2 });
            let low = form_factors(&k);
            let bounds = rounding_errors(&k);
            let f = |x: f64| Float::with_val(300, x);
            let high = form_factors(&Mandelstam { s: f(k.s), t: f(k.t), u: f(k.u), mh2: f(k.mh2) });
            for (i, bound) in bounds.iter().enumerate() {
                let error = (Float::with_val(300, low.values[i].re) - &high.values[i].re).to_f64().abs();
                assert!(error <= *bound, "s = {s}, t = {t}, F{}: {error:e} > {bound:e}", i + 1);
                worst = worst.max(error / bound);
            }
        }
        println!("largest error / bound {worst:.3}");
    }
}
