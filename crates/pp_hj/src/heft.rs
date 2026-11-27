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
//! [`form_factors_legacy`] is the literal first form.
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

/// The HEFT form factors exactly as the old plugin wrote them, from `(s, t, mh2)` alone.
pub fn form_factors_legacy<T: FloatLike>(invariants: &Invariants<T>) -> FormFactors<T> {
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
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tensor::{bose_image, helicity_coefficients};
    use symbolica::domains::rational::Rational;

    fn rational_point() -> Mandelstam<Rational> {
        let r = |n: i64, d: i64| Rational::from((n, d));
        let (s, t, mh2) = (r(37, 3), r(-11, 5), r(7, 2));
        Mandelstam::from_invariants(&Invariants { s, t, mh2 })
    }

    #[test]
    fn both_forms_of_f4_agree_exactly() {
        let k = rational_point();
        assert_eq!(form_factors(&k), form_factors_legacy(&k.invariants()));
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
}
