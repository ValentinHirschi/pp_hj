//! Exact conversion of Symbolica's multiprecision [`Float`] to binary64.
//!
//! Symbolica has two float backends. With MPFR (pp_hj's `native` feature) `Float::to_f64`
//! rounds the exact value once, to the nearest double with ties to even. The pure-Rust backend
//! (astro-float, the arithmetic of a WebAssembly build) prints the number in decimal and
//! parses the text, and it prints only as many digits as the limbs of the significand hold:
//! 20 digits for 64 bits, 10 digits for a single 32-bit limb. On a 32-bit target every
//! `Float` of at most 32 bits of precision therefore comes back with 10 digits, a relative
//! error of up to `5e-10`, and on every target the second rounding breaks ties arbitrarily.
//!
//! A precision of at most 32 bits is common: the error estimates of the stored records have
//! 25 bits, and Symbolica lowers the precision of a difference of close numbers.
//!
//! The functions here give the correctly rounded double on every backend and word size, from
//! the exact binary value of the number. Use them wherever a `Float` that can be short is
//! converted: an error bound, a number compared with stored data, a value taken to binary64.

use symbolica::domains::float::{Float, RealLike};

/// The double nearest to `value`, ties to even: infinite beyond the range of a double, NaN
/// for NaN, and a zero of the sign of `value` below half the smallest subnormal number.
pub(crate) fn nearest_f64(value: &Float) -> f64 {
    if cfg!(feature = "native") {
        // MPFR converts exactly (`mpfr_get_d`, rounding to nearest).
        value.to_f64()
    } else {
        nearest_f64_exact(value)
    }
}

/// [`nearest_f64`] from the exact binary value, without the backend's own conversion.
pub(crate) fn nearest_f64_exact(value: &Float) -> f64 {
    if !value.is_finite() {
        // An infinity or NaN: no digits to lose.
        return value.to_f64();
    }
    let sign = if value.is_sign_negative() { 1u64 << 63 } else { 0 };
    // The magnitude lies in [2^(e - 1), 2^e). Far outside the range of a double the answer
    // follows from `e` alone, and the exact integers of such a number would be enormous.
    if let Some(e) = value.as_raw().get_exp() {
        if e > 1024 {
            return f64::from_bits(sign | 0x7ff0_0000_0000_0000);
        }
        if e < -1074 {
            return f64::from_bits(sign);
        }
    }
    let Some(exact) = value.try_to_rational() else {
        return value.to_f64();
    };
    if exact.is_zero() {
        return f64::from_bits(sign);
    }
    // |value| = numerator / 2^shift: the denominator of a binary number is a power of two.
    let numerator = exact.numerator_ref().abs();
    let shift = exact.denominator_ref().significant_bits() as i64 - 1;
    // The leading 62 bits (they fit a machine integer), and whether a set bit lies below.
    let bits = numerator.significant_bits();
    let (leading, cut, sticky) = if bits > 62 {
        let cut = bits - 62;
        let leading = &numerator >> cut;
        let sticky = &leading << cut != numerator;
        (leading, cut as i64, sticky)
    } else {
        (numerator, 0, false)
    };
    let leading = leading.to_i64().expect("at most 62 bits") as u64;
    round_to_f64(sign, leading, cut - shift, sticky)
}

/// The double nearest to `(m + r) * 2^exponent` with the sign bit `sign`, ties to even, where
/// `m` is a non-zero integer below `2^62` and `0 <= r < 1` is non-zero exactly when `sticky`.
/// With `sticky`, `m` must have more than 53 bits.
fn round_to_f64(sign: u64, m: u64, exponent: i64, sticky: bool) -> f64 {
    const INFINITY: u64 = 0x7ff0_0000_0000_0000;
    let bits = i64::from(64 - m.leading_zeros());
    // The magnitude lies in [2^(top - 1), 2^top).
    let top = exponent + bits;
    if top > 1024 {
        return f64::from_bits(sign | INFINITY);
    }
    // A normal double keeps 53 bits, a subnormal one the bits down to 2^-1074.
    let normal = top > -1022;
    let kept = if normal { 53 } else { top + 1074 };
    if kept < 0 {
        return f64::from_bits(sign);
    }
    let dropped = bits - kept;
    let quotient = if dropped <= 0 {
        m << -dropped
    } else {
        let quotient = m >> dropped;
        let remainder = m & ((1u64 << dropped) - 1);
        let half = 1u64 << (dropped - 1);
        let up = remainder > half || (remainder == half && (sticky || quotient & 1 == 1));
        quotient + u64::from(up)
    };
    // A normal quotient includes the leading bit: added to the exponent field less one, a
    // round-up to 2^53 carries into the next binade, and from the largest one into infinity.
    // A subnormal quotient is the bit pattern, including the carry to the smallest normal.
    let pattern = if normal { (((top + 1021) as u64) << 52) + quotient } else { quotient };
    f64::from_bits(sign | pattern)
}

/// The smallest double not below a non-negative finite `value`; `f64::MAX` when that is
/// infinite.
pub(crate) fn upper_f64(value: &Float) -> f64 {
    let nearest = nearest_f64(value);
    if !nearest.is_finite() {
        return f64::MAX;
    }
    // A double is exact in 64 bits.
    if Float::with_val(64, nearest) < *value {
        nearest.next_up()
    } else {
        nearest
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use symbolica::domains::float::{FloatLike, RoundingDirection};
    use symbolica::domains::integer::Integer;
    use symbolica::domains::rational::Rational;

    /// The `Float` of precision `bits` with the exact value `m * 2^exponent` (`m` within
    /// `bits` bits).
    fn dyadic(negative: bool, m: u128, exponent: i64, bits: u32) -> Float {
        let zeros = m.trailing_zeros();
        let (m, exponent) = (m >> zeros, exponent + i64::from(zeros));
        let mut numerator = Integer::from(m);
        if negative {
            numerator = -numerator;
        }
        let rational = if exponent >= 0 {
            Rational::from_int_unchecked(numerator << exponent as u64, Integer::one())
        } else {
            Rational::from_int_unchecked(numerator, Integer::one() << (-exponent) as u64)
        };
        Float::from_rational_round(&rational, bits, RoundingDirection::Nearest)
    }

    /// SplitMix64: the same sequence on every target.
    fn next(state: &mut u64) -> u64 {
        *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = *state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Both the dispatching function and the exact one must give `expected`.
    #[track_caller]
    fn assert_converts(value: &Float, expected: f64) {
        for (name, got) in [("nearest_f64", nearest_f64(value)), ("nearest_f64_exact", nearest_f64_exact(value))] {
            assert_eq!(
                got.to_bits(),
                expected.to_bits(),
                "{name} gave {got:e} for {expected:e} at {} bits",
                value.prec()
            );
        }
    }

    /// A `Float` of at most 32 bits holds each of these doubles exactly, and they need more
    /// than 10 decimal digits. Symbolica's pure-Rust `Float::to_f64` loses them on a 32-bit
    /// target (`1234567890.5` comes back as `1234567890`).
    #[test]
    fn short_floats_convert_exactly() {
        for (bits, x) in [
            (32, 1234567890.5),
            (32, 1.0 + 2f64.powi(-31)),
            (32, 1.0 - 2f64.powi(-32)),
            // an error estimate of a shipped record: 2^-68 (1 + 2^-24)
            (25, f64::from_bits(0x3bb0_0000_1000_0000)),
            (24, f64::from(0.1f32)),
            (24, 16777215.0),
            (3, 0.625 * 2f64.powi(-900)),
            (2, 3.0 * 2f64.powi(700)),
        ] {
            for x in [x, -x] {
                assert_converts(&Float::with_val(bits, x), x);
                assert_converts(&Float::with_val(bits + 40, x), x);
            }
        }

        // every double with at most `kept` significant bits, at any precision that holds it
        let mut state = 0x5eed;
        for _ in 0..4000 {
            let pattern = next(&mut state);
            let kept = 1 + (next(&mut state) % 53) as u32;
            let x = f64::from_bits(pattern & !((1u64 << (53 - kept)) - 1));
            if !x.is_finite() || x.is_subnormal() || x == 0.0 {
                continue;
            }
            for bits in [kept.max(2), 32, 53, 64, 96, 200] {
                if bits >= kept {
                    assert_converts(&Float::with_val(bits, x), x);
                }
            }
        }
    }

    /// A precision lowered by cancellation is short as well.
    #[test]
    fn a_difference_of_close_numbers_converts_exactly() {
        let third = Rational::from_int_unchecked(Integer::one(), Integer::from(3u64));
        let a = Float::from_rational_round(&third, 256, RoundingDirection::Nearest);
        // 2^-230 (2^20 + 12345) / 2^20: 26 bits of the sum survive
        let d = dyadic(false, (1 << 20) + 12345, -250, 256);
        let difference = (a.clone() + &d) - &a;
        assert!(difference.prec() <= 32, "precision {}", difference.prec());
        let exact = difference.to_rational();
        let expected = exact.to_f64();
        assert_eq!(Float::with_val(64, expected).to_rational(), exact, "the difference is a double");
        assert_converts(&difference, expected);
    }

    #[test]
    fn ties_go_to_even_and_neighbours_of_ties_do_not() {
        let one = 1u128 << 53;
        for bits in [54, 64, 96, 128, 192] {
            for k in 0..64u128 {
                // 1 + k 2^-53 lies halfway between two doubles for odd k
                let expected = f64::from_bits(1f64.to_bits() + (k / 2) as u64 + u64::from(k % 4 == 3));
                assert_converts(&dyadic(false, one + k, -53, bits), expected);
                assert_converts(&dyadic(true, one + k, -53, bits), -expected);
            }
        }
        for bits in [64u32, 96, 128] {
            let pad = bits - 54;
            for k in [1u128, 3, 5, 7, 9, 11, (1 << 53) - 1] {
                let tie = (one + k) << pad;
                let below = f64::from_bits(1f64.to_bits() + (k / 2) as u64);
                let above = f64::from_bits(below.to_bits() + 1);
                let exponent = -53 - i64::from(pad);
                assert_converts(&dyadic(false, tie + 1, exponent, bits), above);
                assert_converts(&dyadic(false, tie - 1, exponent, bits), below);
            }
        }
        // a set bit far below the leading 62 still decides
        let tie = dyadic(false, one + 3, -53, 600);
        let tiny = Float::with_val(600, 2f64.powi(-550));
        assert_converts(&tie, 1.0 + 2f64.powi(-51));
        assert_converts(&(tie.clone() + &tiny), 1.0 + 2f64.powi(-51));
        assert_converts(&(tie - &tiny), 1.0 + 2f64.powi(-52));
    }

    #[test]
    fn wide_significands_round_once() {
        // `u128 as f64` rounds to nearest even, and the scaling by a power of two is exact
        let mut state = 0xf10a7;
        for _ in 0..4000 {
            let bits = 54 + (next(&mut state) % 75) as u32;
            let raw = (u128::from(next(&mut state)) << 64) | u128::from(next(&mut state));
            let m = (raw >> (128 - bits)) | (1u128 << (bits - 1));
            let exponent = (next(&mut state) % 400) as i64 - 200 - i64::from(bits);
            let expected = m as f64 * 2f64.powi(exponent as i32);
            for precision in [bits, 128, 256] {
                assert_converts(&dyadic(false, m, exponent, precision), expected);
                assert_converts(&dyadic(true, m, exponent, precision), -expected);
            }
        }
    }

    #[test]
    fn the_limits_of_the_double_range() {
        let max = (1u128 << 53) - 1;
        for (m, exponent, expected) in [
            (1u128, -1074i64, f64::from_bits(1)),
            (1, -1075, 0.0),                           // a tie, to even
            (3, -1076, f64::from_bits(1)),
            (1, -1076, 0.0),
            (3, -1075, f64::from_bits(2)),             // a tie, to even
            (5, -1075, f64::from_bits(2)),             // a tie, to even
            (max, -1075, f64::MIN_POSITIVE),           // up to the smallest normal number
            (1, -1022, f64::MIN_POSITIVE),
            (max, -1074, f64::from_bits(max as u64)),
            (max, 971, f64::MAX),
            ((1 << 55) - 3, 969, f64::MAX),            // a quarter of an ulp above
            ((1 << 54) - 1, 970, f64::INFINITY),       // a tie, to the even side
            (1, 1024, f64::INFINITY),
            (max, 972, f64::INFINITY),
            (1, 5000, f64::INFINITY),
            (max, -1128, 0.0),                         // just below half the smallest subnormal
            ((1 << 53) + 1, -1128, f64::from_bits(1)), // just above it
            (1, -5000, 0.0),
        ] {
            for bits in [64, 128] {
                assert_converts(&dyadic(false, m, exponent, bits), expected);
                assert_converts(&dyadic(true, m, exponent, bits), -expected);
            }
        }
        // exponents far outside the range, without the integers of such a number
        let huge = Float::with_val(64, 2.0).pow(100_000);
        assert_converts(&huge, f64::INFINITY);
        assert_converts(&-huge.clone(), f64::NEG_INFINITY);
        assert_converts(&huge.inv(), 0.0);
        assert_converts(&-huge.inv(), -0.0);
        for bits in [2, 24, 53, 128] {
            for x in [0.0, -0.0, f64::INFINITY, f64::NEG_INFINITY] {
                assert_converts(&Float::with_val(bits, x), x);
            }
            assert!(nearest_f64(&Float::with_val(bits, f64::NAN)).is_nan());
            assert!(nearest_f64_exact(&Float::with_val(bits, f64::NAN)).is_nan());
        }
    }

    /// The upper bound stored in the index of a bank file: the smallest double not below
    /// the number, the same on every backend and word size.
    #[test]
    fn upper_bounds_are_tight_and_exact() {
        // doubles are their own bound, also when they are short
        for (bits, x) in [(25, f64::from_bits(0x3bb0_0000_1000_0000)), (32, 1234567890.5), (53, 1e-20), (2, 0.75)] {
            assert_eq!(upper_f64(&Float::with_val(bits, x)).to_bits(), x.to_bits());
        }
        assert_eq!(upper_f64(&Float::with_val(53, 0.0)), 0.0);
        // one unit in the last place above a double: the next double
        let above = dyadic(false, (1 << 63) + 1, -63, 64);
        assert_eq!(upper_f64(&above), 1.0 + f64::EPSILON);
        let above = dyadic(false, (1 << 100) + 1, -100, 128);
        assert_eq!(upper_f64(&above), 1.0 + f64::EPSILON);
        // a tie and the numbers next to it
        let one = 1u128 << 53;
        for k in [1u128, 3, 5, 7] {
            let upper = f64::from_bits(1f64.to_bits() + (k / 2) as u64 + 1);
            assert_eq!(upper_f64(&dyadic(false, one + k, -53, 64)), upper);
            assert_eq!(upper_f64(&dyadic(false, ((one + k) << 10) + 1, -63, 64)), upper);
            assert_eq!(upper_f64(&dyadic(false, ((one + k) << 10) - 1, -63, 64)), upper);
        }
        assert_eq!(upper_f64(&dyadic(false, 1, 2000, 64)), f64::MAX);
        // the bound is never below the number
        let mut state = 0xb0b;
        for _ in 0..2000 {
            let bits = 2 + (next(&mut state) % 100) as u32;
            let m = ((u128::from(next(&mut state)) << 64) | u128::from(next(&mut state))) >> (128 - bits) | 1;
            let value = dyadic(false, m, -((next(&mut state) % 300) as i64), bits);
            let bound = upper_f64(&value);
            let exact = Float::with_val(64, bound);
            assert!(exact >= value, "{bound:e} is below the number");
            assert!(Float::with_val(64, bound.next_down()) < value, "{bound:e} is not the smallest bound");
        }
    }
}
