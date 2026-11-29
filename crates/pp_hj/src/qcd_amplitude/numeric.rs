//! The working arithmetics of the QCD evaluators: binary64, double-double and MPFR, behind
//! one trait, plus the constants the scale kernels need.

use std::fmt::Debug;
use std::sync::Mutex;

use symbolica::domains::float::{Complex, DoubleFloat, Float, Real, RealLike, SingleFloat};
use symbolica::domains::rational::Rational;
use symbolica::evaluate::ExpressionEvaluator;

use crate::{Error, Result};

/// A real arithmetic of the evaluators.
pub trait QcdReal: Real + SingleFloat + RealLike + Clone + Send + Sync + Debug + 'static {
    /// Significand bits (53, 106 or the MPFR precision).
    fn bits(&self) -> u32;
    /// The compiled evaluator `template` with coefficients in this arithmetic.
    fn map_template(
        template: &ExpressionEvaluator<Complex<Rational>>,
        prototype: &Self,
    ) -> ExpressionEvaluator<Complex<Self>>;
    /// Parse a decimal number.
    fn parse_decimal(prototype: &Self, text: &str) -> Result<Self>;
    /// The unit roundoff.
    fn unit(&self) -> f64 {
        2f64.powi(-(self.bits() as i32))
    }
    /// `x` in this arithmetic (rounded).
    fn from_float(prototype: &Self, x: &Float) -> Self;
    /// The pool of compiled evaluators of this arithmetic in `cache`.
    fn pool(cache: &EvaluatorCache) -> &Mutex<Vec<(u32, ExpressionEvaluator<Complex<Self>>)>>;
}

/// Idle evaluators kept per binary64 or double-double pool.
pub const IDLE_FIXED: usize = 8;
/// Idle evaluators kept in the MPFR pool (all widths together).
pub const IDLE_MULTIPLE: usize = 2;

/// Compiled evaluators of one template, mapped to each arithmetic on demand and reused.
pub struct EvaluatorCache {
    template: ExpressionEvaluator<Complex<Rational>>,
    outputs: usize,
    binary64: Mutex<Vec<(u32, ExpressionEvaluator<Complex<f64>>)>>,
    double: Mutex<Vec<(u32, ExpressionEvaluator<Complex<DoubleFloat>>)>>,
    multiple: Mutex<Vec<(u32, ExpressionEvaluator<Complex<Float>>)>>,
}

impl EvaluatorCache {
    pub fn new(template: ExpressionEvaluator<Complex<Rational>>, outputs: usize) -> Self {
        Self {
            template,
            outputs,
            binary64: Mutex::new(Vec::new()),
            double: Mutex::new(Vec::new()),
            multiple: Mutex::new(Vec::new()),
        }
    }

    pub fn template(&self) -> &ExpressionEvaluator<Complex<Rational>> {
        &self.template
    }

    pub fn outputs(&self) -> usize {
        self.outputs
    }

    /// Evaluate all outputs at `params` in the arithmetic of `prototype`.
    pub fn evaluate<T: QcdReal>(&self, prototype: &T, params: &[Complex<T>]) -> Vec<Complex<T>> {
        let bits = prototype.bits();
        let found = T::pool(self).lock().ok().and_then(|mut pool| {
            let position = pool.iter().position(|(b, _)| *b == bits)?;
            Some(pool.swap_remove(position).1)
        });
        let mut evaluator = found.unwrap_or_else(|| T::map_template(&self.template, prototype));
        let zero = Complex::new(prototype.zero(), prototype.zero());
        let mut out = vec![zero; self.outputs];
        evaluator.evaluate(params, &mut out);
        // keep a few idle evaluators per arithmetic (each holds a copy of the program;
        // the two-loop g g > H g one is about 0.1 GB in double-double, more in MPFR)
        if let Ok(mut pool) = T::pool(self).lock() {
            let limit = if bits > 106 { IDLE_MULTIPLE } else { IDLE_FIXED };
            if pool.len() < limit {
                pool.push((bits, evaluator));
            }
        }
        out
    }
}

impl QcdReal for f64 {
    fn bits(&self) -> u32 {
        53
    }
    fn map_template(
        template: &ExpressionEvaluator<Complex<Rational>>,
        _prototype: &Self,
    ) -> ExpressionEvaluator<Complex<f64>> {
        template
            .clone()
            .map_coeff(&|c| Complex::new(c.re.to_f64(), c.im.to_f64()))
    }
    fn pool(cache: &EvaluatorCache) -> &Mutex<Vec<(u32, ExpressionEvaluator<Complex<Self>>)>> {
        &cache.binary64
    }
    fn from_float(_prototype: &Self, x: &Float) -> Self {
        x.to_f64()
    }
    fn parse_decimal(_prototype: &Self, text: &str) -> Result<Self> {
        text.trim()
            .parse::<f64>()
            .map_err(|_| Error::InvalidInput(format!("'{text}' is not a number")))
    }
}

impl QcdReal for DoubleFloat {
    fn bits(&self) -> u32 {
        106
    }
    fn map_template(
        template: &ExpressionEvaluator<Complex<Rational>>,
        _prototype: &Self,
    ) -> ExpressionEvaluator<Complex<DoubleFloat>> {
        template
            .clone()
            .map_coeff(&|c| Complex::new(DoubleFloat::from(&c.re), DoubleFloat::from(&c.im)))
    }
    fn pool(cache: &EvaluatorCache) -> &Mutex<Vec<(u32, ExpressionEvaluator<Complex<Self>>)>> {
        &cache.double
    }
    fn from_float(_prototype: &Self, x: &Float) -> Self {
        x.to_double_float()
    }
    fn parse_decimal(_prototype: &Self, text: &str) -> Result<Self> {
        Ok(Float::parse(text.trim(), Some(240))
            .map_err(|e| Error::InvalidInput(format!("'{text}': {e}")))?
            .to_double_float())
    }
}

impl QcdReal for Float {
    fn bits(&self) -> u32 {
        self.prec()
    }
    fn map_template(
        template: &ExpressionEvaluator<Complex<Rational>>,
        prototype: &Self,
    ) -> ExpressionEvaluator<Complex<Float>> {
        let bits = prototype.prec();
        template.clone().map_coeff_with_prec(
            &|c| {
                Complex::new(
                    c.re.to_multi_prec_float(bits),
                    c.im.to_multi_prec_float(bits),
                )
            },
            bits,
        )
    }
    fn pool(cache: &EvaluatorCache) -> &Mutex<Vec<(u32, ExpressionEvaluator<Complex<Self>>)>> {
        &cache.multiple
    }
    fn from_float(prototype: &Self, x: &Float) -> Self {
        let mut y = x.clone();
        y.set_prec(prototype.prec());
        y
    }
    fn parse_decimal(prototype: &Self, text: &str) -> Result<Self> {
        Float::parse(text.trim(), Some(prototype.prec()))
            .map_err(|e| Error::InvalidInput(format!("'{text}': {e}")))
    }
}

/// `x` as a complex number of the arithmetic of `p`.
pub fn real<T: QcdReal>(p: &T, x: &Rational) -> Complex<T> {
    Complex::new(p.from_rational(x), p.zero())
}

/// The principal square root of the real number `x`.
pub fn principal_sqrt<T: QcdReal>(p: &T, x: &Rational) -> Complex<T> {
    if x.is_negative() {
        Complex::new(p.zero(), p.from_rational(&-x.clone()).sqrt())
    } else {
        Complex::new(p.from_rational(x).sqrt(), p.zero())
    }
}

/// `z * i^k`.
pub fn times_i_power<T: QcdReal>(z: &Complex<T>, k: u8) -> Complex<T> {
    match k % 4 {
        0 => z.clone(),
        1 => Complex::new(-z.im.clone(), z.re.clone()),
        2 => Complex::new(-z.re.clone(), -z.im.clone()),
        _ => Complex::new(z.im.clone(), -z.re.clone()),
    }
}

/// `|z|` as `f64`.
pub fn magnitude<T: QcdReal>(z: &Complex<T>) -> f64 {
    z.re.to_f64().hypot(z.im.to_f64())
}

/// `zeta(n)` for `n >= 2`, by Borwein's alternating-series algorithm, accurate to the
/// precision of `p`.
pub fn zeta<T: QcdReal>(p: &T, n: u32) -> T {
    assert!(n >= 2);
    // eta(n) = (1 - 2^(1-n)) zeta(n); Borwein (2000), algorithm 2: error <= 3 (3+sqrt 8)^-m.
    let digits = f64::from(p.bits()) * std::f64::consts::LOG10_2 + 5.0;
    let m = (digits / (3.0 + 8f64.sqrt()).log10()).ceil() as usize + 2;
    // d_k = m sum_{i=0}^k (m+i-1)! 4^i / ((m-i)! (2i)!), exact integers
    let mut d = Vec::with_capacity(m + 1);
    let mut acc = Rational::zero();
    let mut term = Rational::from(1u64); // i = 0: (m-1)!/m! * m = 1 after the factor m
    // term_i = m (m+i-1)! 4^i / ((m-i)! (2i)!)
    for i in 0..=m {
        if i > 0 {
            // term_i / term_{i-1} = (m+i-1) 4 (m-i+1) / ((2i)(2i-1))
            let num = Rational::from(((m + i - 1) * 4 * (m - i + 1)) as u64);
            let den = Rational::from(((2 * i) * (2 * i - 1)) as u64);
            term = &(&term * &num) / &den;
        }
        acc = &acc + &term;
        d.push(acc.clone());
    }
    let dm = d[m].clone();
    let mut sum = p.zero();
    for k in 0..m {
        let weight = &(&d[k] - &dm) / &dm;
        let mut x = p.from_rational(&weight) / p.from_i64((k + 1) as i64).pow(u64::from(n));
        if k % 2 == 1 {
            x = -x;
        }
        sum += &x;
    }
    // eta = -sum
    let eta = -sum;
    let factor = p.one() - p.one() / p.from_i64(2).pow(u64::from(n - 1));
    eta / factor
}

#[cfg(test)]
mod tests {
    use super::*;
    use symbolica::domains::float::FloatLike;

    #[test]
    fn zeta_values() {
        let z3 = zeta(&0.0f64, 3);
        assert!((z3 - 1.2020569031595942).abs() < 1e-15, "{z3}");
        assert!((zeta(&0.0f64, 2) - std::f64::consts::PI.powi(2) / 6.0).abs() < 1e-15);
        assert!((zeta(&0.0f64, 5) - 1.0369277551433699).abs() < 1e-15);
        let p = Float::new(400);
        let z3 = zeta(&p, 3);
        let reference = Float::parse(
            "1.2020569031595942853997381615114499907649862923404988817922715553418382057863130901864558736093352581",
            Some(400),
        )
        .unwrap();
        let diff = (z3 - reference).to_f64().abs();
        assert!(diff < 1e-95, "{diff}");
        let z2 = zeta(&p, 2);
        let pi = p.pi();
        let d2 = (z2 - pi.clone() * pi / p.from_i64(6)).to_f64().abs();
        assert!(d2 < 1e-110, "{d2}");
    }

    #[test]
    fn principal_roots_and_phases() {
        let r = principal_sqrt(&0.0f64, &Rational::from(-4));
        assert_eq!((r.re, r.im), (0.0, 2.0));
        let z = Complex::new(1.0f64, 2.0);
        let w = times_i_power(&z, 1);
        assert_eq!((w.re, w.im), (-2.0, 1.0));
    }
}
