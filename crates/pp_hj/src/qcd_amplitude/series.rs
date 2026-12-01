//! Truncated series in `eps` whose coefficients are polynomials in a logarithm `l`, and the
//! scale kernels `pi^j exp(eps (A + B l)) Gamma(1 - eps)^g` of the amplitudes.

use symbolica::domains::float::Complex;
use symbolica::domains::rational::Rational;

use super::numeric::{QcdReal, magnitude, zeta};

/// `sum_k sum_n c[k][n] eps^(lo + k) l^n`.
#[derive(Clone, Debug)]
pub struct LogSeries<T: QcdReal> {
    /// Power of `eps` of `c[0]`.
    pub lo: i32,
    /// `c[k][n]`.
    pub c: Vec<Vec<Complex<T>>>,
}

impl<T: QcdReal> LogSeries<T> {
    /// The zero series with orders `lo..=hi` and log powers `0..=degree`.
    pub fn zero(prototype: &T, lo: i32, hi: i32, degree: usize) -> Self {
        let z = Complex::new(prototype.zero(), prototype.zero());
        let n = (hi - lo + 1).max(0) as usize;
        Self {
            lo,
            c: vec![vec![z; degree + 1]; n],
        }
    }

    /// The highest stored power of `eps`.
    pub fn hi(&self) -> i32 {
        self.lo + self.c.len() as i32 - 1
    }

    /// The coefficient of `eps^order l^n` (zero outside the stored range).
    pub fn get(&self, order: i32, n: usize) -> Option<&Complex<T>> {
        let k = usize::try_from(order - self.lo).ok()?;
        self.c.get(k)?.get(n)
    }

    /// Substitute `l = x + shift`: the series in `x`.
    pub fn shift_log(&self, shift: &T) -> Self {
        let p = shift.zero();
        let z = Complex::new(p.zero(), p.zero());
        let mut out = self.clone();
        for (row_in, row_out) in self.c.iter().zip(out.c.iter_mut()) {
            let degree = row_in.len();
            let mut new = vec![z.clone(); degree];
            // (x + a)^n = sum_m binom(n, m) a^(n-m) x^m
            for (n, value) in row_in.iter().enumerate() {
                for m in (0..=n).rev() {
                    // coefficient binom(n, m) a^(n - m)
                    let k = n - m;
                    let b = binomial(n, m);
                    let mut a = p.one();
                    for _ in 0..k {
                        a = a * shift;
                    }
                    let factor = p.from_rational(&Rational::from(b as i64)) * a;
                    new[m] = new[m].clone() + value.clone() * Complex::new(factor, p.zero());
                }
            }
            *row_out = new;
        }
        out
    }
}

fn binomial(n: usize, k: usize) -> u64 {
    let mut b = 1u64;
    for i in 0..k {
        b = b * (n - i) as u64 / (i + 1) as u64;
    }
    b
}

/// The numerical logarithms a kernel exponent multiplies: `ln 2, gamma_E, ln pi, ln mt^2,
/// ln mb^2` (the sixth, `ln mu^2`, stays symbolic as `l`).
#[derive(Clone, Debug)]
pub struct KernelLogs<T: QcdReal> {
    pub values: [T; 5],
    pub pi: T,
    /// `zeta(2..=8)`.
    pub zetas: Vec<T>,
    pub euler: T,
}

impl<T: QcdReal> KernelLogs<T> {
    /// The logarithms for squared masses `mt2`, `mb2` in the unit of the evaluation (the
    /// coefficients are evaluated with the invariants and masses in units of `mH^2`; zero
    /// masses give a zero logarithm, which only kernels of pieces with that mass would
    /// use).
    pub fn new(prototype: &T, mt2: &T, mb2: &T) -> Self {
        let p = prototype;
        let ln = |x: &T| if x.is_zero() { p.zero() } else { x.log() };
        Self {
            values: [p.from_i64(2).log(), p.euler(), p.pi().log(), ln(mt2), ln(mb2)],
            pi: p.pi(),
            zetas: (2..=8).map(|n| zeta(p, n)).collect(),
            euler: p.euler(),
        }
    }
}

/// A kernel `pi^pi_power exp(eps (sum_i x_i L_i + b l)) Gamma(1 - eps)^gamma`.
#[derive(Clone, Debug)]
pub struct Kernel {
    pub pi_power: i32,
    pub exponents: [Rational; 6],
    pub gamma: u32,
}

impl Kernel {
    /// The kernel's series `eps^0..eps^order` with polynomial coefficients in `l`; the mass
    /// logarithms `ln mt^2`, `ln mb^2` exchanged when `swap_masses`.
    pub fn series<T: QcdReal>(&self, logs: &KernelLogs<T>, order: usize, swap_masses: bool) -> Vec<Vec<Complex<T>>> {
        let p = logs.pi.zero();
        let z = Complex::new(p.zero(), p.zero());
        // A = sum_i x_i L_i (numeric), B = x_6
        let mut a = p.zero();
        for i in 0..5 {
            let j = if swap_masses && i == 3 {
                4
            } else if swap_masses && i == 4 {
                3
            } else {
                i
            };
            if !self.exponents[i].is_zero() {
                a += &(p.from_rational(&self.exponents[i]) * &logs.values[j]);
            }
        }
        let b = p.from_rational(&self.exponents[5]);
        // exp(eps (A + B l)) = sum_k eps^k/k! sum_n binom(k,n) A^(k-n) B^n l^n
        let mut e: Vec<Vec<Complex<T>>> = vec![vec![z.clone(); order + 1]; order + 1];
        let mut a_pow = vec![p.one()];
        let mut b_pow = vec![p.one()];
        for k in 1..=order {
            a_pow.push(a_pow[k - 1].clone() * &a);
            b_pow.push(b_pow[k - 1].clone() * &b);
        }
        let mut factorial = p.one();
        for k in 0..=order {
            if k > 0 {
                factorial = factorial * &p.from_i64(k as i64);
            }
            for n in 0..=k {
                let v = p.from_i64(binomial(k, n) as i64) * &a_pow[k - n] * &b_pow[n] / &factorial;
                e[k][n] = Complex::new(v, p.zero());
            }
        }
        // Gamma(1 - eps)^g = exp(g (gamma_E eps + sum_{k>=2} zeta(k)/k eps^k))
        if self.gamma > 0 {
            let g = p.from_i64(i64::from(self.gamma));
            let mut x = vec![p.zero(); order + 1];
            if order >= 1 {
                x[1] = g.clone() * &logs.euler;
            }
            for k in 2..=order {
                x[k] = g.clone() * &logs.zetas[k - 2] / &p.from_i64(k as i64);
            }
            let gs = exp_series(&x, &p);
            let mut out = vec![vec![z.clone(); order + 1]; order + 1];
            for i in 0..=order {
                for j in 0..=order - i {
                    for n in 0..=order {
                        let v = e[i][n].clone() * Complex::new(gs[j].clone(), p.zero());
                        out[i + j][n] = out[i + j][n].clone() + v;
                    }
                }
            }
            e = out;
        }
        // pi^j
        if self.pi_power != 0 {
            let mut f = p.one();
            for _ in 0..self.pi_power.unsigned_abs() {
                f = f * &logs.pi;
            }
            if self.pi_power < 0 {
                f = p.one() / &f;
            }
            for row in e.iter_mut() {
                for v in row.iter_mut() {
                    *v = v.clone() * Complex::new(f.clone(), p.zero());
                }
            }
        }
        e
    }
}

/// `exp(x(eps))` for a series `x` with `x[0] = 0`.
fn exp_series<T: QcdReal>(x: &[T], p: &T) -> Vec<T> {
    let n = x.len();
    let mut out = vec![p.zero(); n];
    out[0] = p.one();
    // y' = x' y: k y_k = sum_{j=1}^k j x_j y_{k-j}
    for k in 1..n {
        let mut acc = p.zero();
        for j in 1..=k {
            acc += &(p.from_i64(j as i64) * &x[j] * &out[k - j]);
        }
        out[k] = acc / &p.from_i64(k as i64);
    }
    out
}

/// `|z|` of every coefficient.
pub fn magnitudes<T: QcdReal>(s: &[Vec<Complex<T>>]) -> Vec<Vec<f64>> {
    s.iter().map(|row| row.iter().map(magnitude).collect()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[allow(clippy::approx_constant)] // Euler's constant and zeta(3), written out on purpose
    fn gamma_kernel_series() {
        let logs = KernelLogs::new(&0.0f64, &1.0, &1.0);
        let k = Kernel {
            pi_power: 0,
            exponents: Default::default(),
            gamma: 1,
        };
        let s = k.series(&logs, 3, false);
        // Gamma(1 - eps) = 1 + g eps + (g^2/2 + zeta2/2) eps^2 + ...
        let g = 0.5772156649015329f64;
        assert!((s[1][0].re - g).abs() < 1e-15);
        let z2 = std::f64::consts::PI.powi(2) / 6.0;
        assert!((s[2][0].re - (g * g / 2.0 + z2 / 2.0)).abs() < 1e-15);
        let c3 = g.powi(3) / 6.0 + g * z2 / 2.0 + 1.2020569031595942 / 3.0;
        assert!((s[3][0].re - c3).abs() < 1e-14);
    }

    #[test]
    fn log_kernel_series_and_shift() {
        let logs = KernelLogs::new(&0.0f64, &4.0, &1.0);
        let mut exponents: [Rational; 6] = Default::default();
        exponents[3] = Rational::from(-1);
        exponents[5] = Rational::from(1);
        let k = Kernel {
            pi_power: 0,
            exponents,
            gamma: 0,
        };
        // (mu^2/mt^2)^eps = exp(eps (l - ln 4))
        let s = k.series(&logs, 2, false);
        let a = -(4.0f64).ln();
        assert!((s[1][0].re - a).abs() < 1e-15 && (s[1][1].re - 1.0).abs() < 1e-15);
        assert!((s[2][0].re - a * a / 2.0).abs() < 1e-15 && (s[2][1].re - a).abs() < 1e-15);
        let series = LogSeries {
            lo: 0,
            c: vec![vec![Complex::new(1.0, 0.0), Complex::new(2.0, 0.0), Complex::new(3.0, 0.0)]],
        };
        // 1 + 2 l + 3 l^2 with l = x + 1: 6 + 8 x + 3 x^2
        let shifted = series.shift_log(&1.0);
        assert_eq!(shifted.c[0].iter().map(|z| z.re).collect::<Vec<_>>(), vec![6.0, 8.0, 3.0]);
    }
}
