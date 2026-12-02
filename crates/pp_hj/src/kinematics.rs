//! Kinematics of `g(p1) g(p2) -> H(p3) g(p4)`: invariants, validation and batch containers.
//!
//! # Input conventions
//!
//! A phase-space point is given either by four physical momenta in MadGraph order
//! `g g > H g`, i.e. `[p1, p2, pH, pg]` with components `(E, px, py, pz)` in GeV
//! ([`PhaseSpacePoint`]), or directly by invariants ([`Mandelstam`], or the shared
//! [`Invariants`] which omit `u`).
//!
//! ```text
//! s = (p1 + p2)^2 > mh2,   t = (p1 - pg)^2 < 0,   u = (p2 - pg)^2 < 0,   s + t + u = mh2 .
//! ```
//!
//! # Why `u` is carried explicitly
//!
//! The real-emission matrix element is integrated down to the soft (`t, u -> 0`) and
//! collinear (`t -> 0` or `u -> 0`) limits, where it behaves like `1/(t u)`. Computing `u`
//! as `mh2 - s - t` in binary64 loses all digits once `|u| < 1e-16 s`, and computing `t` as
//! `(p1 - pg)^2` from components loses them as `2 E1 Eg (1 - cos theta)` cancels.
//! [`PhaseSpacePoint::mandelstam`] therefore evaluates each massless product from the
//! spatial components alone ([`massless_product`]), which is a sum of squares, and
//! [`Mandelstam`] stores `u` next to `s`, `t` and `mh2`. The closed forms of the crate use
//! all four numbers and never subtract them from each other.
//!
//! # Precision
//!
//! Everything is generic over the scalar type. Purely rational formulas only need
//! Symbolica's [`FloatLike`] (so they also run on exact `Rational` numbers); code that
//! takes square roots needs [`Scalar`], which `f64`, Symbolica's `DoubleFloat` (106 bits)
//! and `Float` (MPFR, any precision) implement.

use symbolica::domains::float::{Complex, FloatLike, Real, RealLike};

use crate::{Error, Invariants, Result};

/// Real scalar types supported by the precision-generic numerical code: `f64`,
/// Symbolica's `DoubleFloat` and `Float`.
///
/// This is the bound of FeynKIT's kinematics (`Real + SingleFloat + PartialOrd`) plus the
/// conversion to `f64` of [`RealLike`].
pub trait Scalar: Real + RealLike + PartialOrd {}

impl<T: Real + RealLike + PartialOrd> Scalar for T {}

/// Default relative tolerance of [`PhaseSpacePoint::validate`], in units of `s` for
/// squared masses and of `sqrt(s)` for momentum conservation.
pub const DEFAULT_TOLERANCE: f64 = 1e-6;

/// Whether a scalar is finite. Exact types (Symbolica's `Rational`) have no
/// floating-point classification and are always finite.
#[inline]
pub(crate) fn is_finite_value<T: FloatLike>(x: &T) -> bool {
    !matches!(
        x.real_classify(),
        Some(std::num::FpCategory::Nan | std::num::FpCategory::Infinite)
    )
}

/// Knuth's TwoSum: `(fl(a + b), e)` with `a + b = fl(a + b) + e` exactly in binary
/// floating-point arithmetic with rounding to nearest (no overflow). Exact for `f64` and
/// for MPFR numbers of one precision, error-free (`e = 0`) for exact types, and still a
/// correction (not exact) for double-double numbers.
#[inline]
fn two_sum<T: FloatLike>(a: &T, b: &T) -> (T, T) {
    let s = a.clone() + b;
    let bb = s.clone() - a;
    let e = (a.clone() - &(s.clone() - &bb)) + &(b.clone() - &bb);
    (s, e)
}

/// `mh2 - a - b` with compensated arithmetic (Knuth's two-sum): the two subtractions are
/// carried exactly and only their sum is rounded, so the cancellation of `mh2 - a`
/// against `b` (`u = mh2 - s - t` next to `u = 0`) loses no digit. In binary64 the result
/// differs from the exact value by at most about one rounding of it
/// ([`closing_invariant`]).
pub fn closing<T: FloatLike>(mh2: &T, a: &T, b: &T) -> T {
    let (x, e1) = two_sum(mh2, &-a.clone());
    let (y, e2) = two_sum(&x, &-b.clone());
    y + &(e1 + &e2)
}

/// The invariant that closes `s + t + u = mH^2`, `mH^2 - a - b`, from binary64 `a`, `b` and
/// `mH^2 = high + low`, `low` being known to `low_error` (`low = low_error = 0` for a
/// binary64 `mH^2`, for which the value equals [`closing`]): the binary64 result and a
/// rigorous bound on its absolute error.
///
/// With the two-sum, `high - a - b = y + e1 + e2` exactly; the result is
/// `r = fl(y + fl(fl(e1 + e2) + low))`, and each of the three roundings is at most
/// `2^-53` of its computed value (sums are exact below the normal range), so
/// `|r - (mH^2 - a - b)| <= 2^-53 (|r| + |fl(fl(e1 + e2) + low)| + |fl(e1 + e2)|) +
/// low_error`: about half a unit in the last place of `r`.
pub fn closing_invariant(high: f64, low: f64, low_error: f64, a: f64, b: f64) -> (f64, f64) {
    let (x, e1) = two_sum(&high, &-a);
    let (y, e2) = two_sum(&x, &-b);
    let e12 = e1 + e2;
    let w = e12 + low;
    let r = y + w;
    let unit = f64::EPSILON / 2.0;
    (r, unit * (r.abs() + w.abs() + e12.abs()) + low_error)
}

/// Bound used for the relative sensitivity `|d ln A / d ln u|` of an amplitude to its
/// transfer `u` at fixed `t` and `mH^2`, when the uncertainty of a reconstructed `u`
/// ([`reconstruction_uncertainty`]) is propagated: the helicity coefficients have at most
/// a simple pole at `u = 0` (those of HEFT behave like `u^-1`, `u^0` or `u^1` times
/// functions of `s = mH^2 - t - u`, sensitivities of at most 2 for `|u| <= s`), and the
/// loop amplitudes add logarithms of `u`; 4 leaves a margin. A first-order estimate, not
/// a bound.
pub const RECONSTRUCTION_SENSITIVITY: f64 = 4.0;

/// The relative uncertainty of the `u` of a point `(s, t, u)` when `u` is the
/// reconstruction of `mH^2 - s - t` from `s` and `t` ([`closing_invariant`]; what
/// [`KinematicsBatch::from_s_t`] and the two-invariant input of
/// [`crate::Calculator::invariants`] produce), else 0.
///
/// A point given by `s` and `t` alone is described up to the rounding of its
/// reconstructed `u`, which the evaluation (at `(mH^2, t, u)`) takes as exact: its effect
/// is added to the error estimates (times [`RECONSTRUCTION_SENSITIVITY`]). A `u` that is
/// not that reconstruction was given with the point and is exact by definition (the
/// closure defect then moves `s` only, [`KinematicsBatch::closed`]). Both readings of
/// `mH^2` are recognised: the batch's binary64 `mh2` (`(mh2, 0, 0)`, the input of
/// [`KinematicsBatch::from_s_t`]) and the exact squared Higgs mass of the parameters as a
/// double-double `exact = (high, low, low_error)` ([`crate::params::Parameters::mh2_parts`],
/// the input of [`crate::Calculator::invariants`]).
pub fn reconstruction_uncertainty(s: f64, t: f64, u: f64, mh2: f64, exact: (f64, f64, f64)) -> f64 {
    let mut relative = 0.0f64;
    for (high, low, low_error) in [(mh2, 0.0, 0.0), exact] {
        let (closed, bound) = closing_invariant(high, low, low_error, s, t);
        if closed == u && u != 0.0 {
            relative = relative.max(bound / u.abs());
        }
    }
    relative
}

/// `(a * conj(b)).re` for two complex numbers, without forming the product.
#[inline(always)]
pub(crate) fn re_mul_conj<T: FloatLike>(a: &Complex<T>, b: &Complex<T>) -> T {
    a.re.clone() * &b.re + a.im.clone() * &b.im
}

/// Plain complex product (Symbolica's own `Mul` carries signed-zero branches that are
/// not wanted in the binary64 hot paths).
#[inline(always)]
pub(crate) fn c_mul<T: FloatLike>(a: &Complex<T>, b: &Complex<T>) -> Complex<T> {
    Complex::new(
        a.re.clone() * &b.re - a.im.clone() * &b.im,
        a.re.clone() * &b.im + a.im.clone() * &b.re,
    )
}

/// Complex number times a real number.
#[inline(always)]
pub(crate) fn c_scale<T: FloatLike>(a: &Complex<T>, r: &T) -> Complex<T> {
    Complex::new(a.re.clone() * r, a.im.clone() * r)
}

/// Sum of two complex numbers.
#[inline(always)]
pub(crate) fn c_add<T: FloatLike>(a: &Complex<T>, b: &Complex<T>) -> Complex<T> {
    Complex::new(a.re.clone() + &b.re, a.im.clone() + &b.im)
}

/// Difference of two complex numbers.
#[inline(always)]
pub(crate) fn c_sub<T: FloatLike>(a: &Complex<T>, b: &Complex<T>) -> Complex<T> {
    Complex::new(a.re.clone() - &b.re, a.im.clone() - &b.im)
}

/// Minkowski product `a.b` with metric `(+,-,-,-)` of two real four-vectors `(E, x, y, z)`.
#[inline]
pub fn minkowski_dot<T: FloatLike>(a: &[T; 4], b: &[T; 4]) -> T {
    a[0].clone() * &b[0] - a[1].clone() * &b[1] - a[2].clone() * &b[2] - a[3].clone() * &b[3]
}

/// `2 a.b` for two massless momenta, computed from their spatial components only.
///
/// With `|a|` and `|b|` the norms of the spatial parts,
///
/// ```text
/// 2 a.b = | |b| a_vec - |a| b_vec |^2 / (|a| |b|) ,
/// ```
///
/// a sum of squares that stays accurate when the two momenta become collinear, where the
/// textbook `2 (Ea Eb - a_vec.b_vec)` cancels. The energy components are not used: the
/// momenta are taken to be exactly light-like. Returns an error if either spatial
/// momentum vanishes.
pub fn massless_product<T: Scalar>(a: &[T; 4], b: &[T; 4]) -> Result<T> {
    let norm =
        |p: &[T; 4]| (p[1].clone() * &p[1] + p[2].clone() * &p[2] + p[3].clone() * &p[3]).sqrt();
    let (ea, eb) = (norm(a), norm(b));
    let zero = ea.zero();
    if !(ea > zero) || !(eb > zero) {
        return Err(Error::Kinematics(
            "a massless momentum has vanishing or non-finite spatial components".into(),
        ));
    }
    let mut sum = zero;
    for k in 1..4 {
        let d = eb.clone() * &a[k] - ea.clone() * &b[k];
        sum += d.clone() * &d;
    }
    Ok(sum / &(ea * &eb))
}

/// The invariants of one phase-space point with `u` stored explicitly.
///
/// `s + t + u = mh2` holds up to the accuracy of the input; no function of this crate
/// relies on it being exact (see the module documentation).
#[derive(Clone, Debug, PartialEq)]
pub struct Mandelstam<T> {
    /// `(p1 + p2)^2`.
    pub s: T,
    /// `(p1 - pg)^2`.
    pub t: T,
    /// `(p2 - pg)^2`.
    pub u: T,
    /// Squared Higgs mass.
    pub mh2: T,
}

impl<T: FloatLike> Mandelstam<T> {
    /// Complete the shared [`Invariants`] with `u = mh2 - s - t`, formed with
    /// compensated arithmetic ([`closing`]): in binary64 `u` is the input's to about one
    /// rounding of `u` itself, also next to `u = 0`. Momenta
    /// ([`PhaseSpacePoint::mandelstam`]) or an explicit `u` remain preferable when the
    /// input `s`, `t` are themselves rounded.
    pub fn from_invariants(invariants: &Invariants<T>) -> Self {
        Self {
            s: invariants.s.clone(),
            t: invariants.t.clone(),
            u: closing(&invariants.mh2, &invariants.s, &invariants.t),
            mh2: invariants.mh2.clone(),
        }
    }

    /// The shared `(s, t, mh2)` triple that form-factor providers key on.
    pub fn invariants(&self) -> Invariants<T> {
        Invariants {
            s: self.s.clone(),
            t: self.t.clone(),
            mh2: self.mh2.clone(),
        }
    }

    /// The point with the two incoming gluons exchanged (`t <-> u`).
    pub fn bose_swapped(&self) -> Self {
        Self {
            s: self.s.clone(),
            t: self.u.clone(),
            u: self.t.clone(),
            mh2: self.mh2.clone(),
        }
    }

    /// `(s + t + u - mh2) / s`, which vanishes for consistent input.
    pub fn closure_defect(&self) -> T {
        (self.s.clone() + &self.t + &self.u - &self.mh2) / &self.s
    }
}

impl<T: FloatLike + PartialOrd> Mandelstam<T> {
    /// Check the physical region of a `2 -> H + parton` subprocess (`g g -> H g`,
    /// `q q~ -> H g`, `q g -> H q`, ...): `s > mh2 > 0`, `t < 0`, `u < 0`.
    ///
    /// The boundaries are excluded because the amplitude is singular there (soft and
    /// collinear limits). Non-finite numbers (NaN and infinities) are rejected first.
    pub fn check_physical(&self) -> Result<()> {
        let zero = self.s.zero();
        for (name, value) in [
            ("s", &self.s),
            ("t", &self.t),
            ("u", &self.u),
            ("mh2", &self.mh2),
        ] {
            if !is_finite_value(value) {
                return Err(Error::Kinematics(format!(
                    "the invariant {name} must be finite, got {value}"
                )));
            }
        }
        if !(self.mh2 > zero) {
            return Err(Error::Kinematics(format!(
                "the squared Higgs mass must be positive, got {}",
                self.mh2
            )));
        }
        if !(self.s > self.mh2) {
            return Err(Error::Kinematics(format!(
                "a 2 -> H + parton point needs s > mh2, got s = {} and mh2 = {}",
                self.s, self.mh2
            )));
        }
        if !(self.t < zero) || !(self.u < zero) {
            return Err(Error::Kinematics(format!(
                "a 2 -> H + parton point needs t < 0 and u < 0, got t = {} and u = {} (s = {}, mh2 = {})",
                self.t, self.u, self.s, self.mh2
            )));
        }
        Ok(())
    }

    /// Check `|s + t + u - mh2| <= tolerance * s`.
    pub fn check_closure(&self, tolerance: &T) -> Result<()> {
        let defect = self.closure_defect();
        let bound = tolerance.clone();
        if !(defect <= bound) || !(defect >= -tolerance.clone()) {
            return Err(Error::Kinematics(format!(
                "s + t + u differs from mh2 by {defect} s, beyond the tolerance {tolerance}"
            )));
        }
        Ok(())
    }
}

/// Four physical momenta in MadGraph order `g g > H g`.
#[derive(Clone, Debug, PartialEq)]
pub struct PhaseSpacePoint<T> {
    /// `[p1, p2, pH, pg]`: the two incoming gluons, the outgoing Higgs boson and the
    /// outgoing gluon, each as `(E, px, py, pz)` in GeV.
    pub momenta: [[T; 4]; 4],
}

impl<T: Scalar> PhaseSpacePoint<T> {
    /// Build a point from the four momenta `(E, px, py, pz)`.
    pub fn new(p1: [T; 4], p2: [T; 4], higgs: [T; 4], gluon: [T; 4]) -> Self {
        Self {
            momenta: [p1, p2, higgs, gluon],
        }
    }

    /// Build a point from 16 numbers: `p1`, `p2`, `pH`, `pg`, four components each.
    pub fn from_slice(components: &[T]) -> Result<Self> {
        if components.len() != 16 {
            return Err(Error::InvalidInput(format!(
                "a g g > H g phase-space point needs 16 momentum components, got {}",
                components.len()
            )));
        }
        let row = |i: usize| -> [T; 4] { std::array::from_fn(|k| components[4 * i + k].clone()) };
        Ok(Self {
            momenta: [row(0), row(1), row(2), row(3)],
        })
    }

    /// First incoming gluon.
    pub fn p1(&self) -> &[T; 4] {
        &self.momenta[0]
    }

    /// Second incoming gluon.
    pub fn p2(&self) -> &[T; 4] {
        &self.momenta[1]
    }

    /// Outgoing Higgs boson.
    pub fn higgs(&self) -> &[T; 4] {
        &self.momenta[2]
    }

    /// Outgoing gluon.
    pub fn gluon(&self) -> &[T; 4] {
        &self.momenta[3]
    }

    /// The point with the two incoming gluons exchanged.
    pub fn bose_swapped(&self) -> Self {
        Self {
            momenta: [
                self.momenta[1].clone(),
                self.momenta[0].clone(),
                self.momenta[2].clone(),
                self.momenta[3].clone(),
            ],
        }
    }

    /// Invariants with each massless product evaluated by [`massless_product`]:
    /// `s = 2 p1.p2`, `t = -2 p1.pg`, `u = -2 p2.pg`, and `mh2` as supplied (the old code
    /// also took the Higgs mass from the parameters, not from the momenta).
    pub fn mandelstam(&self, mh2: &T) -> Result<Mandelstam<T>> {
        Ok(Mandelstam {
            s: massless_product(self.p1(), self.p2())?,
            t: -massless_product(self.p1(), self.gluon())?,
            u: -massless_product(self.p2(), self.gluon())?,
            mh2: mh2.clone(),
        })
    }

    /// The squared invariant mass of the Higgs momentum.
    pub fn higgs_mass_squared(&self) -> T {
        minkowski_dot(self.higgs(), self.higgs())
    }

    /// Check that the point is a physical `g g -> H g` configuration.
    ///
    /// With `s = (p1 + p2)^2` from the components, the checks are: finite components and
    /// positive energies; `|p_i^2| <= tolerance * s` for the three gluons;
    /// `|pH^2 - mh2| <= tolerance * s`; `|p1 + p2 - pH - pg| <= tolerance * sqrt(s)` in
    /// every component; and `s > mh2`.
    pub fn validate(&self, mh2: &T, tolerance: &T) -> Result<()> {
        const NAMES: [&str; 4] = ["p1", "p2", "pH", "pg"];
        let zero = mh2.zero();
        for (name, p) in NAMES.iter().zip(&self.momenta) {
            if p.iter().any(|x| !x.is_finite()) {
                return Err(Error::Kinematics(format!(
                    "{name} has a non-finite component"
                )));
            }
            if !(p[0] > zero) {
                return Err(Error::Kinematics(format!(
                    "{name} must have positive energy, got {}",
                    p[0]
                )));
            }
        }
        if !(*mh2 > zero) {
            return Err(Error::Kinematics(format!(
                "the squared Higgs mass must be positive, got {mh2}"
            )));
        }
        let total: [T; 4] =
            std::array::from_fn(|k| self.momenta[0][k].clone() + &self.momenta[1][k]);
        let s = minkowski_dot(&total, &total);
        if !(s > *mh2) {
            return Err(Error::Kinematics(format!(
                "a 2 -> H + parton point needs s > mh2, got s = {s} and mh2 = {mh2}"
            )));
        }
        let mass_bound = tolerance.clone() * &s;
        for index in [0, 1, 3] {
            let p = &self.momenta[index];
            let mass2 = minkowski_dot(p, p);
            if !(mass2.norm() <= mass_bound) {
                return Err(Error::Kinematics(format!(
                    "{} is not massless: p^2 = {mass2} GeV^2 exceeds {tolerance} s",
                    NAMES[index]
                )));
            }
        }
        let higgs_defect = self.higgs_mass_squared() - mh2;
        if !(higgs_defect.norm() <= mass_bound) {
            return Err(Error::Kinematics(format!(
                "pH^2 differs from mh2 by {higgs_defect} GeV^2, beyond {tolerance} s"
            )));
        }
        let momentum_bound = tolerance.clone() * &s.sqrt();
        for k in 0..4 {
            let defect = total[k].clone() - &self.momenta[2][k] - &self.momenta[3][k];
            if !(defect.norm() <= momentum_bound) {
                return Err(Error::Kinematics(format!(
                    "momentum is not conserved: component {k} of p1 + p2 - pH - pg is {defect} GeV"
                )));
            }
        }
        Ok(())
    }

    /// [`Self::validate`] followed by [`Self::mandelstam`] and
    /// [`Mandelstam::check_physical`].
    pub fn checked_mandelstam(&self, mh2: &T, tolerance: &T) -> Result<Mandelstam<T>> {
        self.validate(mh2, tolerance)?;
        let invariants = self.mandelstam(mh2)?;
        invariants.check_physical()?;
        Ok(invariants)
    }
}

/// Struct-of-arrays batch of phase-space points: one vector per momentum component.
#[derive(Clone, Debug, PartialEq)]
pub struct MomentumBatch<T> {
    /// `columns[particle][component][point]` with particles `p1, p2, pH, pg` and
    /// components `E, px, py, pz`.
    columns: [[Vec<T>; 4]; 4],
}

impl<T> Default for MomentumBatch<T> {
    fn default() -> Self {
        Self {
            columns: std::array::from_fn(|_| std::array::from_fn(|_| Vec::new())),
        }
    }
}

impl<T: Scalar> MomentumBatch<T> {
    /// An empty batch.
    pub fn new() -> Self {
        Self::default()
    }

    /// Build a batch from row-major data: 16 numbers per point (`p1`, `p2`, `pH`, `pg`).
    pub fn from_rows(rows: &[T]) -> Result<Self> {
        if rows.len() % 16 != 0 {
            return Err(Error::InvalidInput(format!(
                "row-major momenta need a multiple of 16 numbers, got {}",
                rows.len()
            )));
        }
        let points = rows.len() / 16;
        Ok(Self {
            columns: std::array::from_fn(|particle| {
                std::array::from_fn(|component| {
                    (0..points)
                        .map(|i| rows[16 * i + 4 * particle + component].clone())
                        .collect()
                })
            }),
        })
    }

    /// Number of points.
    pub fn len(&self) -> usize {
        self.columns[0][0].len()
    }

    /// Whether the batch holds no point.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Append one point.
    pub fn push(&mut self, point: &PhaseSpacePoint<T>) {
        for (particle, momentum) in point.momenta.iter().enumerate() {
            for (component, value) in momentum.iter().enumerate() {
                self.columns[particle][component].push(value.clone());
            }
        }
    }

    /// Point `index`.
    ///
    /// # Panics
    /// Panics if `index` is out of range.
    pub fn get(&self, index: usize) -> PhaseSpacePoint<T> {
        PhaseSpacePoint {
            momenta: std::array::from_fn(|particle| {
                std::array::from_fn(|component| self.columns[particle][component][index].clone())
            }),
        }
    }

    /// The values of one momentum component over the batch (`particle` in `0..4` for
    /// `p1, p2, pH, pg`; `component` in `0..4` for `E, px, py, pz`).
    ///
    /// # Panics
    /// Panics if an index is out of range.
    pub fn column(&self, particle: usize, component: usize) -> &[T] {
        &self.columns[particle][component]
    }

    /// Validate every point and return its invariants
    /// ([`PhaseSpacePoint::checked_mandelstam`]); the error names the first offending
    /// point.
    pub fn mandelstam(&self, mh2: &T, tolerance: &T) -> Result<KinematicsBatch<T>> {
        let mut batch = KinematicsBatch::with_capacity(mh2.clone(), self.len());
        for index in 0..self.len() {
            let invariants = self
                .get(index)
                .checked_mandelstam(mh2, tolerance)
                .map_err(|error| at_point(index, error))?;
            batch.s.push(invariants.s);
            batch.t.push(invariants.t);
            batch.u.push(invariants.u);
        }
        Ok(batch)
    }
}

/// Struct-of-arrays batch of invariants at one Higgs mass: what form-factor providers and
/// the matrix-element assembly consume.
#[derive(Clone, Debug, PartialEq)]
pub struct KinematicsBatch<T> {
    /// `s` of every point.
    pub s: Vec<T>,
    /// `t` of every point.
    pub t: Vec<T>,
    /// `u` of every point.
    pub u: Vec<T>,
    /// Squared Higgs mass, common to the batch.
    pub mh2: T,
}

impl<T: FloatLike> KinematicsBatch<T> {
    /// An empty batch at the given squared Higgs mass.
    pub fn new(mh2: T) -> Self {
        Self::with_capacity(mh2, 0)
    }

    /// An empty batch with room for `capacity` points.
    pub fn with_capacity(mh2: T, capacity: usize) -> Self {
        Self {
            s: Vec::with_capacity(capacity),
            t: Vec::with_capacity(capacity),
            u: Vec::with_capacity(capacity),
            mh2,
        }
    }

    /// Build a batch from `s` and `t` values, with `u = mh2 - s - t` formed with
    /// compensated arithmetic ([`closing`]: in binary64 to about one rounding of `u`, also
    /// in the collinear limit `u -> 0`, where the plain subtraction loses every digit). The
    /// remaining rounding of `u` is propagated to the error estimates of the evaluation
    /// ([`reconstruction_uncertainty`]).
    pub fn from_s_t(s: Vec<T>, t: Vec<T>, mh2: T) -> Result<Self> {
        if s.len() != t.len() {
            return Err(Error::InvalidInput(format!(
                "s and t must have the same length, got {} and {}",
                s.len(),
                t.len()
            )));
        }
        let u = s.iter().zip(&t).map(|(s, t)| closing(&mh2, s, t)).collect();
        Ok(Self { s, t, u, mh2 })
    }

    /// Build a batch from explicit `s`, `t` and `u` values.
    pub fn from_s_t_u(s: Vec<T>, t: Vec<T>, u: Vec<T>, mh2: T) -> Result<Self> {
        if s.len() != t.len() || s.len() != u.len() {
            return Err(Error::InvalidInput(format!(
                "s, t and u must have the same length, got {}, {} and {}",
                s.len(),
                t.len(),
                u.len()
            )));
        }
        Ok(Self { s, t, u, mh2 })
    }

    /// Number of points.
    pub fn len(&self) -> usize {
        self.s.len()
    }

    /// Whether the batch holds no point.
    pub fn is_empty(&self) -> bool {
        self.s.is_empty()
    }

    /// Append one point; its Higgs mass must be the one of the batch.
    pub fn push(&mut self, point: &Mandelstam<T>) -> Result<()> {
        if point.mh2 != self.mh2 {
            return Err(Error::InvalidInput(format!(
                "a batch holds one Higgs mass: mh2 = {} cannot join mh2 = {}",
                point.mh2, self.mh2
            )));
        }
        self.s.push(point.s.clone());
        self.t.push(point.t.clone());
        self.u.push(point.u.clone());
        Ok(())
    }

    /// Point `index`.
    ///
    /// # Panics
    /// Panics if `index` is out of range.
    pub fn get(&self, index: usize) -> Mandelstam<T> {
        Mandelstam {
            s: self.s[index].clone(),
            t: self.t[index].clone(),
            u: self.u[index].clone(),
            mh2: self.mh2.clone(),
        }
    }

    /// The shared `(s, t, mh2)` triple of point `index`.
    ///
    /// # Panics
    /// Panics if `index` is out of range.
    pub fn invariants(&self, index: usize) -> Invariants<T> {
        Invariants {
            s: self.s[index].clone(),
            t: self.t[index].clone(),
            mh2: self.mh2.clone(),
        }
    }

    /// The points at the given indices, in that order (indices may repeat).
    ///
    /// # Panics
    /// Panics if an index is out of range.
    pub fn select(&self, indices: &[usize]) -> Self {
        Self {
            s: indices.iter().map(|&i| self.s[i].clone()).collect(),
            t: indices.iter().map(|&i| self.t[i].clone()).collect(),
            u: indices.iter().map(|&i| self.u[i].clone()).collect(),
            mh2: self.mh2.clone(),
        }
    }

    /// [`reconstruction_uncertainty`] of every point, with the exact squared Higgs mass
    /// `exact` of the parameters as a double-double; `None` when no point's `u` is a
    /// reconstruction (no uncertainty to propagate).
    pub fn reconstruction_uncertainties(&self, exact: (f64, f64, f64)) -> Option<Vec<f64>>
    where
        T: Into<f64> + Copy,
    {
        let relative: Vec<f64> = (0..self.len())
            .map(|i| {
                reconstruction_uncertainty(
                    self.s[i].into(),
                    self.t[i].into(),
                    self.u[i].into(),
                    self.mh2.into(),
                    exact,
                )
            })
            .collect();
        relative.iter().any(|&r| r > 0.0).then_some(relative)
    }

    /// The batch with every `s` replaced by `mh2 - t - u`, so that `s + t + u = mh2` holds
    /// to the rounding of that sum; borrowed when no `s` changes.
    ///
    /// In the physical region `mh2 - t - u` is a sum of three positive numbers, accurate to
    /// rounding, while `mh2 - s - t` or `s + t + u` cancel in the collinear limits and at
    /// high energy. This is the point that [`crate::matrix_element::MatrixElement`] hands to
    /// every form-factor provider and evaluates the assembly at: `(mh2, t, u)`, with `s`
    /// only checked against it.
    ///
    /// # Panics
    /// Panics if the `t` or `u` column is shorter than the `s` column.
    pub fn closed(&self) -> std::borrow::Cow<'_, Self> {
        let closed = |i: usize| self.mh2.clone() - &self.t[i] - &self.u[i];
        match (0..self.len()).position(|i| self.s[i] != closed(i)) {
            None => std::borrow::Cow::Borrowed(self),
            Some(first) => {
                let mut copy = self.clone();
                for (i, s) in copy.s.iter_mut().enumerate().skip(first) {
                    *s = closed(i);
                }
                std::borrow::Cow::Owned(copy)
            }
        }
    }
}

impl<T: FloatLike + PartialOrd> KinematicsBatch<T> {
    /// [`Mandelstam::check_physical`] on every point; the error names the first offending
    /// point.
    pub fn check_physical(&self) -> Result<()> {
        if self.t.len() != self.s.len() || self.u.len() != self.s.len() {
            return Err(Error::InvalidInput(format!(
                "the s, t and u columns have different lengths: {}, {} and {}",
                self.s.len(),
                self.t.len(),
                self.u.len()
            )));
        }
        for index in 0..self.len() {
            self.get(index)
                .check_physical()
                .map_err(|error| at_point(index, error))?;
        }
        Ok(())
    }

    /// [`Mandelstam::check_closure`] on every point: `|s + t + u - mh2| <= tolerance * s`;
    /// the error names the first offending point.
    pub fn check_closure(&self, tolerance: &T) -> Result<()> {
        for index in 0..self.len() {
            self.get(index)
                .check_closure(tolerance)
                .map_err(|error| at_point(index, error))?;
        }
        Ok(())
    }
}

/// Prefix the message of an error with `prefix` and `": "`, keeping its variant. Errors
/// without a message of their own (RustFlow and I/O errors) are returned unchanged.
///
/// This is the one helper behind every `"point i: "` and `"<contribution> at point i: "`
/// of the crate ([`at_point`], the failures of [`crate::matrix_element`]).
pub(crate) fn prefix_error(error: Error, prefix: impl std::fmt::Display) -> Error {
    match error {
        Error::InvalidInput(m) => Error::InvalidInput(format!("{prefix}: {m}")),
        Error::Kinematics(m) => Error::Kinematics(format!("{prefix}: {m}")),
        Error::Cache(m) => Error::Cache(format!("{prefix}: {m}")),
        Error::Accuracy(m) => Error::Accuracy(format!("{prefix}: {m}")),
        Error::Unsupported(m) => Error::Unsupported(format!("{prefix}: {m}")),
        other => other,
    }
}

/// Prefix an error with the index of the point it belongs to (`"point {index}: "`).
pub(crate) fn at_point(index: usize, error: Error) -> Error {
    prefix_error(error, format_args!("point {index}"))
}

/// Remove a leading `"point {index}: "` that [`at_point`] (or a provider doing the same)
/// put in front of the message; other errors are returned unchanged.
pub(crate) fn strip_point_prefix(index: usize, error: Error) -> Error {
    let prefix = format!("point {index}: ");
    let strip = |m: String| match m.strip_prefix(&prefix) {
        Some(rest) => rest.to_owned(),
        None => m,
    };
    match error {
        Error::InvalidInput(m) => Error::InvalidInput(strip(m)),
        Error::Kinematics(m) => Error::Kinematics(strip(m)),
        Error::Cache(m) => Error::Cache(strip(m)),
        Error::Accuracy(m) => Error::Accuracy(strip(m)),
        Error::Unsupported(m) => Error::Unsupported(strip(m)),
        other => other,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use symbolica::domains::float::{DoubleFloat, Float};

    /// The check_sa point of the old plugin, printed digits.
    fn check_sa() -> PhaseSpacePoint<f64> {
        PhaseSpacePoint::new(
            [500.0, 0.0, 0.0, 500.0],
            [500.0, 0.0, 0.0, -500.0],
            [507.8238, 109.1886, 437.8703, -196.4304],
            [492.1762, -109.1886, -437.8703, 196.4304],
        )
    }

    #[test]
    fn check_sa_point_reproduces_the_old_invariants_to_printed_digits() {
        let point = check_sa();
        let mh2 = 125.09_f64 * 125.09;
        point.validate(&mh2, &DEFAULT_TOLERANCE).unwrap();
        let k = point.checked_mandelstam(&mh2, &DEFAULT_TOLERANCE).unwrap();
        assert_eq!(k.s, 1.0e6);
        // The momenta are printed with seven digits.
        let t_ref = -2.95745822106593405e+05;
        assert!((k.t / t_ref - 1.0).abs() < 2e-7, "t = {}", k.t);
        assert!(k.closure_defect().abs() < 2e-7);
    }

    #[test]
    fn massless_products_survive_the_collinear_limit() {
        // Gluon emitted at angle theta from p1, with theta so small that 1 - cos(theta)
        // is below binary64 resolution of 1.
        let (e1, eg) = (750.0_f64, 3.0_f64);
        for theta in [1e-3_f64, 1e-6, 1e-9, 1e-11] {
            let p1 = [e1, 0.0, 0.0, e1];
            let pg = [eg, eg * theta.sin(), 0.0, eg * theta.cos()];
            let stable = massless_product(&p1, &pg).unwrap();
            // Reference from double-double arithmetic on the same inputs' angle.
            let th = DoubleFloat::from(theta);
            let half = th.clone() / &th.from_usize(2);
            let reference = (DoubleFloat::from(4.0 * e1 * eg) * &half.sin() * &half.sin()).to_f64();
            assert!(
                (stable / reference - 1.0).abs() < 1e-13,
                "theta = {theta}: {stable} vs {reference}"
            );
            let naive = 2.0 * minkowski_dot(&p1, &pg);
            if theta < 1e-8 {
                assert!(
                    (naive / reference - 1.0).abs() > 1e-3,
                    "naive unexpectedly accurate"
                );
            }
        }
        assert!(massless_product(&[0.0; 4], &[1.0, 0.0, 0.0, 1.0]).is_err());
    }

    #[test]
    fn physical_region_and_on_shell_checks_report_clear_errors() {
        let mh2 = 125.09_f64 * 125.09;
        let good = Mandelstam {
            s: 1.0e6,
            t: -3.0e5,
            u: mh2 - 1.0e6 + 3.0e5,
            mh2,
        };
        good.check_physical().unwrap();
        good.check_closure(&1e-12).unwrap();
        assert_eq!(Mandelstam::from_invariants(&good.invariants()), good);
        assert_eq!(good.bose_swapped().bose_swapped(), good);

        let below_threshold = Mandelstam {
            s: 0.5 * mh2,
            ..good.clone()
        };
        assert!(
            matches!(below_threshold.check_physical(), Err(Error::Kinematics(m)) if m.contains("s > mh2"))
        );
        let positive_t = Mandelstam {
            t: 1.0,
            ..good.clone()
        };
        assert!(
            matches!(positive_t.check_physical(), Err(Error::Kinematics(m)) if m.contains("t < 0"))
        );
        let nan = Mandelstam {
            u: f64::NAN,
            ..good.clone()
        };
        assert!(nan.check_physical().is_err());
        // Infinities used to pass the comparisons (verifier defect): s = +inf, t = -inf.
        for infinite in [
            Mandelstam {
                s: f64::INFINITY,
                ..good.clone()
            },
            Mandelstam {
                t: f64::NEG_INFINITY,
                ..good.clone()
            },
            Mandelstam {
                mh2: f64::INFINITY,
                ..good.clone()
            },
        ] {
            assert!(
                matches!(infinite.check_physical(), Err(Error::Kinematics(m)) if m.contains("finite")),
                "{infinite:?}"
            );
        }
        // Exact rationals are always finite.
        let r = |n: i64, d: i64| symbolica::domains::rational::Rational::from((n, d));
        Mandelstam {
            s: r(10, 1),
            t: r(-3, 1),
            u: r(-4, 1),
            mh2: r(3, 1),
        }
        .check_physical()
        .unwrap();
        let open = Mandelstam {
            u: good.u * 1.01,
            ..good.clone()
        };
        assert!(open.check_closure(&1e-6).is_err());

        let mut point = check_sa();
        point.momenta[3][1] += 1.0;
        assert!(
            matches!(point.validate(&mh2, &DEFAULT_TOLERANCE), Err(Error::Kinematics(m)) if m.contains("pg is not massless"))
        );
        let mut point = check_sa();
        point.momenta[2][0] += 1.0;
        assert!(
            matches!(point.validate(&mh2, &DEFAULT_TOLERANCE), Err(Error::Kinematics(m)) if m.contains("pH^2"))
        );
        let mut point = check_sa();
        point.momenta.swap(2, 3);
        assert!(point.validate(&mh2, &DEFAULT_TOLERANCE).is_err());
        assert!(PhaseSpacePoint::<f64>::from_slice(&[0.0; 15]).is_err());
    }

    #[test]
    fn batches_round_trip_and_name_the_offending_point() {
        let mh2 = 125.09_f64 * 125.09;
        let point = check_sa();
        let rows: Vec<f64> = (0..3)
            .flat_map(|_| point.momenta.iter().flatten().copied().collect::<Vec<_>>())
            .collect();
        let mut batch = MomentumBatch::from_rows(&rows).unwrap();
        assert_eq!(batch.len(), 3);
        assert_eq!(batch.get(1), point);
        assert_eq!(batch.column(3, 0), &[492.1762; 3]);
        let invariants = batch.mandelstam(&mh2, &DEFAULT_TOLERANCE).unwrap();
        assert_eq!(invariants.len(), 3);
        assert_eq!(invariants.get(2), point.mandelstam(&mh2).unwrap());
        assert_eq!(invariants.invariants(0).mh2, mh2);
        invariants.check_physical().unwrap();

        let mut broken = point.clone();
        broken.momenta[0][0] = -500.0;
        batch.push(&broken);
        let error = batch.mandelstam(&mh2, &DEFAULT_TOLERANCE).unwrap_err();
        assert!(error.to_string().contains("point 3"), "{error}");
        assert!(MomentumBatch::<f64>::from_rows(&[0.0; 17]).is_err());

        let from_st = KinematicsBatch::from_s_t(vec![1.0e6], vec![-3.0e5], mh2).unwrap();
        assert_eq!(from_st.u[0], mh2 - 1.0e6 + 3.0e5);
        assert!(KinematicsBatch::from_s_t(vec![1.0e6], vec![], mh2).is_err());
        let mut explicit =
            KinematicsBatch::from_s_t_u(vec![1.0e6], vec![-3.0e5], vec![-2.0], mh2).unwrap();
        assert!(
            explicit
                .push(&Mandelstam {
                    s: 1.0,
                    t: -1.0,
                    u: -1.0,
                    mh2: 1.0
                })
                .is_err()
        );
        explicit.t[0] = 5.0;
        assert!(
            explicit
                .check_physical()
                .unwrap_err()
                .to_string()
                .contains("point 0")
        );

        // Closure over a batch names the point; selection keeps the order.
        let mut batch =
            KinematicsBatch::from_s_t(vec![1.0e6, 2.0e6, 3.0e6], vec![-3.0e5; 3], mh2).unwrap();
        batch.check_closure(&1e-12).unwrap();
        batch.u[2] *= 1.5;
        assert!(
            batch
                .check_closure(&1e-6)
                .unwrap_err()
                .to_string()
                .contains("point 2")
        );
        let picked = batch.select(&[2, 0]);
        assert_eq!(picked.len(), 2);
        assert_eq!(picked.get(0), batch.get(2));
        assert_eq!(picked.get(1), batch.get(0));
    }

    #[test]
    fn closed_batches_keep_t_u_and_mh2_and_borrow_when_nothing_changes() {
        let mh2 = 125.09_f64 * 125.09;
        // s = rs^2 with t, u from the transverse split: closed to rounding only.
        let (t, u) = (-3.0e5_f64, -6.0e5_f64);
        let exact = mh2 - t - u;
        let shifted = exact * (1.0 + 5e-7);
        let batch =
            KinematicsBatch::from_s_t_u(vec![exact, shifted], vec![t, t], vec![u, u], mh2).unwrap();
        let closed = batch.closed();
        assert!(matches!(closed, std::borrow::Cow::Owned(_)));
        assert_eq!(closed.s, vec![exact, exact]);
        assert_eq!(
            (&closed.t, &closed.u, closed.mh2),
            (&batch.t, &batch.u, mh2)
        );
        // An already closed batch is not copied.
        let again = closed.closed();
        assert!(matches!(again, std::borrow::Cow::Borrowed(_)));
        assert!(matches!(
            KinematicsBatch::<f64>::new(mh2).closed(),
            std::borrow::Cow::Borrowed(_)
        ));
    }

    #[test]
    fn error_prefixes_keep_the_variant_and_can_be_removed() {
        let prefixed = at_point(3, Error::Cache("no boundary".into()));
        assert!(matches!(&prefixed, Error::Cache(m) if m == "point 3: no boundary"));
        let named = prefix_error(Error::Unsupported("x".into()), "EwW at point 7");
        assert!(matches!(&named, Error::Unsupported(m) if m == "EwW at point 7: x"));
        // Every message variant is prefixed; I/O errors are left alone.
        for error in [
            Error::InvalidInput("m".into()),
            Error::Kinematics("m".into()),
            Error::Accuracy("m".into()),
        ] {
            assert!(at_point(0, error).to_string().ends_with("point 0: m"));
        }
        let io = at_point(1, Error::Io(std::io::Error::other("disk")));
        assert!(matches!(&io, Error::Io(e) if e.to_string() == "disk"));
        // Only the given index is stripped, and only at the start.
        let stripped = strip_point_prefix(0, Error::Accuracy("point 0: failed".into()));
        assert!(matches!(&stripped, Error::Accuracy(m) if m == "failed"));
        let kept = strip_point_prefix(0, Error::Accuracy("point 1: failed".into()));
        assert!(matches!(&kept, Error::Accuracy(m) if m == "point 1: failed"));
    }

    #[test]
    fn invariants_are_available_at_higher_precision() {
        let bits = 200;
        let f = |x: f64| Float::with_val(bits, x);
        let point = PhaseSpacePoint::new(
            [f(500.0), f(0.0), f(0.0), f(500.0)],
            [f(500.0), f(0.0), f(0.0), f(-500.0)],
            [f(507.8238), f(109.1886), f(437.8703), f(-196.4304)],
            [f(492.1762), f(-109.1886), f(-437.8703), f(196.4304)],
        );
        let mh2 = f(125.09) * &f(125.09);
        let high = point.mandelstam(&mh2).unwrap();
        let low = check_sa().mandelstam(&(125.09_f64 * 125.09)).unwrap();
        assert!((high.t.to_f64() / low.t - 1.0).abs() < 1e-14);
        assert!((high.u.to_f64() / low.u - 1.0).abs() < 1e-14);

        let d = |x: f64| DoubleFloat::from(x);
        let k = Mandelstam {
            s: d(1.0e6),
            t: d(-2.95745822106593405e+05),
            u: d(125.09 * 125.09) - &d(1.0e6) + &d(2.95745822106593405e+05),
            mh2: d(125.09 * 125.09),
        };
        k.check_physical().unwrap();
        assert!(k.closure_defect().to_f64().abs() < 1e-30);
    }

    /// The completion of `u` from `s` and `t` (CLOSEOUT-FIX2): exact up to the returned
    /// bound, about half a unit in the last place of `u`, also next to `u = 0`, where the
    /// plain `mh2 - s - t` loses every digit; and recognised as a completion afterwards.
    #[test]
    fn completed_u_is_exact_to_its_rounding_and_recognised() {
        use symbolica::domains::rational::Rational;
        let exact = |x: f64| Rational::try_from(x).unwrap();
        let mh2 = 125.09_f64 * 125.09;
        let decimal = crate::params::decimal("125.09").unwrap();
        let decimal = &decimal * &decimal;
        let high = decimal.to_f64();
        let low = (&decimal - &exact(high)).to_f64();
        let low_error = 4.0 * f64::EPSILON * low.abs();
        let mut plain_worst = 0.0f64;
        for (s, target) in [
            (1.0e6, -1.0),
            (1.0e6, -0.50000000003),
            (1.0e6, -1.0e-6),
            (1.0e6, -3.0e5),
            (1.0e8, -1.0e-3),
            (2.5e5, -2.0e5),
            (1.69e4, -626.2459499999995),
        ] {
            let t = mh2 - s - target;
            // binary64 Higgs mass: the batch's
            let (u, bound) = closing_invariant(mh2, 0.0, 0.0, s, t);
            let truth = &(&exact(mh2) - &exact(s)) - &exact(t);
            let error = (&exact(u) - &truth).abs().to_f64();
            assert!(error <= bound, "s = {s}, t = {t}: error {error:e} > bound {bound:e}");
            assert!(bound <= f64::EPSILON * u.abs(), "s = {s}, t = {t}: bound {bound:e}");
            assert_eq!(closing(&mh2, &s, &t), u);
            let batch = KinematicsBatch::from_s_t(vec![s], vec![t], mh2).unwrap();
            assert_eq!(batch.u[0], u);
            let relative = reconstruction_uncertainty(s, t, u, mh2, (high, low, low_error));
            assert!(relative > 0.0 || error == 0.0, "s = {s}, t = {t}");
            assert!(relative <= f64::EPSILON);
            // a u given with the point is exact: nothing to propagate
            let other = u * (1.0 + 4.0 * f64::EPSILON);
            assert_eq!(reconstruction_uncertainty(s, t, other, mh2, (high, low, low_error)), 0.0);
            let plain = mh2 - s - t;
            plain_worst = plain_worst.max((&exact(plain) - &truth).abs().to_f64() / truth.abs().to_f64());
            // the exact squared Higgs mass as a double-double
            let (u, bound) = closing_invariant(high, low, low_error, s, t);
            let truth = &(&decimal - &exact(s)) - &exact(t);
            let error = (&exact(u) - &truth).abs().to_f64();
            assert!(error <= bound, "s = {s}, t = {t}: error {error:e} > bound {bound:e}");
            assert!(bound <= f64::EPSILON * u.abs(), "s = {s}, t = {t}: bound {bound:e}");
            assert!(reconstruction_uncertainty(s, t, u, mh2, (high, low, low_error)) > 0.0 || error == 0.0);
        }
        // the plain subtraction rounds mh2 - s to the units of s: about 1e-10 of u = -1
        assert!(plain_worst > 1e-12, "{plain_worst:e}");
        // exact for rationals
        let r = |n: i64, d: i64| Rational::from((n, d));
        assert_eq!(closing(&r(7, 2), &r(37, 3), &r(-11, 5)), &(&r(7, 2) - &r(37, 3)) - &r(-11, 5));
    }
}
