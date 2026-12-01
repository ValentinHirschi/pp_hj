//! The four tensor structures of `g g -> H g`, their helicity amplitudes and their
//! polarisation-summed Gram matrix.
//!
//! # Tensor structures
//!
//! Every contribution to the amplitude is `f^{abc}` times
//! `sum_i C_i T_i^{mu1 mu2 mu3}`, with `T1..T4` the Lorentz structures
//! `gggHTensStruc1..4` of the old `higgsew` UFO model. The vertex gluons 1, 2, 3 are the
//! first incoming gluon, the second incoming gluon and the outgoing gluon. With `P_i` the
//! momentum of vertex gluon `i` and `p_ij = P_i.P_j`:
//!
//! ```text
//! T1 = -[p12 g^{12} - P2^{mu1} P1^{mu2}] [p23 P1^{mu3} - p13 P2^{mu3}] / p23
//! T2 = +[p13 P2^{mu1} - p12 P3^{mu1}] [p23 g^{23} - P3^{mu2} P2^{mu3}] / p13
//! T3 = +[p23 P1^{mu2} - p12 P3^{mu2}] [p13 g^{13} - P3^{mu1} P1^{mu3}] / p23
//! T4 = g^{13} (p23 P1^{mu2} - p12 P3^{mu2}) - g^{12} (p23 P1^{mu3} - p13 P2^{mu3})
//!    - g^{23} (p13 P2^{mu1} - p12 P3^{mu1}) + P2^{mu1} P3^{mu2} P1^{mu3} - P3^{mu1} P1^{mu2} P2^{mu3}
//! ```
//!
//! # Momentum convention
//!
//! The `P_i` follow the UFO convention as FeynKIT implements it: all momenta flow into the
//! vertex, so in terms of the physical momenta
//!
//! ```text
//! P1 = p1,   P2 = p2,   P3 = -pg,   p12 = s/2,   p13 = t/2,   p23 = u/2 .
//! ```
//!
//! All four structures are odd under `P_i -> -P_i`. MadGraph's ALOHA routines, which the
//! old plugin used, read `P_i` from the HELAS wavefunctions, and the plugin's HELAS
//! templates store `-p` for incoming and `+p` for outgoing particles. This implies that
//! the old code's contractions are `-1` times the ones defined here, for all four
//! structures at once (an inference from those templates; no per-helicity number of the
//! old code exists to confirm it). A global sign or phase drops out of every squared
//! matrix element and interference.
//!
//! # Helicity amplitudes
//!
//! For physical helicities `(l1, l2, l4)` of the two incoming gluons and the outgoing
//! gluon ([`HelicityConfiguration`]),
//!
//! ```text
//! S_i(l1, l2, l4) = T_i^{mu1 mu2 mu3} eps_mu1(p1, l1) eps_mu2(p2, l2) eps*_mu3(pg, l4)
//! ```
//!
//! with FeynKIT's explicit polarisation vectors
//! (`feynkit_kinematics::FourMomentum::wavefunction`, `Epsilon` for the incoming and
//! `EpsilonBar` for the outgoing gluon), which are the HELAS/MadGraph ones:
//! `eps(p, +-) = (-+ e1 - i e2) / sqrt(2)` with
//! `e1 = (0, px pz, py pz, -pT^2) / (pT |p|)` and `e2 = (0, -py, px, 0) / pT`, and
//! `e1 = x`, `e2 = sign(pz) y` on the beam axis. The colour-stripped helicity amplitude of
//! a contribution with coefficients `C_i` is `A = sum_i C_i S_i`, the full amplitude is
//! `f^{abc} A`, and no further factor of `i` is included.
//!
//! # Helicity structure
//!
//! With `N^2 = s t u / 8` and a phase `phi` that depends on the configuration and on the
//! frame, the contractions are `S_i = phi N w_i` with real weights that depend on the
//! helicities only through four classes ([`HelicityClass`], [`helicity_weights`]):
//!
//! ```text
//! l1 = l2 = l4    (+++, ---):  w = (s/u,   0,    0,   0)
//! l1 = l2 = -l4   (++-, --+):  w = (s/u, -u/t,  t/u,  2)
//! l1 = l4 = -l2   (+-+, -+-):  w = ( 0,   u/t,   0,   0)
//! l2 = l4 = -l1   (-++, +--):  w = ( 0,    0,   t/u,  0)
//! ```
//!
//! so `|A|^2 = N^2 |sum_i w_i C_i|^2` needs only invariants, and the polarisation sum is
//! `G_ij = sum_hel S_i conj(S_j) = (s t u / 4) sum_class w_i w_j` ([`gram_matrix`]).
//!
//! In a frame with `p1` along `+z` and `p2` along `-z` (the partonic centre-of-mass frame
//! or any boost of it along the beam axis) and with `az` the azimuth of the outgoing gluon,
//! the phase is explicit:
//!
//! ```text
//! S_i(l1, l2, l4) = sigma exp(i (l1 - l2) az) sqrt(s t u / 8) w_i ,
//! sigma = l4 if l1 = l2 = -l4, and sigma = l1 otherwise.
//! ```
//!
//! In other frames it follows from the polarisation vectors. Their on-axis branch is taken
//! only for a transverse momentum that is exactly zero: a beam momentum with a
//! rounding-level transverse component selects a rotated basis, which changes the phases
//! of the amplitudes but not their moduli.
//!
//! Three classes pick out a single coefficient. The second one, `l1 = l2 = -l4`, is the
//! amplitude that vanishes like `mh2^2 / s^2` at high energy; in this tensor basis it
//! arises from a cancellation between its four terms, so its relative rounding error in
//! binary64 is about `1e-16 (s / mh2)^2`, while its contribution to the helicity sum is
//! suppressed by `(mh2 / s)^4`.
//!
//! [`helicity_amplitudes_explicit`] contracts all four structures with the polarisation
//! vectors. A structure whose weight is zero then comes out as rounding noise of the size
//! it has in the other classes, which swamps the amplitudes of suppressed classes near
//! the collinear limits (where `t/u` or `u/t` is large). [`helicity_amplitudes`], the
//! production route, contracts only the structure that carries the class (`S1`, `S1`,
//! `S2`, `S3` in the order above) and obtains the others from the exact ratios of the
//! weights, so that vanishing structures are exactly zero and every amplitude is accurate
//! relative to itself.
//!
//! Parity gives `S_i(-l1, -l2, -l4) = -conj(S_i(l1, l2, l4))` exactly. Exchanging the two
//! incoming gluons (momenta and helicities) maps
//! `S1 -> -(u/t) S1`, `S2 -> S3`, `S3 -> S2`, `S4 -> -S4` with `t`, `u` of the original
//! point, so Bose symmetry of `f^{abc} A` requires the coefficients to obey
//! [`bose_image`].

use feynkit_kinematics::{FourMomentum, Helicity, WavefunctionKind};
use symbolica::domains::float::{Complex, FloatLike};

use crate::kinematics::{
    Mandelstam, PhaseSpacePoint, Scalar, c_add, c_mul, c_scale, c_sub, minkowski_dot,
};
use crate::{Error, Result};

/// Physical helicities of the two incoming gluons and of the outgoing gluon, each `+1` or
/// `-1`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct HelicityConfiguration {
    l1: i8,
    l2: i8,
    l4: i8,
}

impl HelicityConfiguration {
    /// The eight configurations in MadGraph order: `---, --+, -+-, -++, +--, +-+, ++-, +++`
    /// (the outgoing gluon varies fastest); position equals [`Self::index`].
    pub const ALL: [Self; 8] = {
        let mut all = [Self {
            l1: -1,
            l2: -1,
            l4: -1,
        }; 8];
        let mut index = 0;
        while index < 8 {
            all[index] = Self {
                l1: if index & 4 != 0 { 1 } else { -1 },
                l2: if index & 2 != 0 { 1 } else { -1 },
                l4: if index & 1 != 0 { 1 } else { -1 },
            };
            index += 1;
        }
        all
    };

    /// A configuration from three helicities, each `+1` or `-1`.
    pub fn new(l1: i8, l2: i8, l4: i8) -> Result<Self> {
        // `matches!` rather than `abs()`, which overflows for `i8::MIN` with overflow checks.
        if [l1, l2, l4].iter().any(|l| !matches!(l, 1 | -1)) {
            return Err(Error::InvalidInput(format!(
                "gluon helicities must be +1 or -1, got ({l1}, {l2}, {l4})"
            )));
        }
        Ok(Self { l1, l2, l4 })
    }

    /// The configuration at position `index` of [`Self::ALL`].
    pub fn from_index(index: usize) -> Result<Self> {
        Self::ALL.get(index).copied().ok_or_else(|| {
            Error::InvalidInput(format!(
                "helicity configuration index {index} is not in 0..8"
            ))
        })
    }

    /// Helicity of the first incoming gluon.
    pub const fn l1(self) -> i8 {
        self.l1
    }

    /// Helicity of the second incoming gluon.
    pub const fn l2(self) -> i8 {
        self.l2
    }

    /// Helicity of the outgoing gluon.
    pub const fn l4(self) -> i8 {
        self.l4
    }

    /// Position in [`Self::ALL`]: `4 [l1 = +] + 2 [l2 = +] + [l4 = +]`.
    pub const fn index(self) -> usize {
        (if self.l1 > 0 { 4 } else { 0 })
            + (if self.l2 > 0 { 2 } else { 0 })
            + (if self.l4 > 0 { 1 } else { 0 })
    }

    /// All three helicities flipped.
    pub const fn parity_conjugate(self) -> Self {
        Self {
            l1: -self.l1,
            l2: -self.l2,
            l4: -self.l4,
        }
    }

    /// The helicities of the two incoming gluons exchanged.
    pub const fn bose_swapped(self) -> Self {
        Self {
            l1: self.l2,
            l2: self.l1,
            l4: self.l4,
        }
    }

    /// The class that fixes the modulus of the amplitude.
    pub const fn class(self) -> HelicityClass {
        if self.l1 == self.l2 {
            if self.l4 == self.l1 {
                HelicityClass::Equal
            } else {
                HelicityClass::OutgoingOpposite
            }
        } else if self.l4 == self.l1 {
            HelicityClass::SecondOpposite
        } else {
            HelicityClass::FirstOpposite
        }
    }
}

impl std::fmt::Display for HelicityConfiguration {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let sign = |l: i8| if l > 0 { '+' } else { '-' };
        write!(f, "{}{}{}", sign(self.l1), sign(self.l2), sign(self.l4))
    }
}

/// The four pairs of parity-conjugate helicity configurations (see the module
/// documentation). The discriminant is the position in [`helicity_weights`] and
/// [`helicity_coefficients`].
#[derive(
    Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, serde::Serialize, serde::Deserialize,
)]
pub enum HelicityClass {
    /// `l1 = l2 = l4`: `+++` and `---`.
    Equal = 0,
    /// `l1 = l2 = -l4`: `++-` and `--+`.
    OutgoingOpposite = 1,
    /// `l1 = l4 = -l2`: `+-+` and `-+-`.
    SecondOpposite = 2,
    /// `l2 = l4 = -l1`: `-++` and `+--`.
    FirstOpposite = 3,
}

impl HelicityClass {
    /// The four classes in the order of their discriminants.
    pub const ALL: [Self; 4] = [
        Self::Equal,
        Self::OutgoingOpposite,
        Self::SecondOpposite,
        Self::FirstOpposite,
    ];
}

/// The polarisation-summed Gram matrix `G_ij = sum_hel S_i conj(S_j)` of the four tensor
/// structures (equivalently `T_i . T_j` with `-g` on every gluon leg), in GeV^6:
///
/// ```text
/// G11 = s^3 t/(2u)   G12 = -s^2 u/4    G13 = s^2 t^2/(4u)   G14 = s^2 t/2
///                    G22 = s u^3/(2t)  G23 = -s t u/4       G24 = -s u^2/2
///                                      G33 = s t^3/(2u)     G34 = s t^2/2
///                                                           G44 = s t u
/// ```
pub fn gram_matrix<T: FloatLike>(k: &Mandelstam<T>) -> [[T; 4]; 4] {
    let (s, t, u) = (&k.s, &k.t, &k.u);
    let two = s.from_usize(2);
    let four = s.from_usize(4);
    let s2 = s.clone() * s;
    let t2 = t.clone() * t;
    let u2 = u.clone() * u;
    let g11 = s2.clone() * s * t / &(two.clone() * u);
    let g12 = -(s2.clone() * u) / &four;
    let g13 = s2.clone() * &t2 / &(four.clone() * u);
    let g14 = s2 * t / &two;
    let g22 = s.clone() * &u2 * u / &(two.clone() * t);
    let g23 = -(s.clone() * t * u) / &four;
    let g24 = -(s.clone() * &u2) / &two;
    let g33 = s.clone() * &t2 * t / &(two.clone() * u);
    let g34 = s.clone() * &t2 / &two;
    let g44 = s.clone() * t * u;
    [
        [g11, g12.clone(), g13.clone(), g14.clone()],
        [g12, g22, g23.clone(), g24.clone()],
        [g13, g23, g33, g34.clone()],
        [g14, g24, g34, g44],
    ]
}

/// The real weights `w[class][i]` of the module documentation:
/// `S_i = phase * sqrt(s t u / 8) * w[class][i]`.
pub fn helicity_weights<T: FloatLike>(k: &Mandelstam<T>) -> [[T; 4]; 4] {
    let zero = k.s.zero();
    let s_over_u = k.s.clone() / &k.u;
    let u_over_t = k.u.clone() / &k.t;
    let t_over_u = k.t.clone() / &k.u;
    [
        [s_over_u.clone(), zero.clone(), zero.clone(), zero.clone()],
        [
            s_over_u,
            -u_over_t.clone(),
            t_over_u.clone(),
            k.s.from_usize(2),
        ],
        [zero.clone(), u_over_t, zero.clone(), zero.clone()],
        [zero.clone(), zero.clone(), t_over_u, zero],
    ]
}

/// `s t u / 8`: the square of the common modulus of the helicity contractions. The squared
/// amplitude of one helicity configuration is this times `|H_class|^2`, with `H` from
/// [`helicity_coefficients`].
pub fn helicity_norm_squared<T: FloatLike>(k: &Mandelstam<T>) -> T {
    k.s.clone() * &k.t * &k.u / &k.s.from_usize(8)
}

/// Project tensor coefficients `C_1..C_4` on the four helicity classes:
/// `H[class] = sum_i w[class][i] C_i`, i.e.
///
/// ```text
/// H[Equal]            = (s/u) C1
/// H[OutgoingOpposite] = (s/u) C1 - (u/t) C2 + (t/u) C3 + 2 C4
/// H[SecondOpposite]   = (u/t) C2
/// H[FirstOpposite]    = (t/u) C3
/// ```
///
/// The modulus of the helicity amplitude is `sqrt(s t u / 8) |H[class]|`.
#[inline]
pub fn helicity_coefficients<T: FloatLike>(
    coefficients: &[Complex<T>; 4],
    k: &Mandelstam<T>,
) -> [Complex<T>; 4] {
    let [c1, c2, c3, c4] = coefficients;
    let equal = c_scale(c1, &(k.s.clone() / &k.u));
    let second = c_scale(c2, &(k.u.clone() / &k.t));
    let first = c_scale(c3, &(k.t.clone() / &k.u));
    let two_c4 = c_add(c4, c4);
    let outgoing = c_add(&c_add(&c_sub(&equal, &second), &first), &two_c4);
    [equal, outgoing, second, first]
}

/// Bound on the relative error of the amplitude in the helicity-summed Gram norm (the norm
/// of [`crate::matrix_element::FormFactorProvider::form_factors_estimated`]) that bounds
/// `errors[i]` on the absolute errors of the form factors `values[i]` imply: per helicity
/// class `|delta H_c| <= sum_i |w_ci| errors[i]` (weights of [`helicity_weights`]), and the
/// Euclidean norm of these over the classes divided by `sqrt(sum_c |H_c|^2)`. The factor
/// `1 + 2^-40` covers the rounding of this evaluation itself. Zero when every bound is
/// zero, infinite for a vanishing amplitude with a non-zero bound.
pub fn gram_relative_bound(values: &[Complex<f64>; 4], errors: &[f64; 4], k: &Mandelstam<f64>) -> f64 {
    if errors.iter().all(|&e| e == 0.0) {
        return 0.0;
    }
    let (mut bound, mut norm) = (0.0f64, 0.0f64);
    for class in helicity_weights(k) {
        let (mut d, mut re, mut im) = (0.0, 0.0, 0.0);
        for i in 0..4 {
            d += class[i].abs() * errors[i];
            re += class[i] * values[i].re;
            im += class[i] * values[i].im;
        }
        bound += d * d;
        norm += re * re + im * im;
    }
    let relative = (bound / norm).sqrt() * (1.0 + 2f64.powi(-40));
    if norm > 0.0 && relative.is_finite() {
        relative
    } else {
        f64::INFINITY
    }
}

/// Bounds on the absolute rounding errors of form factors returned in binary64:
/// rounding to nearest moves each component by at most `2^-53` of its binary64 value
/// (Higham, *Accuracy and Stability of Numerical Algorithms*, Thm. 2.2 and (2.5)), and by
/// at most `2^-1075` below the normal range, so `|delta F_i| <= 2^-53 |F_i| + 2^-1074`.
pub fn binary64_rounding_errors(values: &[Complex<f64>; 4]) -> [f64; 4] {
    let smallest = f64::from_bits(1);
    std::array::from_fn(|i| f64::EPSILON / 2.0 * values[i].re.hypot(values[i].im) + 2.0 * smallest)
}

/// What Bose symmetry predicts for the coefficients at `k` from the coefficients
/// `swapped` of the same contribution evaluated at `k.bose_swapped()` (`t <-> u`):
///
/// ```text
/// C1(s,t,u) = (u/t) C1(s,u,t),  C2(s,t,u) = -C3(s,u,t),  C3(s,t,u) = -C2(s,u,t),  C4(s,t,u) = C4(s,u,t) .
/// ```
///
/// A contribution is Bose symmetric iff this equals its coefficients at `k`. The relation
/// is the same for form factors, since the coupling prefactors do not depend on `t`, `u`.
pub fn bose_image<T: FloatLike>(swapped: &[Complex<T>; 4], k: &Mandelstam<T>) -> [Complex<T>; 4] {
    let [c1, c2, c3, c4] = swapped;
    let minus = |c: &Complex<T>| Complex::new(-c.re.clone(), -c.im.clone());
    [
        c_scale(c1, &(k.u.clone() / &k.t)),
        minus(c3),
        minus(c2),
        c4.clone(),
    ]
}

/// The Lorentz products that the contractions of `T1..T4` with three vectors `e1, e2, e3`
/// depend on. `P1, P2, P3` are the vertex momenta of the module documentation.
#[derive(Clone, Debug, PartialEq)]
pub struct LorentzProducts<T: FloatLike> {
    /// `e1.P2`.
    pub e1p2: Complex<T>,
    /// `e1.P3`.
    pub e1p3: Complex<T>,
    /// `e2.P1`.
    pub e2p1: Complex<T>,
    /// `e2.P3`.
    pub e2p3: Complex<T>,
    /// `e3.P1`.
    pub e3p1: Complex<T>,
    /// `e3.P2`.
    pub e3p2: Complex<T>,
    /// `e1.e2` (bilinear, no complex conjugation).
    pub e1e2: Complex<T>,
    /// `e1.e3`.
    pub e1e3: Complex<T>,
    /// `e2.e3`.
    pub e2e3: Complex<T>,
}

/// The contractions `T_i^{mu1 mu2 mu3} e1_mu1 e2_mu2 e3_mu3` in closed form:
///
/// ```text
/// S1 = -(p12 e1.e2 - e1.P2 e2.P1) (p23 e3.P1 - p13 e3.P2) / p23
/// S2 =  (p13 e1.P2 - p12 e1.P3) (p23 e2.e3 - e2.P3 e3.P2) / p13
/// S3 =  (p23 e2.P1 - p12 e2.P3) (p13 e1.e3 - e1.P3 e3.P1) / p23
/// S4 =  e1.e3 (p23 e2.P1 - p12 e2.P3) - e1.e2 (p23 e3.P1 - p13 e3.P2)
///     - e2.e3 (p13 e1.P2 - p12 e1.P3) + e1.P2 e2.P3 e3.P1 - e1.P3 e2.P1 e3.P2
/// ```
///
/// This is an algebraic identity for arbitrary vectors (no transversality or on-shell
/// condition is used); `p12, p13, p23` are the products `P_i.P_j`.
#[inline]
pub fn contract_structures<T: FloatLike>(
    p12: &T,
    p13: &T,
    p23: &T,
    d: &LorentzProducts<T>,
) -> [Complex<T>; 4] {
    let a = c_sub(&c_scale(&d.e1e2, p12), &c_mul(&d.e1p2, &d.e2p1));
    let b = c_sub(&c_scale(&d.e3p1, p23), &c_scale(&d.e3p2, p13));
    let c = c_sub(&c_scale(&d.e1p2, p13), &c_scale(&d.e1p3, p12));
    let dd = c_sub(&c_scale(&d.e2e3, p23), &c_mul(&d.e2p3, &d.e3p2));
    let e = c_sub(&c_scale(&d.e2p1, p23), &c_scale(&d.e2p3, p12));
    let f = c_sub(&c_scale(&d.e1e3, p13), &c_mul(&d.e1p3, &d.e3p1));
    let inv23 = p23.inv();
    let inv13 = p13.inv();
    let s1 = c_scale(&c_mul(&a, &b), &-inv23.clone());
    let s2 = c_scale(&c_mul(&c, &dd), &inv13);
    let s3 = c_scale(&c_mul(&e, &f), &inv23);
    let cubic = c_sub(
        &c_mul(&c_mul(&d.e1p2, &d.e2p3), &d.e3p1),
        &c_mul(&c_mul(&d.e1p3, &d.e2p1), &d.e3p2),
    );
    let s4 = c_add(
        &c_sub(
            &c_sub(&c_mul(&d.e1e3, &e), &c_mul(&d.e1e2, &b)),
            &c_mul(&d.e2e3, &c),
        ),
        &cubic,
    );
    [s1, s2, s3, s4]
}

/// The polarisation vector of a massless gluon from FeynKIT, with upper index
/// `(E, x, y, z)`: `eps(p, helicity)` for an incoming and its complex conjugate for an
/// outgoing gluon. `helicity` is `+1` or `-1`.
pub fn polarisation_vector<T: Scalar>(
    momentum: &[T; 4],
    helicity: i8,
    outgoing: bool,
) -> Result<[Complex<T>; 4]> {
    let helicity = match helicity {
        1 => Helicity::PLUS,
        -1 => Helicity::MINUS,
        other => {
            return Err(Error::InvalidInput(format!(
                "a gluon helicity must be +1 or -1, got {other}"
            )));
        }
    };
    let kind = if outgoing {
        WavefunctionKind::EpsilonBar
    } else {
        WavefunctionKind::Epsilon
    };
    let [e, px, py, pz] = momentum.clone();
    let components = FourMomentum::from_args(e, px, py, pz)
        .wavefunction(kind, helicity)
        .map_err(|error| Error::Kinematics(format!("polarisation vector: {error}")))?
        .into_components();
    <[Complex<T>; 4]>::try_from(components).map_err(|components| {
        Error::Kinematics(format!(
            "FeynKIT returned a polarisation vector with {} components",
            components.len()
        ))
    })
}

/// Minkowski product of a complex with a real four-vector.
#[inline]
fn dot_real<T: FloatLike>(e: &[Complex<T>; 4], p: &[T; 4]) -> Complex<T> {
    let mut re = e[0].re.clone() * &p[0];
    let mut im = e[0].im.clone() * &p[0];
    for k in 1..4 {
        re -= e[k].re.clone() * &p[k];
        im -= e[k].im.clone() * &p[k];
    }
    Complex::new(re, im)
}

/// Bilinear Minkowski product of two complex four-vectors (no conjugation).
#[inline]
fn dot_complex<T: FloatLike>(a: &[Complex<T>; 4], b: &[Complex<T>; 4]) -> Complex<T> {
    let mut sum = c_mul(&a[0], &b[0]);
    for k in 1..4 {
        sum = c_sub(&sum, &c_mul(&a[k], &b[k]));
    }
    sum
}

/// Contract `T1..T4` with three arbitrary vectors, given the vertex momenta `P1, P2, P3`
/// (all flowing into the vertex). The scalar products `p_ij` are formed from the
/// components; no on-shell condition is assumed.
pub fn contract_vectors<T: FloatLike>(
    vertex_momenta: &[[T; 4]; 3],
    vectors: &[[Complex<T>; 4]; 3],
) -> [Complex<T>; 4] {
    let [p1, p2, p3] = vertex_momenta;
    let [e1, e2, e3] = vectors;
    let products = LorentzProducts {
        e1p2: dot_real(e1, p2),
        e1p3: dot_real(e1, p3),
        e2p1: dot_real(e2, p1),
        e2p3: dot_real(e2, p3),
        e3p1: dot_real(e3, p1),
        e3p2: dot_real(e3, p2),
        e1e2: dot_complex(e1, e2),
        e1e3: dot_complex(e1, e3),
        e2e3: dot_complex(e2, e3),
    };
    contract_structures(
        &minkowski_dot(p1, p2),
        &minkowski_dot(p1, p3),
        &minkowski_dot(p2, p3),
        &products,
    )
}

/// The contractions `S_i(l1, l2, l4)` of one phase-space point for all eight helicity
/// configurations.
#[derive(Clone, Debug, PartialEq)]
pub struct HelicityAmplitudes<T: FloatLike> {
    /// `values[configuration.index()][i - 1] = S_i`, in GeV^3.
    pub values: [[Complex<T>; 4]; 8],
}

impl<T: FloatLike> HelicityAmplitudes<T> {
    /// `S_1..S_4` of one configuration.
    pub fn structures(&self, configuration: HelicityConfiguration) -> &[Complex<T>; 4] {
        &self.values[configuration.index()]
    }

    /// The colour-stripped helicity amplitude `A = sum_i C_i S_i` of a contribution with
    /// tensor coefficients `C_i` (coupling prefactor times form factors).
    pub fn amplitude(
        &self,
        coefficients: &[Complex<T>; 4],
        configuration: HelicityConfiguration,
    ) -> Complex<T> {
        let s = self.structures(configuration);
        let mut sum = c_mul(&coefficients[0], &s[0]);
        for i in 1..4 {
            sum = c_add(&sum, &c_mul(&coefficients[i], &s[i]));
        }
        sum
    }

    /// The polarisation sum `sum_hel S_i conj(S_j)`, which equals [`gram_matrix`]; the
    /// imaginary parts cancel between parity-conjugate configurations and are dropped.
    pub fn polarisation_sum(&self) -> [[T; 4]; 4] {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let mut sum = self.values[0][i].re.zero();
                for s in &self.values {
                    sum += crate::kinematics::re_mul_conj(&s[i], &s[j]);
                }
                sum
            })
        })
    }
}

/// The structure whose explicit contraction fixes the amplitude of each helicity class
/// (index into `S_1..S_4`, by class discriminant). Its weight is non-zero and is the
/// largest size that structure takes in any class.
const PIVOT: [usize; 4] = [0, 0, 1, 2];

/// Evaluate `S_i(l1, l2, l4)` for all eight helicity configurations: the production
/// route.
///
/// For each configuration the pivot structure of its class is contracted with FeynKIT's
/// polarisation vectors ([`helicity_amplitudes_explicit`]) and the remaining structures
/// are set to `S_pivot w_i / w_pivot` with the exact weights of [`helicity_weights`];
/// structures with zero weight are exactly zero. `k` should be `point.mandelstam(..)`.
/// Neither the point nor `k` is validated here.
pub fn helicity_amplitudes<T: Scalar>(
    point: &PhaseSpacePoint<T>,
    k: &Mandelstam<T>,
) -> Result<HelicityAmplitudes<T>> {
    let explicit = helicity_amplitudes_explicit(point, k)?;
    let weights = helicity_weights(k);
    let values = std::array::from_fn(|index| {
        let class = HelicityConfiguration::ALL[index].class() as usize;
        let pivot = PIVOT[class];
        let unit = c_scale(&explicit.values[index][pivot], &weights[class][pivot].inv());
        std::array::from_fn(|i| c_scale(&unit, &weights[class][i]))
    });
    Ok(HelicityAmplitudes { values })
}

/// Evaluate `S_i(l1, l2, l4)` for all eight helicity configurations by contracting every
/// structure with the polarisation vectors: the definition, without any use of the
/// helicity structure.
///
/// The polarisation vectors come from FeynKIT ([`polarisation_vector`]); the scalar
/// products `p12 = s/2`, `p13 = t/2`, `p23 = u/2` are taken from `k`, which should be
/// `point.mandelstam(..)` so that they stay accurate in the collinear limits. Neither the
/// point nor `k` is validated here.
pub fn helicity_amplitudes_explicit<T: Scalar>(
    point: &PhaseSpacePoint<T>,
    k: &Mandelstam<T>,
) -> Result<HelicityAmplitudes<T>> {
    let (p1, p2, pg) = (point.p1(), point.p2(), point.gluon());
    // Index 0 is helicity -1, index 1 is helicity +1.
    let pair = |p: &[T; 4], outgoing: bool| -> Result<[[Complex<T>; 4]; 2]> {
        Ok([
            polarisation_vector(p, -1, outgoing)?,
            polarisation_vector(p, 1, outgoing)?,
        ])
    };
    let eps1 = pair(p1, false)?;
    let eps2 = pair(p2, false)?;
    let eps3 = pair(pg, true)?;
    // P3 = -pg.
    let minus = |c: Complex<T>| Complex::new(-c.re, -c.im);
    let e1p2: [Complex<T>; 2] = std::array::from_fn(|h| dot_real(&eps1[h], p2));
    let e1p3: [Complex<T>; 2] = std::array::from_fn(|h| minus(dot_real(&eps1[h], pg)));
    let e2p1: [Complex<T>; 2] = std::array::from_fn(|h| dot_real(&eps2[h], p1));
    let e2p3: [Complex<T>; 2] = std::array::from_fn(|h| minus(dot_real(&eps2[h], pg)));
    let e3p1: [Complex<T>; 2] = std::array::from_fn(|h| dot_real(&eps3[h], p1));
    let e3p2: [Complex<T>; 2] = std::array::from_fn(|h| dot_real(&eps3[h], p2));
    let half = k.s.from_usize(2).inv();
    let p12 = k.s.clone() * &half;
    let p13 = k.t.clone() * &half;
    let p23 = k.u.clone() * &half;
    let values = std::array::from_fn(|index| {
        let (h1, h2, h4) = ((index >> 2) & 1, (index >> 1) & 1, index & 1);
        let products = LorentzProducts {
            e1p2: e1p2[h1].clone(),
            e1p3: e1p3[h1].clone(),
            e2p1: e2p1[h2].clone(),
            e2p3: e2p3[h2].clone(),
            e3p1: e3p1[h4].clone(),
            e3p2: e3p2[h4].clone(),
            e1e2: dot_complex(&eps1[h1], &eps2[h2]),
            e1e3: dot_complex(&eps1[h1], &eps3[h4]),
            e2e3: dot_complex(&eps2[h2], &eps3[h4]),
        };
        contract_structures(&p12, &p13, &p23, &products)
    });
    Ok(HelicityAmplitudes { values })
}

#[cfg(test)]
mod tests {
    use super::*;
    use symbolica::domains::float::{DoubleFloat, Float, Real, RealLike};
    use symbolica::domains::rational::Rational;

    /// A `g g -> H g` point in a frame boosted along the beam axis.
    fn point(rs: f64, mh: f64, cos_theta: f64, phi: f64, boost: f64) -> PhaseSpacePoint<f64> {
        let e = rs / 2.0;
        let k = (rs * rs - mh * mh) / (2.0 * rs);
        let sin_theta = (1.0 - cos_theta * cos_theta).sqrt();
        let p1 = [e, 0.0, 0.0, e];
        let p2 = [e, 0.0, 0.0, -e];
        let pg = [
            k,
            k * sin_theta * phi.cos(),
            k * sin_theta * phi.sin(),
            k * cos_theta,
        ];
        let ph: [f64; 4] = std::array::from_fn(|i| p1[i] + p2[i] - pg[i]);
        let gamma = 1.0 / (1.0 - boost * boost).sqrt();
        let b = |p: [f64; 4]| {
            [
                gamma * (p[0] + boost * p[3]),
                p[1],
                p[2],
                gamma * (p[3] + boost * p[0]),
            ]
        };
        PhaseSpacePoint::new(b(p1), b(p2), b(ph), b(pg))
    }

    const MH: f64 = 125.09;

    fn sample_points() -> Vec<PhaseSpacePoint<f64>> {
        vec![
            point(1000.0, MH, 0.3, 0.7, 0.0),
            point(300.0, MH, -0.8, 2.1, 0.6),
            point(5000.0, MH, 0.95, -1.0, -0.3),
            point(126.0, MH, 0.1, 3.0, 0.9),
            point(13000.0, MH, -0.999, 0.2, 0.0),
        ]
    }

    fn close(a: f64, b: f64, tolerance: f64) -> bool {
        (a - b).abs() <= tolerance * a.abs().max(b.abs())
    }

    #[test]
    fn configurations_are_indexed_in_madgraph_order() {
        let labels: Vec<String> = HelicityConfiguration::ALL
            .iter()
            .map(|h| h.to_string())
            .collect();
        assert_eq!(
            labels,
            ["---", "--+", "-+-", "-++", "+--", "+-+", "++-", "+++"]
        );
        for (index, h) in HelicityConfiguration::ALL.iter().enumerate() {
            assert_eq!(h.index(), index);
            assert_eq!(HelicityConfiguration::from_index(index).unwrap(), *h);
            assert_eq!(
                HelicityConfiguration::new(h.l1(), h.l2(), h.l4()).unwrap(),
                *h
            );
            assert_eq!(h.parity_conjugate().class(), h.class());
            assert_eq!(h.parity_conjugate().index(), 7 - index);
        }
        assert!(HelicityConfiguration::new(1, 0, 1).is_err());
        // i8::MIN used to overflow `abs()` (a panic with overflow checks); now an error.
        for bad in [i8::MIN, i8::MAX, 2, -2] {
            assert!(matches!(
                HelicityConfiguration::new(bad, 1, 1),
                Err(Error::InvalidInput(_))
            ));
            assert!(HelicityConfiguration::new(1, -1, bad).is_err());
        }
        assert!(HelicityConfiguration::from_index(8).is_err());
        let class = |l1, l2, l4| HelicityConfiguration::new(l1, l2, l4).unwrap().class();
        assert_eq!(class(1, 1, 1), HelicityClass::Equal);
        assert_eq!(class(1, 1, -1), HelicityClass::OutgoingOpposite);
        assert_eq!(class(1, -1, 1), HelicityClass::SecondOpposite);
        assert_eq!(class(-1, 1, 1), HelicityClass::FirstOpposite);
        assert_eq!(
            HelicityConfiguration::new(1, -1, 1).unwrap().bose_swapped(),
            HelicityConfiguration::new(-1, 1, 1).unwrap()
        );
    }

    #[test]
    fn helicity_sum_of_the_contractions_is_the_gram_matrix() {
        for p in sample_points() {
            let k = p.mandelstam(&(MH * MH)).unwrap();
            let gram = gram_matrix(&k);
            let sum = helicity_amplitudes(&p, &k).unwrap().polarisation_sum();
            for i in 0..4 {
                for j in 0..4 {
                    assert!(
                        close(sum[i][j], gram[i][j], 2e-12),
                        "G[{i}][{j}]: {} vs {}",
                        sum[i][j],
                        gram[i][j]
                    );
                    assert_eq!(gram[i][j], gram[j][i]);
                }
            }
        }
    }

    #[test]
    fn contractions_are_a_phase_times_the_class_weights() {
        for p in sample_points() {
            let k = p.mandelstam(&(MH * MH)).unwrap();
            let weights = helicity_weights(&k);
            let norm = helicity_norm_squared(&k).sqrt();
            let explicit = helicity_amplitudes_explicit(&p, &k).unwrap();
            let robust = helicity_amplitudes(&p, &k).unwrap();
            // The rounding error of an explicit contraction is relative to the largest
            // size the structure takes in any class.
            let size: [f64; 4] = std::array::from_fn(|i| {
                norm * weights.iter().map(|w| w[i].abs()).fold(0.0, f64::max)
            });
            for h in HelicityConfiguration::ALL {
                let class = h.class() as usize;
                let w = &weights[class];
                let pivot = PIVOT[class];
                let s = explicit.structures(h);
                let phase = Complex::new(
                    s[pivot].re / (norm * w[pivot]),
                    s[pivot].im / (norm * w[pivot]),
                );
                assert!(
                    close(phase.norm_squared(), 1.0, 2e-12),
                    "{h}: |phase|^2 = {}",
                    phase.norm_squared()
                );
                for i in 0..4 {
                    let expected = Complex::new(phase.re * norm * w[i], phase.im * norm * w[i]);
                    for (kind, value) in [("explicit", &s[i]), ("robust", &robust.structures(h)[i])]
                    {
                        assert!(
                            (value.re - expected.re).abs() <= 2e-12 * size[i]
                                && (value.im - expected.im).abs() <= 2e-12 * size[i],
                            "{h}, {kind} S{}: {} vs {}",
                            i + 1,
                            value,
                            expected
                        );
                    }
                    if w[i] == 0.0 {
                        assert!(
                            robust.structures(h)[i].re == 0.0 && robust.structures(h)[i].im == 0.0
                        );
                    }
                }
            }
            // The Gram matrix follows from the weights: G = (s t u / 4) sum_class w w^T.
            let gram = gram_matrix(&k);
            for i in 0..4 {
                for j in 0..4 {
                    let sum: f64 = weights.iter().map(|w| w[i] * w[j]).sum();
                    assert!(close(2.0 * norm * norm * sum, gram[i][j], 1e-13));
                }
            }
        }
    }

    /// FeynKIT's transverse basis in exact arithmetic, for momenta whose transverse and
    /// total momentum `pt`, `p` are rational: `sqrt(2) eps(p, helicity)`.
    fn rational_polarisation(
        momentum: &[Rational; 4],
        pt: &Rational,
        p: &Rational,
        helicity: i8,
        outgoing: bool,
    ) -> [Complex<Rational>; 4] {
        let zero = Rational::zero();
        let [_, px, py, pz] = momentum;
        let (e1, e2) = if pt.is_zero() {
            let sign = if *pz > zero {
                Rational::one()
            } else {
                -Rational::one()
            };
            (
                [zero.clone(), Rational::one(), zero.clone(), zero.clone()],
                [zero.clone(), zero.clone(), sign, zero.clone()],
            )
        } else {
            (
                [
                    zero.clone(),
                    px.clone() * pz / &(pt.clone() * p),
                    py.clone() * pz / &(pt.clone() * p),
                    -(pt.clone() / p),
                ],
                [
                    zero.clone(),
                    -(py.clone() / pt),
                    px.clone() / pt,
                    zero.clone(),
                ],
            )
        };
        std::array::from_fn(|i| {
            let re = if helicity > 0 {
                -e1[i].clone()
            } else {
                e1[i].clone()
            };
            let im = if outgoing {
                e2[i].clone()
            } else {
                -e2[i].clone()
            };
            Complex::new(re, im)
        })
    }

    #[test]
    fn helicity_structure_and_gram_matrix_hold_exactly_on_rational_points() {
        let r = |n: i64, d: i64| Rational::from((n, d));
        // (E1, E2, gluon (|p|, px, py, pz), gluon pT): Pythagorean momenta, beams on the axis.
        let cases = [
            (
                r(40, 1),
                r(55, 1),
                [r(13, 1), r(3, 1), r(4, 1), r(12, 1)],
                r(5, 1),
            ),
            (
                r(40, 1),
                r(55, 1),
                [r(13, 1), r(-4, 1), r(3, 1), r(-12, 1)],
                r(5, 1),
            ),
            (
                r(31, 2),
                r(9, 1),
                [r(17, 3), r(9, 3), r(-12, 3), r(8, 3)],
                r(15, 3),
            ),
            (
                r(100, 1),
                r(7, 1),
                [r(25, 7), r(-9, 7), r(-12, 7), r(-20, 7)],
                r(15, 7),
            ),
            (
                r(3, 1),
                r(200, 1),
                [r(113, 50), r(12, 50), r(9, 50), r(112, 50)],
                r(15, 50),
            ),
        ];
        for (e1, e2, pg, pt) in cases {
            let zero = Rational::zero();
            let p1 = [e1.clone(), zero.clone(), zero.clone(), e1.clone()];
            let p2 = [e2.clone(), zero.clone(), zero.clone(), -e2.clone()];
            assert!(minkowski_dot(&pg, &pg).is_zero());
            assert_eq!(
                pg[1].clone() * &pg[1] + pg[2].clone() * &pg[2],
                pt.clone() * &pt
            );
            let two = r(2, 1);
            let k = Mandelstam {
                s: two.clone() * &minkowski_dot(&p1, &p2),
                t: -(two.clone() * &minkowski_dot(&p1, &pg)),
                u: -(two.clone() * &minkowski_dot(&p2, &pg)),
                mh2: two.clone()
                    * &(minkowski_dot(&p1, &p2)
                        - minkowski_dot(&p1, &pg)
                        - minkowski_dot(&p2, &pg)),
            };
            k.check_physical().unwrap();
            let weights = helicity_weights(&k);
            let gram = gram_matrix(&k);
            let stu = k.s.clone() * &k.t * &k.u;
            let vertex = [p1.clone(), p2.clone(), pg.clone().map(|x| -x)];
            let mut sum: [[Complex<Rational>; 4]; 4] = std::array::from_fn(|_| {
                std::array::from_fn(|_| Complex::new(zero.clone(), zero.clone()))
            });
            for h in HelicityConfiguration::ALL {
                let vectors = [
                    rational_polarisation(&p1, &zero, &e1, h.l1(), false),
                    rational_polarisation(&p2, &zero, &e2, h.l2(), false),
                    rational_polarisation(&pg, &pt, &pg[0], h.l4(), true),
                ];
                // 2 sqrt(2) S_i, exactly.
                let scaled = contract_vectors(&vertex, &vectors);
                let class = h.class() as usize;
                let (w, pivot) = (&weights[class], PIVOT[class]);
                assert!(!w[pivot].is_zero());
                // |2 sqrt(2) S_pivot|^2 = 8 (s t u / 8) w_pivot^2.
                assert_eq!(
                    scaled[pivot].norm_squared(),
                    stu.clone() * &w[pivot] * &w[pivot],
                    "{h}"
                );
                // S_i w_pivot = S_pivot w_i for all four structures (zeros included).
                for i in 0..4 {
                    assert_eq!(
                        c_scale(&scaled[i], &w[pivot]),
                        c_scale(&scaled[pivot], &w[i]),
                        "{h}, S{}",
                        i + 1
                    );
                }
                for i in 0..4 {
                    for j in 0..4 {
                        let conjugate = Complex::new(scaled[j].re.clone(), -scaled[j].im.clone());
                        sum[i][j] = c_add(&sum[i][j], &c_mul(&scaled[i], &conjugate));
                    }
                }
            }
            // sum_hel S_i conj(S_j) = G_ij: the eightfold-scaled sum is 8 G_ij, and real.
            let eight = r(8, 1);
            for i in 0..4 {
                for j in 0..4 {
                    assert_eq!(sum[i][j].re, eight.clone() * &gram[i][j], "G[{i}][{j}]");
                    assert!(sum[i][j].im.is_zero());
                }
            }
        }
    }

    #[test]
    fn production_route_keeps_suppressed_amplitudes_accurate_in_the_collinear_limit() {
        // Gluon at 1e-5 rad from the second beam: u/t is of order 1e-11.
        let rs = 1000.0_f64;
        let e = rs / 2.0;
        let kg = (rs * rs - MH * MH) / (2.0 * rs);
        let theta = std::f64::consts::PI - 1e-5;
        let p = PhaseSpacePoint::new(
            [e, 0.0, 0.0, e],
            [e, 0.0, 0.0, -e],
            [
                rs - kg,
                -kg * theta.sin() * 0.7_f64.cos(),
                -kg * theta.sin() * 0.7_f64.sin(),
                -kg * theta.cos(),
            ],
            [
                kg,
                kg * theta.sin() * 0.7_f64.cos(),
                kg * theta.sin() * 0.7_f64.sin(),
                kg * theta.cos(),
            ],
        );
        let k = p.mandelstam(&(MH * MH)).unwrap();
        assert!(k.u / k.t < 1e-10 && k.u < 0.0);
        let robust = helicity_amplitudes(&p, &k).unwrap();
        let explicit = helicity_amplitudes_explicit(&p, &k).unwrap();
        // Reference: the explicit contraction in 400-bit arithmetic on the same momenta.
        let bits = 400;
        let mp = PhaseSpacePoint {
            momenta: p.momenta.map(|m| m.map(|x| Float::with_val(bits, x))),
        };
        let mh = Float::with_val(bits, MH);
        let k_mp = mp.mandelstam(&(mh.clone() * &mh)).unwrap();
        let reference = helicity_amplitudes_explicit(&mp, &k_mp).unwrap();
        // Amplitudes A = sum_i C_i S_i with generic coefficients of order one.
        let c: [Complex<f64>; 4] =
            std::array::from_fn(|i| Complex::new(1.0 + 0.25 * i as f64, 0.5 - 0.3 * i as f64));
        let c_mp: [Complex<Float>; 4] = std::array::from_fn(|i| {
            Complex::new(
                Float::with_val(bits, c[i].re),
                Float::with_val(bits, c[i].im),
            )
        });
        let mut worst_robust = 0.0_f64;
        let mut worst_explicit = 0.0_f64;
        for h in HelicityConfiguration::ALL {
            let exact = reference.amplitude(&c_mp, h);
            let modulus = (exact.re.clone() * &exact.re + exact.im.clone() * &exact.im)
                .sqrt()
                .to_f64();
            let error = |value: Complex<f64>| {
                let d_re = (Float::with_val(bits, value.re) - &exact.re).to_f64();
                let d_im = (Float::with_val(bits, value.im) - &exact.im).to_f64();
                d_re.hypot(d_im) / modulus
            };
            worst_robust = worst_robust.max(error(robust.amplitude(&c, h)));
            worst_explicit = worst_explicit.max(error(explicit.amplitude(&c, h)));
        }
        assert!(
            worst_robust < 1e-13,
            "production route off by {worst_robust}"
        );
        assert!(
            worst_explicit > 1e-3,
            "the explicit route was expected to lose digits, got {worst_explicit}"
        );
    }

    #[test]
    fn phases_are_explicit_in_beam_axis_frames() {
        // p1 along +z, p2 along -z, any boost along the axis:
        // S_i = sigma exp(i (l1 - l2) az) sqrt(s t u / 8) w_i.
        for p in sample_points() {
            assert!(p.p1()[3] > 0.0 && p.p2()[3] < 0.0);
            let k = p.mandelstam(&(MH * MH)).unwrap();
            let weights = helicity_weights(&k);
            let norm = helicity_norm_squared(&k).sqrt();
            let azimuth = p.gluon()[2].atan2(p.gluon()[1]);
            let amplitudes = helicity_amplitudes(&p, &k).unwrap();
            for h in HelicityConfiguration::ALL {
                let class = h.class();
                let sigma = if class == HelicityClass::OutgoingOpposite {
                    h.l4()
                } else {
                    h.l1()
                };
                let angle = f64::from(h.l1() - h.l2()) * azimuth;
                let w = &weights[class as usize];
                for i in 0..4 {
                    let modulus = f64::from(sigma) * norm * w[i];
                    let expected = Complex::new(modulus * angle.cos(), modulus * angle.sin());
                    let value = &amplitudes.structures(h)[i];
                    assert!(
                        (value.re - expected.re).abs() <= 1e-11 * modulus.abs()
                            && (value.im - expected.im).abs() <= 1e-11 * modulus.abs(),
                        "{h}, S{}: {} vs {}",
                        i + 1,
                        value,
                        expected
                    );
                }
            }
        }
    }

    #[test]
    fn parity_and_bose_relations_between_helicity_amplitudes() {
        for p in sample_points() {
            let k = p.mandelstam(&(MH * MH)).unwrap();
            let amplitudes = helicity_amplitudes(&p, &k).unwrap();
            let swapped_point = p.bose_swapped();
            let swapped = helicity_amplitudes(&swapped_point, &k.bose_swapped()).unwrap();
            let scale = amplitudes
                .values
                .iter()
                .flatten()
                .map(|c| c.norm_squared().sqrt())
                .fold(0.0, f64::max);
            for h in HelicityConfiguration::ALL {
                let s = amplitudes.structures(h);
                // Parity: S_i(-h) = -conj(S_i(h)), exactly.
                let flipped = amplitudes.structures(h.parity_conjugate());
                for i in 0..4 {
                    assert_eq!(flipped[i].re, -s[i].re);
                    assert_eq!(flipped[i].im, s[i].im);
                }
                // Bose: exchange momenta and helicities of the incoming gluons.
                let b = swapped.structures(h.bose_swapped());
                let expected = [
                    Complex::new(-(k.u / k.t) * s[0].re, -(k.u / k.t) * s[0].im),
                    s[2],
                    s[1],
                    Complex::new(-s[3].re, -s[3].im),
                ];
                for i in 0..4 {
                    assert!(
                        (b[i].re - expected[i].re).abs() <= 1e-11 * scale
                            && (b[i].im - expected[i].im).abs() <= 1e-11 * scale,
                        "{h}, S{}: {} vs {}",
                        i + 1,
                        b[i],
                        expected[i]
                    );
                }
            }
        }
    }

    #[test]
    fn bose_image_inverts_itself_and_matches_the_helicity_classes() {
        let k = Mandelstam {
            s: 7.0_f64,
            t: -2.0,
            u: -3.5,
            mh2: 1.5,
        };
        let c = [
            Complex::new(0.3, -1.1),
            Complex::new(-0.7, 0.2),
            Complex::new(1.9, 0.4),
            Complex::new(-0.5, 0.6),
        ];
        // Applying the map at k and then at the swapped point gives the input back.
        let there = bose_image(&c, &k);
        let back = bose_image(&there, &k.bose_swapped());
        for i in 0..4 {
            assert!(close(back[i].re, c[i].re, 1e-15) && close(back[i].im, c[i].im, 1e-15));
        }
        // In terms of helicity classes: Equal and OutgoingOpposite are symmetric, the two
        // remaining classes are exchanged with a sign.
        let h_swapped = helicity_coefficients(&c, &k.bose_swapped());
        let h = helicity_coefficients(&there, &k);
        let pairs = [(0, 0, 1.0), (1, 1, 1.0), (2, 3, -1.0), (3, 2, -1.0)];
        for (a, b, sign) in pairs {
            assert!(close(h[a].re, sign * h_swapped[b].re, 1e-14), "class {a}");
            assert!(close(h[a].im, sign * h_swapped[b].im, 1e-14), "class {a}");
        }
    }

    #[test]
    fn contraction_identity_is_exact_on_rational_vectors() {
        // Generic rational vectors: the closed form must agree with the explicit index
        // sum over the definitions of T1..T4, term by term, without any on-shell input.
        let r = |n: i64, d: i64| Rational::from((n, d));
        let p: [[Rational; 4]; 3] = [
            [r(7, 3), r(-2, 5), r(1, 7), r(3, 2)],
            [r(5, 4), r(1, 3), r(-4, 9), r(-2, 7)],
            [r(-11, 6), r(3, 8), r(2, 3), r(1, 5)],
        ];
        let c = |a: (i64, i64), b: (i64, i64)| Complex::new(r(a.0, a.1), r(b.0, b.1));
        let e: [[Complex<Rational>; 4]; 3] = [
            [
                c((1, 2), (1, 3)),
                c((-2, 3), (1, 5)),
                c((3, 4), (-1, 7)),
                c((1, 6), (2, 9)),
            ],
            [
                c((2, 5), (-1, 4)),
                c((1, 7), (3, 5)),
                c((-5, 6), (1, 2)),
                c((2, 3), (-1, 8)),
            ],
            [
                c((-1, 3), (2, 7)),
                c((4, 5), (1, 9)),
                c((1, 8), (-3, 4)),
                c((-2, 9), (1, 3)),
            ],
        ];
        let closed = contract_vectors(&p, &e);

        // Explicit index sum. Lower-index components of a vector: flip the spatial signs.
        let metric = |m: usize, n: usize| -> Rational {
            if m != n {
                r(0, 1)
            } else if m == 0 {
                r(1, 1)
            } else {
                r(-1, 1)
            }
        };
        let dot = |a: &[Rational; 4], b: &[Rational; 4]| minkowski_dot(a, b);
        let (p12, p13, p23) = (dot(&p[0], &p[1]), dot(&p[0], &p[2]), dot(&p[1], &p[2]));
        let mut explicit: [Complex<Rational>; 4] = std::array::from_fn(|_| c((0, 1), (0, 1)));
        for m1 in 0..4 {
            for m2 in 0..4 {
                for m3 in 0..4 {
                    // Upper-index tensors T^{m1 m2 m3}; g^{mn} has the same entries as g_{mn}.
                    let (g12, g13, g23) = (metric(m1, m2), metric(m1, m3), metric(m2, m3));
                    let t1 = -((p12.clone() * &g12 - p[1][m1].clone() * &p[0][m2])
                        * &(p23.clone() * &p[0][m3] - p13.clone() * &p[1][m3]))
                        / &p23;
                    let t2 = (p13.clone() * &p[1][m1] - p12.clone() * &p[2][m1])
                        * &(p23.clone() * &g23 - p[2][m2].clone() * &p[1][m3])
                        / &p13;
                    let t3 = (p23.clone() * &p[0][m2] - p12.clone() * &p[2][m2])
                        * &(p13.clone() * &g13 - p[2][m1].clone() * &p[0][m3])
                        / &p23;
                    let t4 = g13.clone() * &(p23.clone() * &p[0][m2] - p12.clone() * &p[2][m2])
                        - g12.clone() * &(p23.clone() * &p[0][m3] - p13.clone() * &p[1][m3])
                        - g23.clone() * &(p13.clone() * &p[1][m1] - p12.clone() * &p[2][m1])
                        + p[1][m1].clone() * &p[2][m2] * &p[0][m3]
                        - p[2][m1].clone() * &p[0][m2] * &p[1][m3];
                    // Contract with lower-index vectors.
                    let lower = |v: &Complex<Rational>, m: usize| c_scale(v, &metric(m, m));
                    let weight = c_mul(
                        &c_mul(&lower(&e[0][m1], m1), &lower(&e[1][m2], m2)),
                        &lower(&e[2][m3], m3),
                    );
                    for (sum, t) in explicit.iter_mut().zip([t1, t2, t3, t4]) {
                        *sum = c_add(sum, &c_scale(&weight, &t));
                    }
                }
            }
        }
        assert_eq!(closed, explicit);
    }

    #[test]
    fn structures_are_transverse_on_all_three_legs() {
        // Replacing any polarisation vector by its own momentum gives zero, exactly, for
        // light-like rational momenta.
        let r = |n: i64, d: i64| Rational::from((n, d));
        let null = |m: i64, n: i64, p: i64, q: i64| -> [Rational; 4] {
            // Lebesgue's parametrisation of Pythagorean quadruples.
            [
                r(m * m + n * n + p * p + q * q, 1),
                r(2 * (m * q + n * p), 1),
                r(2 * (n * q - m * p), 1),
                r(m * m + n * n - p * p - q * q, 1),
            ]
        };
        let p = [
            null(1, 2, 3, 4),
            null(2, -1, 1, 3),
            null(-3, 1, 2, 2).map(|x| -x),
        ];
        for momentum in &p {
            assert!(minkowski_dot(momentum, momentum).is_zero());
        }
        let lift = |v: &[Rational; 4]| -> [Complex<Rational>; 4] {
            std::array::from_fn(|i| Complex::new(v[i].clone(), r(0, 1)))
        };
        let generic: [[Complex<Rational>; 4]; 3] = std::array::from_fn(|k| {
            std::array::from_fn(|i| {
                Complex::new(r(1 + (3 * k + i) as i64, 7), r(2 - (k + 2 * i) as i64, 5))
            })
        });
        for leg in 0..3 {
            let mut vectors = generic.clone();
            vectors[leg] = lift(&p[leg]);
            for (i, s) in contract_vectors(&p, &vectors).iter().enumerate() {
                assert!(
                    s.re.is_zero() && s.im.is_zero(),
                    "T{} is not transverse on leg {}",
                    i + 1,
                    leg + 1
                );
            }
        }
    }

    #[test]
    fn helicity_amplitudes_agree_across_precisions() {
        let p = point(1000.0, MH, 0.3, 0.7, 0.2);
        let k = p.mandelstam(&(MH * MH)).unwrap();
        let reference = helicity_amplitudes(&p, &k).unwrap();

        let dd = PhaseSpacePoint {
            momenta: p.momenta.map(|m| m.map(DoubleFloat::from)),
        };
        let k_dd = dd
            .mandelstam(&(DoubleFloat::from(MH) * &DoubleFloat::from(MH)))
            .unwrap();
        let high = helicity_amplitudes(&dd, &k_dd).unwrap();

        let bits = 300;
        let mp = PhaseSpacePoint {
            momenta: p.momenta.map(|m| m.map(|x| Float::with_val(bits, x))),
        };
        let mh = Float::with_val(bits, MH);
        let k_mp = mp.mandelstam(&(mh.clone() * &mh)).unwrap();
        let higher = helicity_amplitudes(&mp, &k_mp).unwrap();

        let scale = reference
            .values
            .iter()
            .flatten()
            .map(|c| c.norm_squared().sqrt())
            .fold(0.0, f64::max);
        for h in 0..8 {
            for i in 0..4 {
                let (a, b, c) = (
                    &reference.values[h][i],
                    &high.values[h][i],
                    &higher.values[h][i],
                );
                assert!((a.re - b.re.to_f64()).abs() <= 1e-12 * scale);
                assert!((a.im - b.im.to_f64()).abs() <= 1e-12 * scale);
                let d_re = (Float::from(b.re.clone()) - &c.re).norm().to_f64();
                let d_im = (Float::from(b.im.clone()) - &c.im).norm().to_f64();
                assert!(
                    d_re <= 1e-27 * scale && d_im <= 1e-27 * scale,
                    "double-double vs MPFR: {d_re}, {d_im}"
                );
            }
        }
        // The polarisation sum reproduces the Gram matrix to the working precision.
        let gram = gram_matrix(&k_mp);
        let sum = higher.polarisation_sum();
        for i in 0..4 {
            for j in 0..4 {
                let relative = ((sum[i][j].clone() - &gram[i][j]) / &gram[i][j])
                    .norm()
                    .to_f64();
                assert!(relative < 1e-80, "G[{i}][{j}] off by {relative}");
            }
        }
    }

    #[test]
    fn polarisation_vectors_are_the_helas_ones() {
        // Generic direction: eps(+-) = (-+e1 - i e2)/sqrt(2); outgoing is the conjugate.
        let p = [5.0_f64, 3.0, 0.0, 4.0];
        let plus = polarisation_vector(&p, 1, false).unwrap();
        let s = 0.5_f64.sqrt();
        let expected = [
            Complex::new(0.0, 0.0),
            Complex::new(-0.8 * s, 0.0),
            Complex::new(0.0, -s),
            Complex::new(0.6 * s, 0.0),
        ];
        for i in 0..4 {
            assert!(
                (plus[i].re - expected[i].re).abs() < 1e-15
                    && (plus[i].im - expected[i].im).abs() < 1e-15
            );
        }
        let minus = polarisation_vector(&p, -1, false).unwrap();
        let bar = polarisation_vector(&p, 1, true).unwrap();
        for i in 0..4 {
            assert_eq!(minus[i].re, -plus[i].re);
            assert_eq!(minus[i].im, plus[i].im);
            assert_eq!(bar[i].re, plus[i].re);
            assert_eq!(bar[i].im, -plus[i].im);
        }
        // Beam axis: e1 = x, e2 = sign(pz) y.
        let along = polarisation_vector(&[2.0_f64, 0.0, 0.0, -2.0], 1, false).unwrap();
        assert!((along[1].re + s).abs() < 1e-15 && along[1].im == 0.0);
        assert!((along[2].im - s).abs() < 1e-15 && along[2].re == 0.0);
        assert!(polarisation_vector(&p, 0, false).is_err());
    }

    /// [`gram_relative_bound`] of [`binary64_rounding_errors`] bounds the change of the
    /// helicity coefficients that rounding 300-bit form factors to binary64 causes
    /// (CLOSEOUT-FIX2: the reported error of the public electroweak form factors).
    #[test]
    fn binary64_rounding_bound_covers_the_rounding_in_the_gram_norm() {
        let f = |x: f64| Float::with_val(300, x);
        let third = Float::with_val(300, 1) / &Float::with_val(300, 3);
        let mut worst = 0.0f64;
        for (s, t, mh2) in [(640000.0, -280000.0, 15625.0), (1.0e6, -1.0e-2, 15625.0), (2.5e5, -2.0e5, 15625.0)] {
            let u = mh2 - s - t;
            let k = Mandelstam { s, t, u, mh2 };
            let kf = Mandelstam { s: f(s), t: f(t), u: f(u), mh2: f(mh2) };
            for seed in 1..=8u32 {
                // values that are not binary64 numbers, of several sizes
                let precise: [Complex<Float>; 4] = std::array::from_fn(|i| {
                    let x = f(f64::from(seed * 7 + i as u32)) * &third * &f(10f64.powi(i as i32 - 14));
                    Complex::new(x.clone(), -(x * &third))
                });
                let rounded: [Complex<f64>; 4] = std::array::from_fn(|i| Complex::new(precise[i].re.to_f64(), precise[i].im.to_f64()));
                let bound = gram_relative_bound(&rounded, &binary64_rounding_errors(&rounded), &k);
                let lifted: [Complex<Float>; 4] = std::array::from_fn(|i| Complex::new(f(rounded[i].re), f(rounded[i].im)));
                let (hp, hr) = (helicity_coefficients(&precise, &kf), helicity_coefficients(&lifted, &kf));
                let (mut difference, mut norm) = (0.0, 0.0);
                for c in 0..4 {
                    let (dre, dim) = ((hp[c].re.clone() - &hr[c].re).to_f64(), (hp[c].im.clone() - &hr[c].im).to_f64());
                    difference += dre * dre + dim * dim;
                    norm += hr[c].re.to_f64().powi(2) + hr[c].im.to_f64().powi(2);
                }
                let actual = (difference / norm).sqrt();
                assert!(actual <= bound, "{actual:e} > {bound:e}");
                worst = worst.max(actual / bound);
            }
        }
        assert!(worst > 1e-3, "the bound is not loose by orders of magnitude: {worst:e}");
        // no error, no bound; a vanishing amplitude with one: infinite
        let zero = [Complex::new(0.0, 0.0); 4];
        let k = Mandelstam { s: 1.0e6, t: -3.0e5, u: -684375.0, mh2: 15625.0 };
        assert_eq!(gram_relative_bound(&zero, &[0.0; 4], &k), 0.0);
        assert_eq!(gram_relative_bound(&zero, &[1.0; 4], &k), f64::INFINITY);
    }
}
