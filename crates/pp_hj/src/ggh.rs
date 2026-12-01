//! The `g g -> H` pieces of the old plugin: HEFT at tree level and one loop, and the
//! electroweak two- and three-loop amplitudes.
//!
//! Every piece multiplies the single tensor structure of the old `ggHTensStruc1`,
//! `T^{mu nu} = g^{mu nu} p1.p2 - p2^mu p1^nu`, with colour `delta^{ab}`. Summed over the
//! two physical helicity pairs and the colours and averaged over the initial state
//! (1/256), `|T|^2` gives `(mH^4/2) * 8 / 256 = mH^4 / 64` ([`tensor_square`]), so that
//! for coefficients `a` and `b` (coupling times form factor, in GeV^-1)
//!
//! ```text
//! |a|^2 mH^4 / 64      and      2 Re(a conj(b)) mH^4 / 64      (GeV^2)
//! ```
//!
//! are the squared matrix element and the interference ([`squared`], [`interference`]).
//!
//! # Coefficients
//!
//! With `CHEFT = -aS / (3 pi vev)`, `C_A = 3`, `n_f = 5`, `b0 = 11 C_A/3 - 2 n_f/3`:
//!
//! * HEFT tree: `i CHEFT`;
//! * HEFT one loop, finite part: `i CHEFT aS/(2 pi) (11/2 + C_A pi^2/2 + i b0 pi/2)`. This
//!   is the MSbar-renormalised, IR-subtracted remainder plus the `C_A pi^2/2` that matches
//!   it to the FKS subtraction scheme; it is a constant valid for `muR = mH`. Its `1/eps`
//!   and `1/eps^2` coefficients are zero in that scheme ([`EpsOrder`]);
//! * EW two loops (boson `V`): `K_V A0_V (-2/mH0^2) 8` with
//!   `K_V = -i aEW^2 aS vev c_V / (64 pi sw2^2)`, `c_W = 4`,
//!   `c_Z = 2 (5/4 - 7 sw2/3 + 22 sw2^2/9) / cw^4`;
//! * EW three loops, finite part: `K_V aS/(2 pi) (ANLO_V + 8 (C_A pi^2/2) A0_V) (-2/mH0^2)`.
//!
//! `A0_V` and `ANLO_V` are the 40-digit constants of the old
//! `ComputationFormFacEWVirtuals/fortran_bridge_EW_ggH.cpp` (Catani-subtracted values of
//! arXiv:1711.11113), computed for `mH0 = 125.09`, `mW = 80.385`, `mZ = 91.1876` and
//! `muR = mH`. The factors `-2/mH0^2` (different tensor normalisation) and 8 (two-loop
//! versus three-loop normalisation) are the old code's, with the hard-coded `mH0`.
//! Outside that mass point (relative tolerance 1e-4) or scale (1e-5, as in the old
//! Fortran) the electroweak functions return [`Error::Unsupported`].
//!
//! # The old processes
//!
//! | old command (`g g > H ...`)                    | function                 |
//! |------------------------------------------------|--------------------------|
//! | `GGHEFT^2==2 QCD^2==4`                          | [`heft_born`]            |
//! | `GGHEFT^2==2 QCD^2==6`                          | [`heft_virtual`]         |
//! | `GGHEFT^2==1 GGHEW^2==1 QCD^2==4` (`ZZ`/`WW`)   | [`ew_heft_born`]         |
//! | `GGHEFT^2==1 GGHEW^2==1 QCD^2==6` (`ZZ`/`WW`)   | [`ew_heft_virtual`]      |
//!
//! The strong coupling is the reference value of the [`Parameters`]
//! ([`Parameters::with_alpha_s`] changes it without re-deriving anything).

use symbolica::domains::float::Complex;

use crate::params::Parameters;
use crate::{Error, Result};

/// A weak boson exchanged in the electroweak amplitudes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, serde::Serialize, serde::Deserialize)]
pub enum Boson {
    /// W exchange (the old coupling order `WW`).
    W,
    /// Z exchange (the old coupling order `ZZ`).
    Z,
}

/// Which boson exchanges an electroweak result includes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, serde::Serialize, serde::Deserialize)]
pub enum EwBosons {
    /// W and Z, added coherently (no `ZZ`/`WW` restriction).
    Both,
    /// W only (`WW^2==1`).
    W,
    /// Z only (`ZZ^2==1`).
    Z,
}

impl EwBosons {
    fn list(self) -> &'static [Boson] {
        match self {
            EwBosons::Both => &[Boson::Z, Boson::W],
            EwBosons::W => &[Boson::W],
            EwBosons::Z => &[Boson::Z],
        }
    }
}

/// The Laurent coefficient of the HEFT one-loop amplitude: the old parameter
/// `eps_order_HEFT` (0, -1, -2).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, serde::Serialize, serde::Deserialize)]
pub enum EpsOrder {
    /// The finite part, `eps^0`.
    Finite,
    /// The `1/eps` coefficient (zero in the subtracted scheme of the old code).
    SinglePole,
    /// The `1/eps^2` coefficient (zero in the subtracted scheme of the old code).
    DoublePole,
}

/// Which electroweak loop orders enter: the old parameter `n_loops_EW` (2, 3 or 99).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, serde::Serialize, serde::Deserialize)]
pub enum EwLoops {
    /// Two-loop amplitude only (`n_loops_EW = 2`).
    TwoLoop,
    /// Three-loop amplitude only (`n_loops_EW = 3`).
    ThreeLoop,
    /// Both (`n_loops_EW = 99`, the old default).
    Both,
}

/// A helicity configuration `(l1, l2)` of the two incoming gluons of `g g -> H`, indexed
/// `2 [l1 = +] + [l2 = +]`: MadGraph order `--`, `-+`, `+-`, `++` (physical helicities, as
/// for `g g > H g`).
///
/// The Higgs boson is a scalar, so the tensor structure couples only gluons of equal
/// helicity: `|T_{++}|^2 = |T_{--}|^2 = mH^4/4` and `T_{-+} = T_{+-} = 0`. Each of `--` and
/// `++` therefore carries half of the helicity sum ([`Self::fraction`]), and the four
/// configurations add up to it exactly.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct GgHHelicity(u8);

impl GgHHelicity {
    /// The four configurations in MadGraph order.
    pub const ALL: [GgHHelicity; 4] = [GgHHelicity(0), GgHHelicity(1), GgHHelicity(2), GgHHelicity(3)];

    /// The configuration of the helicities `l1`, `l2` (each `+1` or `-1`).
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for a helicity other than `+1` or `-1`.
    pub fn new(l1: i8, l2: i8) -> Result<Self> {
        let bit = |l: i8| match l {
            1 => Ok(1u8),
            -1 => Ok(0u8),
            other => Err(Error::InvalidInput(format!(
                "a gluon helicity is +1 or -1, got {other}"
            ))),
        };
        Ok(Self(2 * bit(l1)? + bit(l2)?))
    }

    /// The configuration with the given index (0..3, MadGraph order).
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for an index beyond 3.
    pub fn from_index(index: usize) -> Result<Self> {
        if index > 3 {
            return Err(Error::InvalidInput(format!(
                "g g > H has four helicity configurations (0..3), got {index}"
            )));
        }
        Ok(Self(index as u8))
    }

    /// Parse an index (`0`..`3`) or two signs (`"+-"`, also `"+,-"`).
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for anything else.
    pub fn parse(text: &str) -> Result<Self> {
        let trimmed = text.trim();
        if let Ok(index) = trimmed.parse::<usize>() {
            return Self::from_index(index);
        }
        let signs: Vec<char> = trimmed.chars().filter(|c| !c.is_whitespace() && *c != ',').collect();
        match signs.as_slice() {
            [a, b] if [*a, *b].iter().all(|c| matches!(c, '+' | '-')) => {
                let sign = |c: char| if c == '+' { 1 } else { -1 };
                Self::new(sign(*a), sign(*b))
            }
            _ => Err(Error::InvalidInput(format!(
                "'{text}' is not a g g > H helicity configuration (an index 0..3 or two signs \
                 such as ++)"
            ))),
        }
    }

    /// The index (0..3, MadGraph order).
    pub fn index(self) -> usize {
        usize::from(self.0)
    }

    /// The helicity of the first gluon (`+1` or `-1`).
    pub fn l1(self) -> i8 {
        if self.0 & 2 != 0 { 1 } else { -1 }
    }

    /// The helicity of the second gluon (`+1` or `-1`).
    pub fn l2(self) -> i8 {
        if self.0 & 1 != 0 { 1 } else { -1 }
    }

    /// The fraction of the helicity sum this configuration carries: `1/2` for equal
    /// helicities, `0` for opposite ones (type documentation).
    pub fn fraction(self) -> f64 {
        if self.l1() == self.l2() { 0.5 } else { 0.0 }
    }
}

impl std::fmt::Display for GgHHelicity {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let sign = |l: i8| if l > 0 { '+' } else { '-' };
        write!(f, "{}{}", sign(self.l1()), sign(self.l2()))
    }
}

/// Higgs mass at which the electroweak constants were computed, in GeV.
pub const EW_MH: f64 = 125.09;
/// W mass at which the electroweak constants were computed, in GeV.
pub const EW_MW: f64 = 80.385;
/// Z mass at which the electroweak constants were computed, in GeV.
pub const EW_MZ: f64 = 91.1876;
/// Relative tolerance on the three masses for the electroweak constants.
pub const EW_MASS_TOLERANCE: f64 = 1e-4;
/// Relative tolerance on `muR = mH` for the electroweak pieces (the old Fortran check).
pub const EW_SCALE_TOLERANCE: f64 = 1e-5;
/// Relative tolerance on `muR = mH` for the HEFT one-loop constant.
pub const HEFT_SCALE_TOLERANCE: f64 = 1e-4;

/// Real and imaginary part of the two-loop Z-exchange constant `A0_ZZ`.
pub const A0_ZZ: [&str; 2] = [
    "-0.86010579357833842705446467108391858030",
    "-0.072301488703818874120152045090322314188",
];
/// Real and imaginary part of the two-loop W-exchange constant `A0_WW`.
pub const A0_WW: [&str; 2] = [
    "-1.339616265073840926495167474486369107",
    "-0.28786909875208879804457356859082370126",
];
/// Real and imaginary part of the Catani-subtracted three-loop Z-exchange constant.
pub const ANLO_ZZ: [&str; 2] = [
    "-2.97580125634092878835130586898977665654",
    "-41.19509385404224724165178749439486111",
];
/// Real and imaginary part of the Catani-subtracted three-loop W-exchange constant.
pub const ANLO_WW: [&str; 2] = [
    "-11.315570583184121341121574935828846867",
    "-54.029894948618318637506676075420213247",
];

const CA: f64 = 3.0;
const NF: f64 = 5.0;
/// The old code's relative normalisation of the two-loop against the three-loop constants.
const TWO_LOOP_NORMALISATION: f64 = 8.0;

fn constant(pair: [&str; 2]) -> Complex<f64> {
    let parse = |text: &str| -> f64 { text.parse().expect("a hard-coded decimal constant") };
    Complex::new(parse(pair[0]), parse(pair[1]))
}

fn times(a: Complex<f64>, b: Complex<f64>) -> Complex<f64> {
    Complex::new(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re)
}

fn scaled(a: Complex<f64>, factor: f64) -> Complex<f64> {
    Complex::new(a.re * factor, a.im * factor)
}

/// `(mH^4 / 2) * 8 / 256`: the helicity- and colour-summed, initial-state-averaged square
/// of the `g g H` tensor structure, in GeV^4.
pub fn tensor_square(mh: f64) -> f64 {
    mh.powi(4) / 64.0
}

/// `|a|^2 mH^4 / 64` for a coefficient `a` of the tensor structure.
pub fn squared(a: Complex<f64>, mh: f64) -> f64 {
    (a.re * a.re + a.im * a.im) * tensor_square(mh)
}

/// `2 Re(a conj(b)) mH^4 / 64` for two coefficients of the tensor structure.
pub fn interference(a: Complex<f64>, b: Complex<f64>, mh: f64) -> f64 {
    2.0 * (a.re * b.re + a.im * b.im) * tensor_square(mh)
}

fn check_scale(parameters: &Parameters, mu_r: f64, tolerance: f64, what: &str) -> Result<()> {
    let mh = parameters.mh();
    let deviation = (mh - mu_r).abs() / mh;
    if !(deviation <= tolerance) {
        return Err(Error::Unsupported(format!(
            "{what} is only available for muR = mH: muR = {mu_r} deviates from mH = {mh} by {deviation:e} (allowed {tolerance:e})"
        )));
    }
    Ok(())
}

fn check_ew_point(parameters: &Parameters, mu_r: f64) -> Result<()> {
    for (name, value, reference) in [
        ("mH", parameters.mh(), EW_MH),
        ("mW", parameters.mw(), EW_MW),
        ("mZ", parameters.mz(), EW_MZ),
    ] {
        let deviation = (value - reference).abs() / value;
        if !(deviation <= EW_MASS_TOLERANCE) {
            return Err(Error::Unsupported(format!(
                "the electroweak g g -> H constants exist only for mH = {EW_MH}, mW = {EW_MW}, mZ = {EW_MZ}: {name} = {value} deviates by {deviation:e} (allowed {EW_MASS_TOLERANCE:e}; the masses of the old electroweak code are SmInputs::electroweak_reference, --electroweak-reference on the command line)"
            )));
        }
    }
    check_scale(
        parameters,
        mu_r,
        EW_SCALE_TOLERANCE,
        "the electroweak g g -> H amplitude",
    )
}

/// The coefficient of the HEFT tree amplitude, `i CHEFT`.
pub fn heft_tree(parameters: &Parameters) -> Complex<f64> {
    Complex::new(0.0, parameters.cheft())
}

/// The coefficient of the HEFT one-loop amplitude at the requested order in `eps`
/// (module documentation). Requires `|muR - mH| <= 1e-4 mH`.
pub fn heft_one_loop(parameters: &Parameters, mu_r: f64, order: EpsOrder) -> Result<Complex<f64>> {
    check_scale(
        parameters,
        mu_r,
        HEFT_SCALE_TOLERANCE,
        "the HEFT one-loop g g -> H amplitude",
    )?;
    let pi = std::f64::consts::PI;
    Ok(match order {
        EpsOrder::Finite => {
            let b0 = 11.0 * CA / 3.0 - 2.0 * NF / 3.0;
            let form_factor = Complex::new(11.0 / 2.0 + CA * pi * pi / 2.0, b0 * pi / 2.0);
            let coupling =
                Complex::new(0.0, parameters.cheft() * parameters.alpha_s() / (2.0 * pi));
            times(coupling, form_factor)
        }
        // The old couplings of the poles, CHEFT aS/(4 pi) i, multiply vanishing constants.
        EpsOrder::SinglePole | EpsOrder::DoublePole => Complex::new(0.0, 0.0),
    })
}

/// The overall coupling of the electroweak two-loop amplitude,
/// `-i aEW^2 aS vev c_V / (64 pi sw2^2)`.
fn ew_coupling(parameters: &Parameters, boson: Boson) -> Complex<f64> {
    let v = parameters.values();
    let charge_factor = match boson {
        Boson::W => 4.0,
        Boson::Z => {
            2.0 / v.cw.powi(4) * (5.0 / 4.0 - 7.0 / 3.0 * v.sw2 + 22.0 / 9.0 * v.sw2 * v.sw2)
        }
    };
    Complex::new(
        0.0,
        -v.aew * v.aew * parameters.alpha_s() * v.vev
            / (64.0 * std::f64::consts::PI * v.sw2 * v.sw2)
            * charge_factor,
    )
}

fn two_loop_form_factor(boson: Boson) -> Complex<f64> {
    let a0 = constant(match boson {
        Boson::W => A0_WW,
        Boson::Z => A0_ZZ,
    });
    scaled(a0, -2.0 / (EW_MH * EW_MH) * TWO_LOOP_NORMALISATION)
}

/// The coefficient of the electroweak two-loop amplitude with the given boson. Returns
/// [`Error::Unsupported`] away from the mass point and scale of the hard-coded constants.
pub fn ew_two_loop(parameters: &Parameters, boson: Boson, mu_r: f64) -> Result<Complex<f64>> {
    check_ew_point(parameters, mu_r)?;
    Ok(times(
        ew_coupling(parameters, boson),
        two_loop_form_factor(boson),
    ))
}

/// The coefficient of the finite part of the electroweak three-loop amplitude with the
/// given boson. Returns [`Error::Unsupported`] away from the mass point and scale of the
/// hard-coded constants.
pub fn ew_three_loop(parameters: &Parameters, boson: Boson, mu_r: f64) -> Result<Complex<f64>> {
    check_ew_point(parameters, mu_r)?;
    let pi = std::f64::consts::PI;
    let finite = scaled(
        constant(match boson {
            Boson::W => ANLO_WW,
            Boson::Z => ANLO_ZZ,
        }),
        -2.0 / (EW_MH * EW_MH),
    );
    let matching = scaled(two_loop_form_factor(boson), CA * pi * pi / 2.0);
    let form_factor = Complex::new(finite.re + matching.re, finite.im + matching.im);
    let coupling = scaled(
        ew_coupling(parameters, boson),
        parameters.alpha_s() / (2.0 * pi),
    );
    Ok(times(coupling, form_factor))
}

/// `|HEFT tree|^2` in GeV^2: the old `g g > H GGHEFT^2==2 QCD^2==4`.
pub fn heft_born(parameters: &Parameters) -> f64 {
    squared(heft_tree(parameters), parameters.mh())
}

/// `2 Re(HEFT one loop conj(HEFT tree))` in GeV^2 at the requested order in `eps`: the
/// old `g g > H GGHEFT^2==2 QCD^2==6`.
pub fn heft_virtual(parameters: &Parameters, mu_r: f64, order: EpsOrder) -> Result<f64> {
    Ok(interference(
        heft_one_loop(parameters, mu_r, order)?,
        heft_tree(parameters),
        parameters.mh(),
    ))
}

/// `2 Re(EW two loops conj(HEFT tree))` in GeV^2: the old
/// `g g > H GGHEFT^2==1 GGHEW^2==1 QCD^2==4`, optionally restricted to one boson.
///
/// `loops` mirrors the old `n_loops_EW`: the Born-level interference contains the
/// two-loop amplitude only, so it is returned for [`EwLoops::TwoLoop`] and
/// [`EwLoops::Both`], and it is zero for [`EwLoops::ThreeLoop`], for which the old code
/// set the two-loop couplings to zero. The validity range (masses and `muR`) is checked
/// in every case.
pub fn ew_heft_born(
    parameters: &Parameters,
    mu_r: f64,
    bosons: EwBosons,
    loops: EwLoops,
) -> Result<f64> {
    check_ew_point(parameters, mu_r)?;
    if loops == EwLoops::ThreeLoop {
        return Ok(0.0);
    }
    let tree = heft_tree(parameters);
    let mut total = 0.0;
    for boson in bosons.list() {
        total += interference(
            ew_two_loop(parameters, *boson, mu_r)?,
            tree,
            parameters.mh(),
        );
    }
    Ok(total)
}

/// The old `g g > H GGHEFT^2==1 GGHEW^2==1 QCD^2==6`, optionally restricted to one boson:
///
/// ```text
/// 2 Re(EW three loops conj(HEFT tree))        if `loops` includes three loops
/// + 2 Re(EW two loops conj(HEFT one loop))    if `loops` includes two loops,
/// ```
///
/// in GeV^2. `order` selects the Laurent coefficient of the HEFT one-loop amplitude only,
/// exactly as the old parameter `eps_order_HEFT` did: the old code has no such switch for
/// the three-loop amplitude, whose finite part is always used. With
/// [`EpsOrder::SinglePole`] or [`EpsOrder::DoublePole`] the old code therefore returned
/// the first line rather than zero unless `n_loops_EW` was set to 2; this function
/// reproduces that. The pole coefficients of the complete virtual correction are zero in
/// the subtracted scheme.
pub fn ew_heft_virtual(
    parameters: &Parameters,
    mu_r: f64,
    bosons: EwBosons,
    loops: EwLoops,
    order: EpsOrder,
) -> Result<f64> {
    let mh = parameters.mh();
    let tree = heft_tree(parameters);
    let one_loop = heft_one_loop(parameters, mu_r, order)?;
    let mut total = 0.0;
    for boson in bosons.list() {
        if matches!(loops, EwLoops::ThreeLoop | EwLoops::Both) {
            total += interference(ew_three_loop(parameters, *boson, mu_r)?, tree, mh);
        }
        if matches!(loops, EwLoops::TwoLoop | EwLoops::Both) {
            total += interference(ew_two_loop(parameters, *boson, mu_r)?, one_loop, mh);
        }
    }
    Ok(total)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::params::{SmInputs, decimal};

    #[test]
    fn constants_are_the_old_ones_in_binary64() {
        // The literals are the digits of the old C++ source.
        #[allow(clippy::excessive_precision)]
        let expected = [
            (
                A0_ZZ,
                -0.86010579357833842705446467108391858030,
                -0.072301488703818874120152045090322314188,
            ),
            (
                A0_WW,
                -1.339616265073840926495167474486369107,
                -0.28786909875208879804457356859082370126,
            ),
            (
                ANLO_ZZ,
                -2.97580125634092878835130586898977665654,
                -41.19509385404224724165178749439486111,
            ),
            (
                ANLO_WW,
                -11.315570583184121341121574935828846867,
                -54.029894948618318637506676075420213247,
            ),
        ];
        for (pair, re, im) in expected {
            assert_eq!(constant(pair), Complex::new(re, im));
        }
        assert!((constant(A0_ZZ).re + 0.860105793578338).abs() < 1e-15);
    }

    #[test]
    fn pieces_scale_with_the_strong_coupling_as_documented() {
        let base = Parameters::new(SmInputs::electroweak_reference()).unwrap();
        let doubled = base.with_alpha_s(2.0 * base.alpha_s()).unwrap();
        let mu = base.mh();
        let ratio = |a: f64, b: f64| a / b;
        assert!((ratio(heft_born(&doubled), heft_born(&base)) - 4.0).abs() < 1e-14);
        assert!(
            (ratio(
                heft_virtual(&doubled, mu, EpsOrder::Finite).unwrap(),
                heft_virtual(&base, mu, EpsOrder::Finite).unwrap()
            ) - 8.0)
                .abs()
                < 1e-13
        );
        assert!(
            (ratio(
                ew_heft_born(&doubled, mu, EwBosons::Both, EwLoops::Both).unwrap(),
                ew_heft_born(&base, mu, EwBosons::Both, EwLoops::Both).unwrap()
            ) - 4.0)
                .abs()
                < 1e-13
        );
        assert!(
            (ratio(
                ew_heft_virtual(
                    &doubled,
                    mu,
                    EwBosons::Both,
                    EwLoops::Both,
                    EpsOrder::Finite
                )
                .unwrap(),
                ew_heft_virtual(&base, mu, EwBosons::Both, EwLoops::Both, EpsOrder::Finite)
                    .unwrap()
            ) - 8.0)
                .abs()
                < 1e-13
        );
    }

    #[test]
    fn selections_split_the_totals() {
        let p = Parameters::new(SmInputs::electroweak_reference()).unwrap();
        let mu = p.mh();
        let born = |b| ew_heft_born(&p, mu, b, EwLoops::Both).unwrap();
        assert!((born(EwBosons::W) + born(EwBosons::Z) - born(EwBosons::Both)).abs() < 1e-18);
        // n_loops_EW: the Born interference is the two-loop amplitude's; the old
        // n_loops_EW = 3 zeroed the two-loop couplings and with them this term.
        for bosons in [EwBosons::Both, EwBosons::W, EwBosons::Z] {
            assert_eq!(
                ew_heft_born(&p, mu, bosons, EwLoops::TwoLoop).unwrap(),
                ew_heft_born(&p, mu, bosons, EwLoops::Both).unwrap()
            );
            assert_eq!(
                ew_heft_born(&p, mu, bosons, EwLoops::ThreeLoop).unwrap(),
                0.0
            );
        }
        assert!(born(EwBosons::Both) > 0.0);
        // The validity range is enforced for every loop selection.
        assert!(ew_heft_born(&p, mu * 1.001, EwBosons::Both, EwLoops::ThreeLoop).is_err());
        let virt = |b, l, o| ew_heft_virtual(&p, mu, b, l, o).unwrap();
        let all = virt(EwBosons::Both, EwLoops::Both, EpsOrder::Finite);
        let by_boson = virt(EwBosons::W, EwLoops::Both, EpsOrder::Finite)
            + virt(EwBosons::Z, EwLoops::Both, EpsOrder::Finite);
        let by_loop = virt(EwBosons::Both, EwLoops::TwoLoop, EpsOrder::Finite)
            + virt(EwBosons::Both, EwLoops::ThreeLoop, EpsOrder::Finite);
        assert!((by_boson - all).abs() < 1e-18 && (by_loop - all).abs() < 1e-18);
        // The poles of the HEFT one-loop amplitude vanish; the old eps-order switch does
        // not act on the three-loop amplitude.
        assert_eq!(heft_virtual(&p, mu, EpsOrder::SinglePole).unwrap(), 0.0);
        assert_eq!(heft_virtual(&p, mu, EpsOrder::DoublePole).unwrap(), 0.0);
        assert_eq!(
            virt(EwBosons::Both, EwLoops::TwoLoop, EpsOrder::SinglePole),
            0.0
        );
        assert_eq!(
            virt(EwBosons::Both, EwLoops::Both, EpsOrder::DoublePole),
            virt(EwBosons::Both, EwLoops::ThreeLoop, EpsOrder::Finite)
        );
    }

    #[test]
    fn gluon_helicities_of_the_scalar() {
        let labels: Vec<String> = GgHHelicity::ALL.iter().map(ToString::to_string).collect();
        assert_eq!(labels, ["--", "-+", "+-", "++"]);
        for (index, h) in GgHHelicity::ALL.into_iter().enumerate() {
            assert_eq!(h.index(), index);
            assert_eq!(GgHHelicity::parse(&index.to_string()).unwrap(), h);
            assert_eq!(GgHHelicity::parse(&h.to_string()).unwrap(), h);
            assert_eq!(GgHHelicity::new(h.l1(), h.l2()).unwrap(), h);
        }
        let fractions: Vec<f64> = GgHHelicity::ALL.iter().map(|h| h.fraction()).collect();
        assert_eq!(fractions, [0.5, 0.0, 0.0, 0.5]);
        assert_eq!(fractions.iter().sum::<f64>(), 1.0);
        for bad in ["4", "+", "+-+", "ab", ""] {
            assert!(GgHHelicity::parse(bad).is_err(), "{bad}");
        }
        assert!(GgHHelicity::new(0, 1).is_err());
    }

    #[test]
    fn validity_range_is_enforced() {
        let p = Parameters::new(SmInputs::electroweak_reference()).unwrap();
        let mu = p.mh();
        // Scale: 1e-4 for HEFT, 1e-5 for the electroweak pieces.
        assert!(heft_one_loop(&p, mu * (1.0 + 5e-5), EpsOrder::Finite).is_ok());
        assert!(
            matches!(heft_one_loop(&p, mu * 1.001, EpsOrder::Finite), Err(Error::Unsupported(m)) if m.contains("muR"))
        );
        assert!(ew_two_loop(&p, Boson::W, mu * (1.0 + 5e-6)).is_ok());
        assert!(matches!(
            ew_two_loop(&p, Boson::W, mu * (1.0 + 5e-5)),
            Err(Error::Unsupported(_))
        ));
        assert!(matches!(
            ew_three_loop(&p, Boson::Z, 91.1876),
            Err(Error::Unsupported(_))
        ));
        assert!(heft_one_loop(&p, f64::NAN, EpsOrder::Finite).is_err());
        // Masses: a different Higgs, Z or (through aEWM1) W mass is rejected.
        let with = |change: &dyn Fn(&mut SmInputs)| {
            let mut inputs = SmInputs::electroweak_reference();
            change(&mut inputs);
            Parameters::new(inputs).unwrap()
        };
        let heavier = with(&|i| i.mh = decimal("126").unwrap());
        assert!(
            matches!(ew_heft_born(&heavier, heavier.mh(), EwBosons::Both, EwLoops::Both), Err(Error::Unsupported(m)) if m.contains("mH"))
        );
        assert!(heft_virtual(&heavier, heavier.mh(), EpsOrder::Finite).is_ok());
        let other_w = with(&|i| i.aewm1 = decimal("128").unwrap());
        assert!(
            matches!(ew_heft_born(&other_w, other_w.mh(), EwBosons::W, EwLoops::Both), Err(Error::Unsupported(m)) if m.contains("mW"))
        );
        let other_z = with(&|i| i.mz = decimal("91.5").unwrap());
        assert!(
            ew_heft_virtual(
                &other_z,
                other_z.mh(),
                EwBosons::Z,
                EwLoops::Both,
                EpsOrder::Finite
            )
            .is_err()
        );
        // The old plugin's param_card (aEWM1 = 132.2319, MW = 80.384994) is inside the
        // tolerance.
        let old_card = with(&|i| i.aewm1 = decimal("132.2319").unwrap());
        assert!(ew_heft_born(&old_card, old_card.mh(), EwBosons::Both, EwLoops::Both).is_ok());
    }
}
