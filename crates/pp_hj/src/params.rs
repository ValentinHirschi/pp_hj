//! Standard Model inputs, derived parameters and the coupling prefactors of the
//! contributions.
//!
//! # Scheme
//!
//! The inputs are those of the Standard Model UFO in the `(aEWM1, Gf, MZ)` scheme, plus
//! the masses that enter the process: `aEWM1`, `Gf`, `MZ`, `MH`, `MT`, `ymt` and `aS`
//! ([`SmInputs`]), and the bottom-quark mass `MB` and Yukawa mass `ymb` of the QCD pieces
//! ([`crate::qcd`]; `yb = sqrt(2) ymb / vev`, like `yt`). Every dependent quantity is taken from FeynKIT's bundled Standard Model
//! (`feynkit_model::Model::standard_model()`), extended by RustFlow with the effective
//! `g g g H` vertices of the old plugin
//! (`HiggsJetAmplitude::with_form_factor_vertices`): the model's own expressions for `MW`,
//! `sw2`, `cw`, `sw`, `ee`, `gw`, `vev`, `yt`, `G`, `CHEFT` and the effective couplings are
//! expanded down to the inputs and evaluated with Symbolica, at 64 guard bits above the
//! requested precision.
//!
//! ```text
//! aEW = 1/aEWM1,  MW^2 = MZ^2/2 + sqrt(MZ^4/4 - pi aEW MZ^2 / (sqrt(2) Gf)),  sw2 = 1 - MW^2/MZ^2,
//! ee = sqrt(4 pi aEW),  gw = ee/sw,  vev = 2 MW sw / ee,  yt = sqrt(2) ymt / vev,  G = sqrt(4 pi aS)
//! ```
//!
//! # Coupling prefactors
//!
//! The tensor coefficients of a contribution are `C_i = prefactor * F_i`, with the form
//! factors `F_i` in the normalisation documented in [`crate::types`]:
//!
//! ```text
//! Heft:     -1/2 CHEFT G,                 CHEFT = -aS / (3 pi vev)
//! TopLoop:   i (yt / sqrt(2)) G^3
//! EwW:       i/2 G^3 gw^3 MW
//! EwZ:       i/2 G^3 gw^3 MW (5/8 - 7 sw^2/6 + 11 sw^4/9) / cw^4
//! QCD:       i (y / sqrt(2)) G^(2L+1)        y = yt or yb, L = 1 or 2 loops
//! ```
//!
//! They are proportional to `aS^(3/2)`, except the two-loop QCD pieces (`aS^(5/2)`,
//! [`Contribution::alpha_s_power_halves`]). [`Parameters`] stores them divided by that
//! power, so changing the strong coupling per phase-space point costs one square root
//! ([`Parameters::prefactor_with_alpha_s`]).
//!
//! # Exact inputs
//!
//! Inputs are stored as exact rationals. A binary64 input is read as the shortest decimal
//! that round-trips to it (`91.1876` means `911876/10000`), so that higher-precision
//! evaluations refer to the decimal number the user wrote.

use std::collections::HashMap;
use std::str::FromStr;
use std::sync::OnceLock;

use feynkit_model::Model;
use symbolica::atom::{Atom, AtomCore};
use symbolica::domains::float::{Complex, Float, FloatLike, Real};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;
use symbolica::symbol;
use symbolica_amflow::gg_hg::amplitude::HiggsJetAmplitude;

use crate::kinematics::Scalar;
use crate::{Contribution, Error, Result};

/// Guard bits added to the requested precision when model expressions are evaluated.
const GUARD_BITS: u32 = 64;

/// Largest accepted `|exponent - number of fraction digits|` of a decimal: the power of
/// ten that [`decimal`] builds. Every binary64 number, including the subnormals, has a
/// shortest decimal well inside this range.
pub const MAX_DECIMAL_SCALE: u64 = 400;

/// Parse a decimal number such as `91.1876`, `-3`, `1.16639e-5` or `1E3` into the exact
/// rational it denotes.
///
/// The power of ten implied by the exponent and the fraction digits is limited to
/// [`MAX_DECIMAL_SCALE`] in absolute value, so that input such as `1e999999999999`
/// is rejected with [`Error::InvalidInput`] instead of exhausting memory.
pub fn decimal(text: &str) -> Result<Rational> {
    let invalid = || Error::InvalidInput(format!("'{text}' is not a decimal number"));
    let trimmed = text.trim();
    let (mantissa, exponent) = match trimmed.find(['e', 'E']) {
        Some(position) => {
            let exponent: i64 = trimmed[position + 1..].parse().map_err(|_| invalid())?;
            (&trimmed[..position], exponent)
        }
        None => (trimmed, 0),
    };
    let (negative, unsigned) = match mantissa.strip_prefix('-') {
        Some(rest) => (true, rest),
        None => (false, mantissa.strip_prefix('+').unwrap_or(mantissa)),
    };
    let (integer, fraction) = unsigned.split_once('.').unwrap_or((unsigned, ""));
    if integer.is_empty() && fraction.is_empty()
        || !integer
            .bytes()
            .chain(fraction.bytes())
            .all(|b| b.is_ascii_digit())
    {
        return Err(invalid());
    }
    let scale = i64::try_from(fraction.len())
        .ok()
        .and_then(|digits| exponent.checked_sub(digits))
        .ok_or_else(invalid)?;
    if scale.unsigned_abs() > MAX_DECIMAL_SCALE {
        return Err(Error::InvalidInput(format!(
            "'{text}' needs the power of ten 10^{scale}, beyond the accepted 10^(+-{MAX_DECIMAL_SCALE})"
        )));
    }
    let digits = format!("{integer}{fraction}");
    let numerator = Integer::from_str(&digits).map_err(|_| invalid())?;
    let ten = Rational::from(10_i64);
    let power = ten.pow(scale.unsigned_abs());
    let mut value = Rational::from(&numerator);
    if scale >= 0 {
        value = value * &power;
    } else {
        value = value / &power;
    }
    Ok(if negative { -value } else { value })
}

/// The shortest decimal that round-trips to `value`, as an exact rational.
pub fn decimal_from_f64(value: f64) -> Result<Rational> {
    if !value.is_finite() {
        return Err(Error::InvalidInput(format!(
            "a parameter must be finite, got {value}"
        )));
    }
    decimal(&format!("{value:e}"))
}

/// The independent Standard Model inputs, as exact rationals (GeV for masses, GeV^-2 for
/// `gf`).
#[derive(Clone, Debug, PartialEq)]
pub struct SmInputs {
    /// Inverse electromagnetic coupling `aEWM1`.
    pub aewm1: Rational,
    /// Fermi constant `Gf`.
    pub gf: Rational,
    /// Z-boson mass `MZ`.
    pub mz: Rational,
    /// Higgs-boson mass `MH`.
    pub mh: Rational,
    /// Top-quark mass `MT` (the mass in the loop of [`Contribution::TopLoop`]).
    pub mt: Rational,
    /// Top-quark Yukawa mass `ymt` (enters the coupling `yt`).
    pub ymt: Rational,
    /// Reference strong coupling `aS`.
    pub alpha_s: Rational,
    /// Bottom-quark mass `MB` (the mass in the bottom loop of the QCD pieces).
    pub mb: Rational,
    /// Bottom-quark Yukawa mass `ymb` (enters the coupling `yb`).
    pub ymb: Rational,
}

/// The top-quark mass of the QCD boundary grid and the default `MT = ymt`:
/// `125 sqrt(23/12)` GeV, so that `mt^2 / mH^2 = 23/12` with `MH = 125`, as 40 significant
/// digits.
///
/// The grid's records use the exact ratio (`mH^2/mt^2 = 12/23`, `MT^2 = 359375/12 GeV^2`).
/// The inputs of pp_hj are exact rationals and cannot hold the square root, so the default
/// is the exact value rounded to 40 digits: its `mt^2/mH^2` is `23/12` to `1e-39`, far below
/// the 25 to 30 significant digits of the grid, and [`SmInputs::top_on_qcd_grid`]
/// recognises it (any `MT` within [`QCD_GRID_RATIO_TOLERANCE`] of the exact ratio) as the
/// grid's mass.
pub const QCD_GRID_MT: &str = "173.0546638107932260955054738522394168798";

/// The bottom-quark mass of the QCD boundary grid and the default `MB = ymb`: `4.2 = 21/5`
/// GeV exactly (`mH^2/mb^2 = 390625/441`).
pub const QCD_GRID_MB: &str = "4.2";

/// The Higgs mass of the QCD boundary grid and the default `MH`: `125` GeV exactly.
pub const QCD_GRID_MH: &str = "125";

/// `mt^2 / mH^2` of the QCD boundary grid, `23/12`, as (numerator, denominator).
pub const QCD_GRID_MT2_OVER_MH2: (i64, i64) = (23, 12);

/// `mb^2 / mH^2` of the QCD boundary grid, `441/390625`, as (numerator, denominator).
pub const QCD_GRID_MB2_OVER_MH2: (i64, i64) = (441, 390_625);

/// The largest relative distance of `m^2/mH^2` from the grid's exact ratio at which
/// [`SmInputs::top_on_qcd_grid`] and [`SmInputs::bottom_on_qcd_grid`] recognise a mass as
/// the grid's (the 40-digit [`QCD_GRID_MT`] is `2e-40` away).
pub const QCD_GRID_RATIO_TOLERANCE: f64 = 1e-35;

impl SmInputs {
    /// Build the inputs from decimal strings, in the order
    /// `aEWM1, Gf, MZ, MH, MT, ymt, aS`; `MB` and `ymb` take their default `4.2`
    /// (change them with [`Self::with_bottom`]).
    pub fn from_decimals(values: [&str; 7]) -> Result<Self> {
        let [aewm1, gf, mz, mh, mt, ymt, alpha_s] = values;
        Ok(Self {
            aewm1: decimal(aewm1)?,
            gf: decimal(gf)?,
            mz: decimal(mz)?,
            mh: decimal(mh)?,
            mt: decimal(mt)?,
            ymt: decimal(ymt)?,
            alpha_s: decimal(alpha_s)?,
            mb: decimal(QCD_GRID_MB)?,
            ymb: decimal(QCD_GRID_MB)?,
        })
    }

    /// Build the inputs from binary64 numbers, each read as its shortest round-trip
    /// decimal, in the order `aEWM1, Gf, MZ, MH, MT, ymt, aS`; `MB = ymb = 4.2`.
    pub fn from_f64(values: [f64; 7]) -> Result<Self> {
        let [aewm1, gf, mz, mh, mt, ymt, alpha_s] = values;
        Ok(Self {
            aewm1: decimal_from_f64(aewm1)?,
            gf: decimal_from_f64(gf)?,
            mz: decimal_from_f64(mz)?,
            mh: decimal_from_f64(mh)?,
            mt: decimal_from_f64(mt)?,
            ymt: decimal_from_f64(ymt)?,
            alpha_s: decimal_from_f64(alpha_s)?,
            mb: decimal(QCD_GRID_MB)?,
            ymb: decimal(QCD_GRID_MB)?,
        })
    }

    /// The same inputs with another bottom mass `MB` and Yukawa mass `ymb` (decimals).
    pub fn with_bottom(mut self, mb: &str, ymb: &str) -> Result<Self> {
        self.mb = decimal(mb)?;
        self.ymb = decimal(ymb)?;
        Ok(self)
    }

    /// The one default parameter set of pp_hj (Rust, command line and Python alike, for
    /// every term): the masses of the QCD boundary grid, `MH = 125`,
    /// `MT = ymt = 125 sqrt(23/12)` ([`QCD_GRID_MT`]) and `MB = ymb = 4.2`, with the
    /// electroweak inputs `aEWM1 = 132.2319487142026`, `Gf = 1.16639e-5`, `MZ = 91.1876`
    /// (which give `MW = 80.385` to better than 1e-15) and `aS = 0.118`.
    ///
    /// Default QCD evaluations thus sit on the QCD grid. The electroweak bank was built at
    /// `MH = 125.09` ([`Self::electroweak_reference`]): at `MH = 125` the electroweak engine
    /// also transports in the mass ratio `mH^2/mV^2` (DOCUMENTATION.md has the cost).
    pub fn pp_hj_default() -> Self {
        Self::from_decimals([
            "132.2319487142026",
            "1.16639e-5",
            "91.1876",
            QCD_GRID_MH,
            QCD_GRID_MT,
            QCD_GRID_MT,
            "0.118",
        ])
        .expect("the built-in default inputs are valid decimals")
    }

    /// The masses of the old electroweak code and of the shipped electroweak bank:
    /// [`Self::pp_hj_default`] with `MH = 125.09` and `MT = ymt = 173`. Its `MH^2/MW^2` and
    /// `MH^2/MZ^2` agree with the rational ratios 13074/5399 and 14631/7775 of the bank to
    /// 7.3e-10 and 3.3e-9. The old electroweak plugin's own card also truncates `aEWM1` to
    /// `132.2319` (`MW = 80.38499404477372`).
    pub fn electroweak_reference() -> Self {
        Self {
            mh: decimal("125.09").expect("a decimal"),
            mt: decimal("173").expect("a decimal"),
            ymt: decimal("173").expect("a decimal"),
            ..Self::pp_hj_default()
        }
    }

    /// Whether `mt^2/mH^2` is the QCD grid's `23/12` (to [`QCD_GRID_RATIO_TOLERANCE`],
    /// in exact arithmetic), so that the top-mass records of the grid apply as they are.
    pub fn top_on_qcd_grid(&self) -> bool {
        on_grid(&self.mt, &self.mh, QCD_GRID_MT2_OVER_MH2)
    }

    /// Whether `mb^2/mH^2` is the QCD grid's `441/390625` (to
    /// [`QCD_GRID_RATIO_TOLERANCE`], in exact arithmetic).
    pub fn bottom_on_qcd_grid(&self) -> bool {
        on_grid(&self.mb, &self.mh, QCD_GRID_MB2_OVER_MH2)
    }

    /// The inputs with their model names.
    fn named(&self) -> [(&'static str, &Rational); 9] {
        [
            ("aEWM1", &self.aewm1),
            ("Gf", &self.gf),
            ("MZ", &self.mz),
            ("MH", &self.mh),
            ("MT", &self.mt),
            ("ymt", &self.ymt),
            ("aS", &self.alpha_s),
            ("MB", &self.mb),
            ("ymb", &self.ymb),
        ]
    }
}

impl Default for SmInputs {
    fn default() -> Self {
        Self::pp_hj_default()
    }
}

/// Whether `m^2 / mh^2` lies within [`QCD_GRID_RATIO_TOLERANCE`] of the exact `ratio`.
fn on_grid(m: &Rational, mh: &Rational, ratio: (i64, i64)) -> bool {
    if mh.is_zero() {
        return false;
    }
    let exact = Rational::from(ratio);
    let requested = m.clone() * m / (mh.clone() * mh);
    let tolerance = Rational::try_from(QCD_GRID_RATIO_TOLERANCE).expect("a finite tolerance");
    ((requested - &exact) / &exact).abs() <= tolerance
}

/// Inputs and derived electroweak parameters at one working precision. None of them
/// depends on the strong coupling.
#[derive(Clone, Debug, PartialEq)]
pub struct DerivedParameters<T> {
    /// Input `aEWM1`.
    pub aewm1: T,
    /// Input `Gf` in GeV^-2.
    pub gf: T,
    /// Input `MZ` in GeV.
    pub mz: T,
    /// Input `MH` in GeV.
    pub mh: T,
    /// Input `MT` in GeV.
    pub mt: T,
    /// Input `ymt` in GeV.
    pub ymt: T,
    /// `aEW = 1/aEWM1`.
    pub aew: T,
    /// W-boson mass in GeV.
    pub mw: T,
    /// `sw2 = 1 - MW^2/MZ^2`.
    pub sw2: T,
    /// Sine of the weak mixing angle.
    pub sw: T,
    /// Cosine of the weak mixing angle.
    pub cw: T,
    /// Electromagnetic coupling `ee = sqrt(4 pi aEW)`.
    pub ee: T,
    /// Weak coupling `gw = ee/sw`.
    pub gw: T,
    /// Vacuum expectation value `vev = 2 MW sw / ee` in GeV.
    pub vev: T,
    /// Top Yukawa coupling `yt = sqrt(2) ymt / vev`.
    pub yt: T,
    /// Input `MB` in GeV.
    pub mb: T,
    /// Input `ymb` in GeV.
    pub ymb: T,
    /// Bottom Yukawa coupling `yb = sqrt(2) ymb / vev`.
    pub yb: T,
}

/// Model names of the derived parameters, in the order they are evaluated.
const DERIVED_NAMES: [&str; 9] = ["aEW", "MW", "sw2", "sw", "cw", "ee", "gw", "vev", "yt"];

/// Number of contributions, the length of the prefactor tables.
const SLOTS: usize = 11;

/// Position of a contribution in the prefactor tables.
const fn slot(contribution: Contribution) -> usize {
    match contribution {
        Contribution::Heft => 0,
        Contribution::TopLoop => 1,
        Contribution::EwW => 2,
        Contribution::EwZ => 3,
        Contribution::BottomLoop => 4,
        Contribution::TopTwoLoopQcd => 5,
        Contribution::TopTwoLoopTopBubble => 6,
        Contribution::TopTwoLoopBottomBubble => 7,
        Contribution::BottomTwoLoopQcd => 8,
        Contribution::BottomTwoLoopBottomBubble => 9,
        Contribution::BottomTwoLoopTopBubble => 10,
    }
}

/// The expressions taken from the extended FeynKIT model, in terms of the input symbols
/// `UFO::aEWM1`, `UFO::Gf`, `UFO::MZ`, `UFO::MH`, `UFO::MT`, `UFO::ymt` and `UFO::aS`.
struct ModelExpressions {
    /// The parameters of [`DERIVED_NAMES`].
    derived: [Atom; 9],
    /// Coupling prefactors, indexed by [`slot`].
    prefactors: [Atom; SLOTS],
    /// The prefactors divided by their power of `aS`; free of `aS`.
    stripped: [Atom; SLOTS],
}

fn ufo(name: &str) -> Atom {
    Atom::var(symbol!(&format!("UFO::{name}")))
}

fn model_error(error: impl std::fmt::Display) -> Error {
    Error::InvalidInput(format!("FeynKIT model: {error}"))
}

fn build_model_expressions() -> Result<ModelExpressions> {
    crate::data::install();
    let model = HiggsJetAmplitude::with_form_factor_vertices(&Model::standard_model())?;
    let expand = |expression: &Atom| model.expand_parameters(expression).map_err(model_error);

    let derived = DERIVED_NAMES
        .iter()
        .map(|name| {
            model.parameter(name).map_err(model_error)?;
            expand(&ufo(name))
        })
        .collect::<Result<Vec<_>>>()?
        .try_into()
        .expect("nine derived parameters");

    // The coefficient of the i-th tensor structure is `coupling_i`; setting the form
    // factor to one leaves the prefactor, which must be the same for all four structures.
    let prefactor_of = |vertex: &str, unit: &dyn Fn(usize, &Atom) -> Atom| -> Result<Atom> {
        let mut found: Option<Atom> = None;
        for index in 1..=4 {
            let name = format!("{vertex}_C{index}");
            let coupling = &model.coupling(&name).map_err(model_error)?.expression;
            let prefactor = expand(&unit(index, coupling))?;
            match &found {
                None => found = Some(prefactor),
                Some(first) if *first == prefactor => {}
                Some(_) => {
                    return Err(Error::InvalidInput(format!(
                        "the couplings of vertex {vertex} do not share one prefactor"
                    )));
                }
            }
        }
        Ok(found.expect("four couplings were inspected"))
    };
    let heft = prefactor_of("GGGH_HEFT", &|index, coupling| {
        coupling
            .replace(ufo(&format!("GGGH_HEFT_ForFac{index}")))
            .with(Atom::num(1))
    })?;
    let electroweak = |tag: &'static str| {
        prefactor_of(tag, &move |index, coupling| {
            coupling
                .replace(ufo(&format!("{tag}_ForFac{index}_RE")))
                .with(Atom::num(1))
                .replace(ufo(&format!("{tag}_ForFac{index}_IM")))
                .with(Atom::Zero)
        })
    };
    let ew_w = electroweak("GGGHEWWW")?;
    let ew_z = electroweak("GGGHEWZZ")?;
    // The old model's `AllGGGHQCDCoup`; the effective top-loop vertex is not part of
    // RustFlow's vertex document, the parameters `yt` and `G` are the model's.
    let top = expand(&(Atom::i() * ufo("yt") * ufo("G").pow(3) / Atom::num(2).sqrt()))?;
    // The QCD pieces: i (y/sqrt2) G^(2L+1) with y = yt or yb = yt ymb / ymt (`ymb` is an
    // input symbol, multiplied after the expansion of the model parameters).
    let qcd = |contribution: Contribution| -> Result<Atom> {
        let power = contribution.alpha_s_power_halves() as i64;
        let base = expand(&(Atom::i() * ufo("yt") * ufo("G").pow(power) / Atom::num(2).sqrt()))?;
        Ok(match contribution.yukawa() {
            Some(crate::types::HeavyQuark::Bottom) => base * ufo("ymb") / ufo("ymt"),
            _ => base,
        })
    };
    let mut prefactors: Vec<Atom> = vec![heft, top, ew_w, ew_z];
    for contribution in &Contribution::ALL[4..] {
        prefactors.push(qcd(*contribution)?);
    }
    let prefactors: [Atom; SLOTS] = prefactors.try_into().expect("one prefactor per slot");
    let alpha_s = ufo("aS");
    let stripped: [Atom; SLOTS] = std::array::from_fn(|i| {
        let halves = Contribution::ALL[i].alpha_s_power_halves() as i64;
        &prefactors[i] * &alpha_s.pow(Atom::num(Rational::from((-halves, 2_i64))))
    });
    if stripped.iter().any(|atom| atom.contains(alpha_s.as_view())) {
        return Err(Error::InvalidInput(
            "a coupling prefactor is not proportional to its power of aS".into(),
        ));
    }
    Ok(ModelExpressions {
        derived,
        prefactors,
        stripped,
    })
}

fn model_expressions() -> Result<&'static ModelExpressions> {
    static EXPRESSIONS: OnceLock<std::result::Result<ModelExpressions, String>> = OnceLock::new();
    EXPRESSIONS
        .get_or_init(|| build_model_expressions().map_err(|error| error.to_string()))
        .as_ref()
        .map_err(|message| Error::InvalidInput(message.clone()))
}

/// Evaluate a model expression at the given inputs with `bits` binary digits.
fn evaluate(expression: &Atom, inputs: &SmInputs, bits: u32) -> Result<Complex<Float>> {
    let zero = Float::with_val(bits, 0);
    let values: HashMap<Atom, Complex<Float>> = inputs
        .named()
        .into_iter()
        .map(|(name, value)| {
            (
                ufo(name),
                Complex::new(value.to_multi_prec_float(bits), zero.clone()),
            )
        })
        .collect();
    let value = expression
        .evaluate_with_prec(&values, bits)
        .map_err(|error| {
            Error::InvalidInput(format!("cannot evaluate a model expression: {error}"))
        })?;
    if !value.re.is_finite() || !value.im.is_finite() {
        return Err(Error::InvalidInput(
            "the Standard Model inputs give a non-finite derived parameter".into(),
        ));
    }
    Ok(value)
}

/// Convert an MPFR number to another scalar type at the precision of `representative`.
fn convert<T: Scalar>(value: &Float, representative: &T) -> T {
    representative.from_rational(&value.to_rational())
}

/// The Standard Model parameters of one run: exact inputs, binary64 derived values and
/// the coupling prefactors of the four contributions.
///
/// # Threads and the Symbolica licence
///
/// Construction ([`Parameters::new`], [`Parameters::default`]) and the higher-precision
/// accessors ([`Parameters::values_at`], [`Parameters::stripped_prefactor_at`],
/// [`Parameters::prefactor_at`], [`Parameters::prefactor_expression`],
/// [`Parameters::prefactor_from_expression`]) evaluate symbolic model expressions with
/// Symbolica. Without a licence (`SYMBOLICA_LICENSE`) Symbolica allows one thread to do
/// so; these methods therefore pass [`crate::symbolic_guard::enter`] first and return
/// [`Error::Unsupported`] on any other thread than the owner of the restricted state
/// (the constructors that cannot fail panic with that message) instead of letting
/// Symbolica abort the process. Derive the parameters once (for example at start-up)
/// and clone them: a clone, the binary64 accessors ([`Parameters::prefactor`],
/// [`Parameters::prefactor_with_alpha_s`], ...) and everything [`crate::matrix_element`]
/// evaluates with the HEFT and top-loop providers use no symbolic kernel and work on any
/// thread without a licence. For a higher-precision prefactor at many strong couplings,
/// call [`Parameters::stripped_prefactor_at`] once and multiply by `aS^(3/2)`.
#[derive(Clone, Debug)]
pub struct Parameters {
    inputs: SmInputs,
    values: DerivedParameters<f64>,
    /// Prefactors divided by their power of `aS`, indexed by [`slot`].
    stripped: [Complex<f64>; SLOTS],
    alpha_s: f64,
}

impl Parameters {
    /// Derive all parameters from the inputs.
    ///
    /// Fails if an input is not positive (`MB` and `ymb` may be zero: no bottom loop, no
    /// bottom Yukawa coupling) or if the inputs do not admit a real W mass below the Z mass.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] as above; [`Error::Unsupported`] without a Symbolica
    /// licence on a thread other than the owner of the restricted state
    /// ([`crate::symbolic_guard`]).
    pub fn new(inputs: SmInputs) -> Result<Self> {
        for (name, value) in inputs.named() {
            let may_vanish = matches!(name, "MB" | "ymb");
            if may_vanish && value.is_zero() {
                continue;
            }
            if !(*value > Rational::zero()) {
                return Err(Error::InvalidInput(format!(
                    "the input {name} must be positive{}, got {value}",
                    if may_vanish { " or zero" } else { "" }
                )));
            }
        }
        crate::symbolic_guard::enter("deriving the Standard Model parameters")?;
        let representative = 0.0_f64;
        let values = Self::derive(&inputs, &representative)?;
        let expressions = model_expressions()?;
        let bits = representative.get_precision() + GUARD_BITS;
        let mut stripped = [Complex::new(0.0, 0.0); SLOTS];
        for (value, expression) in stripped.iter_mut().zip(&expressions.stripped) {
            *value = evaluate(expression, &inputs, bits)?.to_f64();
        }
        let alpha_s = inputs.alpha_s.to_f64();
        Ok(Self {
            inputs,
            values,
            stripped,
            alpha_s,
        })
    }

    fn derive<T: Scalar>(inputs: &SmInputs, representative: &T) -> Result<DerivedParameters<T>> {
        let expressions = model_expressions()?;
        let bits = representative.get_precision() + GUARD_BITS;
        let mut derived = Vec::with_capacity(DERIVED_NAMES.len());
        for (name, expression) in DERIVED_NAMES.iter().zip(&expressions.derived) {
            let value = evaluate(expression, inputs, bits)?;
            // A complex W mass (negative discriminant) shows up as an imaginary part.
            let tiny =
                Float::with_val(bits, 1) / &Float::with_val(bits, 2).pow(u64::from(bits / 2));
            if value.im.norm() > tiny {
                return Err(Error::InvalidInput(format!(
                    "the inputs aEWM1, Gf and MZ give a complex {name}: no real W mass exists"
                )));
            }
            derived.push(value.re);
        }
        let [aew, mw, sw2, sw, cw, ee, gw, vev, yt]: [Float; 9] =
            derived.try_into().expect("nine derived parameters");
        let zero = Float::with_val(bits, 0);
        if !(mw > zero) || !(sw2 > zero) || !(sw2 < Float::with_val(bits, 1)) {
            return Err(Error::InvalidInput(format!(
                "the inputs give MW = {mw} and sw2 = {sw2}, outside 0 < sw2 < 1"
            )));
        }
        let input = |value: &Rational| representative.from_rational(value);
        let yb = Float::with_val(bits, 2).sqrt() * &inputs.ymb.to_multi_prec_float(bits) / &vev;
        Ok(DerivedParameters {
            aewm1: input(&inputs.aewm1),
            gf: input(&inputs.gf),
            mz: input(&inputs.mz),
            mh: input(&inputs.mh),
            mt: input(&inputs.mt),
            ymt: input(&inputs.ymt),
            aew: convert(&aew, representative),
            mw: convert(&mw, representative),
            sw2: convert(&sw2, representative),
            sw: convert(&sw, representative),
            cw: convert(&cw, representative),
            ee: convert(&ee, representative),
            gw: convert(&gw, representative),
            vev: convert(&vev, representative),
            yt: convert(&yt, representative),
            mb: input(&inputs.mb),
            ymb: input(&inputs.ymb),
            yb: convert(&yb, representative),
        })
    }

    /// The exact inputs.
    pub fn inputs(&self) -> &SmInputs {
        &self.inputs
    }

    /// Inputs and derived parameters in binary64 (rounded from a
    /// higher-precision evaluation).
    pub fn values(&self) -> &DerivedParameters<f64> {
        &self.values
    }

    /// Inputs and derived parameters at the precision of `representative` (any value of
    /// the target type; for Symbolica's `Float` its precision is the one used).
    ///
    /// # Errors
    /// [`Error::Unsupported`] without a Symbolica licence on a thread other than the owner
    /// of the restricted state ([`crate::symbolic_guard`]).
    pub fn values_at<T: Scalar>(&self, representative: &T) -> Result<DerivedParameters<T>> {
        crate::symbolic_guard::enter("evaluating the parameters at higher precision")?;
        Self::derive(&self.inputs, representative)
    }

    /// Higgs-boson mass in GeV.
    pub fn mh(&self) -> f64 {
        self.values.mh
    }

    /// Squared Higgs-boson mass in GeV^2.
    pub fn mh2(&self) -> f64 {
        self.values.mh * self.values.mh
    }

    /// The exact squared Higgs mass of the inputs (`MH^2`, not its binary64 [`Self::mh2`])
    /// as a double-double `(high, low, low_error)`: `MH^2 = high + low + d` with
    /// `|d| <= low_error` (a few units of roundoff of `low`, at most about `1e-28` of
    /// `MH^2`). [`crate::Calculator::invariants`] completes `u = MH^2 - s - t` with it
    /// ([`crate::kinematics::closing_invariant`]).
    pub fn mh2_parts(&self) -> (f64, f64, f64) {
        let exact = &self.inputs.mh * &self.inputs.mh;
        let high = exact.to_f64();
        let low = match Rational::try_from(high) {
            Ok(high) => (&exact - &high).to_f64(),
            Err(_) => return (high, 0.0, f64::INFINITY),
        };
        // `Rational::to_f64` divides the binary64 roundings of numerator and denominator
        // (or rounds an MPFR quotient): three roundings at most.
        (high, low, 4.0 * f64::EPSILON * low.abs())
    }

    /// W-boson mass in GeV.
    pub fn mw(&self) -> f64 {
        self.values.mw
    }

    /// Z-boson mass in GeV.
    pub fn mz(&self) -> f64 {
        self.values.mz
    }

    /// Top-quark mass in GeV.
    pub fn mt(&self) -> f64 {
        self.values.mt
    }

    /// Bottom-quark mass in GeV.
    pub fn mb(&self) -> f64 {
        self.values.mb
    }

    /// Vacuum expectation value in GeV.
    pub fn vev(&self) -> f64 {
        self.values.vev
    }

    /// The reference strong coupling: the input `aS` unless changed by
    /// [`Self::set_alpha_s`].
    pub fn alpha_s(&self) -> f64 {
        self.alpha_s
    }

    /// Change the reference strong coupling. Nothing is re-derived: only `aS` itself and
    /// the `aS^(3/2)` of the prefactors depend on it.
    pub fn set_alpha_s(&mut self, alpha_s: f64) -> Result<()> {
        if !(alpha_s > 0.0) || !alpha_s.is_finite() {
            return Err(Error::InvalidInput(format!(
                "the strong coupling must be positive and finite, got {alpha_s}"
            )));
        }
        self.inputs.alpha_s = decimal_from_f64(alpha_s)?;
        self.alpha_s = alpha_s;
        Ok(())
    }

    /// A copy with another reference strong coupling.
    pub fn with_alpha_s(&self, alpha_s: f64) -> Result<Self> {
        let mut copy = self.clone();
        copy.set_alpha_s(alpha_s)?;
        Ok(copy)
    }

    /// Strong coupling constant `G = sqrt(4 pi aS)` at the reference `aS`.
    pub fn g(&self) -> f64 {
        (4.0 * std::f64::consts::PI * self.alpha_s).sqrt()
    }

    /// The HEFT Wilson coefficient `CHEFT = -aS / (3 pi vev)` at the reference `aS`, in
    /// GeV^-1.
    pub fn cheft(&self) -> f64 {
        -self.alpha_s / (3.0 * std::f64::consts::PI * self.values.vev)
    }

    /// The coupling prefactor of a contribution divided by its power of `aS`
    /// ([`Contribution::alpha_s_power_halves`]).
    pub fn stripped_prefactor(&self, contribution: Contribution) -> Complex<f64> {
        self.stripped[slot(contribution)]
    }

    /// The coupling prefactor of a contribution at the reference strong coupling.
    pub fn prefactor(&self, contribution: Contribution) -> Complex<f64> {
        self.prefactor_with_alpha_s(contribution, self.alpha_s)
    }

    /// The coupling prefactor of a contribution at the given strong coupling. This is the
    /// per-phase-space-point entry: one square root and two multiplications.
    #[inline]
    pub fn prefactor_with_alpha_s(&self, contribution: Contribution, alpha_s: f64) -> Complex<f64> {
        let power = alpha_s_power(alpha_s, contribution.alpha_s_power_halves());
        let stripped = &self.stripped[slot(contribution)];
        Complex::new(stripped.re * power, stripped.im * power)
    }

    /// The coupling prefactor of a contribution divided by its power of `aS`, at the
    /// precision of `representative` (its value does not matter).
    ///
    /// # Errors
    /// [`Error::Unsupported`] without a Symbolica licence on a thread other than the owner
    /// of the restricted state ([`crate::symbolic_guard`]).
    pub fn stripped_prefactor_at<T: Scalar>(
        &self,
        contribution: Contribution,
        representative: &T,
    ) -> Result<Complex<T>> {
        crate::symbolic_guard::enter("evaluating a coupling prefactor at higher precision")?;
        let expressions = model_expressions()?;
        let bits = representative.get_precision() + GUARD_BITS;
        let value = evaluate(
            &expressions.stripped[slot(contribution)],
            &self.inputs,
            bits,
        )?;
        Ok(Complex::new(
            convert(&value.re, representative),
            convert(&value.im, representative),
        ))
    }

    /// The coupling prefactor of a contribution at the strong coupling `alpha_s`, at the
    /// precision of `alpha_s`: [`Self::stripped_prefactor_at`] (a symbolic evaluation)
    /// times the power of `alpha_s`. For many couplings, call that once and multiply.
    ///
    /// # Errors
    /// As [`Self::stripped_prefactor_at`].
    pub fn prefactor_at<T: Scalar>(
        &self,
        contribution: Contribution,
        alpha_s: &T,
    ) -> Result<Complex<T>> {
        let stripped = self.stripped_prefactor_at(contribution, alpha_s)?;
        let mut power = alpha_s.clone() * &alpha_s.sqrt();
        for _ in 0..(contribution.alpha_s_power_halves().saturating_sub(3) / 2) {
            power = power * alpha_s;
        }
        Ok(Complex::new(stripped.re * &power, stripped.im * &power))
    }

    /// The model's symbolic expression of a coupling prefactor in terms of the input
    /// symbols `UFO::aEWM1`, `UFO::Gf`, `UFO::MZ`, `UFO::ymt` and `UFO::aS`.
    ///
    /// # Errors
    /// As [`Self::stripped_prefactor_at`].
    pub fn prefactor_expression(contribution: Contribution) -> Result<Atom> {
        crate::symbolic_guard::enter("building a coupling prefactor expression")?;
        Ok(model_expressions()?.prefactors[slot(contribution)].clone())
    }

    /// Evaluate [`Self::prefactor_expression`] at the exact inputs (including the input
    /// `aS`) with `bits` binary digits, without using the `aS^(3/2)` factorisation.
    ///
    /// # Errors
    /// As [`Self::stripped_prefactor_at`].
    pub fn prefactor_from_expression(
        &self,
        contribution: Contribution,
        bits: u32,
    ) -> Result<Complex<Float>> {
        crate::symbolic_guard::enter("evaluating a coupling prefactor expression")?;
        evaluate(
            &model_expressions()?.prefactors[slot(contribution)],
            &self.inputs,
            bits + GUARD_BITS,
        )
    }
}

/// `aS^(halves/2)` for odd `halves >= 3`, the per-point power of a coupling prefactor.
#[inline]
pub fn alpha_s_power(alpha_s: f64, halves: u32) -> f64 {
    let mut power = alpha_s * alpha_s.sqrt();
    let mut remaining = halves.saturating_sub(3);
    while remaining >= 2 {
        power *= alpha_s;
        remaining -= 2;
    }
    power
}

impl Default for Parameters {
    /// The parameters at [`SmInputs::pp_hj_default`].
    ///
    /// # Panics
    /// Without a Symbolica licence on a thread other than the owner of the restricted
    /// state ([`crate::symbolic_guard`]); use [`Parameters::new`] to get the error instead.
    fn default() -> Self {
        Self::new(SmInputs::pp_hj_default())
            .unwrap_or_else(|error| panic!("Parameters::default: {error}"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use symbolica::domains::float::{DoubleFloat, RealLike};

    const ALL: [Contribution; 4] = [
        Contribution::Heft,
        Contribution::TopLoop,
        Contribution::EwW,
        Contribution::EwZ,
    ];

    fn close(a: f64, b: f64, tolerance: f64) -> bool {
        (a - b).abs() <= tolerance * a.abs().max(b.abs())
    }

    #[test]
    fn decimals_are_parsed_exactly() {
        assert_eq!(
            decimal("91.1876").unwrap(),
            Rational::from((911876_i64, 10000_i64))
        );
        assert_eq!(
            decimal("1.16639e-5").unwrap(),
            Rational::from((116639_i64, 10_000_000_000_i64))
        );
        assert_eq!(decimal("-3").unwrap(), Rational::from(-3_i64));
        assert_eq!(decimal("+1E3").unwrap(), Rational::from(1000_i64));
        assert_eq!(decimal(".5").unwrap(), Rational::from((1_i64, 2_i64)));
        assert_eq!(decimal("2.").unwrap(), Rational::from(2_i64));
        for bad in ["", ".", "1e", "1.2.3", "abc", "1e2.5", "--1", "0x10"] {
            assert!(decimal(bad).is_err(), "'{bad}' was accepted");
        }
        assert_eq!(
            decimal_from_f64(132.2319487142026).unwrap(),
            decimal("132.2319487142026").unwrap()
        );
        assert_eq!(
            decimal_from_f64(1.16639e-5).unwrap(),
            decimal("0.0000116639").unwrap()
        );
        assert!(decimal_from_f64(f64::NAN).is_err());
        // Unbounded exponents used to build 10^(10^12) (verifier defect); now rejected
        // quickly, while every binary64 number, subnormals included, still converts.
        let start = std::time::Instant::now();
        for huge in ["1e999999999999", "1e-999999999999", "1e401", "1.5e-400"] {
            assert!(
                matches!(decimal(huge), Err(Error::InvalidInput(m)) if m.contains("power of ten")),
                "'{huge}' was accepted"
            );
        }
        assert!(decimal("1e9223372036854775807").is_err());
        assert!(start.elapsed().as_secs_f64() < 1.0);
        assert_eq!(decimal("1e400").unwrap(), Rational::from(10_i64).pow(400));
        for value in [
            f64::MAX,
            f64::MIN_POSITIVE,
            5e-324,
            -2.2250738585072009e-308,
        ] {
            let exact = decimal_from_f64(value).unwrap();
            assert_eq!(exact.to_f64(), value);
        }
        assert_eq!(
            SmInputs::from_f64([
                132.2319487142026,
                1.16639e-5,
                91.1876,
                125.09,
                173.0,
                173.0,
                0.118
            ])
            .unwrap(),
            SmInputs::electroweak_reference()
        );
    }

    #[test]
    fn defaults_give_the_w_mass_of_the_shipped_cache() {
        // The defaults and the electroweak reference share MW = 80.385.
        let defaults = Parameters::default();
        assert!(close(defaults.values().mw, 80.385, 1e-15), "MW = {}", defaults.values().mw);
        assert_eq!((defaults.mh(), defaults.mb()), (125.0, 4.2));
        assert!(close(defaults.mt(), 125.0 * (23.0_f64 / 12.0).sqrt(), 3e-16));
        assert_eq!(defaults.values().ymt, defaults.mt());
        assert!(defaults.inputs().top_on_qcd_grid() && defaults.inputs().bottom_on_qcd_grid());
        let parameters = Parameters::new(SmInputs::electroweak_reference()).unwrap();
        assert!(!parameters.inputs().top_on_qcd_grid());
        let v = parameters.values();
        assert!(close(v.mw, 80.385, 1e-15), "MW = {}", v.mw);
        // The rational mass ratios the boundary cache was built for.
        let ratio_w = v.mh * v.mh / (v.mw * v.mw) / (13074.0 / 5399.0) - 1.0;
        let ratio_z = v.mh * v.mh / (v.mz * v.mz) / (14631.0 / 7775.0) - 1.0;
        assert!(
            (ratio_w + 7.309e-10).abs() < 1e-12,
            "W ratio off by {ratio_w}"
        );
        assert!(
            (ratio_z - 3.2747e-9).abs() < 1e-12,
            "Z ratio off by {ratio_z}"
        );
        // vev is fixed by Gf alone: (sqrt(2) Gf)^(-1/2).
        let vev = (2.0_f64.sqrt() * 1.16639e-5).powf(-0.5);
        assert!(close(v.vev, vev, 2e-15), "vev = {}", v.vev);
        assert_eq!((v.mz, v.mh, v.mt, v.ymt), (91.1876, 125.09, 173.0, 173.0));
        assert!(close(v.sw2, 1.0 - v.mw * v.mw / (v.mz * v.mz), 1e-14));
        assert!(close(v.sw * v.sw + v.cw * v.cw, 1.0, 1e-15));
        assert!(close(
            v.ee * v.ee,
            4.0 * std::f64::consts::PI / 132.2319487142026,
            1e-15
        ));
        assert!(close(v.gw * v.sw, v.ee, 1e-15));
        assert!(close(v.yt * v.vev, 2.0_f64.sqrt() * 173.0, 1e-15));
        assert_eq!(parameters.alpha_s(), 0.118);
    }

    #[test]
    fn the_old_param_card_gives_the_old_w_mass_and_prefactors() {
        // The old plugin's param_card.dat truncates aEWM1 to 132.2319.
        let parameters = Parameters::new(SmInputs {
            aewm1: decimal("132.2319").unwrap(),
            ..SmInputs::electroweak_reference()
        })
        .unwrap();
        let v = parameters.values();
        // The W mass printed in the description of the old run.
        assert!(close(v.mw, 80.38499404477372, 2e-15), "MW = {}", v.mw);
        // Prefactors from the old UFO formulas, in binary64.
        let pi = std::f64::consts::PI;
        let g = (4.0 * pi * 0.118_f64).sqrt();
        let cheft = -0.118 / (3.0 * pi * v.vev);
        let heft = -0.5 * cheft * g;
        let top = v.yt / 2.0_f64.sqrt() * g.powi(3);
        let w = 0.5 * g.powi(3) * v.gw.powi(3) * v.mw;
        let z = w / v.cw.powi(4) * (5.0 / 8.0 - 7.0 * v.sw2 / 6.0 + 11.0 * v.sw2 * v.sw2 / 9.0);
        let expected = [(heft, 0.0), (0.0, top), (0.0, w), (0.0, z)];
        for (contribution, (re, im)) in ALL.into_iter().zip(expected) {
            let value = parameters.prefactor(contribution);
            assert!(
                close(value.re, re, 4e-15) && close(value.im, im, 4e-15),
                "{contribution:?}: {value} vs ({re}, {im})"
            );
        }
        assert!(close(parameters.g(), g, 1e-15) && close(parameters.cheft(), cheft, 1e-15));
    }

    #[test]
    fn prefactors_scale_as_alpha_s_to_the_three_halves() {
        let parameters = Parameters::default();
        for contribution in ALL {
            // The symbolic expression evaluated at the input aS, against stripped * aS^1.5.
            let exact = parameters
                .prefactor_from_expression(contribution, 200)
                .unwrap();
            let fast = parameters.prefactor(contribution);
            assert!(
                close(fast.re, exact.re.to_f64(), 3e-16)
                    && close(fast.im, exact.im.to_f64(), 3e-16)
            );
            let other = parameters.prefactor_with_alpha_s(contribution, 0.112636390033);
            let ratio = (0.112636390033_f64 / 0.118).powf(1.5);
            assert!(
                close(other.re, fast.re * ratio, 1e-15) && close(other.im, fast.im * ratio, 1e-15)
            );
            let moved = parameters.with_alpha_s(0.112636390033).unwrap();
            assert_eq!(moved.prefactor(contribution), other);
            assert_eq!(
                moved.stripped_prefactor(contribution),
                parameters.stripped_prefactor(contribution)
            );
        }
        assert!(parameters.with_alpha_s(-0.1).is_err());
        assert!(parameters.with_alpha_s(f64::NAN).is_err());
    }

    #[test]
    fn parameters_and_prefactors_at_higher_precision() {
        let parameters = Parameters::default();
        let low = parameters.values();
        let dd = parameters.values_at(&DoubleFloat::from(0.0)).unwrap();
        let mp = parameters.values_at(&Float::with_val(400, 0)).unwrap();
        for (a, b, c) in [
            (low.mw, &dd.mw, &mp.mw),
            (low.sw2, &dd.sw2, &mp.sw2),
            (low.vev, &dd.vev, &mp.vev),
            (low.gw, &dd.gw, &mp.gw),
            (low.yt, &dd.yt, &mp.yt),
        ] {
            assert!(close(a, b.to_f64(), 2e-16));
            let difference = (Float::from(b.clone()) - c).norm().to_f64();
            assert!(
                difference <= 1e-30 * a.abs(),
                "double-double vs MPFR: {difference}"
            );
        }
        // Closed relations hold to the working precision: MW^2 (MZ^2 - MW^2) = pi aEW MZ^2 / (sqrt2 Gf).
        let two = Float::with_val(400, 2);
        let lhs = mp.mw.clone() * &mp.mw * &(mp.mz.clone() * &mp.mz - mp.mw.clone() * &mp.mw);
        let rhs = mp.mw.pi() * &mp.aew * &mp.mz * &mp.mz / &(two.sqrt() * &mp.gf);
        assert!(((lhs - &rhs) / &rhs).norm().to_f64() < 1e-100);

        for contribution in ALL {
            let alpha_s = Float::with_val(400, 118) / &Float::with_val(400, 1000);
            let high = parameters.prefactor_at(contribution, &alpha_s).unwrap();
            let exact = parameters
                .prefactor_from_expression(contribution, 400)
                .unwrap();
            let scale = exact.re.norm().to_f64() + exact.im.norm().to_f64();
            assert!((high.re.clone() - &exact.re).norm().to_f64() <= 1e-100 * scale);
            assert!((high.im.clone() - &exact.im).norm().to_f64() <= 1e-100 * scale);
            let double = parameters.prefactor_at(contribution, &0.118_f64).unwrap();
            let fast = parameters.prefactor(contribution);
            assert!(close(double.re, fast.re, 3e-16) && close(double.im, fast.im, 3e-16));
            let dd = parameters
                .prefactor_at(contribution, &DoubleFloat::from(0.118))
                .unwrap();
            assert!(close(dd.re.to_f64(), fast.re, 3e-16) && close(dd.im.to_f64(), fast.im, 3e-16));
        }
    }

    #[test]
    fn invalid_inputs_are_rejected() {
        let mut inputs = SmInputs::pp_hj_default();
        inputs.mz = decimal("-91.1876").unwrap();
        assert!(matches!(Parameters::new(inputs), Err(Error::InvalidInput(m)) if m.contains("MZ")));
        // A Fermi constant so small that MZ^4/4 - pi aEW MZ^2/(sqrt2 Gf) is negative.
        let mut inputs = SmInputs::pp_hj_default();
        inputs.gf = decimal("1e-6").unwrap();
        assert!(
            matches!(Parameters::new(inputs), Err(Error::InvalidInput(m)) if m.contains("no real W mass"))
        );
        // MB = 0 and ymb = 0 are accepted (no bottom loop, no bottom Yukawa), negative not.
        let inputs = SmInputs::pp_hj_default().with_bottom("0", "0").unwrap();
        let parameters = Parameters::new(inputs).unwrap();
        assert_eq!((parameters.mb(), parameters.values().yb), (0.0, 0.0));
        let p = parameters.prefactor(Contribution::BottomLoop);
        assert!(p.re == 0.0 && p.im == 0.0);
        let negative = SmInputs::pp_hj_default().with_bottom("-4.2", "4.2").unwrap();
        assert!(matches!(Parameters::new(negative), Err(Error::InvalidInput(m)) if m.contains("MB must be positive or zero")));
        let mut inputs = SmInputs::pp_hj_default();
        inputs.mt = Rational::zero();
        assert!(matches!(Parameters::new(inputs), Err(Error::InvalidInput(m)) if m.contains("MT must be positive,")));
    }

    #[test]
    fn qcd_prefactors_and_grid_masses() {
        let parameters = Parameters::default();
        // mt^2 / mH^2 = 23/12 and mH^2 / mb^2 = 390625/441 on the grid.
        let ratio = parameters.inputs().mt.clone() * &parameters.inputs().mt
            / (parameters.inputs().mh.clone() * &parameters.inputs().mh);
        let exact = Rational::from((23_i64, 12_i64));
        let defect = (ratio - &exact) / &exact;
        assert!(defect.to_f64().abs() < 1e-38, "{}", defect.to_f64());
        // Recognised as the grid's ratio within 1e-35, not beyond.
        let mut off = SmInputs::pp_hj_default();
        off.mt = decimal("173.05466381079322609550547385223941688").unwrap();
        assert!(off.top_on_qcd_grid());
        off.mt = decimal("173.0546638107932260955054738522394").unwrap();
        assert!(!off.top_on_qcd_grid());
        off.mt = decimal("173.0547").unwrap();
        assert!(!off.top_on_qcd_grid() && off.bottom_on_qcd_grid());
        off.mb = decimal("4.7").unwrap();
        assert!(!off.bottom_on_qcd_grid());
        assert_eq!(parameters.mb(), 4.2);
        let values = parameters.values();
        assert!(close(values.yb, values.yt * 4.2 / values.ymt, 1e-15));
        let alpha_s = 0.13;
        let g2 = 4.0 * std::f64::consts::PI * alpha_s;
        let top = parameters.prefactor_with_alpha_s(Contribution::TopLoop, alpha_s);
        for contribution in Contribution::QCD {
            let p = parameters.prefactor_with_alpha_s(contribution, alpha_s);
            let mut expected = top;
            if contribution.is_qcd_two_loop() {
                expected = Complex::new(expected.re * g2, expected.im * g2);
            }
            if contribution.yukawa() == Some(crate::types::HeavyQuark::Bottom) {
                let ratio = values.ymb / values.ymt;
                expected = Complex::new(expected.re * ratio, expected.im * ratio);
            }
            assert!(close(p.im, expected.im, 1e-14) && p.re.abs() <= 1e-15 * p.im.abs(), "{contribution:?}");
            // The symbolic expression gives the same value.
            let symbolic = parameters
                .prefactor_from_expression(contribution, 64)
                .unwrap()
                .to_f64();
            let reference = parameters.prefactor(contribution);
            assert!(close(symbolic.im, reference.im, 1e-14), "{contribution:?}");
            let power = alpha_s_power(alpha_s, contribution.alpha_s_power_halves());
            let expected_power = if contribution.is_qcd_two_loop() {
                alpha_s * alpha_s * alpha_s.sqrt()
            } else {
                alpha_s * alpha_s.sqrt()
            };
            assert!(close(power, expected_power, 1e-15), "{contribution:?}");
        }
    }
}
