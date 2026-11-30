//! Python bindings of `pp_hj`: a thin wrapper of [`pp_hj::calculator`] that exchanges
//! numpy arrays. The extension module is `pp_hj._pp_hj`; the package `pp_hj`
//! (`python/pp_hj/__init__.py`) re-exports it. Every evaluation releases the GIL.

use std::path::PathBuf;
use std::sync::RwLock;

use numpy::{AllowTypeChange, Complex64, PyArray1, PyArrayLike1, PyArrayLikeDyn, PyArrayMethods};
use pyo3::create_exception;
use pyo3::exceptions::{PyException, PyOSError, PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::{PyBool, PyDict, PyList, PyString, PyTuple, PyType};

use pp_hj::cache::{
    AppendReport, BankStats, LoadReport, SaveReport, VerifyReport, family_name, format_rational,
    parse_family,
};
use pp_hj::calculator::madgraph::{CHECK_SQRT_S, check_point, parse_param_card};
use pp_hj::calculator::{
    self, Calculator, GgHOptions, GgHPiece, NamedTerm, Points, licence_status,
};
use pp_hj::ggh::{EpsOrder, EwBosons, EwLoops};
use pp_hj::matrix_element::{AlphaS, HelicitySelection};
use pp_hj::params::{Parameters, SmInputs, decimal, decimal_from_f64};
use pp_hj::qcd::{QcdOptions, QcdOutput, RenormalisationScale, Scheme, Subprocess};
use pp_hj::symbolic_guard;
use pp_hj::tensor::HelicityConfiguration;
use pp_hj::{Contribution, Error};

create_exception!(
    pp_hj,
    PpHjError,
    PyException,
    "A computation of pp_hj failed (base of CacheError, AccuracyError, UnsupportedError; BudgetError, TransportError and MissingBankError derive from CacheError)."
);
create_exception!(
    pp_hj,
    KinematicsError,
    PyValueError,
    "A phase-space point is outside the physical region or numerically degenerate."
);
create_exception!(
    pp_hj,
    CacheError,
    PpHjError,
    "No stored boundary value can reach the point, or a bank file is damaged."
);
create_exception!(
    pp_hj,
    MissingBankError,
    CacheError,
    "A bank of master integrals the request needs is not installed (for the two-loop QCD pieces: \
     install the QCD grid with `pp_hj_cache qcd fetch`)."
);
create_exception!(
    pp_hj,
    TransportError,
    CacheError,
    "A transport of master integrals could not carry the boundary values to the point."
);
create_exception!(
    pp_hj,
    BudgetError,
    TransportError,
    "A transport used up its budget (Taylor charts or wall-clock seconds) before it reached the \
     point; the message names the point, the plan and how to raise the budget \
     (qcd_transport_charts=, qcd_transport_seconds=)."
);
create_exception!(
    pp_hj,
    AccuracyError,
    PpHjError,
    "The requested accuracy could not be reached."
);
create_exception!(
    pp_hj,
    UnsupportedError,
    PpHjError,
    "The feature or parameter range is not implemented."
);

/// `pp_hj.LicenceError`, a subclass of `UnsupportedError` and `RuntimeError` created when
/// the module is initialised.
static LICENCE_ERROR: PyOnceLock<Py<PyType>> = PyOnceLock::new();

const LICENCE_ERROR_DOC: &str = "Symbolica is not licensed (SYMBOLICA_LICENSE is not set) and this \
thread may not use its symbolic kernel: without a licence one thread per user may, and pp_hj \
refuses other threads (and, on Linux, other processes of the same user) instead of letting \
Symbolica abort the process. Deriving Parameters, building a Calculator (unless it is given \
derived Parameters) and every electroweak evaluation need it; HEFT and top-loop evaluations do \
not. The first thread that needs it owns it until that thread exits. A licence is free for one \
core; for multicore use request a trial licence at https://symbolica.io.";

fn create_licence_error(py: Python<'_>) -> PyResult<Bound<'_, PyType>> {
    let bases = PyTuple::new(
        py,
        [
            py.get_type::<UnsupportedError>().into_any(),
            py.get_type::<PyRuntimeError>().into_any(),
        ],
    )?;
    let namespace = PyDict::new(py);
    namespace.set_item("__doc__", LICENCE_ERROR_DOC)?;
    namespace.set_item("__module__", "pp_hj")?;
    let class =
        py.import("builtins")?
            .getattr("type")?
            .call1(("LicenceError", bases, namespace))?;
    Ok(class.cast_into::<PyType>()?)
}

/// Map a `pp_hj` error to a Python exception.
fn to_py(error: Error) -> PyErr {
    let message = error.to_string();
    if symbolic_guard::is_licence_error(&error) {
        return Python::attach(|py| match LICENCE_ERROR.get(py) {
            Some(class) => PyErr::from_type(class.bind(py).clone(), message),
            None => UnsupportedError::new_err(message),
        });
    }
    match error {
        Error::InvalidInput(_) => PyValueError::new_err(message),
        Error::Kinematics(_) => KinematicsError::new_err(message),
        Error::Cache(_) => CacheError::new_err(message),
        Error::MissingBank(_) => MissingBankError::new_err(message),
        Error::Transport(_) => TransportError::new_err(message),
        Error::Budget(_) => BudgetError::new_err(message),
        Error::Accuracy(_) => AccuracyError::new_err(message),
        Error::Unsupported(_) => UnsupportedError::new_err(message),
        Error::Io(_) => PyOSError::new_err(message),
        Error::RustFlow(_) => PpHjError::new_err(message),
    }
}

trait IntoPy<T> {
    fn py_err(self) -> PyResult<T>;
}

impl<T> IntoPy<T> for pp_hj::Result<T> {
    fn py_err(self) -> PyResult<T> {
        self.map_err(to_py)
    }
}

/// A decimal input given as a string (exact) or a float (its shortest round-trip
/// decimal).
fn decimal_of(value: &Bound<'_, PyAny>, name: &str) -> PyResult<symbolica_rational::Rational> {
    if let Ok(text) = value.cast::<PyString>() {
        return decimal(text.to_str()?).py_err();
    }
    let number: f64 = value.extract().map_err(|_| {
        PyValueError::new_err(format!("{name} must be a number or a decimal string"))
    })?;
    decimal_from_f64(number).py_err()
}

/// Derive parameters (the fallible path: `LicenceError` on a thread that may not use
/// Symbolica, never a panic), without the GIL: the guard may wait briefly for an exiting
/// owner thread.
fn derive(inputs: SmInputs) -> PyResult<Parameters> {
    Python::attach(|py| py.detach(|| Parameters::new(inputs))).py_err()
}

/// The rational type of the inputs.
mod symbolica_rational {
    pub use pp_hj::symbolica::domains::rational::Rational;
}

/// Standard Model inputs and derived parameters.
///
/// ``Parameters()`` gives the one default parameter set of pp_hj, the same as the Rust
/// library's and the command line's: MH = 125, MT = ymt = 125 sqrt(23/12) and
/// MB = ymb = 4.2 (the masses of the QCD boundary grid), aEWM1 = 132.2319487142026 (so
/// that MW = 80.385), Gf = 1.16639e-5, MZ = 91.1876, alpha_s = 0.118. Keywords override
/// single inputs (floats or decimal strings) and nothing else, e.g. ``Parameters(mt=173)``;
/// ``Parameters.electroweak_reference()`` gives the masses of the old electroweak code and
/// of the shipped electroweak bank (MH = 125.09, MT = ymt = 173), and
/// ``Parameters.from_param_card`` reads a whole card. MB = 0 (no bottom loop) and ymb = 0
/// (no bottom Yukawa coupling) are allowed.
#[pyclass(frozen, name = "Parameters", module = "pp_hj")]
struct PyParameters {
    inner: Parameters,
}

#[pymethods]
impl PyParameters {
    #[new]
    #[pyo3(signature = (*, aewm1=None, gf=None, mz=None, mh=None, mt=None, ymt=None, alpha_s=None, mb=None, ymb=None))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        aewm1: Option<Bound<'_, PyAny>>,
        gf: Option<Bound<'_, PyAny>>,
        mz: Option<Bound<'_, PyAny>>,
        mh: Option<Bound<'_, PyAny>>,
        mt: Option<Bound<'_, PyAny>>,
        ymt: Option<Bound<'_, PyAny>>,
        alpha_s: Option<Bound<'_, PyAny>>,
        mb: Option<Bound<'_, PyAny>>,
        ymb: Option<Bound<'_, PyAny>>,
    ) -> PyResult<Self> {
        let mut inputs = SmInputs::pp_hj_default();
        let fields = [
            (aewm1, &mut inputs.aewm1, "aewm1"),
            (gf, &mut inputs.gf, "gf"),
            (mz, &mut inputs.mz, "mz"),
            (mh, &mut inputs.mh, "mh"),
            (mt, &mut inputs.mt, "mt"),
            (ymt, &mut inputs.ymt, "ymt"),
            (alpha_s, &mut inputs.alpha_s, "alpha_s"),
            (mb, &mut inputs.mb, "mb"),
            (ymb, &mut inputs.ymb, "ymb"),
        ];
        for (value, slot, name) in fields {
            if let Some(value) = value {
                *slot = decimal_of(&value, name)?;
            }
        }
        Ok(Self {
            inner: derive(inputs)?,
        })
    }

    /// The masses of the old electroweak code and of the shipped electroweak bank: the
    /// defaults with MH = 125.09 and MT = ymt = 173 (the old electroweak plugin's own card
    /// also truncates aEWM1 to 132.2319).
    #[staticmethod]
    fn electroweak_reference() -> PyResult<Self> {
        Ok(Self {
            inner: derive(SmInputs::electroweak_reference())?,
        })
    }

    /// Read a MadGraph param_card.dat (Block SMINPUTS 1-3, MASS 5/6/23/25, YUKAWA 5/6);
    /// inputs it lacks keep the pp_hj defaults (``QcdOptions.from_param_card`` reads its
    /// MU_R and PPHJ_nf).
    #[staticmethod]
    fn from_param_card(path: PathBuf) -> PyResult<Self> {
        let text = std::fs::read_to_string(&path)
            .map_err(|e| PyOSError::new_err(format!("cannot read {}: {e}", path.display())))?;
        let card = parse_param_card(&text, &SmInputs::pp_hj_default()).py_err()?;
        Ok(Self {
            inner: derive(card.inputs)?,
        })
    }

    /// The exact inputs as decimal strings (rationals where not decimal): aewm1, gf, mz,
    /// mh, mt, ymt, alpha_s, mb, ymb.
    fn inputs<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let inputs = self.inner.inputs();
        let dict = PyDict::new(py);
        for (name, value) in [
            ("aewm1", &inputs.aewm1),
            ("gf", &inputs.gf),
            ("mz", &inputs.mz),
            ("mh", &inputs.mh),
            ("mt", &inputs.mt),
            ("ymt", &inputs.ymt),
            ("alpha_s", &inputs.alpha_s),
            ("mb", &inputs.mb),
            ("ymb", &inputs.ymb),
        ] {
            dict.set_item(name, format_rational(value))?;
        }
        Ok(dict)
    }

    /// Higgs mass in GeV.
    #[getter]
    fn mh(&self) -> f64 {
        self.inner.mh()
    }

    /// W mass in GeV (derived).
    #[getter]
    fn mw(&self) -> f64 {
        self.inner.mw()
    }

    /// Z mass in GeV.
    #[getter]
    fn mz(&self) -> f64 {
        self.inner.mz()
    }

    /// Top mass in the loop in GeV.
    #[getter]
    fn mt(&self) -> f64 {
        self.inner.mt()
    }

    /// Bottom mass in the loop of the QCD pieces in GeV.
    #[getter]
    fn mb(&self) -> f64 {
        self.inner.mb()
    }

    /// Top Yukawa mass in GeV.
    #[getter]
    fn ymt(&self) -> f64 {
        self.inner.values().ymt
    }

    /// Bottom Yukawa mass in GeV.
    #[getter]
    fn ymb(&self) -> f64 {
        self.inner.values().ymb
    }

    /// Whether MT and MH are the QCD grid's (mt^2/mH^2 = 23/12 to 1e-35).
    #[getter]
    fn top_on_qcd_grid(&self) -> bool {
        self.inner.inputs().top_on_qcd_grid()
    }

    /// Whether MB and MH are the QCD grid's (mb^2/mH^2 = 441/390625 to 1e-35).
    #[getter]
    fn bottom_on_qcd_grid(&self) -> bool {
        self.inner.inputs().bottom_on_qcd_grid()
    }

    /// Higgs vacuum expectation value in GeV (derived).
    #[getter]
    fn vev(&self) -> f64 {
        self.inner.vev()
    }

    /// Reference strong coupling.
    #[getter]
    fn alpha_s(&self) -> f64 {
        self.inner.alpha_s()
    }

    fn __repr__(&self) -> String {
        let values = self.inner.values();
        format!(
            "Parameters(mh={}, mw={}, mz={}, mt={}, ymt={}, mb={}, ymb={}, alpha_s={})",
            self.inner.mh(),
            self.inner.mw(),
            self.inner.mz(),
            self.inner.mt(),
            values.ymt,
            self.inner.mb(),
            values.ymb,
            self.inner.alpha_s()
        )
    }
}

/// Terms given as one string or a sequence of strings.
fn term_list(terms: &Bound<'_, PyAny>) -> PyResult<Vec<String>> {
    if let Ok(text) = terms.cast::<PyString>() {
        return Ok(vec![text.to_str()?.to_string()]);
    }
    terms
        .extract::<Vec<String>>()
        .map_err(|_| PyValueError::new_err("terms must be a string or a sequence of strings"))
}

fn contribution_of(name: &str) -> PyResult<Contribution> {
    let lower = name.to_ascii_lowercase();
    match lower.as_str() {
        "heft" => Ok(Contribution::Heft),
        "top" | "toploop" | "top_loop" | "top-loop" => Ok(Contribution::TopLoop),
        "w" | "eww" => Ok(Contribution::EwW),
        "z" | "ewz" => Ok(Contribution::EwZ),
        "bottom" | "bottomloop" | "bottom_loop" | "bottom-loop" => Ok(Contribution::BottomLoop),
        other => Contribution::QCD_TWO_LOOP
            .into_iter()
            .find(|c| c.plugin_switch() == Some(other))
            .ok_or_else(|| {
                PyValueError::new_err(format!(
                    "unknown contribution '{other}' (heft, top, w, z, bottom, ytqcd, ytmt, ytmb, \
                     ybqcd, ybmb, ybmt)"
                ))
            }),
    }
}

/// Options of the QCD pieces (pp_hj.qcd).
///
/// ``nf``: light flavours (default 5); ``mu_r``: renormalisation scale in GeV (default
/// MH); ``mu_m``: scale of the MSbar masses and Yukawa couplings in GeV (default: the
/// renormalisation scale); ``mass_scheme``, ``yukawa_scheme``: ``"msbar"`` (default) or
/// ``"on-shell"`` (``bottom_mass_scheme``, ``bottom_yukawa_scheme``: the bottom quark's when
/// they differ, None: the same); ``output``: ``"orders"`` / ``"orders:a,b"`` (the plugin's eps orders of
/// the one- and two-loop amplitudes, renormalised and not IR-subtracted, default
/// ``"orders:0,0"``), ``"laurent:k"`` (eps^k of the squared terms) or ``"remainder"`` (the
/// Catani-subtracted finite remainder).
#[pyclass(frozen, name = "QcdOptions", module = "pp_hj")]
struct PyQcdOptions {
    inner: QcdOptions,
}

#[pymethods]
impl PyQcdOptions {
    #[new]
    #[pyo3(signature = (*, nf=5, mu_r=None, mass_scheme="msbar", yukawa_scheme="msbar", output="orders", mu_m=None, bottom_mass_scheme=None, bottom_yukawa_scheme=None))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        nf: u8,
        mu_r: Option<f64>,
        mass_scheme: &str,
        yukawa_scheme: &str,
        output: &str,
        mu_m: Option<f64>,
        bottom_mass_scheme: Option<&str>,
        bottom_yukawa_scheme: Option<&str>,
    ) -> PyResult<Self> {
        let inner = QcdOptions {
            nf,
            mu_r,
            mu_m,
            mass_scheme: Scheme::parse(mass_scheme).py_err()?,
            yukawa_scheme: Scheme::parse(yukawa_scheme).py_err()?,
            bottom_mass_scheme: bottom_mass_scheme.map(Scheme::parse).transpose().py_err()?,
            bottom_yukawa_scheme: bottom_yukawa_scheme.map(Scheme::parse).transpose().py_err()?,
            output: QcdOutput::parse(output).py_err()?,
        };
        inner.validate().py_err()?;
        Ok(Self { inner })
    }

    #[getter]
    fn nf(&self) -> u8 {
        self.inner.nf
    }

    #[getter]
    fn mu_r(&self) -> Option<f64> {
        self.inner.mu_r
    }

    /// The scale of the MSbar masses and Yukawa couplings (None: the renormalisation
    /// scale).
    #[getter]
    fn mu_m(&self) -> Option<f64> {
        self.inner.mu_m
    }

    #[getter]
    fn output(&self) -> String {
        self.inner.output.label()
    }

    /// The scheme of the heavy-quark masses: ``"msbar"`` or ``"on-shell"``.
    #[getter]
    fn mass_scheme(&self) -> &'static str {
        self.inner.mass_scheme.name()
    }

    /// The scheme of the Yukawa couplings: ``"msbar"`` or ``"on-shell"``.
    #[getter]
    fn yukawa_scheme(&self) -> &'static str {
        self.inner.yukawa_scheme.name()
    }

    /// The scheme of the bottom mass (that of ``mass_scheme`` when not given).
    #[getter]
    fn bottom_mass_scheme(&self) -> &'static str {
        self.inner.schemes(pp_hj::types::HeavyQuark::Bottom).0.name()
    }

    /// The scheme of the bottom Yukawa coupling (that of ``yukawa_scheme`` when not given).
    #[getter]
    fn bottom_yukawa_scheme(&self) -> &'static str {
        self.inner.schemes(pp_hj::types::HeavyQuark::Bottom).1.name()
    }

    /// The options with a MadGraph param_card's ``MU_R`` (Block LOOP 1) and ``PPHJ_nf``
    /// (Block PPHJ 10010) as ``mu_r`` and ``nf`` where it has them; keywords as in the
    /// constructor (``nf`` and ``mu_r`` given here take precedence over the card).
    #[staticmethod]
    #[pyo3(signature = (path, *, nf=None, mu_r=None, mass_scheme="msbar", yukawa_scheme="msbar", output="orders", mu_m=None, bottom_mass_scheme=None, bottom_yukawa_scheme=None))]
    #[allow(clippy::too_many_arguments)]
    fn from_param_card(
        path: PathBuf,
        nf: Option<u8>,
        mu_r: Option<f64>,
        mass_scheme: &str,
        yukawa_scheme: &str,
        output: &str,
        mu_m: Option<f64>,
        bottom_mass_scheme: Option<&str>,
        bottom_yukawa_scheme: Option<&str>,
    ) -> PyResult<Self> {
        let text = std::fs::read_to_string(&path)
            .map_err(|e| PyOSError::new_err(format!("cannot read {}: {e}", path.display())))?;
        let card = parse_param_card(&text, &SmInputs::pp_hj_default()).py_err()?;
        Self::new(
            nf.or(card.nf).unwrap_or(QcdOptions::default().nf),
            mu_r.or(card.mu_r),
            mass_scheme,
            yukawa_scheme,
            output,
            mu_m,
            bottom_mass_scheme,
            bottom_yukawa_scheme,
        )
    }

    /// Valid input: ``eval(repr(options))`` gives the same options.
    fn __repr__(&self) -> String {
        let bottom = |scheme: Option<Scheme>, name: &str| match scheme {
            Some(scheme) => format!(", {name}='{}'", scheme.name()),
            None => String::new(),
        };
        format!(
            "QcdOptions(nf={}, mu_r={}, mu_m={}, mass_scheme='{}', yukawa_scheme='{}'{}{}, output='{}')",
            self.inner.nf,
            python_float(self.inner.mu_r),
            python_float(self.inner.mu_m),
            self.inner.mass_scheme.name(),
            self.inner.yukawa_scheme.name(),
            bottom(self.inner.bottom_mass_scheme, "bottom_mass_scheme"),
            bottom(self.inner.bottom_yukawa_scheme, "bottom_yukawa_scheme"),
            self.inner.output.label()
        )
    }
}

/// An optional number as Python writes it (`None`, `80.0`).
fn python_float(value: Option<f64>) -> String {
    value.map_or_else(|| "None".to_string(), |v| format!("{v:?}"))
}

fn helicity_of(value: Option<&Bound<'_, PyAny>>) -> PyResult<HelicitySelection> {
    let Some(value) = value else {
        return Ok(HelicitySelection::Summed);
    };
    if value.is_none() {
        return Ok(HelicitySelection::Summed);
    }
    if value.is_instance_of::<PyBool>() {
        return Err(PyValueError::new_err(
            "helicity must be None, an index 0..7, a tuple (l1, l2, l4) or a pattern such as '+-+', not a bool",
        ));
    }
    let configuration = if let Ok(index) = value.extract::<usize>() {
        HelicityConfiguration::from_index(index).py_err()?
    } else if let Ok(text) = value.cast::<PyString>() {
        let signs: Vec<i8> = text
            .to_str()?
            .chars()
            .filter(|c| !c.is_whitespace())
            .map(|c| match c {
                '+' => Ok(1),
                '-' => Ok(-1),
                _ => Err(PyValueError::new_err(format!(
                    "helicity pattern must be three signs such as '+-+', got '{text}'"
                ))),
            })
            .collect::<PyResult<_>>()?;
        match signs.as_slice() {
            [l1, l2, l4] => HelicityConfiguration::new(*l1, *l2, *l4).py_err()?,
            _ => {
                return Err(PyValueError::new_err(format!(
                    "helicity pattern must be three signs such as '+-+', got '{text}'"
                )));
            }
        }
    } else if let Ok((l1, l2, l4)) = value.extract::<(i8, i8, i8)>() {
        HelicityConfiguration::new(l1, l2, l4).py_err()?
    } else {
        return Err(PyValueError::new_err(
            "helicity must be None, an index 0..7, a tuple (l1, l2, l4) or a pattern such as '+-+'",
        ));
    };
    Ok(HelicitySelection::Configuration(configuration))
}

/// Reject input that numpy would cast to binary64 with a loss of meaning: booleans and
/// complex numbers (numpy only warns when it drops an imaginary part).
fn require_real(value: &Bound<'_, PyAny>, name: &str) -> PyResult<()> {
    if value.is_instance_of::<PyBool>() {
        return Err(PyValueError::new_err(format!(
            "{name} must be real numbers, got a bool"
        )));
    }
    let numpy = value.py().import("numpy")?;
    let Ok(array) = numpy.call_method1("asarray", (value,)) else {
        // Not convertible at all: the extraction reports it.
        return Ok(());
    };
    let kind: String = array.getattr("dtype")?.getattr("kind")?.extract()?;
    match kind.as_str() {
        "c" => Err(PyValueError::new_err(format!(
            "{name} must be real numbers, got complex values"
        ))),
        "b" => Err(PyValueError::new_err(format!(
            "{name} must be real numbers, got booleans"
        ))),
        _ => Ok(()),
    }
}

/// The strong coupling: None (reference), a number, or one value per point.
enum Coupling {
    Reference,
    Constant(f64),
    PerPoint(Vec<f64>),
}

impl Coupling {
    fn of(value: Option<&Bound<'_, PyAny>>) -> PyResult<Self> {
        match value {
            None => Ok(Coupling::Reference),
            Some(value) if value.is_none() => Ok(Coupling::Reference),
            Some(value) => {
                require_real(value, "alpha_s")?;
                if let Ok(number) = value.extract::<f64>() {
                    return Ok(Coupling::Constant(number));
                }
                let array: PyArrayLike1<'_, f64, AllowTypeChange> =
                    value.extract().map_err(|_| {
                        PyValueError::new_err("alpha_s must be None, a number or a 1-d array")
                    })?;
                Ok(Coupling::PerPoint(array.as_array().to_vec()))
            }
        }
    }

    fn get(&self) -> AlphaS<'_> {
        match self {
            Coupling::Reference => AlphaS::Reference,
            Coupling::Constant(value) => AlphaS::Constant(*value),
            Coupling::PerPoint(values) => AlphaS::PerPoint(values),
        }
    }
}

fn vector(value: Option<&Bound<'_, PyAny>>, name: &str) -> PyResult<Option<Vec<f64>>> {
    match value {
        None => Ok(None),
        Some(value) if value.is_none() => Ok(None),
        Some(value) => {
            require_real(value, name)?;
            if let Ok(number) = value.extract::<f64>() {
                return Ok(Some(vec![number]));
            }
            let array: PyArrayLike1<'_, f64, AllowTypeChange> = value.extract().map_err(|_| {
                PyValueError::new_err(format!("{name} must be a number or a 1-d array"))
            })?;
            Ok(Some(array.as_array().to_vec()))
        }
    }
}

/// Momenta in MadGraph order, shape (n, 4, 4), (n, 16), (4, 4) or (16,).
fn momentum_rows(momenta: &Bound<'_, PyAny>) -> PyResult<Vec<f64>> {
    require_real(momenta, "momenta")?;
    let array: PyArrayLikeDyn<'_, f64, AllowTypeChange> = momenta.extract().map_err(|_| {
        PyValueError::new_err("momenta must be an array of shape (n, 4, 4) or (n, 16)")
    })?;
    let view = array.as_array();
    let shape = view.shape().to_vec();
    let valid = matches!(shape.as_slice(), [_, 4, 4] | [_, 16] | [4, 4] | [16]);
    if !valid {
        return Err(PyValueError::new_err(format!(
            "momenta must have shape (n, 4, 4) or (n, 16) (or one point, (4, 4) or (16,)), got {shape:?}"
        )));
    }
    Ok(view.iter().copied().collect())
}

/// The points of a call: momenta, or s and t (and u).
fn points_of(
    calculator: &Calculator,
    momenta: Option<&Bound<'_, PyAny>>,
    s: Option<&Bound<'_, PyAny>>,
    t: Option<&Bound<'_, PyAny>>,
    u: Option<&Bound<'_, PyAny>>,
) -> PyResult<Points> {
    let momenta = momenta.filter(|m| !m.is_none());
    let (s, t, u) = (vector(s, "s")?, vector(t, "t")?, vector(u, "u")?);
    match (momenta, s, t) {
        (Some(momenta), None, None) if u.is_none() => {
            calculator.momenta(&momentum_rows(momenta)?).py_err()
        }
        (None, Some(s), Some(t)) => match u {
            Some(u) => calculator.invariants_with_u(s, t, u).py_err(),
            None => calculator.invariants(s, t).py_err(),
        },
        _ => Err(PyValueError::new_err(
            "give either momenta, or s and t (and optionally u)",
        )),
    }
}

fn array<'py>(py: Python<'py>, values: Vec<f64>) -> Bound<'py, PyArray1<f64>> {
    PyArray1::from_vec(py, values)
}

fn load_report<'py>(py: Python<'py>, report: &LoadReport) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("path", report.path.display().to_string())?;
    dict.set_item("family", family_name(report.family))?;
    dict.set_item("records_in_file", report.records_in_file)?;
    dict.set_item("added", report.added)?;
    dict.set_item("replaced", report.replaced)?;
    dict.set_item("kept", report.kept)?;
    dict.set_item("file_bytes", report.file_bytes)?;
    dict.set_item("damage", report.damage.clone())?;
    dict.set_item("empty", report.empty)?;
    dict.set_item("unlocked", report.unlocked.clone())?;
    Ok(dict)
}

fn stats<'py>(py: Python<'py>, stats: &BankStats) -> PyResult<Bound<'py, PyDict>> {
    let (records, stored_bytes, by_digits, by_b) = calculator::bank_counts(stats);
    let dict = PyDict::new(py);
    dict.set_item("family", family_name(stats.family))?;
    dict.set_item("records", records)?;
    dict.set_item("stored_bytes", stored_bytes)?;
    dict.set_item("by_verified_digits", by_digits)?;
    dict.set_item("by_mass_ratio", by_b)?;
    Ok(dict)
}

fn save_report<'py>(
    py: Python<'py>,
    path: &std::path::Path,
    family: Option<&str>,
    report: &SaveReport,
) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("path", path.display().to_string())?;
    if let Some(family) = family {
        dict.set_item("family", family)?;
    }
    dict.set_item("records", report.records)?;
    dict.set_item("file_bytes", report.file_bytes)?;
    Ok(dict)
}

fn append_report<'py>(
    py: Python<'py>,
    path: &std::path::Path,
    family: &str,
    report: &AppendReport,
) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("path", path.display().to_string())?;
    dict.set_item("family", family)?;
    dict.set_item("appended", report.appended)?;
    dict.set_item("records_in_file", report.records_in_file)?;
    dict.set_item("file_bytes", report.file_bytes)?;
    dict.set_item("repaired", report.repaired.clone())?;
    Ok(dict)
}

fn verify_report<'py>(py: Python<'py>, report: &VerifyReport) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("family", family_name(report.family))?;
    dict.set_item("record_frames", report.record_frames)?;
    dict.set_item("live_records", report.live_records)?;
    dict.set_item("provenance_texts", report.provenance_texts)?;
    dict.set_item("file_bytes", report.file_bytes)?;
    dict.set_item("deep", report.deep)?;
    dict.set_item("unlocked", report.unlocked.clone())?;
    Ok(dict)
}

/// The pp_hj calculator: parameters, the HEFT, top-loop and electroweak providers, the
/// point bank, the precision target and the threads.
///
/// The electroweak engine (about 7 s to build once per process) and the point bank are
/// created on the first evaluation that needs an electroweak amplitude.
///
/// ``qcd_transport``: the transport of the QCD master integrals, ``"kernel"`` (None, the
/// default: RustFlow's single-pass kernel, about half a second for a two-loop transport in
/// the bulk of the grid, a few seconds in its corners) or ``"general"`` (RustFlow's general
/// route, minutes per two-loop transport; for validation).
///
/// ``qcd_transport_charts``, ``qcd_transport_seconds``: the budget of every transport of
/// the QCD master integrals (None: the transport's default; for the kernel 64 Taylor charts
/// per two-loop transport, ten times as many per one-loop transport, deterministic, and a
/// wall-clock cap of 600 s; for the general route 20 charts and 3600 s). A two-loop kernel
/// transport builds one chart next to a node, 1-9 between the nodes, up to 12 in the grid's
/// corners and up to 21 outside it (0.3-0.7 s each); one that uses up the budget raises
/// ``BudgetError`` for its point (with ``detailed=True`` the failure is reported per point
/// and the others are served).
/// ``threads`` also bounds the transports (1: one after the other).
///
/// ``work_budget``: the deterministic work budget of every electroweak point in
/// kernel-chart units (about 10 ms of one core each; None: 15000). It is counted from
/// what the transports do, not from time, so results do not depend on the machine's
/// load; a point that uses it up returns its best value, flagged when it misses the
/// target. Must be at least 1: 0 raises ValueError, a negative value OverflowError. A
/// budget below 46 serves only points stored in the bank (a transport starts only when the
/// remaining work pays for one chart at the price of RustFlow's MPFR fallback).
///
/// Without a Symbolica licence, building a calculator (unless it is given derived
/// Parameters) and every electroweak evaluation must happen on the one thread that owns
/// Symbolica in this process: the first thread that needed it, until that thread exits.
/// Other threads get ``LicenceError`` instead of an abort; HEFT and top-loop evaluations
/// work on any thread.
#[pyclass(frozen, name = "Calculator", module = "pp_hj")]
struct PyCalculator {
    inner: RwLock<Calculator>,
}

impl PyCalculator {
    fn read(&self) -> std::sync::RwLockReadGuard<'_, Calculator> {
        self.inner.read().unwrap_or_else(|e| e.into_inner())
    }
}

#[pymethods]
impl PyCalculator {
    #[new]
    #[pyo3(signature = (parameters=None, *, precision_target=1e-5, threads=1, banks=None, default_banks=true, grow_bank=false, momentum_tolerance=1e-6, work_budget=None, qcd=None, qcd_banks=None, qcd_region=None, qcd_transport=None, qcd_transport_charts=None, qcd_transport_seconds=None))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        parameters: Option<&PyParameters>,
        precision_target: f64,
        threads: usize,
        banks: Option<Vec<PathBuf>>,
        default_banks: bool,
        grow_bank: bool,
        momentum_tolerance: f64,
        work_budget: Option<u64>,
        qcd: Option<&PyQcdOptions>,
        qcd_banks: Option<Vec<PathBuf>>,
        qcd_region: Option<String>,
        qcd_transport: Option<String>,
        qcd_transport_charts: Option<usize>,
        qcd_transport_seconds: Option<f64>,
    ) -> PyResult<Self> {
        let mut builder = Calculator::builder();
        if let Some(parameters) = parameters {
            builder = builder.parameters(parameters.inner.clone());
        }
        // The QCD options do not change the inputs (the defaults are those of Parameters()).
        if let Some(qcd) = qcd {
            builder = builder.qcd_options(qcd.inner);
        }
        builder = builder
            .precision_target(precision_target)
            .threads(threads)
            .default_banks(default_banks)
            .grow_bank(grow_bank)
            .momentum_tolerance(momentum_tolerance);
        for path in banks.unwrap_or_default() {
            builder = builder.bank(path);
        }
        if let Some(units) = work_budget {
            builder = builder.work_budget(units);
        }
        // The QCD master banks (files or directories), searched before $PP_HJ_CACHE_DIR/qcd
        // and the shipped subset: the two-loop pieces at their nodes, transported elsewhere.
        for path in qcd_banks.unwrap_or_default() {
            builder = builder.qcd_bank(path);
        }
        if let Some(region) = qcd_region {
            builder = builder.qcd_region(pp_hj::masters::engine::RegionPolicy::parse(&region).py_err()?);
        }
        // The transport of the QCD masters: the kernel (default) or the general route.
        if let Some(transport) = qcd_transport {
            builder = builder.qcd_transport(pp_hj::masters::engine::QcdTransport::parse(&transport).py_err()?);
        }
        // The budget of every QCD master transport: Taylor charts (deterministic) and a
        // wall-clock cap, from the transport's default; a transport that uses it up raises
        // BudgetError for its point.
        if qcd_transport_charts.is_some() || qcd_transport_seconds.is_some() {
            let mut budget = builder.qcd_transport_budget_or_default();
            if let Some(charts) = qcd_transport_charts {
                budget.charts = charts;
            }
            if let Some(seconds) = qcd_transport_seconds {
                budget.seconds = seconds;
            }
            builder = builder.qcd_transport_budget(budget);
        }
        // Parameters are derived symbolically on this thread (without a licence it must
        // be the thread that owns Symbolica in this process; LicenceError otherwise),
        // without the GIL: the guard may wait briefly for an exiting owner thread.
        let calculator = Python::attach(|py| py.detach(|| builder.build())).py_err()?;
        Ok(Self {
            inner: RwLock::new(calculator),
        })
    }

    /// Evaluate quantities over a batch.
    ///
    /// Give ``momenta`` (shape (n, 4, 4) or (n, 16), MadGraph order g g > H g, each
    /// (E, px, py, pz) in GeV) or ``s`` and ``t`` (and optionally ``u``) in GeV^2.
    /// ``terms``: names (``"|EW|^2"``, ``"2Re(EW HEFT*)"``), identifiers (``"ew2"``) or
    /// old coupling orders (``"GGGHEW^2==1 GGGHEFT^2==1"``). ``alpha_s``: None (the
    /// reference value), a number or one value per point. ``helicity``: None (summed), an
    /// index 0..7, a tuple (l1, l2, l4) or a pattern such as ``"+-+"``. ``process``: the
    /// partonic subprocess (``"d g > h d"``, ...; MadGraph order, ``t = (p1 - p4)^2``).
    /// ``mu_r``: the renormalisation scale of the QCD pieces, None (the ``QcdOptions``'
    /// ``mu_r``, default MH), a number or one value per point (the other contributions
    /// depend on it only through the alpha_s given).
    ///
    /// Returns ``{term: values}``; with ``detailed=True`` a dict with ``values``,
    /// ``errors``, ``relative_errors`` and ``met`` (each ``{term: array}``),
    /// ``point_met``, ``failures``, ``names``, ``precision_target``,
    /// ``rerequested_points`` and ``inputs`` (the masses and QCD options used).
    #[pyo3(signature = (momenta=None, *, s=None, t=None, u=None, terms, alpha_s=None, helicity=None, detailed=false, process="g g > h g", mu_r=None))]
    #[allow(clippy::too_many_arguments)]
    fn evaluate<'py>(
        &self,
        py: Python<'py>,
        momenta: Option<Bound<'py, PyAny>>,
        s: Option<Bound<'py, PyAny>>,
        t: Option<Bound<'py, PyAny>>,
        u: Option<Bound<'py, PyAny>>,
        terms: Bound<'py, PyAny>,
        alpha_s: Option<Bound<'py, PyAny>>,
        helicity: Option<Bound<'py, PyAny>>,
        detailed: bool,
        process: &str,
        mu_r: Option<Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let subprocess = Subprocess::parse(process).py_err()?;
        let keys = term_list(&terms)?;
        let quantities: Vec<NamedTerm> = keys
            .iter()
            .map(|k| NamedTerm::parse(k))
            .collect::<pp_hj::Result<_>>()
            .py_err()?;
        let coupling = Coupling::of(alpha_s.as_ref())?;
        let helicity = helicity_of(helicity.as_ref())?;
        let calculator = self.read();
        let points = points_of(
            &calculator,
            momenta.as_ref(),
            s.as_ref(),
            t.as_ref(),
            u.as_ref(),
        )?;
        let scales: Option<Vec<f64>> = match mu_r.as_ref() {
            None => None,
            Some(value) if value.is_none() => None,
            Some(value) => {
                require_real(value, "mu_r")?;
                if let Ok(number) = value.extract::<f64>() {
                    Some(vec![number; points.len()])
                } else {
                    let array: PyArrayLike1<'_, f64, AllowTypeChange> =
                        value.extract().map_err(|_| {
                            PyValueError::new_err("mu_r must be None, a number or a 1-d array")
                        })?;
                    Some(array.as_array().to_vec())
                }
            }
        };
        let scale = match &scales {
            Some(values) => RenormalisationScale::PerPoint(values),
            None => RenormalisationScale::Reference,
        };
        // Releasing the GIL keeps the evaluation on this thread (without a licence the
        // electroweak engine must run on the thread that owns Symbolica).
        let result = PyDict::new(py);
        if !detailed {
            let values = py
                .detach(|| {
                    calculator.evaluate_subprocess(
                        subprocess,
                        &quantities,
                        &points,
                        coupling.get(),
                        scale,
                        helicity,
                    )
                })
                .py_err()?;
            for (key, values) in keys.iter().zip(values) {
                result.set_item(key, array(py, values))?;
            }
            return Ok(result);
        }
        let evaluation = py
            .detach(|| {
                calculator.evaluate_subprocess_detailed(
                    subprocess,
                    &quantities,
                    &points,
                    coupling.get(),
                    scale,
                    helicity,
                )
            })
            .py_err()?;
        let values = PyDict::new(py);
        let errors = PyDict::new(py);
        let relative = PyDict::new(py);
        let met = PyDict::new(py);
        let names = PyDict::new(py);
        for (q, key) in keys.iter().enumerate() {
            values.set_item(key, array(py, evaluation.values[q].clone()))?;
            errors.set_item(key, array(py, evaluation.errors[q].clone()))?;
            relative.set_item(key, array(py, evaluation.relative_errors[q].clone()))?;
            met.set_item(key, PyArray1::from_vec(py, evaluation.term_met[q].clone()))?;
            names.set_item(key, &evaluation.names[q])?;
        }
        result.set_item("values", values)?;
        result.set_item("errors", errors)?;
        result.set_item("relative_errors", relative)?;
        result.set_item("met", met)?;
        result.set_item("point_met", PyArray1::from_vec(py, evaluation.met.clone()))?;
        result.set_item("failures", evaluation.failures.clone())?;
        result.set_item("names", names)?;
        result.set_item("precision_target", evaluation.precision_target)?;
        result.set_item("rerequested_points", evaluation.rerequested_points)?;
        result.set_item("inputs", inputs_dict(py, &calculator, scales.is_some())?)?;
        Ok(result)
    }

    /// The form factors F1..F4 of one contribution (``"heft"``, ``"top"``, ``"w"``,
    /// ``"z"``) in the old scripts' normalisation, with the provider's estimate of the
    /// amplitude's relative error. Returns ``values`` (complex, shape (n, 4)),
    /// ``relative_errors``, ``failures`` and ``tolerance``.
    #[pyo3(signature = (contribution, momenta=None, *, s=None, t=None, u=None, tolerance=None))]
    #[allow(clippy::too_many_arguments)]
    fn form_factors<'py>(
        &self,
        py: Python<'py>,
        contribution: &str,
        momenta: Option<Bound<'py, PyAny>>,
        s: Option<Bound<'py, PyAny>>,
        t: Option<Bound<'py, PyAny>>,
        u: Option<Bound<'py, PyAny>>,
        tolerance: Option<f64>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let contribution = contribution_of(contribution)?;
        let calculator = self.read();
        let points = points_of(
            &calculator,
            momenta.as_ref(),
            s.as_ref(),
            t.as_ref(),
            u.as_ref(),
        )?;
        let evaluation = py
            .detach(|| calculator.form_factors(contribution, &points, tolerance))
            .py_err()?;
        let n = evaluation.values.len();
        let flat: Vec<Complex64> = evaluation
            .values
            .iter()
            .flat_map(|row| row.iter().map(|z| Complex64::new(z.re, z.im)))
            .collect();
        let result = PyDict::new(py);
        result.set_item("values", PyArray1::from_vec(py, flat).reshape([n, 4])?)?;
        result.set_item("relative_errors", array(py, evaluation.relative_errors))?;
        result.set_item("failures", evaluation.failures)?;
        result.set_item("tolerance", evaluation.tolerance)?;
        Ok(result)
    }

    /// The form factors of a QCD piece (``"top"``, ``"bottom"``, ``"ytqcd"``, ...,
    /// ``"heft"``) for ``process`` at ``eps^eps_order``, or with ``remainder=True`` the
    /// finite remainder of the amplitude (Catani-subtracted, eps -> 0): pp_hj's
    /// normalisation, or the old plugin's with ``plugin=True`` (its tensor basis, Yukawa
    /// coupling and overall factor included). Returns ``values`` (complex, shape (n, 4) for
    /// ``g g > h g``, (n, 2) for a quark subprocess), ``errors`` (absolute bounds, same
    /// shape) and ``failures``.
    #[pyo3(signature = (contribution, momenta=None, *, s=None, t=None, u=None, process="g g > h g", eps_order=0, plugin=false, remainder=false))]
    #[allow(clippy::too_many_arguments)]
    fn qcd_form_factors<'py>(
        &self,
        py: Python<'py>,
        contribution: &str,
        momenta: Option<Bound<'py, PyAny>>,
        s: Option<Bound<'py, PyAny>>,
        t: Option<Bound<'py, PyAny>>,
        u: Option<Bound<'py, PyAny>>,
        process: &str,
        eps_order: i8,
        plugin: bool,
        remainder: bool,
    ) -> PyResult<Bound<'py, PyDict>> {
        let contribution = contribution_of(contribution)?;
        let subprocess = Subprocess::parse(process).py_err()?;
        let calculator = self.read();
        let points = points_of(
            &calculator,
            momenta.as_ref(),
            s.as_ref(),
            t.as_ref(),
            u.as_ref(),
        )?;
        let evaluation = py
            .detach(|| {
                if remainder {
                    calculator.qcd_finite_remainder(contribution, subprocess, &points, plugin)
                } else {
                    calculator.qcd_form_factors(contribution, subprocess, &points, eps_order, plugin)
                }
            })
            .py_err()?;
        let n = evaluation.values.len();
        let k = subprocess.channel().form_factor_count();
        let flat: Vec<Complex64> = evaluation
            .values
            .iter()
            .flat_map(|row| row[..k].iter().map(|z| Complex64::new(z.re, z.im)))
            .collect();
        let errors: Vec<f64> = evaluation.errors.iter().flat_map(|row| row[..k].to_vec()).collect();
        let result = PyDict::new(py);
        result.set_item("values", PyArray1::from_vec(py, flat).reshape([n, k])?)?;
        result.set_item("errors", PyArray1::from_vec(py, errors).reshape([n, k])?)?;
        result.set_item("failures", evaluation.failures)?;
        Ok(result)
    }

    /// The colour-stripped complex helicity amplitudes A(l1, l2, l4) of the coherent sum
    /// of ``contributions`` (names as in ``form_factors``), shape (n, 8), configurations
    /// in MadGraph order (---, --+, -+-, -++, +--, +-+, ++-, +++), HELAS phases. The
    /// eight ``(24/256) |A|^2`` add up to the helicity sum, which meets the precision
    /// target; a configuration is accurate to about the target times that sum (a strongly
    /// suppressed one evaluated with ``evaluate(helicity=...)`` gets more precise form
    /// factors and can differ much more relative to its own value).
    #[pyo3(signature = (contributions, momenta, *, alpha_s=None))]
    fn helicity_amplitudes<'py>(
        &self,
        py: Python<'py>,
        contributions: Bound<'py, PyAny>,
        momenta: Bound<'py, PyAny>,
        alpha_s: Option<Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let names = term_list(&contributions)?;
        let contributions: Vec<Contribution> = names
            .iter()
            .map(|n| contribution_of(n))
            .collect::<PyResult<_>>()?;
        let coupling = Coupling::of(alpha_s.as_ref())?;
        let calculator = self.read();
        let points = points_of(&calculator, Some(&momenta), None, None, None)?;
        let amplitudes = py
            .detach(|| calculator.helicity_amplitudes(&contributions, &points, coupling.get()))
            .py_err()?;
        let n = amplitudes.len();
        let flat: Vec<Complex64> = amplitudes
            .iter()
            .flat_map(|row| row.iter().map(|z| Complex64::new(z.re, z.im)))
            .collect();
        Ok(PyArray1::from_vec(py, flat).reshape([n, 8])?.into_any())
    }

    /// One of the old g g > H processes in GeV^2: ``"heft_born"``, ``"heft_virtual"``,
    /// ``"ew_heft_born"``, ``"ew_heft_virtual"`` (``bosons``: ``"both"``, ``"w"``,
    /// ``"z"``), with the old switches ``eps_order`` (0, -1, -2) and ``ew_loops``
    /// (2, 3, 99).
    #[pyo3(signature = (piece, *, bosons="both", mu_r=None, eps_order=0, ew_loops=99, alpha_s=None))]
    fn ggh(
        &self,
        piece: &str,
        bosons: &str,
        mu_r: Option<f64>,
        eps_order: i32,
        ew_loops: u32,
        alpha_s: Option<f64>,
    ) -> PyResult<f64> {
        let bosons = match bosons.to_ascii_lowercase().as_str() {
            "both" => EwBosons::Both,
            "w" => EwBosons::W,
            "z" => EwBosons::Z,
            other => {
                return Err(PyValueError::new_err(format!(
                    "bosons must be 'both', 'w' or 'z', got '{other}'"
                )));
            }
        };
        let piece = match piece {
            "heft_born" => GgHPiece::HeftBorn,
            "heft_virtual" => GgHPiece::HeftVirtual,
            "ew_heft_born" => GgHPiece::EwHeftBorn(bosons),
            "ew_heft_virtual" => GgHPiece::EwHeftVirtual(bosons),
            other => {
                return Err(PyValueError::new_err(format!(
                    "unknown g g > H piece '{other}' (heft_born, heft_virtual, ew_heft_born, ew_heft_virtual)"
                )));
            }
        };
        let options = ggh_options(mu_r, eps_order, ew_loops, alpha_s)?;
        self.read().ggh(piece, &options).py_err()
    }

    /// The g g > H quantity selected by old coupling orders, e.g.
    /// ``"GGHEFT^2==1 GGHEW^2==1 QCD^2==6"``, in GeV^2.
    #[pyo3(signature = (orders, *, mu_r=None, eps_order=0, ew_loops=99, alpha_s=None))]
    fn ggh_orders(
        &self,
        orders: &str,
        mu_r: Option<f64>,
        eps_order: i32,
        ew_loops: u32,
        alpha_s: Option<f64>,
    ) -> PyResult<f64> {
        let options = ggh_options(mu_r, eps_order, ew_loops, alpha_s)?;
        self.read().ggh_orders(orders, &options).py_err()
    }

    /// What was loaded into the point bank (loads it if needed).
    fn bank_sources<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let calculator = self.read();
        let sources = py.detach(|| calculator.bank_sources()).py_err()?;
        let list = PyList::empty(py);
        for source in &sources {
            list.append(load_report(py, source)?)?;
        }
        Ok(list)
    }

    /// The files of the bank directories that were skipped because they are point banks of
    /// another schema version (QCD banks belong in the ``qcd/`` subdirectory): a list of
    /// dicts with ``path`` and ``reason`` (each also recorded in ``warnings()``).
    fn bank_skipped<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let calculator = self.read();
        let skipped = py.detach(|| calculator.bank_skipped()).py_err()?;
        let list = PyList::empty(py);
        for file in &skipped {
            let entry = PyDict::new(py);
            entry.set_item("path", file.path.display().to_string())?;
            entry.set_item("reason", &file.reason)?;
            list.append(entry)?;
        }
        Ok(list)
    }

    /// Record counts of the point bank per family.
    fn bank_statistics<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let calculator = self.read();
        let all = py.detach(|| calculator.bank_statistics()).py_err()?;
        let list = PyList::empty(py);
        for entry in &all {
            list.append(stats(py, entry)?)?;
        }
        Ok(list)
    }

    /// Merge a bank file or a directory of ``*.pphj`` files into the bank.
    fn load_bank<'py>(&self, py: Python<'py>, path: PathBuf) -> PyResult<Bound<'py, PyList>> {
        let calculator = self.read();
        let reports = py.detach(|| calculator.load_bank(&path)).py_err()?;
        let list = PyList::empty(py);
        for report in &reports {
            list.append(load_report(py, report)?)?;
        }
        Ok(list)
    }

    /// Records (planar, non-planar) the bank gained since it was loaded.
    fn grown_records(&self) -> PyResult<(usize, usize)> {
        let [planar, nonplanar] = self.read().grown_records().py_err()?;
        Ok((planar, nonplanar))
    }

    /// Write the grown records to ``<directory>/<stem>_planar.pphj`` and
    /// ``<directory>/<stem>_nonplanar.pphj`` (replacing them).
    fn save_grown<'py>(
        &self,
        py: Python<'py>,
        directory: PathBuf,
        stem: &str,
    ) -> PyResult<Bound<'py, PyList>> {
        let calculator = self.read();
        let written = py
            .detach(|| calculator.save_grown(&directory, stem))
            .py_err()?;
        let list = PyList::empty(py);
        for (file, report) in &written {
            list.append(save_report(
                py,
                &file.path,
                Some(family_name(file.family)),
                report,
            )?)?;
        }
        Ok(list)
    }

    /// Append the grown records to ``<directory>/<stem>_planar.pphj`` and
    /// ``<directory>/<stem>_nonplanar.pphj`` (locked; safe for concurrent jobs).
    fn append_grown<'py>(
        &self,
        py: Python<'py>,
        directory: PathBuf,
        stem: &str,
    ) -> PyResult<Bound<'py, PyList>> {
        let calculator = self.read();
        let written = py
            .detach(|| calculator.append_grown(&directory, stem))
            .py_err()?;
        let list = PyList::empty(py);
        for (file, report) in &written {
            list.append(append_report(
                py,
                &file.path,
                family_name(file.family),
                report,
            )?)?;
        }
        Ok(list)
    }

    /// Save every record of one family (``"planar"`` or ``"nonplanar"``) to ``path``.
    fn save_bank<'py>(
        &self,
        py: Python<'py>,
        family: &str,
        path: PathBuf,
    ) -> PyResult<Bound<'py, PyDict>> {
        let family = parse_family(family).py_err()?;
        let calculator = self.read();
        let report = py.detach(|| calculator.save_bank(family, &path)).py_err()?;
        save_report(py, &path, Some(family_name(family)), &report)
    }

    /// The precision target.
    #[getter]
    fn precision_target(&self) -> f64 {
        self.read().precision_target()
    }

    /// Change the precision target (waits for running evaluations).
    fn set_precision_target(&self, target: f64) -> PyResult<()> {
        self.inner
            .write()
            .unwrap_or_else(|e| e.into_inner())
            .set_precision_target(target)
            .py_err()
    }

    /// The parameters.
    #[getter]
    fn parameters(&self) -> PyParameters {
        PyParameters {
            inner: self.read().parameters().clone(),
        }
    }

    /// Threads requested.
    #[getter]
    fn threads(&self) -> usize {
        self.read().threads()
    }

    /// Threads of the electroweak engine (1 without a Symbolica licence).
    #[getter]
    fn ew_threads(&self) -> usize {
        self.read().ew_threads()
    }

    /// Whether Symbolica was licensed when the calculator was built.
    #[getter]
    fn licensed(&self) -> bool {
        self.read().licensed()
    }

    /// The deterministic work budget of every electroweak point, in kernel-chart units.
    #[getter]
    fn work_budget(&self) -> u64 {
        self.read().work_budget()
    }

    /// Whether the electroweak engine has been built.
    #[getter]
    fn ew_ready(&self) -> bool {
        self.read().ew_ready()
    }

    /// Whether the point bank has been loaded.
    #[getter]
    fn bank_ready(&self) -> bool {
        self.read().bank_ready()
    }

    /// Warnings recorded so far (licence, electroweak engine, a bottom-mass QCD piece at
    /// nf = 5).
    #[getter]
    fn warnings(&self) -> Vec<String> {
        self.read().warnings()
    }

    /// The QCD options.
    #[getter]
    fn qcd(&self) -> PyQcdOptions {
        PyQcdOptions {
            inner: *self.read().qcd_options(),
        }
    }

    /// The masses and inputs the calculator evaluates with (floats) and its QCD options:
    /// ``MH``, ``MT``, ``ymt``, ``MB``, ``ymb``, ``MZ``, ``MW``, ``aEWM1``, ``Gf``, ``aS``
    /// and ``qcd`` (``nf``, ``mu_r``, ``mu_m``, ``mass_scheme``, ``yukawa_scheme``,
    /// ``bottom_mass_scheme``, ``bottom_yukawa_scheme``, ``output``: keywords of
    /// ``QcdOptions``, with the bottom quark's schemes in effect, so that
    /// ``QcdOptions(**inputs["qcd"])`` gives the same options; ``mu_r`` is left out for a
    /// per-point scale, ``mu_m`` when it follows ``mu_r``).
    fn inputs<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        inputs_dict(py, &self.read(), false)
    }

    fn __repr__(&self) -> String {
        format!("{:?}", *self.read())
    }
}

/// The inputs of a calculator as a dict (see ``Calculator.inputs``).
fn inputs_dict<'py>(
    py: Python<'py>,
    calculator: &Calculator,
    per_point_mu_r: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let parameters = calculator.parameters();
    let inputs = parameters.inputs();
    let dict = PyDict::new(py);
    for (name, value) in [
        ("aEWM1", &inputs.aewm1),
        ("Gf", &inputs.gf),
        ("MZ", &inputs.mz),
        ("MH", &inputs.mh),
        ("MT", &inputs.mt),
        ("ymt", &inputs.ymt),
        ("MB", &inputs.mb),
        ("ymb", &inputs.ymb),
        ("aS", &inputs.alpha_s),
    ] {
        dict.set_item(name, value.to_f64())?;
    }
    dict.set_item("MW", parameters.mw())?;
    let options = calculator.qcd_options();
    let qcd = PyDict::new(py);
    qcd.set_item("nf", options.nf)?;
    // every entry is a keyword of QcdOptions: mu_r is left out for a per-point scale,
    // mu_m when it follows mu_r
    if !per_point_mu_r {
        qcd.set_item("mu_r", options.mu_r_or(parameters.mh()))?;
    }
    if let Some(mu) = options.mu_m {
        qcd.set_item("mu_m", mu)?;
    }
    for (name, scheme) in options.scheme_entries() {
        qcd.set_item(name, scheme)?;
    }
    qcd.set_item("output", options.output.label())?;
    dict.set_item("qcd", qcd)?;
    Ok(dict)
}

fn ggh_options(
    mu_r: Option<f64>,
    eps_order: i32,
    ew_loops: u32,
    alpha_s: Option<f64>,
) -> PyResult<GgHOptions> {
    let eps_order = match eps_order {
        0 => EpsOrder::Finite,
        -1 => EpsOrder::SinglePole,
        -2 => EpsOrder::DoublePole,
        other => {
            return Err(PyValueError::new_err(format!(
                "eps_order must be 0, -1 or -2, got {other}"
            )));
        }
    };
    let ew_loops = match ew_loops {
        2 => EwLoops::TwoLoop,
        3 => EwLoops::ThreeLoop,
        99 => EwLoops::Both,
        other => {
            return Err(PyValueError::new_err(format!(
                "ew_loops must be 2, 3 or 99, got {other}"
            )));
        }
    };
    Ok(GgHOptions {
        mu_r,
        eps_order,
        ew_loops,
        alpha_s,
    })
}

/// The version of pp_hj.
#[pyfunction]
fn version() -> &'static str {
    env!("CARGO_PKG_VERSION")
}

/// Whether Symbolica runs licensed: ``{"licensed": bool, "max_threads": int | None,
/// "summary": str, "usable_here": bool}`` (``max_threads`` is the number of threads the
/// electroweak engine may use, None for any number; ``usable_here`` whether the calling
/// thread may do symbolic work now: always with a licence, without one when it owns
/// Symbolica in this process or nobody does).
#[pyfunction]
fn licence_status_dict(py: Python<'_>) -> PyResult<Bound<'_, PyDict>> {
    let status = licence_status();
    let dict = PyDict::new(py);
    dict.set_item("licensed", status.licensed)?;
    dict.set_item("max_threads", status.max_threads)?;
    dict.set_item("summary", status.summary)?;
    dict.set_item("usable_here", symbolic_guard::usable_here())?;
    Ok(dict)
}

/// The named quantities: a list of ``{"name", "identifier", "orders"}``.
#[pyfunction]
fn terms(py: Python<'_>) -> PyResult<Bound<'_, PyList>> {
    let list = PyList::empty(py);
    for quantity in NamedTerm::standard() {
        let dict = PyDict::new(py);
        dict.set_item("name", quantity.name())?;
        dict.set_item("identifier", quantity.identifier())?;
        dict.set_item("orders", quantity.orders())?;
        list.append(dict)?;
    }
    Ok(list)
}

/// The readable name of a term given in any spelling (e.g. ``"GGGHEW^2==2"`` ->
/// ``"|EW|^2"``).
#[pyfunction]
fn term_name(text: &str) -> PyResult<String> {
    Ok(NamedTerm::parse(text).py_err()?.name().to_string())
}

/// The phase-space point of MadGraph's standalone check program (RAMBO at sqrt(s) =
/// 1000 GeV with the RANMAR seeds 1802, 9373), shape (4, 4), MadGraph order, for the
/// Higgs mass ``mh`` (default 125, that of ``Parameters()``; 125.09 for the old
/// electroweak code's point). ``mh`` must satisfy 0 <= mh < 1000 GeV (ValueError
/// otherwise).
#[pyfunction]
#[pyo3(signature = (mh=125.0))]
fn check_momenta(py: Python<'_>, mh: f64) -> PyResult<Bound<'_, PyAny>> {
    if !(mh.is_finite() && (0.0..CHECK_SQRT_S).contains(&mh)) {
        return Err(PyValueError::new_err(format!(
            "the Higgs mass must satisfy 0 <= mh < {CHECK_SQRT_S} GeV (the check point's \
             sqrt(s)), got {mh}"
        )));
    }
    let rows = check_point(mh).momenta.concat();
    Ok(PyArray1::from_vec(py, rows).reshape([4, 4])?.into_any())
}

/// Merge bank files or directories into ``<directory>/<stem>_planar.pphj`` and
/// ``<directory>/<stem>_nonplanar.pphj``; the more accurate record wins at equal points.
#[pyfunction]
fn merge_banks<'py>(
    py: Python<'py>,
    inputs: Vec<PathBuf>,
    directory: PathBuf,
    stem: &str,
) -> PyResult<Bound<'py, PyList>> {
    let written = py
        .detach(|| calculator::merge_banks(&inputs, &directory, stem))
        .py_err()?;
    let list = PyList::empty(py);
    for (path, report) in &written {
        list.append(save_report(py, path, None, report)?)?;
    }
    Ok(list)
}

/// Check a bank file (``deep=True`` decodes every record).
#[pyfunction]
#[pyo3(signature = (path, deep=false))]
fn verify_bank(py: Python<'_>, path: PathBuf, deep: bool) -> PyResult<Bound<'_, PyDict>> {
    let report = py
        .detach(|| calculator::verify_bank(&path, deep))
        .py_err()?;
    verify_report(py, &report)
}

#[pymodule]
fn _pp_hj(m: &Bound<'_, PyModule>) -> PyResult<()> {
    let py = m.py();
    m.add_class::<PyParameters>()?;
    m.add_class::<PyCalculator>()?;
    m.add_class::<PyQcdOptions>()?;
    m.add_function(wrap_pyfunction!(version, m)?)?;
    m.add_function(wrap_pyfunction!(licence_status_dict, m)?)?;
    m.add_function(wrap_pyfunction!(terms, m)?)?;
    m.add_function(wrap_pyfunction!(term_name, m)?)?;
    m.add_function(wrap_pyfunction!(check_momenta, m)?)?;
    m.add_function(wrap_pyfunction!(merge_banks, m)?)?;
    m.add_function(wrap_pyfunction!(verify_bank, m)?)?;
    m.add("PpHjError", py.get_type::<PpHjError>())?;
    m.add("KinematicsError", py.get_type::<KinematicsError>())?;
    m.add("CacheError", py.get_type::<CacheError>())?;
    m.add("MissingBankError", py.get_type::<MissingBankError>())?;
    m.add("TransportError", py.get_type::<TransportError>())?;
    m.add("BudgetError", py.get_type::<BudgetError>())?;
    m.add("AccuracyError", py.get_type::<AccuracyError>())?;
    m.add("UnsupportedError", py.get_type::<UnsupportedError>())?;
    let licence_error =
        LICENCE_ERROR.get_or_try_init(py, || create_licence_error(py).map(Bound::unbind))?;
    m.add("LicenceError", licence_error.bind(py))?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    Ok(())
}
