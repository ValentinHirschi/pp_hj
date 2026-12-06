//! Python bindings of `pp_hj`: a thin wrapper of [`pp_hj::calculator`] that exchanges
//! numpy arrays. The extension module is `pp_hj._pp_hj`; the package `pp_hj`
//! (`python/pp_hj/__init__.py`) re-exports it. Every evaluation releases the GIL.
//!
//! # Progress and interruption
//!
//! A quick call ([`pp_hj::calculator::is_quick`]: HEFT and the one-loop amplitudes from
//! their closed forms, at most 64 points; and `g g > H`) without a progress display runs
//! inline, the GIL released, without a monitor: a worker thread would cost more than the
//! call (about 0.15 ms against 10-20 µs for one point); Ctrl-C takes effect when it
//! returns. Every other evaluation runs under a [`pp_hj::progress::Monitor`] (`monitored`). With a
//! Symbolica licence the work runs on a worker thread while the calling thread polls ten
//! times a second: it runs Python's signal handlers ([`Python::check_signals`]: Ctrl-C,
//! marimo's and Jupyter's interrupt buttons raise `KeyboardInterrupt` there) and feeds the
//! progress display of the call (``progress=``). An exception from either cancels the
//! monitor; the call waits until the work has stopped (within about one Taylor chart of a
//! transport, one electroweak point or one QCD form-factor point) and raises it. Without a
//! licence the work stays on the calling thread, which owns Symbolica, and the same checks
//! run from the work's own checkpoints ([`pp_hj::progress::Monitor::poll_on_this_thread`]).
//! So it does on a platform without threads ([`pp_hj::platform::THREADS`]: the WebAssembly
//! build for Pyodide, where the interrupt is the one the page writes into Pyodide's
//! interrupt buffer): there no call ever starts a thread.
//!
//! # Locks
//!
//! A calculator is read by every call and written by `set_precision_target`, which waits
//! for the running calls. Those may need the GIL to finish (their progress and result
//! objects), so no thread waits for the lock while it holds the GIL: the writer waits
//! with the GIL released, and so does a reader that finds the lock taken (a waiting writer
//! holds back new readers).

use std::path::PathBuf;
use std::sync::{Arc, Mutex, RwLock, RwLockReadGuard, TryLockError};
use std::time::{Duration, Instant};

use numpy::{AllowTypeChange, Complex64, PyArray1, PyArrayLike1, PyArrayLikeDyn, PyArrayMethods};
use pyo3::create_exception;
use pyo3::exceptions::{
    PyException, PyKeyboardInterrupt, PyOSError, PyRuntimeError, PyUserWarning, PyValueError,
};
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::{PyBool, PyDict, PyList, PyModule, PyString, PyTuple, PyType};

use pp_hj::cache::{
    AppendReport, BankStats, LoadReport, SaveReport, VerifyReport, family_name, format_rational,
    parse_family,
};
use pp_hj::calculator::madgraph::{CHECK_SQRT_S, check_point, parse_param_card};
use pp_hj::calculator::{
    self, Calculator, GgHEvaluation, GgHOptions, GgHPiece, NamedTerm, Points, Shortfall, is_quick,
    licence_status,
};
use pp_hj::ggh::{EpsOrder, EwBosons, EwLoops, GgHHelicity};
use pp_hj::matrix_element::{AlphaS, HelicitySelection};
use pp_hj::params::{Parameters, SmInputs, decimal, decimal_from_f64};
use pp_hj::progress::{Monitor, SetupRecord, Snapshot};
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
     install the grid with `pp_hj grids fetch` or `pp_hj.grids.fetch()`)."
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
create_exception!(
    pp_hj,
    PrecisionWarning,
    PyUserWarning,
    "Values of a plain evaluation (``evaluate`` without ``detailed``) missed the precision \
     target; they are returned (``detailed=True`` flags them point by point). A value \
     without a significant digit raises AccuracyError instead."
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
        // a cancellation that no Python exception caused (the interrupts re-raise theirs)
        Error::Cancelled(_) => PyKeyboardInterrupt::new_err(message),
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

/// How often the calling thread of a monitored call checks Python's signals and feeds the
/// progress display.
const POLL: Duration = Duration::from_millis(100);

/// The progress display of one call: a Python callable fed with the state (``progress=``)
/// and the call's title.
struct Report<'py> {
    display: Option<Bound<'py, PyAny>>,
    title: String,
}

impl<'py> Report<'py> {
    /// The display that ``progress`` asks for: None (the calculator's default), False
    /// (none), True (``pp_hj.progress.default_display(title)``: a terminal line, a marimo
    /// progress bar or a Jupyter display, or none) or a callable taking the state dict.
    /// `title` is called only when one of them is asked for.
    fn of(
        py: Python<'py>,
        progress: Option<&Bound<'py, PyAny>>,
        default: Option<&Py<PyAny>>,
        title: impl FnOnce() -> String,
    ) -> PyResult<Self> {
        let chosen = match progress {
            Some(value) if !value.is_none() => value.clone(),
            _ => match default {
                Some(value) => value.bind(py).clone(),
                None => {
                    return Ok(Report {
                        display: None,
                        title: String::new(),
                    });
                }
            },
        };
        let title = title();
        let display = if chosen.is_instance_of::<PyBool>() {
            if chosen.extract::<bool>()? {
                let display = py
                    .import("pp_hj.progress")?
                    .call_method1("default_display", (&title,))?;
                (!display.is_none()).then_some(display)
            } else {
                None
            }
        } else if chosen.is_callable() {
            Some(chosen)
        } else {
            return Err(PyValueError::new_err(
                "progress must be None, True, False or a callable that takes the progress state (a dict)",
            ));
        };
        Ok(Report { display, title })
    }

    /// Feed the display with the monitor's state.
    fn feed(&self, py: Python<'py>, snapshot: &Snapshot, status: &str) -> PyResult<()> {
        match &self.display {
            Some(display) => display.call1((state(py, snapshot, &self.title, status)?,)).map(|_| ()),
            None => Ok(()),
        }
    }
}

/// A finished set-up stage as Python sees it: ``kind`` (``"coefficients"``, ``"electroweak
/// engine"``, ``"transport kernel"``, ``"general route"``), ``loops`` (1 or 2), ``subject``
/// (the subprocess of coefficient functions, the mass of a general route's equations, else
/// empty), ``what`` (what was built, in the past tense), ``kept`` (``"process"``,
/// ``"machine"`` or ``"calculator"``), ``once`` (the same in words: ``"once per visit of the
/// page"``), ``seconds``, and ``text``, the sentence made of them.
fn setup_dict<'py>(py: Python<'py>, record: &SetupRecord) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("kind", record.setup.kind.name())?;
    dict.set_item("loops", record.setup.loops)?;
    dict.set_item("subject", &record.setup.subject)?;
    dict.set_item("what", &record.setup.done)?;
    dict.set_item("kept", record.setup.kept.name())?;
    dict.set_item("once", record.setup.kept.once())?;
    dict.set_item("seconds", record.seconds)?;
    dict.set_item("text", record.to_string())?;
    Ok(dict)
}

fn setup_list<'py>(py: Python<'py>, records: &[SetupRecord]) -> PyResult<Bound<'py, PyList>> {
    let list = PyList::empty(py);
    for record in records {
        list.append(setup_dict(py, record)?)?;
    }
    Ok(list)
}

/// The progress state handed to displays: the counters of [`Snapshot`], ``title``,
/// ``fraction`` (None before any work is announced), ``status`` (``"running"``,
/// ``"cancelling"``, then ``"done"``, ``"failed"`` or ``"cancelled"``), ``finished``,
/// ``setup_done``, the set-up stages the call has finished ([`setup_dict`]), and
/// ``setup_brief``, whether the set-up stage in progress states no duration.
fn state<'py>(py: Python<'py>, snapshot: &Snapshot, title: &str, status: &str) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("title", title)?;
    dict.set_item("status", status)?;
    dict.set_item("finished", !matches!(status, "running" | "cancelling"))?;
    dict.set_item("stage", snapshot.stage.name())?;
    dict.set_item("detail", &snapshot.detail)?;
    dict.set_item("points_done", snapshot.points_done)?;
    dict.set_item("points_total", snapshot.points_total)?;
    dict.set_item("transports_done", snapshot.transports_done)?;
    dict.set_item("transports_planned", snapshot.transports_planned)?;
    dict.set_item("charts", snapshot.charts)?;
    dict.set_item("bytes_done", snapshot.bytes_done)?;
    dict.set_item("bytes_total", snapshot.bytes_total)?;
    dict.set_item("cancelled", snapshot.cancelled)?;
    dict.set_item("elapsed", snapshot.elapsed)?;
    dict.set_item("fraction", snapshot.fraction())?;
    dict.set_item("setup_done", setup_list(py, &snapshot.setups)?)?;
    dict.set_item("setup_brief", snapshot.setup_brief)?;
    Ok(dict)
}

/// Run `work` under a new monitor, with the progress display of `report`, interruptible
/// (module documentation). An interrupt (``KeyboardInterrupt``, or any exception that a
/// signal handler or the display raises) cancels the work; it is raised once the work has
/// stopped, and the calculator stays usable. A cancellation without a Python exception
/// raises ``KeyboardInterrupt`` as well.
fn monitored<T: Send>(
    py: Python<'_>,
    report: &Report<'_>,
    work: impl FnOnce() -> pp_hj::Result<T> + Send,
) -> PyResult<T> {
    monitored_with_setups(py, report, work).map(|(value, _)| value)
}

/// [`monitored`], and the set-up stages that the call finished, for the `meta` of its
/// result. They are the call's own: a display that makes another call (in its closing call
/// too) does not change them.
fn monitored_with_setups<T: Send>(
    py: Python<'_>,
    report: &Report<'_>,
    work: impl FnOnce() -> pp_hj::Result<T> + Send,
) -> PyResult<(T, Vec<SetupRecord>)> {
    let monitor = Monitor::new();
    // a worker thread needs a licensed Symbolica (an unlicensed one belongs to one thread)
    // and a platform that has threads
    let (result, pending) = if symbolic_guard::is_licensed() && pp_hj::platform::THREADS {
        on_worker(py, report, &monitor, work)?
    } else {
        on_this_thread(py, report, &monitor, work)
    };
    let status = match (&pending, &result) {
        (Some(_), _) | (None, Err(Error::Cancelled(_))) => "cancelled",
        (None, Ok(_)) => "done",
        (None, Err(_)) => "failed",
    };
    let snapshot = monitor.snapshot();
    let closing = report.feed(py, &snapshot, status);
    if let Some(error) = pending {
        return Err(error);
    }
    let value = result.py_err()?;
    if let Err(error) = closing {
        // the result is complete: an exception of the display's closing call is reported,
        // not raised (an interrupt still is)
        if error.is_instance_of::<PyKeyboardInterrupt>(py) {
            return Err(error);
        }
        error.write_unraisable(py, report.display.as_ref());
    }
    Ok((value, snapshot.setups))
}

/// Run the work of a call: inline, the GIL released and without a monitor, when it is
/// quick and no progress display is asked for (module documentation); else
/// [`monitored_with_setups`]. Returns the value and the set-up stages the call finished
/// (none for a call that ran inline: such a call builds nothing).
fn run_call<T: Send>(
    py: Python<'_>,
    report: &Report<'_>,
    quick: bool,
    work: impl FnOnce() -> pp_hj::Result<T> + Send,
) -> PyResult<(T, Vec<SetupRecord>)> {
    if quick && report.display.is_none() {
        return Ok((py.detach(work).py_err()?, Vec::new()));
    }
    monitored_with_setups(py, report, work)
}

/// Report the shortfall of a plain evaluation: in the calculator's warnings and as a
/// ``PrecisionWarning`` (which a warnings filter may turn into an exception).
fn warn_shortfall(py: Python<'_>, calculator: &Calculator, shortfall: &Shortfall) -> PyResult<()> {
    calculator.record_shortfall(shortfall, false);
    let message = std::ffi::CString::new(shortfall.to_string().replace('\0', " ")).unwrap_or_default();
    PyErr::warn(py, py.get_type::<PrecisionWarning>().as_any(), &message, 1)
}

/// The work on a worker thread, the calling thread polling (licensed Symbolica).
fn on_worker<T: Send>(
    py: Python<'_>,
    report: &Report<'_>,
    monitor: &Monitor,
    work: impl FnOnce() -> pp_hj::Result<T> + Send,
) -> PyResult<(pp_hj::Result<T>, Option<PyErr>)> {
    let caller = std::thread::current();
    std::thread::scope(|scope| {
        let worker = std::thread::Builder::new()
            .name("pp_hj-call".into())
            .spawn_scoped(scope, move || {
                let result = monitor.run(work);
                caller.unpark();
                result
            })
            .map_err(|error| PyRuntimeError::new_err(format!("cannot start the worker thread of a pp_hj call: {error}")))?;
        let mut pending: Option<PyErr> = None;
        while !worker.is_finished() {
            py.detach(|| std::thread::park_timeout(POLL));
            if worker.is_finished() {
                break;
            }
            match (py.check_signals(), pending.is_some()) {
                (Err(error), false) => {
                    monitor.cancel();
                    pending = Some(error);
                }
                // further interrupts while the work stops are absorbed
                (Err(_), true) => {}
                (Ok(()), false) => {
                    if let Err(error) = report.feed(py, &monitor.snapshot(), "running") {
                        monitor.cancel();
                        pending = Some(error);
                    }
                }
                (Ok(()), true) => {
                    let _ = report.feed(py, &monitor.snapshot(), "cancelling");
                }
            }
        }
        let result = worker.join().unwrap_or_else(|panic| std::panic::resume_unwind(panic));
        Ok((result, pending))
    })
}

/// The work on the calling thread (no licence: it owns Symbolica; or a platform without
/// threads); the checks of the work poll Python's signals and feed the display.
fn on_this_thread<T: Send>(
    py: Python<'_>,
    report: &Report<'_>,
    monitor: &Monitor,
    work: impl FnOnce() -> pp_hj::Result<T> + Send,
) -> (pp_hj::Result<T>, Option<PyErr>) {
    let pending: Arc<Mutex<Option<PyErr>>> = Arc::default();
    {
        let pending = pending.clone();
        let display = report.display.as_ref().map(|display| display.clone().unbind());
        let title = report.title.clone();
        monitor.poll_on_this_thread(POLL, move |snapshot| {
            Python::attach(|py| {
                if pending.lock().unwrap_or_else(|e| e.into_inner()).is_some() {
                    return true;
                }
                // the display is called with no lock held: it may make pp_hj calls of its own
                let checked = py.check_signals().and_then(|()| match &display {
                    Some(display) => display
                        .bind(py)
                        .call1((state(py, snapshot, &title, "running")?,))
                        .map(|_| ()),
                    None => Ok(()),
                });
                match checked {
                    Ok(()) => false,
                    Err(error) => {
                        *pending.lock().unwrap_or_else(|e| e.into_inner()) = Some(error);
                        true
                    }
                }
            })
        });
    }
    let result = py.detach(|| monitor.run(work));
    monitor.clear_poll();
    let pending = pending.lock().unwrap_or_else(|e| e.into_inner()).take();
    (result, pending)
}

/// The module `pp_hj.results`, imported on first use.
static RESULTS: PyOnceLock<Py<PyModule>> = PyOnceLock::new();

/// A result object of the package (``pp_hj.results``): the class `class` built from
/// `data` (a dict subclass with the same keys) and the keywords `meta`.
fn result_object<'py>(
    py: Python<'py>,
    class: &str,
    data: Bound<'py, PyDict>,
    meta: Bound<'py, PyDict>,
) -> PyResult<Bound<'py, PyAny>> {
    let results = RESULTS.get_or_try_init(py, || py.import("pp_hj.results").map(Bound::unbind))?;
    results.bind(py).getattr(class)?.call((data,), Some(&meta))
}

/// What a result object shows besides its data: the points (``s``, ``t``, ``u`` where they
/// can be computed), the process, the seconds the call took and, in ``setup``, the set-up
/// stages it finished on the way (`setups`, as [`setup_dict`]; their seconds are part of
/// ``seconds``).
fn meta<'py>(
    py: Python<'py>,
    calculator: &Calculator,
    points: &Points,
    process: &str,
    seconds: f64,
    setups: &[SetupRecord],
) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    if let Ok(batch) = calculator.kinematics(points) {
        dict.set_item("s", array(py, batch.s.clone()))?;
        dict.set_item("t", array(py, batch.t.clone()))?;
        dict.set_item("u", array(py, batch.u.clone()))?;
    }
    dict.set_item("mh", calculator.parameters().mh())?;
    dict.set_item("process", process)?;
    dict.set_item("seconds", seconds)?;
    dict.set_item("setup", setup_list(py, setups)?)?;
    Ok(dict)
}

/// A short title of a call for its progress display.
fn title(what: &str, process: &str, points: usize) -> String {
    format!("{what} · {process} · {points} point{}", if points == 1 { "" } else { "s" })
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

/// The helicity selection as text: ``"summed"`` or the configuration (``"+-+"``).
fn helicity_text(helicity: HelicitySelection) -> String {
    match helicity {
        HelicitySelection::Summed => "summed".into(),
        HelicitySelection::Configuration(configuration) => configuration.to_string(),
    }
}

/// The gluon helicities of `g g > H`: None (summed), an index 0..3, a tuple `(l1, l2)` or a
/// pattern such as `"++"`.
fn ggh_helicity_of(value: Option<&Bound<'_, PyAny>>) -> PyResult<Option<GgHHelicity>> {
    let message = "helicity must be None, an index 0..3, a tuple (l1, l2) or a pattern such as '++'";
    let Some(value) = value.filter(|v| !v.is_none()) else {
        return Ok(None);
    };
    if value.is_instance_of::<PyBool>() {
        return Err(PyValueError::new_err(format!("{message}, not a bool")));
    }
    let configuration = if let Ok(index) = value.extract::<usize>() {
        GgHHelicity::from_index(index)
    } else if let Ok(text) = value.cast::<PyString>() {
        GgHHelicity::parse(text.to_str()?)
    } else if let Ok((l1, l2)) = value.extract::<(i8, i8)>() {
        GgHHelicity::new(l1, l2)
    } else {
        return Err(PyValueError::new_err(message));
    };
    Ok(Some(configuration.py_err()?))
}

/// A `g g > H` result: the value, or with `detailed` a dict with its error estimate.
fn ggh_result<'py>(py: Python<'py>, evaluation: &GgHEvaluation, detailed: bool) -> PyResult<Bound<'py, PyAny>> {
    if !detailed {
        return Ok(evaluation.value.into_pyobject(py)?.into_any());
    }
    let result = PyDict::new(py);
    result.set_item("value", evaluation.value)?;
    result.set_item("error", evaluation.error)?;
    result.set_item("relative_error", evaluation.relative_error)?;
    result.set_item("met", evaluation.met)?;
    result.set_item("precision_target", evaluation.precision_target)?;
    result.set_item(
        "helicity",
        evaluation.helicity.map_or_else(|| "summed".to_string(), |h| h.to_string()),
    )?;
    Ok(result.into_any())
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
/// ``grow_grid``: grow the grid during the run (off by default; ``grow_bank`` is the same
/// switch under its earlier name). Both engines keep their useful transported results, so
/// that later points start nearer, and the calculator writes them into the grid's grown
/// layer (``<grid>/grown``, or ``grown_dir``) at the end of every evaluation (also an
/// interrupted one) and on ``save_grid()``; ``pp_hj.grids.pack(...)`` packs the grown grid
/// to share it. ``grown_dir``: the grown layer to write to and to read in addition to the
/// grid's own.
///
/// ``progress``: the default progress display of the calculator's evaluations (the
/// ``progress=`` of each call overrides it): None or False (none, the default), True (a
/// live display: one line on a terminal, a progress bar in marimo, an updated line in
/// Jupyter; ``pp_hj.progress.default_display``) or a callable that takes the progress
/// state, a dict (``pp_hj.progress``). Every evaluation can be interrupted with Ctrl-C (or
/// a notebook's interrupt button): the work stops within about a second, the
/// ``KeyboardInterrupt`` is raised, and the calculator stays usable.
///
/// Without a Symbolica licence, building a calculator (unless it is given derived
/// Parameters) and every electroweak evaluation must happen on the one thread that owns
/// Symbolica in this process: the first thread that needed it, until that thread exits.
/// Other threads get ``LicenceError`` instead of an abort; HEFT and top-loop evaluations
/// work on any thread.
#[pyclass(frozen, name = "Calculator", module = "pp_hj")]
struct PyCalculator {
    inner: RwLock<Calculator>,
    progress: Option<Py<PyAny>>,
}

impl PyCalculator {
    /// The calculator for reading (module documentation, *Locks*): at once when the lock
    /// is free; else the GIL is released until a writer is done.
    fn read(&self, py: Python<'_>) -> RwLockReadGuard<'_, Calculator> {
        loop {
            match self.inner.try_read() {
                Ok(guard) => return guard,
                Err(TryLockError::Poisoned(poisoned)) => return poisoned.into_inner(),
                Err(TryLockError::WouldBlock) => py.detach(|| drop(self.inner.read())),
            }
        }
    }
}

#[pymethods]
impl PyCalculator {
    #[new]
    #[pyo3(signature = (parameters=None, *, precision_target=1e-5, threads=1, banks=None, default_banks=true, grow_grid=false, grow_bank=false, grown_dir=None, momentum_tolerance=1e-6, work_budget=None, qcd=None, qcd_banks=None, qcd_region=None, qcd_transport=None, qcd_transport_charts=None, qcd_transport_seconds=None, progress=None))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        py: Python<'_>,
        parameters: Option<&PyParameters>,
        precision_target: f64,
        threads: usize,
        banks: Option<Vec<PathBuf>>,
        default_banks: bool,
        grow_grid: bool,
        grow_bank: bool,
        grown_dir: Option<PathBuf>,
        momentum_tolerance: f64,
        work_budget: Option<u64>,
        qcd: Option<&PyQcdOptions>,
        qcd_banks: Option<Vec<PathBuf>>,
        qcd_region: Option<String>,
        qcd_transport: Option<String>,
        qcd_transport_charts: Option<usize>,
        qcd_transport_seconds: Option<f64>,
        progress: Option<Bound<'_, PyAny>>,
    ) -> PyResult<Self> {
        let progress = match progress {
            Some(value) if !value.is_none() => {
                if !(value.is_instance_of::<PyBool>() || value.is_callable()) {
                    return Err(PyValueError::new_err(
                        "progress must be None, True, False or a callable that takes the progress state (a dict)",
                    ));
                }
                Some(value.unbind())
            }
            _ => None,
        };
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
            .grow_grid(grow_grid || grow_bank)
            .momentum_tolerance(momentum_tolerance);
        if let Some(directory) = grown_dir {
            builder = builder.grown_dir(directory);
        }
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
        let calculator = py.detach(|| builder.build()).py_err()?;
        Ok(Self {
            inner: RwLock::new(calculator),
            progress,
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
    /// ``progress``: the progress display of the call (None: the calculator's, see
    /// ``Calculator``). Ctrl-C (or a notebook's interrupt button) stops the call within about
    /// a second and raises ``KeyboardInterrupt``; the calculator stays usable.
    ///
    /// Without ``detailed``, a value without a significant digit (an estimated relative
    /// error of 1 or more) raises ``AccuracyError`` naming the point; values that miss the
    /// precision target by less are returned with one ``pp_hj.PrecisionWarning`` per call
    /// (also in ``warnings``). ``detailed=True`` returns every point with its errors and
    /// flags.
    ///
    /// Terms with the W or Z amplitudes (``W``, ``Z``, ``EW``) and terms with two-loop QCD
    /// pieces cannot share one call (``UnsupportedError``): evaluate them in separate calls.
    /// Their interference (``"2Re(W ytqcd*)"``) is not available: neither old plugin had it.
    ///
    /// Returns ``{term: values}`` (a ``pp_hj.results.Values``, a dict); with
    /// ``detailed=True`` a ``pp_hj.results.Evaluation`` (a dict) with ``values``,
    /// ``errors``, ``relative_errors`` and ``met`` (each ``{term: array}``),
    /// ``point_met``, ``failures``, ``names``, ``precision_target``,
    /// ``rerequested_points`` and ``inputs`` (the masses and QCD options used). Both
    /// display as tables in marimo and Jupyter and keep the points (``.s``, ``.t``, ``.u``),
    /// the process and the seconds of the call as attributes.
    #[pyo3(signature = (momenta=None, *, s=None, t=None, u=None, terms, alpha_s=None, helicity=None, detailed=false, process="g g > h g", mu_r=None, progress=None))]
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
        progress: Option<Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let subprocess = Subprocess::parse(process).py_err()?;
        let keys = term_list(&terms)?;
        let quantities: Vec<NamedTerm> = keys
            .iter()
            .map(|k| NamedTerm::parse(k))
            .collect::<pp_hj::Result<_>>()
            .py_err()?;
        let coupling = Coupling::of(alpha_s.as_ref())?;
        let helicity = helicity_of(helicity.as_ref())?;
        let calculator = self.read(py);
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
        // The evaluation runs inline when it is quick, else monitored (module
        // documentation): on a worker thread with a licence, on this thread without one (the
        // electroweak engine and the QCD transports must then run on the thread that owns
        // Symbolica).
        let quick = calculator.is_quick_evaluation(subprocess, &quantities, points.len());
        let report = Report::of(
            py,
            progress.as_ref(),
            self.progress.as_ref(),
            || title(&keys.join(", "), subprocess.label(), points.len()),
        )?;
        let calc: &Calculator = &calculator;
        let clock = Instant::now();
        let result = PyDict::new(py);
        let helicity_label = helicity_text(helicity);
        if !detailed {
            let ((values, shortfall), setups) = run_call(py, &report, quick, || {
                calc.evaluate_subprocess_with_shortfall(subprocess, &quantities, &points, coupling.get(), scale, helicity)
            })?;
            if let Some(shortfall) = &shortfall {
                warn_shortfall(py, calc, shortfall)?;
            }
            for (key, values) in keys.iter().zip(values) {
                result.set_item(key, array(py, values))?;
            }
            let meta = meta(py, calc, &points, subprocess.label(), clock.elapsed().as_secs_f64(), &setups)?;
            meta.set_item("helicity", &helicity_label)?;
            meta.set_item("output", calc.qcd_options().output.label())?;
            return result_object(py, "Values", result, meta);
        }
        let (evaluation, setups) = run_call(py, &report, quick, || {
            calc.evaluate_subprocess_detailed(subprocess, &quantities, &points, coupling.get(), scale, helicity)
        })?;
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
        let meta = meta(py, calc, &points, subprocess.label(), clock.elapsed().as_secs_f64(), &setups)?;
        meta.set_item("helicity", &helicity_label)?;
        meta.set_item("output", calc.qcd_options().output.label())?;
        result_object(py, "Evaluation", result, meta)
    }

    /// The form factors F1..F4 of one contribution (``"heft"``, ``"top"``, ``"w"``,
    /// ``"z"``) in the old scripts' normalisation, with the provider's estimate of the
    /// amplitude's relative error. Returns a ``pp_hj.results.FormFactors`` (a dict) with
    /// ``values`` (complex, shape (n, 4)), ``relative_errors``, ``failures`` and
    /// ``tolerance``. ``progress`` as in ``evaluate``.
    #[pyo3(signature = (contribution, momenta=None, *, s=None, t=None, u=None, tolerance=None, progress=None))]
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
        progress: Option<Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let name = contribution.to_ascii_lowercase();
        let contribution = contribution_of(contribution)?;
        let calculator = self.read(py);
        let points = points_of(
            &calculator,
            momenta.as_ref(),
            s.as_ref(),
            t.as_ref(),
            u.as_ref(),
        )?;
        let report = Report::of(
            py,
            progress.as_ref(),
            self.progress.as_ref(),
            || title(&format!("{name} form factors"), "g g > h g", points.len()),
        )?;
        let calc: &Calculator = &calculator;
        let clock = Instant::now();
        let quick = is_quick(Subprocess::GgHg, [contribution], true, points.len());
        let (evaluation, setups) = run_call(py, &report, quick, || calc.form_factors(contribution, &points, tolerance))?;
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
        let meta = meta(py, calc, &points, "g g > h g", clock.elapsed().as_secs_f64(), &setups)?;
        meta.set_item("contribution", name)?;
        result_object(py, "FormFactors", result, meta)
    }

    /// The form factors of a QCD piece (``"top"``, ``"bottom"``, ``"ytqcd"``, ...,
    /// ``"heft"``) for ``process`` at ``eps^eps_order``, or with ``remainder=True`` the
    /// finite remainder of the amplitude (Catani-subtracted, eps -> 0): pp_hj's
    /// normalisation, or the old plugin's with ``plugin=True`` (its tensor basis, Yukawa
    /// coupling and overall factor included). Returns ``values`` (complex, shape (n, 4) for
    /// ``g g > h g``, (n, 2) for a quark subprocess), ``errors`` (absolute bounds, same
    /// shape) and ``failures``, as a ``pp_hj.results.FormFactors`` (a dict).
    /// ``progress`` as in ``evaluate``.
    #[pyo3(signature = (contribution, momenta=None, *, s=None, t=None, u=None, process="g g > h g", eps_order=0, plugin=false, remainder=false, progress=None))]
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
        progress: Option<Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let name = contribution.to_ascii_lowercase();
        let contribution = contribution_of(contribution)?;
        let subprocess = Subprocess::parse(process).py_err()?;
        let calculator = self.read(py);
        let points = points_of(
            &calculator,
            momenta.as_ref(),
            s.as_ref(),
            t.as_ref(),
            u.as_ref(),
        )?;
        let what = if remainder {
            format!("{name} finite remainder")
        } else {
            format!("{name} form factors at eps^{eps_order}")
        };
        let report = Report::of(
            py,
            progress.as_ref(),
            self.progress.as_ref(),
            || title(&what, subprocess.label(), points.len()),
        )?;
        let calc: &Calculator = &calculator;
        let clock = Instant::now();
        let quick = !remainder && is_quick(subprocess, [contribution], eps_order == 0, points.len());
        let (evaluation, setups) = run_call(py, &report, quick, || {
            if remainder {
                calc.qcd_finite_remainder(contribution, subprocess, &points, plugin)
            } else {
                calc.qcd_form_factors(contribution, subprocess, &points, eps_order, plugin)
            }
        })?;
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
        let meta = meta(py, calc, &points, subprocess.label(), clock.elapsed().as_secs_f64(), &setups)?;
        meta.set_item("contribution", name)?;
        meta.set_item("eps_order", if remainder { None } else { Some(eps_order) })?;
        meta.set_item("remainder", remainder)?;
        meta.set_item("plugin", plugin)?;
        result_object(py, "FormFactors", result, meta)
    }

    /// The infrared poles of a two-loop QCD piece (``"ytqcd"``, ``"ybqcd"``, ...) for
    /// ``process`` against Catani's prediction from the one-loop amplitude of the same Yukawa
    /// coupling (zero for the pieces with a closed heavy-quark loop), at the scale of the
    /// ``QcdOptions``. Returns a ``pp_hj.results.PoleCheck`` (a dict) with ``relative``
    /// (shape (n, 2): the largest difference at ``eps^-2``, ``eps^-1`` over the form factors,
    /// relative to the form factor's scale), ``against_bounds`` (the same differences over
    /// the summed error bounds: at most about 1 when the poles cancel within the
    /// estimates) and ``failures``. ``progress`` as in ``evaluate``.
    #[pyo3(signature = (contribution, momenta=None, *, s=None, t=None, u=None, process="g g > h g", progress=None))]
    #[allow(clippy::too_many_arguments)]
    fn qcd_pole_check<'py>(
        &self,
        py: Python<'py>,
        contribution: &str,
        momenta: Option<Bound<'py, PyAny>>,
        s: Option<Bound<'py, PyAny>>,
        t: Option<Bound<'py, PyAny>>,
        u: Option<Bound<'py, PyAny>>,
        process: &str,
        progress: Option<Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let name = contribution.to_ascii_lowercase();
        let contribution = contribution_of(contribution)?;
        let subprocess = Subprocess::parse(process).py_err()?;
        let calculator = self.read(py);
        let points = points_of(&calculator, momenta.as_ref(), s.as_ref(), t.as_ref(), u.as_ref())?;
        let report = Report::of(
            py,
            progress.as_ref(),
            self.progress.as_ref(),
            || title(&format!("{name} pole check"), subprocess.label(), points.len()),
        )?;
        let calc: &Calculator = &calculator;
        let clock = Instant::now();
        let (check, setups) =
            monitored_with_setups(py, &report, || calc.qcd_pole_check(contribution, subprocess, &points))?;
        let n = check.relative.len();
        let result = PyDict::new(py);
        let relative: Vec<f64> = check.relative.iter().flatten().copied().collect();
        let bounds: Vec<f64> = check.against_bounds.iter().flatten().copied().collect();
        result.set_item("relative", PyArray1::from_vec(py, relative).reshape([n, 2])?)?;
        result.set_item("against_bounds", PyArray1::from_vec(py, bounds).reshape([n, 2])?)?;
        result.set_item("failures", check.failures)?;
        let meta = meta(py, calc, &points, subprocess.label(), clock.elapsed().as_secs_f64(), &setups)?;
        meta.set_item("contribution", name)?;
        result_object(py, "PoleCheck", result, meta)
    }

    /// The colour-stripped complex helicity amplitudes A(l1, l2, l4) of the coherent sum
    /// of ``contributions`` (names as in ``form_factors``), shape (n, 8), configurations
    /// in MadGraph order (---, --+, -+-, -++, +--, +-+, ++-, +++), HELAS phases. The
    /// eight ``(24/256) |A|^2`` add up to the helicity sum, which meets the precision
    /// target; a configuration is accurate to about the target times that sum (a strongly
    /// suppressed one evaluated with ``evaluate(helicity=...)`` gets more precise form
    /// factors and can differ much more relative to its own value).
    #[pyo3(signature = (contributions, momenta, *, alpha_s=None, progress=None))]
    fn helicity_amplitudes<'py>(
        &self,
        py: Python<'py>,
        contributions: Bound<'py, PyAny>,
        momenta: Bound<'py, PyAny>,
        alpha_s: Option<Bound<'py, PyAny>>,
        progress: Option<Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let names = term_list(&contributions)?;
        let contributions: Vec<Contribution> = names
            .iter()
            .map(|n| contribution_of(n))
            .collect::<PyResult<_>>()?;
        let coupling = Coupling::of(alpha_s.as_ref())?;
        let calculator = self.read(py);
        let points = points_of(&calculator, Some(&momenta), None, None, None)?;
        let report = Report::of(
            py,
            progress.as_ref(),
            self.progress.as_ref(),
            || title(&format!("helicity amplitudes of {}", names.join(" + ")), "g g > h g", points.len()),
        )?;
        let calc: &Calculator = &calculator;
        let quick = is_quick(Subprocess::GgHg, contributions.iter().copied(), true, points.len());
        let (amplitudes, _) = run_call(py, &report, quick, || {
            calc.helicity_amplitudes(&contributions, &points, coupling.get())
        })?;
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
    /// (2, 3, 99). ``helicity``: None (summed over the gluon helicities), an index 0..3, a
    /// tuple ``(l1, l2)`` or a pattern such as ``"++"`` (``--`` and ``++`` carry half of the
    /// sum each, ``-+`` and ``+-`` nothing). With ``detailed=True`` a dict: ``value``,
    /// ``error`` (estimated, absolute), ``relative_error``, ``met``, ``precision_target``,
    /// ``helicity``.
    #[pyo3(signature = (piece, *, bosons="both", mu_r=None, eps_order=0, ew_loops=99, alpha_s=None, helicity=None, detailed=false, progress=None))]
    #[allow(clippy::too_many_arguments)]
    fn ggh<'py>(
        &self,
        py: Python<'py>,
        piece: &str,
        bosons: &str,
        mu_r: Option<f64>,
        eps_order: i32,
        ew_loops: u32,
        alpha_s: Option<f64>,
        helicity: Option<Bound<'py, PyAny>>,
        detailed: bool,
        progress: Option<Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let label = piece;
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
        let helicity = ggh_helicity_of(helicity.as_ref())?;
        let calculator = self.read(py);
        let calc: &Calculator = &calculator;
        let report = Report::of(py, progress.as_ref(), self.progress.as_ref(), || format!("{label} · g g > h"))?;
        let evaluation = if report.display.is_none() {
            // a few operations on constants: no thread, no monitor
            calc.ggh_detailed(piece, &options, helicity).py_err()?
        } else {
            monitored(py, &report, || calc.ggh_detailed(piece, &options, helicity))?
        };
        ggh_result(py, &evaluation, detailed)
    }

    /// The g g > H quantity selected by old coupling orders, e.g.
    /// ``"GGHEFT^2==1 GGHEW^2==1 QCD^2==6"``, in GeV^2; ``helicity`` and ``detailed`` as
    /// for ``ggh``.
    #[pyo3(signature = (orders, *, mu_r=None, eps_order=0, ew_loops=99, alpha_s=None, helicity=None, detailed=false, progress=None))]
    #[allow(clippy::too_many_arguments)]
    fn ggh_orders<'py>(
        &self,
        py: Python<'py>,
        orders: &str,
        mu_r: Option<f64>,
        eps_order: i32,
        ew_loops: u32,
        alpha_s: Option<f64>,
        helicity: Option<Bound<'py, PyAny>>,
        detailed: bool,
        progress: Option<Bound<'py, PyAny>>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let options = ggh_options(mu_r, eps_order, ew_loops, alpha_s)?;
        let helicity = ggh_helicity_of(helicity.as_ref())?;
        let calculator = self.read(py);
        let calc: &Calculator = &calculator;
        let report = Report::of(py, progress.as_ref(), self.progress.as_ref(), || format!("{orders} · g g > h"))?;
        let evaluation = if report.display.is_none() {
            calc.ggh_orders_detailed(orders, &options, helicity).py_err()?
        } else {
            monitored(py, &report, || calc.ggh_orders_detailed(orders, &options, helicity))?
        };
        ggh_result(py, &evaluation, detailed)
    }

    /// What was loaded into the point bank (loads it if needed).
    fn bank_sources<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let calculator = self.read(py);
        let sources = py.detach(|| calculator.bank_sources()).py_err()?;
        let list = PyList::empty(py);
        for source in &sources {
            list.append(load_report(py, source)?)?;
        }
        Ok(list)
    }

    /// The files of the bank directories that were skipped because they are point banks of
    /// another schema version (QCD banks belong in the ``qcd/`` subdirectory): a list of
    /// dicts with ``path`` and ``reason`` (each also recorded in ``warnings``).
    fn bank_skipped<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let calculator = self.read(py);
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
        let calculator = self.read(py);
        let all = py.detach(|| calculator.bank_statistics()).py_err()?;
        let list = PyList::empty(py);
        for entry in &all {
            list.append(stats(py, entry)?)?;
        }
        Ok(list)
    }

    /// Merge a bank file or a directory of ``*.pphj`` files into the bank.
    fn load_bank<'py>(&self, py: Python<'py>, path: PathBuf) -> PyResult<Bound<'py, PyList>> {
        let calculator = self.read(py);
        let reports = py.detach(|| calculator.load_bank(&path)).py_err()?;
        let list = PyList::empty(py);
        for report in &reports {
            list.append(load_report(py, report)?)?;
        }
        Ok(list)
    }

    /// Write what growth kept so far into the grid's grown layer (``grow_grid=True``; the
    /// calculator does this at the end of every evaluation already). Returns a dict: the
    /// ``layer``, the ``qcd`` and ``electroweak`` files written (``bank``, ``path``,
    /// ``written``, ``added``, ``records``) and the QCD engine's ``growth`` counts
    /// (``offered``, ``kept``, ``short``, ``near_locus``, ``inaccurate``, ...).
    fn save_grid<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let calculator = self.read(py);
        let saved = py.detach(|| calculator.save_grid()).py_err()?;
        json_object(py, serde_json::to_value(&saved))
    }

    /// Whether the calculator grows the grid (``grow_grid=True``).
    #[getter]
    fn grows_grid(&self, py: Python<'_>) -> bool {
        self.read(py).grows_grid()
    }

    /// Records (planar, non-planar) the bank gained since it was loaded.
    fn grown_records(&self, py: Python<'_>) -> PyResult<(usize, usize)> {
        let [planar, nonplanar] = self.read(py).grown_records().py_err()?;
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
        let calculator = self.read(py);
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
        let calculator = self.read(py);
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
        let calculator = self.read(py);
        let report = py.detach(|| calculator.save_bank(family, &path)).py_err()?;
        save_report(py, &path, Some(family_name(family)), &report)
    }

    /// The relative precision target on every quantity. The two-loop QCD form factors do
    /// not depend on it: their coefficients are evaluated to a fixed relative 1e-11 and
    /// their masters carry the grid's and the transports' errors; a two-loop term whose
    /// estimate exceeds the target is flagged as missed, not re-requested.
    #[getter]
    fn precision_target(&self, py: Python<'_>) -> f64 {
        self.read(py).precision_target()
    }

    /// Change the precision target (waits for running evaluations, with the GIL
    /// released). On a platform without threads (the WebAssembly build) a running
    /// evaluation can only be one further up the same thread, whose progress display
    /// called this: that raises ``UnsupportedError`` instead of waiting for ever.
    fn set_precision_target(&self, py: Python<'_>, target: f64) -> PyResult<()> {
        if !pp_hj::platform::THREADS {
            return match self.inner.try_write() {
                Ok(mut calculator) => calculator.set_precision_target(target),
                Err(TryLockError::Poisoned(poisoned)) => poisoned.into_inner().set_precision_target(target),
                Err(TryLockError::WouldBlock) => Err(Error::Unsupported(
                    "set_precision_target was called while an evaluation of the same calculator is running (from \
                     its progress display); this build has one thread and cannot wait for that evaluation: call it \
                     after the evaluation has returned"
                        .into(),
                )),
            }
            .py_err();
        }
        py.detach(|| {
            self.inner
                .write()
                .unwrap_or_else(|e| e.into_inner())
                .set_precision_target(target)
        })
        .py_err()
    }

    /// The parameters.
    #[getter]
    fn parameters(&self, py: Python<'_>) -> PyParameters {
        PyParameters {
            inner: self.read(py).parameters().clone(),
        }
    }

    /// The threads of the calculator: the number requested (1 in the WebAssembly build,
    /// whatever was requested).
    #[getter]
    fn threads(&self, py: Python<'_>) -> usize {
        self.read(py).threads()
    }

    /// Threads of the electroweak engine (1 without a Symbolica licence).
    #[getter]
    fn ew_threads(&self, py: Python<'_>) -> usize {
        self.read(py).ew_threads()
    }

    /// Whether Symbolica was licensed when the calculator was built.
    #[getter]
    fn licensed(&self, py: Python<'_>) -> bool {
        self.read(py).licensed()
    }

    /// The deterministic work budget of every electroweak point, in kernel-chart units.
    #[getter]
    fn work_budget(&self, py: Python<'_>) -> u64 {
        self.read(py).work_budget()
    }

    /// Whether the electroweak engine has been built.
    #[getter]
    fn ew_ready(&self, py: Python<'_>) -> bool {
        self.read(py).ew_ready()
    }

    /// Whether the point bank has been loaded.
    #[getter]
    fn bank_ready(&self, py: Python<'_>) -> bool {
        self.read(py).bank_ready()
    }

    /// Warnings recorded so far, at most 100: the licence, the electroweak engine, a heavy
    /// quark counted twice (a bottom-mass QCD piece at nf = 5 or 6, a top-mass one at
    /// nf = 6), bank files that were skipped (``bank_skipped``) and plain evaluations whose
    /// points missed the precision target.
    #[getter]
    fn warnings(&self, py: Python<'_>) -> Vec<String> {
        self.read(py).warnings()
    }

    /// The QCD options.
    #[getter]
    fn qcd(&self, py: Python<'_>) -> PyQcdOptions {
        PyQcdOptions {
            inner: *self.read(py).qcd_options(),
        }
    }

    /// The masses and inputs the calculator evaluates with (floats) and its QCD options:
    /// ``MH``, ``MT``, ``ymt``, ``MB``, ``ymb``, ``MZ``, ``MW``, ``aEWM1``, ``Gf``, ``aS``
    /// and ``qcd`` (``nf``, ``mu_r``, ``mu_m``, ``mass_scheme``, ``yukawa_scheme``,
    /// ``bottom_mass_scheme``, ``bottom_yukawa_scheme``, ``output``: keywords of
    /// ``QcdOptions``, with the bottom quark's schemes in effect, so that
    /// ``QcdOptions(**inputs["qcd"])`` gives the same options; ``mu_r`` is left out for a
    /// per-point scale, ``mu_m`` when it follows ``mu_r``).
    fn inputs<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let calculator = self.read(py);
        let meta = PyDict::new(py);
        meta.set_item("threads", calculator.threads())?;
        meta.set_item("precision_target", calculator.precision_target())?;
        meta.set_item("licensed", calculator.licensed())?;
        result_object(py, "Inputs", inputs_dict(py, &calculator, false)?, meta)
    }

    fn __repr__(&self, py: Python<'_>) -> String {
        format!("{:?}", *self.read(py))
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

/// What this build of pp_hj is: ``{"platform": "native" | "webassembly", "arithmetic":
/// "gmp-mpfr" | "portable", "threads": bool, "grid_archives": bool, "embedded_bank": bool,
/// "embedded_qcd_bank": bool}``. ``threads``: whether the build can start threads (the
/// WebAssembly build cannot: a calculator takes ``threads=N`` as 1 there, with a
/// warning); ``grid_archives``: whether ``pp_hj.grids.fetch``, ``install`` and ``pack``
/// exist (else they raise ``UnsupportedError``); ``embedded_qcd_bank``: whether the 44
/// shipped QCD nodes are inside the library, so that the two-loop QCD pieces work without
/// a grid.
#[pyfunction]
fn build_info(py: Python<'_>) -> PyResult<Bound<'_, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("platform", if pp_hj::platform::WEBASSEMBLY { "webassembly" } else { "native" })?;
    dict.set_item("arithmetic", if cfg!(feature = "native") { "gmp-mpfr" } else { "portable" })?;
    dict.set_item("threads", pp_hj::platform::THREADS)?;
    dict.set_item("grid_archives", pp_hj::grids::ARCHIVES)?;
    dict.set_item("embedded_bank", pp_hj::cache::EMBEDDED_BANK)?;
    dict.set_item("embedded_qcd_bank", pp_hj::cache::EMBEDDED_QCD_BANK)?;
    Ok(dict)
}

/// The set-up stages this process has finished, in order: the one-time constructions that
/// the first call that needs each of them makes (the compiled coefficient functions of a
/// subprocess, the electroweak engine with its compiled projection, a transport kernel).
/// A list of dicts with ``kind``, ``loops``, ``subject``, ``what``, ``kept``, ``once``,
/// ``seconds`` and ``text``. It is empty until a call needs one of them: building a
/// calculator and the one-loop closed forms start none.
#[pyfunction]
fn setup_log(py: Python<'_>) -> PyResult<Bound<'_, PyList>> {
    setup_list(py, &pp_hj::progress::setup_log())
}

/// Pyodide has no threads: the `pthread_create` of its C library fails. This definition
/// takes its place inside this module, so that every attempt of the Rust code (the standard
/// library, rayon, any dependency) to start a thread is seen: it is counted
/// (`_thread_start_attempts`), it fails as the C library's does, and with
/// `PP_HJ_ABORT_ON_THREAD` set in the environment it aborts instead, which is how the tests
/// of the wheel (`just wasm-test`) show that no call starts a thread. The module is linked
/// with `-Bsymbolic` and exports only its entry point, so no other module sees the symbol.
#[cfg(target_os = "emscripten")]
mod thread_trap {
    use std::ffi::{c_int, c_void};
    use std::sync::atomic::{AtomicUsize, Ordering};

    pub(crate) static ATTEMPTS: AtomicUsize = AtomicUsize::new(0);

    /// `ENOTSUP` in Emscripten's C library: what its own `pthread_create` returns in a
    /// build without threads (Rust reports it as `ErrorKind::Unsupported`).
    const ENOTSUP: c_int = 138;

    /// # Safety
    /// Called as the C function of this name; no argument is read.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn pthread_create(
        _thread: *mut c_void,
        _attributes: *const c_void,
        _start: Option<unsafe extern "C" fn(*mut c_void) -> *mut c_void>,
        _argument: *mut c_void,
    ) -> c_int {
        ATTEMPTS.fetch_add(1, Ordering::SeqCst);
        if std::env::var_os("PP_HJ_ABORT_ON_THREAD").is_some_and(|value| !value.is_empty() && value != "0") {
            eprintln!("pp_hj: an attempt to start a thread in the WebAssembly build (PP_HJ_ABORT_ON_THREAD is set)");
            std::process::abort();
        }
        ENOTSUP
    }
}

/// The attempts of this module to start a thread so far, on the platform without threads
/// (the WebAssembly build); None where threads exist and are not counted.
#[pyfunction]
fn _thread_start_attempts() -> Option<usize> {
    #[cfg(target_os = "emscripten")]
    {
        Some(thread_trap::ATTEMPTS.load(std::sync::atomic::Ordering::SeqCst))
    }
    #[cfg(not(target_os = "emscripten"))]
    {
        None
    }
}

/// Start a thread that does nothing and wait for it: None when that worked, else the
/// error. For the tests of the WebAssembly build: the attempt must fail and be counted.
#[pyfunction]
fn _try_thread() -> Option<String> {
    match std::thread::Builder::new().name("pp_hj-probe".into()).spawn(|| ()) {
        Ok(thread) => thread.join().err().map(|_| "the thread panicked".to_owned()),
        Err(error) => Some(format!("{error} ({:?})", error.kind())),
    }
}

/// For the tests of the WebAssembly build: the Rust entry points that hand work to rayon, or
/// take a number of threads, where threads exist, each called with enough work and with four
/// threads asked for. On a platform without threads every one of them must run on the calling
/// thread without trying to start one (`_thread_start_attempts`). Python reaches none of
/// them otherwise. `scratch`: a directory for the files they read and write. Returns what ran.
#[pyfunction]
fn _thread_free_entry_points(py: Python<'_>, scratch: PathBuf) -> PyResult<Vec<String>> {
    use pp_hj::masters::{System, banks};
    use pp_hj::top_loop::{Point, TopLoop};
    py.detach(|| -> pp_hj::Result<Vec<String>> {
        let mut ran = Vec::new();
        // 64 points and more go to rayon's global pool where threads exist
        let points: Vec<Point> = (0..96)
            .map(|i| {
                let s = (300.0 + 5.0 * f64::from(i)).powi(2);
                Point::Invariants { s, t: -0.3 * (s - 15625.0), mh2: 15625.0 }
            })
            .collect();
        let values = TopLoop::new()?.evaluate_batch(&points, 173.0);
        if let Some(error) = values.iter().find_map(|value| value.as_ref().err()) {
            return Err(Error::Unsupported(format!("TopLoop::evaluate_batch: {error}")));
        }
        ran.push(format!("TopLoop::evaluate_batch: {} points", values.len()));
        // the bank helpers, each on "a private pool of four worker threads"
        let bank = pp_hj::cache::default_banks_with(&[], None)?.bank;
        let coverage = pp_hj::cache::thin::coverage_with_threads(&bank, &bank, 4)?;
        ran.push(format!("cache::thin::coverage_with_threads: {} groups of the shipped bank", coverage.groups));
        let grid = scratch.join("grid");
        for directory in [grid.join("BClist"), grid.join(System::OneLoop.grid_name()).join("DataPoints")] {
            std::fs::create_dir_all(&directory)?;
        }
        let empty = pp_hj::cache::PointBank::new();
        let options = pp_hj::cache::grid::GridOptions::default();
        pp_hj::cache::grid::convert_grid_with_threads(pp_hj::ew::Family::Planar, &grid, None, &options, &empty, 4)?;
        ran.push("cache::grid::convert_grid_with_threads: a grid directory without files".to_owned());
        let files = banks::list_data_points(System::OneLoop, banks::Mass::Top, &grid, 4)?;
        ran.push(format!("masters::banks::list_data_points: {} files", files.len()));
        let model = banks::ErrorModel { relative: 1e-30, guard_bits: 16, digits_cap: 30 };
        let written = banks::convert_files(System::OneLoop, banks::Mass::Top, &files, &model, &scratch.join("empty.pphj"), 4)?;
        ran.push(format!("masters::banks::convert_files: {} records", written.records));
        Ok(ran)
    })
    .py_err()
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

/// A serialisable value as Python objects (through JSON).
fn json_object<'py>(py: Python<'py>, value: serde_json::Result<serde_json::Value>) -> PyResult<Bound<'py, PyAny>> {
    let text = value.map(|v| v.to_string()).map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    py.import("json")?.call_method1("loads", (text,))
}

/// The progress report of a grid operation: ``progress`` True, False, None (none) or a
/// callable.
fn grid_report<'py>(py: Python<'py>, progress: Option<&Bound<'py, PyAny>>, title: &str) -> PyResult<Report<'py>> {
    Report::of(py, progress, None, || title.to_owned())
}

/// ``pp_hj.grids.fetch`` (see there).
#[pyfunction]
#[pyo3(signature = (directory=None, source=None, url=None, keep=false, force=false, progress=None))]
fn grids_fetch<'py>(
    py: Python<'py>,
    directory: Option<PathBuf>,
    source: Option<PathBuf>,
    url: Option<String>,
    keep: bool,
    force: bool,
    progress: Option<Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyAny>> {
    let options = pp_hj::grids::FetchOptions { directory, from: source, url, keep, force };
    let report = grid_report(py, progress.as_ref(), "pp_hj grids fetch")?;
    let done = monitored(py, &report, || pp_hj::grids::fetch(&options))?;
    json_object(py, serde_json::to_value(&done))
}

/// ``pp_hj.grids.install`` (see there).
#[pyfunction]
#[pyo3(signature = (archive, sha256=None, directory=None, keep=false, progress=None))]
fn grids_install<'py>(
    py: Python<'py>,
    archive: String,
    sha256: Option<String>,
    directory: Option<PathBuf>,
    keep: bool,
    progress: Option<Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyAny>> {
    let options = pp_hj::grids::InstallOptions { directory, sha256, keep };
    let report = grid_report(py, progress.as_ref(), &format!("pp_hj grids install {archive}"))?;
    let done = monitored(py, &report, || pp_hj::grids::install(&archive, &options))?;
    json_object(py, serde_json::to_value(&done))
}

/// ``pp_hj.grids.status`` (see there).
#[pyfunction]
#[pyo3(signature = (directory=None))]
fn grids_status(py: Python<'_>, directory: Option<PathBuf>) -> PyResult<Bound<'_, PyAny>> {
    let status = py.detach(|| pp_hj::grids::status(directory.as_deref())).py_err()?;
    json_object(py, serde_json::to_value(&status))
}

/// ``pp_hj.grids.verify`` (see there).
#[pyfunction]
#[pyo3(signature = (directory=None, deep=false, progress=None))]
fn grids_verify<'py>(
    py: Python<'py>,
    directory: Option<PathBuf>,
    deep: bool,
    progress: Option<Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyAny>> {
    let report = grid_report(py, progress.as_ref(), "pp_hj grids verify")?;
    let done = monitored(py, &report, || pp_hj::grids::verify(directory.as_deref(), deep))?;
    json_object(py, serde_json::to_value(&done))
}

/// ``pp_hj.grids.pack`` (see there).
#[pyfunction]
#[pyo3(signature = (output, directory=None, grown_only=false, description=None, author=None, level=None, threads=None, progress=None, grown=None))]
#[allow(clippy::too_many_arguments)]
fn grids_pack<'py>(
    py: Python<'py>,
    output: PathBuf,
    directory: Option<PathBuf>,
    grown_only: bool,
    description: Option<String>,
    author: Option<String>,
    level: Option<i32>,
    threads: Option<u32>,
    progress: Option<Bound<'py, PyAny>>,
    grown: Option<PathBuf>,
) -> PyResult<Bound<'py, PyAny>> {
    let options = pp_hj::grids::PackOptions { directory, grown, output, grown_only, description, author, level, threads };
    let report = grid_report(py, progress.as_ref(), "pp_hj grids pack")?;
    let done = monitored(py, &report, || pp_hj::grids::pack(&options))?;
    json_object(py, serde_json::to_value(&done))
}

#[pymodule]
fn _pp_hj(m: &Bound<'_, PyModule>) -> PyResult<()> {
    let py = m.py();
    m.add_class::<PyParameters>()?;
    m.add_class::<PyCalculator>()?;
    m.add_class::<PyQcdOptions>()?;
    m.add_function(wrap_pyfunction!(version, m)?)?;
    m.add_function(wrap_pyfunction!(licence_status_dict, m)?)?;
    m.add_function(wrap_pyfunction!(build_info, m)?)?;
    m.add_function(wrap_pyfunction!(setup_log, m)?)?;
    m.add_function(wrap_pyfunction!(_thread_start_attempts, m)?)?;
    m.add_function(wrap_pyfunction!(_thread_free_entry_points, m)?)?;
    m.add_function(wrap_pyfunction!(_try_thread, m)?)?;
    m.add_function(wrap_pyfunction!(terms, m)?)?;
    m.add_function(wrap_pyfunction!(term_name, m)?)?;
    m.add_function(wrap_pyfunction!(check_momenta, m)?)?;
    m.add_function(wrap_pyfunction!(merge_banks, m)?)?;
    m.add_function(wrap_pyfunction!(verify_bank, m)?)?;
    m.add_function(wrap_pyfunction!(grids_fetch, m)?)?;
    m.add_function(wrap_pyfunction!(grids_install, m)?)?;
    m.add_function(wrap_pyfunction!(grids_status, m)?)?;
    m.add_function(wrap_pyfunction!(grids_verify, m)?)?;
    m.add_function(wrap_pyfunction!(grids_pack, m)?)?;
    m.add("PpHjError", py.get_type::<PpHjError>())?;
    m.add("KinematicsError", py.get_type::<KinematicsError>())?;
    m.add("CacheError", py.get_type::<CacheError>())?;
    m.add("MissingBankError", py.get_type::<MissingBankError>())?;
    m.add("TransportError", py.get_type::<TransportError>())?;
    m.add("BudgetError", py.get_type::<BudgetError>())?;
    m.add("AccuracyError", py.get_type::<AccuracyError>())?;
    m.add("UnsupportedError", py.get_type::<UnsupportedError>())?;
    m.add("PrecisionWarning", py.get_type::<PrecisionWarning>())?;
    let licence_error =
        LICENCE_ERROR.get_or_try_init(py, || create_licence_error(py).map(Bound::unbind))?;
    m.add("LicenceError", licence_error.bind(py))?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    Ok(())
}
