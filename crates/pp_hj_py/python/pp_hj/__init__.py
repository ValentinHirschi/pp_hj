"""pp_hj: squared matrix elements of p p > H j and g g > H.

HEFT, the finite-top one-loop amplitude and the two-loop mixed QCD-electroweak
amplitude (W and Z) of g g > H g, with all their squares and interferences, per
helicity or helicity-summed, to a requested relative precision. This is the Python
interface of the Rust crate pp_hj; it reproduces the old MadGraph plugin ``higgsew``.
It also has the pure-QCD one- and two-loop pieces with exact top and bottom masses of
the plugin ``linlo_pp_hj`` for every partonic subprocess (``QcdOptions``,
``evaluate(process=...)``, ``Calculator.qcd_form_factors``); off the nodes of the QCD
boundary grid the two-loop pieces need transports of their master integrals, with
RustFlow's single-pass kernel (about half a second per two-loop transport in the bulk
of the grid; ``Calculator(qcd_transport="general")`` selects RustFlow's general route,
minutes per transport, for validation).

>>> import pp_hj
>>> calc = pp_hj.Calculator()
>>> out = calc.evaluate(s=[1e6], t=[-2.95745822106593405e5], terms=["|HEFT|^2", "|top|^2"])
>>> out["|HEFT|^2"]          # doctest: +SKIP
array([0.0021754])

The electroweak engine uses Symbolica. Without a licence (environment variable
``SYMBOLICA_LICENSE``) Symbolica runs in single-core mode: deriving parameters,
building a calculator and every electroweak evaluation must then happen on one thread
of one process per user (the first thread that needs it, until it exits); other
threads raise ``LicenceError`` instead of crashing the interpreter. HEFT and top-loop
evaluations work on any thread. See ``licence_status()`` and DOCUMENTATION.md.

Every evaluation can show its progress live (``progress=True``, or
``Calculator(progress=True)`` for all of them: a terminal line, a marimo progress bar or a
Jupyter display; ``pp_hj.progress``) and can be interrupted with Ctrl-C or a notebook's
interrupt button: the work stops within about a second, ``KeyboardInterrupt`` is raised
and the calculator stays usable. Results display as tables in marimo and Jupyter
(``pp_hj.results``); ``pp_hj.amplitudes()`` lists the named amplitudes with their graphs.

The pre-filled grid of master integrals: ``pp_hj.grids.fetch()`` installs it,
``pp_hj.grids.status()`` shows it; ``Calculator(grow_grid=True)`` grows it during a run and
``pp_hj.grids.pack(...)`` packs the grown grid into an archive to share
(``pp_hj.grids``).

The browser build (the Pyodide wheel, WebAssembly; ``build_info()`` tells which build this
is) computes from the data inside the library: the electroweak bank and the 44 shipped
nodes of the QCD grid, from which the two-loop QCD pieces are transported elsewhere (slower
than from the grid). It has one thread (``threads=N`` is taken as 1, with a warning), no
grid to install (``pp_hj.grids.fetch``, ``install`` and ``pack`` raise
``UnsupportedError``) and no growth; progress displays and interrupts work as natively.
"""

from ._pp_hj import (
    AccuracyError,
    BudgetError,
    CacheError,
    Calculator,
    KinematicsError,
    LicenceError,
    MissingBankError,
    Parameters,
    PpHjError,
    PrecisionWarning,
    QcdOptions,
    TransportError,
    UnsupportedError,
    __version__,
    build_info,
    check_momenta,
    merge_banks,
    term_name,
    terms,
    verify_bank,
    version,
)
from ._pp_hj import licence_status_dict as _licence_status_dict
from . import grids, progress, results
from ._amplitudes import Amplitude, Amplitudes, amplitudes
from .results import Evaluation, FormFactors, Inputs, LaurentSeries, PoleCheck, Results, Values, laurent


def licence_status() -> dict:
    """Whether Symbolica runs licensed.

    Returns ``{"licensed": bool, "max_threads": int | None, "summary": str,
    "usable_here": bool}``, where ``max_threads`` is the number of threads the
    electroweak engine may use (None: any number) and ``usable_here`` whether the calling
    thread may do symbolic work now (deriving parameters, electroweak evaluations).
    Without a licence Symbolica runs in single-core mode; a licence is free for one
    core, and a trial licence for multicore use can be requested at
    https://symbolica.io.
    """
    return _licence_status_dict()


__all__ = [
    "AccuracyError",
    "Amplitude",
    "Amplitudes",
    "BudgetError",
    "CacheError",
    "Calculator",
    "Evaluation",
    "FormFactors",
    "Inputs",
    "KinematicsError",
    "LaurentSeries",
    "LicenceError",
    "MissingBankError",
    "Parameters",
    "PoleCheck",
    "PpHjError",
    "PrecisionWarning",
    "QcdOptions",
    "Results",
    "TransportError",
    "UnsupportedError",
    "Values",
    "__version__",
    "amplitudes",
    "build_info",
    "check_momenta",
    "grids",
    "laurent",
    "licence_status",
    "merge_banks",
    "progress",
    "results",
    "term_name",
    "terms",
    "verify_bank",
    "version",
]
