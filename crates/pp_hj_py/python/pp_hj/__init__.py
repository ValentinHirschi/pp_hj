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
evaluations work on any thread. See ``licence_status()`` and the README.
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
    QcdOptions,
    TransportError,
    UnsupportedError,
    __version__,
    check_momenta,
    merge_banks,
    term_name,
    terms,
    verify_bank,
    version,
)
from ._pp_hj import licence_status_dict as _licence_status_dict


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
    "BudgetError",
    "CacheError",
    "Calculator",
    "KinematicsError",
    "LicenceError",
    "MissingBankError",
    "Parameters",
    "PpHjError",
    "QcdOptions",
    "TransportError",
    "UnsupportedError",
    "__version__",
    "check_momenta",
    "licence_status",
    "merge_banks",
    "term_name",
    "terms",
    "verify_bank",
    "version",
]
