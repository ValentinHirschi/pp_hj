"""pp_hj: squared matrix elements of g g > H g and g g > H.

HEFT, the finite-top one-loop amplitude and the two-loop mixed QCD-electroweak
amplitude (W and Z), with all their squares and interferences, per helicity or
helicity-summed, to a requested relative precision. This is the Python interface of
the Rust crate pp_hj; it reproduces the old MadGraph plugin ``higgsew``.

>>> import pp_hj
>>> calc = pp_hj.Calculator(legacy=True)
>>> out = calc.evaluate(s=[1e6], t=[-2.95745822106593405e5], terms=["|HEFT|^2", "|top|^2"])
>>> out["|HEFT|^2"]          # doctest: +SKIP
array([0.0021754])

The electroweak engine uses Symbolica. Without a licence (environment variable
``SYMBOLICA_LICENSE``) Symbolica runs in single-core mode and the electroweak engine
uses one thread; see ``licence_status()`` and the README.
"""

from ._pp_hj import (
    AccuracyError,
    CacheError,
    Calculator,
    KinematicsError,
    Parameters,
    PpHjError,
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

    Returns ``{"licensed": bool, "max_threads": int | None, "summary": str}``, where
    ``max_threads`` is the number of threads the electroweak engine may use (None: any
    number). Without a licence Symbolica runs in single-core mode; a licence is free for
    one core, and a trial licence for multicore use can be requested at
    https://symbolica.io.
    """
    return _licence_status_dict()


__all__ = [
    "AccuracyError",
    "CacheError",
    "Calculator",
    "KinematicsError",
    "Parameters",
    "PpHjError",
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
