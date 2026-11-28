"""Type stubs of the extension module pp_hj._pp_hj (re-exported by pp_hj)."""

from os import PathLike
from typing import Any, Literal, Sequence, TypedDict

import numpy as np
import numpy.typing as npt

__version__: str

_Number = float | str
_Path = str | PathLike[str]
_FloatArray = npt.NDArray[np.float64]
_BoolArray = npt.NDArray[np.bool_]
_ComplexArray = npt.NDArray[np.complex128]
_ArrayLike = npt.ArrayLike
_Helicity = None | int | tuple[int, int, int] | str
_Contribution = Literal["heft", "top", "w", "z"]

class PpHjError(Exception):
    """A computation of pp_hj failed (base of CacheError, AccuracyError, UnsupportedError)."""

class KinematicsError(ValueError):
    """A phase-space point is outside the physical region or numerically degenerate."""

class CacheError(PpHjError):
    """No stored boundary value can reach the point, or a bank file is damaged."""

class AccuracyError(PpHjError):
    """The requested accuracy could not be reached."""

class UnsupportedError(PpHjError):
    """The feature or parameter range is not implemented."""

class LicenceError(UnsupportedError, RuntimeError):
    """Symbolica is not licensed (SYMBOLICA_LICENSE is not set) and this thread may not
    use its symbolic kernel.

    Without a licence one thread per user may use it; pp_hj refuses other threads (and,
    on Linux, other processes of the same user) instead of letting Symbolica abort the
    process. Deriving Parameters, building a Calculator (unless it is given derived
    Parameters) and every electroweak evaluation need it; HEFT and top-loop evaluations
    do not. The first thread that needs it owns it until that thread exits. A licence is
    free for one core; for multicore use request a trial licence at
    https://symbolica.io.
    """

class Parameters:
    """Standard Model inputs and derived parameters.

    ``Parameters()`` gives the pp_hj defaults (aEWM1 = 132.2319487142026, so that
    MW = 80.385 exactly; Gf = 1.16639e-5, MZ = 91.1876, MH = 125.09, MT = ymt = 173,
    alpha_s = 0.118). Keywords override single inputs (floats or decimal strings, which
    are kept exactly); ``base="legacy"`` starts from the old plugin's param_card.
    Deriving them uses Symbolica (without a licence: LicenceError on a thread that does
    not own it); a derived object can be passed to any thread.
    """

    def __init__(
        self,
        *,
        aewm1: _Number | None = None,
        gf: _Number | None = None,
        mz: _Number | None = None,
        mh: _Number | None = None,
        mt: _Number | None = None,
        ymt: _Number | None = None,
        alpha_s: _Number | None = None,
        base: Literal["default", "legacy"] = "default",
    ) -> None: ...
    @staticmethod
    def legacy_param_card() -> Parameters:
        """The old plugin's param_card.dat (aEWM1 = 132.2319, MW = 80.38499404477372).

        Raises LicenceError like ``Parameters()`` on a thread that may not use Symbolica.
        """
    @staticmethod
    def from_param_card(path: _Path) -> Parameters:
        """Read a MadGraph param_card.dat; inputs it lacks keep the pp_hj defaults."""
    def inputs(self) -> dict[str, str]:
        """The exact inputs as decimal strings: aewm1, gf, mz, mh, mt, ymt, alpha_s."""
    @property
    def mh(self) -> float:
        """Higgs mass in GeV."""
    @property
    def mw(self) -> float:
        """W mass in GeV (derived)."""
    @property
    def mz(self) -> float:
        """Z mass in GeV."""
    @property
    def mt(self) -> float:
        """Top mass in the loop in GeV."""
    @property
    def vev(self) -> float:
        """Higgs vacuum expectation value in GeV."""
    @property
    def alpha_s(self) -> float:
        """Reference strong coupling."""

class _Detailed(TypedDict):
    values: dict[str, _FloatArray]
    errors: dict[str, _FloatArray]
    relative_errors: dict[str, _FloatArray]
    met: dict[str, _BoolArray]
    point_met: _BoolArray
    failures: list[str | None]
    names: dict[str, str]
    precision_target: float
    rerequested_points: int

class _FormFactors(TypedDict):
    values: _ComplexArray
    relative_errors: _FloatArray
    snapping_shifts: _FloatArray
    failures: list[str | None]
    tolerance: float

class Calculator:
    """The pp_hj calculator: parameters, the HEFT, top-loop and electroweak providers,
    the point bank, the precision target and the threads.

    The electroweak engine (about 7 s to build once per process) and the point bank are
    created on the first evaluation that needs an electroweak amplitude. ``legacy=True``
    uses the old plugin's param_card and the old convention for snapping the electroweak
    mass ratios (reproduces the old numbers). ``banks`` are searched before
    ``$PP_HJ_CACHE_DIR`` and the shipped bank (``default_banks=False``: only ``banks``).
    ``grow_bank=True`` lets the electroweak engine add its results to the bank (see
    ``save_grown`` and ``append_grown``). ``snap_convention``: ``"exact"`` (the default:
    the requested masses), ``"keep_tu"`` or ``"keep_st"`` (the old code's, used by
    ``legacy=True``). A snapping convention is a deliberate choice to evaluate at the
    snapped mass ratio: that point is the target of the error estimates (so legacy mode
    meets tight precision targets and reproduces the old numbers), and the shift to the
    requested masses is reported by ``form_factors`` as ``snapping_shifts``.
    ``work_budget``: the deterministic work budget of every electroweak point in
    kernel-chart units (about 10 ms of one core each; None: the engine's default, 15000).
    It is counted from what the transports do, not from time, so results do not depend on
    the machine, its load or the number of threads; a point that uses it up returns its
    best value, flagged when it misses the target. Must be at least 1: 0 raises
    ValueError, a negative value OverflowError. A budget below 46 serves only points stored
    in the bank (a transport starts only when the remaining work pays for one chart at the
    price of RustFlow's MPFR fallback).

    Without a Symbolica licence, building a calculator (unless it is given derived
    Parameters) and every electroweak evaluation must happen on the thread that owns
    Symbolica in this process (the first thread that needed it, until it exits; other
    threads raise LicenceError), and electroweak evaluations use one thread. HEFT and
    top-loop evaluations work on any thread with all ``threads``.
    """

    def __init__(
        self,
        parameters: Parameters | None = None,
        *,
        legacy: bool = False,
        precision_target: float = 1e-5,
        threads: int = 1,
        banks: Sequence[_Path] | None = None,
        default_banks: bool = True,
        grow_bank: bool = False,
        momentum_tolerance: float = 1e-6,
        snap_convention: Literal["exact", "keep_tu", "keep_st"] | None = None,
        work_budget: int | None = None,
    ) -> None: ...
    def evaluate(
        self,
        momenta: _ArrayLike | None = None,
        *,
        s: _ArrayLike | None = None,
        t: _ArrayLike | None = None,
        u: _ArrayLike | None = None,
        terms: str | Sequence[str],
        alpha_s: float | _ArrayLike | None = None,
        helicity: _Helicity = None,
        detailed: bool = False,
    ) -> dict[str, Any]:
        """Evaluate quantities over a batch to the precision target.

        ``momenta``: shape (n, 4, 4) or (n, 16), MadGraph order g g > H g, each
        (E, px, py, pz) in GeV; or ``s`` and ``t`` (and optionally ``u``) in GeV^2.
        ``terms``: names (``"|EW|^2"``, ``"2Re(EW HEFT*)"``), identifiers (``"ew2"``,
        ``"ew_heft"``) or old coupling orders (``"GGGHEW^2==1 GGGHEFT^2==1"``).
        ``alpha_s``: None (reference), a number or one value per point. ``helicity``:
        None (summed), an index 0..7 in MadGraph order, ``(l1, l2, l4)`` or ``"+-+"``.

        Returns ``{term: values}`` (float64 arrays, keys as given); with
        ``detailed=True`` a dict with ``values``, ``errors`` (absolute bounds),
        ``relative_errors``, ``met`` (each ``{term: array}``), ``point_met``,
        ``failures``, ``names``, ``precision_target`` and ``rerequested_points``.
        Without ``detailed`` a point at which a provider fails raises (CacheError,
        AccuracyError, ... naming the point); with it the failure is reported per point.
        """
    def form_factors(
        self,
        contribution: _Contribution,
        momenta: _ArrayLike | None = None,
        *,
        s: _ArrayLike | None = None,
        t: _ArrayLike | None = None,
        u: _ArrayLike | None = None,
        tolerance: float | None = None,
    ) -> _FormFactors:
        """Form factors F1..F4 (complex, shape (n, 4)) in the old scripts' normalisation,
        with the relative error of the amplitude in the helicity-summed Gram norm.

        ``snapping_shifts``: with a snapping convention, a bound on the relative change of
        the amplitude between the snapped point (the target of ``relative_errors``) and
        the requested masses, for information; 0 without snapping, NaN at failures."""
    def helicity_amplitudes(
        self,
        contributions: _Contribution | Sequence[_Contribution],
        momenta: _ArrayLike,
        *,
        alpha_s: float | _ArrayLike | None = None,
    ) -> _ComplexArray:
        """Complex colour-stripped helicity amplitudes of the coherent sum, shape (n, 8),
        MadGraph order (---, --+, ..., +++), HELAS phases. The eight (24/256)|A|^2 add up
        to the helicity sum, which meets the precision target; a configuration is
        accurate to about the target times that sum (``evaluate(helicity=...)`` gets
        more precise form factors for a strongly suppressed one)."""
    def ggh(
        self,
        piece: Literal["heft_born", "heft_virtual", "ew_heft_born", "ew_heft_virtual"],
        *,
        bosons: Literal["both", "w", "z"] = "both",
        mu_r: float | None = None,
        eps_order: int = 0,
        ew_loops: int = 99,
        alpha_s: float | None = None,
    ) -> float:
        """One of the old g g > H processes in GeV^2 (valid at mu_r = mH only)."""
    def ggh_orders(
        self,
        orders: str,
        *,
        mu_r: float | None = None,
        eps_order: int = 0,
        ew_loops: int = 99,
        alpha_s: float | None = None,
    ) -> float:
        """The g g > H quantity selected by old coupling orders, in GeV^2."""
    def bank_sources(self) -> list[dict[str, Any]]:
        """What was loaded into the point bank (loads it if needed)."""
    def bank_statistics(self) -> list[dict[str, Any]]:
        """Record counts of the point bank per family."""
    def load_bank(self, path: _Path) -> list[dict[str, Any]]:
        """Merge a bank file or a directory of *.pphj files into the bank."""
    def grown_records(self) -> tuple[int, int]:
        """Records (planar, non-planar) the bank gained since it was loaded."""
    def save_grown(self, directory: _Path, stem: str) -> list[dict[str, Any]]:
        """Write the grown records to <directory>/<stem>_{planar,nonplanar}.pphj."""
    def append_grown(self, directory: _Path, stem: str) -> list[dict[str, Any]]:
        """Append the grown records to <directory>/<stem>_{planar,nonplanar}.pphj."""
    def save_bank(self, family: Literal["planar", "nonplanar"], path: _Path) -> dict[str, Any]:
        """Save every record of one family of the bank."""
    @property
    def precision_target(self) -> float:
        """The relative precision target on every quantity."""
    def set_precision_target(self, target: float) -> None:
        """Change the precision target."""
    @property
    def parameters(self) -> Parameters: ...
    @property
    def threads(self) -> int: ...
    @property
    def ew_threads(self) -> int:
        """Threads of the electroweak engine (1 without a Symbolica licence)."""
    @property
    def licensed(self) -> bool: ...
    @property
    def snap_convention(self) -> Literal["exact", "keep_tu", "keep_st"]:
        """The electroweak snapping convention."""
    @property
    def work_budget(self) -> int:
        """The deterministic work budget of every electroweak point (kernel-chart units)."""
    @property
    def ew_ready(self) -> bool:
        """Whether the electroweak engine has been built."""
    @property
    def bank_ready(self) -> bool: ...
    @property
    def warnings(self) -> list[str]: ...

def version() -> str: ...
def licence_status_dict() -> dict[str, Any]: ...
def terms() -> list[dict[str, str | None]]:
    """The named quantities: name, identifier and old coupling orders."""
def term_name(text: str) -> str:
    """The readable name of a term given in any spelling."""
def check_momenta(mh: float = 125.09) -> _FloatArray:
    """MadGraph's standalone check point, shape (4, 4); ValueError unless
    0 <= mh < 1000."""
def merge_banks(inputs: Sequence[_Path], directory: _Path, stem: str) -> list[dict[str, Any]]:
    """Merge banks into <directory>/<stem>_{planar,nonplanar}.pphj."""
def verify_bank(path: _Path, deep: bool = False) -> dict[str, Any]:
    """Check a bank file."""
