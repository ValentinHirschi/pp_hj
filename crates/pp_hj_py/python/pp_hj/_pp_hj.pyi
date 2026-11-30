"""Type stubs of the extension module pp_hj._pp_hj (re-exported by pp_hj)."""

from os import PathLike
from typing import Any, Callable, Literal, Sequence, TypedDict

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
# None: the calculator's progress; True: pp_hj.progress.default_display; False: none; or a
# callable that receives the progress state (a dict, see pp_hj.progress).
_Progress = bool | Callable[[dict[str, Any]], object] | None

class PpHjError(Exception):
    """A computation of pp_hj failed (base of CacheError, AccuracyError, UnsupportedError;
    BudgetError, TransportError and MissingBankError derive from CacheError)."""

class KinematicsError(ValueError):
    """A phase-space point is outside the physical region or numerically degenerate."""

class CacheError(PpHjError):
    """No stored boundary value can reach the point, or a bank file is damaged."""

class MissingBankError(CacheError):
    """A bank of master integrals the request needs is not installed (for the two-loop
    QCD pieces: install the QCD grid with ``pp_hj_cache qcd fetch``)."""

class TransportError(CacheError):
    """A transport of master integrals could not carry the boundary values to the point."""

class BudgetError(TransportError):
    """A transport used up its budget (Taylor charts or wall-clock seconds) before it
    reached the point; the message names the point, the plan and how to raise the budget
    (``qcd_transport_charts=``, ``qcd_transport_seconds=``)."""

class AccuracyError(PpHjError):
    """The requested accuracy could not be reached (also: a plain evaluation's value
    without a significant digit, an estimated relative error of 1 or more)."""

class PrecisionWarning(UserWarning):
    """Values of a plain evaluation (``evaluate`` without ``detailed``) missed the
    precision target; they are returned (``detailed=True`` flags them point by point). A
    value without a significant digit raises AccuracyError instead."""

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

    ``Parameters()`` gives the one default parameter set of pp_hj (the same as the Rust
    library's and the command line's, whatever is evaluated): MH = 125,
    MT = ymt = 125 sqrt(23/12) and MB = ymb = 4.2 (the masses of the QCD boundary grid),
    aEWM1 = 132.2319487142026 (MW = 80.385), Gf = 1.16639e-5, MZ = 91.1876,
    alpha_s = 0.118. Keywords override single inputs and nothing else (floats or decimal
    strings, which are kept exactly), e.g. ``Parameters(mt=173)``;
    ``Parameters.electroweak_reference()`` gives the masses of the old electroweak code
    and of the shipped electroweak bank (MH = 125.09, MT = ymt = 173), and
    ``Parameters.from_param_card`` reads a whole card.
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
        mb: _Number | None = None,
        ymb: _Number | None = None,
    ) -> None:
        """``mb``, ``ymb``: bottom mass and Yukawa mass of the QCD pieces (default 4.2;
        0 means no bottom loop or no bottom Yukawa coupling)."""
    @staticmethod
    def electroweak_reference() -> Parameters:
        """The defaults with MH = 125.09 and MT = ymt = 173 (the old electroweak code's
        masses, those of the shipped electroweak bank)."""
    @staticmethod
    def from_param_card(path: _Path) -> Parameters:
        """Read a MadGraph param_card.dat; inputs it lacks keep the pp_hj defaults."""
    def inputs(self) -> dict[str, str]:
        """The exact inputs as decimal strings: aewm1, gf, mz, mh, mt, ymt, alpha_s, mb, ymb."""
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
    def mb(self) -> float:
        """Bottom mass in the loop of the QCD pieces in GeV."""
    @property
    def ymt(self) -> float:
        """Top Yukawa mass in GeV."""
    @property
    def ymb(self) -> float:
        """Bottom Yukawa mass in GeV."""
    @property
    def top_on_qcd_grid(self) -> bool:
        """Whether mt^2/mH^2 is the QCD grid's 23/12 (to 1e-35)."""
    @property
    def bottom_on_qcd_grid(self) -> bool:
        """Whether mb^2/mH^2 is the QCD grid's 441/390625 (to 1e-35)."""
    @property
    def vev(self) -> float:
        """Higgs vacuum expectation value in GeV."""
    @property
    def alpha_s(self) -> float:
        """Reference strong coupling."""

class QcdOptions:
    """Options of the QCD pieces.

    ``nf``: light flavours (default 5; a bottom-mass piece with nf = 5 records a warning,
    ``Calculator.warnings``); ``mu_r``: renormalisation scale in GeV (None: MH; the
    ``mu_r`` of ``Calculator.evaluate`` replaces it per call or per point); ``mu_m``:
    scale of the MSbar masses and Yukawa couplings in GeV (None: the renormalisation
    scale); ``mass_scheme``, ``yukawa_scheme``: ``"msbar"`` (default) or ``"on-shell"``
    (``bottom_mass_scheme``, ``bottom_yukawa_scheme``: the bottom quark's when they differ);
    ``output``: ``"orders"`` / ``"orders:a,b"`` (the plugin's eps orders of the one- and
    two-loop amplitudes, default ``"orders:0,0"``), ``"laurent:k"`` (eps^k of the squared
    terms) or ``"remainder"`` (Catani-subtracted finite remainder).
    """

    def __init__(
        self,
        *,
        nf: int = 5,
        mu_r: float | None = None,
        mass_scheme: str = "msbar",
        yukawa_scheme: str = "msbar",
        output: str = "orders",
        mu_m: float | None = None,
        bottom_mass_scheme: str | None = None,
        bottom_yukawa_scheme: str | None = None,
    ) -> None: ...
    @property
    def nf(self) -> int: ...
    @property
    def mu_r(self) -> float | None: ...
    @property
    def mu_m(self) -> float | None: ...
    @property
    def output(self) -> str: ...
    @property
    def mass_scheme(self) -> str: ...
    @property
    def yukawa_scheme(self) -> str: ...
    @property
    def bottom_mass_scheme(self) -> str: ...
    @property
    def bottom_yukawa_scheme(self) -> str: ...
    @staticmethod
    def from_param_card(
        path: _Path,
        *,
        nf: int | None = None,
        mu_r: float | None = None,
        mass_scheme: str = "msbar",
        yukawa_scheme: str = "msbar",
        output: str = "orders",
        mu_m: float | None = None,
        bottom_mass_scheme: str | None = None,
        bottom_yukawa_scheme: str | None = None,
    ) -> QcdOptions:
        """The options with a param_card's MU_R (Block LOOP 1) and PPHJ_nf (Block PPHJ
        10010) where the keywords do not give them."""

class _QcdFormFactors(TypedDict):
    values: _ComplexArray
    errors: _FloatArray
    failures: list[str | None]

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
    failures: list[str | None]
    tolerance: float

class Calculator:
    """The pp_hj calculator: parameters, the HEFT, top-loop and electroweak providers,
    the point bank, the precision target and the threads.

    The electroweak engine (about 7 s to build once per process) and the point bank are
    created on the first evaluation that needs an electroweak amplitude. Electroweak
    amplitudes are evaluated at the exact masses of the parameters. ``banks`` are searched
    before ``$PP_HJ_CACHE_DIR`` and the shipped bank (``default_banks=False``: only
    ``banks``). ``grow_bank=True`` lets the electroweak engine add its results to the bank
    (see ``save_grown`` and ``append_grown``).
    ``work_budget``: the deterministic work budget of every electroweak point in
    kernel-chart units (about 10 ms of one core each; None: the engine's default, 15000).
    It is counted from what the transports do, not from time, so results do not depend on
    the machine, its load or the number of threads; a point that uses it up returns its
    best value, flagged when it misses the target. Must be at least 1: 0 raises
    ValueError, a negative value OverflowError. A budget below 46 serves only points stored
    in the bank (a transport starts only when the remaining work pays for one chart at the
    price of RustFlow's MPFR fallback).

    ``progress``: the progress display of every evaluation (each call's ``progress=``
    overrides it): None or False (none), True (a terminal line, a marimo progress bar or a
    Jupyter display) or a callable that receives the state (``pp_hj.progress``). Ctrl-C or
    a notebook's interrupt button stops an evaluation within about a second; it raises
    ``KeyboardInterrupt`` and the calculator stays usable.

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
        precision_target: float = 1e-5,
        threads: int = 1,
        banks: Sequence[_Path] | None = None,
        default_banks: bool = True,
        grow_bank: bool = False,
        momentum_tolerance: float = 1e-6,
        work_budget: int | None = None,
        qcd: QcdOptions | None = None,
        qcd_banks: Sequence[_Path] | None = None,
        qcd_region: str | None = None,
        qcd_transport: str | None = None,
        qcd_transport_charts: int | None = None,
        qcd_transport_seconds: float | None = None,
        progress: _Progress = None,
    ) -> None:
        """``parameters``: None gives ``Parameters()``, the one default set; ``qcd``:
        options of the QCD pieces (they do not change the masses); ``qcd_banks``: QCD
        master banks (``qcd-*.pphj`` files or directories), searched before
        ``$PP_HJ_CACHE_DIR/qcd`` (where ``pp_hj_cache qcd fetch`` installs the full grid) and
        the shipped subset ``data/cache/qcd``: the two-loop pieces (and the one-loop
        ``g g > h g`` beyond eps^0) come from their nodes without a transport, and from a
        transport of the masters elsewhere; ``qcd_region``:
        ``"anywhere"`` (default: transport from the nearest admissible record), ``"grid"``
        (refuse points outside the grid's range, sqrt(s) = 129..30099 GeV, z = 0.005..0.995)
        or ``"nodes"`` (bank nodes only, no transport); ``qcd_transport``: ``"kernel"``
        (None, the default: RustFlow's single-pass kernel, about half a second per two-loop
        transport in the bulk of the grid, a few seconds in its corners) or ``"general"``
        (RustFlow's general route, minutes per two-loop transport; for validation);
        ``qcd_transport_charts``, ``qcd_transport_seconds``: the budget of every transport
        of the masters (None: the transport's default; for the kernel 64 Taylor charts per
        two-loop transport, ten times as many at one loop, deterministic, and a wall-clock
        cap of 600 s, for the general route 20 charts and 3600 s; a two-loop kernel
        transport builds 1-21 charts): a transport that uses it up raises ``BudgetError``
        for its point (``detailed=True`` reports it per point). ``threads`` also bounds the
        transports (1: one after the other). The errors of transported masters are those of
        their source record carried along the path, coefficient by coefficient, plus the
        transport's own."""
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
        process: str = "g g > h g",
        mu_r: float | _ArrayLike | None = None,
        progress: _Progress = None,
    ) -> Any:
        """Evaluate quantities over a batch to the precision target.

        ``process``: the partonic subprocess (``"g g > h g"``, ``"d d~ > h g"``,
        ``"d g > h d"``, ``"g u~ > h u~"``, ...; MadGraph order, the same ``s``, ``t`` for
        every subprocess). Quark subprocesses take HEFT and the QCD pieces (``top``,
        ``bottom``, ...).

        ``momenta``: shape (n, 4, 4) or (n, 16), MadGraph order g g > H g, each
        (E, px, py, pz) in GeV; or ``s`` and ``t`` (and optionally ``u``) in GeV^2.
        ``terms``: names (``"|EW|^2"``, ``"2Re(EW HEFT*)"``), identifiers (``"ew2"``,
        ``"ew_heft"``) or old coupling orders (``"GGGHEW^2==1 GGGHEFT^2==1"``).
        ``alpha_s``: None (reference), a number or one value per point. ``helicity``:
        None (summed), an index 0..7 in MadGraph order, ``(l1, l2, l4)`` or ``"+-+"``.
        ``mu_r``: the renormalisation scale of the QCD pieces, None (the QcdOptions'
        ``mu_r``, default MH), a number or one value per point.

        Returns ``{term: values}`` (float64 arrays, keys as given); with
        ``detailed=True`` a dict with ``values``, ``errors`` (absolute bounds),
        ``relative_errors``, ``met`` (each ``{term: array}``), ``point_met``,
        ``failures``, ``names``, ``precision_target``, ``rerequested_points`` and
        ``inputs`` (as ``Calculator.inputs()``).
        Without ``detailed`` a point at which a provider fails raises (CacheError,
        AccuracyError, ... naming the point), a value without a significant digit (an
        estimated relative error of 1 or more) raises AccuracyError, and values that miss
        the precision target by less are returned with one ``PrecisionWarning`` per call
        (also in ``warnings``); with ``detailed`` every point is returned, failures and
        misses flagged.
        The results are ``pp_hj.Values`` and ``pp_hj.Evaluation`` (dicts with the points,
        the process and the seconds of the call as attributes, displayed as tables by
        marimo and Jupyter). ``progress``: as in ``Calculator``; KeyboardInterrupt after
        Ctrl-C.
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
        progress: _Progress = None,
    ) -> Any:
        """Form factors F1..F4 (complex, shape (n, 4)) in the old scripts' normalisation,
        with the relative error of the amplitude in the helicity-summed Gram norm."""
    def qcd_form_factors(
        self,
        contribution: str,
        momenta: _ArrayLike | None = None,
        *,
        s: _ArrayLike | None = None,
        t: _ArrayLike | None = None,
        u: _ArrayLike | None = None,
        process: str = "g g > h g",
        eps_order: int = 0,
        plugin: bool = False,
        remainder: bool = False,
        progress: _Progress = None,
    ) -> Any:
        """Form factors of a QCD piece (``"top"``, ``"bottom"``, ``"ytqcd"``, ...,
        ``"heft"``) for ``process`` at ``eps^eps_order``, or with ``remainder=True`` the
        finite remainder of the amplitude (Catani-subtracted, eps -> 0): pp_hj's
        normalisation, or the old plugin's with ``plugin=True``; complex, shape (n, 4) for
        ``g g > h g`` and (n, 2) for a quark subprocess, with absolute error bounds (a
        ``pp_hj.FormFactors``)."""
    def qcd_pole_check(
        self,
        contribution: str,
        momenta: _ArrayLike | None = None,
        *,
        s: _ArrayLike | None = None,
        t: _ArrayLike | None = None,
        u: _ArrayLike | None = None,
        process: str = "g g > h g",
        progress: _Progress = None,
    ) -> Any:
        """The poles eps^-2, eps^-1 of a two-loop QCD piece against Catani's prediction from
        the one-loop amplitude of its Yukawa coupling (a ``pp_hj.PoleCheck``): ``relative``
        (shape (n, 2), relative to the form factors' scale), ``against_bounds`` (over the
        summed error estimates: at most about 1 when the poles cancel) and ``failures``."""
    def helicity_amplitudes(
        self,
        contributions: _Contribution | Sequence[_Contribution],
        momenta: _ArrayLike,
        *,
        alpha_s: float | _ArrayLike | None = None,
        progress: _Progress = None,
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
        progress: _Progress = None,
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
        progress: _Progress = None,
    ) -> float:
        """The g g > H quantity selected by old coupling orders, in GeV^2."""
    def bank_sources(self) -> list[dict[str, Any]]:
        """What was loaded into the point bank (loads it if needed)."""
    def bank_skipped(self) -> list[dict[str, str]]:
        """The files of the bank directories that were skipped because they are point banks
        of another schema version (QCD banks belong in the ``qcd/`` subdirectory):
        ``path`` and ``reason`` (each also recorded in ``warnings()``)."""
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
        """Change the precision target (waits for running evaluations, with the GIL
        released)."""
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
    def work_budget(self) -> int:
        """The deterministic work budget of every electroweak point (kernel-chart units)."""
    @property
    def ew_ready(self) -> bool:
        """Whether the electroweak engine has been built."""
    @property
    def bank_ready(self) -> bool: ...
    @property
    def warnings(self) -> list[str]:
        """Warnings recorded so far (licence, electroweak engine, a bottom-mass QCD piece
        at nf = 5, plain evaluations whose points missed the precision target: at most
        100)."""
    @property
    def qcd(self) -> QcdOptions:
        """The QCD options."""
    def inputs(self) -> dict[str, Any]:
        """The masses and inputs in use (MH, MT, ymt, MB, ymb, MZ, MW, aEWM1, Gf, aS) and
        the QCD options (``qcd``: nf, mu_r, mu_m, mass_scheme, yukawa_scheme,
        bottom_mass_scheme, bottom_yukawa_scheme, output: keywords of ``QcdOptions``,
        with the bottom quark's schemes in effect, so that ``QcdOptions(**inputs()["qcd"])``
        gives the same options; ``mu_r`` is left out for a per-point scale, ``mu_m`` when it
        follows ``mu_r``)."""

def version() -> str: ...
def licence_status_dict() -> dict[str, Any]: ...
def terms() -> list[dict[str, str | None]]:
    """The named quantities: name, identifier and old coupling orders."""
def term_name(text: str) -> str:
    """The readable name of a term given in any spelling."""
def check_momenta(mh: float = 125.0) -> _FloatArray:
    """MadGraph's standalone check point for the Higgs mass ``mh`` (default that of
    ``Parameters()``), shape (4, 4); ValueError unless 0 <= mh < 1000."""
def merge_banks(inputs: Sequence[_Path], directory: _Path, stem: str) -> list[dict[str, Any]]:
    """Merge banks into <directory>/<stem>_{planar,nonplanar}.pphj."""
def verify_bank(path: _Path, deep: bool = False) -> dict[str, Any]:
    """Check a bank file."""
