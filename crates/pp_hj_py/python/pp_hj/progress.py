"""Live progress displays of pp_hj's calls.

Every evaluation of a ``pp_hj.Calculator`` accepts ``progress=``: None (the calculator's
own ``progress``, by default none), False (none), True (``default_display``: one line on
a terminal, a progress bar in marimo, an updated line in Jupyter) or any callable. While
the call runs, the callable receives about ten times a second the state of the
computation, a dict:

``title``
    what the call computes (terms, process, points);
``status``
    ``"running"``, ``"cancelling"`` (after an interrupt, while the work stops), then once
    ``"done"``, ``"failed"`` or ``"cancelled"``; ``finished`` is True for these three;
``stage`` and ``detail``
    ``"setup"`` (a one-time construction, see below), ``"transports"`` (master integrals of
    the QCD pieces), ``"form factors"`` (their coefficients at the points),
    ``"electroweak"`` (the electroweak amplitudes), ``"grid"`` (``pp_hj.grids``: download,
    checks, extraction, packing), ``"finished"``;
``setup_done``
    the set-up stages the call has finished so far, a list of dicts (see below);
``setup_brief``
    whether the set-up stage in progress is a brief one, which states no duration (see
    below);
``transports_done``, ``transports_planned``, ``charts``
    transports of master integrals and the Taylor charts they built;
``points_done``, ``points_total``
    points evaluated by the slow providers (a point counts once per piece or boson);
``bytes_done``, ``bytes_total``
    bytes downloaded, checked, extracted or compressed by ``pp_hj.grids``;
``fraction``
    the share of the announced work that is done (None before any is announced);
``elapsed``
    seconds since the call started.

An exception raised by the callable stops the call like Ctrl-C: the work is cancelled and
the exception raised once it has stopped.

**Set-up stages.** Some things are built once, by the first call that needs them, and that
call then takes seconds to more than a minute longer than every later one:

* the compiled coefficient functions of a subprocess at one or two loops, by the first
  evaluation of a QCD piece of that subprocess (long only at two loops for ``g g > H g``);
* the electroweak engine of a calculator, by its first evaluation with the W or Z
  amplitudes; the first engine of a process also compiles the projection onto the form
  factors, which is the long part and is shared by all calculators;
* a transport kernel, one per loop order for the whole process, by the first QCD point
  that is not a stored node, whichever calculator asks for it (and the differential
  equations of the general route, with ``qcd_transport="general"``): a calculator made
  later builds none.

Nothing of this is built when pp_hj is imported or a calculator is made, and the one-loop
closed forms (HEFT, the top and bottom loops) need none of it. The compiled evaluators are
kept: natively in the evaluator cache on disk (``$PP_HJ_EVALUATOR_CACHE``, else
``~/.cache/pp_hj``), so they are compiled once on a machine and read by later processes; in
the browser build that cache lies in the memory of the page, so they are compiled once per
visit (unless the page keeps the directory in the storage of the browser and says so with
``PP_HJ_EVALUATOR_CACHE_KEPT``: then once in that browser). A transport kernel is made
once per process, for all its calculators: its construction keeps the kernel's exact data in
the same cache, from which a later process reads it in a fraction of a second instead of
building it (the stage then says ``read the two-loop transport kernel from the evaluator
cache``), natively and in a browser that keeps the cache. The general route's equations are
kept by the process and are in no cache: every process builds them once (in the browser
build: every visit of the page). An electroweak engine belongs to its calculator.

While such a stage runs, ``stage`` is ``"setup"`` and ``detail`` is a sentence that says
what is being built, that it is built once and for what, and what it took where we measured
it, for example ``compiling the two-loop coefficient functions of g g > H g for their first
use, once per visit of the page (30 to 50 s in our measurements; memory grows by about
0.9 GiB)``. The durations are measurements on our host, not bounds. When the stage is over, ``setup_done`` gains a
dict: ``kind`` (``"coefficients"``, ``"electroweak engine"``, ``"transport kernel"``,
``"general route"``), ``loops`` (1 or 2), ``subject`` (the subprocess of coefficient
functions; ``"top mass"``, ``"bottom mass"`` or ``"any mass"`` for the equations of the
general route), ``what`` (what was built), ``kept`` (``"process"``, ``"machine"`` or
``"calculator"``), ``once`` (the same in words), ``seconds`` and ``text`` (``compiled the
two-loop coefficient functions of g g > H g in 41.3 s (once per visit of the page)``). The
displays show the sentence while the stage runs, then that the set-up is done and what it
took, and name it in their closing line; the result of the call carries the same dicts
(``result.setup``) and its table says what part of its seconds was set-up. A stage that
took less than ``NOTABLE`` seconds (half a second: a one-loop kernel, a file read from the
evaluator cache) is in these lists and is not mentioned by the displays. ``setup_log()``
returns the stages of the whole process.

A terminal has one line, and the sentence is longer than most terminals are wide:
``TerminalDisplay`` writes it once on a line of its own, whole, and below it its usual line
with ``one-time set-up`` and the seconds of the call so far.

A stage that states no duration is a brief one (``setup_brief``): compiled evaluators read
back from the evaluator cache, which every process does at its first two-loop call, a
transport kernel read from it, a one-loop kernel. It takes a fraction of a second. The displays treat it like any other work:
no line of its own on a terminal, and no display that appears for it before its usual delay.

Where a call works on the calling thread, a set-up stage runs without a state in between,
and no display can update until it is over: in the browser build, which has one thread,
and natively without a Symbolica licence (an unlicensed Symbolica belongs to one thread).
The displays therefore appear with the state that announces such a stage, without their
usual delay, and say so: ``the page cannot update until it is done`` in the browser build,
``this display stands still until it is done`` natively.

>>> import pp_hj
>>> calc = pp_hj.Calculator(progress=True)        # every call shows its progress
>>> log = pp_hj.progress.Recorder()                # or keep the states
>>> calc.evaluate(s=[1e6], t=[-3e5], terms="|top|^2", progress=log)  # doctest: +SKIP
"""

from __future__ import annotations

import shutil
import sys
import time

from . import _pp_hj

__all__ = [
    "JupyterDisplay",
    "MarimoDisplay",
    "Recorder",
    "TerminalDisplay",
    "default_display",
    "describe",
    "eta",
    "notable",
    "setup_log",
]

# A display appears only for calls that run longer than this (no flicker for fast calls).
DELAY = 0.4

# The browser build: one thread, so every call works on the calling thread.
_ONE_THREAD = not _pp_hj.build_info()["threads"]

# What a display adds to the sentence of a set-up stage where no state arrives while the stage
# runs (``_blocks``): in the browser build nothing on the page can change meanwhile, natively
# it is this display that cannot.
STANDS_STILL = "the page cannot update until it is done" if _ONE_THREAD else "this display stands still until it is done"

# What the line of a terminal says of a set-up stage whose sentence stands above it.
SETUP_LINE = "one-time set-up"

# A finished set-up stage shorter than this many seconds is not worth a sentence to a reader
# (a one-loop kernel, a file read from the evaluator cache): the displays and the tables of
# the results name the stages that took at least this long. ``setup_done``, ``result.setup``
# and ``setup_log()`` hold them all.
NOTABLE = 0.5


def notable(stages) -> list[dict]:
    """Of finished set-up stages (dicts as in ``setup_done``), those a display mentions:
    the ones that took at least ``NOTABLE`` seconds."""
    return [stage for stage in stages or () if stage.get("seconds", 0.0) >= NOTABLE]


def setup_log() -> list[dict]:
    """The set-up stages this process has finished, in order: one dict per one-time
    construction, as in ``setup_done`` of the progress states (module documentation). It is
    empty until a call needs one: importing pp_hj, making a calculator and the one-loop
    closed forms build nothing.

    >>> [stage["text"] for stage in pp_hj.progress.setup_log()]  # doctest: +SKIP
    ['compiled the two-loop coefficient functions of g g > H g in 18.2 s (once on this machine)']
    """
    return _pp_hj.setup_log()


def _on_calling_thread() -> bool:
    """Whether the calls of this process work on the calling thread, so that the displays are
    fed from the checkpoints of the work: in the browser build, which has one thread, and
    natively without a Symbolica licence (an unlicensed Symbolica belongs to one thread; with
    a licence a call works on another thread while the calling one feeds the display)."""
    return _ONE_THREAD or not _pp_hj.licence_status_dict()["licensed"]


def _blocks(state: dict) -> bool:
    """Whether this state announces work during which no further state will arrive: a set-up
    stage of a call that works on the calling thread. A display shows it at once, or it would
    show nothing until the stage is over. Not a brief stage (``setup_brief``), which is over
    in a fraction of a second."""
    return (
        state.get("stage") == "setup"
        and not state.get("finished")
        and not state.get("setup_brief")
        and _on_calling_thread()
    )


def eta(state: dict) -> float | None:
    """Seconds left, estimated from the share of the announced work done so far (None
    when unknown). Totals grow as a call announces its pieces, so this is a guide."""
    fraction = state.get("fraction")
    elapsed = state.get("elapsed", 0.0)
    if fraction is None or fraction <= 0.02 or fraction >= 1.0 or elapsed < 1.0:
        return None
    return elapsed * (1.0 - fraction) / fraction


def _duration(seconds: float) -> str:
    if seconds < 60:
        return f"{seconds:.1f} s"
    if seconds < 3600:
        return f"{int(seconds // 60)} min {int(seconds % 60):02d} s"
    return f"{int(seconds // 3600)} h {int(seconds % 3600 // 60):02d} min"


def describe(state: dict) -> str:
    """One line of text: stage, counts, rate and estimated time left. In a set-up stage the
    sentence of the stage (what is built, that it is built once, what it took where we
    measured it); after one that took long enough to matter (``NOTABLE``), that the one-time
    set-up is done and what it took."""
    parts = []
    stage = state.get("stage", "")
    detail = state.get("detail") or ""
    planned = state.get("transports_planned", 0)
    total = state.get("points_total", 0)
    if stage == "setup":
        parts.append(detail or "setting up")
        if _blocks(state):
            # the elapsed time would stay at what it was when the stage began
            return " · ".join([*parts, STANDS_STILL])
    elif done := notable(state.get("setup_done")):
        parts.append(f"one-time set-up done in {_duration(sum(stage['seconds'] for stage in done))}")
    if stage == "grid" and detail:
        parts.append(detail)
    if state.get("bytes_total"):
        done, all_ = state.get("bytes_done", 0) / 1e9, state["bytes_total"] / 1e9
        parts.append(f"{done:.2f}/{all_:.2f} GB")
    if planned:
        done = state.get("transports_done", 0)
        parts.append(f"transports {done}/{planned} ({state.get('charts', 0)} charts)")
    if total:
        parts.append(f"points {state.get('points_done', 0)}/{total}")
    if stage in ("form factors", "electroweak", "transports") and detail:
        parts.append(detail)
    if not parts:
        parts.append("starting")
    elapsed = state.get("elapsed", 0.0)
    parts.append(_duration(elapsed))
    left = eta(state)
    if left is not None and state.get("status") == "running":
        parts.append(f"about {_duration(left)} left")
    return " · ".join(parts)


def _summary(state: dict) -> str:
    """The closing line of a call."""
    status = state.get("status")
    elapsed = _duration(state.get("elapsed", 0.0))
    counts = []
    if state.get("transports_planned"):
        counts.append(f"{state.get('transports_done', 0)} transports ({state.get('charts', 0)} charts)")
    if state.get("points_total"):
        counts.append(f"{state.get('points_done', 0)} point evaluations")
    tail = (" · " + ", ".join(counts)) if counts else ""
    done = notable(state.get("setup_done"))
    if done:
        # what of the time was built once: a later call does not pay it
        tail += " · of which one-time set-up: " + "; ".join(stage.get("text", "") for stage in done)
    if status == "done":
        return f"✓ {state.get('title', 'pp_hj')} · {elapsed}{tail}"
    if status == "cancelled":
        return f"✗ cancelled after {elapsed}{tail}: {state.get('title', '')}"
    return f"✗ failed after {elapsed}: {state.get('title', '')}"


class Recorder:
    """Keeps every state it receives in ``states`` (for tests and custom displays)."""

    def __init__(self):
        self.states: list[dict] = []

    def __call__(self, state: dict) -> None:
        self.states.append(dict(state))

    @property
    def last(self) -> dict | None:
        return self.states[-1] if self.states else None


class TerminalDisplay:
    """One line on standard error, redrawn in place: a bar, the stage and counts, and the
    estimated time left; a closing line when the call returns. The line is cut at the width
    of the terminal. The sentence of a set-up stage is not: it is written once, whole, on a
    line of its own that stays (a terminal wraps it), and the redrawn line below it reads
    ``one-time set-up`` with the seconds of the call so far. A brief stage (``setup_brief``
    of the state) has no such line: its sentence is in the redrawn line while it lasts."""

    def __init__(self, title: str = "pp_hj", stream=None, delay: float = DELAY, width: int = 18):
        self.title = title
        self.stream = stream if stream is not None else sys.stderr
        self.delay = delay
        self.width = width
        self.shown = False
        self._last = 0.0
        self._sentence: str | None = None  # of the set-up stage in progress, once written

    def _bar(self, fraction: float | None) -> str:
        if fraction is None:
            phase = int(time.monotonic() * 6) % (self.width - 3)
            cells = ["·"] * self.width
            for k in range(3):
                cells[phase + k] = "━"
            return "".join(cells)
        filled = fraction * self.width
        full = int(filled)
        half = "╸" if filled - full >= 0.5 and full < self.width else ""
        return "━" * full + half + " " * (self.width - full - len(half))

    def __call__(self, state: dict) -> None:
        if state.get("finished"):
            self._sentence = None
            if self.shown:
                self.stream.write("\r\x1b[2K" + _summary(state) + "\n")
                self.stream.flush()
            return
        blocks = _blocks(state)
        if not self.shown and state.get("elapsed", 0.0) < self.delay and not blocks:
            return
        # a set-up stage, and whether its sentence is still to be written; a brief stage
        # (compiled evaluators read back in a fraction of a second) gets no line of its own
        announced = state.get("stage") == "setup" and not state.get("setup_brief")
        sentence = (state.get("detail") or None) if announced else None
        new = sentence is not None and sentence != self._sentence
        now = time.monotonic()
        if self.shown and now - self._last < 0.1 and not blocks and not new:
            return
        self._last = now
        self.shown = True
        if new:
            # once, whole, on a line that stays: it says what is built, that it is built once
            # and what it took, which the cut line below would lose
            self.stream.write("\r\x1b[2K" + " · ".join([sentence, *([STANDS_STILL] if blocks else [])]) + "\n")
        self._sentence = sentence
        if sentence is None:
            text = describe(state)
        elif blocks:
            text = SETUP_LINE  # no seconds: they would stay at what they were when the stage began
        else:
            text = f"{SETUP_LINE} · {_duration(state.get('elapsed', 0.0))}"
        fraction = state.get("fraction")
        percent = f"{100 * fraction:3.0f}%" if fraction is not None else "  … "
        hint = "  (cancelling…)" if state.get("status") == "cancelling" else "  Ctrl-C stops"
        line = f"pp_hj {self._bar(fraction)} {percent}  {text}{hint}"
        columns = shutil.get_terminal_size((100, 20)).columns
        if len(line) > columns - 1:
            line = line[: max(columns - 2, 10)] + "…"
        self.stream.write("\r\x1b[2K" + line)
        self.stream.flush()


class MarimoDisplay:
    """A marimo progress bar (``mo.status.progress_bar``) with the stage and counts as its
    subtitle; removed when the call returns (marimo's interrupt button stops the call)."""

    def __init__(self, title: str = "pp_hj", delay: float = DELAY):
        self.title = title
        self.delay = delay
        self._context = None
        self._bar = None
        self._shown = 0

    def __call__(self, state: dict) -> None:
        import marimo as mo

        if state.get("finished"):
            if self._context is not None:
                self._context.__exit__(None, None, None)
                self._context = None
            return
        if self._context is None:
            if state.get("elapsed", 0.0) < self.delay and not _blocks(state):
                return
            self._context = mo.status.progress_bar(
                total=self._total(state),
                title=self.title,
                subtitle=describe(state),
                show_rate=False,
                show_eta=False,
                remove_on_exit=True,
            )
            self._bar = self._context.__enter__()
        done = state.get("points_done", 0) + state.get("transports_done", 0)
        self._bar.total = self._total(state)
        step = done - self._shown
        self._shown = done
        self._bar.update(increment=step, subtitle=describe(state))

    @staticmethod
    def _total(state: dict) -> int:
        return max(1, state.get("points_total", 0) + state.get("transports_planned", 0))


def _progress_html(state: dict) -> str:
    from ._html import esc

    fraction = state.get("fraction")
    width = 0 if fraction is None else 100 * fraction
    finished = state.get("finished")
    text = _summary(state) if finished else describe(state)
    colour = {"done": "#0b7a0b", "cancelled": "#9a4a12", "failed": "#b42323"}.get(state.get("status"), "#2a6cb0")
    bar = (
        ""
        if finished
        else (
            '<div style="height:4px;background:rgba(128,128,128,.28);border-radius:2px;width:260px;margin:3px 0">'
            f'<div style="height:4px;width:{width:.1f}%;background:{colour};border-radius:2px"></div></div>'
        )
    )
    # the text in the colour of the notebook's own (a light or a dark theme), the detail fainter
    return (
        '<div style="font-family:system-ui,sans-serif;font-size:12.5px">'
        f"<b>{esc(state.get('title', 'pp_hj'))}</b>{bar}"
        f'<div style="opacity:.72">{esc(text)}</div></div>'
    )


class JupyterDisplay:
    """An HTML line updated in place in a Jupyter output (no widgets needed)."""

    def __init__(self, title: str = "pp_hj", delay: float = DELAY):
        self.title = title
        self.delay = delay
        self._handle = None
        self._last = 0.0

    def __call__(self, state: dict) -> None:
        from IPython.display import HTML, display  # type: ignore[import-not-found]

        if state.get("finished"):
            if self._handle is not None:
                self._handle.update(HTML(_progress_html(state)))
            return
        if self._handle is None:
            if state.get("elapsed", 0.0) < self.delay and not _blocks(state):
                return
            self._handle = display(HTML(_progress_html(state)), display_id=True)
            self._last = time.monotonic()
            return
        if time.monotonic() - self._last >= 0.25 or _blocks(state):
            self._last = time.monotonic()
            self._handle.update(HTML(_progress_html(state)))


def _in_marimo() -> bool:
    if "marimo" not in sys.modules:
        return False
    try:
        import marimo as mo

        return bool(mo.running_in_notebook())
    except Exception:
        return False


def _in_jupyter() -> bool:
    shell = sys.modules.get("IPython")
    if shell is None:
        return False
    try:
        ip = shell.get_ipython()  # type: ignore[attr-defined]
    except Exception:
        return False
    return ip is not None and type(ip).__name__ == "ZMQInteractiveShell"


def default_display(title: str = "pp_hj"):
    """The display of ``progress=True``: a marimo progress bar inside marimo, an updated
    HTML line in a Jupyter notebook, one line on standard error when it is a terminal,
    else None (nothing)."""
    if _in_marimo():
        return MarimoDisplay(title)
    if _in_jupyter():
        return JupyterDisplay(title)
    stream = sys.stderr
    if stream is not None and hasattr(stream, "isatty") and stream.isatty():
        return TerminalDisplay(title)
    return None
