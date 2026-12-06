"""Display helpers of example/notebook.py: the figures, headings and controls of its hidden
cells. The visible cells show only pp_hj's API; everything here turns its results into
figures.

Palette of the benchmark report: top-Yukawa pieces blue, bottom-Yukawa pieces rust, W
violet, Z teal (validated as pairs for colour-vision deficiencies; a chart shows one pair).
The figures read in marimo's light theme and in its dark one. The series colours are the
same in both (they were checked against both grounds). A chart has no ground of its own, and
its texts, axes and grid are in the ink of one ground: a chart is a canvas, which cannot take
the colour of the text around it, so every chart is drawn twice, for a light ground and for a
dark one, and the page shows the one of its theme (``_on_both_grounds``). The tables and
Feynman graphs are pp_hj's, which follow the theme too (``pp_hj._html``).

In the browser (`just wasm-notebook` exports the notebook as a static page that runs pp_hj's
WebAssembly build: one thread, the data inside the wheel, no grid; by default an editable
page, marimo's editor) the same notebook differs
in five ways, all of them here (``BROWSER``): the texts say what holds in a browser, the scan
between the nodes is left out, the two cells that compute for long wait for a button that
says what a click costs, instead of running when the page opens, the Feynman graphs come
last: HEPKit, which draws them, is a package of its own that the page loads when everything
else is there (``load_graphs``), and the page keeps what pp_hj compiled in the browser's
storage, so that a later visit reads it instead of compiling (``restore_evaluators``,
``keep_evaluators``).

What the first click of each kind builds (the compiled coefficient functions of a subprocess,
the electroweak engine with its projection) is said by pp_hj itself: the progress bar names it
while it is built or read (``pp_hj.progress``) and the result says what part of its seconds it
was. The notes under the buttons only prepare the visitor for it: they say whether this visit
compiles or reads, and their memory figures are those of the page they stand on, with HEPKit
loaded or without, editable or not (``COSTS``, ``EDITOR_COSTS``).
"""

from __future__ import annotations

import asyncio
import math
import os
import re
import time
from typing import NamedTuple

import altair as alt
import marimo as mo
import numpy as np

import pp_hj
from pp_hj import _html as H

# The browser build of pp_hj (the Pyodide wheel), hence the page of `just wasm-notebook`.
BROWSER = pp_hj.build_info()["platform"] == "webassembly"

TOP, BOTTOM, W, Z = "#2a6cb0", "#c8501f", "#7a4fb0", "#009a8f"


class Ink(NamedTuple):
    """The ink of a chart on one ground: of its title and legend, of the fainter texts (the
    axes, a subtitle, a note in the plot), of the lines and ticks of its axes, of its grid."""

    text: str
    faint: str
    line: str
    grid: str


# On a light ground the ink of the benchmark report, on a dark one that of pp_hj's tables there.
ON_LIGHT = Ink("#16202e", "#5a6573", "#c9d0d8", "#e3e7ec")
ON_DARK = Ink(H.DARK_INK, H.DARK_MUTED, "#4b535d", "#2e343b")
CHANNELS = {"g g > h g": "g g → H g", "q q~ > h g": "q q̄ → H g", "q g > h q": "q g → H q"}


@alt.theme.register("pp_hj", enable=True)
def _theme() -> alt.theme.ThemeConfig:
    """What holds for a chart on every ground: its fonts and marks, and no ground of its own
    (the page's shows through, light or dark). The ink of its texts and axes is that of one
    ground: ``_inked``."""
    return {
        "config": {
            "background": "transparent",
            "font": "system-ui, -apple-system, Segoe UI, Roboto, sans-serif",
            "view": {"stroke": None},
            "axis": {"titleFontWeight": 500, "titleFontSize": 11.5, "labelFontSize": 11},
            "legend": {"labelFontSize": 11.5, "orient": "top"},
            "title": {"fontSize": 13.5, "fontWeight": 600, "anchor": "start"},
            "line": {"strokeWidth": 2, "strokeCap": "round", "strokeJoin": "round"},
            "point": {"size": 34, "filled": True},
        }
    }


def _inked(chart, ink: Ink):
    """``chart`` with the ink of one ground for its texts, axes and grid."""
    return (
        chart.configure_axis(labelColor=ink.faint, titleColor=ink.faint, gridColor=ink.grid, domainColor=ink.line, tickColor=ink.line)
        .configure_legend(labelColor=ink.text, titleColor=ink.faint)
        .configure_title(color=ink.text, subtitleColor=ink.faint)
    )


# Of the two drawings of a chart the page shows the one of its theme: marimo's class on the page
# says which (``pp_hj._html.DARK``).
_BOTH_GROUNDS = f"<style>.pphj-on-dark{{display:none}}{H.DARK} .pphj-on-light{{display:none}}{H.DARK} .pphj-on-dark{{display:block}}</style>"


def _on_both_grounds(draw) -> mo.Html:
    """The chart ``draw(ink)`` for a light ground and for a dark one, of which a reader sees
    the one of the notebook's theme, also when the theme changes while the page is open."""
    light, dark = (mo.as_html(_inked(draw(ink), ink)) for ink in (ON_LIGHT, ON_DARK))
    return mo.Html(f'<div class="pphj-chart">{_BOTH_GROUNDS}<div class="pphj-on-light">{light}</div><div class="pphj-on-dark">{dark}</div></div>')


# --- text and controls -------------------------------------------------------------------


_TITLE = r"""
# pp_hj · two-loop matrix elements

Squared matrix elements of **p p → H j** at two loops: QCD with the exact top- and bottom-mass
dependence and, for g g → H g, mixed QCD–electroweak; plus **g g → H**. The visible cells are the
whole API."""

# marimo prints "Ancestor stopped" under every cell that waits for a button or is left out, and
# keeps the notice while such a cell is queued behind the one that computes; on the page the
# section texts say why. The rules hide the notice of a cell that did not run because of
# another one, and a notice that is out of date; a cell that fails still shows its own error.
# (The selectors are marimo 0.26's markup: if a later marimo changes it, the notices are shown
# again, nothing else.)
_PAGE_STYLE = (
    "<style>"
    '.marimo-cell.stopped .output-area > [role="alert"],'
    '.output-area.marimo-output-loading > [role="alert"]{display:none}'
    "</style>"
)


def _cross_origin_isolated() -> bool:
    """Whether the page may share memory with its worker, which marimo's interrupt needs."""
    try:
        import js  # type: ignore[import-not-found]

        return bool(js.crossOriginIsolated)
    except Exception:
        return False


# What the page says about Symbolica, which it runs: pp_hj's WebAssembly module holds it, compiled
# and unchanged, under Symbolica's own licence. The export puts the licence file of pp_hj's wheel
# next to the page (`licenses/symbolica/License.md`). The page test looks for this sentence. A
# page that loads HEPKit runs a second copy (the `symbolica` package, of another revision with
# the same licence file): the note under the catalogue says so where the package is loaded
# (`_graphs_note`), not this notice, which stands on every page.
SYMBOLICA_NOTICE = (
    "**This page runs [Symbolica](https://symbolica.io)**, compiled into pp_hj's WebAssembly module. Symbolica has "
    "its own licence: [the text](licenses/symbolica/License.md), and <https://symbolica.io/license/>."
)
SECOND_SYMBOLICA = "HEPKit holds a Symbolica of its own, a second copy on this page, under the same licence."


def _page_mode() -> str | None:
    """The mode the page was exported in, ``"edit"`` (marimo's editor) or ``"run"``, as its
    manifest says (``_manifest``; `just wasm-notebook` writes it); None where the manifest
    could not be read. (marimo's own word, ``mo.app_meta().mode``, is "edit" on either page:
    in the browser its Python always runs as an editor's.)"""
    made = ((_MANIFEST or {}).get("page") or {}).get("made_from")
    mode = made.get("mode") if isinstance(made, dict) else None
    return mode if mode in ("edit", "run") else None


def _editing(isolated: bool) -> str:
    """What the notice under the title says of an editable page: what a visitor can do, whether
    ■ stops an evaluation here (it needs a cross-origin isolated page: `just wasm-notebook`
    gives the page a service worker for that, which not every browser window allows), and what
    becomes of edits (marimo 0.26 opens the published notebook at every visit: a saved copy in
    the browser is not read again)."""
    if isolated:
        stop = (
            "■ above it stops a running evaluation within about a second (a one-time set-up that has begun, such as the "
            "compilation at a first click, finishes first), and the calculator stays usable; run a stopped cell again with "
            "its own ▶ (its button does nothing while the controls are unchanged)."
        )
    else:
        stop = (
            "■ above it cannot stop an evaluation on this page, so a started cell runs to its end: the interrupt needs a "
            "cross-origin isolated page, and this one could not be made one here (its host does not send the headers for "
            "that, and the page's service worker could not add them in this window: some private windows allow none, and a "
            "hard reload passes it by until the next reload)."
        )
    return (
        "**The notebook can be edited**: this is marimo's editor. Change a cell and run it with Ctrl-Enter (⌘ instead of "
        "Ctrl on a Mac), add cells, "
        f"and run everything that is out of date with ▶ at the bottom right. {stop} An edit runs the cells that depend "
        "on it, the two long cells among them only once their button was pressed. Edits are not kept between visits: "
        "the page opens as it was published every time, also after a save (Ctrl-S) and after a reload, so export a "
        "changed notebook to keep it (the menu at the top right: Export…). The same menu shows the page without code "
        "(Present as, or Ctrl-.)."
    )


def title(kept=None):
    """The title. In the browser with the notice under it: what the page is, what the first click
    of each kind builds and whether this browser keeps it (``kept``: the state of
    ``restore_evaluators``, which has also read the page's manifest), and what a visitor can
    do on it: edit it (an edit-mode page), and stop an evaluation or not."""
    if not BROWSER:
        return mo.md(
            _TITLE
            + " Press ■ (interrupt) to stop a running cell: the calculation stops within about a second\n"
            "and the calculator stays usable.\n"
        )
    isolated = _cross_origin_isolated()
    computes = (
        "**This page computes in your browser.** It runs pp_hj's WebAssembly build: one thread, the "
        "data inside its wheel, no grid, and nothing is sent to a server. Two cells compute for long "
        "and wait for a button; nothing long runs, and nothing is compiled, before one is pressed. "
        f"{_first_clicks(kept() if kept is not None else None)}"
    )
    mode, here = _page_mode(), "this one is" if isolated else "this one is not"
    if mode == "edit":
        said = f"{computes}\n\n{_editing(isolated)}"
    elif mode == "run":
        said = (
            f"{computes} A started cell runs to its end: a page in marimo's run mode has no interrupt "
            f"button (in edit mode ■ stops an evaluation on a cross-origin isolated page; {here})."
        )
    else:  # a page whose manifest could not be read: it does not know which of the two it is
        said = (
            f"{computes} A started cell runs to its end, unless the page shows marimo's ■: that stops an "
            f"evaluation on a cross-origin isolated page ({here})."
        )
    return mo.vstack([mo.md(_TITLE), mo.callout(mo.md(f"{said}\n\n{SYMBOLICA_NOTICE}"), kind="info"), mo.Html(_PAGE_STYLE)])


def inputs(values):
    """The calculator's inputs, folded behind a one-line summary."""
    return mo.accordion({f"Calculator inputs: {values.summary()}": values})


def amplitudes_section(graphs=None):
    """The section text. In the browser it promises a Feynman graph only while the page has
    them or still loads them (``graphs``: the state of ``graphs_state``), not when HEPKit
    could not be had or drew fewer graphs than the catalogue has."""
    if graphs is None or graphs() in ("loading", "drawn"):
        return mo.md(
            "## The named amplitudes\n\nEvery piece pp_hj computes, with a representative Feynman graph and one call each."
        )
    return mo.md("## The named amplitudes\n\nEvery piece pp_hj computes, with one call each.")


def amplitude_tabs(catalogue, graphs=None):
    """The named amplitudes, one tab per group. In the browser with what became of the Feynman
    graphs (``graphs``: the state of ``graphs_state``), which the page loads last."""
    tabs = mo.ui.tabs({name: mo.Html(group._repr_html_()) for name, group in catalogue.groups().items()})
    if graphs is None:
        return tabs
    return mo.vstack([tabs, _graphs_note(graphs())])


# --- the Feynman graphs in the browser ---------------------------------------------------
#
# HEPKit draws them, and HEPKit is not in pp_hj's wheel: it is the `symbolica` package, whose
# Pyodide wheel the page installs while it runs, after every other cell, so that the page is
# there and usable first. The catalogue shows its table at once and gets the graphs when they
# are drawn; if the package cannot be fetched or loaded, the table stays without graphs and the
# page says why. Which release, and what a browser downloads for it: `just wasm-notebook` writes
# both into the page's manifest (scripts/wasm/export_notebook.py, GRAPHS and GRAPHS_BYTES), from
# PyPI or, in a self-contained page, from the page itself. Nothing here names a release.

# The page's manifest, next to its index.html: what `just wasm-notebook` exported from what. The
# page reads in it which mode it was exported in and which release of HEPKit to load.
PAGE_MANIFEST = "pp_hj-page.json"
# What became of the manifest when the page read it, once per visit (`_manifest`): `page`, what
# it says; or why there is none: `status` (the host's answer), `timeout`, `error`, `unreadable`.
_MANIFEST: dict | None = None
# How long the page waits for its manifest, which its own host delivers, and for HEPKit's
# download, in seconds. The page's Python does one thing at a time: while it waits, a click on a
# button waits too, so a request that is never answered must not hold the page for ever.
MANIFEST_PATIENCE = 10.0
HEPKIT_PATIENCE = 60.0

# What the page's manifest says of the Feynman graphs, read once when the page opens
# (`graphs_state`): `install` (the packages that draw them), `from` (PyPI or the page) and `bytes`
# (what a browser downloads for them); or `without`: why this page loads none, the end of a
# sentence that begins with "HEPKit".
PAGE_GRAPHS: dict = {}
# What the last load did, for the page's own sentence and for the page test: the seconds of each
# step, the WebAssembly memory before and after in MiB, the packages, or the reason of a failure.
GRAPHS_LOADED: dict = {}
# How the state of a page begins on which HEPKit was loaded and did not draw all its graphs.
INCOMPLETE = "was loaded and drew "


async def graphs_state():
    """``(graphs, set_graphs)``: what became of the Feynman graphs, for the cells that say
    something about them, and the function that tells them. In the browser a marimo state. It
    begins as ``"loading"``, or, on a page that loads no HEPKit, as the reason (the end of a
    sentence that begins with "HEPKit"): the page's manifest says which, and is read here.
    ``load_graphs`` sets it to ``"drawn"`` or to what happened to HEPKit instead; the cells that
    read it run again then. Elsewhere ``(None, None)``: pp_hj draws the graphs when it displays
    the table."""
    if not BROWSER:
        return None, None
    PAGE_GRAPHS.clear()
    PAGE_GRAPHS.update(await _page_graphs())
    return mo.state(PAGE_GRAPHS.get("without", "loading"))


class _NotOnThisPage(Exception):
    """HEPKit did not do what the page loads it for; the text ends the sentence "HEPKit ..."."""


def _reason(error: BaseException) -> str:
    """Why something failed, for a visitor: the kind of the error and the first sentence of its
    message, on one line. What an installer adds after that (its advice on package names, index
    URLs and the headers of a server) is for the author of a page."""
    text = " ".join(str(error).split())
    first = re.split(r"(?<=[.!?])\s+(?=[A-Z])", text, maxsplit=1)[0].rstrip(".")
    reason = f"{type(error).__name__}: {first}" if first else type(error).__name__
    return reason if len(reason) <= 240 else reason[:240] + "…"


def _megabytes(size) -> str:
    """A download's size as the page writes it, in whole megabytes, or '' when the manifest names none."""
    return f"{size / 1e6:.0f} MB" if isinstance(size, (int, float)) and size > 0 else ""


def _package() -> str:
    """What the page loads for its graphs, in words: the package and what a browser downloads."""
    return ", ".join(part for part in ("the `symbolica` package", _megabytes(PAGE_GRAPHS.get("bytes"))) if part)


def _hepkit_expected(state: str) -> bool:
    """Whether the page has HEPKit in its memory, or still expects it: it is loading, or its
    wheels were installed (also when it then did not draw)."""
    return state == "loading" or "download and install" in GRAPHS_LOADED.get("seconds", {})


def _heap_mib() -> float | None:
    """The WebAssembly memory of the page's Python in MiB (it only grows)."""
    try:
        import pyodide_js  # type: ignore[import-not-found]

        return pyodide_js._module.HEAP8.length / 2**20
    except Exception:
        return None


def _free_module_file(name: str) -> None:
    """Remove the file of a loaded WebAssembly module from the page's file system, which is the
    page's memory: the browser holds the module compiled, and nothing reads the file again
    (160 MiB for HEPKit's module; the tab's memory fell by that much when the browser next
    collected its garbage)."""
    import gc
    import os
    import sys

    try:
        os.remove(sys.modules[name].__file__)
    except (KeyError, AttributeError, TypeError, OSError):
        pass
    gc.collect()  # the downloaded wheels are garbage of the installer by now


async def _manifest() -> dict:
    """The page's manifest as it could be read (``_MANIFEST``). It is asked for once per visit,
    by the first cell that needs it, and never raises: a manifest that is missing, refused, late
    or not one is told to those who read it."""
    global _MANIFEST
    if _MANIFEST is not None:
        return _MANIFEST
    import json

    from pyodide.http import pyfetch  # type: ignore[import-not-found]

    try:
        response = await asyncio.wait_for(pyfetch(str(mo.notebook_location() / PAGE_MANIFEST), cache="no-cache"), MANIFEST_PATIENCE)
        text = await asyncio.wait_for(response.string(), MANIFEST_PATIENCE) if response.ok else None
    except TimeoutError:
        _MANIFEST = {"timeout": True}
        return _MANIFEST
    except Exception as error:  # noqa: BLE001 (a request that failed, whatever the browser calls it)
        _MANIFEST = {"error": _reason(error)}
        return _MANIFEST
    if text is None:
        _MANIFEST = {"status": response.status}
        return _MANIFEST
    try:
        page = json.loads(text)
        _MANIFEST = {"page": page} if isinstance(page, dict) else {"unreadable": True}
    except ValueError:
        _MANIFEST = {"unreadable": True}
    return _MANIFEST


async def _page_graphs() -> dict:
    """What the page's manifest says of the Feynman graphs (``PAGE_GRAPHS``). A manifest that is
    missing (HTTP 404) and one that could not be fetched or that the host refused are told
    apart: the first is a page that was not made by `just wasm-notebook`, the others may be
    there at the next visit."""
    read = await _manifest()
    unread = f"could not be loaded: the page's manifest (`{PAGE_MANIFEST}`), which says which release to load, "
    if read.get("timeout"):
        return {"without": unread + f"did not arrive within {MANIFEST_PATIENCE:.0f} s"}
    if "error" in read:
        return {"without": unread + f"could not be fetched ({read['error']})"}
    if "status" in read and read["status"] != 404:
        return {"without": unread + f"was refused by the page's host (HTTP {read['status']})"}
    if "status" in read:
        return {
            "without": f"is not named by this page: it has no manifest (`{PAGE_MANIFEST}`: HTTP {read['status']}), which "
            "`just wasm-notebook` writes and which says which release to load"
        }
    try:
        graphs = read["page"]["graphs"]
        if not graphs:
            return {"without": "was left out when this page was exported (`just wasm-notebook --no-graphs`)"}
        return {"install": [str(requirement) for requirement in graphs["install"]], "from": graphs.get("from"), "bytes": graphs.get("bytes")}
    except (KeyError, TypeError, AttributeError):
        return {
            "without": f"is not named by this page: its manifest (`{PAGE_MANIFEST}`) does not say which release to load, as "
            "one that `just wasm-notebook` writes does"
        }


async def load_graphs(catalogue, set_graphs) -> None:
    """In the browser: install HEPKit into the page's Python, draw the graphs of ``catalogue``
    and tell the cells that wait for it (``set_graphs`` of ``graphs_state``). Nothing can go
    wrong for the page: a failure is told the same way, as what happened to HEPKit. On a page
    that loads no HEPKit, and elsewhere, this does nothing."""
    if set_graphs is None:
        return
    if GRAPHS_LOADED.get("outcome") == "drawn" and _all_drawn(catalogue):
        # this cell ran again (on an editable page, after an edit of a cell it depends on):
        # HEPKit is loaded and the graphs are drawn, and what that took is what it took
        set_graphs("drawn")
        return
    GRAPHS_LOADED.clear()
    if "install" not in PAGE_GRAPHS:
        # the state has said why since the page opened
        GRAPHS_LOADED["failure"] = PAGE_GRAPHS.get("without", "is not named by this page")
        return
    seconds = GRAPHS_LOADED.setdefault("seconds", {})
    GRAPHS_LOADED["heap before [MiB]"] = _heap_mib()
    began = step = time.perf_counter()
    doing = "its download failed"

    def done(name: str, then: str) -> None:
        nonlocal step, doing
        seconds[name], step, doing = time.perf_counter() - step, time.perf_counter(), then

    try:
        import micropip  # type: ignore[import-not-found]

        requirements = PAGE_GRAPHS["install"]
        # without their further requirements: widgets for HEPKit's interactive displays, a
        # dozen packages that a still picture does not need
        await asyncio.wait_for(micropip.install(requirements, deps=False), HEPKIT_PATIENCE)
        done("download and install", "its WebAssembly module did not load")
        from importlib.metadata import version

        from symbolica.community import hepkit  # noqa: F401 (the module, 168 MB of WebAssembly)

        done("import", "it failed to draw")
        catalogue.draw_graphs()
        done("draw", "")
        _free_module_file("symbolica.core")
        drawn, theirs = _hepkit_drawn(catalogue)
        GRAPHS_LOADED.update(drawn=drawn, packages={name.split("==")[0]: version(name.split("==")[0]) for name in requirements})
        if drawn < theirs:
            raise _NotOnThisPage(f"{INCOMPLETE}{drawn} of its {theirs} graphs")
        outcome = "drawn"
    except _NotOnThisPage as told:
        outcome = GRAPHS_LOADED["failure"] = str(told)
    except TimeoutError:
        outcome = GRAPHS_LOADED["failure"] = f"did not arrive within {HEPKIT_PATIENCE:.0f} s, and the page stopped waiting for it"
    except Exception as error:  # noqa: BLE001 (whatever it is, the page goes on without graphs)
        outcome = GRAPHS_LOADED["failure"] = f"could not be loaded: {doing} ({_reason(error)})"
    GRAPHS_LOADED["seconds in all"] = time.perf_counter() - began
    GRAPHS_LOADED["heap after [MiB]"] = _heap_mib()
    GRAPHS_LOADED["outcome"] = outcome
    set_graphs(outcome)


def _hepkit_drawn(catalogue) -> tuple[int, int]:
    """How many of HEPKit's graphs of ``catalogue`` are drawn, and how many there are (the
    others, the effective vertices, are pp_hj's own drawings)."""
    theirs = [amplitude for amplitude in catalogue if amplitude.dot is not None]
    return sum(amplitude.graph() is not None for amplitude in theirs), len(theirs)


def _all_drawn(catalogue) -> bool:
    """Whether every graph of ``catalogue`` that HEPKit draws is drawn (it draws them now if
    it is loaded)."""
    catalogue.draw_graphs()
    drawn, theirs = _hepkit_drawn(catalogue)
    return drawn == theirs


def _graphs_note(state: str):
    """What the page says under the catalogue about its graphs."""
    if state == "loading":
        return mo.md(
            f"<small>**The Feynman graphs come last.** HEPKit draws them in your browser: {_package()}, which the "
            f"page loads when everything else is there. {SECOND_SYMBOLICA} A click on a button waits until the "
            f"graphs are drawn, at most {HEPKIT_PATIENCE:.0f} s for a download that does not come.</small>"
        )
    if state == "drawn":
        packages = ", ".join(f"{name} {version}" for name, version in GRAPHS_LOADED.get("packages", {}).items())
        size = _megabytes(PAGE_GRAPHS.get("bytes"))
        took = GRAPHS_LOADED.get("seconds in all")
        cost = f" That took {took:.0f} s on this visit." if took is not None else ""
        return mo.md(
            f"<small>**The Feynman graphs were drawn in your browser** by HEPKit ({packages}), which the page loaded "
            f"last{': ' + size if size else ''}.{cost} {SECOND_SYMBOLICA}</small>"
        )
    if state.startswith(INCOMPLETE):
        return mo.callout(
            mo.md(
                f"**Feynman graphs are missing.** HEPKit, which draws them ({_package()}), {state}; the table shows "
                f"the graphs there are. {SECOND_SYMBOLICA} Everything else on this page works without the graphs."
            ),
            kind="warn",
        )
    return mo.callout(
        mo.md(
            f"**Without Feynman graphs.** HEPKit, which draws them ({_package()}), {state}. Everything else on this "
            "page works without it."
        ),
        kind="warn",
    )


# --- the compiled evaluators between visits ----------------------------------------------
#
# pp_hj keeps what it compiles in its evaluator cache, a directory: the coefficient functions of
# a subprocess and the projection of the electroweak engine, and the exact data of a transport
# kernel that it builds for a point off the nodes. Natively the directory is on disk.
# In the browser it lies in the page's memory, so the page keeps it in the browser's storage
# (IndexedDB, through Emscripten's IDBFS): `restore_evaluators` mounts the directory there and
# fills it from the storage before any cell computes, and `keep_evaluators` writes it back after
# the cells of a button. pp_hj knows nothing of this. It finds its files, uses one only if its
# digest matches and it reproduces the values recorded with it, and words its sentences by
# PP_HJ_EVALUATOR_CACHE_KEPT, which the page sets while the storage works.
#
# Only this mount. `FS.syncfs` exchanges every IDBFS mount of the page's Python with the storage,
# and marimo has one of its own: its working directory, /marimo, which it fills when the page
# starts and where an edit-mode page saves its notebook from a second worker. The page calls the
# exchange of its own mount, so that nothing of marimo's is read again or written. (marimo
# itself writes every mount back after an operation of its file panel, which an edit-mode page
# has: this directory too, as `keep_evaluators` would, and the next write here finds it done.)
#
# Stale files. A page built from another revision of pp_hj compiles its own files (the cache
# keys cover what a file depends on) and leaves the others. pp_hj sets a file's modification
# time when it loads it, IDBFS keeps the times, and the page writes the directory back after
# every click that compiled or loaded something: a file's time in the storage is that of the
# last visit that used it. When the page fills the directory it removes the files that no visit
# used for `KEPT_FOR`, and writes that back at once.
#
# Failures. None stops the page: the directory is then what it was before, a part of the page's
# memory. A storage that cannot be read (no IndexedDB, access refused, no answer in time) leaves
# the page compiling at every visit, and a write that fails leaves what the visit compiled
# unkept. The page says either in one sentence where it speaks of costs (`_first_clicks`,
# `node_cost`, `scan_cost`), and pp_hj's sentences say "once per visit of the page" meanwhile.

# pp_hj's variables: the directory of its evaluator cache, and the one by which a page says that
# it keeps that directory between visits (pp_hj then words a compilation "once in this browser").
EVALUATOR_CACHE_VARIABLE = "PP_HJ_EVALUATOR_CACHE"
KEPT_VARIABLE = "PP_HJ_EVALUATOR_CACHE_KEPT"
# How long a file stays in the storage after the last visit that used it, in seconds: 30 days,
# the age at which pp_hj itself removes the files of its projection that it no longer loads
# (STALE_EVALUATOR_AGE in crates/pp_hj/src/ew/projection.rs).
KEPT_FOR = 30 * 24 * 3600.0
# How long the page waits for the browser's storage each time it fills the directory or writes
# it back, in seconds (either took 0.1 s for 32 MB when we measured it). The page's Python does
# one thing at a time: a storage that never answers must not hold the page for ever.
STORAGE_PATIENCE = 20.0
# How pp_hj's file names begin for the two things the notes under the buttons speak of: the
# two-loop coefficient functions of g g → H g, and the projection of the electroweak engine;
# and for a transport kernel, which a point off the nodes builds (the notice under the title
# says "compiled and built" when one is among the files it counts).
GG_TWO_LOOP, PROJECTION, KERNEL = "qcd-gghg-2l-", "projection-", "transport-kernel-"
# What the page did with the storage at this visit, for the page test: the directory, how it was
# filled (seconds, files, bytes, or the error), the stale files that were removed, and every
# write (seconds, files, bytes, or the error).
EVALUATORS: dict = {}


class Kept(NamedTuple):
    """What the page says of its compiled evaluators and the browser's storage."""

    # why this browser keeps nothing, the end of a sentence ('' while the storage works)
    refused: str = ""
    # what the storage held when the page opened, the stale files apart: files, bytes, and
    # whether the two things the notes under the buttons speak of were among them
    files: int = 0
    size: int = 0
    coefficients: bool = False
    projection: bool = False
    # the files and bytes the storage holds since the last write of this visit (None: no write yet)
    written: tuple[int, int] | None = None
    # why the last write failed ('' when it did not)
    failed: str = ""
    # whether a transport kernel is among the files the storage holds, as of the last exchange
    kernel: bool = False

    @property
    def works(self) -> bool:
        """Whether what the page compiles now is kept for a later visit, as far as the page knows."""
        return not self.refused and not self.failed


class Evaluators:
    """pp_hj's evaluator cache directory on the page and its copy in the browser's storage: what
    ``restore_evaluators`` returns, and what the cells that compute wait for."""

    def __init__(self, directory: str | None):
        self.directory = directory
        self.mount = None  # the directory's mount on the storage (None: the storage is not used)
        self.holds: dict = {}  # the files the storage holds, as of the last exchange with it
        self.kept = Kept()  # what the page says of it now
        self.tell = None  # tells the cells that say it (the setter of the marimo state)


class _StorageError(Exception):
    """The browser's storage answered with an error; the text is the browser's."""


# The evaluators of this visit: the directory is mounted and filled once (a second fill would
# remove from the page what was compiled since and is not written back yet).
_RESTORED: Evaluators | None = None


def _cache_directory() -> str | None:
    """The directory the page keeps: pp_hj's evaluator cache. The page names it to pp_hj
    (`PP_HJ_EVALUATOR_CACHE`), so that both mean the same directory: the one pp_hj takes by
    itself in Pyodide, ~/.cache/pp_hj. A value that is already set is taken as it is; one that
    switches the cache off (`off`, `0`, nothing) leaves nothing to keep (None)."""
    value = os.environ.setdefault(EVALUATOR_CACHE_VARIABLE, os.path.join(os.path.expanduser("~"), ".cache", "pp_hj"))
    return None if value in ("", "off", "0") else value


def _files(directory: str) -> dict[str, tuple[int, float]]:
    """The files of a directory: their bytes and the time of their last modification, by name."""
    found = {}
    with os.scandir(directory) as entries:
        for entry in entries:
            if entry.is_file(follow_symlinks=False):
                status = entry.stat(follow_symlinks=False)
                found[entry.name] = (status.st_size, status.st_mtime)
    return found


def _has_kernel(files: dict[str, tuple[int, float]]) -> bool:
    """Whether a transport kernel is among the files."""
    return any(name.startswith(KERNEL) for name in files)


def _stale(files: dict[str, tuple[int, float]], now: float) -> list[str]:
    """The files that no visit has used for ``KEPT_FOR``: pp_hj sets a file's time when it
    loads it, and the storage has the time of the last visit that did."""
    return sorted(name for name, (_, modified) in files.items() if now - modified > KEPT_FOR)


def _mount(directory: str):
    """Mount a directory of the page's Python on the browser's storage (Emscripten's IDBFS; the
    database of IndexedDB is named after the directory) and return the mount. The directory is
    empty then, until it is filled."""
    import js  # type: ignore[import-not-found]
    import pyodide_js  # type: ignore[import-not-found]

    os.makedirs(directory, exist_ok=True)
    return pyodide_js.FS.mount(pyodide_js.FS.filesystems.IDBFS, js.Object.new(), directory).mount


async def _exchange(mount, fill: bool) -> None:
    """Make the mounted directory the copy of what the browser's storage holds of it (``fill``),
    or the storage the copy of the directory. This is the exchange of this one mount:
    ``FS.syncfs`` would do the same for every IDBFS mount of the page, marimo's own among them.
    Raises ``_StorageError`` with the browser's words, or ``TimeoutError``."""
    import js  # type: ignore[import-not-found]
    from pyodide import ffi  # type: ignore[import-not-found]

    def start(resolve, _reject) -> None:
        try:
            mount.type.syncfs(mount, fill, resolve)  # IDBFS answers with nothing, or with its error
        except Exception as error:  # noqa: BLE001 (a mount that is gone: an answer like any other)
            resolve(str(error))

    answer = await asyncio.wait_for(js.Promise.new(ffi.create_once_callable(start)), STORAGE_PATIENCE)
    if answer is not None and answer is not getattr(ffi, "jsnull", None):
        raise _StorageError(str(answer))


def _storage_reason(error: BaseException) -> str:
    """Why the browser's storage did not do what the page asked, on one line of bounded length:
    the browser's own words where it gave some (the name of its error and its message, such as
    `QuotaExceededError: The quota has been exceeded`)."""
    if isinstance(error, TimeoutError):
        return f"no answer within {STORAGE_PATIENCE:.0f} s"
    own = isinstance(error, _StorageError) or type(error).__name__ == "JsException"
    text = " ".join((str(error).splitlines() or [""])[0].split()).rstrip(".")
    reason = text if own and text else _reason(error)
    return reason if len(reason) <= 160 else reason[:160] + "…"


def _say(evaluators: Evaluators, kept: Kept) -> None:
    """Make ``kept`` what the page says: pp_hj words a compilation "once in this browser" while
    the storage works, and the cells that speak of it are told when something changed."""
    if kept.works:
        os.environ[KEPT_VARIABLE] = "1"
    else:
        os.environ.pop(KEPT_VARIABLE, None)
    if kept != evaluators.kept:
        evaluators.kept = kept
        if evaluators.tell is not None:
            evaluators.tell(kept)


async def _write(evaluators: Evaluators, files: dict[str, tuple[int, float]]) -> None:
    """Write the directory, which holds ``files``, back to the storage, and say what became of it."""
    began = time.perf_counter()
    size = sum(size for size, _ in files.values())
    try:
        await _exchange(evaluators.mount, False)
        evaluators.holds, failed = dict(files), ""
    except Exception as error:  # noqa: BLE001 (whatever it is, the page goes on with what it has in memory)
        failed = _storage_reason(error)
    EVALUATORS["writes"].append({"seconds": time.perf_counter() - began, "files": len(files), "bytes": size, "error": failed or None})
    kept = evaluators.kept
    if failed:
        _say(evaluators, kept._replace(failed=failed))
    else:
        _say(evaluators, kept._replace(written=(len(files), size), failed="", kernel=_has_kernel(files)))


async def _restore() -> Evaluators:
    """Mount pp_hj's evaluator cache directory on the browser's storage, fill it from there and
    remove the stale files. Whatever fails, the directory is usable afterwards."""
    EVALUATORS.clear()
    directory = _cache_directory()
    evaluators = Evaluators(directory)
    EVALUATORS.update(directory=directory, removed=[], writes=[])
    if directory is None:
        _say(evaluators, Kept(refused=f"pp_hj's evaluator cache is switched off on this page (`{EVALUATOR_CACHE_VARIABLE}`)"))
        return evaluators
    began = time.perf_counter()
    try:
        mount = _mount(directory)
        await _exchange(mount, True)
        files = _files(directory)
    except Exception as error:  # noqa: BLE001 (whatever it is, the page goes on without the storage)
        reason = _storage_reason(error)
        EVALUATORS["fill"] = {"seconds": time.perf_counter() - began, "error": reason}
        _say(evaluators, Kept(refused=f"its storage for this site (IndexedDB) could not be read ({reason})"))
        return evaluators
    size = sum(size for size, _ in files.values())
    EVALUATORS["fill"] = {"seconds": time.perf_counter() - began, "files": len(files), "bytes": size, "error": None}
    evaluators.mount, evaluators.holds = mount, dict(files)
    stale = _stale(files, time.time())
    try:
        for name in stale:
            os.remove(os.path.join(directory, name))
            del files[name]
            EVALUATORS["removed"].append(name)
    except OSError:
        pass  # it stays, and is looked at again at the next visit
    _say(
        evaluators,
        Kept(
            files=len(files),
            size=sum(size for size, _ in files.values()),
            coefficients=any(name.startswith(GG_TWO_LOOP) for name in files),
            projection=any(name.startswith(PROJECTION) for name in files),
            kernel=_has_kernel(files),
        ),
    )
    if files != evaluators.holds:
        await _write(evaluators, files)  # the stale files leave the storage at this visit
    return evaluators


async def restore_evaluators():
    """``(evaluators, kept)``. In the browser: pp_hj's evaluator cache directory, mounted on the
    browser's storage and filled with what earlier visits compiled (``evaluators``, which the
    cells that compute wait for and ``keep_evaluators`` writes back), and what the page says of
    it, a marimo state: the cells that read ``kept`` run again when a write changed it. The
    page's manifest is read on the way (``_manifest``). Nothing
    can go wrong for the page: a storage that cannot be used is told the same way, and the page
    then compiles at every visit. Elsewhere ``(None, None)``: the cache is on disk."""
    global _RESTORED
    if not BROWSER:
        return None, None
    # this is the page's first cell: what the page is (its manifest names the mode it was
    # exported in) is read here too, for the title, which waits for this cell
    await _manifest()
    if _RESTORED is None:
        _RESTORED = await _restore()
    kept, _RESTORED.tell = mo.state(_RESTORED.kept)
    return _RESTORED, kept


async def keep_evaluators(evaluators, after=None) -> None:
    """In the browser: write the evaluator cache directory back to the browser's storage, if a
    file of it changed since the last exchange (pp_hj compiled one, or loaded one and so set
    its time), and tell the cells that speak of it what became of the write. ``after``: a
    result of the cells whose compilations are meant; naming it makes this cell run after
    them. Without a storage that works, and elsewhere, this does nothing."""
    if evaluators is None or evaluators.mount is None:
        return
    try:
        files = _files(evaluators.directory)
    except OSError:
        return
    if files != evaluators.holds:
        await _write(evaluators, files)


_MEASURED = (
    "the progress bar names it and says what it took when we measured it in Chromium (another browser or a slower "
    "machine can take several times as long), and the page cannot update until it is built"
)


def _unkept(kept: Kept) -> str:
    """The sentence of a write that failed."""
    return (
        f"**A write to the browser's storage failed** ({kept.failed}), so a later visit may compile again some of "
        "what this visit compiled."
    )


def _first_clicks(kept: Kept | None) -> str:
    """What the notice under the title says of the first click of each kind: what it builds,
    and whether this browser keeps it for a later visit (None: a page that keeps nothing)."""
    per_visit = f"The first click of each kind builds something once per visit of this page: {_MEASURED}."
    if kept is None:
        return per_visit
    if kept.refused:
        return f"{per_visit} **This browser does not keep what the page compiles**, so every visit compiles again: {kept.refused}."
    files, size = kept.written or (kept.files, kept.size)
    stored = f"{files} file{'' if files == 1 else 's'}, {_megabytes(size) if size >= 500_000 else 'less than 1 MB'}"
    where = "in its storage for this site (IndexedDB; clearing the site's data in the browser removes it)"
    # a transport kernel among the files: a point off the nodes built it (OFF_THE_NODES)
    made = "compiled and built" if kept.kernel else "compiled"
    if kept.files:
        found = (
            f"**This browser has kept what an earlier visit {made}** ({stored}), {where}. The first click of each kind "
            "reads it, in a second or two, instead of compiling it"
            + (", and a point off the grid's nodes reads the transport kernel instead of building it" if kept.kernel else "")
            + "; what is not among it, or was compiled by another "
            f"version of pp_hj, is built once: {_MEASURED}."
        )
        return f"{found} {_unkept(kept)}" if kept.failed else found
    first = f"The first click of each kind builds something once in this browser: {_MEASURED}."
    if kept.written and kept.written[0]:
        said = f"{first} **This browser has kept what this visit {made}** ({stored}), {where}: a later visit reads it instead of compiling."
        return f"{said} {_unkept(kept)}" if kept.failed else said
    if kept.failed:
        return f"{per_visit} {_unkept(kept)}"
    return f"{first} The page keeps what it compiles in this browser, {where}: a later visit reads it instead of compiling."


# What the two long cells cost in memory, as the notes under their buttons say it: on a page that
# has HEPKit in its memory (True) and on one that has not (False: exported with --no-graphs, or
# HEPKit could not be had). Measured in Chromium with `just wasm-notebook-test` (DOCUMENTATION.md,
# "Measurements"): the WebAssembly memory of the page after the first click for g g → H g, the
# browser tab as a whole then, the WebAssembly memory with which the page opens and a quark
# channel leaves it, and after the scan when that is pressed first. Then the same at a visit
# that reads what an earlier visit kept (DOCUMENTATION.md, "Keeping the compiled evaluators"):
# the WebAssembly memory after the first click for g g → H g (the lower figure when it is
# pressed first, the higher after the scan), the browser tab as a whole at most during such a
# visit, and the WebAssembly memory after the scan when that is pressed first (`read`, `read
# tab`, `scan read`). The page test compares `nodes`, `opened` and `read` with what it sees.
COSTS = {
    True: {
        "nodes": "1.4 GiB", "tab": "2.1 to 2.5 GiB", "opened": "0.5 GiB", "scan": "0.6 GiB",
        "read": "0.6 to 0.7 GiB", "read tab": "1.7 to 2.1 GiB", "scan read": "0.5 GiB",
    },
    False: {
        "nodes": "1.3 GiB", "tab": "1.7 to 1.8 GiB", "opened": "0.3 GiB", "scan": "0.4 GiB",
        "read": "0.4 to 0.5 GiB", "read tab": "1.1 to 1.2 GiB", "scan read": "0.4 GiB",
    },
}  # fmt: skip
# What the browser tab as a whole took on an editable page instead (`just wasm-notebook`'s default;
# the figures above are those of a run-mode page): marimo's editor starts a second worker with a
# Python of its own, which saves the notebook, and the tab holds that besides. The WebAssembly
# memory of the page's own Python is the same in both modes. Measured as above, on the
# self-contained page with HEPKit and on the page without it.
EDITOR_COSTS = {
    True: {"tab": "2.4 to 2.6 GiB", "read tab": "2.0 to 2.2 GiB"},
    False: {"tab": "about 2.1 GiB", "read tab": "1.4 to 1.5 GiB"},
}


def _costs(graphs) -> dict:
    """The figures of ``COSTS`` for this page as it is now, with those of ``EDITOR_COSTS`` on
    an editable page."""
    hepkit = _hepkit_expected(graphs())
    return {**COSTS[hepkit], **(EDITOR_COSTS[hepkit] if _page_mode() == "edit" else {})}


def node_cost(graphs=None, kept=None):
    """In the browser: what a click on the button of the two nodes costs, under the button
    (``graphs``: the state of ``graphs_state``; the memory depends on whether HEPKit is
    loaded. ``kept``: the state of ``restore_evaluators``; a visit that finds the coefficient
    functions of g g → H g in the browser's storage reads them). Elsewhere None."""
    if not BROWSER:
        return None
    cost = _costs(graphs)
    state = kept() if kept is not None else None
    once = "once in this browser" if state is not None and state.works else "once per visit"
    compiled = (
        f"The compilation for g g → H g brings the WebAssembly memory of the page to {cost['nodes']} for as long as the "
        f"page is open (the browser tab as a whole took {cost['tab']} in Chromium); the quark channels alone leave it "
        f"at {cost['opened']}."
    )
    if state is not None and not state.refused and state.coefficients:
        said = (
            "This browser kept the compiled two-loop coefficient functions of g g → H g from an earlier visit, and the "
            "page reads them in about half a second instead of compiling them for 30 to 50 s (after an update of the "
            "page it may compile them once more). A click then takes 7 to 11 s, and the WebAssembly memory of the page "
            f"is {cost['read']} (the browser tab as a whole took {cost['read tab']} at most in Chromium) instead of "
            f"{cost['nodes']}. A quark channel that no earlier visit evaluated compiles its own in about a second, {once}."
        )
    else:
        said = (
            f"7 to 11 s, and {once} and subprocess the compilation of its two-loop coefficient functions before that: "
            "30 to 50 s for g g → H g, about a second for q q̄ → H g and q g → H q. "
        )
        if state is None or state.failed:
            said += compiled
        elif state.refused:
            said += f"This browser does not keep them: every visit compiles. {compiled}"
        else:
            said += f"The page keeps them in this browser, and a later visit reads them in about half a second. {compiled}"
    if state is not None and state.failed:
        said += f" {_unkept(state)}"
    return mo.md(f"<small>**What a click costs.** {said} The button runs its cells when a control has changed.</small>")


def scan_cost(graphs=None, kept=None):
    """In the browser: what a click on the button of the W and Z scan costs, under the button
    (the memory is that of a page on which nothing else was pressed: it never shrinks, so
    after the first button the page is beyond it; ``kept``: the state of
    ``restore_evaluators``). Elsewhere None."""
    if not BROWSER:
        return None
    state = kept() if kept is not None else None
    once = "once in this browser" if state is not None and state.works else "once per visit"
    first = f"Pressed first, the scan brings the WebAssembly memory of the page to {_costs(graphs)['scan']}."
    if state is not None and not state.refused and state.projection:
        said = (
            "20 to 33 s for the 26 two-loop evaluations, with a live bar, and 1 to 2 s before that, in which the "
            "electroweak engine is built: this browser kept its compiled projection onto the form factors from an "
            "earlier visit, and the page reads it instead of compiling it for 11 to 18 s (after an update of the page "
            "it may compile it once more)."
        )
        first = f"Pressed first, the scan leaves the WebAssembly memory of the page at {_costs(graphs)['scan read']}."
    else:
        said = (
            f"20 to 33 s for the 26 two-loop evaluations, with a live bar, and {once} 11 to 18 s before that, in which "
            "the electroweak engine is built and its projection onto the form factors compiled."
        )
        if state is not None and state.refused:
            said += " This browser does not keep the projection: every visit compiles it."
        elif state is not None and not state.failed:
            said += " The page keeps the projection in this browser, and a later visit builds the engine in 1 to 2 s."
    if state is not None and state.failed:
        said += f" {_unkept(state)}"
    return mo.md(f"<small>**What a click costs.** {said} {first}</small>")


PIECES = {
    "ytqcd": "2Re(ytqcd top*)",
    "ytmt": "2Re(ytmt top*)",
    "ytmb": "2Re(ytmb top*)",
    "ybqcd": "2Re(ybqcd bottom*)",
    "ybmb": "2Re(ybmb bottom*)",
    "ybmt": "2Re(ybmt bottom*)",
    "all six": "2Re(qcd2l qcd1l*)",
}


def node_controls():
    """The controls of the grid-node cell, one element whose value is a dict: ``channel`` (the
    subprocess), ``pieces`` (as terms), ``output``, ``target``. In the browser they are a form:
    its value is None until its button is pressed, then what the controls said at that moment."""
    controls = mo.md(
        '<div style="display:flex;flex-wrap:wrap;gap:0.5rem 1.5rem;align-items:center">'
        "{channel}{pieces}{output}{target}</div>"
    ).batch(
        channel=mo.ui.dropdown({label: name for name, label in CHANNELS.items()}, value="g g → H g", label="subprocess"),
        pieces=mo.ui.multiselect(PIECES, value=["ytqcd", "ybqcd", "all six"], label="two-loop pieces"),
        output=mo.ui.dropdown(
            ["orders:0,0", "laurent:-2", "laurent:-1", "laurent:0", "remainder"], value="orders:0,0", label="output"
        ),
        target=mo.ui.dropdown({"10⁻⁵": 1e-5, "10⁻⁸": 1e-8, "10⁻¹⁰": 1e-10}, value="10⁻⁵", label="precision target"),
    )
    if BROWSER:
        return controls.form(submit_button_label="Evaluate at the two nodes", bordered=False)
    return controls


def node_choices(controls, evaluators=None):
    """What the node controls say: ``(subprocess, terms, output, target)``. In the browser the
    cell that asks stops here until the form's button is pressed (``mo.stop``), and with it
    the cells that use these values. ``evaluators`` (of ``restore_evaluators``) is only named:
    the cell, and so the cells that compute with its values, then run after pp_hj's evaluator
    cache is back from the browser's storage."""
    values = controls.value
    mo.stop(values is None)
    return values["channel"], values["pieces"], values["output"], values["target"]


# In the browser: what a visitor who changes the points of the node cell should know (pp_hj's
# display says the same while the kernel is built, with the range of pp_hj::setup). The page
# keeps the kernel with the compiled evaluators: a later visit in a browser that keeps them reads it.
OFF_THE_NODES = (
    "A point that is not a node is transported from one: the first such point builds the two-loop transport "
    "kernel (60 to 90 s, whatever calculator asks for it), and a later one costs its transport only. A browser that "
    "keeps what this page compiles keeps the kernel too, and a later visit reads it in a fraction of a second instead "
    "of building it; without that storage every visit builds it once. Leave the code alone while the kernel is built: "
    "an edit made then stops the editor from running cells until the page is reloaded (what the page compiled stays "
    "in the browser)."
)


def node_section(controls):
    """The section text and the controls (in the browser what a click costs follows in a cell
    of its own, ``node_cost``: it depends on the graphs, and the controls must not be made anew
    when the graphs arrive)."""
    modes = (
        "the output modes: the plugin's ε orders, one Laurent coefficient of the squared terms, or the "
        "Catani-subtracted finite remainder."
    )
    if not BROWSER:
        return mo.vstack(
            [
                mo.md(
                    "## At two nodes of the QCD grid\n\nThe master integrals of a node are read from the grid "
                    f"(the shipped subset holds these two), not transported. Each control drives the next cell only; {modes}"
                ),
                controls,
            ]
        )
    return mo.vstack(
        [
            mo.md(
                "## At two nodes of the QCD grid\n\nThe master integrals of a node are stored, not transported; "
                "the wheel of this page holds 44 nodes, these two among them. The controls drive the next two "
                f"cells, which run when the button is pressed; {modes} {OFF_THE_NODES}"
            ),
            controls,
        ]
    )


def start_button(label: str):
    """In the browser: the button a cell that computes for long waits for. Elsewhere None: the
    cell runs with the notebook."""
    return mo.ui.run_button(label=label) if BROWSER else None


def once_started(button, value, evaluators=None):
    """``value``. In the browser the cell that asks stops here (``mo.stop``) unless ``button``
    was just pressed, and with it the cells that use the value. ``evaluators``: as for
    ``node_choices``."""
    mo.stop(button is not None and not button.value)
    return value


def full_grid() -> bool:
    """Whether the grid with the full two-loop QCD banks is installed (pp_hj.grids.status():
    the official grid, or an enhanced one made from it, whose quick checks pass)."""
    import pp_hj

    try:
        status = pp_hj.grids.status()
    except pp_hj.PpHjError:
        return False
    banks = {b["path"]: b["records"] for b in status["banks"] if b["layer"] == "base"}
    full = all(banks.get(f"qcd/qcd-2l-{mass}.pphj", 0) >= 41_800 for mass in ("top", "bottom"))
    return status["kind"] in ("official", "enhanced") and status.ok and full


def between_section():
    return mo.md(
        "## Between the nodes\n\nOff the nodes the master integrals are transported from the nearest node: "
        "about a second per two-loop transport with the grid installed."
    )


def missing_grid():
    if BROWSER:
        return mo.vstack(
            [
                between_section(),
                mo.callout(
                    mo.md(
                        "**This page runs without a grid**, so the scan of the next cell is left out: from the 44 "
                        "nodes inside the wheel each of its points would take minutes."
                    ),
                    kind="info",
                ),
            ]
        )
    return mo.vstack(
        [
            between_section(),
            mo.callout(
                mo.md(
                    "**The grid is not installed**, so the scan is skipped (from the shipped subset it would "
                    "take minutes per point). Install it once with `pp_hj.grids.fetch()` in a cell (or "
                    "`pp_hj grids fetch` in a terminal; 1.64 GB download, 3.9 GB on disk), then restart; "
                    "`pp_hj.grids.status()` shows what is installed."
                ),
                kind="warn",
            ),
        ]
    )


def electroweak_section(start=None):
    """The section text; with the button of the scan (``start_button``: in the browser) also
    the button (what a click costs follows in a cell of its own, ``scan_cost``)."""
    text = mo.md(
        "## Mixed QCD–electroweak, g g → H g\n\nThe two-loop light-quark amplitude with W and Z bosons, "
        "interfered with HEFT, against the scattering angle."
    )
    if start is None:
        return text
    return mo.vstack([text, start])


def ggh_section():
    return mo.md(
        "## Higgs production, g g → H\n\nHEFT and the electroweak pieces; their constants hold at the "
        "electroweak reference masses (MH = 125.09 GeV, MT = 173 GeV)."
    )


# --- figures -----------------------------------------------------------------------------


def _scan_rows(scan: dict) -> list[dict]:
    rows = []
    for channel, out in scan.items():
        for term, one, piece in (
            ("2Re(qcd2lt top*)", "|top|^2", "top Yukawa"),
            ("2Re(qcd2lb bottom*)", "|bottom|^2", "bottom Yukawa"),
        ):
            values, relative, norm = out["values"][term], out["relative_errors"][term], out["values"][one]
            for i, root in enumerate(np.sqrt(out.s)):
                if math.isfinite(values[i]) and norm[i] != 0.0:
                    rows.append(
                        {
                            "channel": CHANNELS.get(channel, channel),
                            "piece": piece,
                            "sqrt_s": float(root),
                            "ratio": float(values[i] / norm[i]),
                            "relative_error": float(max(relative[i], 1e-18)),
                        }
                    )
    return rows


def _stroke_legend():
    return alt.Legend(symbolType="stroke", symbolStrokeWidth=2.5, symbolSize=260)


def scan_chart(scan: dict, target: float) -> mo.Html:
    """Each Yukawa coupling's two loops over its one loop against sqrt(s), one column per
    channel, and the relative error estimates under the precision target, on shared axes."""
    return _on_both_grounds(lambda ink: _scan_figure(scan, target, ink))


def _scan_figure(scan: dict, target: float, ink: Ink):
    """The chart of ``scan_chart``, with the note in its plot in the ink of one ground."""
    rows = _scan_rows(scan)
    worst = max((r["relative_error"] for r in rows), default=1e-12)
    error_domain = [10.0 ** math.floor(math.log10(min(r["relative_error"] for r in rows) / 3)), target * 10] if rows else [1e-14, target * 10]
    ratios = [r["ratio"] for r in rows] or [0.0]
    pad = 0.08 * (max(ratios) - min(ratios) or 1.0)
    ratio_domain = [min(ratios) - pad, max(ratios) + pad]
    colour = alt.Color(
        "piece:N", scale=alt.Scale(domain=["top Yukawa", "bottom Yukawa"], range=[TOP, BOTTOM]), title=None, legend=_stroke_legend()
    )
    tooltip = [
        alt.Tooltip("channel:N"),
        alt.Tooltip("piece:N"),
        alt.Tooltip("sqrt_s:Q", title="√s [GeV]", format=".1f"),
        alt.Tooltip("ratio:Q", title="two loops / one loop", format=".6f"),
        alt.Tooltip("relative_error:Q", title="relative error", format=".1e"),
    ]
    columns = []
    for k, channel in enumerate(CHANNELS.values()):
        data = alt.Data(values=[r for r in rows if r["channel"] == channel])
        first = k == 0
        x_top = alt.X(
            "sqrt_s:Q",
            scale=alt.Scale(type="log", domain=[280, 3200]),
            axis=alt.Axis(values=[300, 500, 1000, 2000, 3000], format="d", labels=False, title=None, grid=False),
        )
        x_bottom = alt.X(
            "sqrt_s:Q",
            scale=alt.Scale(type="log", domain=[280, 3200]),
            axis=alt.Axis(values=[300, 500, 1000, 2000, 3000], format="d", title="√s [GeV]", grid=False),
        )
        base = alt.Chart(data).encode(color=colour)
        values = (
            base.mark_line().encode(
                x=x_top,
                y=alt.Y("ratio:Q", scale=alt.Scale(domain=ratio_domain), title="two loops / one loop" if first else None),
            )
            + base.mark_point().encode(x=x_top, y="ratio:Q", tooltip=tooltip)
        ).properties(width=190, height=170, title=channel)
        rule = alt.Chart(alt.Data(values=[{"target": target, "label": f"target {target:.0e}"}]))
        errors = (
            base.mark_line(strokeWidth=1.5).encode(
                x=x_bottom,
                y=alt.Y(
                    "relative_error:Q",
                    scale=alt.Scale(type="log", domain=error_domain),
                    axis=alt.Axis(format=".0e", tickCount=4, title="relative error" if first else None),
                ),
            )
            + base.mark_point(size=20).encode(x=x_bottom, y="relative_error:Q", tooltip=tooltip)
            + rule.mark_rule(color=ink.faint, strokeWidth=1, strokeDash=[4, 3]).encode(y="target:Q")
            + rule.mark_text(align="right", baseline="bottom", dx=-2, dy=-2, color=ink.faint, fontSize=10.5).encode(
                y="target:Q", x=alt.value(190), text="label:N"
            )
        ).properties(width=190, height=90)
        columns.append(alt.vconcat(values, errors, spacing=4))
    seconds = sum(out.seconds or 0.0 for out in scan.values())
    points = sum(len(out.s) for out in scan.values())
    return alt.hconcat(*columns, spacing=10).properties(
        title=alt.Title(
            "Two loops over one loop for each Yukawa coupling at z = 0.37 (output orders:0,0, μ_R = MH)",
            subtitle=[
                "2Re(qcd2lt top*) / |top|² and 2Re(qcd2lb bottom*) / |bottom|². Below: their relative error "
                f"estimates (at most {worst:.0e}, far narrower than the lines) under the target.",
                f"{points} points in {seconds:.0f} s.",
            ],
        )
    )


def _setup_share(result) -> str:
    """What of the seconds of a call was one-time set-up, as the tables of the results say it
    (the stages that took at least ``pp_hj.progress.NOTABLE`` seconds), or ''."""
    stages = pp_hj.progress.notable(getattr(result, "setup", None))
    if not stages:
        return ""
    return f", of which {sum(stage['seconds'] for stage in stages):.1f} s one-time set-up"


def ew_chart(ew, root: float, target: float) -> mo.Html:
    """2Re(V HEFT*)/|HEFT|^2 for V = W, Z against z, and their relative errors, side by side."""
    return _on_both_grounds(lambda ink: _ew_figure(ew, root, target))


def _ew_figure(ew, root: float, target: float):
    """The chart of ``ew_chart`` (every ink of it is that of its axes and texts)."""
    heft = ew["values"]["|HEFT|^2"]
    rows = []
    for term, boson in (("2Re(W HEFT*)", "W"), ("2Re(Z HEFT*)", "Z")):
        for i, z in enumerate(ew.z):
            rows.append(
                {
                    "boson": boson,
                    "z": float(z),
                    "ratio": float(ew["values"][term][i] / heft[i]),
                    "relative_error": float(max(ew["relative_errors"][term][i], 1e-18)),
                }
            )
    data = alt.Data(values=rows)
    colour = alt.Color("boson:N", scale=alt.Scale(domain=["W", "Z"], range=[W, Z]), title=None, legend=_stroke_legend())
    dash = alt.StrokeDash("boson:N", scale=alt.Scale(domain=["W", "Z"], range=[[1, 0], [5, 3]]), legend=None)
    x = alt.X("z:Q", title="z = −t / (s − MH²)", scale=alt.Scale(domain=[0, 1]), axis=alt.Axis(grid=False, tickCount=5))
    tooltip = [
        alt.Tooltip("boson:N"),
        alt.Tooltip("z:Q", format=".3f"),
        alt.Tooltip("ratio:Q", title="2Re(V HEFT*)/|HEFT|²", format=".3%"),
        alt.Tooltip("relative_error:Q", title="relative error", format=".1e"),
    ]
    errors_seen = [r["relative_error"] for r in rows]
    low = 10.0 ** math.floor(math.log10(min(errors_seen)))
    high = 10.0 ** math.ceil(math.log10(max(errors_seen)))
    decades = [10.0**k for k in range(round(math.log10(low)), round(math.log10(high)) + 1)]

    def panel(field: str, y: alt.Y):
        base = alt.Chart(data).encode(x=x, color=colour)
        line = base.mark_line(strokeWidth=2 if field == "ratio" else 1.5).encode(y=y, strokeDash=dash)
        # W: filled markers; Z: hollow ones (they overlap below)
        w = base.transform_filter(alt.datum.boson == "W").mark_point(filled=True, size=30).encode(y=f"{field}:Q", tooltip=tooltip)
        z = base.transform_filter(alt.datum.boson == "Z").mark_point(filled=False, size=46, strokeWidth=1.5).encode(
            y=f"{field}:Q", tooltip=tooltip
        )
        return (line + w + z).properties(width=300, height=200)

    values = panel("ratio", alt.Y("ratio:Q", title="2Re(V HEFT*) / |HEFT|²", axis=alt.Axis(format="%")))
    errors = panel(
        "relative_error",
        alt.Y(
            "relative_error:Q",
            scale=alt.Scale(type="log", domain=[low, high]),
            axis=alt.Axis(values=decades, format=".0e", title="relative error"),
        ),
    )
    return alt.hconcat(values, errors, spacing=36).properties(
        title=alt.Title(
            f"W and Z against the angle at √s = {root:.0f} GeV (V = W, Z)",
            subtitle=f"Right: their relative error estimates (W filled, Z hollow), at most {max(errors_seen):.0e} against "
            f"the target {target:.0e}. {len(ew.z)} points in {ew.seconds:.1f} s{_setup_share(ew)}.",
        )
    )


def ggh_table(pieces: dict) -> mo.Html:
    """The g g > H pieces, what they are, and their size against |HEFT_0|^2."""
    what = {
        "heft_born": "|HEFT₀|²",
        "heft_virtual": "2 Re(HEFT₁ HEFT₀*), one virtual gluon",
        "ew_heft_born": "2 Re(EW₂ HEFT₀*), light quarks with W and Z",
        "ew_heft_virtual": "2 Re(EW₃ HEFT₀* + EW₂ HEFT₁*), one virtual gluon",
    }
    born = pieces.get("heft_born")
    rows = [
        f"<tr>{H.td(f'<code>{H.esc(name)}</code>', 'l')}{H.td(H.esc(what.get(name, '')), 'l')}"
        f"{H.td(H.sci(value, 7))}{H.td(f'{100 * value / born:.2f} %' if born else '')}</tr>"
        for name, value in pieces.items()
    ]
    head = [H.th("piece", "l"), H.th("what it is", "l"), H.th("value [GeV²]"), H.th("of |HEFT₀|²")]
    return mo.Html(H.page(H.table(head, rows)))
