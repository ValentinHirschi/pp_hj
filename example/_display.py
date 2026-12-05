"""Display helpers of example/notebook.py: the figures, headings and controls of its hidden
cells. The visible cells show only pp_hj's API; everything here turns its results into
figures.

Palette of the benchmark report: top-Yukawa pieces blue, bottom-Yukawa pieces rust, W
violet, Z teal (validated as pairs for colour-vision deficiencies; a chart shows one pair).

In the browser (`just wasm-notebook` exports the notebook as a static page that runs pp_hj's
WebAssembly build: one thread, the data inside the wheel, no grid) the same notebook differs
in four ways, all of them here (``BROWSER``): the texts say what holds in a browser, the scan
between the nodes is left out, the two cells that compute for long wait for a button that
says what a click costs, instead of running when the page opens, and the Feynman graphs come
last: HEPKit, which draws them, is a package of its own that the page loads when everything
else is there (``load_graphs``).

What the first click of each kind builds once per visit (the compiled coefficient functions of
a subprocess, the electroweak engine with its projection) is said by pp_hj itself: the progress
bar names it while it is built (``pp_hj.progress``) and the result says what part of its
seconds it was. The notes under the buttons only prepare the visitor for it; their memory
figures are those of the page they stand on, with HEPKit loaded or without (``COSTS``).
"""

from __future__ import annotations

import asyncio
import math
import re
import time

import altair as alt
import marimo as mo
import numpy as np

import pp_hj
from pp_hj import _html as H

# The browser build of pp_hj (the Pyodide wheel), hence the page of `just wasm-notebook`.
BROWSER = pp_hj.build_info()["platform"] == "webassembly"

TOP, BOTTOM, W, Z = "#2a6cb0", "#c8501f", "#7a4fb0", "#009a8f"
INK, INK2, HAIR = "#16202e", "#5a6573", "#e3e7ec"
CHANNELS = {"g g > h g": "g g → H g", "q q~ > h g": "q q̄ → H g", "q g > h q": "q g → H q"}


@alt.theme.register("pp_hj", enable=True)
def _theme() -> alt.theme.ThemeConfig:
    return {
        "config": {
            "font": "system-ui, -apple-system, Segoe UI, Roboto, sans-serif",
            "view": {"stroke": None},
            "axis": {
                "labelColor": INK2,
                "titleColor": INK2,
                "titleFontWeight": 500,
                "titleFontSize": 11.5,
                "labelFontSize": 11,
                "gridColor": HAIR,
                "domainColor": "#c9d0d8",
                "tickColor": "#c9d0d8",
            },
            "legend": {"labelColor": INK, "titleColor": INK2, "labelFontSize": 11.5, "orient": "top"},
            "title": {"color": INK, "fontSize": 13.5, "fontWeight": 600, "anchor": "start", "subtitleColor": INK2},
            "line": {"strokeWidth": 2, "strokeCap": "round", "strokeJoin": "round"},
            "point": {"size": 34, "filled": True, "strokeWidth": 1.5, "stroke": "white"},
        }
    }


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


def title():
    if not BROWSER:
        return mo.md(
            _TITLE
            + " Press ■ (interrupt) to stop a running cell: the calculation stops within about a second\n"
            "and the calculator stays usable.\n"
        )
    here = "this one is" if _cross_origin_isolated() else "this one is not"
    return mo.vstack(
        [
            mo.md(_TITLE),
            mo.callout(
                mo.md(
                    "**This page computes in your browser.** It runs pp_hj's WebAssembly build: one thread, the "
                    "data inside its wheel, no grid, and nothing is sent to a server. Two cells compute for long "
                    "and wait for a button; nothing long runs, and nothing is compiled, before one is pressed. "
                    "The first click of each kind builds something once per visit of this page: the progress bar "
                    "names it and says what it took when we measured it in Chromium (another browser or a slower "
                    "machine can take several times as long), and the page cannot update until it is built. A "
                    "started cell runs to its end: a page in marimo's run mode has no interrupt "
                    f"button (in edit mode ■ stops an evaluation on a cross-origin isolated page; {here}).\n\n"
                    + SYMBOLICA_NOTICE
                ),
                kind="info",
            ),
            mo.Html(_PAGE_STYLE),
        ]
    )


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

# The page's manifest, next to its index.html.
PAGE_MANIFEST = "pp_hj-page.json"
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


async def _page_graphs() -> dict:
    """What the page's manifest says of the Feynman graphs (``PAGE_GRAPHS``). A manifest that is
    missing (HTTP 404) and one that could not be fetched or that the host refused are told
    apart: the first is a page that was not made by `just wasm-notebook`, the others may be
    there at the next visit."""
    import json

    from pyodide.http import pyfetch  # type: ignore[import-not-found]

    unread = f"could not be loaded: the page's manifest (`{PAGE_MANIFEST}`), which says which release to load, "
    try:
        response = await asyncio.wait_for(pyfetch(str(mo.notebook_location() / PAGE_MANIFEST)), MANIFEST_PATIENCE)
        text = await asyncio.wait_for(response.string(), MANIFEST_PATIENCE) if response.ok else None
    except TimeoutError:
        return {"without": unread + f"did not arrive within {MANIFEST_PATIENCE:.0f} s"}
    except Exception as error:  # noqa: BLE001 (a request that failed, whatever the browser calls it)
        return {"without": unread + f"could not be fetched ({_reason(error)})"}
    if text is None and response.status != 404:
        return {"without": unread + f"was refused by the page's host (HTTP {response.status})"}
    if text is None:
        return {
            "without": f"is not named by this page: it has no manifest (`{PAGE_MANIFEST}`: HTTP {response.status}), which "
            "`just wasm-notebook` writes and which says which release to load"
        }
    try:
        graphs = json.loads(text)["graphs"]
        if not graphs:
            return {"without": "was left out when this page was exported (`just wasm-notebook --no-graphs`)"}
        return {"install": [str(requirement) for requirement in graphs["install"]], "from": graphs.get("from"), "bytes": graphs.get("bytes")}
    except (ValueError, KeyError, TypeError, AttributeError):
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
        # HEPKit's graphs: the others (the effective vertices) are pp_hj's own drawings
        theirs = [amplitude for amplitude in catalogue if amplitude.dot is not None]
        drawn = sum(amplitude.graph() is not None for amplitude in theirs)
        GRAPHS_LOADED.update(drawn=drawn, packages={name.split("==")[0]: version(name.split("==")[0]) for name in requirements})
        if drawn < len(theirs):
            raise _NotOnThisPage(f"{INCOMPLETE}{drawn} of its {len(theirs)} graphs")
        outcome = "drawn"
    except _NotOnThisPage as told:
        outcome = GRAPHS_LOADED["failure"] = str(told)
    except TimeoutError:
        outcome = GRAPHS_LOADED["failure"] = f"did not arrive within {HEPKIT_PATIENCE:.0f} s, and the page stopped waiting for it"
    except Exception as error:  # noqa: BLE001 (whatever it is, the page goes on without graphs)
        outcome = GRAPHS_LOADED["failure"] = f"could not be loaded: {doing} ({_reason(error)})"
    GRAPHS_LOADED["seconds in all"] = time.perf_counter() - began
    GRAPHS_LOADED["heap after [MiB]"] = _heap_mib()
    set_graphs(outcome)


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


# What the two long cells cost in memory, as the notes under their buttons say it: on a page that
# has HEPKit in its memory (True) and on one that has not (False: exported with --no-graphs, or
# HEPKit could not be had). Measured in Chromium with `just wasm-notebook-test` (DOCUMENTATION.md,
# "Measurements"): the WebAssembly memory of the page after the first click for g g → H g, the
# browser tab as a whole then, the WebAssembly memory with which the page opens and a quark
# channel leaves it, and after the scan when that is pressed first. The page test compares the
# first and the third with what it sees.
COSTS = {
    True: {"nodes": "1.4 GiB", "tab": "2.1 to 2.5 GiB", "opened": "0.5 GiB", "scan": "0.6 GiB"},
    False: {"nodes": "1.3 GiB", "tab": "1.7 to 1.8 GiB", "opened": "0.3 GiB", "scan": "0.4 GiB"},
}


def _costs(graphs) -> dict:
    """The figures of ``COSTS`` for this page as it is now."""
    return COSTS[_hepkit_expected(graphs())]


def node_cost(graphs=None):
    """In the browser: what a click on the button of the two nodes costs, under the button
    (``graphs``: the state of ``graphs_state``; the memory depends on whether HEPKit is
    loaded). Elsewhere None."""
    if not BROWSER:
        return None
    cost = _costs(graphs)
    return mo.md(
        "<small>**What a click costs.** 7 to 11 s, and once per visit and subprocess the compilation of "
        "its two-loop coefficient functions before that: 30 to 50 s for g g → H g, about a second for "
        "q q̄ → H g and q g → H q. The compilation for g g → H g brings the WebAssembly memory of the "
        f"page to {cost['nodes']} for as long as the page is open (the browser tab as a whole took {cost['tab']} "
        f"in Chromium); the quark channels alone leave it at {cost['opened']}. The button runs its cells when a "
        "control has changed.</small>"
    )


def scan_cost(graphs=None):
    """In the browser: what a click on the button of the W and Z scan costs, under the button
    (the memory is that of a page on which nothing else was pressed: it never shrinks, so
    after the first button the page is beyond it). Elsewhere None."""
    if not BROWSER:
        return None
    return mo.md(
        "<small>**What a click costs.** 20 to 33 s for the 26 two-loop evaluations, with a live bar, "
        "and once per visit 11 to 18 s before that, in which the electroweak engine is built and its "
        "projection onto the form factors compiled. Pressed first, the scan brings the WebAssembly memory of the "
        f"page to {_costs(graphs)['scan']}.</small>"
    )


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


def node_choices(controls):
    """What the node controls say: ``(subprocess, terms, output, target)``. In the browser the
    cell that asks stops here until the form's button is pressed (``mo.stop``), and with it
    the cells that use these values."""
    values = controls.value
    mo.stop(values is None)
    return values["channel"], values["pieces"], values["output"], values["target"]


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
                f"cells, which run when the button is pressed; {modes}"
            ),
            controls,
        ]
    )


def start_button(label: str):
    """In the browser: the button a cell that computes for long waits for. Elsewhere None: the
    cell runs with the notebook."""
    return mo.ui.run_button(label=label) if BROWSER else None


def once_started(button, value):
    """``value``. In the browser the cell that asks stops here (``mo.stop``) unless ``button``
    was just pressed, and with it the cells that use the value."""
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


def scan_chart(scan: dict, target: float):
    """Each Yukawa coupling's two loops over its one loop against sqrt(s), one column per
    channel, and the relative error estimates under the precision target, on shared axes."""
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
            + rule.mark_rule(color=INK2, strokeWidth=1, strokeDash=[4, 3]).encode(y="target:Q")
            + rule.mark_text(align="right", baseline="bottom", dx=-2, dy=-2, color=INK2, fontSize=10.5).encode(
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


def ew_chart(ew, root: float, target: float):
    """2Re(V HEFT*)/|HEFT|^2 for V = W, Z against z, and their relative errors, side by side."""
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
