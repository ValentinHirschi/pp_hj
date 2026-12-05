#!/usr/bin/env python3
"""Test the page of `just wasm-notebook` in a headless browser: `just wasm-notebook-test`.

    python scripts/wasm/test_notebook.py [DIRECTORY] [--browser chromium|firefox|webkit] [--mode run|edit]
                                         [--offline] [--no-graphs] [--block-graphs] [--stall-graphs]
                                         [--manifest missing|refused]
                                         [--no-export] [--no-isolation] [--interrupt]
                                         [--screenshot FILE [--screenshot-stages]] [--report FILE]
                                         [--timeout SECONDS]

    DIRECTORY        the exported page (default dist/notebook). Unless --no-export, it is exported
                     first when it is not the page of the wheel and the notebook as they are
                     (scripts/wasm/export_notebook.py --if-needed, with --mode and --offline).
    --browser        chromium (default), firefox or webkit, as Playwright provides them
    --offline        the page is a self-contained export: every request to another host is
                     refused, and the test fails if the page made one
    --no-graphs      the page is exported without Feynman graphs (`just wasm-notebook --no-graphs`):
                     it must say so, show its table without them and load no HEPKit
    --block-graphs   the page cannot get HEPKit: every request for its wheels (and for their index
                     entries) is refused. The page must open as otherwise, show its table without
                     graphs and say why; the test ends there, without pressing the buttons
    --stall-graphs   the same, with requests that are never answered: the page must stop waiting
                     (after the minute example/_display.py gives it) and then be as above
    --manifest       the page cannot read its manifest, which names the release of HEPKit: the
                     request is answered with 404 (missing) or refused. The page must open, show
                     its table without graphs and say which of the two happened; the test ends there
    --no-isolation   serve without the two cross-origin isolation headers
    --interrupt      also press marimo's interrupt button during the W and Z scan (an edit-mode
                     page served with the isolation headers) and check that the scan stops
    --screenshot     a PNG of the whole page at the end
    --screenshot-stages   with --screenshot FILE.png: also the page as a visitor sees it on the
                     way: FILE-opened.png (idle after opening), FILE-compiling.png (the first
                     click, while its coefficient functions compile), FILE-engine.png (the scan,
                     while its engine is built) and FILE-both.png (after both buttons)
    --report         what was measured and seen, as JSON
    --timeout        deadline of the whole test in seconds (default 1500); the process ends
                     with exit code 124 when it expires

It needs Playwright in this Python and a browser Playwright can start (`just wasm-notebook-test`
installs both; with PLAYWRIGHT_BROWSERS_PATH set, the browsers found there are used).

What it does, in one browser page:

1. It serves DIRECTORY from a thread on 127.0.0.1 (a free port, the server of
   scripts/wasm/serve_notebook.py with its headers) and opens the page.
2. Opening. It waits until no cell is queued or running. Every cell must have succeeded,
   except the cells that wait for a button and the scan between the nodes, which the browser
   page leaves out: these must not have run. So opening the page starts no long computation,
   and it builds nothing: pp_hj's log of set-up stages (`pp_hj.progress.setup_log()`) must be
   empty. The time until the page is idle and the WebAssembly heap are reported.
   The Feynman graphs. The page loads HEPKit (the `symbolica` package the export names) after
   its other cells and draws them: every row of the catalogue must then show a graph, in each
   of its tabs, a still picture (no script, no embedded font, none of HEPKit's viewer) with
   the loop in the colour of its quark or boson, and the note under the table must say what
   was loaded. What that cost is reported: the seconds of the download, the import and the
   drawing as the page measured them, the WebAssembly memory before and after, and the bytes
   of the wheels as the browser received them. With --block-graphs, --stall-graphs,
   --manifest or --no-graphs: no graph, the table as it is without them, and one sentence that
   says why. What the page says of the graphs elsewhere must fit the page it is: the section
   text promises a graph only where there are graphs, the note under the table says that
   HEPKit holds a second Symbolica only where HEPKit is loaded, and the notes under the two
   buttons quote the memory of a page with HEPKit or without (`COSTS` in example/_display.py),
   which must be what the test sees, to 0.1 GiB.
3. It presses "Evaluate at the two nodes", then "Scan W and Z". After each click a progress
   display must appear while the cell runs, and the cells of that button must succeed. The
   first click of each kind builds something once per visit, and the page must say so: while
   it is built the display names it (the coefficient functions with their subprocess, the
   electroweak engine), says that it is built once per visit and that the page cannot update
   meanwhile; then that the one-time set-up is done; and the table of the nodes says what part
   of its seconds was set-up. The log must hold exactly what the clicks needed.
4. The numbers. The calculator's inputs, the four g g > H pieces, the two-loop QCD terms at the
   two nodes and the W and Z scan are read from the notebook's Python and compared with the
   values of the native build (crates/pp_hj_py/tests/wasm/reference.json): bit for bit for the
   terms the reference lists as exact, else within the two error estimates. The numbers the page
   displays (the g g > H table, the table of the nodes) must be these values as the page
   formats them, and the W and Z figure must be drawn.
5. The controls. It chooses another precision target and presses the first button again: a
   new calculator evaluates g g > H g, and must build nothing again (its table names no set-up,
   the log is as it was, and the click is much shorter than the first). Then it chooses another
   subprocess (q g > H q) and presses again: the node cells must run for that choice and
   display its values, and the log gains the coefficient functions of that subprocess, once.
6. The page as a reader sees it: no text that advises what a browser cannot do, no console
   error, no uncaught exception, no failed request.
7. Symbolica's licence. The page runs Symbolica, compiled into the wheel: the export must hold
   the licence file of the wheel (licenses/symbolica/License.md), the server must deliver it, and
   the page must say in a visible sentence that it runs Symbolica and that Symbolica has its own
   licence, with links to the file and to https://symbolica.io/license/.

How cells are observed. marimo runs the notebook in a Web Worker and sends the page a stream of
events (runs, executions, outputs). An init script wraps `window.Worker` and keeps a summary of
that stream: in run mode a failed cell is simply absent from the page, so the page alone cannot
show that every cell succeeded. The stream and the two places this script reads in the worker
(`self.pyodide` and marimo's runtime context) are internal to marimo; this was written for
marimo 0.26.0, the release the justfile pins, and the test fails rather than passes when the
stream is missing.

Exit codes: 0 passed, 1 a check failed, 2 wrong usage, 124 the deadline expired.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import os
import re
import struct
import subprocess
import sys
import threading
import time
from pathlib import Path
from urllib.parse import urlparse

HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[1]
REFERENCE = REPOSITORY / "crates" / "pp_hj_py" / "tests" / "wasm" / "reference.json"
sys.path.insert(0, str(HERE))
import serve_notebook  # noqa: E402 (the server of `just wasm-notebook-serve`)

NODES_BUTTON = "Evaluate at the two nodes"
SCAN_BUTTON = "Scan W and Z"
# Another choice of the node cell's first control, as the page labels it and as pp_hj names it.
OTHER_LABEL, OTHER_PROCESS = "q g → H q", "q g > h q"
# Another choice of its precision target, as the control labels it, and its value.
OTHER_TARGET, OTHER_TARGET_VALUE = "10⁻⁸", 1e-8
# Names the notebook's cells define: the cells of each button, and the scan the page leaves out.
NODE_NAMES = {"node_calc", "nodes_s", "nodes_t"}
SCAN_NAMES = {"ew"}
LEFT_OUT_NAMES = {"scan"}
# Symbolica's licence in the page (export_notebook.py puts the wheel's file there), and what the
# visible sentence about it says (example/_display.py, SYMBOLICA_NOTICE).
SYMBOLICA_LICENCE = "licenses/symbolica/License.md"
SYMBOLICA_TERMS = "https://symbolica.io/license/"
SYMBOLICA_SAYS = (
    "This page runs Symbolica",
    "Symbolica has its own licence",
)
# The tabs of the catalogue of named amplitudes, and what the page says of its graphs.
CATALOGUE_TABS = ("HEFT and one loop", "two loops, QCD", "two loops, QCD–EW", "g g → H")
GRAPHS_DRAWN = "The Feynman graphs were drawn in your browser"
GRAPHS_MISSING = "Without Feynman graphs"
GRAPHS_PROMISED = "with a representative Feynman graph"
SECOND_SYMBOLICA = "HEPKit holds a Symbolica of its own"
# What the outputs of the page must not say: advice a browser cannot follow, the problems of a
# missing grid (none is how the page runs), and marimo's notice under a cell that waits.
FORBIDDEN = ("grids fetch", "grids.fetch", "install symbolica", "just notebook", "Press ■", "✗ problems", "does not exist", "Ancestor stopped")

# Kept in the page by the init script: a summary of marimo's notebook events.
_TAP = r"""
(() => {
  if (window.__marimo_tap) return;
  const tap = {events: 0, kinds: {}, runs: {}, executions: {}, order: [], runtime: null};
  window.__marimo_tap = tap;
  const text = (value, limit) => { const s = typeof value === 'string' ? value : JSON.stringify(value ?? null); return s.length > limit ? s.slice(0, limit) + '…' : s; };
  const execution = (id) => (tap.executions[id] ??= {id, cell_id: null, status: null, outcome: null, error: null, stdout: '', stderr: '', seq: tap.order.push(id)});
  const handle = (event) => {
    tap.events += 1;
    tap.kinds[event.event] = (tap.kinds[event.event] ?? 0) + 1;
    const data = event.data ?? {};
    if (event.event === 'run' && data.run) tap.runs[data.run.id] = data.run.state ?? {};
    else if (event.event === 'runtime' && data.runtime) tap.runtime = data.runtime.state ?? null;
    else if (event.event === 'execution' && data.execution) {
      const x = execution(data.execution.id);
      x.cell_id = data.execution.cell_id;
      const state = data.execution.state ?? {};
      x.status = state.status ?? null;
      x.outcome = state.outcome ?? null;
      if (state.error !== undefined) x.error = text(state.error, 4000);
    } else if (event.event === 'execution.removed') { if (tap.executions[data.id]) tap.executions[data.id].removed = true; }
    else if (event.event === 'console' && data.console) {
      const x = execution(data.console.execution_id);
      const content = data.console.content ?? {};
      const stream = content.stream === 'stderr' ? 'stderr' : 'stdout';
      if (x[stream].length < 100000) x[stream] += text(content.text ?? content.data ?? '', 20000) + (content.kind === 'text' ? '' : '\n');
    }
  };
  const Native = window.Worker;
  window.Worker = class extends Native {
    constructor(url, options) {
      super(url, options);
      this.addEventListener('message', (message) => {
        try {
          const data = message.data && (message.data.data ?? message.data);
          if (data && data.id === 'notebookEvent' && data.payload) handle(JSON.parse(data.payload.event));
        } catch (error) { tap.tapError = String(error); }
      });
    }
  };
})();
"""

# The cells: what the page shows of each, and the last execution the event stream reported.
_STATE = r"""
() => {
  const tap = window.__marimo_tap ?? {events: 0, runs: {}, executions: {}, order: [], runtime: null, kinds: {}};
  const latest = {};
  for (const id of tap.order ?? []) { const x = tap.executions[id]; if (x && x.cell_id && !x.removed) latest[x.cell_id] = x; }
  const kind = (x) => (x && x.outcome && typeof x.outcome === 'object') ? (x.outcome.kind ?? null) : (x?.outcome ?? null);
  const cells = {};
  for (const cell of document.querySelectorAll('.marimo-cell')) {
    const area = cell.querySelector('.output-area');
    cells[cell.dataset.cellId] = {
      shown: !!area, text: (area?.innerText ?? '').trim(),
      figure: !!area?.querySelector('canvas, svg.marks, .vega-embed'),
    };
  }
  for (const [id, x] of Object.entries(latest)) {
    cells[id] = {shown: false, text: '', figure: false, ...(cells[id] ?? {}), status: x.status, outcome: kind(x),
                 error: x.error ?? (x.outcome && typeof x.outcome === 'object' ? JSON.stringify(x.outcome.error ?? x.outcome.message ?? null) : null),
                 stderr: x.stderr.slice(-2000)};
  }
  const runs = Object.values(tap.runs ?? {});
  const active = (s) => s === 'queued' || s === 'running';
  return {
    runtime: tap.runtime?.status ?? null, events: tap.events, kinds: tap.kinds ?? {}, tap_error: tap.tapError ?? null,
    runs: runs.length, runs_active: runs.filter((r) => active(r.status)).length,
    executions_active: Object.values(tap.executions ?? {}).filter((x) => !x.removed && active(x.status)).length,
    indicator: !!document.querySelector('[data-testid="loading-indicator"]'),
    needs_run: document.querySelectorAll('.marimo-cell.needs-run').length,
    cells, cross_origin_isolated: !!self.crossOriginIsolated,
  };
}
"""

# The text a reader sees in the outputs of the cells (not in their code, which the page also
# shows): marimo draws callouts, tabs, accordions and progress bars inside shadow trees, which
# the text of an element leaves out.
_TEXT = r"""
() => {
  const parts = [];
  const visit = (root) => {
    for (const element of root.querySelectorAll('*')) {
      if (!element.shadowRoot) continue;
      if (element.getClientRects().length > 0)
        for (const child of element.shadowRoot.children) if (child.tagName !== 'STYLE') parts.push(child.innerText ?? '');
      visit(element.shadowRoot);
    }
  };
  for (const area of document.querySelectorAll('.output-area')) {
    parts.push(area.innerText ?? '');
    visit(area);
  }
  return parts.join('\n');
}
"""

# The graph cells of the catalogue's table that a reader sees now (the table of the open tab;
# marimo keeps a hidden copy of every tab beside it): the amplitude of the row, and what its
# drawing is made of.
_GRAPH_CELLS = r"""
() => {
  const rows = [];
  let tables = 0;
  const visit = (root) => {
    for (const table of root.querySelectorAll('.pphj table')) {
      if (table.getClientRects().length === 0) continue;
      if (![...table.querySelectorAll('th')].some((th) => th.innerText.includes('name · one call'))) continue;
      tables += 1;
      for (const row of table.querySelectorAll('tr')) {
        const name = row.querySelector('td b code');
        if (!name) continue;
        const svg = row.querySelector('td.graph svg');
        const box = svg?.getBoundingClientRect();
        rows.push({
          name: name.innerText, cells: row.querySelectorAll('td').length, svg: !!svg,
          width: box?.width ?? 0, height: box?.height ?? 0,
          strokes: svg ? [...new Set([...svg.querySelectorAll('[stroke]')].map((e) => e.getAttribute('stroke')))] : [],
          labels: svg ? [...svg.querySelectorAll('mtext, text')].map((e) => e.textContent) : [],
          viewer: svg ? svg.querySelectorAll('script, a, [data-linnet-kind]').length : 0,
          markup: svg ? svg.outerHTML.length : 0, font: svg ? svg.outerHTML.includes('@font-face') : false,
        });
      }
    }
    for (const element of root.querySelectorAll('*')) if (element.shadowRoot) visit(element.shadowRoot);
  };
  visit(document);
  return {tables, rows};
}
"""

# Where the links of the cells' outputs lead, shadow trees included.
_LINKS = r"""
() => {
  const links = [];
  const visit = (root) => {
    for (const anchor of root.querySelectorAll('a[href]')) links.push(anchor.href);
    for (const element of root.querySelectorAll('*')) if (element.shadowRoot) visit(element.shadowRoot);
  };
  for (const area of document.querySelectorAll('.output-area')) visit(area);
  return links;
}
"""

# Run in the notebook's Pyodide, outside any cell: marimo's runtime context holds the notebook's
# variables and its cells (with the names each defines and uses).
_CELLS = """
import json
from marimo._runtime.context import get_context
json.dumps({cid: {"defs": sorted(cell.defs), "refs": sorted(cell.refs), "code": cell.code} for cid, cell in get_context().graph.cells.items()})
"""

# pp_hj's log of set-up stages in the page: what has been built so far, in order.
_SETUP_LOG = """
import json
import pp_hj
json.dumps(pp_hj.progress.setup_log())
"""

# What a display says while a set-up stage runs in the page, and when it is over (pp_hj.progress).
STANDS_STILL = "the page cannot update until it is done"
ONCE_PER_VISIT = "once per visit of the page"
SETUP_DONE = "one-time set-up done in"

# What the page's loader of the Feynman graphs noted (example/_display.py, GRAPHS_LOADED), and the
# catalogue as pp_hj has it: the colour of each amplitude and whether HEPKit draws its graph (the
# three effective-vertex graphs are pp_hj's own drawings).
_GRAPHS = """
import json
from marimo._runtime.context import get_context

def _graphs():
    g = get_context().globals
    catalogue = [{"name": a.name, "colour": a.colour, "hepkit": a.dot is not None, "drawn": a.graph() is not None} for a in g["amplitudes"]]
    return json.dumps({"loaded": dict(g["show"].GRAPHS_LOADED), "state": g["graphs"](), "catalogue": catalogue})

_graphs()
"""

_VALUES = """
import json
from marimo._runtime.context import get_context

def _numbers():
    g = get_context().globals
    out = {"build": g["pp_hj"].build_info(), "threads": g["calc"].threads, "warnings": list(g["calc"].warnings)}
    out["inputs"] = {k: v for k, v in g["calc"].inputs().items() if isinstance(v, float)}
    if "ggh" in g:
        out["ggh"] = {k: float(v) for k, v in g["ggh"].items()}
    if "ew" in g:
        ew = g["ew"]
        out["ew"] = {
            "s": [float(x) for x in ew.s], "t": [float(x) for x in ew.t], "seconds": ew.seconds,
            "values": {k: [float(x) for x in v] for k, v in ew["values"].items()},
            "errors": {k: [float(x) for x in v] for k, v in ew["errors"].items()},
            "failures": [None if f is None else str(f) for f in ew["failures"]],
        }
    if "node_calc" in g:
        # the call of the notebook's cell, again: a node is read, so this takes seconds
        nodes = g["node_calc"].evaluate(s=g["nodes_s"], t=g["nodes_t"], terms=g["pieces"], process=g["channel"], detailed=True)
        out["nodes"] = {
            "process": g["channel"], "output": g["output"], "target": g["target"],
            "s": [float(x) for x in g["nodes_s"]], "t": [float(x) for x in g["nodes_t"]],
            "values": {k: [float(x) for x in v] for k, v in nodes["values"].items()},
            "errors": {k: [float(x) for x in v] for k, v in nodes["errors"].items()},
            "failures": [None if f is None else str(f) for f in nodes["failures"]],
        }
    return json.dumps(out)

_numbers()
"""


class Failed(AssertionError):
    """The page did not do what the test waited for."""


def ulps(a: float, b: float) -> int:
    """The distance of two doubles of one sign in units of the last place (-1: different signs)."""
    if math.copysign(1.0, a) != math.copysign(1.0, b):
        return -1
    x, y = (struct.unpack("<q", struct.pack("<d", v))[0] for v in (a, b))
    return abs(x - y)


def page_number(value: float, digits: int) -> str:
    """`value` as the page shows it with this many significant digits: pp_hj's own formatting
    (pp_hj._html.sci), as the text a browser makes of its HTML."""
    spec = importlib.util.spec_from_file_location("_pp_hj_html", REPOSITORY / "crates/pp_hj_py/python/pp_hj/_html.py")
    module = sys.modules.get("_pp_hj_html")
    if module is None:
        module = importlib.util.module_from_spec(spec)
        sys.modules["_pp_hj_html"] = module
        spec.loader.exec_module(module)
    return re.sub(r"<[^>]+>", "", module.sci(value, digits))


class Session:
    """One browser page on one served export directory (a context manager)."""

    def __init__(self, directory: Path, *, browser: str = "chromium", isolation: bool = True, deadline: float = 1500,
                 block_external: bool = False, block_graphs: bool = False, stall_graphs: bool = False,
                 manifest: str | None = None, viewport: tuple[int, int] = (1280, 1600), keep_ld_library_path: bool = False):
        self.directory, self.browser_name, self.isolation = directory, browser, isolation
        self.deadline, self.block_external, self.viewport = deadline, block_external, viewport
        self.block_graphs, self.stall_graphs, self.keep_ld_library_path = block_graphs, stall_graphs, keep_ld_library_path
        self.manifest = manifest
        self.received: dict[str, int] = {}
        self.stalled: list = []
        self.console: list[dict] = []
        self.page_errors: list[str] = []
        self.requests: list[str] = []
        self.failed_requests: list[dict] = []
        self.bad_responses: list[dict] = []
        self.blocked: list[str] = []
        self.heap_seen: list[float] = []
        self.started = time.monotonic()

    def __enter__(self) -> "Session":
        # the whole session has a deadline: a stuck browser cannot keep the server and this process alive
        self._watchdog = threading.Timer(self.deadline, self._expired)
        self._watchdog.daemon = True
        self._watchdog.start()
        self._server = serve_notebook.server(self.directory, isolation=self.isolation, log=[])
        threading.Thread(target=self._server.serve_forever, daemon=True).start()
        self.origin = f"http://127.0.0.1:{self._server.server_address[1]}"

        from playwright.sync_api import sync_playwright

        self._playwright = sync_playwright().start()
        # A library path set for other programs (some shells export one) breaks the libraries a
        # downloaded browser brings along: the browser starts without it.
        env = {k: v for k, v in os.environ.items() if self.keep_ld_library_path or k != "LD_LIBRARY_PATH"}
        try:
            self._browser = getattr(self._playwright, self.browser_name).launch(headless=True, env=env)
        except Exception as error:  # noqa: BLE001 (Playwright's error: the browser is missing or cannot start)
            self._playwright.stop()
            self._server.shutdown()
            self._server.server_close()
            self._watchdog.cancel()
            lines = [line for line in str(error).splitlines() if line.strip()][:6]
            raise Failed(
                f"{self.browser_name} could not be started:\n    " + "\n    ".join(line[:300] for line in lines) + "\n"
                "  Playwright's own browsers need the system libraries Playwright lists (`playwright install-deps`); "
                "PLAYWRIGHT_BROWSERS_PATH can name browsers that run on this system, and --keep-ld-library-path "
                "starts the browser with this shell's LD_LIBRARY_PATH."
            ) from None
        self.browser_version = self._browser.version
        self._context = self._browser.new_context(viewport={"width": self.viewport[0], "height": self.viewport[1]})
        self._context.add_init_script(_TAP)
        if self.block_external:
            self._context.route(lambda url: not url.startswith(self.origin) and not url.startswith(("data:", "blob:")), self._block)
        if self.block_graphs:
            self._context.route(hepkit_request, self._block)
        if self.stall_graphs:
            self._context.route(hepkit_request, self._stall)
        if self.manifest:
            self._context.route(manifest_request, self._block if self.manifest == "refused" else self._missing)
        self._context.on("request", lambda request: self.requests.append(request.url))
        self._context.on("requestfinished", self._finished)
        self._context.on("requestfailed", lambda r: self.failed_requests.append({"url": r.url, "failure": r.failure}))
        self._context.on("response", lambda r: self.bad_responses.append({"url": r.url, "status": r.status}) if r.status >= 400 else None)
        self.page = self._context.new_page()
        self.page.on("console", lambda m: self.console.append({"t": self.now(), "type": m.type, "text": m.text[:2000]}))
        self.page.on("pageerror", lambda error: self.page_errors.append(str(error)[:2000]))
        return self

    def __exit__(self, *exc) -> None:
        # a request that was left without an answer is ended first: Playwright reports a route
        # that is still open when its context closes
        for route in self.stalled:
            try:
                route.abort()
            except Exception:  # noqa: BLE001 (a request the page gave up meanwhile)
                pass
        self.stalled.clear()
        for close in (lambda: self._context.close(), lambda: self._browser.close(), lambda: self._playwright.stop()):
            try:
                close()
            except Exception:  # noqa: BLE001 (closing a browser that is already gone)
                pass
        self._server.shutdown()
        self._server.server_close()
        self._watchdog.cancel()

    def _expired(self) -> None:
        sys.stderr.write(f"just wasm-notebook-test: the deadline of {self.deadline:.0f} s expired\n")
        sys.stderr.flush()
        os._exit(124)

    def _block(self, route) -> None:
        self.blocked.append(route.request.url)
        route.abort()

    def _stall(self, route) -> None:
        """Never answer: the request stays open until the session ends."""
        self.blocked.append(route.request.url)
        self.stalled.append(route)

    def _missing(self, route) -> None:
        """Answer as a host that does not have the file."""
        self.blocked.append(route.request.url)
        route.fulfill(status=404, content_type="text/plain", body="not found")

    def _finished(self, request) -> None:
        """The bytes of a response's body as they came over the wire (or from the browser's cache: 0)."""
        try:
            self.received[request.url] = self.received.get(request.url, 0) + max(request.sizes()["responseBodySize"], 0)
        except Exception:  # noqa: BLE001 (a request whose page is gone)
            pass

    def now(self) -> float:
        return round(time.monotonic() - self.started, 2)

    # -- the page ---------------------------------------------------------------------------------

    def open(self, timeout: float = 120) -> None:
        self.started = time.monotonic()
        self.page.goto(self.origin + "/", timeout=timeout * 1000, wait_until="load")

    def state(self) -> dict:
        return self.page.evaluate(_STATE)

    def wait_idle(self, timeout: float, *, since: int | None = None, settle: float = 1.5) -> dict:
        """Wait until the kernel is up and no cell has been queued or running for `settle`
        seconds. With `since` (an earlier count of events) something must also have happened
        since, so that the wait after a click does not return before the click's run began.
        An edit-mode page does not run its cells when it opens: they are started once here."""
        end = time.monotonic() + timeout
        quiet_since, last, started = None, {}, False
        while time.monotonic() < end:
            last = self.state()
            if not started and last["runtime"] == "ready" and last["runs"] == 0 and last["needs_run"] > 0:
                button = self.page.locator('[data-testid="chrome-controls-bottom-right"] [data-testid="run-button"]')
                if button.count():
                    button.first.click(timeout=30000)
                started = True
            up = last["events"] > 0 and last["runtime"] == "ready" and last["runs"] > 0
            busy = last["runs_active"] > 0 or last["executions_active"] > 0 or last["indicator"]
            later = since is None or last["events"] > since
            if up and later and not busy:
                quiet_since = quiet_since or time.monotonic()
                if time.monotonic() - quiet_since >= settle:
                    return last
            else:
                quiet_since = None
            time.sleep(0.25)
        summary = {k: last.get(k) for k in ("runtime", "events", "runs", "runs_active", "executions_active", "indicator", "needs_run")}
        hint = "" if last.get("events") else " (no notebook event arrived: this test reads the event stream of marimo 0.26.0)"
        raise Failed(f"the notebook was not idle after {timeout:.0f} s: {summary}{hint}")

    def text(self) -> str:
        """The text of the cells' outputs as a reader sees it, shadow trees included."""
        return self.page.evaluate(_TEXT)

    def wait_text(self, text: str, timeout: float) -> float:
        """Wait until `text` is visible on the page (Playwright's text search looks into shadow
        trees); the seconds it took."""
        began = time.monotonic()
        try:
            self.page.get_by_text(text).first.wait_for(state="visible", timeout=timeout * 1000)
        except Exception as error:  # noqa: BLE001 (Playwright's timeout)
            raise Failed(f"the page does not show {text!r} after {timeout:.0f} s") from error
        return time.monotonic() - began

    def click(self, label: str) -> None:
        self.page.get_by_role("button", name=label, exact=True).first.click(timeout=30000)

    def kernel(self):
        """Playwright's handle of the Web Worker that runs the notebook's Python."""
        for worker in self.page.workers:
            try:
                if worker.evaluate("typeof self.pyodide === 'object' && self.pyodide !== null"):
                    return worker
            except Exception:  # noqa: BLE001 (a worker that is gone)
                continue
        raise Failed("the page has no worker with a Pyodide (the test reads marimo 0.26.0's `self.pyodide`)")

    def python(self, code: str):
        """Run Python in the notebook's Pyodide, outside any cell; the value of the last expression."""
        return self.kernel().evaluate("async (code) => await self.pyodide.runPythonAsync(code)", code)

    def heap(self) -> float:
        """The size of the WebAssembly memory of the notebook's Python in MiB (it never shrinks)."""
        mib = self.kernel().evaluate("self.pyodide._module.HEAP8.length") / 2**20
        self.heap_seen.append(mib)
        return mib

    def screenshot(self, path: Path, *, restore: bool = False) -> None:
        """A PNG of the whole notebook (the page scrolls inside marimo's frame, so the window is
        made as tall; with `restore` it gets its size back, for a test that goes on)."""
        height = self.page.evaluate("Math.max(...[document.querySelector('#App'), document.body].filter(Boolean).map((e) => e.scrollHeight))")
        self.page.set_viewport_size({"width": self.viewport[0], "height": int(min(max(height + 80, self.viewport[1]), 16000))})
        time.sleep(1.0)
        path.parent.mkdir(parents=True, exist_ok=True)
        self.page.screenshot(path=str(path), full_page=True)
        if restore:
            self.page.set_viewport_size({"width": self.viewport[0], "height": self.viewport[1]})

    def hosts(self) -> dict[str, int]:
        counts: dict[str, int] = {}
        for url in self.requests:
            parts = urlparse(url)
            host = parts.netloc or parts.scheme
            counts[host] = counts.get(host, 0) + 1
        return dict(sorted(counts.items(), key=lambda item: -item[1]))


def hepkit_request(url: str) -> bool:
    """Whether a request is one for HEPKit: a wheel of the symbolica package or of its fonts, or
    their entry in a package index (PyPI's, or the page's own in a self-contained page). The
    licence file of Symbolica that every page holds (licenses/symbolica/) is not."""
    path = urlparse(url).path
    name = path.rstrip("/").rsplit("/", 1)[-1]
    wheel = name.endswith(".whl") and name.split("-", 1)[0] in ("symbolica", "symbolica_fonts")
    entry = bool(re.search(r"/(simple|packages/index)/symbolica(-fonts)?(/|/index\.html)?$", path))
    return wheel or entry


def manifest_request(url: str) -> bool:
    """Whether a request is the page's for its own manifest."""
    return urlparse(url).path.rsplit("/", 1)[-1] == "pp_hj-page.json"


def page_costs() -> dict[bool, dict[str, str]]:
    """The memory figures of the notes under the two buttons, with HEPKit loaded (True) and
    without: `COSTS` of example/_display.py, read from its source."""
    import ast

    for node in ast.parse((REPOSITORY / "example" / "_display.py").read_text()).body:
        if isinstance(node, ast.Assign) and any(isinstance(target, ast.Name) and target.id == "COSTS" for target in node.targets):
            return ast.literal_eval(node.value)
    raise Failed("example/_display.py has no COSTS: the test compares the notes under the buttons with it")


def gib(text: str) -> float:
    """The number of a figure such as `about 2.2 GiB`."""
    return float(re.search(r"(\d+(?:\.\d+)?) GiB", text).group(1))


class Checks:
    """The failures of a run, collected so that one run reports them all."""

    def __init__(self) -> None:
        self.failures: list[str] = []
        self.notes: list[str] = []

    def fail(self, text: str) -> None:
        self.failures.append(text)
        print(f"  FAILED  {text}", flush=True)

    def ok(self, text: str) -> None:
        self.notes.append(text)
        print(f"  ok      {text}", flush=True)

    def check(self, condition: bool, text: str, detail: str = "") -> bool:
        if condition:
            self.ok(text)
        else:
            self.fail(f"{text}{': ' + detail if detail else ''}")
        return bool(condition)


def cell_groups(cells: dict) -> dict[str, set[str]]:
    """The ids of the cells of each button and of the scan the page leaves out, from the names
    the cells define and use."""
    def touching(names: set[str]) -> set[str]:
        return {cid for cid, cell in cells.items() if names & (set(cell["defs"]) | set(cell["refs"]))}

    return {"nodes": touching(NODE_NAMES), "scan": touching(SCAN_NAMES), "left out": touching(LEFT_OUT_NAMES)}


def check_cells(checks: Checks, state: dict, cells: dict, waiting: set[str], when: str) -> None:
    """Every cell succeeded, except `waiting` (cells that must not have run)."""
    seen = state["cells"]
    ran = [cid for cid in cells if cid not in waiting]
    bad = []
    for cid in ran:
        outcome = seen.get(cid, {}).get("outcome")
        if outcome != "succeeded":
            first = cells[cid]["code"].strip().splitlines()[0][:70]
            bad.append(f"cell {cid} ({first}) is {outcome or 'not reported'}: {seen.get(cid, {}).get('error') or seen.get(cid, {}).get('stderr', '')[-300:]}")
    checks.check(not bad, f"{when}: {len(ran)} cells succeeded", "; ".join(bad))
    early = [cid for cid in waiting if seen.get(cid, {}).get("outcome") == "succeeded" or seen.get(cid, {}).get("outcome") == "failed"]
    checks.check(not early, f"{when}: {len(waiting)} cells did not run (they wait for a button, or are left out in the browser)",
                 ", ".join(f"cell {cid} is {seen[cid]['outcome']}" for cid in early))


def compare(checks: Checks, name: str, got: dict, want: dict, exact: list[str]) -> None:
    """The values of one evaluation against a case of the reference: bit for bit for the terms
    in `exact`, else within the sum of the two error estimates."""
    problems, lines = [], []
    for term in want["terms"]:
        if term not in got["values"]:
            continue
        worst, bitwise = 0, True
        for k, (reference, reference_error) in enumerate(zip(want["values"][term], want["errors"][term])):
            value, error = got["values"][term][k], got["errors"][term][k]
            distance = ulps(value, reference)
            worst = max(worst, distance) if distance >= 0 else 1 << 62
            bitwise = bitwise and value == reference
            good = math.isfinite(value) and (value == reference if term in exact else abs(value - reference) <= error + reference_error)
            if not good:
                rule = "bit for bit" if term in exact else "within the error estimates"
                problems.append(f"{term} at point {k}: page {value!r} +- {error:.1e}, native {reference!r} +- {reference_error:.1e} ({rule})")
        lines.append(f"{term}: {'bit for bit' if bitwise else f'within the error estimates, at most {worst} ulp apart'}")
    compared = [term for term in want["terms"] if term in got["values"]]
    if not compared:
        problems.append("no term of the reference is on the page")
    if any(failure is not None for failure in got["failures"]):
        problems.append(f"a point failed: {got['failures']}")
    checks.check(not problems, f"{name}: {len(want['s'])} points equal the native build ({'; '.join(lines)})", "; ".join(problems))


def shown(checks: Checks, name: str, text: str, values: list[float], digits: range) -> None:
    """Each value is in `text` as the page formats it (with some number of significant digits)."""
    missing = [value for value in values if not any(page_number(value, d) in text for d in digits)]
    checks.check(not missing, f"{name}: the page displays these {len(values)} values",
                 f"not displayed: {[page_number(v, digits[-1]) for v in missing]} in {text[:300]!r}")


def symbolica_licence(checks: Checks, session: Session, directory: Path, made_from: dict, text: str) -> None:
    """The page carries the licence of the Symbolica it runs, delivers it, and names it."""
    file = directory / SYMBOLICA_LICENCE
    recorded = made_from.get("licences", {}).get(SYMBOLICA_LICENCE.split("/", 1)[1])
    content = file.read_bytes() if file.is_file() else b""
    checks.check(
        content.startswith(b"# Symbolica Source-Available License") and recorded is not None and hashlib.sha256(content).hexdigest() == recorded,
        f"the export holds Symbolica's licence, the file of its wheel ({SYMBOLICA_LICENCE}, {len(content)} bytes)",
        f"the file is {'missing' if not content else 'not the one the export recorded from the wheel'}",
    )
    served = session.page.evaluate("async (url) => { const r = await fetch(url); return [r.status, await r.text()]; }", SYMBOLICA_LICENCE)
    checks.check(served[0] == 200 and served[1].encode() == content and bool(content), "the server delivers that file to the page", f"HTTP {served[0]}")
    # the sentence, as a reader sees it (one line of text whatever the page's line breaks)
    seen = " ".join(text.split()).replace("\u2019", "'")
    missing = [phrase for phrase in SYMBOLICA_SAYS if phrase not in seen]
    checks.check(not missing, "the page says that it runs Symbolica, which has its own licence", f"not on the page: {missing}")
    links = session.page.evaluate(_LINKS)
    wanted = [f"{session.origin}/{SYMBOLICA_LICENCE}", SYMBOLICA_TERMS]
    checks.check(all(link in links for link in wanted), "that sentence links to the licence file in the page and to Symbolica's licence terms",
                 f"not linked: {[link for link in wanted if link not in links]}")


def setup_stages(session: "Session") -> list[tuple[str, int, str]]:
    """What the page has built so far: (kind, loops, subject) of every finished set-up stage."""
    return [(stage["kind"], stage["loops"], stage["subject"]) for stage in json.loads(session.python(_SETUP_LOG))]


def one_line(text: str) -> str:
    """Text as one line, whatever the page's line breaks."""
    return " ".join(text.split())


def feynman_graphs(checks: Checks, session: Session, graphs: dict | None, blocked: bool, text: str, report: dict, heap: float) -> None:
    """The Feynman graphs of the catalogue after the page has opened: drawn by HEPKit in every
    row of every tab, or, where the page cannot or shall not load HEPKit, the table without
    them and the sentence that says why. `graphs`: what the page's manifest says it loads.
    And what the page says of the graphs elsewhere, which must fit the page it is (`heap`: its
    WebAssembly memory now, in MiB)."""
    seen = json.loads(session.python(_GRAPHS))
    loaded, catalogue = seen["loaded"], {entry["name"]: entry for entry in seen["catalogue"]}
    rows: dict[str, dict] = {}
    tables = 0
    for tab in CATALOGUE_TABS:
        session.page.get_by_role("tab", name=tab, exact=True).first.click(timeout=30000)
        time.sleep(0.3)
        cells = session.page.evaluate(_GRAPH_CELLS)
        tables += cells["tables"]
        rows.update({row["name"]: row for row in cells["rows"]})
    session.page.get_by_role("tab", name=CATALOGUE_TABS[0], exact=True).first.click(timeout=30000)
    checks.check(tables == len(CATALOGUE_TABS) and set(rows) == set(catalogue),
                 f"the catalogue shows its {len(catalogue)} amplitudes in {len(CATALOGUE_TABS)} tabs", f"{tables} tables, rows {sorted(rows)}")
    wheels = {url: size for url, size in session.received.items() if hepkit_request(url) and url.split("?")[0].endswith(".whl")}
    report["graphs"] = {"page loads": graphs, "state": seen["state"], "loaded": loaded,
                        "wheels received [bytes]": {url.rsplit("/", 1)[-1]: size for url, size in wheels.items()},
                        "rows": {name: {k: row[k] for k in ("svg", "width", "height", "markup", "labels")} for name, row in rows.items()}}
    seen_text = " ".join(text.split())
    # what the page says of the graphs outside the catalogue: the figures of a page with HEPKit
    # in its memory or without, a graph promised and a second Symbolica named only where they are
    with_hepkit = not (graphs is None or blocked)
    cost = page_costs()[with_hepkit]
    notes = [f"brings the WebAssembly memory of the page to {cost['nodes']} for as long as the page is open (the browser tab as a whole took "
             f"{cost['tab']} in Chromium); the quark channels alone leave it at {cost['opened']}", f"Pressed first, the scan brings the WebAssembly memory of the page to {cost['scan']}."]
    missing = [note for note in notes if note not in seen_text]
    checks.check(not missing, f"the notes under the two buttons quote the memory of a page {'with' if with_hepkit else 'without'} HEPKit "
                 f"({cost['nodes']}, {cost['tab']}, {cost['opened']}, {cost['scan']})", f"not on the page: {missing}")
    checks.check(abs(heap / 1024 - gib(cost["opened"])) <= 0.1, f"the page opened with {heap:.0f} MiB of WebAssembly memory, the {cost['opened']} its note quotes, to 0.1 GiB")
    checks.check((GRAPHS_PROMISED in seen_text) == with_hepkit and (SECOND_SYMBOLICA in seen_text) == with_hepkit,
                 "the section text promises a Feynman graph, and the page says that HEPKit holds a Symbolica of its own, "
                 + ("as the page has both" if with_hepkit else "nowhere: the page has neither"),
                 f"promised: {GRAPHS_PROMISED in seen_text}, second copy: {SECOND_SYMBOLICA in seen_text}")
    if graphs is None or blocked:
        why = ("was left out when this page was exported" if graphs is None else "it has no manifest" if session.manifest == "missing"
               else "could not be fetched" if session.manifest == "refused" else "did not arrive within" if session.stall_graphs else "could not be loaded")
        checks.check(seen["state"] not in ("loading", "drawn") and not any(row["svg"] for row in rows.values())
                     and all(row["cells"] == 6 for row in rows.values()) and not any(entry["drawn"] for entry in catalogue.values()),
                     "without HEPKit the catalogue is the table without graphs", f"state {seen['state']!r}, rows {rows}")
        checks.check(GRAPHS_MISSING in seen_text and why in seen_text and GRAPHS_DRAWN not in seen_text,
                     f"the page says that it has no Feynman graphs, and why ({why})", seen_text[:300])
        if graphs is None:
            checks.check(not any(hepkit_request(url) for url in session.requests), "a page exported without graphs asks for no HEPKit")
        elif session.manifest:
            asked = [url for url in session.blocked if manifest_request(url)]
            checks.check(bool(asked) and not any(hepkit_request(url) for url in session.requests),
                         f"the page asked for its manifest, {'got a 404' if session.manifest == 'missing' else 'was refused'}, and asked for no HEPKit",
                         f"blocked: {session.blocked}")
        else:
            asked = [url for url in session.blocked if hepkit_request(url)]
            checks.check(bool(asked), f"the page asked for HEPKit and was {'left without an answer' if session.stall_graphs else 'refused'} ({len(asked)} request(s))",
                         f"blocked: {session.blocked}")
            if session.stall_graphs:
                waited = loaded.get("seconds in all") or 0.0
                checks.check(30 <= waited <= 90, f"the page stopped waiting for it after {waited:.0f} s", str(loaded))
        print(f"Feynman graphs: none ({seen['state']})", flush=True)
        return
    hepkit = [name for name, entry in catalogue.items() if entry["hepkit"]]
    problems = []
    for name, row in rows.items():
        entry = catalogue[name]
        if not row["svg"] or row["width"] < 40 or row["height"] < 40:
            problems.append(f"{name}: no drawing is shown ({row['width']:.0f} x {row['height']:.0f})")
        elif row["viewer"] or row["font"] or row["markup"] > 40_000:
            problems.append(f"{name}: not a still picture ({row['viewer']} elements of HEPKit's viewer, embedded font {row['font']}, {row['markup']} characters)")
        elif entry["hepkit"] and (entry["colour"] not in row["strokes"] or "H" not in row["labels"] or len(row["labels"]) < 3):
            problems.append(f"{name}: the loop is not in {entry['colour']} or the labels are missing (strokes {row['strokes']}, labels {row['labels']})")
    checks.check(not problems and seen["state"] == "drawn", f"every row of the catalogue shows its Feynman graph: {len(hepkit)} drawn by HEPKit, "
                 f"the loop in the colour of its quark or boson, and pp_hj's {len(rows) - len(hepkit)} effective-vertex graphs", "; ".join(problems) or f"state {seen['state']!r}")
    packages = ", ".join(f"{name} {version}" for name, version in loaded.get("packages", {}).items())
    wanted = sorted(requirement.replace("==", " ") for requirement in graphs["install"])
    size = f"{graphs.get('bytes', 0) / 1e6:.0f} MB"
    checks.check(sorted(packages.split(", ")) == wanted and GRAPHS_DRAWN in seen_text and packages in seen_text
                 and f"which the page loaded last: {size}." in seen_text,
                 f"the page says what drew them ({packages}), the release its export names, and what it downloaded for them ({size}), as its manifest says",
                 f"loaded {packages!r}, export names {wanted} and {graphs.get('bytes')} bytes; {seen_text[:300]}")
    took, steps = loaded.get("seconds in all"), loaded.get("seconds", {})
    before, after = loaded.get("heap before [MiB]"), loaded.get("heap after [MiB]")
    received = sum(wheels.values())
    where = "the page itself" if graphs["from"] == "page" else "PyPI"
    # (as received: a server may frame a body, so the bytes on the wire are the file's to a percent)
    named = graphs.get("bytes") or 0
    checks.check(len(wheels) == len(graphs["install"]) and all(size > 0 for size in wheels.values()) and abs(received - named) <= 0.01 * named,
                 f"HEPKit's {len(graphs['install'])} wheels came from {where}: {received / 1e6:.1f} MB received, for the {named / 1e6:.1f} MB the manifest names",
                 f"{wheels}, manifest {graphs.get('bytes')}")
    print(f"Feynman graphs: {len(rows)} shown, {len(hepkit)} drawn by HEPKit ({packages}) in {took:.1f} s "
          f"({', '.join(f'{name} {value:.1f} s' for name, value in steps.items())}); heap {before:.0f} -> {after:.0f} MiB; "
          f"{received / 1e6:.1f} MB of wheels from {where}", flush=True)


def close(a: list[float], b: list[float], relative: float = 1e-12) -> bool:
    return len(a) == len(b) and all(abs(x - y) <= relative * max(abs(x), abs(y)) for x, y in zip(a, b))


def run(args: argparse.Namespace, directory: Path, made_from: dict, graphs: dict | None) -> tuple[Checks, dict]:
    checks = Checks()
    reference = json.loads(REFERENCE.read_text())
    cases = {case["name"]: case for case in reference["cases"]}
    report: dict = {"page": str(directory), "made_from": made_from}
    with Session(directory, browser=args.browser, isolation=not args.no_isolation, deadline=args.timeout,
                 block_external=args.offline, block_graphs=args.block_graphs, stall_graphs=args.stall_graphs,
                 manifest=args.manifest, keep_ld_library_path=args.keep_ld_library_path) as session:

        def stage(name: str) -> None:
            """The page as a visitor sees it now, as FILE-name.png (--screenshot-stages)."""
            if args.screenshot and args.screenshot_stages:
                target = Path(args.screenshot)
                session.screenshot(target.with_name(f"{target.stem}-{name}{target.suffix}"), restore=True)

        try:
            # -- opening --------------------------------------------------------------------------
            session.open()
            state = session.wait_idle(args.open_timeout)
            opened = session.now()
            heap = session.heap()
            cells = json.loads(session.python(_CELLS))
            groups = cell_groups(cells)
            report.update(browser=f"{args.browser} {session.browser_version}", cross_origin_isolated=state["cross_origin_isolated"],
                          cells=len(cells), opening={"idle after [s]": opened, "heap [MiB]": round(heap)})
            print(f"{report['browser']}, {made_from.get('mode', '?')} mode, cross-origin isolated: {state['cross_origin_isolated']}", flush=True)
            print(f"opening: idle after {opened:.1f} s, heap {heap:.0f} MiB, {len(cells)} cells", flush=True)
            checks.check(state["cross_origin_isolated"] == (not args.no_isolation), "the page is cross-origin isolated exactly when its server sends the two headers")
            for name, size in (("nodes", 2), ("scan", 2), ("left out", 2)):
                checks.check(len(groups[name]) >= size, f"the notebook has the cells of '{name}'", f"found {sorted(groups[name])}")
            waiting = groups["nodes"] | groups["scan"] | groups["left out"]
            check_cells(checks, state, cells, waiting, "on opening")
            text = session.text()
            for needle in ("This page computes in your browser", "runs without a grid", "What a click costs", "named amplitudes"):
                checks.check(needle in text, f"the page says {needle!r}")
            symbolica_licence(checks, session, directory, made_from, text)
            built = setup_stages(session)
            checks.check(not built, "opening the page built nothing: no set-up stage has run (pp_hj.progress.setup_log())", str(built))
            without = args.block_graphs or args.stall_graphs or bool(args.manifest)
            feynman_graphs(checks, session, graphs, without, text, report, heap)
            stage("opened")
            if without:
                # the page without HEPKit is the page as it was: what it computes is tested without the block
                reader(checks, session, args, report)
                raise Finished
            costs = page_costs()[graphs is not None]

            # -- the two nodes of the QCD grid ---------------------------------------------------
            node_table = lambda state: "\n".join(  # noqa: E731 (what the cell of the node evaluation shows)
                state["cells"][cid]["text"] for cid, cell in cells.items() if "node_calc" in cell["defs"] and cid in state["cells"]
            )
            mark = state["events"]
            began = time.monotonic()
            session.click(NODES_BUTTON)
            first = session.wait_text(STANDS_STILL, 60)
            checks.ok(f"'{NODES_BUTTON}': a progress display after {first:.1f} s, while the cell computes")
            said = one_line(session.text())
            wanted = ["compiling the two-loop coefficient functions of g g > H g", ONCE_PER_VISIT, "in our measurements", "memory grows by about", STANDS_STILL]
            missing = [phrase for phrase in wanted if phrase not in said]
            checks.check(not missing, "while the coefficient functions of g g > H g compile, the display names them, says once per visit, what it took and that the page cannot update",
                         f"not on the page: {missing}")
            checks.check("Ancestor stopped" not in said, "no notice of marimo under the cell that is queued behind the computing one")
            stage("compiling")
            over = session.wait_text(SETUP_DONE, args.cell_timeout)
            compiled = time.monotonic() - began
            checks.ok(f"'{NODES_BUTTON}': the display says that the one-time set-up is done, {compiled:.1f} s after the click")
            state = session.wait_idle(args.cell_timeout, since=mark)
            took, heap = time.monotonic() - began, session.heap()
            report["nodes"] = {"idle after [s]": round(took, 1), "progress display after [s]": round(first, 1),
                               "set-up done after [s]": round(compiled, 1), "heap [MiB]": round(heap)}
            print(f"'{NODES_BUTTON}': idle after {took:.1f} s, heap {heap:.0f} MiB", flush=True)
            check_cells(checks, state, cells, groups["scan"] | groups["left out"], "after the first button")
            checks.check(abs(heap / 1024 - gib(costs["nodes"])) <= 0.1,
                         f"the first button brought the WebAssembly memory to {heap:.0f} MiB, the {costs['nodes']} its note quotes, to 0.1 GiB")
            table = one_line(node_table(state))
            checks.check("one-time set-up" in table and "One-time set-up of this call: compiled the two-loop coefficient functions of g g > H g in" in table
                         and f"({ONCE_PER_VISIT})" in table,
                         "the table of the nodes says what part of its seconds was one-time set-up, and names it", table[-400:])
            built = setup_stages(session)
            report["nodes"]["set-up stages"] = built
            two_loop = [stage for stage in built if stage[1] == 2]
            checks.check(two_loop == [("coefficients", 2, "g g > H g")], "the first button built the two-loop coefficient functions of g g > H g and nothing else of two loops", str(built))

            first_click = took

            # -- the W and Z scan -----------------------------------------------------------------
            mark = state["events"]
            began = time.monotonic()
            session.click(SCAN_BUTTON)
            first = session.wait_text("building the electroweak engine", 60)
            checks.ok(f"'{SCAN_BUTTON}': a progress display after {first:.1f} s, while the cell computes")
            said = one_line(session.text())
            wanted = ["building the electroweak engine, whose projection onto the form factors is compiled first", ONCE_PER_VISIT, "in our measurements", STANDS_STILL]
            missing = [phrase for phrase in wanted if phrase not in said]
            checks.check(not missing, "while the electroweak engine is built, the display names it, says once per visit, what it took and that the page cannot update",
                         f"not on the page: {missing}")
            stage("engine")
            session.wait_text(SETUP_DONE, 120)
            engine = time.monotonic() - began
            checks.ok(f"'{SCAN_BUTTON}': the display says that the one-time set-up is done, {engine:.1f} s after the click")
            session.wait_text("W bosons, two loops", 120)
            live = time.monotonic() - began
            if args.interrupt:
                interrupt(checks, session, mark, report)
                mark = session.state()["events"]
                began = time.monotonic()
                session.click(SCAN_BUTTON)
            state = session.wait_idle(args.cell_timeout, since=mark)
            took, heap = time.monotonic() - began, session.heap()
            report["scan"] = {"idle after [s]": round(took, 1), "progress display after [s]": round(first, 1),
                              "set-up done after [s]": round(engine, 1), "live progress after [s]": round(live, 1), "heap [MiB]": round(heap)}
            print(f"'{SCAN_BUTTON}': idle after {took:.1f} s, heap {heap:.0f} MiB", flush=True)
            check_cells(checks, state, cells, groups["left out"], "after both buttons")
            stage("both")
            built = setup_stages(session)
            report["scan"]["set-up stages"] = built
            checks.check([stage for stage in built if stage[1] == 2] == [("coefficients", 2, "g g > H g"), ("electroweak engine", 2, "")],
                         "the scan built the electroweak engine, once, and nothing else of two loops", str(built))

            # -- the numbers ----------------------------------------------------------------------
            numbers = json.loads(session.python(_VALUES))
            report["numbers"] = numbers
            seen = state["cells"]
            checks.check(numbers["build"]["platform"] == "webassembly" and numbers["threads"] == 1 and not numbers["warnings"],
                         "the page runs the WebAssembly build on one thread, without a warning", f"{numbers['build']}, {numbers['warnings']}")
            wrong = {k: (numbers["inputs"].get(k), v) for k, v in reference["inputs"]["values"].items() if numbers["inputs"].get(k) != v}
            checks.check(not wrong, f"the calculator's inputs: {len(reference['inputs']['values'])} values bit for bit as in the native build", str(wrong))
            wrong = {k: (numbers.get("ggh", {}).get(k), v) for k, v in reference["ggh"]["values"].items() if numbers.get("ggh", {}).get(k) != v}
            checks.check(not wrong, "g g > H: 4 values bit for bit as in the native build", str(wrong))
            table = "\n".join(seen[cid]["text"] for cid, cell in cells.items() if "ggh" in cell["refs"] and cid in seen)
            shown(checks, "g g > H", table, list(reference["ggh"]["values"].values()), range(7, 8))

            nodes, case = numbers.get("nodes"), cases["two-loop QCD at shipped nodes, g g > H g"]
            if checks.check(nodes is not None and nodes["process"] == case["process"] and close(nodes["s"], case["s"]) and close(nodes["t"], case["t"]),
                            "the node cell evaluated the two nodes of the reference", str(nodes)[:300]):
                compare(checks, "two-loop QCD at the two nodes", nodes, case, case["exact"])
                table = "\n".join(seen[cid]["text"] for cid, cell in cells.items() if "node_calc" in cell["defs"] and cid in seen)
                shown(checks, "two-loop QCD at the two nodes", table, [v for term in nodes["values"].values() for v in term], range(3, 10))
            series = "\n".join(seen[cid]["text"] for cid, cell in cells.items() if "nodes_s" in cell["refs"] and "node_calc" not in cell["defs"] and cid in seen)
            checks.check("Laurent series" in series and "poles cancel" in series, "the Laurent series of ytqcd is shown and its poles cancel", series[:200])

            scan, case = numbers.get("ew"), cases.get("the notebook's W and Z scan, g g > H g")
            if case is None:
                checks.fail("reference.json has no case 'the notebook's W and Z scan, g g > H g' (make_reference.py)")
            elif checks.check(scan is not None and scan["s"] == case["s"] and scan["t"] == case["t"], "the scan evaluated the points of the reference", str(scan)[:300]):
                compare(checks, "the W and Z scan", scan, case, case["exact"])
            figures = [cid for cid, cell in cells.items() if "ew" in cell["refs"] and seen.get(cid, {}).get("figure")]
            checks.check(bool(figures), "the figure of the W and Z scan is drawn")

            # -- the same subprocess again: nothing is built twice -------------------------------
            # (the button runs its cells when a control has changed: another precision target is
            # another calculator, which finds the coefficient functions compiled)
            built = setup_stages(session)
            mark = state["events"]
            began = time.monotonic()
            choice = session.page.locator("select", has=session.page.locator("option", has_text=OTHER_TARGET))
            choice.first.select_option(label=OTHER_TARGET, timeout=30000)
            session.click(NODES_BUTTON)
            state = session.wait_idle(args.cell_timeout, since=mark)
            again = time.monotonic() - began
            report["nodes again"] = {"idle after [s]": round(again, 1)}
            print(f"precision target {OTHER_TARGET}, '{NODES_BUTTON}': idle after {again:.1f} s", flush=True)
            check_cells(checks, state, cells, groups["left out"], "after the first button was pressed for another precision target")
            target_shown = f"target {page_number(OTHER_TARGET_VALUE, 1)}"
            checks.check(setup_stages(session) == built and "set-up" not in node_table(state) and target_shown in one_line(node_table(state)),
                         f"a later click on '{NODES_BUTTON}' (g g → H g with another calculator) builds nothing again",
                         f"set-up stages {setup_stages(session)}, the table says {one_line(node_table(state))[-300:]!r}")
            checks.check(again < 0.6 * first_click, "that click is much shorter than the first", f"{again:.1f} s after {first_click:.1f} s")

            # -- the controls: another subprocess -----------------------------------------------
            mark = state["events"]
            began = time.monotonic()
            choice = session.page.locator("select", has=session.page.locator("option", has_text=OTHER_LABEL))
            choice.first.select_option(label=OTHER_LABEL, timeout=30000)
            session.click(NODES_BUTTON)
            state = session.wait_idle(args.cell_timeout, since=mark)
            took = time.monotonic() - began
            report["controls"] = {"idle after [s]": round(took, 1)}
            print(f"subprocess {OTHER_LABEL}, '{NODES_BUTTON}': idle after {took:.1f} s", flush=True)
            check_cells(checks, state, cells, groups["left out"], "after another subprocess was chosen")
            other = json.loads(session.python(_VALUES)).get("nodes") or {}
            table = node_table(state)
            # its own coefficient functions, compiled by this click: a small set, which the table
            # names when the compilation took long enough to matter (half a second)
            log = json.loads(session.python(_SETUP_LOG))
            own = [stage for stage in log if (stage["kind"], stage["loops"], stage["subject"]) == ("coefficients", 2, "q g > H q")]
            named = "One-time set-up of this call: compiled the two-loop coefficient functions of q g > H q in" in one_line(table)
            checks.check(len(own) == 1 and named == (own[0]["seconds"] >= 0.5),
                         f"the first evaluation of {OTHER_LABEL} compiled its own coefficient functions, once"
                         + (f" ({own[0]['seconds']:.1f} s{', which its table names' if named else ''})" if len(own) == 1 else ""),
                         f"{own}; the table says {one_line(table)[-400:]!r}")
            report["controls"]["set-up stages"] = [(stage["kind"], stage["loops"], stage["subject"], round(stage["seconds"], 2)) for stage in log]
            values = [v for term in other.get("values", {}).values() for v in term]
            good = other.get("process") == OTHER_PROCESS and values and all(math.isfinite(v) for v in values) and all(f is None for f in other["failures"])
            checks.check(bool(good) and OTHER_LABEL in table, f"the controls drive the node cells: {OTHER_LABEL} at the two nodes", str(other)[:300])
            if good:
                shown(checks, f"{OTHER_LABEL} at the two nodes", table, values, range(3, 10))

            reader(checks, session, args, report)
        except Finished:
            pass
        except Failed as failure:
            checks.fail(str(failure))
        except Exception as error:  # noqa: BLE001 (Playwright's own errors: report them with the state of the page)
            checks.fail(f"{type(error).__name__}: {str(error)[:800]}")
        report["hosts"] = session.hosts()
        report["wheels requested"] = sorted({url for url in session.requests if url.split("?")[0].endswith(".whl")})
        by_host: dict[str, int] = {}
        for url, size in session.received.items():
            host = urlparse(url).netloc or urlparse(url).scheme
            by_host[host] = by_host.get(host, 0) + size
        report["received per host [bytes]"] = dict(sorted(by_host.items(), key=lambda item: -item[1]))
        report["seconds"] = session.now()
        try:
            report["page_cells"] = session.state()["cells"]
            if args.screenshot:
                session.screenshot(Path(args.screenshot))
        except Exception as error:  # noqa: BLE001
            checks.fail(f"the page could not be read at the end: {type(error).__name__}: {str(error)[:300]}")
    return checks, report


class Finished(Exception):
    """The run ends here, as planned (a run that tests one thing only)."""


def reader(checks: Checks, session: Session, args: argparse.Namespace, report: dict) -> None:
    """The page as a reader sees it at the end: no advice a browser cannot follow, no error on
    the console, no uncaught exception, every request answered. Requests that the test refused
    on purpose, and what the browser logs about them, are not the page's."""
    text = session.text()
    found = [needle for needle in FORBIDDEN if needle in text]
    checks.check(not found, "the outputs advise nothing a browser cannot do and report no missing grid", f"the page shows {found}")
    # what the browser logs about a request the test refused, or answered with a 404, on purpose
    refused = ("net::ERR_FAILED", "status of 404") if args.block_graphs or args.stall_graphs or args.manifest else ()
    errors = [m["text"][:300] for m in session.console if m["type"] == "error" and not any(mark in m["text"] for mark in refused)]
    checks.check(not errors, "no error on the browser console" + (" (the refused requests aside)" if refused else ""), "; ".join(errors[:5]))
    checks.check(not session.page_errors, "no uncaught exception in the page", "; ".join(session.page_errors[:5]))
    lost = [f"{r['url']} ({r['failure']})" for r in session.failed_requests if r["url"] not in session.blocked]
    # (a request the test leaves without an answer is neither failed nor answered)
    # A self-contained page asks its own package index (packages/index/) for every package and
    # gets a 404 for those that come from its lock file: marimo's way, not a missing file.
    lookups = [r for r in session.bad_responses if args.offline and r["status"] == 404 and "/packages/index/" in r["url"]]
    lost += [f"{r['url']} (HTTP {r['status']})" for r in session.bad_responses if r not in lookups and r["url"] not in session.blocked]
    checks.check(not lost, "every request of the page was answered" + (f" ({len(lookups)} lookup(s) in the page's own package index aside)" if lookups else ""), "; ".join(lost[:5]))
    if args.offline:
        elsewhere = [url for url in session.blocked if not url.startswith(session.origin)]
        checks.check(not elsewhere, "the self-contained page asked no other host for anything", "; ".join(elsewhere[:5]))
    report["largest heap [MiB]"] = round(max(session.heap_seen))


def interrupt(checks: Checks, session: Session, mark: int, report: dict) -> None:
    """Press marimo's interrupt button while the W and Z scan evaluates its points; the scan
    must stop within seconds and leave the notebook usable (the caller starts it again)."""
    button = session.page.locator('[data-testid="interrupt-button"]')
    if not checks.check(button.count() > 0, "the page has marimo's interrupt button (an edit-mode page)"):
        return
    began = time.monotonic()
    button.first.click(timeout=10000)
    state = session.wait_idle(60, since=mark)
    took = time.monotonic() - began
    report["interrupt"] = {"idle after [s]": round(took, 2)}
    cancelled = [cid for cid, cell in state["cells"].items() if cell.get("outcome") == "cancelled"]
    checks.check(bool(cancelled) and took < 30, f"the interrupt button stopped the scan after {took:.1f} s",
                 f"cells cancelled: {cancelled}, idle after {took:.1f} s")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("directory", nargs="?", default="dist/notebook")
    parser.add_argument("--browser", choices=["chromium", "firefox", "webkit"], default="chromium")
    parser.add_argument("--mode", choices=["run", "edit"], default="run")
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--no-graphs", action="store_true")
    parser.add_argument("--block-graphs", action="store_true")
    parser.add_argument("--stall-graphs", action="store_true")
    parser.add_argument("--manifest", choices=["missing", "refused"])
    parser.add_argument("--hepkit-wheels", help="with --offline: the directory the export takes HEPKit's wheels from, instead of PyPI")
    parser.add_argument("--wheel", help="the wheel to export with (default: the one in dist)")
    parser.add_argument("--no-export", action="store_true")
    parser.add_argument("--no-isolation", action="store_true")
    parser.add_argument("--interrupt", action="store_true")
    parser.add_argument("--install-browser", action="store_true", help="let Playwright download the browser first if it is missing")
    parser.add_argument("--keep-ld-library-path", action="store_true", help="start the browser (and that of a self-contained export) with this process's LD_LIBRARY_PATH")
    parser.add_argument("--screenshot")
    parser.add_argument("--screenshot-stages", action="store_true")
    parser.add_argument("--report")
    parser.add_argument("--timeout", type=float, default=1500)
    parser.add_argument("--open-timeout", type=float, default=600, help="seconds for the page to load and run its first cells")
    parser.add_argument("--cell-timeout", type=float, default=600, help="seconds for the cells of one button")
    args = parser.parse_args(argv)

    directory = Path(args.directory).resolve()
    if args.interrupt and (args.mode != "edit" or args.no_isolation):
        parser.error("--interrupt needs --mode edit and the isolation headers")
    without = [bool(args.block_graphs), bool(args.stall_graphs), bool(args.manifest)]
    if any(without) and (args.no_graphs or args.interrupt or sum(without) > 1):
        parser.error("--block-graphs, --stall-graphs and --manifest each test the page that cannot get HEPKit, and nothing else")
    if args.screenshot_stages and not args.screenshot:
        parser.error("--screenshot-stages needs --screenshot FILE")
    if not args.no_export:
        command = [sys.executable, str(HERE / "export_notebook.py"), str(directory), "--if-needed", "--mode", args.mode]
        command += ["--offline"] * args.offline + (["--wheel", args.wheel] if args.wheel else []) + ["--install-browser"] * args.install_browser
        command += ["--no-graphs"] * args.no_graphs + (["--hepkit-wheels", args.hepkit_wheels] if args.hepkit_wheels else [])
        command += ["--keep-ld-library-path"] * args.keep_ld_library_path
        if subprocess.run(command, check=False).returncode != 0:
            return 1
    manifest = directory / "pp_hj-page.json"
    if not (directory / "index.html").is_file() or not manifest.is_file():
        print(f"just wasm-notebook-test: no page of `just wasm-notebook` in {directory}", file=sys.stderr)
        return 2
    exported = json.loads(manifest.read_text())
    made_from, graphs = exported["made_from"], exported.get("graphs")
    if made_from["mode"] != args.mode or (args.offline and not made_from["offline"]) or (graphs is None) != args.no_graphs:
        print(f"just wasm-notebook-test: {directory} holds a {made_from['mode']}-mode page"
              f"{' with its runtime from a CDN' if not made_from['offline'] else ''}"
              f"{' without Feynman graphs' if graphs is None else ''}, not what was asked for", file=sys.stderr)
        return 2
    try:
        import playwright  # noqa: F401
    except ImportError:
        print(f"just wasm-notebook-test: Playwright is not installed in {sys.executable}: run this through `just wasm-notebook-test`", file=sys.stderr)
        return 2
    if args.install_browser:
        subprocess.run([sys.executable, "-m", "playwright", "install", args.browser], check=True)

    print(f"testing {directory} (wheel {made_from['wheel']['name']}, sha256 {made_from['wheel']['sha256'][:16]}…, marimo {made_from['marimo']})", flush=True)
    try:
        checks, report = run(args, directory, made_from, graphs)
    except Failed as failure:
        print(f"just wasm-notebook-test: {failure}", file=sys.stderr)
        return 1
    report["failures"] = checks.failures
    report["checks"] = checks.notes
    if args.report:
        Path(args.report).parent.mkdir(parents=True, exist_ok=True)
        Path(args.report).write_text(json.dumps(report, indent=1) + "\n")
    print(f"requests per host: {report.get('hosts')}")
    opening, heap = report.get("opening", {}), report.get("largest heap [MiB]")
    summary = f"idle {opening.get('idle after [s]', '?')} s after opening, largest heap {heap if heap is not None else '?'} MiB, {report.get('seconds')} s in all"
    if checks.failures:
        print(f"FAILED ({len(checks.failures)} of {len(checks.failures) + len(checks.notes)} checks): {report.get('browser', args.browser)}, {summary}")
        for failure in checks.failures:
            print(f"  - {failure}")
        return 1
    print(f"PASSED ({len(checks.notes)} checks): {report.get('browser', args.browser)}, {summary}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
