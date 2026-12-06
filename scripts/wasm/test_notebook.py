#!/usr/bin/env python3
"""Test the page of `just wasm-notebook` in a headless browser: `just wasm-notebook-test`.

    python scripts/wasm/test_notebook.py [DIRECTORY] [--browser chromium|firefox|webkit] [--mode edit|run]
                                         [--offline] [--no-graphs] [--block-graphs] [--stall-graphs]
                                         [--manifest missing|refused]
                                         [--visits N [--stale] [--new-worker]] [--storage unavailable|unanswered|full]
                                         [--color-scheme light|dark]
                                         [--no-export] [--no-isolation] [--service-workers block] [--subpath PATH]
                                         [--interrupt] [--off-nodes]
                                         [--screenshot FILE [--screenshot-stages]] [--report FILE]
                                         [--timeout SECONDS]

    DIRECTORY        the exported page (default dist/notebook). Unless --no-export, it is exported
                     first when it is not the page of the wheel and the notebook as they are
                     (scripts/wasm/export_notebook.py --if-needed, with --mode and --offline).
    --browser        chromium (default), firefox or webkit, as Playwright provides them
    --mode           edit (default): the editable page, which `just wasm-notebook` exports by
                     default; run: the page of `just wasm-notebook --mode run`
    --color-scheme   the theme the browser asks for, as a visitor's system does: light (default)
                     or dark. The page must follow it, and none of pp_hj's outputs may be in the
                     ink or on the ground of the other theme (see "The two themes" below)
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
    --visits         visit the page this many times in one browser context, which is one browser
                     profile: its storage lasts from visit to visit (default 1). The first visit
                     is the test below. Every later visit must find in the browser's storage what
                     the visits before it compiled, read it at its first clicks and compile
                     nothing, say so in its notes, and give the values of the first visit
    --stale          with --visits 2 or more: before the second visit the storage is given a file
                     that no visit used for 31 days, and a file of the first visit is aged to 29
                     days. The second visit must remove the first from the storage and keep the
                     second, whose time in the storage is that of this visit once it was loaded
    --storage        the browser's storage fails for the page's own database. unavailable: the
                     database cannot be opened; unanswered: opening it is never answered, and the
                     page must stop waiting. Either way the page must pass as otherwise, compile
                     at every visit and say that this browser does not keep what it compiles.
                     full: every write is refused (QuotaExceededError); the page must pass and
                     say that a write to the storage failed
    --new-worker     with --visits 2 or more, an edit-mode page and --no-isolation: from the second
                     visit on the host delivers another version of the page's service worker. It
                     must take over while the page stays isolated and is not loaded again
    --no-isolation   serve without the two cross-origin isolation headers, as a static host does.
                     An edit-mode page must then isolate itself: register its service worker, load
                     itself again, once, and be isolated from then on (at a later visit at once)
    --service-workers   block: the browser allows no service worker (as some private windows, or
                     a policy). With --no-isolation an edit-mode page must then work as it is,
                     without loading itself again, and say that it cannot interrupt
    --subpath        serve the page as a static host does, with Python's own server
                     (`python3 -m http.server`, which sends no isolation headers) and below this
                     path of it, such as /pp_hj/ (GitHub Pages serves a project's page so)
    --interrupt      also press marimo's interrupt button during the W and Z scan (an edit-mode
                     page that is cross-origin isolated, by its host or by its service worker) and
                     check that the scan stops
    --off-nodes      an edit-mode page: at the end of the last visit, change the points of the
                     node cell to points that are not nodes (990 GeV for 999 GeV, then 995 GeV)
                     and run the cell each time, as a visitor would. The cell makes a new
                     calculator at every run: the first run must build the two-loop transport
                     kernel (once in this browser where the storage works, else once per visit
                     of the page), and the second must build nothing and be much shorter
                     (minutes more: the kernel takes 60 to 90 s). With --visits 2 or more the
                     same at the end of the first visit too, which must leave the kernel in the
                     browser's storage; the last visit's first run must then read it instead
                     of building it, be shorter by most of the construction, and give the
                     values of the first visit at a point off the nodes, bit for bit
    --screenshot     a PNG of the whole page at the end
    --screenshot-stages   with --screenshot FILE.png: also the page as a visitor sees it on the
                     way: FILE-opened.png (idle after opening), FILE-compiling.png (the first
                     click, while its coefficient functions compile), FILE-engine.png (the scan,
                     while its engine is built) and FILE-both.png (after both buttons)
    --report         what was measured and seen, as JSON
    --timeout        deadline of the whole test in seconds (default 1500, 400 more for every
                     visit after the first, 600 more with --off-nodes and 300 more with both);
                     the process ends with
                     exit code 124 when it expires

It needs Playwright in this Python and a browser Playwright can start (`just wasm-notebook-test`
installs both; with PLAYWRIGHT_BROWSERS_PATH set, the browsers found there are used).

What it does, in one browser page:

1. It serves DIRECTORY from a thread on 127.0.0.1 (a free port, the server of
   scripts/wasm/serve_notebook.py with its headers) and opens the page.
   Cross-origin isolation. A page whose host sends the two headers is isolated, and an
   edit-mode page then registers no service worker. Without the headers a run-mode page is not
   isolated; an edit-mode page isolates itself (scripts/wasm/pp_hj-isolation.js): at the first
   visit it is loaded twice, the second time through its worker, and never more often; the
   requests the first load had open are ended by the second, and are not the page's failures.
   The notice under the title must say what holds: that the notebook can be edited and that ■
   stops an evaluation, or that it cannot on this page, or (run mode) that there is no
   interrupt button.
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
   first click of each kind builds something once, and the page must say so: while it is built
   the display names it (the coefficient functions with their subprocess, the electroweak
   engine), says that it is built once in this browser (once per visit of the page where the
   browser's storage does not keep it) and that the page cannot update meanwhile; then that the
   one-time set-up is done; and the table of the nodes says what part of its seconds was
   set-up. The log must hold exactly what the clicks needed.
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
6. The compiled evaluators between visits. The page keeps pp_hj's evaluator cache directory in
   the browser's storage (IndexedDB; example/_display.py, `restore_evaluators` and
   `keep_evaluators`). When the page opens, the directory must be mounted on the storage and
   filled without an error; the cells that compute must depend on the cell that does it, in
   marimo's dataflow; pp_hj must be told that the cache is kept; and the notice under the
   title and the notes under the buttons must say that the page keeps what it compiles. After
   each button the storage must hold the files of the directory, with their times. marimo has
   a database of its own in the same storage (its working directory, /marimo): nothing may be
   written there. With --visits, --stale and --storage: as said above.
7. The page as a reader sees it: no text that advises what a browser cannot do, no console
   error, no uncaught exception, no failed request.
8. Symbolica's licence. The page runs Symbolica, compiled into the wheel: the export must hold
   the licence file of the wheel (licenses/symbolica/License.md), the server must deliver it, and
   the page must say in a visible sentence that it runs Symbolica and that Symbolica has its own
   licence, with links to the file and to https://symbolica.io/license/.
9. The two themes. marimo must show the theme the browser asks for (--color-scheme). What
   pp_hj draws must read on that theme's ground: the texts of its tables and badges against
   the ground behind them, the lines and labels of every Feynman graph (the computed colours
   of the elements, in each tab of the catalogue), and the charts, which are canvases: no
   opaque pixel of one may be near the page's ground in luminance, and a chart must have no
   ground of its own. On an edit-mode page the theme must also be a setting a visitor can
   change: the page's configuration names the system's theme and does not override it.
10. An editable page (edit mode). It must offer nothing that a static page cannot do: its
   mount configuration overrides marimo's AI features, Copilot, the language servers, the
   ways to share the notebook and the pairing with an agent, and marimo's menu has no such
   entry. Before a button is pressed the test changes the cell that
   nearly every other cell depends on (the calculator's) and runs it: the cells that depend on
   it must run again, nothing may be built and neither long cell may start. Then it saves, as
   a visitor would (Ctrl-S): marimo keeps a copy in the browser (the address, the site's
   storage, its own database). With --visits 2 the second visit opens that address: it must
   show the notebook as it was published, as the page says. marimo's kernel writes every
   mount of the page back to the browser's storage after an operation of its file panel:
   the test makes that call after the scan, and the storage of the evaluators must then hold
   what the directory holds, and marimo's own database its notebook only.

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
import io
import json
import math
import os
import re
import socket
import struct
import subprocess
import sys
import tempfile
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
NODE_NAMES = {"node_calc", "nodes_s", "nodes_t", "series"}
SCAN_NAMES = {"ew"}
LEFT_OUT_NAMES = {"scan"}
# The name the cell defines that mounts pp_hj's evaluator cache directory on the browser's storage
# and fills it: the cells that compute must depend on it.
EVALUATORS_NAME = "evaluators"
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
# What the notice under the title says of the page's mode and of its interrupt (example/_display.py,
# `title` and `_editing`).
EDITABLE = "The notebook can be edited"
STOPS = "■ above it stops a running evaluation within about a second"
CANNOT_STOP = "■ above it cannot stop an evaluation on this page"
NOT_KEPT_EDITS = "Edits are not kept between visits: the page opens as it was published every time"
NO_BUTTON = "a page in marimo's run mode has no interrupt button"
# ... and of a page that could not read its manifest, where its mode stands: it names neither.
EITHER_MODE = "unless the page shows marimo's ■"
# The service worker of an edit-mode page (scripts/wasm/export_notebook.py puts it there), the
# attribute in which the page's script says what became of the isolation, and what it says while
# it is not done.
ISOLATION_WORKER = "pp_hj-isolation.js"
ISOLATION_STATE = "document.documentElement.dataset.ppHjIsolation ?? null"
ISOLATION_PENDING = ("waiting", "reloading")
# How a browser names a request that the page's second load ended.
ABORTED = ("net::ERR_ABORTED", "NS_BINDING_ABORTED", "cancelled", "Load request cancelled")
# The comment the test adds to a cell, as a visitor's edit.
VISITORS_EDIT = "# edited by a visitor of the page"
# --off-nodes: how the second line of the node cell starts, the first of its two energies as the
# notebook has it (a node of the shipped QCD grid), and the energies a visitor puts in its place,
# one after the other (GeV; no node within 9 GeV of them).
OFF_NODES_LINE, OFF_NODES_PUBLISHED, OFF_NODES_ROOTS = "nodes_s = np.array([", "999.0", ("990.0", "995.0")
# The least contrast (WCAG) of a text of pp_hj's against the ground behind it, and of a line or
# a mark: below them it is in the ink of the other theme. (The faintest text of the tables has
# 3.0 on white; the series colours have 2.9 or more on marimo's dark ground.)
TEXT_CONTRAST, MARK_CONTRAST = 2.9, 2.4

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
  // a chart: in the output itself, or in the shadow tree of the element marimo draws it in
  const drawn = (root) => !!root && (!!root.querySelector('canvas, svg.marks, .vega-embed') || [...root.querySelectorAll('marimo-mime-renderer')].some((e) => drawn(e.shadowRoot)));
  for (const cell of document.querySelectorAll('.marimo-cell')) {
    const area = cell.querySelector('.output-area');
    cells[cell.dataset.cellId] = {
      shown: !!area, text: (area?.innerText ?? '').trim(),
      figure: drawn(area),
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

# Shared by the two scripts below: a CSS colour as sRGB with its alpha (whatever its syntax: the
# browser paints it), the ground behind an element (the backgrounds of its ancestors over the
# page's, shadow trees crossed), and the contrast of two colours (WCAG).
_COLOURS = r"""
  const probe = document.createElement('canvas'); probe.width = probe.height = 1;
  const paint = probe.getContext('2d', {willReadFrequently: true});
  const rgba = (colour) => { paint.clearRect(0, 0, 1, 1); paint.fillStyle = '#000'; paint.fillStyle = colour; paint.fillRect(0, 0, 1, 1); const d = paint.getImageData(0, 0, 1, 1).data; return [d[0], d[1], d[2], d[3] / 255]; };
  const over = (top, below) => { const a = top[3]; return [0, 1, 2].map((k) => top[k] * a + below[k] * (1 - a)).concat([1]); };
  const parent = (element) => element.parentElement ?? element.getRootNode()?.host ?? null;
  const page = (() => { for (const e of [document.body, document.documentElement]) { const c = rgba(getComputedStyle(e).backgroundColor); if (c[3] > 0) return over(c, [255, 255, 255, 1]); } return [255, 255, 255, 1]; })();
  const ground = (element) => { const layers = []; for (let e = element; e; e = parent(e)) { const c = rgba(getComputedStyle(e).backgroundColor); if (c[3] > 0) layers.push(c); } return layers.reverse().reduce((below, top) => over(top, below), page); };
  const luminance = (c) => { const [r, g, b] = [0, 1, 2].map((k) => { const v = c[k] / 255; return v <= 0.04045 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4; }); return 0.2126 * r + 0.7152 * g + 0.0722 * b; };
  const contrast = (a, b) => { const [x, y] = [luminance(a), luminance(b)]; return (Math.max(x, y) + 0.05) / (Math.min(x, y) + 0.05); };
  const hex = (c) => '#' + [0, 1, 2].map((k) => Math.round(c[k]).toString(16).padStart(2, '0')).join('');
"""

# The inks of pp_hj's own outputs that a reader sees now (the `.pphj` blocks: its tables, with the
# Feynman graphs of the catalogue): of every text the colour, the ground behind it and their
# contrast; of every line, filled shape and label of a graph the same. Returned: how many of
# each, the least contrast, and the worst few.
_INKS = "() => {" + _COLOURS + r"""
  const texts = [], marks = [];
  const seen = (element) => element.getClientRects().length > 0;
  const blocks = [];
  const visit = (root) => { for (const e of root.querySelectorAll('.pphj')) if (seen(e)) blocks.push(e); for (const e of root.querySelectorAll('*')) if (e.shadowRoot) visit(e.shadowRoot); };
  visit(document);
  for (const block of blocks) {
    for (const element of block.querySelectorAll('*')) {
      if (!seen(element) || element.closest('svg') || element.tagName === 'STYLE') continue;
      const own = [...element.childNodes].some((n) => n.nodeType === 3 && n.textContent.trim());
      if (!own) continue;
      const style = getComputedStyle(element), below = ground(element);
      const ink = over(rgba(style.color), below);
      texts.push({what: element.textContent.trim().slice(0, 40), ink: hex(ink), ground: hex(below), contrast: contrast(ink, below)});
    }
    for (const svg of block.querySelectorAll('td.graph svg')) {
      if (!seen(svg)) continue;
      const below = ground(svg);
      for (const element of svg.querySelectorAll('path, line, circle, ellipse, rect, polygon, polyline, use, text, mtext')) {
        if (element.closest('defs, symbol')) continue;
        const style = getComputedStyle(element);
        const sample = (kind, colour, opacity) => { const c = rgba(colour); c[3] *= opacity; if (c[3] <= 0) return; const ink = over(c, below); marks.push({what: `${kind} of <${element.tagName.toLowerCase()}>`, ink: hex(ink), ground: hex(below), contrast: contrast(ink, below)}); };
        const all = Number(style.opacity);
        if (element.tagName.toLowerCase() === 'mtext') { sample('label', style.color, all); continue; }
        if (style.stroke !== 'none' && parseFloat(style.strokeWidth) > 0) sample('stroke', style.stroke, all * Number(style.strokeOpacity));
        const name = element.tagName.toLowerCase();
        if (style.fill !== 'none' && name !== 'line' && name !== 'polyline') sample(name === 'text' ? 'label' : 'fill', style.fill, all * Number(style.fillOpacity));
      }
    }
  }
  const brief = (samples) => ({count: samples.length, least: samples.length ? Math.min(...samples.map((s) => s.contrast)) : null,
                               worst: [...samples].sort((a, b) => a.contrast - b.contrast).slice(0, 4), inks: [...new Set(samples.map((s) => s.ink))].slice(0, 24)});
  return {page: hex(page), page_luminance: luminance(page), body: document.body.className, blocks: blocks.length, texts: brief(texts), marks: brief(marks)};
}
"""

# The charts a reader sees now. example/_display.py draws each for a light ground and for a dark
# one and the page shows one of them; marimo draws it on a canvas (in the shadow tree of the
# element that holds the specification). Of the one that is shown: the
# inks its specification names (of its texts, and of the faint lines of its axes and grid) with
# their contrast against the page's ground, and what was painted: the share of the canvas that
# nothing was drawn on (a chart without a ground of its own lets the page's show through), and
# the colours of the pixels (those at least half opaque) whose contrast with the ground is below
# `limit`, which may only be the faint lines.
_CHARTS = "(limit) => {" + _COLOURS + r"""
  const charts = [];
  for (const chart of document.querySelectorAll('.output-area .pphj-chart')) {
    const variants = [...chart.children].filter((e) => e.tagName === 'DIV');
    const shown = variants.filter((e) => e.getClientRects().length > 0);
    const row = {variants: variants.map((e) => e.className), shown: shown.map((e) => e.className)};
    charts.push(row);
    if (shown.length !== 1) continue;
    const renderer = shown[0].querySelector('marimo-mime-renderer');
    let config = {};
    try { let spec = JSON.parse(renderer.dataset.data); if (typeof spec === 'string') spec = JSON.parse(spec); config = spec.config ?? {}; } catch (error) { row.error = String(error); continue; }
    const canvas = renderer.shadowRoot?.querySelector('canvas') ?? shown[0].querySelector('canvas');
    if (!canvas || !canvas.width || !canvas.height) { row.error = 'no canvas'; continue; }
    const below = ground(canvas);
    const named = (colour) => (colour ? {ink: colour, contrast: contrast(over(rgba(colour), below), below)} : null);
    row.background = config.background ?? null;
    row.texts = {axis_labels: named(config.axis?.labelColor), axis_titles: named(config.axis?.titleColor), legend: named(config.legend?.labelColor),
                 title: named(config.title?.color), subtitle: named(config.title?.subtitleColor)};
    const faint = [config.axis?.gridColor, config.axis?.domainColor, config.axis?.tickColor].filter(Boolean).map((colour) => rgba(colour));
    row.faint = faint.map(hex);
    let data;
    try { data = canvas.getContext('2d').getImageData(0, 0, canvas.width, canvas.height).data; }
    catch (error) { row.error = String(error); continue; }
    let empty = 0, drawn = 0, low = 0, other = 0;
    const others = {};
    for (let i = 0; i < data.length; i += 4) {
      if (data[i + 3] === 0) { empty += 1; continue; }
      if (data[i + 3] < 128) continue;
      drawn += 1;
      const pixel = [data[i], data[i + 1], data[i + 2]];
      if (contrast(pixel, below) >= limit) continue;
      low += 1;
      if (faint.some((f) => Math.abs(f[0] - pixel[0]) + Math.abs(f[1] - pixel[1]) + Math.abs(f[2] - pixel[2]) <= 24)) continue;
      other += 1;
      others[hex(pixel)] = (others[hex(pixel)] ?? 0) + 1;
    }
    Object.assign(row, {width: canvas.width, height: canvas.height, empty: empty / (data.length / 4), drawn, low, other, ground: hex(below),
                        others: Object.entries(others).sort((a, b) => b[1] - a[1]).slice(0, 5)});
  }
  return charts;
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

# pp_hj's log of set-up stages in the page: what has been built or read so far, in order.
_SETUP_LOG = """
import json
import pp_hj
json.dumps(pp_hj.progress.setup_log())
"""

# What a display says while a set-up stage runs in the page, and when it is over (pp_hj.progress).
STANDS_STILL = "the page cannot update until it is done"
ONCE_PER_VISIT = "once per visit of the page"
ONCE_IN_BROWSER = "once in this browser"
SETUP_DONE = "one-time set-up done in"
# What a set-up stage says of a two-loop transport kernel read from the evaluator cache, and how
# the name of its file begins (crates/pp_hj/src/masters/kernel_file.rs).
KERNEL_READ = "read the two-loop transport kernel from the evaluator cache"
KERNEL_FILE = "transport-kernel-qcd-2l-"

# What the page says of its compiled evaluators and the browser's storage (example/_display.py:
# `_first_clicks` under the title, `node_cost` and `scan_cost` under the buttons).
KEEPS = "The page keeps what it compiles in this browser"
HAS_KEPT = "This browser has kept what this visit compiled"
FOUND = "This browser has kept what an earlier visit compiled"
NOT_KEPT = "This browser does not keep what the page compiles"
UNKEPT = "A write to the browser's storage failed"
NODES_KEEP = "The page keeps them in this browser, and a later visit reads them in about half a second"
NODES_READ = "This browser kept the compiled two-loop coefficient functions of g g → H g from an earlier visit"
NODES_NOT_KEPT = "This browser does not keep them: every visit compiles"
SCAN_KEEP = "The page keeps the projection in this browser, and a later visit builds the engine in 1 to 2 s"
SCAN_READ = "this browser kept its compiled projection onto the form factors from an earlier visit"
SCAN_NOT_KEPT = "This browser does not keep the projection: every visit compiles it"

# The ways of --storage in which the page cannot read the storage at all.
UNREAD = ("unavailable", "unanswered")
# marimo's own database in the browser's storage: the IDBFS mount of its working directory.
MARIMO_DATABASE = "/marimo"
# marimo's worker script, in which the page's Python runs and its storage is opened, and what
# --storage puts in front of it (the test's own server does: a request for this script that goes
# through Playwright's routes, even unchanged, leaves Chromium's worker without an answer).
#   unavailable  opening a database fails, with the error of a browser that denies a site its
#                storage;
#   unanswered   opening a database is never answered;
#   full         every write is refused, as with a quota that is used up.
# The first two spare marimo's own database: marimo 0.26.0 opens it before it runs a cell, and
# a page whose browser refuses that one, or does not answer, never starts (it shows "Something
# went wrong" with the browser's error, or stays at "Loading marimo..."), with pp_hj's cache
# or without. What can be tested is a storage that fails for the page's own database.
WORKER_SCRIPT = re.compile(r"/assets/worker-[^/]+\.js$")
_OPEN = (
    "(() => { const open = IDBFactory.prototype.open; IDBFactory.prototype.open = function (name, ...more) { "
    f"if (name === '{MARIMO_DATABASE}') return open.call(this, name, ...more); %s }}; }})();"
)
BROKEN_STORAGE = {
    "unavailable": _OPEN % "throw new DOMException('The operation is insecure.', 'SecurityError');",
    "unanswered": _OPEN % "return {};",
    "full": "IDBObjectStore.prototype.put = function () { throw new DOMException('The quota has been exceeded.', 'QuotaExceededError'); };",
}
# How old --stale makes a file that no visit used (beyond the 30 days of example/_display.py,
# KEPT_FOR) and a file that a visit used (within them), in days.
STALE_DAYS, AGED_DAYS = 31, 29

# The files a database of Emscripten's IDBFS holds, read in the page: bytes, time and mode of
# each, by path; null when the browser has no such database.
_STORAGE = r"""
async (name) => {
  if (!(await indexedDB.databases()).some((database) => database.name === name)) return null;
  const db = await new Promise((resolve, reject) => { const r = indexedDB.open(name); r.onsuccess = () => resolve(r.result); r.onerror = () => reject(r.error); });
  try {
    if (!db.objectStoreNames.contains('FILE_DATA')) return {};
    const store = db.transaction(['FILE_DATA'], 'readonly').objectStore('FILE_DATA');
    return await new Promise((resolve, reject) => {
      const files = {};
      const cursor = store.openCursor();
      cursor.onerror = () => reject(cursor.error);
      cursor.onsuccess = () => {
        const at = cursor.result;
        if (!at) return resolve(files);
        files[at.key] = [at.value.contents ? at.value.contents.length : null, at.value.timestamp.getTime() / 1000, at.value.mode];
        at.continue();
      };
    });
  } finally { db.close(); }
}
"""

# --stale, in the page: give the database a file that no visit used for `staleDays`, and set the
# time of the file `aged` to `agedDays` ago.
_AGE = r"""
async ([name, stale, aged, staleDays, agedDays]) => {
  const db = await new Promise((resolve, reject) => { const r = indexedDB.open(name); r.onsuccess = () => resolve(r.result); r.onerror = () => reject(r.error); });
  try {
    const transaction = db.transaction(['FILE_DATA'], 'readwrite');
    const store = transaction.objectStore('FILE_DATA');
    const done = new Promise((resolve, reject) => { transaction.oncomplete = () => resolve(); transaction.onerror = transaction.onabort = () => reject(transaction.error); });
    const entry = await new Promise((resolve, reject) => { const r = store.get(aged); r.onsuccess = () => resolve(r.result); r.onerror = () => reject(r.error); });
    store.put({timestamp: new Date(Date.now() - staleDays * 86400e3), mode: entry.mode, contents: new Uint8Array(1000)}, stale);
    entry.timestamp = new Date(Date.now() - agedDays * 86400e3);
    store.put(entry, aged);
    await done;
  } finally { db.close(); }
}
"""

# What the page did with the browser's storage (example/_display.py, EVALUATORS), the files of
# pp_hj's evaluator cache directory as the page's Python sees them, and whether pp_hj is told
# that the directory is kept.
_EVALUATORS = """
import json, os, time
from marimo._runtime.context import get_context

def _evaluators():
    record = dict(get_context().globals["show"].EVALUATORS)
    directory, files = record.get("directory"), {}
    if directory and os.path.isdir(directory):
        files = {name: [os.path.getsize(os.path.join(directory, name)), os.path.getmtime(os.path.join(directory, name))] for name in sorted(os.listdir(directory))}
    return json.dumps({"record": record, "files": files, "told": os.environ.get("PP_HJ_EVALUATOR_CACHE_KEPT"), "now": time.time()})

_evaluators()
"""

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

# --off-nodes: one two-loop value at a point off the nodes, with the page's own calculator, the
# same in every visit whatever the controls say (g g > H g at 990 GeV, z = 403/1400).
_OFF_NODE_VALUE = """
import json
from marimo._runtime.context import get_context

def _off_node_value():
    calc = get_context().globals["calc"]
    s = 990.0**2
    t = -403 / 1400 * (s - calc.parameters.mh**2)
    out = calc.evaluate(s=[s], t=[t], terms=["2Re(ytqcd top*)"], process="g g > h g", detailed=True)
    return json.dumps({"value": float(out["values"]["2Re(ytqcd top*)"][0]).hex(), "failure": None if out["failures"][0] is None else str(out["failures"][0])})

_off_node_value()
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
                 manifest: str | None = None, storage: str | None = None, viewport: tuple[int, int] = (1280, 1600),
                 keep_ld_library_path: bool = False, color_scheme: str | None = None, service_workers: str | None = None,
                 subpath: str | None = None, mode: str = "edit"):
        self.directory, self.browser_name, self.isolation = directory, browser, isolation and not subpath
        self.deadline, self.block_external, self.viewport = deadline, block_external, viewport
        self.block_graphs, self.stall_graphs, self.keep_ld_library_path = block_graphs, stall_graphs, keep_ld_library_path
        self.manifest, self.storage = manifest, storage
        self.color_scheme, self.service_workers, self.subpath, self.mode = color_scheme, service_workers, subpath, mode
        # the mode as the page knows it: it reads it in its manifest (None: it cannot)
        self.told_mode = None if manifest else mode
        self.worker_served = 0
        # the version of the page's service worker that the host delivers (None: the file as it is)
        self.worker_version: int | None = None
        # of the last opening: what the page's script says of its isolation (None: a page without
        # the script), and how often the page's document was asked for
        self.isolated_how: str | None = None
        self.documents = 0
        # every request has a number, in the order in which the browser reported it; `commits`: the
        # number reached when a document of the page was there; `reloads`: for each opening in
        # which the page loaded itself again, the numbers between which its first document asked
        # (what was open of that when the second document came was ended by it)
        self.asked = 0
        self.numbers: dict = {}
        self.commits: list[int] = []
        self.reloads: list[tuple[int, int]] = []
        self.saved_address: str | None = None
        # the bytes of the bodies the page received, by address, and the same for what the page's
        # service worker fetched for it (an edit-mode page on a host without the headers has one:
        # the browser then reports a file twice, as the page's request and as the worker's)
        self.received_by_page: dict[str, int] = {}
        self.received_by_worker: dict[str, int] = {}
        self.stalled: list = []
        self.console: list[dict] = []
        self.page_errors: list[str] = []
        self.requests: list[str] = []
        # the requests for a document of the page itself (not those its service worker makes for them),
        # and when the browser reported each
        self.navigations: list[str] = []
        self.navigated_at: list[float] = []
        # of the last opening: the seconds after which the page loaded itself again (None: it did not)
        self.reloaded_after: float | None = None
        self.failed_requests: list[dict] = []
        self.bad_responses: list[dict] = []
        self.blocked: list[str] = []
        self.heap_seen: list[float] = []
        self.began = self.started = time.monotonic()

    def __enter__(self) -> "Session":
        # the whole session has a deadline: a stuck browser cannot keep the server and this process alive
        self._watchdog = threading.Timer(self.deadline, self._expired)
        self._watchdog.daemon = True
        self._watchdog.start()
        self._server = self._static = self._root = None
        if self.subpath:
            self._serve_as_a_static_host()
        else:
            self._server = serve_notebook.server(self.directory, isolation=self.isolation, log=[], handler=self._handler())
            threading.Thread(target=self._server.serve_forever, daemon=True).start()
            self.origin = f"http://127.0.0.1:{self._server.server_address[1]}"
            self.base = self.origin + "/"

        from playwright.sync_api import sync_playwright

        self._playwright = sync_playwright().start()
        # A library path set for other programs (some shells export one) breaks the libraries a
        # downloaded browser brings along: the browser starts without it.
        env = {k: v for k, v in os.environ.items() if self.keep_ld_library_path or k != "LD_LIBRARY_PATH"}
        try:
            self._browser = getattr(self._playwright, self.browser_name).launch(headless=True, env=env)
        except Exception as error:  # noqa: BLE001 (Playwright's error: the browser is missing or cannot start)
            self._playwright.stop()
            self._stop_serving()
            self._watchdog.cancel()
            lines = [line for line in str(error).splitlines() if line.strip()][:6]
            raise Failed(
                f"{self.browser_name} could not be started:\n    " + "\n    ".join(line[:300] for line in lines) + "\n"
                "  Playwright's own browsers need the system libraries Playwright lists (`playwright install-deps`); "
                "PLAYWRIGHT_BROWSERS_PATH can name browsers that run on this system, and --keep-ld-library-path "
                "starts the browser with this shell's LD_LIBRARY_PATH."
            ) from None
        self.browser_version = self._browser.version
        options = {"color_scheme": self.color_scheme} if self.color_scheme else {}
        if self.service_workers:
            options["service_workers"] = self.service_workers
        self._context = self._browser.new_context(viewport={"width": self.viewport[0], "height": self.viewport[1]}, **options)
        self._context.add_init_script(_TAP)
        if self.block_external:
            self._context.route(lambda url: not url.startswith(self.origin) and not url.startswith(("data:", "blob:")), self._block)
        if self.block_graphs:
            self._context.route(hepkit_request, self._block)
        if self.stall_graphs:
            self._context.route(hepkit_request, self._stall)
        if self.manifest:
            self._context.route(manifest_request, self._block if self.manifest == "refused" else self._missing)
        self._context.on("request", self._asked)
        self._context.on("requestfinished", self._finished)
        self._context.on("requestfailed", self._failed)
        self._context.on("response", lambda r: self.bad_responses.append({"url": r.url, "status": r.status}) if r.status >= 400 else None)
        self.page = self._context.new_page()
        self.page.on("console", lambda m: self.console.append({"t": self.now(), "type": m.type, "text": m.text[:2000]}))
        self.page.on("pageerror", lambda error: self.page_errors.append(str(error)[:2000]))
        self.page.on("framenavigated", lambda frame: self.commits.append(self.asked) if frame == self.page.main_frame else None)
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
        self._stop_serving()
        self._watchdog.cancel()

    def _serve_as_a_static_host(self) -> None:
        """Serve the page below `subpath` of Python's own server, started as `python3 -m
        http.server` is: it adds no header, as a static host. The page lies in a directory of
        its own, as a link to the export."""
        parts = [part for part in self.subpath.split("/") if part]
        if not parts or any(part in (".", "..") for part in parts):
            raise Failed(f"--subpath {self.subpath!r} names no path below the server's root")
        self._root = Path(tempfile.mkdtemp(prefix="pp_hj-static-host-"))
        above = self._root.joinpath(*parts[:-1])
        above.mkdir(parents=True, exist_ok=True)
        (above / parts[-1]).symlink_to(self.directory, target_is_directory=True)
        with socket.socket() as probe:
            probe.bind(("127.0.0.1", 0))
            port = probe.getsockname()[1]
        self._static = subprocess.Popen([sys.executable, "-m", "http.server", str(port), "--bind", "127.0.0.1", "--directory", str(self._root)],
                                        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        end = time.monotonic() + 30
        while True:
            try:
                socket.create_connection(("127.0.0.1", port), timeout=1).close()
                break
            except OSError:
                if time.monotonic() > end or self._static.poll() is not None:
                    self._stop_serving()
                    raise Failed(f"`{Path(sys.executable).name} -m http.server` did not start on port {port}") from None
                time.sleep(0.2)
        self.origin = f"http://127.0.0.1:{port}"
        self.base = f"{self.origin}/{'/'.join(parts)}/"

    def _stop_serving(self) -> None:
        if self._server is not None:
            self._server.shutdown()
            self._server.server_close()
        if self._static is not None:
            self._static.terminate()
            try:
                self._static.wait(timeout=10)
            except subprocess.TimeoutExpired:
                self._static.kill()
        if self._root is not None:
            # the link to the export, then the empty directories above it
            parts = [part for part in (self.subpath or "").split("/") if part]
            link = self._root.joinpath(*parts)
            if link.is_symlink():
                link.unlink()
            for depth in range(len(parts) - 1, -1, -1):
                try:
                    self._root.joinpath(*parts[:depth]).rmdir()
                except OSError:
                    break

    def _expired(self) -> None:
        sys.stderr.write(f"just wasm-notebook-test: the deadline of {self.deadline:.0f} s expired\n")
        sys.stderr.flush()
        os._exit(124)

    def _handler(self):
        """The class that answers the test's own server: the files of the page, of which two may
        be changed. With --storage, marimo's worker script gets a line in front: the script in
        which the page's Python runs, so the line is there before anything of the page. And the
        page's service worker is delivered as another version of itself (a line more) once
        `worker_version` says so, as a host does on which the page was updated."""
        session = self
        line = BROKEN_STORAGE[self.storage] if self.storage else None

        class Handler(serve_notebook.Handler):
            def send_head(self):
                path = self.path.split("?", 1)[0]
                file = Path(self.translate_path(path))
                if line is not None and WORKER_SCRIPT.search(path) and file.is_file():
                    body = line.encode() + b"\n" + file.read_bytes()
                    session.worker_served += 1
                elif session.worker_version is not None and path.endswith("/" + ISOLATION_WORKER) and file.is_file():
                    body = file.read_bytes() + f"\nself.pp_hj_version_of_the_test = {session.worker_version};\n".encode()
                else:
                    return super().send_head()
                self.send_response(200)
                self.send_header("Content-Type", "text/javascript")
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                return io.BytesIO(body)

        return Handler

    def _asked(self, request) -> None:
        self.requests.append(request.url)
        self.asked += 1
        self.numbers[request] = self.asked
        try:
            if request.is_navigation_request() and request.service_worker is None and request.frame == self.page.main_frame:
                self.navigations.append(request.url)
                self.navigated_at.append(time.monotonic())
        except Exception:  # noqa: BLE001 (a request without a frame: a service worker's own)
            pass

    @staticmethod
    def _by_worker(request) -> bool:
        """Whether a request is one the page's service worker made (for a request of the page,
        which the browser reports as well)."""
        try:
            return request.service_worker is not None
        except Exception:  # noqa: BLE001
            return False

    @property
    def received(self) -> dict[str, int]:
        """The bytes of each body as they came over the wire: what the page received, or, where
        the page's service worker fetched it, what that received."""
        return {url: max(self.received_by_page.get(url, 0), self.received_by_worker.get(url, 0)) for url in {*self.received_by_page, *self.received_by_worker}}

    def _failed(self, request) -> None:
        """A request that failed, with its number, and whether the page's service worker made it."""
        self.failed_requests.append({"url": request.url, "failure": request.failure, "number": self.numbers.get(request, self.asked), "worker": self._by_worker(request)})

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
        """The bytes of a response's body as they came over the wire (or from the browser's cache: 0).
        Where the browser does not count them, as for an answer that the page's service worker
        passed on, the length its host declared."""
        try:
            size = max(request.sizes()["responseBodySize"], 0)
            if size == 0:
                response = request.response()
                size = int(response.headers.get("content-length", 0)) if response is not None and response.status == 200 else 0
            counts = self.received_by_worker if self._by_worker(request) else self.received_by_page
            counts[request.url] = counts.get(request.url, 0) + size
        except Exception:  # noqa: BLE001 (a request whose page is gone)
            pass

    def now(self) -> float:
        """Seconds since the page was opened (the last time)."""
        return round(time.monotonic() - self.started, 2)

    def elapsed(self) -> float:
        """Seconds since the session began."""
        return round(time.monotonic() - self.began, 2)

    # -- the page ---------------------------------------------------------------------------------

    def open(self, timeout: float = 120, address: str | None = None) -> None:
        """Open the page (at `address`: with what a visit left in it) and wait until its script
        has said what became of its isolation: an edit-mode page on a host without the headers
        loads itself once more."""
        self.started, self.opened_at = time.monotonic(), time.time()
        asked, first = len(self.navigations), self.asked
        try:
            if address and address == self.page.url:
                # the address the page has: a visitor's reload (going there would load nothing)
                self.page.reload(timeout=timeout * 1000, wait_until="load")
            else:
                self.page.goto(address or self.base, timeout=timeout * 1000, wait_until="load")
        except Exception as error:  # noqa: BLE001 (Playwright's word for a page that loads itself again meanwhile)
            if "interrupted by another navigation" not in str(error):
                raise
        end = time.monotonic() + 60
        settled, now = None, None
        while time.monotonic() < end:
            try:
                now = self.page.evaluate(f"[document.readyState, {ISOLATION_STATE}]")
            except Exception:  # noqa: BLE001 (the page is loading again)
                now = None
            if now is not None and now[0] == "complete" and now[1] not in ISOLATION_PENDING:
                settled = settled or time.monotonic()
                if time.monotonic() - settled >= 0.5:
                    break
            else:
                settled = None
            time.sleep(0.1)
        self.isolated_how = now[1] if now else None
        if self.color_scheme:
            # asked of the page too: Playwright's Firefox does not pass the context's colour scheme
            # on to a cross-origin isolated page (one that left its browsing context group)
            self.page.emulate_media(color_scheme=self.color_scheme)
        self.documents = len(self.navigations) - asked
        self.reloaded_after = round(self.navigated_at[asked + 1] - self.navigated_at[asked], 2) if self.documents > 1 else None
        if self.documents > 1:
            # what the page asked for before its second document was there
            self.reloads.append((first, self.commits[-1] if self.commits else self.asked))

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

    def stored(self, database: str) -> dict[str, list] | None:
        """The files the browser's storage holds of an IDBFS mount of the page: bytes, time and
        mode of each, by its name below the mount. None: the browser has no such database."""
        files = self.page.evaluate(_STORAGE, database)
        if files is None:
            return None
        return {path[len(database) + 1 :] if path.startswith(database + "/") else path: entry for path, entry in files.items()}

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
    entry = bool(re.search(r"/(simple|packages/index(-[0-9a-f]{16})?)/symbolica(-fonts)?(/|/index\.html)?$", path))
    return wheel or entry


def manifest_request(url: str) -> bool:
    """Whether a request is the page's for its own manifest."""
    return urlparse(url).path.rsplit("/", 1)[-1] == "pp_hj-page.json"


def page_costs(mode: str | None) -> dict[bool, dict[str, str]]:
    """The memory figures of the notes under the two buttons of a page of this mode, with
    HEPKit loaded (True) and without: `COSTS` of example/_display.py, read from its source,
    with the figures of `EDITOR_COSTS` on an editable page (one that knows it is: a page that
    could not read its manifest, None, quotes the others)."""
    import ast

    found = {}
    for node in ast.parse((REPOSITORY / "example" / "_display.py").read_text()).body:
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name) and target.id in ("COSTS", "EDITOR_COSTS"):
                    found[target.id] = ast.literal_eval(node.value)
    if set(found) != {"COSTS", "EDITOR_COSTS"}:
        raise Failed("example/_display.py has no COSTS or no EDITOR_COSTS: the test compares the notes under the buttons with them")
    return {hepkit: {**found["COSTS"][hepkit], **(found["EDITOR_COSTS"][hepkit] if mode == "edit" else {})} for hepkit in (True, False)}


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
    wanted = [f"{session.base}{SYMBOLICA_LICENCE}", SYMBOLICA_TERMS]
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
    cost = page_costs(session.told_mode)[with_hepkit]
    notes = [f"brings the WebAssembly memory of the page to {cost['nodes']} for as long as the page is open (the browser tab as a whole took "
             f"{cost['tab']} in Chromium); the quark channels alone leave it at {cost['opened']}", f"Pressed first, the scan brings the WebAssembly memory of the page to {cost['scan']}."]
    missing = [note for note in notes if note not in seen_text]
    checks.check(not missing, f"the notes under the two buttons quote the memory of {'an editable' if session.told_mode == 'edit' else 'a run-mode'} page {'with' if with_hepkit else 'without'} HEPKit "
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


def isolation(checks: Checks, session: Session, args: argparse.Namespace, state: dict, text: str, visit: int = 1) -> bool:
    """What became of the page's cross-origin isolation at this opening, and what the notice
    under the title says of it. A host that sends the two headers isolates any page; without
    them an edit-mode page isolates itself with its service worker, by loading itself once
    more at the first visit; where the browser allows no service worker it stays as it is.
    Returns whether the page is isolated."""
    when = f"visit {visit}: " if visit > 1 else ""
    isolated, said, documents = bool(state["cross_origin_isolated"]), session.isolated_how, session.documents
    try:
        registered = session.page.evaluate("async () => navigator.serviceWorker ? (await navigator.serviceWorker.getRegistrations()).map((r) => r.scope) : null")
    except Exception as error:  # noqa: BLE001 (a browser that refuses the question, as it refuses the worker)
        registered = f"refused ({str(error).splitlines()[0][:80]})"
    seen = f"isolated: {isolated}, the page's script says {said!r}, the page was asked for {documents} time(s), service workers: {registered}"
    edit, blocked = args.mode == "edit", args.service_workers == "block"
    if not edit:
        checks.check(isolated == session.isolation and said is None and documents == 1 and not registered,
                     f"{when}a run-mode page is cross-origin isolated exactly when its host sends the two headers (here: {isolated}), and registers no service worker", seen)
    elif session.isolation:
        checks.check(isolated and said == "by the host" and documents == 1 and not registered,
                     f"{when}the host sends the two headers: the page is cross-origin isolated, was loaded once and registered no service worker", seen)
    elif not blocked:
        checks.check(isolated and said == "by the service worker" and documents == (2 if visit == 1 else 1) and registered == [session.base],
                     f"{when}the host sends no headers: the page is cross-origin isolated by its own service worker, "
                     + ("after loading itself once more" if visit == 1 else "at once, without loading itself again"), seen)
    else:
        checks.check(not isolated and str(said).startswith("none:") and documents == 1,
                     f"{when}the host sends no headers and the browser allows no service worker: the page is as it is ({said}), and did not load itself again", seen)
    # what the notice under the title says of it
    told = one_line(text)
    if session.told_mode is None:
        # the page reads its mode in its manifest, which it could not get: it names neither mode
        wanted, wrong = [EITHER_MODE, "(this one is)" if isolated else "(this one is not)"], [EDITABLE, NO_BUTTON, STOPS, CANNOT_STOP]
        what = f"that ■, where a page shows it, stops an evaluation on a cross-origin isolated page, which this one is{'' if isolated else ' not'} (the page cannot read its mode)"
    elif edit:
        wanted, wrong = [EDITABLE, STOPS if isolated else CANNOT_STOP, NOT_KEPT_EDITS], [NO_BUTTON, CANNOT_STOP if isolated else STOPS]
        what = "that the notebook can be edited, that edits are not kept between visits, and that ■ " + ("stops an evaluation" if isolated else "cannot stop one on this page")
    else:
        wanted, wrong = [NO_BUTTON, "this one is)" if isolated else "this one is not)"], [EDITABLE, STOPS, CANNOT_STOP]
        what = f"that a run-mode page has no interrupt button, and that this one is {'' if isolated else 'not '}cross-origin isolated"
    missing, there = [phrase for phrase in wanted if phrase not in told], [phrase for phrase in wrong if phrase in told]
    checks.check(not missing and not there, f"{when}the notice under the title says {what}", f"not on the page: {missing}; on the page: {there}")
    return isolated


def themes(checks: Checks, session: Session, args: argparse.Namespace, report: dict, when: str, tabs: bool = False) -> None:
    """What a reader sees now, in the theme the browser asks for: marimo shows that theme, and
    what pp_hj draws reads on its ground: the texts of its tables, the lines and labels of
    the Feynman graphs (with `tabs`: in each tab of the catalogue), and the charts."""
    scheme = args.color_scheme or "light"
    seen: dict = {}
    names = CATALOGUE_TABS if tabs else (None,)
    for tab in names:
        if tab is not None:
            session.page.get_by_role("tab", name=tab, exact=True).first.click(timeout=30000)
            time.sleep(0.3)
        inks = session.page.evaluate(_INKS)
        for kind in ("texts", "marks"):
            row = seen.setdefault(kind, {"count": 0, "least": None, "worst": [], "inks": []})
            row["count"] += inks[kind]["count"]
            row["worst"] = sorted(row["worst"] + inks[kind]["worst"], key=lambda sample: sample["contrast"])[:4]
            row["inks"] = sorted(set(row["inks"]) | set(inks[kind]["inks"]))
            if inks[kind]["least"] is not None:
                row["least"] = min(inks[kind]["least"], row["least"] or inks[kind]["least"])
        seen.update(page=inks["page"], luminance=inks["page_luminance"], body=inks["body"], blocks=max(inks["blocks"], seen.get("blocks", 0)))
    if tabs:
        session.page.get_by_role("tab", name=CATALOGUE_TABS[0], exact=True).first.click(timeout=30000)
    charts = session.page.evaluate(_CHARTS, MARK_CONTRAST)
    seen["charts"] = charts
    report.setdefault("themes", {"color scheme": scheme})[when] = seen
    classes, dark = seen["body"].split(), scheme == "dark"
    checks.check(scheme in classes and ("light" if dark else "dark") not in classes and (seen["luminance"] < 0.1 if dark else seen["luminance"] > 0.8),
                 f"{when}: marimo shows its {scheme} theme, as the browser asks (the page's ground is {seen['page']})", f"body class {seen['body']!r}, ground {seen['page']}")

    def worst(row: dict) -> str:
        return "; ".join(f"{sample['what']!r} in {sample['ink']} on {sample['ground']} ({sample['contrast']:.1f})" for sample in row["worst"])

    texts, marks = seen["texts"], seen["marks"]
    checks.check(texts["count"] > 0 and texts["least"] >= TEXT_CONTRAST,
                 f"{when}: the {texts['count']} texts of pp_hj's tables read on their ground: the least contrast is {texts['least'] or 0:.1f}", worst(texts))
    if marks["count"]:
        checks.check(marks["least"] >= MARK_CONTRAST, f"{when}: the {marks['count']} lines, shapes and labels of the Feynman graphs read on the page's ground: "
                     f"the least contrast is {marks['least']:.1f} ({len(marks['inks'])} inks: {', '.join(marks['inks'][:8])})", worst(marks))
    for number, chart in enumerate(charts, 1):
        wanted = "pphj-on-dark" if dark else "pphj-on-light"
        inks = {name: entry for name, entry in (chart.get("texts") or {}).items() if entry}
        least = min((entry["contrast"] for entry in inks.values()), default=0.0)
        checks.check(chart["shown"] == [wanted] and len(chart["variants"]) == 2 and "error" not in chart and len(inks) == 5 and least >= 4.5,
                     f"{when}: of the two drawings of chart {number} the page shows the one for a {scheme} ground, whose texts are in "
                     f"{', '.join(sorted({entry['ink'] for entry in inks.values()}))}: the least contrast with the page's ground is {least:.1f}", str(chart))
        # (where a line of a series crosses a faint line a few pixels are a mixture of the two: not one in a hundred)
        drawn, other = chart.get("drawn") or 0, chart.get("other")
        checks.check(chart.get("background") == "transparent" and chart.get("empty", 0) > 0.5 and drawn > 500 and other is not None and other <= 0.01 * drawn,
                     f"{when}: chart {number} has no ground of its own ({100 * chart.get('empty', 0):.0f}% of its canvas is empty), and of its {drawn} "
                     f"painted pixels only the faint lines of its axes and grid are near the page's ground ({chart.get('low')} pixels, in "
                     f"{', '.join(sorted(set(chart.get('faint') or [])))}; {other} others where lines cross)",
                     str({key: chart.get(key) for key in ("background", "empty", "drawn", "low", "other", "others", "ground", "error")}))


def theme_setting(checks: Checks, session: Session) -> None:
    """The theme is a default of the page that a visitor can change: its configuration names the
    system's theme, and nothing overrides it (what marimo's settings cannot change)."""
    mount = session.page.evaluate("({theme: window.__MARIMO_MOUNT_CONFIG__?.config?.display?.theme ?? null, "
                                  "override: window.__MARIMO_MOUNT_CONFIG__?.configOverrides?.display ?? null})")
    checks.check(mount == {"theme": "system", "override": None}, "the page's configuration names the theme of the visitor's system and does not override it "
                 "(marimo's settings can change it)", str(mount))


def editor_offers(checks: Checks, session: Session) -> None:
    """An editable page offers nothing that a static page cannot do: what needs marimo's server
    is overridden in its mount configuration (AI, Copilot, the language servers, the pairing
    with an agent) and so are marimo's ways to share the notebook (they take its code to
    marimo's own services, where the page's wheel is not); marimo's menu has no such entry,
    and no button of the page speaks of an agent. Its cells run when it opens."""
    page = session.page
    mount = page.evaluate(
        "(() => { const m = window.__MARIMO_MOUNT_CONFIG__ ?? {}, o = m.configOverrides ?? {}; return {ai: o.ai?.enabled ?? null, copilot: o.completion?.copilot ?? null, "
        "servers: Object.values(o.language_servers ?? {}).map((s) => s.enabled), sharing: Object.values(o.sharing ?? {}), pairing: m.pairConfig?.hostEnabled ?? null, "
        "starts: m.config?.runtime?.auto_instantiate ?? null}; })()")
    page.locator('[data-testid="notebook-menu-dropdown"]').first.click(timeout=30000)
    time.sleep(0.8)
    items = page.evaluate("[...document.querySelectorAll('[role=menuitem]')].map((e) => e.innerText.trim().replace(/\\s+/g, ' '))")
    page.keyboard.press("Escape")
    time.sleep(0.3)
    agents = page.evaluate("[...document.querySelectorAll('button')].filter((b) => /agent|copilot/i.test((b.getAttribute('aria-label') ?? '') + ' ' + b.innerText) && b.getClientRects().length > 0).length")
    wanted = {"ai": False, "copilot": False, "servers": [False] * 4, "sharing": [False] * 3, "pairing": False, "starts": True}
    checks.check(mount == wanted, "the editable page overrides what a static page cannot do (marimo's AI features, Copilot, its four language servers, its three ways "
                 "to share the notebook, the pairing with an agent), and runs its cells when it opens", str(mount))
    kept = [item for item in items if item.startswith(("Export", "Present as", "Restart kernel"))]
    checks.check(len(kept) == 3 and not any(item.startswith("Share") for item in items) and agents == 0,
                 f"marimo's menu offers the export, the app view and a restart of the kernel among its {len(items)} entries, and no sharing; no button speaks of an agent",
                 f"{items}; {agents} button(s) of an agent")


def visitors_edit(checks: Checks, session: Session, args: argparse.Namespace, cells: dict, groups: dict, graphs: dict | None, report: dict) -> None:
    """An edit-mode page, before a button is pressed: change the cell that defines the
    calculator (and `pp_hj` and `np`: nearly every cell depends on it) and run it. The cells
    that depend on it run again; nothing is built, and neither long cell starts. Then save,
    as a visitor would: marimo keeps a copy in the browser."""
    page = session.page
    cell = page.locator(".marimo-cell", has_text="MH2 = calc.parameters.mh**2")
    if not checks.check(cell.count() == 1, "the page shows the code of the calculator's cell, in an editor", f"{cell.count()} such cells"):
        return
    mark = session.state()["events"]
    cell.first.locator(".cm-content").first.click(timeout=30000)
    page.keyboard.press("Control+End")
    page.keyboard.type("\n" + VISITORS_EDIT)
    page.keyboard.press("Control+Enter")
    state = session.wait_idle(args.cell_timeout, since=mark)
    now = json.loads(session.python(_CELLS))
    edited = [cid for cid, entry in now.items() if VISITORS_EDIT in entry["code"]]
    after = depends_on(now, "calc")
    checks.check(len(edited) == 1 and len(now) == len(cells) and state["cells"].get(edited[0] if edited else "", {}).get("outcome") == "succeeded",
                 f"a visitor's edit of the calculator's cell ran: the notebook's Python has it, and {len(after)} of the {len(now)} cells depend on that cell", str(edited))
    waiting = groups["nodes"] | groups["scan"] | groups["left out"]
    check_cells(checks, state, now, waiting, "after that edit")
    built = setup_stages(session)
    checks.check(not built, "that edit built nothing and started neither long cell: no set-up stage has run", str(built))
    if graphs is not None:
        drawn = json.loads(session.python(_GRAPHS))["state"]
        checks.check(drawn == "drawn", "the Feynman graphs are drawn again after that edit", f"state {drawn!r}")
    # a save, as a visitor's Ctrl-S: marimo keeps a copy in the browser
    page.keyboard.press("Control+s")
    copy = "(localStorage.getItem('marimo:file') ?? '')"
    end = time.monotonic() + 30
    while time.monotonic() < end and not page.evaluate(f"{copy}.includes({json.dumps(VISITORS_EDIT)})"):
        time.sleep(0.5)
    time.sleep(1.0)
    kept = page.evaluate(f"({{storage: {copy}.includes({json.dumps(VISITORS_EDIT)}), address: location.hash.startsWith('#code/'), length: location.hash.length}})")
    database = session.stored(MARIMO_DATABASE) or {}
    report["edit"] = {"cells that depend on the calculator's": len(after), "saved": kept, "marimo's database": {name: entry[0] for name, entry in database.items()}}
    checks.check(kept["storage"] and kept["address"] and set(database) == {"notebook.py"},
                 f"a save (Ctrl-S) keeps a copy of the edited notebook in the browser: in the page's address (#code/…, {kept['length']} characters), in the site's "
                 "storage (marimo:file) and in marimo's own database (/marimo/notebook.py)", f"{kept}, database {sorted(database)}")
    session.saved_address = page.url


def off_the_nodes(checks: Checks, session: Session, args: argparse.Namespace, report: dict, number: int, earlier: dict | None = None) -> dict:
    """--off-nodes, on an edit-mode page whose node button was pressed in this visit (`number`):
    a visitor changes the first energy of the node cell to one that is not a node and runs the
    cell, then to another and runs it again. Each run makes a new calculator (the cell does), and
    the cell after it evaluates at the same point with the page's own calculator. The first run
    makes the transport kernels, which are the page's: once per visit, whatever calculator asks
    for them. The second run makes nothing, and is shorter by the kernel.

    `earlier`: what this function returned at an earlier visit. Where that visit left the two-loop
    kernel in the browser's storage, the first run here reads it instead of building it, is
    shorter by most of that construction, and the value at a point off the nodes is the earlier
    one bit for bit. Without it the first run builds the kernel: once in this browser while the
    page keeps its evaluators, and the browser's storage then holds it after the run; else once
    per visit of the page."""
    page = session.page
    when = f"visit {number}: "
    cell = page.locator(".marimo-cell", has_text=OFF_NODES_LINE)
    if not checks.check(cell.count() == 1, f"{when}the page shows the code of the node cell, in an editor", f"{cell.count()} cells with {OFF_NODES_LINE!r}"):
        return {}
    before_runs = json.loads(session.python(_EVALUATORS))
    kept, directory = before_runs["told"] is not None, before_runs["record"].get("directory")
    reads = bool(earlier and earlier.get("stored"))
    current, rows = OFF_NODES_PUBLISHED, []
    for root in OFF_NODES_ROOTS:
        before = setup_log(session)
        # the first number of the cell's second line (its first line is a comment)
        cell.first.locator(".cm-content").first.click(timeout=30000)
        for key in ["Control+Home", "ArrowDown", "Home"] + ["ArrowRight"] * len(OFF_NODES_LINE) + ["Shift+ArrowRight"] * len(current):
            page.keyboard.press(key)
        page.keyboard.type(root)
        mark, began = session.state()["events"], time.monotonic()
        page.keyboard.press("Control+Enter")
        state = session.wait_idle(2 * args.cell_timeout, since=mark)
        took = time.monotonic() - began
        cells = json.loads(session.python(_CELLS))
        nodes = [cid for cid, entry in cells.items() if OFF_NODES_LINE in entry["code"]]
        line = cells[nodes[0]]["code"].splitlines()[1] if len(nodes) == 1 else None
        table = one_line("\n".join(state["cells"][cid]["text"] for cid in nodes if cid in state["cells"]))
        stages = setup_log(session)[len(before):]
        rows.append({"sqrt(s) [GeV]": root, "line": line, "idle after [s]": round(took, 1), "heap [MiB]": round(session.heap()),
                     "outcome": state["cells"].get(nodes[0] if nodes else "", {}).get("outcome"),
                     "set-up stages": [(stage["kind"], stage["loops"], stage["subject"], round(stage["seconds"], 2), stage["once"], stage["what"]) for stage in stages],
                     "table": table})
        print(f"--off-nodes, visit {number}, {root} GeV: idle after {took:.1f} s, heap {rows[-1]['heap [MiB]']} MiB, set-up {[stage['text'] for stage in stages]}", flush=True)
        current = root
    first, second = rows
    wanted = [f"{OFF_NODES_LINE}{root}, 2001.0]) ** 2" for root in OFF_NODES_ROOTS]
    checks.check([row["line"] for row in rows] == wanted and all(row["outcome"] == "succeeded" for row in rows),
                 f"{when}a visitor's edits of the node cell ran: {OFF_NODES_ROOTS[0]} GeV, then {OFF_NODES_ROOTS[1]} GeV, for the node at {OFF_NODES_PUBLISHED} GeV",
                 f"the cell's second line was {[row['line'] for row in rows]}, its outcomes {[row['outcome'] for row in rows]}")
    # (the one-loop kernel, a fraction of a second, is made where the subprocess needs one-loop masters)
    kernels = [stage for stage in first["set-up stages"] if stage[0] == "transport kernel"]
    two_loop = [stage for stage in kernels if stage[1] == 2]
    seconds = sum(stage[3] for stage in kernels)
    if reads:
        checks.check([stage[1] for stage in kernels] in ([1, 2], [2]) and all(stage[5].startswith("read the") and stage[4] == ONCE_PER_VISIT for stage in kernels)
                     and [stage[5] for stage in two_loop] == [KERNEL_READ],
                     f"{when}the first run at a point off the nodes read the two-loop transport kernel that visit {earlier['visit']} left in the browser's storage "
                     f"instead of building it ({seconds:.2f} s), and was idle after {first['idle after [s]']:.1f} s", str(first["set-up stages"]))
        built = earlier["kernel [s]"]
        checks.check(first["idle after [s]"] < earlier["first run [s]"] - 0.5 * built,
                     f"{when}that run was shorter than the first run of visit {earlier['visit']}, which built the kernels, by most of their construction",
                     f"{first['idle after [s]']:.1f} s after {earlier['first run [s]']:.1f} s, of which {built:.1f} s built the kernels")
    else:
        once = ONCE_IN_BROWSER if kept else ONCE_PER_VISIT
        checks.check([stage[1] for stage in kernels] in ([1, 2], [2]) and all(stage[4] == once and stage[5].startswith("built the") for stage in kernels),
                     f"{when}the first run at a point off the nodes built the two-loop transport kernel, {once} ({seconds:.1f} s), and was idle after {first['idle after [s]']:.1f} s",
                     str(first["set-up stages"]))
        named = "One-time set-up of this call: built the two-loop transport kernel on 1 thread in" in first["table"] and f"({once})" in first["table"]
        checks.check(named, f"{when}the table of that run names the kernel as its one-time set-up", first["table"][-400:])
    checks.check(not second["set-up stages"] and "set-up" not in second["table"],
                 f"{when}the second run, at another point and with the new calculator its cell makes, made nothing: the kernels are the page's (idle after {second['idle after [s]']:.1f} s)",
                 f"set-up stages {second['set-up stages']}, the table says {second['table'][-300:]!r}")
    if not reads:
        checks.check(second["idle after [s]"] < first["idle after [s]"] - 0.5 * seconds, f"{when}that run was shorter than the first by most of the kernels' construction",
                     f"{second['idle after [s]']:.1f} s after {first['idle after [s]']:.1f} s, of which {seconds:.1f} s built the kernels")
    # what the browser's storage holds now: the cell after the node cell has written the
    # directory back, the kernels among it
    stored = sorted(name for name in (session.stored(directory) or {}) if name.startswith(KERNEL_FILE)) if directory else []
    if kept and not reads:
        checks.check(len(stored) == 1, f"{when}the browser's storage holds the two-loop kernel that the run built, for a later visit ({stored[0] if stored else 'none'})",
                     f"its kernel files: {stored}")
    # one value at a point off the nodes with the page's own calculator, the same at every visit
    off = json.loads(session.python(_OFF_NODE_VALUE))
    checks.check(off["failure"] is None, f"{when}the page's calculator evaluates g g > H g at 990 GeV, off the nodes", str(off))
    if earlier and earlier.get("value"):
        checks.check(off["value"] == earlier["value"], f"{when}that value is the one of visit {earlier['visit']}, bit for bit ({float.fromhex(off['value']):.16e})",
                     f"{off['value']} at this visit, {earlier['value']} at visit {earlier['visit']}")
    report.setdefault("off the nodes", []).append({"visit": number, "runs": [{key: value for key, value in row.items() if key != "table"} for row in rows],
                                                  "stored": stored, "value": off.get("value")})
    return {"visit": number, "stored": bool(stored) and kept, "value": off.get("value") if off["failure"] is None else None,
            "first run [s]": first["idle after [s]"], "kernel [s]": seconds if not reads else (earlier or {}).get("kernel [s]", 0.0)}


def marimo_writes_back(checks: Checks, session: Session, args: argparse.Namespace) -> None:
    """marimo's kernel writes every mount of the page's Python back to the browser's storage
    after an operation of its file panel (an edit-mode page has one). Make that very call: the
    storage of the evaluators must then hold what the directory holds, as after a write of the
    page's own, and marimo's database its notebook only."""
    answer = session.kernel().evaluate("() => new Promise((resolve) => self.pyodide.FS.syncfs(false, (error) => resolve(error ? String(error) : null)))")
    kept_after(checks, session, args, "after marimo wrote every mount back (as after an operation of its file panel)")
    own = session.stored(MARIMO_DATABASE) or {}
    checks.check(answer is None and set(own) == {"notebook.py"}, "that write left marimo's own database with its notebook only: the two databases hold what is theirs",
                 f"answer {answer!r}, /marimo holds {sorted(own)}")


def new_worker(checks: Checks, session: Session, visit: int) -> None:
    """The host has delivered another version of the page's service worker since this visit
    opened the page: it must take over, and the page stays as it is (isolated, not loaded
    again)."""
    wanted, found, end = session.worker_version, None, time.monotonic() + 45
    while time.monotonic() < end and found != wanted:
        for worker in session._context.service_workers:
            try:
                found = worker.evaluate("self.pp_hj_version_of_the_test ?? null")
            except Exception:  # noqa: BLE001 (a worker that was replaced meanwhile)
                continue
            if found == wanted:
                break
        time.sleep(0.5)
    still = session.page.evaluate(f"[window.crossOriginIsolated, {ISOLATION_STATE}, navigator.serviceWorker.controller?.scriptURL ?? null]")
    checks.check(found == wanted and still == [True, "by the service worker", session.base + ISOLATION_WORKER],
                 f"visit {visit}: the host delivers another version of the page's service worker, which has taken over; the page is still isolated and was not loaded again",
                 f"version {found!r} of {wanted!r}; the page: {still}")


def setup_log(session: "Session") -> list[dict]:
    """pp_hj's log of set-up stages in the page, as it is: what each stage was, took and says."""
    return json.loads(session.python(_SETUP_LOG))


def depends_on(cells: dict, name: str) -> set[str]:
    """The cells that run after the cell that defines `name` in marimo's dataflow: those that
    use a name it defines, those that use a name of these, and so on."""
    found: set[str] = set()
    frontier = {cid for cid, cell in cells.items() if name in cell["defs"]}
    first = set(frontier)
    while frontier:
        names = set().union(*(cells[cid]["defs"] for cid in frontier))
        frontier = {cid for cid, cell in cells.items() if cid not in found and cid not in first and names & set(cell["refs"])}
        found |= frontier
    return found


def megabytes(files: dict) -> str:
    """The size of some files (bytes first in each entry) as the page writes it."""
    return f"{sum(entry[0] for entry in files.values()) / 1e6:.0f} MB"


def evaluators_on_opening(checks: Checks, session: Session, args: argparse.Namespace, cells: dict, groups: dict, text: str,
                          when: str = "", left: dict | None = None, stale: tuple[str, ...] = (), costs: dict | None = None) -> dict:
    """What the page did with the browser's storage when it opened, and what it says of it.
    `left`: the files an earlier visit left in the storage, with their bytes (None: this is the
    first visit); `stale`: those of them that this visit has to remove; `costs`: the memory
    figures of the page (`page_costs`), which the notes of a visit that reads must quote.
    Returns what the page noted, the files of the directory and what pp_hj is told
    (`_EVALUATORS`)."""
    seen = json.loads(session.python(_EVALUATORS))
    record, files = seen["record"], seen["files"]
    fill, said = record.get("fill") or {}, one_line(text)
    computing, waits = groups["nodes"] | groups["scan"], depends_on(cells, EVALUATORS_NAME)
    checks.check(bool(waits) and computing <= waits, f"{when}the {len(computing)} cells of the two buttons depend on the cell that fills pp_hj's evaluator cache "
                 "from the browser's storage, in marimo's dataflow", f"not among the cells that run after it: {sorted(computing - waits)}")
    if args.storage in UNREAD:
        waited = fill.get("seconds", 0.0)
        checks.check(bool(fill.get("error")) and seen["told"] is None and not record.get("writes") and (waited < 5 or args.storage == "unanswered") and waited < 40,
                     f"{when}the browser's storage cannot be read ({fill.get('error')}, after {waited:.1f} s): the page goes on without it, and pp_hj is not told that its cache is kept",
                     str(record))
        missing = [phrase for phrase in (NOT_KEPT, str(fill.get("error")), NODES_NOT_KEPT, SCAN_NOT_KEPT) if phrase not in said]
        wrong = [phrase for phrase in (KEEPS, FOUND, HAS_KEPT, NODES_KEEP, NODES_READ, SCAN_KEEP, SCAN_READ) if phrase in said]
        checks.check(not missing and not wrong, f"{when}the notice under the title says that this browser does not keep what the page compiles, and why; "
                     "the notes under the two buttons say that every visit compiles", f"not on the page: {missing}; on the page: {wrong}")
        return seen
    checks.check(fill.get("error") is None and "files" in fill and seen["told"] == "1",
                 f"{when}pp_hj's evaluator cache directory ({record.get('directory')}) was mounted on the browser's storage and filled from it in "
                 f"{fill.get('seconds', 0.0):.2f} s ({fill.get('files')} files, {fill.get('bytes', 0) / 1e6:.1f} MB), and pp_hj is told that it is kept", str(record))
    kept = {name: size for name, size in (left or {}).items() if name not in stale}
    if stale:
        stored = session.stored(record["directory"]) or {}
        checks.check(sorted(record.get("removed", [])) == sorted(stale) and not any(name in files or name in stored for name in stale),
                     f"{when}the file that no visit used for {STALE_DAYS} days was removed from the directory and from the browser's storage ({', '.join(stale)})",
                     f"removed {record.get('removed')}, in the directory {sorted(files)}, in the storage {sorted(stored)}")
    if not kept:
        checks.check(not files and not record.get("removed") and (bool(left) or (fill.get("files") == 0 and not record.get("writes"))),
                     f"{when}the page found nothing in the browser's storage" + ("" if left else ", and wrote nothing when it opened"), str(record))
        missing = [phrase for phrase in (KEEPS, NODES_KEEP, SCAN_KEEP, f"The first click of each kind builds something {ONCE_IN_BROWSER}") if phrase not in said]
        wrong = [phrase for phrase in (FOUND, HAS_KEPT, NOT_KEPT, UNKEPT, NODES_READ, SCAN_READ, NODES_NOT_KEPT, SCAN_NOT_KEPT) if phrase in said]
        checks.check(not missing and not wrong, f"{when}the notice under the title and the notes under the two buttons say that the first clicks compile once in this "
                     "browser and that the page keeps what it compiles", f"not on the page: {missing}; on the page: {wrong}")
        return seen
    checks.check({name: entry[0] for name, entry in files.items()} == kept,
                 f"{when}the directory holds the {len(kept)} files that the visit before left in the browser's storage ({megabytes({name: [size] for name, size in kept.items()})})",
                 f"the directory holds {sorted(files)}, the storage held {sorted(kept)}")
    nodes_read, scan_read = any(name.startswith("qcd-gghg-2l-") for name in kept), any(name.startswith("projection-") for name in kept)
    counted = f"({len(kept)} file{'' if len(kept) == 1 else 's'}, {megabytes({name: [size] for name, size in kept.items()})})"
    wanted = [FOUND, counted, NODES_READ if nodes_read else NODES_KEEP, SCAN_READ if scan_read else SCAN_KEEP]
    if costs and nodes_read:
        wanted.append(f"the WebAssembly memory of the page is {costs['read']} (the browser tab as a whole took {costs['read tab']} at most in Chromium) instead of {costs['nodes']}")
    if costs and scan_read:
        wanted.append(f"Pressed first, the scan leaves the WebAssembly memory of the page at {costs['scan read']}.")
    missing = [phrase for phrase in wanted if phrase not in said]
    wrong = [phrase for phrase in (KEEPS, HAS_KEPT, NOT_KEPT, UNKEPT, NODES_NOT_KEPT, SCAN_NOT_KEPT) if phrase in said]
    checks.check(not missing and not wrong, f"{when}the notice under the title says that this browser has kept what an earlier visit compiled {counted}, and the notes "
                 f"under the buttons say what a click reads, with the memory of such a visit: {'the coefficient functions of g g → H g' if nodes_read else 'nothing for the nodes'}, "
                 f"{'the projection' if scan_read else 'nothing for the scan'}", f"not on the page: {missing}; on the page: {wrong}")
    return seen


def kept_after(checks: Checks, session: Session, args: argparse.Namespace, when: str) -> dict:
    """After the cells of a button: the browser's storage holds what pp_hj's evaluator cache
    directory holds, with the times of the files; or, with --storage, what the failure leaves,
    and the page says so. Returns what the page noted (`_EVALUATORS`), with the storage's files."""
    seen = json.loads(session.python(_EVALUATORS))
    record, files = seen["record"], seen["files"]
    writes = record.get("writes", [])
    stored = session.stored(record["directory"]) if record.get("directory") else None
    seen["stored"] = stored
    if args.storage in UNREAD:
        checks.check(not writes and not stored and seen["told"] is None and bool(files),
                     f"{when}: the page wrote nothing to a storage that it cannot open; the {len(files)} files of the evaluator cache are in its memory only",
                     f"writes {writes}, storage {stored}, told {seen['told']!r}")
    elif args.storage == "full":
        last = writes[-1] if writes else {}
        said = one_line(session.text())
        checks.check("QuotaExceededError" in str(last.get("error")) and not stored and seen["told"] is None and bool(files),
                     f"{when}: the browser's storage refused the write ({last.get('error')}); nothing is kept, and pp_hj is no longer told that its cache is",
                     f"writes {writes}, storage {stored}, told {seen['told']!r}")
        checks.check(said.count(UNKEPT) >= 3 and "QuotaExceededError" in said and KEEPS not in said and NODES_KEEP not in said and SCAN_KEEP not in said,
                     f"{when}: the notice under the title and the notes under both buttons say that a write to the storage failed, and why",
                     f"said {said.count(UNKEPT)} time(s); {said[:400]}")
    else:
        last = writes[-1] if writes else {}
        same = stored is not None and set(stored) == set(files) and all(stored[name][0] == files[name][0] and abs(stored[name][1] - files[name][1]) < 0.002 for name in files)
        checks.check(bool(files) and same and last.get("error", "") is None and seen["told"] == "1",
                     f"{when}: the browser's storage holds the {len(files)} files of the evaluator cache directory, with their times ({megabytes(files)}; "
                     f"the last of {len(writes)} write(s) took {last.get('seconds', 0.0):.2f} s)", f"directory {files}, storage {stored}, writes {writes}, told {seen['told']!r}")
    return seen


def differing(first: dict, later: dict) -> list[str]:
    """Where the numbers of two visits differ (`_VALUES`); nowhere: they are the same, bit for bit."""
    differ = [key for key in ("build", "threads", "inputs", "ggh") if first.get(key) != later.get(key)]
    for key in ("ew", "nodes"):
        one, other = first.get(key) or {}, later.get(key) or {}
        differ += [f"{key}: {part}" for part in ("s", "t", "values", "errors", "failures") if part not in one or one.get(part) != other.get(part)]
    return differ


def close(a: list[float], b: list[float], relative: float = 1e-12) -> bool:
    return len(a) == len(b) and all(abs(x - y) <= relative * max(abs(x), abs(y)) for x, y in zip(a, b))


def run(args: argparse.Namespace, directory: Path, made_from: dict, graphs: dict | None) -> tuple[Checks, dict]:
    checks = Checks()
    reference = json.loads(REFERENCE.read_text())
    cases = {case["name"]: case for case in reference["cases"]}
    report: dict = {"page": str(directory), "made_from": made_from}
    # how pp_hj words a compilation: kept by this browser, while the page's storage works
    once_first = ONCE_PER_VISIT if args.storage in UNREAD else ONCE_IN_BROWSER
    once_later = ONCE_PER_VISIT if args.storage else ONCE_IN_BROWSER
    with Session(directory, browser=args.browser, isolation=not args.no_isolation, deadline=args.timeout,
                 block_external=args.offline, block_graphs=args.block_graphs, stall_graphs=args.stall_graphs,
                 manifest=args.manifest, storage=args.storage, keep_ld_library_path=args.keep_ld_library_path,
                 color_scheme=args.color_scheme, service_workers=args.service_workers, subpath=args.subpath, mode=args.mode) as session:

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
            if args.subpath:
                checks.ok(f"the page is served by Python's own server (`-m http.server`, no isolation headers) at {session.base}")
            for name, size in (("nodes", 2), ("scan", 2), ("left out", 2)):
                checks.check(len(groups[name]) >= size, f"the notebook has the cells of '{name}'", f"found {sorted(groups[name])}")
            waiting = groups["nodes"] | groups["scan"] | groups["left out"]
            check_cells(checks, state, cells, waiting, "on opening")
            text = session.text()
            for needle in ("This page computes in your browser", "runs without a grid", "What a click costs", "named amplitudes"):
                checks.check(needle in text, f"the page says {needle!r}")
            isolation(checks, session, args, state, text)
            report["isolation"] = {"isolated": state["cross_origin_isolated"], "the page's script says": session.isolated_how, "the page was asked for": session.documents,
                                   "loaded again after [s]": session.reloaded_after}
            symbolica_licence(checks, session, directory, made_from, text)
            built = setup_stages(session)
            checks.check(not built, "opening the page built nothing: no set-up stage has run (pp_hj.progress.setup_log())", str(built))
            if args.storage:
                checks.check(session.worker_served >= 1, f"the page's worker runs with the line that makes the browser's storage fail (--storage {args.storage})")
            kept = evaluators_on_opening(checks, session, args, cells, groups, text)
            visit = {"visit": 1, "opened at": round(session.opened_at, 1), "idle after [s]": opened, "heap [MiB]": round(heap),
                     "fill": kept["record"].get("fill"), "removed": kept["record"].get("removed")}
            report["visits"] = [visit]
            without = args.block_graphs or args.stall_graphs or bool(args.manifest)
            feynman_graphs(checks, session, graphs, without, text, report, heap)
            themes(checks, session, args, report, "on opening", tabs=True)
            theme_setting(checks, session)
            stage("opened")
            if without:
                # the page without HEPKit is the page as it was: what it computes is tested without the block
                reader(checks, session, args, report)
                raise Finished
            costs = page_costs(args.mode)[graphs is not None]
            if args.mode == "edit":
                editor_offers(checks, session)
                visitors_edit(checks, session, args, cells, groups, graphs, report)
                state = session.state()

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
            wanted = ["compiling the two-loop coefficient functions of g g > H g", once_first, "in our measurements", "memory grows by about", STANDS_STILL]
            missing = [phrase for phrase in wanted if phrase not in said]
            checks.check(not missing, f"while the coefficient functions of g g > H g compile, the display names them, says {once_first}, what it took and that the page cannot update",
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
                         and f"({once_first})" in table,
                         "the table of the nodes says what part of its seconds was one-time set-up, and names it", table[-400:])
            built = setup_stages(session)
            report["nodes"]["set-up stages"] = built
            two_loop = [stage for stage in built if stage[1] == 2]
            checks.check(two_loop == [("coefficients", 2, "g g > H g")], "the first button built the two-loop coefficient functions of g g > H g and nothing else of two loops", str(built))
            kept = kept_after(checks, session, args, "after the first button")
            visit["nodes"] = {"idle after [s]": round(took, 1), "heap [MiB]": round(heap), "done at": round(time.time(), 1), "writes": kept["record"].get("writes")}

            first_click = took

            # -- the W and Z scan -----------------------------------------------------------------
            mark = state["events"]
            began = time.monotonic()
            session.click(SCAN_BUTTON)
            first = session.wait_text("building the electroweak engine", 60)
            checks.ok(f"'{SCAN_BUTTON}': a progress display after {first:.1f} s, while the cell computes")
            said = one_line(session.text())
            wanted = ["building the electroweak engine, whose projection onto the form factors is compiled first", once_later, "in our measurements", STANDS_STILL]
            missing = [phrase for phrase in wanted if phrase not in said]
            checks.check(not missing, f"while the electroweak engine is built, the display names it, says {once_later}, what it took and that the page cannot update",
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
            kept = kept_after(checks, session, args, "after the scan")
            visit["scan"] = {"idle after [s]": round(took, 1), "heap [MiB]": round(heap), "done at": round(time.time(), 1), "writes": kept["record"].get("writes")}
            if args.mode == "edit" and not args.storage:
                marimo_writes_back(checks, session, args)
            visit["set-up stages"] = [(stage["kind"], stage["loops"], stage["subject"], round(stage["seconds"], 2), stage["text"]) for stage in setup_log(session)]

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
            checks.check(len(own) == 1 and named == (own[0]["seconds"] >= 0.5) and own[0]["once"] == once_later,
                         f"the first evaluation of {OTHER_LABEL} compiled its own coefficient functions, {once_later}"
                         + (f" ({own[0]['seconds']:.1f} s{', which its table names' if named else ''})" if len(own) == 1 else ""),
                         f"{own}; the table says {one_line(table)[-400:]!r}")
            report["controls"]["set-up stages"] = [(stage["kind"], stage["loops"], stage["subject"], round(stage["seconds"], 2)) for stage in log]
            values = [v for term in other.get("values", {}).values() for v in term]
            good = other.get("process") == OTHER_PROCESS and values and all(math.isfinite(v) for v in values) and all(f is None for f in other["failures"])
            checks.check(bool(good) and OTHER_LABEL in table, f"the controls drive the node cells: {OTHER_LABEL} at the two nodes", str(other)[:300])
            if good:
                shown(checks, f"{OTHER_LABEL} at the two nodes", table, values, range(3, 10))

            # -- with --off-nodes and later visits: a visitor's points off the nodes, which the
            # browser then keeps for the last visit ---------------------------------------------
            off_nodes = off_the_nodes(checks, session, args, report, 1) if args.off_nodes and args.visits > 1 else None

            # -- what the browser keeps of this visit, and the visits after it ---------------------
            kept = kept_after(checks, session, args, "at the end of the visit")
            visit["writes"], visit["kept"] = kept["record"].get("writes"), {name: entry[0] for name, entry in (kept["stored"] or {}).items()}
            visit["left at"] = round(time.time(), 1)
            if not args.storage:
                counted = f"({len(kept['files'])} files, {megabytes(kept['files'])})"
                checks.check(HAS_KEPT in one_line(session.text()) and counted in one_line(session.text()),
                             f"the notice under the title says that this browser has kept what this visit compiled {counted}")
            themes(checks, session, args, report, "at the end of the visit")
            first_visit = {"numbers": numbers, "first click [s]": first_click}
            for number in range(2, args.visits + 1):
                left = {name: entry[0] for name, entry in (session.stored(kept["record"]["directory"]) or {}).items()} if kept["record"].get("directory") else {}
                stale = aged = None
                if args.stale and number == 2:
                    stale, aged = age_storage(session, kept["record"]["directory"], left)
                    left[stale] = 1000
                    print(f"--stale: the storage holds {stale}, unused for {STALE_DAYS} days; {aged} is {AGED_DAYS} days old", flush=True)
                kept = later_visit(checks, session, args, report, number, graphs, cases, first_visit, left, stale, aged)
            if args.off_nodes:
                off_the_nodes(checks, session, args, report, args.visits, off_nodes)
            own = session.stored(MARIMO_DATABASE)
            if args.mode == "edit":
                checks.check(set(own or {}) <= {"notebook.py"}, "marimo's own database of the browser's storage (/marimo) holds its notebook and nothing else",
                             f"it holds {sorted(own or {})}")
            else:
                checks.check(not own, "nothing is in marimo's own database of the browser's storage (/marimo): the page exchanged only the mount of the evaluator cache",
                             f"it holds {sorted(own or {})}")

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
        report["seconds"] = session.elapsed()
        try:
            report["page_cells"] = session.state()["cells"]
            if args.screenshot:
                session.screenshot(Path(args.screenshot))
        except Exception as error:  # noqa: BLE001
            checks.fail(f"the page could not be read at the end: {type(error).__name__}: {str(error)[:300]}")
    return checks, report


class Finished(Exception):
    """The run ends here, as planned (a run that tests one thing only)."""


def age_storage(session: Session, directory: str, left: dict[str, int]) -> tuple[str, str]:
    """--stale: give the browser's storage a file that no visit used for STALE_DAYS, under a
    name pp_hj could have given it, and age the smallest file of the two-loop coefficient
    functions of g g > H g, which the next visit loads, to AGED_DAYS. Returns their names."""
    used = [name for name in left if name.startswith("qcd-gghg-2l-")]
    if not used:
        raise Failed(f"--stale: the storage holds no file of the two-loop coefficient functions of g g > H g ({sorted(left)})")
    aged = min(used, key=lambda name: left[name])
    stale = "qcd-gghg-2l-ytqcd-" + "0" * 32 + ".bin"
    session.page.evaluate(_AGE, [directory, f"{directory}/{stale}", f"{directory}/{aged}", STALE_DAYS, AGED_DAYS])
    return stale, aged


def later_visit(checks: Checks, session: Session, args: argparse.Namespace, report: dict, number: int, graphs: dict | None, cases: dict,
                first: dict, left: dict[str, int], stale: str | None, aged: str | None) -> dict:
    """A visit after the first, in the same browser context: the page is opened again and both
    buttons are pressed. `left`: the files the browser's storage holds, with their bytes;
    `stale`, `aged`: the files --stale put there or aged. With what the visits before compiled
    in the storage, the first clicks must read it and compile nothing; where the storage holds
    nothing (it failed), the visit compiles again. The values must be those of the first visit."""
    when = f"visit {number}: "
    # the visit after a save is a reload of the page, at the address the save left; the others open the page's own
    address = session.saved_address if number == 2 else None
    if args.new_worker and number == 2:
        session.worker_version = 2
    session.open(address=address)
    state = session.wait_idle(args.open_timeout)
    opened, heap = session.now(), session.heap()
    cells = json.loads(session.python(_CELLS))
    groups = cell_groups(cells)
    print(f"visit {number}: idle after {opened:.1f} s, heap {heap:.0f} MiB", flush=True)
    check_cells(checks, state, cells, groups["nodes"] | groups["scan"] | groups["left out"], f"visit {number}, on opening")
    isolation(checks, session, args, state, session.text(), number)
    if args.new_worker and number == 2:
        new_worker(checks, session, number)
    if address:
        copy = session.page.evaluate(f"[(localStorage.getItem('marimo:file') ?? '').includes({json.dumps(VISITORS_EDIT)}), location.hash.startsWith('#code/')]")
        published = not any(VISITORS_EDIT in cell["code"] for cell in cells.values())
        checks.check(published and copy == [True, True], f"{when}the page was loaded again at the address the save left, and the browser still has the copies of the edited "
                     "notebook; the page shows the notebook as it was published, without the visitor's edit, as its notice says",
                     f"the edit is {'not ' if published else ''}in the notebook's cells; copy in the site's storage, in the address: {copy}")
    built = setup_stages(session)
    checks.check(not built, f"{when}opening the page built nothing and read nothing: no set-up stage has run", str(built))
    costs = page_costs(args.mode)[graphs is not None]
    kept = evaluators_on_opening(checks, session, args, cells, groups, session.text(), when, left, (stale,) if stale else (), costs)
    visit = {"visit": number, "opened at": round(session.opened_at, 1), "idle after [s]": opened, "heap [MiB]": round(heap),
             "fill": kept["record"].get("fill"), "removed": kept["record"].get("removed")}
    report["visits"].append(visit)
    checks.check(abs(heap / 1024 - gib(costs["opened"])) <= 0.1, f"{when}the page opened with {heap:.0f} MiB of WebAssembly memory, the {costs['opened']} its note quotes, to 0.1 GiB")
    if graphs is not None:
        drawn = json.loads(session.python(_GRAPHS))["state"]
        checks.check(drawn == "drawn", f"{when}the Feynman graphs are drawn", f"state {drawn!r}")
    held = {name for name in left if name != stale}
    reads = {"nodes": any(name.startswith("qcd-gghg-2l-") for name in held), "scan": any(name.startswith("projection-") for name in held)}

    def press(button: str, key: str, wanted: tuple[str, int, str], read: str, compiled: str) -> None:
        mark, began, before = state["events"], time.monotonic(), len(setup_log(session))
        session.click(button)
        after = session.wait_idle(args.cell_timeout, since=mark)
        took, heap = time.monotonic() - began, session.heap()
        print(f"visit {number}, '{button}': idle after {took:.1f} s, heap {heap:.0f} MiB", flush=True)
        check_cells(checks, after, cells, (groups["scan"] if key == "nodes" else set()) | groups["left out"], f"visit {number}, after '{button}'")
        stages = setup_log(session)[before:]
        own = [stage for stage in stages if (stage["kind"], stage["loops"], stage["subject"]) == wanted]
        texts = [stage["text"] for stage in stages]
        if reads[key]:
            checks.check(len(own) == 1 and own[0]["text"].startswith(read) and not any(text.startswith(("compiled", compiled)) for text in texts),
                         f"{when}'{button}' read what the browser kept and compiled nothing" + (f" ({own[0]['text']})" if len(own) == 1 else ""), str(texts))
        else:
            checks.check(len(own) == 1 and own[0]["text"].startswith(compiled), f"{when}'{button}' compiled again what no visit left in the browser's storage"
                         + (f" ({own[0]['text']})" if len(own) == 1 else ""), str(texts))
        visit[key] = {"idle after [s]": round(took, 1), "heap [MiB]": round(heap), "done at": round(time.time(), 1)}
        state.update(events=after["events"], cells=after["cells"])

    press(NODES_BUTTON, "nodes", ("coefficients", 2, "g g > H g"), "read the compiled two-loop coefficient functions of g g > H g from the evaluator cache",
          "compiled the two-loop coefficient functions of g g > H g")
    figure = costs["read"] if reads["nodes"] else costs["nodes"]
    heap = visit["nodes"]["heap [MiB]"]
    checks.check(abs(heap / 1024 - gib(figure)) <= 0.1, f"{when}the first button brought the WebAssembly memory to {heap} MiB, the {figure} its note quotes, to 0.1 GiB")
    if reads["nodes"]:
        took = visit["nodes"]["idle after [s]"]
        checks.check(took < 0.6 * first["first click [s]"], f"{when}that click took {took:.1f} s, after {first['first click [s]']:.1f} s at the first visit, which compiled")
    after = kept_after(checks, session, args, f"visit {number}, after the first button")
    visit["nodes"]["writes"] = after["record"].get("writes")
    if aged:
        moved = (after["stored"] or {}).get(aged, [0, 0.0])[1]
        checks.check(aged in after["files"] and abs(after["now"] - moved) < 900,
                     f"{when}the file that was {AGED_DAYS} days old was kept and loaded, and its time in the browser's storage is that of this visit ({aged})",
                     f"its time in the storage is {after['now'] - moved:.0f} s old")
    press(SCAN_BUTTON, "scan", ("electroweak engine", 2, ""), "built the electroweak engine and read its compiled projection onto the form factors from the evaluator cache",
          "built the electroweak engine and compiled its projection onto the form factors")
    after = kept_after(checks, session, args, f"visit {number}, after the scan")
    visit["scan"]["writes"] = after["record"].get("writes")
    visit["set-up stages"] = [(stage["kind"], stage["loops"], stage["subject"], round(stage["seconds"], 2), stage["text"]) for stage in setup_log(session)]
    visit["writes"], visit["kept"] = after["record"].get("writes"), {name: entry[0] for name, entry in (after["stored"] or {}).items()}
    visit["left at"] = round(time.time(), 1)

    numbers = json.loads(session.python(_VALUES))
    differ = differing(first["numbers"], numbers)
    checks.check(not differ, f"{when}the calculator's inputs, g g > H, the two nodes and the W and Z scan are the values of the first visit, bit for bit, with their error estimates",
                 f"they differ in {differ}")
    nodes, case = numbers.get("nodes"), cases["two-loop QCD at shipped nodes, g g > H g"]
    if nodes is not None:
        compare(checks, f"visit {number}, two-loop QCD at the two nodes", nodes, case, case["exact"])
    scan, case = numbers.get("ew"), cases.get("the notebook's W and Z scan, g g > H g")
    if scan is not None and case is not None:
        compare(checks, f"visit {number}, the W and Z scan", scan, case, case["exact"])
    return after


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
    # what the first load of a page had open when the page loaded itself again (to become cross-origin isolated)
    # (and what the service worker was fetching for such a request: a fetch of the worker that fails for
    # a request the page still waits for fails that request too, which is reported as the page's)
    ended = [r for r in session.failed_requests if any(word in str(r["failure"]) for word in ABORTED) and (r["worker"] or any(a < r["number"] <= b for a, b in session.reloads))]
    lost = [f"{r['url']} ({r['failure']})" for r in session.failed_requests if r["url"] not in session.blocked and r not in ended]
    # (a request the test leaves without an answer is neither failed nor answered)
    # A self-contained page asks its own package index (packages/index-<digest>/) for every package and
    # gets a 404 for those that come from its lock file: marimo's way, not a missing file.
    lookups = [r for r in session.bad_responses if args.offline and r["status"] == 404 and re.search(r"/packages/index(-[0-9a-f]{16})?/", r["url"])]
    lost += [f"{r['url']} (HTTP {r['status']})" for r in session.bad_responses if r not in lookups and r["url"] not in session.blocked]
    aside = [f"{len(lookups)} lookup(s) in the page's own package index"] * bool(lookups) + [f"{len(ended)} that the page's second load ended"] * bool(ended)
    checks.check(not lost, "every request of the page was answered" + (f" ({' and '.join(aside)} aside)" if aside else ""), "; ".join(lost[:5]))
    if args.offline:
        elsewhere = [url for url in session.blocked if not url.startswith(session.origin)]
        elsewhere += [url for url in session.requests if not url.startswith((session.origin, "data:", "blob:")) and url not in elsewhere]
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
    parser.add_argument("--mode", choices=["edit", "run"], default="edit")
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--no-graphs", action="store_true")
    parser.add_argument("--block-graphs", action="store_true")
    parser.add_argument("--stall-graphs", action="store_true")
    parser.add_argument("--manifest", choices=["missing", "refused"])
    parser.add_argument("--visits", type=int, default=1, help="visits of the page in one browser context")
    parser.add_argument("--stale", action="store_true", help="with --visits 2 or more: the storage holds a stale file before the second visit")
    parser.add_argument("--storage", choices=sorted(BROKEN_STORAGE), help="the browser's storage fails in this way")
    parser.add_argument("--hepkit-wheels", help="with --offline: the directory the export takes HEPKit's wheels from, instead of PyPI")
    parser.add_argument("--wheel", help="the wheel to export with (default: the one in dist)")
    parser.add_argument("--no-export", action="store_true")
    parser.add_argument("--no-isolation", action="store_true")
    parser.add_argument("--service-workers", choices=["block"], help="the browser allows no service worker")
    parser.add_argument("--subpath", help="serve the page with Python's own server (`-m http.server`), below this path of it")
    parser.add_argument("--new-worker", action="store_true", help="with --visits 2 or more: the host delivers another version of the page's service worker from the second visit on")
    parser.add_argument("--color-scheme", choices=["light", "dark"], help="the theme the browser asks for (default: light)")
    parser.add_argument("--interrupt", action="store_true")
    parser.add_argument("--off-nodes", action="store_true", help="an edit-mode page: at the end, run the node cell twice at points off the nodes; the second run builds no kernel (with --visits: also at the end of the first visit, and the last visit reads the kernel)")
    parser.add_argument("--install-browser", action="store_true", help="let Playwright download the browser first if it is missing")
    parser.add_argument("--keep-ld-library-path", action="store_true", help="start the browser (and that of a self-contained export) with this process's LD_LIBRARY_PATH")
    parser.add_argument("--screenshot")
    parser.add_argument("--screenshot-stages", action="store_true")
    parser.add_argument("--report")
    parser.add_argument("--timeout", type=float, help="seconds for the whole test (default 1500, 400 more for every visit after the first, 600 more with --off-nodes and 300 more with both)")
    parser.add_argument("--open-timeout", type=float, default=600, help="seconds for the page to load and run its first cells")
    parser.add_argument("--cell-timeout", type=float, default=600, help="seconds for the cells of one button")
    args = parser.parse_args(argv)

    directory = Path(args.directory).resolve()
    plain = args.no_isolation or bool(args.subpath)  # a host that sends no isolation headers
    if args.interrupt and (args.mode != "edit" or (plain and args.service_workers == "block")):
        parser.error("--interrupt needs an edit-mode page that is cross-origin isolated: by its host, or by its own service worker")
    if args.subpath and args.storage:
        parser.error("--subpath serves the page as it is, with Python's own server: --storage needs the test's own")
    if args.off_nodes and (args.mode != "edit" or args.block_graphs or args.stall_graphs or args.manifest):
        parser.error("--off-nodes edits a cell of an edit-mode page after its buttons were pressed")
    if args.new_worker and (args.visits < 2 or args.mode != "edit" or not args.no_isolation or args.service_workers or args.browser != "chromium"):
        parser.error("--new-worker needs --visits 2 or more, an edit-mode page, --no-isolation, service workers, and Chromium (whose service workers Playwright shows)")
    without = [bool(args.block_graphs), bool(args.stall_graphs), bool(args.manifest)]
    if any(without) and (args.no_graphs or args.interrupt or sum(without) > 1):
        parser.error("--block-graphs, --stall-graphs and --manifest each test the page that cannot get HEPKit, and nothing else")
    if args.screenshot_stages and not args.screenshot:
        parser.error("--screenshot-stages needs --screenshot FILE")
    if args.visits < 1 or (any(without) and (args.visits > 1 or args.storage)):
        parser.error("--visits counts from 1; --visits and --storage test the page that has HEPKit or was exported without it")
    if args.stale and (args.visits < 2 or args.storage):
        parser.error("--stale needs --visits 2 or more, and a storage that works")
    if args.timeout is None:
        args.timeout = 1500 + 400 * (args.visits - 1) + 600 * args.off_nodes + 300 * (args.off_nodes and args.visits > 1)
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
