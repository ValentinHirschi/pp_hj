"""The browser page's own Python, ``example/_display.py``, as far as it can be tested without a
browser: what the page says of its Feynman graphs, whatever becomes of HEPKit, and how it keeps
pp_hj's compiled evaluators in the browser's storage, whatever becomes of that.

The page reads in its manifest which release of HEPKit to load and what a browser downloads
for it, installs the package after its other cells, and tells the cells that speak of the
graphs. Here the browser's parts are stand-ins (the fetch of the manifest, the installer, the
package), and the functions of the page are called as its cells call them:

* a manifest that is missing, one that could not be fetched, one that was not answered and
  one that names no release give four different sentences, and a page that was exported
  without graphs a fifth; none of them loads anything;
* a failed download is told with the first sentence of the installer's error, without its
  advice to the author of a page; a download that does not come is given up;
* HEPKit that is loaded and draws fewer graphs than it should is a failure with its own
  sentence (pp_hj's own three drawings of the effective vertex do not count as HEPKit's);
* the section text promises a graph, and the page names HEPKit's own Symbolica, only where
  the page has or still expects HEPKit; the notes under the two buttons quote the memory of
  a page with HEPKit or without;
* the notice under the title says what a visitor can do on the page it stands on: on an
  editable page (the default of `just wasm-notebook`) that it can be edited, whether ■ stops an
  evaluation there, and that edits are not kept between visits; on a run-mode page that a
  started cell runs to its end;
* the charts have no ink and no ground of one theme: their texts and guides take the colour of
  the page's text, and only the series have colours of their own.

The compiled evaluators. The page mounts pp_hj's evaluator cache directory on the browser's
storage (Emscripten's IDBFS), fills it before any cell computes and writes it back after the
cells of a button. Here the storage is a stand-in with IDBFS's behaviour (an exchange makes one
side the copy of the other, times included, and answers through a callback), and the page's own
functions do the rest:

* a first visit finds nothing, says that the first clicks compile once in this browser and
  that the page keeps what it compiled, and writes back what pp_hj compiled and the time of a
  file that pp_hj loaded; a visit that changed nothing writes nothing;
* a later visit gets the files back and says which button reads; the files that no visit used
  for 30 days are removed, from the storage too, and the others are kept;
* only the page's own mount is exchanged with the storage, never every mount of the page;
* a storage that cannot be read, or does not answer, leaves the page compiling at every visit,
  and a write that fails leaves what the visit compiled unkept; the page says either, pp_hj is
  told that its cache is kept only while the storage works, and no call raises;
* natively none of it does anything, and in the notebook the cells that compute run after the
  cell that fills the directory, and the cells that write back after the cells they keep.

``just wasm-notebook-test`` tests the page itself in a browser, with its variants.
"""

import ast
import asyncio
import html
import importlib.metadata
import importlib.util
import json
import os
import pathlib
import re
import sys
import time
import types

import pytest

from conftest import REPOSITORY

pytestmark = [
    pytest.mark.native("the display helpers of the example, with marimo"),
    pytest.mark.skipif(
        importlib.util.find_spec("marimo") is None or importlib.util.find_spec("altair") is None,
        reason="example/_display.py needs marimo and altair",
    ),
]

MANIFEST = '{"graphs": {"install": ["symbolica==9.9.9", "symbolica-fonts==9.9.9"], "from": "pypi", "bytes": 43240421}}'
ADVICE = "Can't fetch metadata for 'symbolica'. Please make sure you have entered a correct package name and correctly specified index_urls (if you changed them)."


class Response:
    def __init__(self, status: int, text: str = ""):
        self.status, self.ok, self._text = status, 200 <= status < 300, text

    async def string(self) -> str:
        return self._text


class Entry:
    """An amplitude of a catalogue: drawn by HEPKit (``dot``) or by pp_hj itself."""

    def __init__(self, name: str, hepkit: bool, drawn: bool):
        self.name, self.dot, self._drawn = name, "digraph g {}" if hepkit else None, drawn

    def graph(self):
        return "<svg/>" if self._drawn else None


class Catalogue(list):
    def draw_graphs(self) -> int:
        return sum(entry.graph() is not None for entry in self)


def catalogue(hepkit_draws: int) -> Catalogue:
    """Twelve graphs of HEPKit, of which it draws `hepkit_draws`, and pp_hj's own three."""
    return Catalogue([Entry(f"h{k}", True, k < hepkit_draws) for k in range(12)] + [Entry(f"e{k}", False, True) for k in range(3)])


@pytest.fixture
def page(monkeypatch):
    """example/_display.py as the browser page has it, and what the page's browser does: `fetch`
    answers the request for the manifest, `install` is the installer's coroutine."""
    spec = importlib.util.spec_from_file_location("_display_under_test", REPOSITORY / "example" / "_display.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    browser = types.SimpleNamespace(fetch=None, install=None, asked=[], installed=[], options=[])

    async def pyfetch(url, **options):
        browser.asked.append(url)
        browser.options.append(options)
        return await browser.fetch()

    async def install(requirements, deps=True):
        browser.installed.append((list(requirements), deps))
        await browser.install()

    def state(initial):
        """marimo's state: what is read, and the function that sets it."""
        held = [initial]
        return (lambda: held[0]), (lambda value: held.__setitem__(0, value))

    monkeypatch.setattr(module, "BROWSER", True)
    monkeypatch.setattr(module.mo, "notebook_location", lambda: pathlib.PurePosixPath("/page"))
    monkeypatch.setattr(module.mo, "state", state)
    monkeypatch.setattr(importlib.metadata, "version", lambda name: "9.9.9")
    for name, content in (
        ("pyodide", {}), ("pyodide.http", {"pyfetch": pyfetch}), ("micropip", {"install": install}),
        ("symbolica", {}), ("symbolica.community", {"hepkit": types.ModuleType("hepkit")}),
    ):  # fmt: skip
        stand_in = types.ModuleType(name)
        stand_in.__dict__.update(content)
        monkeypatch.setitem(sys.modules, name, stand_in)
    module.browser = browser
    return module


def answered(text: str, status: int = 200):
    async def fetch():
        return Response(status, text)

    return fetch


async def nothing():
    return None


async def never():
    await asyncio.sleep(3600)


def opened(page, fetch):
    """Open the page: the state of its graphs as its first cells get it. (A visit reads the
    manifest once: this is a new one.)"""
    page.browser.fetch = fetch
    page._MANIFEST = None
    graphs, set_graphs = asyncio.run(page.graphs_state())
    return graphs, set_graphs


def text_of(element) -> str:
    """The text a reader sees of a marimo element, on one line: its markup decoded (a callout
    carries its HTML as JSON in an attribute) and its tags dropped, so `code` comes without
    its backticks."""
    text = html.unescape(element.text)
    text = re.sub(r"\\u([0-9a-fA-F]{4})", lambda match: chr(int(match.group(1), 16)), text).replace('\\"', '"')
    return " ".join(re.sub(r"<[^>]+>", "", text).split())


def test_a_page_that_cannot_read_which_release_to_load_says_which_way(page, monkeypatch):
    monkeypatch.setattr(page, "MANIFEST_PATIENCE", 0.05)

    async def refused():
        raise OSError("Failed to fetch")

    cases = {
        "missing": answered("not found", 404),
        "refused by the host": answered("unavailable", 503),
        "refused": refused,
        "unanswered": never,
        "unreadable": answered("<html>a page of the host</html>"),
        "of another tool": answered('{"made_from": {}}'),
        "without graphs": answered('{"graphs": null}'),
    }
    said = {}
    for name, fetch in cases.items():
        graphs, set_graphs = opened(page, fetch)
        asyncio.run(page.load_graphs(catalogue(12), set_graphs))
        # the state says why from the first cell on, and nothing is installed
        assert graphs() == page.PAGE_GRAPHS["without"] == page.GRAPHS_LOADED["failure"] and not page.browser.installed, name
        said[name] = graphs()
        note = text_of(page._graphs_note(graphs()))
        assert "Without Feynman graphs" in note and graphs().replace("`", "") in note, note
        # such a page promises no graph, names no second Symbolica and quotes the memory without HEPKit
        assert "Feynman graph" not in text_of(page.amplitudes_section(graphs))
        assert "Symbolica of its own" not in note
        cost = page.COSTS[False]
        assert cost["nodes"] in text_of(page.node_cost(graphs)) and cost["scan"] in text_of(page.scan_cost(graphs))
    assert page.browser.asked == ["/page/pp_hj-page.json"] * len(cases)
    assert "it has no manifest" in said["missing"] and "HTTP 404" in said["missing"]
    # an answer of the host that is not "not found" is no missing manifest
    assert "could not be loaded" in said["refused by the host"] and "was refused by the page's host (HTTP 503)" in said["refused by the host"]
    assert "it has no manifest" not in said["refused by the host"]
    assert "could not be fetched (OSError: Failed to fetch)" in said["refused"]
    assert "did not arrive within" in said["unanswered"]
    assert said["unreadable"] == said["of another tool"] and "does not say which release to load" in said["unreadable"]
    assert said["without graphs"] == "was left out when this page was exported (`just wasm-notebook --no-graphs`)"
    assert len(set(said.values())) == 6, said


def test_the_page_loads_hepkit_last_and_says_what_it_drew(page):
    graphs, set_graphs = opened(page, answered(MANIFEST))
    assert graphs() == "loading" and page.PAGE_GRAPHS == {"install": ["symbolica==9.9.9", "symbolica-fonts==9.9.9"], "from": "pypi", "bytes": 43240421}
    # while it loads: the graphs are promised, with what a browser downloads for them
    note = text_of(page._graphs_note(graphs()))
    assert "The Feynman graphs come last" in note and ", 43 MB, which the page loads" in note and "Symbolica of its own" in note
    assert "with a representative Feynman graph" in text_of(page.amplitudes_section(graphs))
    with_hepkit = page.COSTS[True]
    assert with_hepkit["nodes"] in text_of(page.node_cost(graphs)) and with_hepkit["tab"] in text_of(page.node_cost(graphs))
    page.browser.install = nothing
    asyncio.run(page.load_graphs(catalogue(12), set_graphs))
    assert graphs() == "drawn" and page.browser.installed == [(["symbolica==9.9.9", "symbolica-fonts==9.9.9"], False)]
    assert page.GRAPHS_LOADED["drawn"] == 12 and page.GRAPHS_LOADED["packages"] == {"symbolica": "9.9.9", "symbolica-fonts": "9.9.9"}
    note = text_of(page._graphs_note(graphs()))
    assert "The Feynman graphs were drawn in your browser" in note and "(symbolica 9.9.9, symbolica-fonts 9.9.9)" in note
    assert "which the page loaded last: 43 MB." in note and "HEPKit holds a Symbolica of its own, a second copy on this page" in note
    assert "with a representative Feynman graph" in text_of(page.amplitudes_section(graphs))
    assert with_hepkit["opened"] in text_of(page.node_cost(graphs)) and with_hepkit["scan"] in text_of(page.scan_cost(graphs))
    # the cell runs again (an edit of a cell it depends on, on an editable page): nothing is
    # loaded again, and the page still says what the first load took
    took = page.GRAPHS_LOADED["seconds in all"]
    asyncio.run(page.load_graphs(catalogue(12), set_graphs))
    assert graphs() == "drawn" and len(page.browser.installed) == 1 and page.GRAPHS_LOADED["seconds in all"] == took
    # the figures of the two kinds of page differ, or the notes would not need to tell them apart
    assert all(page.COSTS[True][key] != page.COSTS[False][key] for key in ("nodes", "tab", "opened", "scan"))
    # an editable page quotes its own figures for the tab (the editor's second Python is in it), the same for the rest
    page._MANIFEST = {"page": json.loads(manifest_of("edit"))}
    editor = page.EDITOR_COSTS[True]
    assert set(editor) == {"tab", "read tab"} and editor["tab"] != with_hepkit["tab"] and set(page.EDITOR_COSTS) == {True, False}
    assert editor["tab"] in text_of(page.node_cost(graphs)) and with_hepkit["tab"] not in text_of(page.node_cost(graphs))
    assert with_hepkit["nodes"] in text_of(page.node_cost(graphs)) and with_hepkit["scan"] in text_of(page.scan_cost(graphs))


def test_hepkit_that_draws_fewer_graphs_than_it_should_is_a_failure(page):
    graphs, set_graphs = opened(page, answered(MANIFEST))
    page.browser.install = nothing
    # as without its fonts: it draws none of its twelve, and pp_hj's own three are there
    asyncio.run(page.load_graphs(catalogue(0), set_graphs))
    assert graphs() == "was loaded and drew 0 of its 12 graphs" == page.GRAPHS_LOADED["failure"]
    note = text_of(page._graphs_note(graphs()))
    assert "Feynman graphs are missing" in note and "was loaded and drew 0 of its 12 graphs; the table shows the graphs there are" in note
    assert "The Feynman graphs were drawn" not in note
    # HEPKit is in the page's memory all the same: its Symbolica is named, and the notes quote that memory
    assert "Symbolica of its own" in note and page.COSTS[True]["nodes"] in text_of(page.node_cost(graphs))
    # but the section no longer promises a graph for every amplitude
    assert "Feynman graph" not in text_of(page.amplitudes_section(graphs))
    graphs, set_graphs = opened(page, answered(MANIFEST))
    asyncio.run(page.load_graphs(catalogue(7), set_graphs))
    assert graphs() == "was loaded and drew 7 of its 12 graphs"


def test_a_download_that_fails_or_does_not_come_leaves_the_page_without_graphs(page, monkeypatch):
    async def refused():
        raise ValueError(ADVICE)

    graphs, set_graphs = opened(page, answered(MANIFEST))
    page.browser.install = refused
    asyncio.run(page.load_graphs(catalogue(12), set_graphs))
    # the first sentence of the installer's error, not its advice on package names and index URLs
    assert graphs() == "could not be loaded: its download failed (ValueError: Can't fetch metadata for 'symbolica')"
    note = text_of(page._graphs_note(graphs()))
    assert "Without Feynman graphs" in note and "index_urls" not in note and "Symbolica of its own" not in note
    assert "Feynman graph" not in text_of(page.amplitudes_section(graphs)) and page.COSTS[False]["nodes"] in text_of(page.node_cost(graphs))
    monkeypatch.setattr(page, "HEPKIT_PATIENCE", 0.05)
    graphs, set_graphs = opened(page, answered(MANIFEST))
    page.browser.install = never
    asyncio.run(page.load_graphs(catalogue(12), set_graphs))
    assert graphs() == "did not arrive within 0 s, and the page stopped waiting for it"
    assert page.COSTS[False]["scan"] in text_of(page.scan_cost(graphs))
    # reasons of every length come out as one line of bounded length
    assert page._reason(RuntimeError("x" * 500)).endswith("…") and len(page._reason(RuntimeError("x" * 500))) == 241
    assert page._reason(KeyError()) == "KeyError" and page._reason(OSError("a\n  b. See c")) == "OSError: a b"


def test_elsewhere_the_page_functions_do_nothing(page, monkeypatch, tmp_path):
    # the native notebook: pp_hj draws the graphs when it displays the table
    monkeypatch.setattr(page, "BROWSER", False)
    assert asyncio.run(page.graphs_state()) == (None, None)
    asyncio.run(page.load_graphs(catalogue(12), None))
    assert page.node_cost(None) is None and page.scan_cost(None) is None and not page.browser.asked
    assert "with a representative Feynman graph" in text_of(page.amplitudes_section(None))
    # and its evaluator cache is on disk: nothing is mounted, set or written, and the cells get None
    monkeypatch.setenv(page.EVALUATOR_CACHE_VARIABLE, str(tmp_path / "evaluators"))
    monkeypatch.delenv(page.KEPT_VARIABLE, raising=False)
    monkeypatch.setattr(page, "_mount", None)
    monkeypatch.setattr(page, "_exchange", None)
    assert asyncio.run(page.restore_evaluators()) == (None, None)
    asyncio.run(page.keep_evaluators(None, after=object()))
    assert page.KEPT_VARIABLE not in os.environ and not (tmp_path / "evaluators").exists() and not page.EVALUATORS
    assert page.node_cost(None, None) is None and page.scan_cost(None, None) is None
    assert "This page computes in your browser" not in text_of(page.title(None)) and "interrupt" in text_of(page.title(None))


# --- what a visitor can do, and the two themes -----------------------------------------------


def manifest_of(mode: str) -> str:
    """The manifest of a page that was exported in this mode (run or edit)."""
    return json.dumps({"made_from": {"mode": mode}, **json.loads(MANIFEST)})


def test_the_notice_says_what_a_visitor_can_do_on_the_page_it_stands_on(page, monkeypatch):
    # a page that has not read its manifest, or could not, does not know its mode and names neither
    monkeypatch.setattr(page, "_cross_origin_isolated", lambda: False)
    assert page._page_mode() is None
    said = text_of(page.title(None))
    assert "unless the page shows marimo's ■" in said and "(this one is not)" in said
    assert "The notebook can be edited" not in said and "run mode" not in said and "This page runs Symbolica" in said

    # a run-mode page: no interrupt button
    page._MANIFEST = {"page": json.loads(manifest_of("run"))}
    assert page._page_mode() == "run"
    said = text_of(page.title(None))
    assert "a page in marimo's run mode has no interrupt button" in said and "this one is not)" in said
    assert "The notebook can be edited" not in said and "This page runs Symbolica" in said

    # an editable page that is cross-origin isolated: ■ stops an evaluation
    page._MANIFEST = {"page": json.loads(manifest_of("edit"))}
    monkeypatch.setattr(page, "_cross_origin_isolated", lambda: True)
    said = text_of(page.title(None))
    assert "This page computes in your browser" in said and "The notebook can be edited: this is marimo's editor" in said
    assert "■ above it stops a running evaluation within about a second" in said and "cannot stop" not in said
    assert "run mode" not in said and "A started cell runs to its end" not in said and "This page runs Symbolica" in said
    # what becomes of edits, in marimo 0.26: the published notebook at every visit
    assert "Edits are not kept between visits: the page opens as it was published every time, also after a save (Ctrl-S) and after a reload" in said
    assert "export a changed notebook to keep it" in said and "the two long cells among them only once their button was pressed" in said
    # an editable page that could not be isolated says that it cannot interrupt, and why
    monkeypatch.setattr(page, "_cross_origin_isolated", lambda: False)
    said = text_of(page.title(None))
    assert "■ above it cannot stop an evaluation on this page, so a started cell runs to its end" in said
    assert "the page's service worker could not add them" in said and "stops a running evaluation" not in said


def test_the_node_section_says_what_a_point_off_the_nodes_costs(page, monkeypatch):
    # in the browser a visitor can change the points of the node cell: the section says that a
    # point off the nodes builds the two-loop kernel, with the range that pp_hj's display quotes
    # for that stage (crates/pp_hj/src/setup.rs), and that a browser that keeps the page's
    # evaluators keeps it, while without that storage every visit builds it
    said = text_of(page.node_section(page.mo.md("the controls")))
    assert "The master integrals of a node are stored, not transported" in said
    assert "the first such point builds the two-loop transport kernel (60 to 90 s, whatever calculator asks for it)" in said
    assert "A browser that keeps what this page compiles keeps the kernel too, and a later visit reads it" in said
    assert "without that storage every visit builds it once" in said
    assert "a later one costs its transport only" in said and "Leave the code alone while the kernel is built" in said
    setup = (REPOSITORY / "crates" / "pp_hj" / "src" / "setup.rs").read_text()
    assert '(true, true, _) => Some("60 to 90 s")' in setup
    # natively the grid decides, and the notebook says nothing of a page
    monkeypatch.setattr(page, "BROWSER", False)
    assert "transport kernel" not in text_of(page.node_section(page.mo.md("the controls")))


def test_the_page_reads_its_manifest_once_and_its_mode_in_it(page, storage):
    # the page's first cell reads the manifest on the way, so that the title knows the page's mode
    page.browser.fetch = answered(manifest_of("edit"))
    _, kept = asyncio.run(page.restore_evaluators())
    assert page._page_mode() == "edit" and len(page.browser.asked) == 1 and page.browser.asked[0].endswith("/page/pp_hj-page.json")
    # revalidated: a static host lets a browser keep the manifest of the page this one replaced
    assert page.browser.options == [{"cache": "no-cache"}]
    assert "The notebook can be edited" in text_of(page.title(kept))
    # the cell of the graphs reads the same answer: nothing is asked for twice
    graphs, _ = asyncio.run(page.graphs_state())
    assert graphs() == "loading" and len(page.browser.asked) == 1 and page.PAGE_GRAPHS["install"] == ["symbolica==9.9.9", "symbolica-fonts==9.9.9"]
    asyncio.run(page.restore_evaluators())
    assert len(page.browser.asked) == 1
    # a manifest that names another mode, none, or is not one: the page does not guess
    for content in ('{"made_from": {"mode": "app"}, "graphs": null}', '{"graphs": null}', "[1, 2]", "not json"):
        page._MANIFEST = None
        page.browser.fetch = answered(content)
        asyncio.run(page._manifest())
        assert page._page_mode() is None, content
        assert "unless the page shows marimo's ■" in text_of(page.title(kept))


class Evaluated(dict):
    """The result of an evaluation, as far as the figures read one."""

    def __init__(self, points, values, seconds=12.0):
        super().__init__(values=values, relative_errors={term: [3e-9] * points for term in values})
        self.s = [float(300 + 100 * k) ** 2 for k in range(points)]
        self.z = [0.1 + 0.2 * k for k in range(points)]
        self.seconds, self.setup = seconds, []


def colours(spec) -> set:
    """Every colour a Vega-Lite specification names, wherever it stands."""
    found = set()
    if isinstance(spec, dict):
        for value in spec.values():
            found |= colours(value)
    elif isinstance(spec, list):
        for value in spec:
            found |= colours(value)
    elif isinstance(spec, str) and (re.fullmatch(r"#[0-9a-fA-F]{3,8}", spec) or spec.lower() in ("white", "black", "currentcolor", "transparent")):
        found.add(spec)
    return found


def test_the_charts_are_drawn_for_a_light_ground_and_for_a_dark_one(page):
    scan = {channel: Evaluated(3, {term: [1.0, 2.0, 3.0] for term in ("2Re(qcd2lt top*)", "|top|^2", "2Re(qcd2lb bottom*)", "|bottom|^2")})
            for channel in page.CHANNELS}
    electroweak = Evaluated(3, {term: [1.0, 2.0, 3.0] for term in ("2Re(W HEFT*)", "2Re(Z HEFT*)", "|HEFT|^2")})
    light, dark = page.ON_LIGHT, page.ON_DARK
    assert not set(light) & set(dark) and dark.text == "#e8ebef"
    figures = (
        (lambda ink: page._scan_figure(scan, 1e-5, ink), {page.TOP, page.BOTTOM}),
        (lambda ink: page._ew_figure(electroweak, 500.0, 1e-5), {page.W, page.Z}),
    )
    for draw, pair in figures:
        for ink in (light, dark):
            spec = page._inked(draw(ink), ink).to_dict()
            config = spec["config"]
            # no ground of its own, and every text and line in the ink of this ground
            assert config["background"] == "transparent" and "stroke" not in config["point"]
            assert (config["axis"]["labelColor"], config["axis"]["titleColor"]) == (ink.faint, ink.faint)
            assert (config["axis"]["domainColor"], config["axis"]["tickColor"], config["axis"]["gridColor"]) == (ink.line, ink.line, ink.grid)
            assert (config["legend"]["labelColor"], config["title"]["color"], config["title"]["subtitleColor"]) == (ink.text, ink.text, ink.faint)
            # no other colour than those of the series of this chart: none of the other ground, no black, no white
            assert colours(spec) <= pair | set(ink) | {"transparent"}, colours(spec)
            assert pair <= colours(spec)
    # the page gets both drawings, and shows the one of its theme by marimo's class
    for chart in (page.scan_chart(scan, 1e-5), page.ew_chart(electroweak, 500.0, 1e-5)):
        markup = chart.text
        assert markup.count("<marimo-mime-renderer") == 2 and markup.index('class="pphj-on-light"') < markup.index('class="pphj-on-dark"')
        assert '.pphj-on-dark{display:none}:is(.dark,[data-theme="dark"]) .pphj-on-light{display:none}:is(.dark,[data-theme="dark"]) .pphj-on-dark{display:block}' in markup
        for ink in (light, dark):
            assert ink.text in markup and ink.grid in markup


# --- the compiled evaluators between visits ------------------------------------------------

DAY = 24 * 3600.0
GG, PROJECTION, ONE_LOOP = "qcd-gghg-2l-ytqcd-5847b2c1.bin", "projection-b3b41e67.bin", "qcd-gghg-1l-top-02d458fc.bin"
KERNEL = "transport-kernel-qcd-2l-0123456789abcdef0123456789abcdef.bin"


class Storage:
    """The browser's storage as the page meets it: Emscripten's FS with its IDBFS, of which the
    page uses `FS.mount`, the mount it returns and the exchange of that mount. An exchange makes
    the directory the copy of the stored files, or the stored files the copy of the directory,
    times included, and answers through its callback: with nothing, or with the browser's
    error. `held`: the stored files, their content and time by name."""

    def __init__(self):
        self.held: dict[str, tuple[bytes, float]] = {}
        self.exchanges: list[str] = []
        self.mounted: list[str] = []
        self.every_mount = 0  # calls of FS.syncfs, which exchanges every mount of the page
        self.fill_error = self.write_error = None  # what the browser answers instead
        self.answers = True  # False: it never answers
        self.filesystems = types.SimpleNamespace(IDBFS=types.SimpleNamespace(syncfs=self._exchange))

    def mount(self, kind, options, directory):
        assert kind is self.filesystems.IDBFS and os.path.isdir(directory) and not os.listdir(directory)
        self.mounted.append(directory)
        return types.SimpleNamespace(mount=types.SimpleNamespace(type=kind, mountpoint=directory))

    def syncfs(self, *arguments):
        self.every_mount += 1

    def _exchange(self, mount, fill, callback):
        self.exchanges.append("fill" if fill else "write")
        directory, error = mount.mountpoint, self.fill_error if fill else self.write_error
        if not self.answers:
            return
        if error is not None:
            callback(error)
            return
        if fill:
            for name in os.listdir(directory):
                os.remove(os.path.join(directory, name))
            for name, (content, modified) in self.held.items():
                (pathlib.Path(directory) / name).write_bytes(content)
                os.utime(os.path.join(directory, name), (modified, modified))
        else:
            self.held = {name: ((pathlib.Path(directory) / name).read_bytes(), os.path.getmtime(os.path.join(directory, name))) for name in os.listdir(directory)}
        callback(None)


class BrowserError:
    """An error of the browser as the page's Python sees it: its text is the name and the message."""

    def __init__(self, text: str):
        self.text = text

    def __str__(self) -> str:
        return self.text


@pytest.fixture
def storage(page, monkeypatch, tmp_path):
    """The page with a browser's storage: pp_hj's evaluator cache directory is a directory of
    this test, and the modules through which the page reaches Emscripten are stand-ins."""
    kept = Storage()

    class Promise:
        @staticmethod
        def new(executor):
            answer = asyncio.get_running_loop().create_future()
            executor(lambda value=None: answer.done() or answer.set_result(value), None)
            return answer

    for name, content in (
        ("js", {"Promise": Promise, "Object": types.SimpleNamespace(new=dict)}),
        ("pyodide.ffi", {"create_once_callable": lambda function: function, "jsnull": object()}),
        ("pyodide_js", {"FS": kept}),
    ):
        stand_in = types.ModuleType(name)
        stand_in.__dict__.update(content)
        monkeypatch.setitem(sys.modules, name, stand_in)
    monkeypatch.setenv(page.EVALUATOR_CACHE_VARIABLE, str(tmp_path / "evaluators"))
    monkeypatch.delenv(page.KEPT_VARIABLE, raising=False)
    kept.directory = tmp_path / "evaluators"
    return kept


def compile_into(storage, name: str, size: int = 1000) -> None:
    """pp_hj compiles an evaluator: a new file in its cache directory."""
    (storage.directory / name).write_bytes(b"x" * size)


def said(page, kept, graphs=lambda: "was left out"):
    """What the page says of the evaluators: under its title and under its two buttons."""
    return text_of(page.title(kept)), text_of(page.node_cost(graphs, kept)), text_of(page.scan_cost(graphs, kept))


def test_a_first_visit_compiles_once_in_this_browser_and_keeps_it(page, storage):
    evaluators, kept = asyncio.run(page.restore_evaluators())
    # mounted, filled, nothing found: pp_hj is told that its cache is kept, and the page says so
    assert storage.mounted == [str(storage.directory)] and storage.exchanges == ["fill"] and os.environ[page.KEPT_VARIABLE] == "1"
    assert kept() == page.Kept() and kept().works and page.EVALUATORS["fill"]["files"] == 0 and page.EVALUATORS["fill"]["error"] is None
    title, nodes, scan = said(page, kept)
    assert "The first click of each kind builds something once in this browser" in title
    assert "The page keeps what it compiles in this browser, in its storage for this site (IndexedDB; clearing the site's data in the browser removes it)" in title
    assert "once in this browser and subprocess the compilation" in nodes and "a later visit reads them in about half a second" in nodes
    assert "once in this browser 11 to 18 s before that" in scan and "a later visit builds the engine in 1 to 2 s" in scan
    assert page.COSTS[False]["nodes"] in nodes and page.COSTS[False]["scan"] in scan
    # the first button: pp_hj compiled, the cell that follows writes the directory back
    compile_into(storage, GG, 2_700_000)
    compile_into(storage, ONE_LOOP)
    asyncio.run(page.keep_evaluators(evaluators, after=object()))
    assert storage.exchanges == ["fill", "write"] and set(storage.held) == {GG, ONE_LOOP} and kept().written == (2, 2_701_000)
    assert "This browser has kept what this visit compiled (2 files, 3 MB)" in said(page, kept)[0]
    # a click that compiled and loaded nothing writes nothing
    asyncio.run(page.keep_evaluators(evaluators, after=object()))
    assert storage.exchanges == ["fill", "write"]
    # pp_hj sets the time of a file that it loads: that reaches the storage with the next write
    later = time.time() + 5.0
    os.utime(storage.directory / GG, (later, later))
    asyncio.run(page.keep_evaluators(evaluators, after=object()))
    assert storage.exchanges == ["fill", "write", "write"] and storage.held[GG][1] == pytest.approx(later, abs=1e-3)
    # only the page's own mount was exchanged, never every mount of the page (marimo has one)
    assert storage.every_mount == 0
    assert [write["error"] for write in page.EVALUATORS["writes"]] == [None, None] and page.EVALUATORS["removed"] == []


def test_a_later_visit_reads_what_was_kept_and_removes_what_no_visit_used(page, storage):
    now = time.time()
    storage.held = {
        GG: (b"g" * 2_700_000, now - 2 * DAY),
        PROJECTION: (b"p" * 400_000, now - 29 * DAY),  # not loaded for long, but within the 30 days
        ONE_LOOP: (b"o" * 1000, now - 3600),
        "qcd-gghg-2l-ytqcd-00000000.bin": (b"s" * 5000, now - 31 * DAY),  # of another revision of pp_hj: no visit loads it
        "qcd-qqhg2-2l-ytqcd-11111111.bin": (b"s" * 5000, now - 400 * DAY),
    }
    evaluators, kept = asyncio.run(page.restore_evaluators())
    # the two stale files are removed from the directory and, at once, from the storage
    assert page.EVALUATORS["removed"] == ["qcd-gghg-2l-ytqcd-00000000.bin", "qcd-qqhg2-2l-ytqcd-11111111.bin"]
    assert sorted(os.listdir(storage.directory)) == sorted(storage.held) == sorted([GG, PROJECTION, ONE_LOOP]) and storage.exchanges == ["fill", "write"]
    assert page.EVALUATORS["fill"]["files"] == 5 and storage.held[PROJECTION][1] == pytest.approx(now - 29 * DAY, abs=1e-3)
    assert kept() == page.Kept(files=3, size=3_101_000, coefficients=True, projection=True, written=(3, 3_101_000)) and os.environ[page.KEPT_VARIABLE] == "1"
    title, nodes, scan = said(page, kept)
    assert "This browser has kept what an earlier visit compiled (3 files, 3 MB)" in title and "The first click of each kind reads it" in title
    assert "This browser kept the compiled two-loop coefficient functions of g g → H g from an earlier visit" in nodes
    assert "reads them in about half a second instead of compiling them for 30 to 50 s (after an update of the page it may compile them once more)" in nodes
    assert f"the WebAssembly memory of the page is {page.COSTS[False]['read']} (the browser tab as a whole took {page.COSTS[False]['read tab']} at most in Chromium)" in nodes
    assert "compiles its own in about a second, once in this browser" in nodes
    assert "1 to 2 s before that" in scan and "this browser kept its compiled projection onto the form factors from an earlier visit" in scan
    assert f"Pressed first, the scan leaves the WebAssembly memory of the page at {page.COSTS[False]['scan read']}." in scan
    # a page that has HEPKit in its memory quotes its own figures there too
    assert page.COSTS[True]["read"] in text_of(page.node_cost(lambda: "loading", kept)) and page.COSTS[True]["read"] != page.COSTS[False]["read"]


def test_a_transport_kernel_among_the_files_is_named_as_built(page, storage):
    # a point off the nodes builds a transport kernel, which pp_hj keeps in the same directory:
    # the notice counts its file with the compiled evaluators and says "compiled and built"
    evaluators, kept = asyncio.run(page.restore_evaluators())
    compile_into(storage, GG, 2_700_000)
    compile_into(storage, KERNEL, 6_900_000)
    asyncio.run(page.keep_evaluators(evaluators, after=object()))
    assert kept().kernel and kept().written == (2, 9_600_000)
    assert "This browser has kept what this visit compiled and built (2 files, 10 MB)" in said(page, kept)[0]


def test_a_later_visit_finds_the_kernel_with_the_evaluators(page, storage):
    now = time.time()
    storage.held = {GG: (b"g" * 2_700_000, now - DAY), KERNEL: (b"k" * 6_900_000, now - DAY)}
    _, kept = asyncio.run(page.restore_evaluators())
    assert kept() == page.Kept(files=2, size=9_600_000, coefficients=True, kernel=True)
    assert "This browser has kept what an earlier visit compiled and built (2 files, 10 MB)" in said(page, kept)[0]


def test_a_visit_says_for_each_button_what_it_finds(page, storage):
    storage.held = {PROJECTION: (b"p" * 400_000, time.time() - DAY)}
    evaluators, kept = asyncio.run(page.restore_evaluators())
    title, nodes, scan = said(page, kept)
    assert kept() == page.Kept(files=1, size=400_000, projection=True) and storage.exchanges == ["fill"]
    assert "This browser has kept what an earlier visit compiled (1 file, less than 1 MB)" in title
    assert "once in this browser and subprocess the compilation" in nodes and "This browser kept" not in nodes
    assert "this browser kept its compiled projection" in scan
    # the cell that fills the directory runs once per visit, however often it is asked: a second
    # fill would remove what pp_hj compiled since
    compile_into(storage, GG)
    again, kept_again = asyncio.run(page.restore_evaluators())
    assert again is evaluators and kept_again() == kept() and storage.exchanges == ["fill"] and storage.mounted == [str(storage.directory)]
    assert (storage.directory / GG).is_file()


@pytest.mark.parametrize("answer", ["an error", "nothing"])
def test_a_storage_that_cannot_be_read_leaves_the_page_compiling_at_every_visit(page, storage, monkeypatch, answer):
    if answer == "an error":
        storage.fill_error = BrowserError("SecurityError: The operation is insecure.")
        reason = "SecurityError: The operation is insecure"
    else:
        storage.answers = False
        monkeypatch.setattr(page, "STORAGE_PATIENCE", 0.05)
        reason = "no answer within 0 s"
    began = time.monotonic()
    evaluators, kept = asyncio.run(page.restore_evaluators())
    assert time.monotonic() - began < 5.0  # a storage that never answers does not hold the page
    assert kept().refused == f"its storage for this site (IndexedDB) could not be read ({reason})" and not kept().works
    assert page.KEPT_VARIABLE not in os.environ and page.EVALUATORS["fill"]["error"] == reason
    title, nodes, scan = said(page, kept)
    assert "builds something once per visit of this page" in title
    assert f"This browser does not keep what the page compiles, so every visit compiles again: its storage for this site (IndexedDB) could not be read ({reason})." in title
    assert "once per visit and subprocess" in nodes and "This browser does not keep them: every visit compiles." in nodes
    assert "once per visit 11 to 18 s" in scan and "This browser does not keep the projection: every visit compiles it." in scan
    # the directory is usable all the same, in the page's memory, and nothing is written
    compile_into(storage, GG)
    asyncio.run(page.keep_evaluators(evaluators, after=object()))
    assert storage.exchanges == ["fill"] and not storage.held and page.EVALUATORS["writes"] == []


def test_a_write_that_fails_is_told_and_the_next_one_can_succeed(page, storage):
    evaluators, kept = asyncio.run(page.restore_evaluators())
    compile_into(storage, GG, 2_700_000)
    storage.write_error = BrowserError("QuotaExceededError: The quota has been exceeded.")
    asyncio.run(page.keep_evaluators(evaluators, after=object()))
    reason = "QuotaExceededError: The quota has been exceeded"
    assert kept().failed == reason and not kept().works and kept().written is None and not storage.held
    # pp_hj words what it compiles from now on as once per visit, and the page says what happened
    assert page.KEPT_VARIABLE not in os.environ and page.EVALUATORS["writes"][-1]["error"] == reason
    unkept = f"A write to the browser's storage failed ({reason}), so a later visit may compile again some of what this visit compiled."
    title, nodes, scan = said(page, kept)
    assert unkept in title and unkept in nodes and unkept in scan
    assert "once per visit of this page" in title and "once per visit and subprocess" in nodes and "once per visit 11 to 18 s" in scan
    assert "The page keeps" not in title + nodes + scan
    # the next click writes again: the directory still differs from what the storage holds
    storage.write_error = None
    asyncio.run(page.keep_evaluators(evaluators, after=object()))
    assert kept().works and kept().written == (1, 2_700_000) and set(storage.held) == {GG} and os.environ[page.KEPT_VARIABLE] == "1"
    assert "This browser has kept what this visit compiled (1 file, 3 MB)" in said(page, kept)[0] and "storage failed" not in "".join(said(page, kept))
    # a write that the browser never answers is given up, and told
    compile_into(storage, PROJECTION)
    storage.answers = False
    page.STORAGE_PATIENCE = 0.05
    asyncio.run(page.keep_evaluators(evaluators, after=object()))
    assert kept().failed == "no answer within 0 s" and set(storage.held) == {GG}
    # the failed write is said, also after a write of this visit that succeeded, which stays said
    title, nodes, _ = said(page, kept)
    assert "storage failed (no answer within 0 s)" in nodes
    assert "This browser has kept what this visit compiled (1 file, 3 MB)" in title and "storage failed (no answer within 0 s)" in title


def test_a_cache_that_is_switched_off_is_not_mounted(page, storage, monkeypatch):
    monkeypatch.setenv(page.EVALUATOR_CACHE_VARIABLE, "off")
    evaluators, kept = asyncio.run(page.restore_evaluators())
    assert not storage.mounted and not storage.exchanges and evaluators.mount is None and page.KEPT_VARIABLE not in os.environ
    assert "pp_hj's evaluator cache is switched off on this page" in said(page, kept)[0]
    asyncio.run(page.keep_evaluators(evaluators, after=object()))
    assert not storage.exchanges
    # unset, the page names pp_hj the directory pp_hj takes by itself in Pyodide
    monkeypatch.delenv(page.EVALUATOR_CACHE_VARIABLE)
    assert page._cache_directory() == os.path.join(os.path.expanduser("~"), ".cache", "pp_hj") == os.environ[page.EVALUATOR_CACHE_VARIABLE]


def test_the_stale_rule_and_the_reasons(page):
    now = 1_800_000_000.0
    files = {"used": (1, now - page.KEPT_FOR), "stale": (1, now - page.KEPT_FOR - 1.0), "new": (1, now), "ahead": (1, now + DAY)}
    assert page._stale(files, now) == ["stale"] and page.KEPT_FOR == 30 * DAY
    assert page._storage_reason(page._StorageError("QuotaExceededError: The quota has been exceeded.")) == "QuotaExceededError: The quota has been exceeded"
    assert page._storage_reason(TimeoutError()) == f"no answer within {page.STORAGE_PATIENCE:.0f} s"
    assert page._storage_reason(OSError("no such\n  device")) == "OSError: no such device"
    assert page._storage_reason(page._StorageError("x" * 500)).endswith("…") and len(page._storage_reason(page._StorageError("x" * 500))) == 161


def notebook_cells() -> list[dict]:
    """The cells of example/notebook.py: the names each uses (its arguments) and defines (what it
    returns), and its source."""
    source = (REPOSITORY / "example" / "notebook.py").read_text()
    cells = []
    for node in ast.parse(source).body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.decorator_list:
            defined = set()
            for inner in ast.walk(node):
                if isinstance(inner, ast.Return) and inner.value is not None:
                    defined |= {name.id for name in ast.walk(inner.value) if isinstance(name, ast.Name)}
            cells.append({"uses": {argument.arg for argument in node.args.args}, "defines": defined, "source": ast.get_source_segment(source, node)})
    return cells


def runs_after(cells: list[dict], name: str) -> list[dict]:
    """The cells that marimo's dataflow runs after the cell that defines `name`."""
    found, names = [], {name}
    while True:
        more = [cell for cell in cells if cell not in found and cell["uses"] & names]
        if not more:
            return found
        found += more
        names |= set().union(*(cell["defines"] for cell in more))


def test_in_the_notebook_the_cells_that_compute_wait_for_the_evaluators():
    cells = notebook_cells()
    mount = [cell for cell in cells if "evaluators" in cell["defines"]]
    assert len(mount) == 1 and "await show.restore_evaluators()" in mount[0]["source"] and mount[0]["uses"] == {"show"}
    after = runs_after(cells, "evaluators")
    # every cell that evaluates through a button runs after the cell that fills the directory
    for needle in ("node_calc.evaluate(", "pp_hj.laurent(", '"2Re(W HEFT*)"'):
        computing = [cell for cell in cells if needle in cell["source"]]
        assert len(computing) == 1 and computing[0] in after, needle
    # and each cell that writes back runs after the cells whose compilations it keeps
    keeps = [cell for cell in cells if "show.keep_evaluators(" in cell["source"]]
    assert len(keeps) == 2 and all("await show.keep_evaluators(evaluators, after=" in cell["source"] for cell in keeps)
    assert [cell for cell in keeps if cell in runs_after(cells, "series")] == [keeps[0]] and "series" in keeps[0]["uses"]
    assert [cell for cell in keeps if cell in runs_after(cells, "ew")] == [keeps[1]] and "ew" in keeps[1]["uses"]
    # the Laurent series is the last of the first button's cells: it runs after the node evaluation
    assert [cell for cell in cells if "series" in cell["defines"]][0] in runs_after(cells, "nodes_s")
    # what the page says of the evaluators is read by the title and by the notes under both buttons
    readers = [cell for cell in cells if "kept" in cell["uses"]]
    assert len(readers) == 3 and all(any(call in cell["source"] for call in ("show.title(kept)", "show.node_cost(graphs, kept)", "show.scan_cost(graphs, kept)")) for cell in readers)
    # no cell that computes reads that state itself, or a write that changes it would run the cell again
    assert not any(cell in runs_after(cells, "kept") for cell in keeps + [cell for cell in cells if ".evaluate(" in cell["source"]])
