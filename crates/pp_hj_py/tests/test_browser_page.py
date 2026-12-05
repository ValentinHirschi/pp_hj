"""The browser page's own Python, ``example/_display.py``, as far as it can be tested without a
browser: what the page says of its Feynman graphs, whatever becomes of HEPKit.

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
  a page with HEPKit or without.

``just wasm-notebook-test`` tests the page itself in a browser, with its variants.
"""

import asyncio
import html
import importlib.metadata
import importlib.util
import pathlib
import re
import sys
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
    browser = types.SimpleNamespace(fetch=None, install=None, asked=[], installed=[], state=None)

    async def pyfetch(url):
        browser.asked.append(url)
        return await browser.fetch()

    async def install(requirements, deps=True):
        browser.installed.append((list(requirements), deps))
        await browser.install()

    def state(initial):
        browser.state = initial

        def set_state(value):
            browser.state = value

        return (lambda: browser.state), set_state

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
    """Open the page: the state of its graphs as its first cells get it."""
    page.browser.fetch = fetch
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
    # the figures of the two kinds of page differ, or the notes would not need to tell them apart
    assert all(page.COSTS[True][key] != page.COSTS[False][key] for key in ("nodes", "tab", "opened", "scan"))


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


def test_elsewhere_the_page_functions_do_nothing(page, monkeypatch):
    # the native notebook: pp_hj draws the graphs when it displays the table
    monkeypatch.setattr(page, "BROWSER", False)
    assert asyncio.run(page.graphs_state()) == (None, None)
    asyncio.run(page.load_graphs(catalogue(12), None))
    assert page.node_cost(None) is None and page.scan_cost(None) is None and not page.browser.asked
    assert "with a representative Feynman graph" in text_of(page.amplitudes_section(None))
