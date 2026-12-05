"""The catalogue of named amplitudes and its Feynman graphs (``pp_hj.amplitudes()``).

HEPKit draws the graphs, and HEPKit (the ``symbolica`` package) is optional: these tests run
without it on a drawing of the shape HEPKit 3.0.3 writes, and with it when it is installed and
Symbolica is licensed. The browser page, where HEPKit is loaded while the page runs, is tested
by ``just wasm-test`` (tests/wasm) and ``just wasm-notebook-test``.
"""

import pytest

import pp_hj
from pp_hj import _amplitudes

# The parts of a HEPKit drawing, as symbolica 3.0.3 writes them without typst (labels as MathML)
# and with it (labels as outlines), shortened: the rules of the colour themes, the embedded math
# font, a line of the quark loop with its hidden carrier, a label with the transparent target
# over it, a vertex, the viewer's rules and its script.
THEMES = (
    '<style>.feynkit-diagram-svg [stroke="#6f4d85"]{stroke:var(--feynkit-accent,#6f4d85);}'
    ".feynkit-diagram-svg{--feynkit-ink:#3d2645;--feynkit-accent:#6f4d85;}\n"
    "@media(prefers-color-scheme:dark){.feynkit-diagram-svg{--feynkit-ink:#f8effa;--feynkit-accent:#d8b9e3;}}\n"
    '.feynkit-diagram-svg[data-theme="dark"],:is(.dark,[data-theme="dark"]) .feynkit-diagram-svg{--feynkit-ink:#f8effa;}\n'
    '.feynkit-diagram-svg[data-theme="light"],:is(.light,[data-theme="light"]) .feynkit-diagram-svg{--feynkit-ink:#3d2645;}\n'
    "</style>"
)
FONT = (
    '<style data-linnet-font="true"><![CDATA[/* the font\'s licence */\n@font-face{font-family:"Linnet Offline Math";'
    'src:url("data:font/woff2;base64,' + "d09GMk9UVE8" * 2000 + '") format("woff2")}\n'
    '.linnet-math-label,.linnet-math-label math{font-family:"Linnet Offline Math"}]]></style>'
)
LINE = '<path fill="none" stroke="#6f4d85" stroke-width="1.55" d="M48.5419 36.3416C47.661 44.9804 47.2196 53.6588 47.2196 62.3433"/>'
CARRIER = (
    '<a  data-linnet-carrier="true" style="display:none" role="button" tabindex="-1" aria-label="Half-edge 0" '
    'data-linnet-kind="halfedge" data-linnet-id="0" data-linnet-detail="{&quot;edge&quot;:0,&quot;particle&quot;:&quot;t&quot;}">'
    '<title>Half-edge 0</title><path d="M48.5419 36.3416C47.661 44.9804 47.2196 53.6588 47.2196 62.3433"/></a>'
)
MATHML_LABEL = (
    '<g transform="translate(49.475 61.0604)"><foreignObject x="0" y="0" width="13" height="12">'
    '<div xmlns="http://www.w3.org/1999/xhtml" class="linnet-math-label" style="font-size:9px;line-height:1;width:max-content">'
    '<math xmlns="http://www.w3.org/1998/Math/MathML"><mrow><mtext>t</mtext></mrow></math></div></foreignObject></g>'
)
OUTLINED_LABEL = '<g transform="translate(41.9377 62.7448)"><use xlink:href="#g4FDE7F5D" fill="#3d2645"/></g>'
TARGET = (
    '<a  transform="translate(49.475 61.0604)" role="button" tabindex="0" aria-label="Edge 0" aria-pressed="false" '
    'data-linnet-kind="edge" data-linnet-id="0" data-linnet-detail="{&quot;edge&quot;:0}"><title>Edge 0</title>'
    '<rect width="13" height="12" fill="transparent" stroke="none"/></a>'
)
VERTEX = '<circle data-linnet-node="0" cx="48.7701" cy="34.1929" r="2.16" fill="none" stroke="#3d2645" stroke-width="1.45"/>'
VIEWER = "<style>svg[data-linnet-interactive] {\n  display: block;\n}\nsvg[data-linnet-interactive] [data-linnet-kind] rect {\n  fill: transparent;\n}\n</style>"
SCRIPT = "<script><![CDATA[(() => { for (const svg of document.querySelectorAll('svg[data-linnet-interactive]')) { if (1 < 2) continue; } })();\n]]></script>"
SYMBOLS = '<defs><symbol id="g4FDE7F5D" overflow="visible"><path d="M 0 0m 3.366 -0.099l 1.377 0.099"/></symbol></defs>'


def drawing(label: str, *more: str) -> str:
    head = (
        '<svg class="feynkit-diagram-svg" data-linnet-interactive="true" viewBox="0 0 157.1217 124.6867" '
        'data-linnet-renderer="native" width="157.1217pt" height="124.6867pt" xmlns="http://www.w3.org/2000/svg" '
        'xmlns:xlink="http://www.w3.org/1999/xlink">'
    )
    return head + THEMES + "".join(more) + LINE + CARRIER + label + TARGET + VERTEX + VIEWER + SCRIPT + "</svg>"


@pytest.mark.parametrize("labels", ["mathml", "outlines"])
def test_a_graph_is_a_still_picture_of_hepkits_drawing(labels):
    raw = drawing(MATHML_LABEL, FONT) if labels == "mathml" else drawing(OUTLINED_LABEL, SYMBOLS)
    svg = _amplitudes._restyle(raw, "#2a6cb0", "pphj-graph-top")
    # what is drawn stays: the line in the quark's colour, the label, the vertex in ink
    assert 'stroke="#2a6cb0" stroke-width="1.5" d="M48.5 36.3C47.6 44.9 47.2 53.6 47.2 62.3"' in svg
    assert '<circle data-linnet-node="0" cx="48.7" cy="34.1" r="2.1" fill="none" stroke="#3a3f47"' in svg
    assert ("<mtext>t</mtext>" in svg) if labels == "mathml" else ('<use xlink:href="#g4FDE7F5D" fill="#3a3f47"/>' in svg and "<symbol" in svg)
    # the viewer goes: its script, its rules, the hidden carriers and the transparent targets
    for gone in ("<script", "<a ", "data-linnet-kind", "data-linnet-interactive", "<title>", "querySelectorAll"):
        assert gone not in svg, gone
    # the embedded font goes, and the labels get the ink of the graph and a font of their own
    assert "@font-face" not in svg and "base64" not in svg and "Linnet Offline Math" not in svg
    if labels == "mathml":
        assert ".pphj-graph-top .linnet-math-label,.pphj-graph-top .linnet-math-label math{color:var(--feynkit-ink,#3a3f47);font-family:" in svg
    else:
        assert "linnet-math-label" not in svg
    # the colour rules address this graph alone; of HEPKit's those of the light theme are left
    assert "feynkit-diagram-svg" not in svg and svg.startswith('<svg class="pphj-graph-top" viewBox=')
    assert "prefers-color-scheme" not in svg and "#f8effa" not in svg and "#d8b9e3" not in svg and '[data-theme="light"]' in svg
    assert "#3d2645" not in svg and "#6f4d85" not in svg
    # where the notebook's theme is dark the ink is light: pp_hj's own values of HEPKit's variables
    assert ':is(.dark,[data-theme="dark"]) .pphj-graph-top{--feynkit-ink:#e8ebef;--feynkit-ink-sink:#a9b2bd}' in svg
    assert svg.count("<style") == 2 and svg.endswith("</svg>")
    assert len(svg) < 0.6 * len(raw)


def test_what_draws_something_is_kept():
    # an anchor that is not one of the viewer's targets (it draws a line), and one without the
    # viewer's attributes, stay as they are
    drawn = '<a data-linnet-kind="edge"><title>Edge 1</title><path d="M0 0L1 1" stroke="#6f4d85"/></a>'
    link = '<a href="https://example.org"><rect width="1" height="1" fill="transparent"/></a>'
    svg = _amplitudes._restyle(drawing(MATHML_LABEL, FONT, drawn, link), "#c8501f", "pphj-graph-bottom")
    assert '<a data-linnet-kind="edge"><title>Edge 1</title><path d="M0 0L1 1" stroke="#c8501f"/></a>' in svg
    assert link in svg and svg.count("<a ") == 2
    # a drawing that ends in the middle of an element keeps what was complete, and that element
    cut = _amplitudes._restyle(drawing(MATHML_LABEL, FONT)[: -len(SCRIPT + "</svg>") + 30], "#c8501f", "g")
    assert 'stroke="#c8501f" stroke-width="1.5" d="M48.5 36.3C' in cut and cut.endswith(SCRIPT[:30])


def test_the_graphs_have_no_ground_and_no_ink_of_one_theme():
    # pp_hj's own drawings (the effective vertices): lines and labels in the colour of the
    # drawing, which is dark on a light ground and light where the theme is dark
    for kind in ("ggHg", "ggH", "ggH1"):
        svg = _amplitudes._effective_svg(kind)
        assert svg.startswith('<svg class="pphj-graph-own" ') and svg.endswith("</svg>")
        assert '.pphj-graph-own{color:#3a3f47}:is(.dark,[data-theme="dark"]) .pphj-graph-own{color:#e8ebef}' in svg
        drawn = svg[svg.index("</style>") :]
        assert 'stroke="currentColor"' in drawn and '<text x="9" y="18" font-family="serif" font-size="11" fill="currentColor">g</text>' in drawn
        assert "white" not in drawn and "#3a3f47" not in drawn and "#fff" not in drawn
    # and the table gives a graph no ground of its own in either theme
    graph_rules = [rule for rule in _amplitudes.H.CSS.split("}") if ".graph" in rule]
    assert graph_rules and not any("background" in rule for rule in graph_rules)
    assert ':is(.dark,[data-theme="dark"]) .pphj{--ink:#e8ebef;--ink2:#a9b2bd;' in _amplitudes.H.CSS


def test_the_catalogue_with_and_without_hepkit():
    catalogue = pp_hj.amplitudes()
    assert len(catalogue) == 15 and sum(a.dot is not None for a in catalogue) == 12
    drawn = catalogue.draw_graphs()
    page = catalogue._repr_html_()
    if drawn == 0:
        # no symbolica package, or Symbolica without a licence: the table as it is without graphs
        assert all(a.graph() is None for a in catalogue) and "<svg" not in page
        browser = pp_hj.build_info()["platform"] == "webassembly"
        assert ("HEPKit, which draws them, is not loaded" if browser else "install symbolica for the graphs") in page
        return
    assert drawn == 15 and page.count("<svg") >= 15 and "graphs by HEPKit" in page
    for amplitude in catalogue:
        svg = amplitude.graph()
        assert svg.startswith("<svg") and svg.endswith("</svg>") and len(svg) < 40_000, amplitude.name
        assert "<script" not in svg and "@font-face" not in svg and "data-linnet-kind" not in svg, amplitude.name
        if amplitude.dot is not None:  # drawn by HEPKit: the loop in the colour of its quark or boson
            assert f'stroke="{amplitude.colour}"' in svg and f"pphj-graph-{amplitude.name}" in svg, amplitude.name


def test_drawing_again_looks_for_the_package_again(monkeypatch):
    # a display that found no HEPKit keeps that answer; draw_graphs asks again (the browser page
    # installs the package while it runs, after the table was first shown)
    calls = []

    def missing():
        calls.append("looked")
        return None

    missing.cache_clear = lambda: calls.append("forgotten")
    monkeypatch.setattr(_amplitudes, "_hepkit", missing)
    _amplitudes._graph.cache_clear()
    try:
        assert pp_hj.amplitudes().draw_graphs() == 0
        assert calls[:2] == ["looked", "forgotten"] and calls.count("forgotten") == 1
    finally:
        _amplitudes._graph.cache_clear()
