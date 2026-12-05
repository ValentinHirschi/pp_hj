"""The named amplitudes of pp_hj: what each piece is, its loops, couplings, eps orders,
subprocesses, a one-line call, and a representative Feynman graph.

``pp_hj.amplitudes()`` returns them as a list that displays as a table in marimo and
Jupyter. The graphs are drawn by HEPKit (the Feynman-diagram renderer of Symbolica's
community modules, ``symbolica.community.hepkit``, with its Standard Model) when the
``symbolica`` package is installed and Symbolica is licensed, tinted by the quark the
Higgs couples to (top blue, bottom rust, W violet, Z teal); the effective HEFT vertex,
which the Standard Model has not, is drawn here. Each graph is a still picture of 10 to
25 kB: HEPKit's drawing without its interactive viewer. Without the package the table has
no graphs. The coupling structures are rendered by Symbolica the same way.

The browser build draws them too, with the ``symbolica`` package of the same Pyodide
(``await micropip.install("symbolica")`` puts its WebAssembly wheel there; Symbolica asks
for no licence key on that platform). pp_hj's wheel does not contain it: the page of
``just wasm-notebook`` loads it after everything else and then calls
``Amplitudes.draw_graphs()``, which looks for the package again. There the labels are
MathML in a font of the reader's system, since typst, which outlines them natively, has no
build for Pyodide.
"""

from __future__ import annotations

import functools
import math
import re
from dataclasses import dataclass, field

from . import _html as H
from . import _pp_hj

__all__ = ["Amplitude", "Amplitudes", "amplitudes", "SUMS"]

ALL = ("g g > h g", "q q~ > h g", "q g > h q")
GG = ("g g > h g",)
GGH = ("g g > h",)

# The sums of named pieces (pp_hj's identifiers).
SUMS = {
    "qcd1l": ("top", "bottom"),
    "qcd2l": ("ytqcd", "ytmt", "ytmb", "ybqcd", "ybmb", "ybmt"),
    "qcd2lt": ("ytqcd", "ytmt", "ytmb"),
    "qcd2lb": ("ybqcd", "ybmb", "ybmt"),
    "ew": ("w", "z"),
}


@dataclass(frozen=True)
class Amplitude:
    """One named amplitude (or ``g g > H`` piece) of pp_hj."""

    name: str
    group: str
    loops: int
    what: str
    couplings: str  # Symbolica's input syntax
    couplings_html: str
    eps: str
    processes: tuple[str, ...]
    example: str
    colour: str
    dot: str | None = field(default=None, repr=False)
    effective: str | None = field(default=None, repr=False)  # built-in drawing

    def graph(self) -> str | None:
        """The representative Feynman graph as SVG (None while HEPKit is not available: see
        ``Amplitudes.draw_graphs``)."""
        return _graph(self.name)

    def graph_html(self) -> str:
        """The graph as inline SVG whose styles apply to it alone, or ''."""
        return self.graph() or ""

    def call_html(self) -> str:
        return f"<code>{H.esc(self.example)}</code>"

    def _repr_html_(self) -> str:
        return Amplitudes([self])._repr_html_()

    def _mime_(self) -> tuple[str, str]:
        return ("text/html", self._repr_html_())


_E = 'e1 [style=invis]; e2 [style=invis]; e3 [style=invis]; e4 [style=invis];'


def _box(q: str, inner: bool) -> str:
    """g g > H g: a heavy-quark box, optionally with a gluon inside."""
    if inner:
        return (
            f"digraph g {{ {_E} e1 -> a [particle=\"g\"]; e2 -> b [particle=\"g\"]; "
            f'a -> x [particle="{q}"]; x -> b [particle="{q}"]; b -> c [particle="{q}"]; c -> y [particle="{q}"]; '
            f'y -> d [particle="{q}"]; d -> a [particle="{q}"]; x -> y [particle="g"]; '
            'c -> e3 [particle="H"]; d -> e4 [particle="g"]; }'
        )
    return (
        f"digraph g {{ {_E} e1 -> a [particle=\"g\"]; e2 -> b [particle=\"g\"]; "
        f'a -> b [particle="{q}"]; b -> c [particle="{q}"]; c -> d [particle="{q}"]; d -> a [particle="{q}"]; '
        'c -> e3 [particle="H"]; d -> e4 [particle="g"]; }'
    )


def _closed_loop(q: str, other: str) -> str:
    """g g > H g: the incoming gluons on a closed loop of `other`, joined by a gluon to the
    triangle of `q` that radiates the Higgs and the gluon (two triangles: a compact
    representative of the pieces with a further closed heavy-quark loop)."""
    return (
        f"digraph g {{ {_E} e1 -> a [particle=\"g\"]; e2 -> b [particle=\"g\"]; "
        f'a -> b [particle="{other}"]; b -> c [particle="{other}"]; c -> a [particle="{other}"]; c -> s [particle="g"]; '
        f's -> u [particle="{q}"]; u -> v [particle="{q}"]; v -> s [particle="{q}"]; '
        'u -> e3 [particle="H"]; v -> e4 [particle="g"]; }'
    )


def _electroweak(boson: str, final_gluon: bool = True, inner: bool = False) -> str:
    """A light-quark loop coupled to the Higgs through two W or two Z bosons."""
    up = "u" if boson == "W" else "d"
    b1, b2 = ("W-", "W+") if boson == "W" else ("Z", "Z")
    tail = 'e -> e4 [particle="g"];' if final_gluon else ""
    if inner:
        loop = (
            'a -> x [particle="d"]; x -> b [particle="d"]; b -> c [particle="d"]; '
            f'c -> d [particle="{up}"]; d -> y [particle="d"]; y -> a [particle="d"]; x -> y [particle="g"];'
        )
        return (
            f"digraph g {{ {_E} e1 -> a [particle=\"g\"]; e2 -> b [particle=\"g\"]; {loop} "
            f'c -> f [particle="{b1}"]; d -> f [particle="{b2}"]; f -> e3 [particle="H"]; }}'
        )
    loop = (
        'a -> b [particle="d"]; b -> c [particle="d"]; '
        f'c -> d [particle="{up}"]; d -> e [particle="d"]; e -> a [particle="d"];'
        if final_gluon
        else f'a -> b [particle="d"]; b -> c [particle="d"]; c -> d [particle="{up}"]; d -> a [particle="d"];'
    )
    return (
        f"digraph g {{ {_E} e1 -> a [particle=\"g\"]; e2 -> b [particle=\"g\"]; {loop} "
        f'c -> f [particle="{b1}"]; d -> f [particle="{b2}"]; f -> e3 [particle="H"]; {tail} }}'
    )


_AS = "α<sub>s</sub>"
_CATALOGUE: tuple[Amplitude, ...] = (
    Amplitude("heft", "effective theory (HEFT), tree level", 0,
              "contact vertex of the Higgs with gluons (infinitely heavy top)",
              "α_s^(3/2)/v", f"{_AS}<sup>3/2</sup> / v", "0", ALL,
              'calc.evaluate(s=s, t=t, terms="|HEFT|^2", process="q g > h q")', H.QUARKS, effective="ggHg"),
    Amplitude("top", "one loop, exact masses", 1, "top-quark loop, exact top mass",
              "y_t*α_s^(3/2)", f"y<sub>t</sub> {_AS}<sup>3/2</sup>", "0 to 2", ALL,
              'calc.evaluate(s=s, t=t, terms="|top|^2")', H.TOP, dot=_box("t", False)),
    Amplitude("bottom", "one loop, exact masses", 1, "bottom-quark loop, exact bottom mass",
              "y_b*α_s^(3/2)", f"y<sub>b</sub> {_AS}<sup>3/2</sup>", "0 to 2", ALL,
              'calc.evaluate(s=s, t=t, terms="2Re(bottom top*)", process="q q~ > h g")', H.BOTTOM, dot=_box("b", False)),
    Amplitude("ytqcd", "two loops, QCD", 2,
              "Higgs on a top loop, QCD corrections (gluons, light-quark loops) without another closed heavy-quark loop",
              "y_t*α_s^(5/2)", f"y<sub>t</sub> {_AS}<sup>5/2</sup>", "−2 to 0", ALL,
              'calc.evaluate(s=s, t=t, terms="2Re(ytqcd top*)")', H.TOP, dot=_box("t", True)),
    Amplitude("ytmt", "two loops, QCD", 2, "Higgs on a top loop, with a further closed top loop",
              "y_t*α_s^(5/2)", f"y<sub>t</sub> {_AS}<sup>5/2</sup>", "0", ALL,
              'calc.evaluate(s=s, t=t, terms="2Re(ytmt top*)", process="q g > h q")', H.TOP, dot=_closed_loop("t", "t")),
    Amplitude("ytmb", "two loops, QCD", 2, "Higgs on a top loop, with a further closed bottom loop",
              "y_t*α_s^(5/2)", f"y<sub>t</sub> {_AS}<sup>5/2</sup>", "0", ALL,
              'calc.evaluate(s=s, t=t, terms="2Re(ytmb top*)", process="q q~ > h g")', H.TOP, dot=_closed_loop("t", "b")),
    Amplitude("ybqcd", "two loops, QCD", 2,
              "Higgs on a bottom loop, QCD corrections (gluons, light-quark loops) without another closed heavy-quark loop",
              "y_b*α_s^(5/2)", f"y<sub>b</sub> {_AS}<sup>5/2</sup>", "−2 to 0", ALL,
              'calc.evaluate(s=s, t=t, terms="2Re(ybqcd bottom*)")', H.BOTTOM, dot=_box("b", True)),
    Amplitude("ybmb", "two loops, QCD", 2, "Higgs on a bottom loop, with a further closed bottom loop",
              "y_b*α_s^(5/2)", f"y<sub>b</sub> {_AS}<sup>5/2</sup>", "0", ALL,
              'calc.evaluate(s=s, t=t, terms="2Re(ybmb bottom*)", process="q g > h q")', H.BOTTOM, dot=_closed_loop("b", "b")),
    Amplitude("ybmt", "two loops, QCD", 2, "Higgs on a bottom loop, with a further closed top loop",
              "y_b*α_s^(5/2)", f"y<sub>b</sub> {_AS}<sup>5/2</sup>", "0", ALL,
              'calc.evaluate(s=s, t=t, terms="2Re(ybmt bottom*)", process="q q~ > h g")', H.BOTTOM, dot=_closed_loop("b", "t")),
    Amplitude("w", "two loops, mixed QCD–electroweak", 2, "light-quark loop coupled to the Higgs via two W bosons",
              "g_W^3*m_W*α_s^(3/2)", f"g<sub>W</sub><sup>3</sup> m<sub>W</sub> {_AS}<sup>3/2</sup>", "0", GG,
              'calc.evaluate(s=s, t=t, terms="2Re(W HEFT*)")', H.W, dot=_electroweak("W")),
    Amplitude("z", "two loops, mixed QCD–electroweak", 2, "light-quark loop coupled to the Higgs via two Z bosons",
              "g_Z^3*m_Z*α_s^(3/2)", f"g<sub>Z</sub><sup>3</sup> m<sub>Z</sub> {_AS}<sup>3/2</sup>", "0", GG,
              'calc.evaluate(s=s, t=t, terms="2Re(Z HEFT*)")', H.Z, dot=_electroweak("Z")),
    Amplitude("heft_born", "g g → H (squared and interference pieces)", 0, "|HEFT₀|², the effective vertex",
              "α_s^2/v^2", f"{_AS}<sup>2</sup> / v<sup>2</sup>", "0", GGH,
              'calc.ggh("heft_born")', H.QUARKS, effective="ggH"),
    Amplitude("heft_virtual", "g g → H (squared and interference pieces)", 1,
              "2 Re(HEFT₁ HEFT₀*), the effective vertex with one virtual gluon",
              "α_s^3/v^2", f"{_AS}<sup>3</sup> / v<sup>2</sup>", "0", GGH,
              'calc.ggh("heft_virtual")', H.QUARKS, effective="ggH1"),
    Amplitude("ew_heft_born", "g g → H (squared and interference pieces)", 2,
              "2 Re(EW₂ HEFT₀*): light quarks with W and Z (the W graph shown)",
              "g_V^4*α_s^2", f"g<sub>V</sub><sup>4</sup> {_AS}<sup>2</sup>", "0", GGH,
              'ew_ref.ggh("ew_heft_born")', H.W, dot=_electroweak("W", final_gluon=False)),
    Amplitude("ew_heft_virtual", "g g → H (squared and interference pieces)", 3,
              "2 Re(EW₃ HEFT₀* + EW₂ HEFT₁*): light quarks with W and Z, one virtual gluon (the W graph shown)",
              "g_V^4*α_s^3", f"g<sub>V</sub><sup>4</sup> {_AS}<sup>3</sup>", "0", GGH,
              'ew_ref.ggh("ew_heft_virtual")', H.W, dot=_electroweak("W", final_gluon=False, inner=True)),
)


# The tabs of Amplitudes.groups(): the report's groups, two of them merged.
TABS = {
    "effective theory (HEFT), tree level": "HEFT and one loop",
    "one loop, exact masses": "HEFT and one loop",
    "two loops, QCD": "two loops, QCD",
    "two loops, mixed QCD–electroweak": "two loops, QCD–EW",
    "g g → H (squared and interference pieces)": "g g → H",
}


class Amplitudes(list):
    """The named amplitudes (``pp_hj.amplitudes()``), a list of ``Amplitude`` that
    displays as a table grouped as in the benchmark report."""

    def groups(self) -> dict[str, "Amplitudes"]:
        """The amplitudes by tab (``TABS``), in order."""
        out: dict[str, Amplitudes] = {}
        for amplitude in self:
            out.setdefault(TABS.get(amplitude.group, amplitude.group), Amplitudes()).append(amplitude)
        return out

    def __getitem__(self, key):
        if isinstance(key, str):
            for amplitude in self:
                if amplitude.name == key:
                    return amplitude
            raise KeyError(key)
        return list.__getitem__(self, key)

    def names(self) -> list[str]:
        return [a.name for a in self]

    def draw_graphs(self) -> int:
        """Draw the Feynman graphs of these amplitudes now, and return how many there are
        (0 without HEPKit). The table draws them by itself when it is displayed; this call is
        for a ``symbolica`` package that arrived after a display had found none, as on the
        browser page, which installs it while it runs: it looks for the package again."""
        if _hepkit() is None:
            _hepkit.cache_clear()
            _graph.cache_clear()
        return sum(a.graph() is not None for a in self)

    def _repr_html_(self) -> str:
        graphs = _graph_available()
        head = ([H.th("", "l")] if graphs else []) + [
            H.th("name · one call", "l"),
            H.th("what it is", "l"),
            H.th("loops", "c"),
            H.th("couplings", "l"),
            H.th("ε orders", "c", title="powers of ε (d = 4 − 2ε) with a non-zero coefficient"),
            H.th("subprocesses", "l"),
        ]
        columns = len(head)
        rows = []
        group = None
        for a in self:
            if a.group != group:
                group = a.group
                rows.append(f'<tr class="grp">{H.td(H.esc(group), span=columns)}</tr>')
            cells = H.td(a.graph_html(), "graph l") if graphs else ""
            name = (
                f'<span class="sw" style="background:{a.colour}"></span><b><code>{H.esc(a.name)}</code></b>'
                f'<span class="e call">{a.call_html()}</span>'
            )
            cells += (
                H.td(name, "l wrap")
                + H.td(H.esc(a.what), "l wrap")
                + H.td(str(a.loops), "c")
                + H.td(a.couplings_html, "l")
                + H.td(H.esc(a.eps), "c")
                + H.td(_processes(a.processes), "l")
            )
            rows.append(f"<tr>{cells}</tr>")
        names = set(self.names())
        sums = " · ".join(
            f"<code>{k}</code> = {' + '.join(f'<code>{v}</code>' for v in vs)}"
            for k, vs in SUMS.items()
            if names & set(vs)
        )
        notes = [
            "all: g g → H g, q q̄ → H g and q g → H q (u, d, s, c, b alike, and the crossed processes)",
            "ε: d = 4 − 2ε; v: the Higgs vacuum expectation value; y<sub>t</sub>, y<sub>b</sub>: Yukawa "
            "couplings; g<sub>W</sub>, g<sub>Z</sub> (g<sub>V</sub>): the W and Z couplings",
        ]
        if sums:
            notes.append(f"sums: {sums}; terms <code>|A|^2</code>, <code>2Re(A B*)</code>, <code>|A+B|^2</code>")
        if any(a.example.startswith("ew_ref") for a in self):
            notes.append(
                "<code>ew_ref = pp_hj.Calculator(pp_hj.Parameters.electroweak_reference())</code>: the g g → H "
                "electroweak constants hold at the electroweak reference masses (MH = 125.09 GeV, MT = 173 GeV)"
            )
        if graphs:
            source = "graphs by HEPKit (symbolica.community.hepkit)"
        elif _pp_hj.build_info()["platform"] == "webassembly":
            # the browser build: its page loads the package and says what happened to it
            source = "without graphs: HEPKit, which draws them, is not loaded (the symbolica package)"
        else:
            source = "install symbolica for the graphs"
        note = '<div class="note">' + "<br>".join(notes) + "</div>"
        return H.page(H.header("pp_hj · named amplitudes", source) + H.table(head, rows) + note)

    def _mime_(self) -> tuple[str, str]:
        return ("text/html", self._repr_html_())


def amplitudes() -> Amplitudes:
    """The named amplitudes of pp_hj (module documentation)."""
    return Amplitudes(_CATALOGUE)


def _processes(processes: tuple[str, ...]) -> str:
    """The subprocess column: ``all`` for every channel (defined once in the notes)."""
    if processes == ALL:
        return "all"
    return "<br>".join(H.esc(p.replace(" > ", " → ").replace(" h", " H")) for p in processes)


@functools.cache
def _hepkit():
    """HEPKit and its Standard Model, or None without a symbolica package that may be used
    here: natively Symbolica must be licensed (``results.symbolic``: two unlicensed Symbolica
    instances cannot share a process); the WebAssembly build of Symbolica asks for no key, so
    there the package is enough. The answer is kept; ``Amplitudes.draw_graphs`` asks again."""
    from .results import symbolic

    if symbolic("1") is None:
        return None
    try:
        from symbolica.community import hepkit  # type: ignore[import-not-found]

        return hepkit, hepkit.Model.standard_model()
    except Exception:
        return None


def _graph_available() -> bool:
    return _hepkit() is not None


@functools.cache
def _graph(name: str) -> str | None:
    amplitude = next(a for a in _CATALOGUE if a.name == name)
    if amplitude.effective is not None:
        return _effective_svg(amplitude.effective) if _graph_available() else None
    loaded = _hepkit()
    if loaded is None or amplitude.dot is None:
        return None
    hepkit, model = loaded
    try:
        diagram = hepkit.FeynmanDiagram.from_dot(model, amplitude.dot)
        svg = diagram.render(style=hepkit.DiagramStyle(show_particle=True)).snapshot().to_svg()
    except Exception:
        return None
    return _restyle(svg, amplitude.colour, f"pphj-graph-{name}")


# The fonts of a graph's labels when HEPKit writes them as MathML (it does without typst, as in
# the browser build): the font HEPKit measured them in where it is installed, else a math font
# or the serif of the reader's system.
_LABEL_FONT = '"STIX Two Math","Cambria Math","Latin Modern Math",serif'
# The ink of a graph (gluons, the Higgs, arrows, labels) and its muted ink (light quarks) on a
# light ground, and on a dark one, where they are the ink of pp_hj's tables there. The loop
# keeps the colour of its quark or boson on both grounds.
_INK, _MUTED = "#3a3f47", "#8d99ae"
_DARK_INK, _DARK_MUTED = H.DARK_INK, H.DARK_MUTED
# The class of pp_hj's own drawings (the effective vertices), which HEPKit does not draw.
_OWN_GRAPH = "pphj-graph-own"


def _without(svg: str, start: str, end: str, drop) -> str:
    """`svg` without its elements from a `start` to the next `end` for which `drop(element)`
    holds; `drop` may also return the text that takes the element's place. One forward scan."""
    parts, at = [], 0
    while True:
        begin = svg.find(start, at)
        stop = svg.find(end, begin) if begin >= 0 else -1
        if stop < 0:
            break
        stop += len(end)
        element = svg[begin:stop]
        verdict = drop(element)
        parts.append(svg[at:begin])
        if verdict is not True:
            parts.append(element if verdict is False else verdict)
        at = stop
    parts.append(svg[at:])
    return "".join(parts)


def _theme_rules(style: str):
    """What becomes of one `<style>` element of a HEPKit drawing: the math font it embeds when
    typst is missing and the rules of its interactive viewer go; of the colour rules those of
    the light theme stay (they give every colour through a variable; `_restyle` adds the
    values of pp_hj's own dark theme, not HEPKit's, which follows the system setting and not
    the notebook's)."""
    if 'data-linnet-font="true"' in style[: style.find(">")] or "[data-linnet-interactive]" in style:
        return True
    font = style.find("@font-face{")
    if font >= 0:
        end = style.find("}", font)
        if end >= 0:
            style = style[:font] + style[end + 1 :]
    style = re.sub(r"@media\s*\(prefers-color-scheme:dark\)\{[^{}]{0,2000}\{[^{}]{0,2000}\}\}", "", style)
    return re.sub(r"[^{}]{0,400}\[data-theme=\"dark\"\][^{}]{0,400}\{[^{}]{0,2000}\}", "", style)


def _viewer_target(anchor: str) -> bool:
    """Whether an `<a>` element of a HEPKit drawing is one of its viewer's targets, which draw
    nothing: a hidden carrier of a half-edge, or a transparent rectangle over an edge or a node."""
    head = anchor[: anchor.find(">") + 1]
    if "data-linnet-kind=" not in head:
        return False
    if "data-linnet-carrier=" in head:
        return True
    body = anchor[len(head) : -len("</a>")]
    title = body.find("</title>")
    body = body[title + len("</title>") :] if title >= 0 else body
    return body.startswith("<rect ") and body.endswith("/>") and body.count("<") == 1 and 'fill="transparent"' in body


def _restyle(svg: str, colour: str, scope: str) -> str:
    """HEPKit's SVG as a still picture: the quark loop in `colour` and the rest in ink, dark ink
    on a light ground and light ink where the notebook's theme is dark (`_html.DARK`; the
    drawing has no ground of its own), its style rules scoped to this graph alone
    (they address a class that every HEPKit drawing shares), without its interactive viewer
    (the script, the viewer's style rules, and the invisible targets it puts over every edge
    and node, nine tenths of the drawing) and without the math font it embeds when typst is
    missing (0.7 MB in every graph; the labels, MathML then, use that font where it is
    installed and else one of the reader's system), coordinates cut to a tenth of a point.
    Linear in the size of the SVG: each step is one forward scan, and the patterns see style
    rules only."""
    svg = _without(svg, "<script", "</script>", lambda element: True)
    svg = _without(svg, "<style", "</style>", _theme_rules)
    svg = _without(svg, "<a ", "</a>", _viewer_target)
    svg = svg.replace("feynkit-diagram-svg", scope)
    svg = svg.replace("#6f4d85", colour).replace("#3d2645", _INK)
    svg = svg.replace("#b09dbc", colour).replace("#948899", _MUTED)
    svg = svg.replace(' data-linnet-interactive="true"', "")
    # HEPKit's rules give the ink through two variables: their values where the theme is dark
    rules = f"{H.DARK} .{scope}{{--feynkit-ink:{_DARK_INK};--feynkit-ink-sink:{_DARK_MUTED}}}"
    if "linnet-math-label" in svg:
        label = f".{scope} .linnet-math-label"
        rules += f"{label},{label} math{{color:var(--feynkit-ink,{_INK});font-family:{_LABEL_FONT}}}"
    head = svg.find(">") + 1
    svg = svg[:head] + f"<style>{rules}</style>" + svg[head:]
    return re.sub(r"(\d+\.\d)\d+", r"\1", svg)


def _coil(x0: float, y0: float, x1: float, y1: float, loops: int | None = None, r: float = 3.0) -> str:
    """A gluon line from (x0, y0) to (x1, y1) as an SVG path (a prolate cycloid)."""
    dx, dy = x1 - x0, y1 - y0
    length = math.hypot(dx, dy)
    n = loops or max(3, round(length / 7.5))
    step = length / n
    ux, uy = dx / length, dy / length
    vx, vy = -uy, ux
    points = []
    samples = 14 * n
    for k in range(samples + 1):
        theta = 2.0 * math.pi * n * k / samples
        a = step * theta / (2.0 * math.pi) - 0.9 * r * math.sin(theta)
        b = r * (1.0 - math.cos(theta))
        points.append((x0 + a * ux + b * vx, y0 + a * uy + b * vy))
    return "M" + " L".join(f"{x:.2f} {y:.2f}" for x, y in points)


def _effective_svg(kind: str) -> str:
    """The effective-vertex graphs in the style of HEPKit's drawings: ``ggHg`` (g g > H g),
    ``ggH`` (g g > H), ``ggH1`` (g g > H with a virtual gluon). Their lines and labels are in
    the colour of the drawing (`currentColor`), which is the ink of HEPKit's graphs on a light
    ground and on a dark one."""
    ink, muted = "currentColor", _MUTED
    vx, vy = 98.0, 58.0
    line = f'fill="none" stroke="{ink}" stroke-width="1.1" stroke-linecap="round"'
    parts = [f'<path d="{_coil(20, 18, vx, vy, r=2.6)}" {line}/>', f'<path d="{_coil(20, 98, vx, vy, r=2.6)}" {line}/>']
    labels = [(9, 18, "g"), (9, 103, "g")]
    if kind == "ggHg":
        parts.append(f'<line x1="{vx}" y1="{vy}" x2="170" y2="26" stroke="{ink}" stroke-width="1.3" stroke-dasharray="1.5 3" stroke-linecap="round"/>')
        parts.append(f'<path d="{_coil(vx, vy, 170, 92, r=2.6)}" {line}/>')
        labels += [(176, 28, "H"), (176, 98, "g")]
    else:
        parts.append(f'<line x1="{vx}" y1="{vy}" x2="176" y2="{vy}" stroke="{ink}" stroke-width="1.3" stroke-dasharray="1.5 3" stroke-linecap="round"/>')
        labels += [(182, vy + 4, "H")]
    if kind == "ggH1":
        parts.append(f'<path d="{_coil(50, 34, 50, 82, loops=5, r=2.6)}" {line}/>')
        parts += [f'<circle cx="50" cy="{y}" r="2.6" fill="{ink}" stroke="{ink}" stroke-width="1.3"/>' for y in (34, 82)]
    parts.append(f'<circle cx="{vx}" cy="{vy}" r="6" fill="{muted}" stroke="{ink}" stroke-width="1.3"/>')
    text = "".join(
        f'<text x="{x}" y="{y}" font-family="serif" font-size="11" fill="{ink}">{t}</text>' for x, y, t in labels
    )
    style = f"<style>.{_OWN_GRAPH}{{color:{_INK}}}{H.DARK} .{_OWN_GRAPH}{{color:{_DARK_INK}}}</style>"
    return f'<svg class="{_OWN_GRAPH}" viewBox="0 0 196 116" xmlns="http://www.w3.org/2000/svg">{style}{"".join(parts)}{text}</svg>'
