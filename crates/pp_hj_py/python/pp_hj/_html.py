"""HTML of the rich displays of pp_hj's results (marimo, Jupyter): one style sheet,
number formatting and status badges.

The palette is that of the benchmark report (``docs/benchmark``): ink and hairlines in
blue-grey, the top loop in blue, the bottom loop in rust, W in violet, Z in teal; the
status colours (target met, missed, failed) always come with an icon and a word.

Two themes. Ink, hairlines, washes and the status colours are variables of the ``.pphj``
block, with a second set for a dark ground: where an ancestor carries the class or attribute
by which a notebook says that its theme is dark (``DARK``: marimo sets the class ``dark``).
The series colours are the same on both grounds; they were checked against both.
"""

from __future__ import annotations

import html
import math
from collections.abc import Iterable, Sequence

# Series colours (validated as a categorical set: adjacent pairs pass the colour-vision
# checks; a chart shows at most one pair, top/bottom or W/Z).
TOP = "#2a6cb0"
BOTTOM = "#c8501f"
W = "#7a4fb0"
Z = "#009a8f"
QUARKS = "#8d99ae"
HIGGS = "#008300"

# How a notebook says that its theme is dark, as a CSS selector of an ancestor: the class marimo
# sets on the page and on the frame of each of its components, or the attribute of the same
# meaning. The style rules of the tables and of the Feynman graphs name it.
DARK = ':is(.dark,[data-theme="dark"])'
# The ink of text and lines on a dark ground, and the muted ink beside it.
DARK_INK, DARK_MUTED = "#e8ebef", "#a9b2bd"

CSS = """
.pphj{--ink:#16202e;--ink2:#5a6573;--ink3:#8b95a1;--hair:#e3e7ec;--wash:#f5f7f9;
 --good:#0b7a0b;--good-bg:#e6f4e6;--warn:#9a4a12;--warn-bg:#fcefe4;--bad:#b42323;--bad-bg:#fbe9e9;
 --top:#2a6cb0;--bottom:#c8501f;--w:#7a4fb0;--z:#009a8f;
 font-family:system-ui,-apple-system,"Segoe UI",Roboto,"Helvetica Neue",Arial,sans-serif;
 color:var(--ink);font-size:13px;line-height:1.4;max-width:100%;overflow-x:auto}
@dark .pphj{--ink:@ink;--ink2:@muted;--ink3:#7d8794;--hair:#343a42;
 --wash:#22272e;--good:#5fd35f;--good-bg:#173317;--warn:#f0a36b;--warn-bg:#3a2516;--bad:#ff8a8a;--bad-bg:#3d1c1c}
.pphj .hd{display:flex;align-items:baseline;gap:.55em;flex-wrap:wrap;margin:0 0 .4em}
.pphj .ttl{font-weight:650;font-size:14px;letter-spacing:.005em}
.pphj .sub{color:var(--ink2);font-size:12px}
.pphj table{border-collapse:collapse;font-variant-numeric:tabular-nums;margin:0}
.pphj th{font-weight:500;color:var(--ink2);font-size:11.5px;text-align:right;padding:3px 10px 4px;
 border-bottom:1px solid var(--hair);white-space:nowrap;vertical-align:bottom}
.pphj td{padding:4px 10px;text-align:right;border-bottom:1px solid var(--hair);white-space:nowrap;vertical-align:top}
.pphj tr:last-child td{border-bottom:none}
.pphj .l{text-align:left}
.pphj .c{text-align:center}
.pphj .wrap{white-space:normal;min-width:14em;max-width:28em}
.pphj .e{display:block;color:var(--ink2);font-size:11px;line-height:1.25}
.pphj .m{color:var(--ink3)}
.pphj .b{display:inline-block;font-size:10.5px;font-weight:650;border-radius:9px;padding:0 6px;margin-left:5px;
 vertical-align:1px;white-space:nowrap}
.pphj .b.ok{color:var(--good);background:var(--good-bg)}
.pphj .b.miss{color:var(--warn);background:var(--warn-bg)}
.pphj .b.fail{color:var(--bad);background:var(--bad-bg)}
.pphj .b.n{color:var(--ink2);background:var(--wash)}
.pphj tr.grp td{background:var(--wash);color:var(--ink2);font-weight:600;text-align:left;font-size:12px;padding:3px 10px}
.pphj .fail{color:var(--bad);text-align:left;white-space:normal;max-width:48em}
.pphj sup{font-size:.72em;line-height:0}
.pphj .note{color:var(--ink2);font-size:11.5px;margin-top:.45em}
.pphj .mono,.pphj code{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:12px}
.pphj .sw{display:inline-block;width:9px;height:9px;border-radius:2px;margin-right:5px;vertical-align:0}
.pphj .graph svg{height:84px;width:auto;max-width:170px;display:block}
.pphj .graph{padding:2px 6px}
.pphj .sec{margin:.2em 0 1.1em}
.pphj .kv td{text-align:left}
.pphj .kv td:first-child{color:var(--ink2);padding-right:14px}
.pphj .grid2{display:flex;gap:28px;flex-wrap:wrap;align-items:flex-start}
.pphj .call{margin-top:4px;max-width:24em;white-space:normal;overflow-wrap:anywhere}
.pphj .call code{font-size:11.5px}
""".replace("@dark", DARK).replace("@ink", DARK_INK).replace("@muted", DARK_MUTED)


def esc(text: object) -> str:
    """HTML-escaped text."""
    return html.escape(str(text), quote=True)


def page(body: str) -> str:
    """A self-contained fragment: the style sheet and the body in a ``.pphj`` block."""
    return f'<div class="pphj"><style>{CSS}</style>{body}</div>'


def header(title: str, subtitle: str = "", badges: str = "") -> str:
    """The title line of a display."""
    sub = f'<span class="sub">{subtitle}</span>' if subtitle else ""
    return f'<div class="hd"><span class="ttl">{title}</span>{sub}{badges}</div>'


def badge(kind: str, text: str, title: str | None = None) -> str:
    """A status badge: ``ok`` (target met), ``miss`` (missed), ``fail``, ``n`` (neutral).
    The icon and the word carry the meaning, the colour supports it."""
    icon = {"ok": "✓ ", "miss": "△ ", "fail": "✗ ", "n": ""}[kind]
    tip = f' title="{esc(title)}"' if title else ""
    return f'<span class="b {kind}"{tip}>{icon}{esc(text)}</span>'


def _superscript(exponent: int) -> str:
    sign = "−" if exponent < 0 else ""
    return f"{sign}{abs(exponent)}"


def sci(x: float, digits: int = 4) -> str:
    """``x`` with ``digits`` significant digits: plain between 1e-3 and 1e5, else as
    ``m × 10<sup>e</sup>`` (HTML; a true minus sign)."""
    if x is None:
        return '<span class="m">–</span>'
    x = float(x)
    if math.isnan(x):
        return '<span class="m">nan</span>'
    if math.isinf(x):
        return "∞" if x > 0 else "−∞"
    if x == 0.0:
        return "0"
    digits = max(1, int(digits))
    exponent = math.floor(math.log10(abs(x)))
    mantissa = x / 10.0**exponent
    # rounding can carry into the next decade (9.9996 -> 10.000)
    if round(abs(mantissa), digits - 1) >= 10.0:
        exponent += 1
        mantissa = x / 10.0**exponent
    sign = "−" if x < 0 else ""
    if -2 <= exponent < 5:
        decimals = max(digits - 1 - exponent, 0)
        return f"{sign}{abs(x):.{decimals}f}"
    return f"{sign}{abs(mantissa):.{digits - 1}f} × 10<sup>{_superscript(exponent)}</sup>"


def num(x: float, digits: int = 10) -> str:
    """``x`` with at most ``digits`` significant digits and no trailing zeros (HTML)."""
    if x is None or not math.isfinite(float(x)):
        return sci(x)
    x = float(x)
    if x == 0.0:
        return "0"
    exponent = math.floor(math.log10(abs(x)))
    if round(abs(x) / 10.0**exponent, digits - 1) >= 10.0:  # 9.99…96 rounds to the next decade
        exponent += 1
    if -2 <= exponent < 5:
        return f"{x:.{digits}g}".replace("-", "−")
    mantissa = f"{x / 10.0**exponent:.{digits - 1}f}".rstrip("0").rstrip(".")
    return f"{mantissa.replace('-', '−')} × 10<sup>{_superscript(exponent)}</sup>"


def process(label: str | None) -> str:
    """A subprocess as text: ``g g → H g``, ``q q̄ → H g`` (from pp_hj's ``g g > H g``)."""
    if not label:
        return ""
    return label.replace(" > ", " → ").replace("q~", "q̄").replace(" h", " H")


def short(x: float, digits: int = 2) -> str:
    """A short number for errors and differences (``2.4 × 10<sup>−14</sup>``)."""
    return sci(x, digits)


def digits_for(relative_error: float | None, most: int = 9, least: int = 3) -> int:
    """Significant digits worth showing for a value with this relative error: one when it
    is 0.1 or more (``rough``: the displays mark such a value with ≈), else at least
    ``least``."""
    if relative_error is None or not (relative_error >= 0.0):
        return least
    if relative_error == 0.0:
        return 7
    if relative_error >= 0.1:
        return 1
    return max(least, min(most, int(math.floor(-math.log10(relative_error))) + 1))


def rough(relative_error: float | None) -> bool:
    """Whether a value has at most one significant digit (a relative error of 0.1 or
    more; infinite when none could be estimated)."""
    return relative_error is not None and relative_error >= 0.1


def cplx(z: complex, digits: int = 4) -> str:
    """A complex number as ``a + b i``."""
    z = complex(z)
    if math.isnan(z.real) or math.isnan(z.imag):
        return '<span class="m">nan</span>'
    if z.imag == 0.0:
        return sci(z.real, digits)
    if z.real == 0.0:
        return f"{sci(z.imag, digits)} <i>i</i>"
    op = "−" if z.imag < 0 else "+"
    return f"{sci(z.real, digits)} {op} {sci(abs(z.imag), digits)} <i>i</i>"


def kinematics(meta: dict, index: int) -> tuple[str, str]:
    """``(√s in GeV, z = -t/(s - mH^2))`` of point ``index`` as text."""
    s, t, mh = meta.get("s"), meta.get("t"), meta.get("mh")
    if s is None or t is None:
        return ("–", "–")
    root = math.sqrt(s[index]) if s[index] > 0 else float("nan")
    z = -t[index] / (s[index] - mh * mh) if mh is not None and s[index] != mh * mh else float("nan")
    return (f"{root:.6g}", f"{z:.6g}")


def table(head: Sequence[str], rows: Iterable[str], classes: str = "") -> str:
    """A table from header cells (HTML) and rows (``<tr>`` HTML)."""
    cells = "".join(head)
    cls = f' class="{classes}"' if classes else ""
    return f"<table{cls}><thead><tr>{cells}</tr></thead><tbody>{''.join(rows)}</tbody></table>"


def th(text: str, cls: str = "", title: str | None = None) -> str:
    tip = f' title="{esc(title)}"' if title else ""
    return f'<th class="{cls}"{tip}>{text}</th>' if cls else f"<th{tip}>{text}</th>"


def td(text: str, cls: str = "", span: int = 1, title: str | None = None) -> str:
    attrs = f' class="{cls}"' if cls else ""
    if span > 1:
        attrs += f' colspan="{span}"'
    if title:
        attrs += f' title="{esc(title)}"'
    return f"<td{attrs}>{text}</td>"


def rows_shown(n: int, most: int = 40) -> list[int | None]:
    """The rows a long table shows: all up to ``most``, else the first and the last ones
    with ``None`` for the gap."""
    if n <= most:
        return list(range(n))
    head = most - 6
    return [*range(head), None, *range(n - 5, n)]


def seconds_text(seconds: float | None) -> str:
    if seconds is None:
        return ""
    if seconds < 5e-4:
        return "<1 ms"
    if seconds < 1.0:
        return f"{seconds * 1e3:.0f} ms"
    if seconds < 120.0:
        return f"{seconds:.2f} s"
    return f"{seconds / 60.0:.1f} min"
