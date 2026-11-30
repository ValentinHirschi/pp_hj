"""Display helpers of example/notebook.py: the charts and small tables of the hidden cells.

The notebook's visible cells show only pp_hj's API; everything here turns its results
into figures. The palette is the benchmark report's: top-Yukawa pieces blue, bottom-Yukawa
pieces rust, W violet, Z teal (validated as pairs for colour-vision deficiencies; a chart
shows one pair).
"""

from __future__ import annotations

import math
import os
from pathlib import Path

import altair as alt
import marimo as mo
import numpy as np

from pp_hj import _html as H

MH = 125.0
TOP, BOTTOM, W, Z = "#2a6cb0", "#c8501f", "#7a4fb0", "#009a8f"
INK, INK2, HAIR = "#16202e", "#5a6573", "#e3e7ec"
LABELS = {"g g > h g": "g g → H g", "u u~ > h g": "q q̄ → H g", "d g > h d": "q g → H q"}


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
            "legend": {"labelColor": INK, "titleColor": INK2, "labelFontSize": 11.5, "titleFontSize": 11, "orient": "top"},
            "header": {"labelColor": INK, "labelFontSize": 12.5, "labelFontWeight": 600, "titleFontSize": 0},
            "title": {"color": INK, "fontSize": 13.5, "fontWeight": 600, "anchor": "start", "subtitleColor": INK2},
            "line": {"strokeWidth": 2, "strokeCap": "round", "strokeJoin": "round"},
            "point": {"size": 46, "filled": True, "strokeWidth": 2, "stroke": "white"},
        }
    }




def full_grid() -> bool:
    """Whether the full QCD grid is installed in $PP_HJ_CACHE_DIR/qcd."""
    root = os.environ.get("PP_HJ_CACHE_DIR")
    banks = [Path(root or ".") / "qcd" / f"qcd-2l-{mass}.pphj" for mass in ("top", "bottom")]
    return bool(root) and all(bank.exists() and bank.stat().st_size > 10**9 for bank in banks)


def missing_grid():
    return mo.callout(
        mo.md(
            "**The full QCD grid is not installed**, so the scans (points between the grid's nodes) are "
            "skipped: from the shipped subset they would take minutes per point. Install it with "
            "`export PP_HJ_CACHE_DIR=/a/directory/with/4GB/free; pp_hj_cache qcd fetch` and restart."
        ),
        kind="warn",
    )


def title():
    return mo.md(
        r"""
# pp_hj · two-loop matrix elements of p p → H j

The squared matrix elements of `g g → H g`, `q q̄ → H g` and `q g → H q` with the exact
top- and bottom-mass dependence at two loops in QCD, and the two-loop mixed
QCD–electroweak amplitude of `g g → H g`, each with an error estimate at every point.
The visible cells are the whole API; press **■** (interrupt) to stop a running cell: the
calculation stops within about a second and the calculator stays usable.
"""
    )


def controls(channel, pieces, output, target):
    return mo.hstack([channel, pieces, output, target], justify="start", gap=1.5, wrap=True)


def _rows_scan(scan: dict) -> list[dict]:
    """Each Yukawa coupling's two loops over its one loop: 2Re(qcd2lt top*)/|top|^2 and
    2Re(qcd2lb bottom*)/|bottom|^2 (the bottom pieces are small next to the top ones, their
    ratio is not)."""
    rows = []
    for channel, out in scan.items():
        for term, one, piece in (
            ("2Re(qcd2lt top*)", "|top|^2", "top Yukawa"),
            ("2Re(qcd2lb bottom*)", "|bottom|^2", "bottom Yukawa"),
        ):
            values, errors, relative = out["values"][term], out["errors"][term], out["relative_errors"][term]
            norm = out["values"][one]
            for i, root in enumerate(np.sqrt(out.s)):
                if not (math.isfinite(values[i]) and norm[i] != 0.0):
                    continue
                ratio = values[i] / norm[i]
                band = errors[i] / abs(norm[i])
                rows.append(
                    {
                        "channel": LABELS.get(channel, channel),
                        "piece": piece,
                        "sqrt_s": float(root),
                        "ratio": float(ratio),
                        "low": float(ratio - band),
                        "high": float(ratio + band),
                        "relative_error": float(max(relative[i], 1e-18)),
                    }
                )
    return rows


def scan_chart(scan: dict, target: float):
    """Two loops over one loop against sqrt(s), per channel, with the error band, and the
    relative error estimates under the precision target."""
    data = alt.Data(values=_rows_scan(scan))
    colour = alt.Color(
        "piece:N",
        scale=alt.Scale(domain=["top Yukawa", "bottom Yukawa"], range=[TOP, BOTTOM]),
        title=None,
        legend=alt.Legend(symbolType="stroke", symbolStrokeWidth=2.5, symbolSize=260),
    )
    x = alt.X(
        "sqrt_s:Q",
        scale=alt.Scale(type="log", domain=[280, 3200]),
        title="√s [GeV]",
        axis=alt.Axis(values=[300, 500, 1000, 2000, 3000], format="d", grid=False),
    )
    tooltip = [
        alt.Tooltip("channel:N"),
        alt.Tooltip("piece:N"),
        alt.Tooltip("sqrt_s:Q", title="√s [GeV]", format=".1f"),
        alt.Tooltip("ratio:Q", title="two loops / one loop", format=".6f"),
        alt.Tooltip("relative_error:Q", title="relative error", format=".1e"),
    ]
    seconds = sum(out.seconds or 0.0 for out in scan.values())
    points = sum(len(out.s) for out in scan.values())
    return _scan_columns(data, x, colour, tooltip, target, f"{points} points in {seconds:.0f} s")


def _bands(data, x, field: str, colours: dict):
    """The error bands, one fixed-colour layer per series (so that only the lines carry the
    colour encoding and its legend)."""
    layers = [
        alt.Chart(data)
        .transform_filter(alt.datum[field] == name)
        .mark_area(opacity=0.14, color=colour)
        .encode(x=x, y="low:Q", y2="high:Q")
        for name, colour in colours.items()
    ]
    return alt.layer(*layers)


def _log_axis(title: str):
    return alt.Axis(title=title, format=".0e", tickCount=4, grid=True, gridOpacity=0.6)


def _scan_columns(data, x, colour, tooltip, target, note):
    """One column per channel: values with error band above, relative errors below."""
    columns = []
    rows = data.values
    for channel in LABELS.values():
        subset = alt.Data(values=[r for r in rows if r["channel"] == channel])
        if not subset.values:
            continue
        base = alt.Chart(subset).encode(x=x, color=colour)
        values = (
            _bands(subset, x, "piece", {"top Yukawa": TOP, "bottom Yukawa": BOTTOM})
            + base.mark_line().encode(y=alt.Y("ratio:Q", title="two loops / one loop", scale=alt.Scale(zero=False)))
            + base.mark_point(size=34, strokeWidth=1.5).encode(y="ratio:Q", tooltip=tooltip)
        ).properties(width=235, height=180, title=channel)
        rule = alt.Chart(alt.Data(values=[{"target": target}])).mark_rule(color=INK2, strokeWidth=1).encode(y="target:Q")
        errors = (
            base.mark_line(strokeWidth=1.5).encode(
                y=alt.Y("relative_error:Q", scale=alt.Scale(type="log"), axis=_log_axis("relative error"))
            )
            + base.mark_point(size=22, strokeWidth=1).encode(y="relative_error:Q", tooltip=tooltip)
            + rule
        ).properties(width=235, height=95)
        columns.append(alt.vconcat(values, errors, spacing=6))
    return alt.hconcat(*columns, spacing=18).properties(
        title=alt.Title(
            "Two loops over one loop for each Yukawa coupling, against √s at z = 0.37",
            subtitle=[
                "2Re(qcd2lt top*)/|top|² and 2Re(qcd2lb bottom*)/|bottom|²; the band is the error estimate.",
                f"Below: the relative error estimates under the precision target (grey line). {note}.",
            ],
        )
    )


def ew_chart(ew, root: float):
    """The W and Z interferences with HEFT over |HEFT|^2 against z, with errors."""
    heft = ew["values"]["|HEFT|^2"]
    rows = []
    for term, boson, colour in (("2Re(W HEFT*)", "W", W), ("2Re(Z HEFT*)", "Z", Z)):
        for i, z in enumerate(ew.z):
            ratio = ew["values"][term][i] / heft[i]
            band = ew["errors"][term][i] / abs(heft[i])
            rows.append(
                {
                    "boson": boson,
                    "z": float(z),
                    "ratio": float(ratio),
                    "low": float(ratio - band),
                    "high": float(ratio + band),
                    "relative_error": float(max(ew["relative_errors"][term][i], 1e-18)),
                }
            )
    data = alt.Data(values=rows)
    colour = alt.Color(
        "boson:N",
        scale=alt.Scale(domain=["W", "Z"], range=[W, Z]),
        title=None,
        legend=alt.Legend(symbolType="stroke", symbolStrokeWidth=2.5, symbolSize=260),
    )
    x = alt.X("z:Q", title="z = −t / (s − m²_H)", scale=alt.Scale(domain=[0, 1]), axis=alt.Axis(grid=False))
    tooltip = [
        alt.Tooltip("boson:N"),
        alt.Tooltip("z:Q", format=".3f"),
        alt.Tooltip("ratio:Q", title="2Re(V HEFT*)/|HEFT|²", format=".4e"),
        alt.Tooltip("relative_error:Q", title="relative error", format=".1e"),
    ]
    base = alt.Chart(data).encode(x=x, color=colour)
    values = (
        _bands(data, x, "boson", {"W": W, "Z": Z})
        + base.mark_line().encode(y=alt.Y("ratio:Q", title="2Re(V HEFT*) / |HEFT|²", axis=alt.Axis(format=".1e")))
        + base.mark_point(size=34, strokeWidth=1.5).encode(y="ratio:Q", tooltip=tooltip)
    ).properties(width=360, height=190)
    errors = (
        base.mark_line(strokeWidth=1.5).encode(
            y=alt.Y("relative_error:Q", scale=alt.Scale(type="log"), axis=_log_axis("relative error"))
        )
        + base.mark_point(size=22, strokeWidth=1).encode(y="relative_error:Q", tooltip=tooltip)
    ).properties(width=360, height=95)
    return alt.vconcat(values, errors, spacing=6).properties(
        title=alt.Title(
            f"Mixed QCD–electroweak: W and Z against the angle at √s = {root:.0f} GeV",
            subtitle="g g → H g, the interference with HEFT relative to |HEFT|²",
        )
    )


def ggh_table(pieces: dict) -> mo.Html:
    """The g g > H pieces as a small table."""
    rows = "".join(f"<tr>{H.td(f'<code>{H.esc(name)}</code>', 'l')}{H.td(H.sci(value, 10))}</tr>" for name, value in pieces.items())
    head = [H.th("piece", "l"), H.th("value [GeV²]")]
    return mo.Html(H.page(H.header("g g → H", "the old code's masses, MH = 125.09 GeV") + H.table(head, [rows])))


def timing(results: dict):
    """Wall time of the calls (the results keep it), as bars."""
    rows = [
        {"call": name, "seconds": float(result.seconds), "label": H.seconds_text(result.seconds)}
        for name, result in results.items()
        if getattr(result, "seconds", None) is not None
    ]
    data = alt.Data(values=rows)
    y = alt.Y("call:N", title=None, sort=None, axis=alt.Axis(labelLimit=260))
    bars = alt.Chart(data).mark_bar(color=TOP, cornerRadiusEnd=4, height=14).encode(
        x=alt.X("seconds:Q", title="wall time [s]", axis=alt.Axis(grid=True)), y=y, tooltip=["call:N", "label:N"]
    )
    labels = alt.Chart(data).mark_text(align="left", dx=5, color=INK, fontSize=11.5).encode(
        x="seconds:Q", y=y, text="label:N"
    )
    return (bars + labels).properties(
        width=420,
        height=28 * len(rows),
        title=alt.Title(
            "Wall time of the calls",
            subtitle="8 threads; the first call of a kind also builds its transport kernel and loads compiled coefficients",
        ),
    )
