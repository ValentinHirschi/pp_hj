#!/usr/bin/env python3
"""Plot docs/benchmark/data -> docs/benchmark/figures/*.svg (matplotlib, numpy).

    env -u LD_LIBRARY_PATH nix shell --impure --expr \
      'let p = (builtins.getFlake "nixpkgs").legacyPackages.x86_64-linux;
       in p.python3.withPackages (ps: [ ps.matplotlib ps.numpy ])' \
      -c python3 docs/benchmark/scripts/plot.py

Colour encoding (validated with the dataviz palette validator, light mode): old code =
orange #eb6834, pp_hj = blue #2a78d6. Neutral ink for everything else. Text is converted to
paths, so the SVGs render identically in Typst.
"""

import csv
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
FIG = HERE.parent / "figures"

OLD = "#eb6834"
NEW = "#2a78d6"
INK = "#0b0b0b"
INK2 = "#52514e"
GRID = "#e4e3df"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8,
    "axes.labelsize": 8,
    "axes.titlesize": 8.5,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "legend.fontsize": 7.5,
    "axes.edgecolor": INK2,
    "axes.linewidth": 0.6,
    "axes.labelcolor": INK,
    "xtick.color": INK2,
    "ytick.color": INK2,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.color": GRID,
    "grid.linewidth": 0.5,
    "axes.axisbelow": True,
    "svg.fonttype": "path",
    "svg.hashsalt": "pp_hj-benchmark",
    "figure.dpi": 100,
})


def save(fig, name):
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / name, format="svg", bbox_inches="tight", pad_inches=0.03, metadata={"Date": None})
    plt.close(fig)


def read_csv(name):
    with open(DATA / name) as handle:
        return list(csv.DictReader(handle))


def fmt_sig(x, digits=3):
    if x == 0:
        return "0"
    e = math.floor(math.log10(abs(x)))
    if -3 <= e <= 3:
        decimals = max(0, digits - 1 - e)
        return f"{x:.{decimals}f}"
    m = x / 10 ** e
    return f"{m:.{digits - 1}f}e{e}"


# ---------------------------------------------------------------------------------------------
def fig_deviation():
    rows = read_csv("ew_deviation_hist.csv")
    zero = next(r for r in rows if r["bin"] == "zero")
    body = [r for r in rows if r["bin"] not in ("zero", "below", "over")]
    lo = np.array([float(r["log10_lo"]) for r in body])
    width = 0.25

    fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.35), gridspec_kw={"width_ratios": [1.15, 1]})
    # (a) the full table, KeepST
    ax = axes[0]
    counts = np.array([int(r["full_keepst"]) for r in body])
    ax.bar(lo + width / 2, counts, width=width * 0.9, color=NEW, linewidth=0)
    zx = lo[0] - 0.75
    ax.bar([zx], [int(zero["full_keepst"])], width=width * 0.9, color=NEW, linewidth=0)
    ax.set_yscale("log")
    ax.set_ylim(0.7, 2e4)
    ax.axvline(-5, color=INK2, linewidth=0.8)
    ax.text(-4.85, 6e3, "1e-5", ha="left", va="center", color=INK2, fontsize=7)
    ticks = list(range(-16, 0, 2))
    ax.set_xticks([zx] + ticks)
    ax.set_xticklabels(["=0"] + [f"{t}" for t in ticks])
    ax.set_xlim(zx - 0.4, -1)
    ax.set_xlabel("log10 |ME_new / ME_old - 1|")
    ax.set_ylabel("rows per 0.25 bin")
    total = sum(counts) + int(zero["full_keepst"])
    ax.set_title(f"(a) all {total:,} rows, full-grid banks, KeepST", loc="left")
    # (b) rows 0..2999: KeepST vs KeepTU
    ax = axes[1]
    st = np.array([int(r["rows0_2999_keepst"]) for r in body])
    tu = np.array([int(r["rows0_2999_keeptu"]) for r in body])
    ax.bar(lo + width / 2, st, width=width * 0.9, color=NEW, linewidth=0, label="KeepST (old convention)")
    edges = np.append(lo, lo[-1] + width)
    ax.stairs(tu, edges, color=INK, linewidth=1.0, label="KeepTU (provider default)")
    ax.bar([zx], [int(zero["rows0_2999_keepst"])], width=width * 0.9, color=NEW, linewidth=0)
    ax.set_yscale("log")
    ax.set_ylim(0.7, 4e4)
    ax.axvline(-5, color=INK2, linewidth=0.8)
    ax.set_xticks([zx] + ticks)
    ax.set_xticklabels(["=0"] + [f"{t}" for t in ticks])
    ax.set_xlim(zx - 0.4, -1)
    ax.set_xlabel("log10 |ME_new / ME_old - 1|")
    ax.set_title("(b) rows 0-2999: snapping convention", loc="left")
    ax.legend(frameon=False, loc="upper left", ncol=1, handlelength=1.2, borderaxespad=0.1, fontsize=7)
    fig.tight_layout(w_pad=1.2)
    save(fig, "ew_deviation_hist.svg")


# ---------------------------------------------------------------------------------------------
def fig_timing_bars():
    N = json.loads((DATA / "numbers.json").read_text())
    h = N["headline"]
    # (label, old reset grid, new, old with the grid growing as in the old production or None)
    groups = [
        ("EW two-loop, W+Z", h["old_ew_persistent"], h["new_ew_full"], None),
        ("Top-quark loop", h["old_top_persistent"], h["new_top"], h["old_top_persistent_grow"]),
        ("W+Z+top", h["old_sum_persistent"], h["new_sum"], h["old_sum_persistent_grow"]),
    ]
    fig, ax = plt.subplots(figsize=(6.6, 2.45))
    y = np.arange(len(groups))[::-1] * 1.0
    hgt = 0.34
    x0 = 1e-6

    def speedup(r):
        return f"\u00d7{r / 1e6:.1f} million" if r >= 1e5 else f"\u00d7{r:,.0f}"

    for yi, (label, old, new, grow) in zip(y, groups):
        yo, yn = yi + hgt / 2 + 0.02, yi - hgt / 2 - 0.02
        ax.barh(yo, old - x0, height=hgt, color=OLD, linewidth=0, left=x0)
        ax.barh(yn, new - x0, height=hgt, color=NEW, linewidth=0, left=x0)
        inside = f"{fmt_sig(old, 3)} s" + (" (reset grid)" if grow else "")
        ax.text(x0 * 1.6, yo, inside, va="center", ha="left", color=INK, fontsize=7.5)
        if grow:
            ax.plot([grow, grow], [yo - hgt / 2, yo + hgt / 2], color=INK, linewidth=1.4, solid_capstyle="butt")
            ax.text(old * 1.25, yo, f"growing grid \u2264 {fmt_sig(grow, 3)} s", va="center", ha="left",
                    color=INK, fontsize=7)
        txt = f"{fmt_sig(new, 3)} s   speed-up {speedup(old / new)}"
        if grow:
            txt += f" (\u2264 {speedup(grow / new)} with growing grid)"
        ax.text(new * 1.25, yn, txt, va="center", ha="left", color=INK, fontsize=7.5)
    ax.set_xscale("log")
    ax.set_xlim(x0, 3e4)
    ax.set_yticks(y)
    ax.set_yticklabels([g[0] for g in groups])
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("CPU core-seconds per phase-space point (mean over the old Monte Carlo table)")
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    ax.legend(handles=[Patch(color=OLD, label="old code (Mathematica, persistent kernel)"),
                       Patch(color=NEW, label="pp_hj (provisional)"),
                       Line2D([], [], color=INK, marker="|", linestyle="none", markersize=9, markeredgewidth=1.4,
                              label="old top loop, growing grid (\u2265 2.5\u00d7 cheaper)")],
              frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=3, borderaxespad=0.2,
              handlelength=1.4, columnspacing=1.2)
    ax.tick_params(axis="y", length=0)
    fig.tight_layout()
    save(fig, "timing_bars.svg")


# ---------------------------------------------------------------------------------------------
def fig_mc200_cpu():
    rows = read_csv("mc200_paired.csv")
    old = np.sort([float(r["old_cpu_persistent"]) for r in rows])
    new = np.sort([float(r["new_engine_cpu"]) for r in rows])
    n = len(rows)
    p = np.arange(1, n + 1) / n
    fig, ax = plt.subplots(figsize=(6.6, 2.3))
    ax.step(new, p, where="post", color=NEW, linewidth=1.6)
    ax.step(old, p, where="post", color=OLD, linewidth=1.6)
    ax.set_xscale("log")
    ax.set_xlim(0.05, 2000)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("CPU core-seconds per point, W+Z (same 200 points of the old table)")
    ax.set_ylabel("fraction of points")
    mid_new = float(np.median(new))
    mid_old = float(np.median(old))
    ax.text(new[int(0.35 * n)] * 1.6, 0.30, "pp_hj (engine CPU)", color=INK, ha="left", va="center", fontsize=7.5)
    ax.plot([new[int(0.35 * n)] * 1.05, new[int(0.35 * n)] * 1.5], [0.30, 0.30], color=NEW, linewidth=1.6)
    ax.text(old[int(0.35 * n)] * 1.6, 0.30, "old code (persistent)", color=INK, ha="left", va="center", fontsize=7.5)
    ax.plot([old[int(0.35 * n)] * 1.05, old[int(0.35 * n)] * 1.5], [0.30, 0.30], color=OLD, linewidth=1.6)
    ax.axhline(0.5, color=GRID, linewidth=0.8)
    ax.annotate(f"median {mid_new:.3g} s", (mid_new, 0.5), xytext=(mid_new * 0.62, 0.68), fontsize=7, color=INK2,
                ha="center", arrowprops=dict(arrowstyle="-", color=INK2, linewidth=0.6))
    ax.annotate(f"median {mid_old:.3g} s", (mid_old, 0.5), xytext=(mid_old * 0.62, 0.68), fontsize=7, color=INK2,
                ha="center", arrowprops=dict(arrowstyle="-", color=INK2, linewidth=0.6))
    fig.tight_layout()
    save(fig, "mc200_cpu_ecdf.svg")


# ---------------------------------------------------------------------------------------------
def fig_cpu_hist():
    rows = read_csv("ew_cpu_hist.csv")
    N = json.loads((DATA / "numbers.json").read_text())
    c = N["ew_table_full"]["engine_cpu"]
    lo = np.array([float(r["log10_lo"]) for r in rows])
    hi = np.array([float(r["log10_hi"]) for r in rows])
    cnt = np.array([int(r["full_legacy"]) for r in rows])
    keep = cnt > 0
    first = np.argmax(keep)
    last = len(cnt) - np.argmax(keep[::-1])
    lo, hi, cnt = lo[first:last], hi[first:last], cnt[first:last]
    fig, ax = plt.subplots(figsize=(6.6, 2.2))
    x0 = 10 ** lo
    w = 10 ** hi - 10 ** lo
    ax.bar(x0, np.where(cnt > 0, cnt, np.nan), width=w * 0.92, align="edge", color=NEW, linewidth=0)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("pp_hj engine CPU seconds per row, W+Z (all 29,175 rows of the old table)")
    ax.set_ylabel("rows per bin (0.1 dex)")
    marks = (("median", c["median"], 2.0e4), ("mean", c["mean"], 6.0e3), ("99%", c["p99"], 1.8e3),
             ("max", c["max"], 6.0))
    for label, value, yy in marks:
        ax.axvline(value, color=INK2, linewidth=0.7, zorder=3)
        ax.text(value * 1.1, yy, f"{label} {value:.3g} s", color=INK, fontsize=7, va="center", ha="left", zorder=4,
                bbox=dict(boxstyle="square,pad=0.15", facecolor="white", edgecolor="none"))
    ax.set_ylim(0.7, 6e4)
    fig.tight_layout()
    save(fig, "ew_cpu_hist.svg")


if __name__ == "__main__":
    fig_deviation()
    fig_timing_bars()
    fig_mc200_cpu()
    fig_cpu_hist()
    print("wrote", FIG)
