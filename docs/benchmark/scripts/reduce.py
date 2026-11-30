#!/usr/bin/env python3
"""Reduce the raw benchmark sources to the small data files of docs/benchmark/data.

The raw sources live outside the repository, in the SCRATCHPAD work area of the workspace
$PP_HJ_WORKSPACE (the directory that holds the checkout and SCRATCHPAD; default: the parent
directory of the checkout, as in benchmarks/old_code). This script reads them, checks a few
cross-consistencies, and writes

    docs/benchmark/data/numbers.json        every number the document prints (read by Typst)
    docs/benchmark/data/ew_deviation_hist.csv
    docs/benchmark/data/ew_cpu_hist.csv
    docs/benchmark/data/mc200_paired.csv
    docs/benchmark/data/strata.csv
    docs/benchmark/data/softness.csv

Standard library only (Python 3.9+). Run from anywhere:

    PP_HJ_WORKSPACE=<workspace> python3 docs/benchmark/scripts/reduce.py

Provenance is recorded without local absolute paths: files of this repository relative to its
root, raw sources as "$PP_HJ_WORKSPACE/SCRATCHPAD/...". Memory is converted to MiB (2^20 B)
throughout: the pp_hj logs print peak memory (VmHWM) in decimal MB (10^6 B), the old-code
baseline and the VmRSS lines of ew_engine_bench in MiB (kB / 1024).

Numbers that exist only as text in a report (no raw log) are transcribed in TRANSCRIBED
below, each with its file and line. Everything else is parsed from raw files.

Code versions: the EW table numbers attributed to the merged code (integration 8a2eea1, EW engine
of agent/ew2 at 918a020) come from the verifier's reruns on the clean 918a020 tree. The
implementer's earlier table runs were built from working trees before the last ew2 commits; they
are kept under the *_premerge keys (same per-row deviations, asserted; different CPU, wall time and
memory). RUNS below records the build of every run the document uses.
"""

import csv
import gzip
import json
import math
import os
import random
import re
import statistics
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
REPO = HERE.parents[2]
WS = Path(os.environ.get("PP_HJ_WORKSPACE", REPO.parent)).resolve()

# Memory units: decimal MB (pp_hj VmHWM / 1e6) to MiB.
MIB_PER_MB = 1e6 / 2 ** 20


def rel(path):
    """Provenance string without local absolute paths."""
    path = Path(path)
    try:
        return str(path.resolve().relative_to(REPO))
    except ValueError:
        pass
    try:
        return "$PP_HJ_WORKSPACE/" + str(path.resolve().relative_to(WS))
    except ValueError:
        return str(path)


# ---------------------------------------------------------------------------------------------
# Provenance: the raw sources.
# ---------------------------------------------------------------------------------------------
S = WS / "SCRATCHPAD"
EW2 = S / "work/ew2"
VEW2 = S / "work/verify-ew2"
SRC = {
    # EW table runs of the merged code: the verifier's reruns on the clean agent/ew2 tree at
    # 918a020 (the EW engine merged in integration 8a2eea1), worktree wt/ew, not rebuilt for the runs.
    "table_full": VEW2 / "table/full.tsv",
    "table_full_log": VEW2 / "table/full.log",
    "table_shipped": VEW2 / "table/shipped6000.tsv",
    "table_tight": VEW2 / "table/tight2000.tsv",
    "table_shipped_tight_log": VEW2 / "table/shipped_tight.log",  # block 0: shipped 6000, block 1: 1e-10 2000
    # The implementer's table runs (run_tables.sh), pre-merge builds: final_legacy compiled at 03:56 UTC
    # from the agent/ew2 working tree between 829787d (03:23) and ea8f646 (04:13), with uncommitted
    # changes; tight_legacy compiled at 04:25 (after ea8f646, before e223ede at 04:31); shipped_random
    # reused that build. Per-row deviations are identical to the 918a020 runs (asserted below).
    "premerge_full": EW2 / "table/final_legacy.tsv",
    "premerge_full_log": EW2 / "table/final_legacy.log",
    "premerge_tight": EW2 / "table/tight_legacy.tsv",
    "premerge_tight_log": EW2 / "table/tight_legacy.log",
    "premerge_shipped": EW2 / "table/shipped_random.tsv",
    "premerge_shipped_log": EW2 / "table/shipped_random.log",
    "table_superseded_log": EW2 / "table/full_legacy.log",
    "worst_rows_log": EW2 / "table/worst_rows.log",
    # EW2 benchmarks (ew_engine_bench, run_bench.sh), 05:06-05:36 UTC, after 918a020 (04:48)
    "bench_t1": EW2 / "bench/threads1.json",
    "bench_t1_log": EW2 / "bench/threads1.log",
    "bench_threads": EW2 / "bench/threads.json",
    "bench_threads_log": EW2 / "bench/threads.log",
    "bench_tol6": EW2 / "bench/tol6.json",
    "bench_tol8": EW2 / "bench/tol8.json",
    "bench_tol10": EW2 / "bench/tol10.json",
    "bench_tol_log": EW2 / "bench/tolerances.log",
    "bench_shipped": EW2 / "bench/shipped.json",
    "bench_shipped_log": EW2 / "bench/shipped.log",
    "cost_study": EW2 / "bench/cost_study.summary",
    # 03:34-03:46 UTC, uncommitted working tree between 829787d and ea8f646 (see RUNS below)
    "calibration_log": EW2 / "calibration/cal300b.log",
    "calibration_log_previous": EW2 / "calibration/cal300.log",
    "root6_log": EW2 / "oracle/compare_shipped.log",
    # Independent EW2 verification runs (918a020)
    "v_table_tu": VEW2 / "table/tu3000.tsv",
    "v_table_tu_log": VEW2 / "table/tu3000.log",
    "v_soft_log": VEW2 / "table/soft_1e-12.log",
    "v_soft_tsv": VEW2 / "table/soft_1e-12.tsv",
    "v_snapcheck": VEW2 / "probe_snapcheck2.log",
    "v_oracle": VEW2 / "probe_oracle_legacy.log",
    "v_round1": VEW2 / "round1_points.log",
    "v_engine": VEW2 / "ew_engine_nocapture.log",
    "v_cal100": VEW2 / "cal100.log",
    # Old-code baseline (committed in benchmarks/, copied from SCRATCHPAD/work/baseline/runs)
    "ref_summary": REPO / "benchmarks/reference/summary.json",
    "ref_mc200": REPO / "benchmarks/reference/mc200.json",
    "ref_startup": REPO / "benchmarks/reference/kernel_startup.json",
    "points_mc200": REPO / "benchmarks/points/mc200.json",
    "old_table": S / "old_impl/higgsew_zip/aschweitzer-higgsew-b117233073e7/Results/cross_sections/"
    "MadFKS/sampling_points/processed_v3_fm_grid_30k.dat",
    # Core, HEFT and top loop
    "core_tests": S / "work/core/alltests3.log",
    # perf1: compiled 03:32 UTC from the agent/core2 working tree, before c7aae52 (03:40)
    "core2_perf": S / "work/core2/perf1.log",
    # the CORE2 verifier's two runs of the same test at c7aae52, clean tree (04:14 UTC)
    "core2_perf_verifier": S / "work/verify-core2/perf.log",
    "core2_stab": S / "work/core2/stabfull.log",
    "core2_all3": S / "work/core2/all3.log",
    "toploop_integ": S / "work/toploop/integ.log",
    "toploop_vorc": S / "work/verify-toploop/v2/compare_oracle.txt",
    # Banks
    "shipped_planar": REPO / "data/cache/planar.pphj",
    "shipped_nonplanar": REPO / "data/cache/nonplanar.pphj",
    "shipped_manifest": REPO / "data/cache/MANIFEST.json",
    "legacy_planar": S / "work/cache/legacy_planar.pphj",
    "legacy_nonplanar": S / "work/cache/legacy_nonplanar.pphj",
    "legacy_manifest": REPO / "data/cache/LEGACY_MANIFEST.json",
    "integral_systems": REPO / "data/gg_hg/integral-systems.json",
    "cargo_lock": REPO / "Cargo.lock",
    "meminfo": Path("/proc/meminfo"),
    "cpuinfo": Path("/proc/cpuinfo"),
}

MH = 125.09

# ---------------------------------------------------------------------------------------------
# Numbers found only as text in reports (file:line). Kept to the minimum.
# ---------------------------------------------------------------------------------------------
R = "$PP_HJ_WORKSPACE/SCRATCHPAD/work/integration/reports"
RF4 = "$PP_HJ_WORKSPACE/SCRATCHPAD/work/rustflow4/reviews"
OLDC = "benchmarks/old_code"
TRANSCRIBED = {
    "verify_ew2_keeptu_unsnapped_max": {"value": 1.6e-7, "source": f"{R}/verify_ew2.md:21"},
    "verify_ew2_keepst_unsnapped_max": {"value": 1.4e-1, "source": f"{R}/verify_ew2.md:20"},
    "verify_ew2_keepst_u_shift_gev2": {"value": 2.3e-3, "source": f"{R}/verify_ew2.md:20"},
    "verify_ew2_seeds_hard_points": {"value": 17, "source": f"{R}/verify_ew2.md:17"},
    "verify_ew2_seeds_max_dev": {"value": 1.6e-16, "source": f"{R}/verify_ew2.md:17"},
    "verify_ew2_seeds_max_ratio": {"value": 0.13, "source": f"{R}/verify_ew2.md:17"},
    "verify_ew2_budget_wall_max_s": {"value": 662, "source": f"{R}/verify_ew2.md:128"},
    "verify_ew2_budget_wall_min_s": {"value": 557, "source": f"{R}/verify_ew2.md:128"},
    "toploop_new_us": {"value": 218, "source": f"{R}/impl_core2.md:180"},
    "params_first_ms_lo": {"value": 93, "source": f"{R}/impl_core.md:286"},
    "params_first_ms_hi": {"value": 205, "source": f"{R}/impl_core.md:286"},
    "toploop_old44_note": {"value": 44, "source": f"{R}/impl_toploop.md:81"},
    "toploop_mpfr_points": {"value": 29175, "source": f"{R}/impl_toploop.md:140"},
    "coverage_soft_fail_s_lo": {"value": 0.3, "source": f"{R}/verify_ew2.md:123"},
    "coverage_soft_fail_s_hi": {"value": 9.4, "source": f"{R}/verify_ew2.md:123"},
    "coverage_t_fail_s_lo": {"value": 11, "source": f"{R}/verify_ew2.md:123,228"},
    "coverage_t_fail_s_hi": {"value": 15, "source": f"{R}/verify_ew2.md:123,228"},
    "root6_surface_fail_s_lo": {"value": 72, "source": f"{R}/verify_ew2.md:27,123,168"},
    "root6_surface_fail_s_hi": {"value": 79, "source": f"{R}/verify_ew2.md:27,123,168"},
    "root6_surface_legacy_s": {"value": 1.25, "source": f"{R}/verify_ew2.md:123"},
    "escalation_budget_s": {"value": 120, "source": f"{R}/impl_ew2.md:125"},
    "projection_coefficients": {"value": 2470, "source": f"{R}/impl_ew2.md:11"},
    "toploop_coefficients": {"value": 50, "source": f"{R}/impl_toploop.md:4"},
    "transports_per_boson": {"value": 7, "source": f"{R}/impl_ew.md:2"},
    "interference_cosine_min": {"value": 0.9, "source": f"{R}/impl_ew2.md:354"},
    "kclass_cal_points_verifier": {"value": 200, "source": f"{R}/verify_ew2.md:78"},
    "review_dyson_bound": {"value": 61.0, "source": f"{RF4}/pr34-gemini.md:6"},
    "review_true_growth": {"value": 75.67, "source": f"{RF4}/pr34-gemini.md:6"},
    "review_componentwise": {"value": 111.0, "source": f"{RF4}/pr34-gemini.md:6"},
    "old_run_to_run_p10": {"value": 0.84, "source": f"{OLDC}/README.md:403"},
    "old_run_to_run_p90": {"value": 1.14, "source": f"{OLDC}/README.md:403"},
    "old_fresh_install_extra_wall_lo_s": {"value": 5, "source": f"{OLDC}/README.md:225-226"},
    "old_fresh_install_extra_wall_hi_s": {"value": 6, "source": f"{OLDC}/README.md:225-226"},
    "old_snap_tolerance": {"value": 1e-4, "source": f"{OLDC}/README.md:245"},
    "old_kernel_rss_gb_lo": {"value": 2, "source": f"{OLDC}/README.md:374-375"},
    "old_kernel_rss_gb_hi": {"value": 4, "source": f"{OLDC}/README.md:374-375"},
}

# ---------------------------------------------------------------------------------------------
# The runs behind the numbers and the code each was built from. Times (UTC, 2026-11-28) are read
# from the logs: the first and last `uptime` line, or else the log's modification time minus the
# test's "finished in" duration. The code statements come from the branch reflogs and commit times
# (`git reflog --date=iso agent/ew2`, `agent/core2`), the cargo lines of the logs ("Compiling" =
# rebuilt for the run) and the verification reports; see SOURCES.md.
# ---------------------------------------------------------------------------------------------
RUNS = [
    {"id": "full", "logs": ["table_full_log"],
     "run": "EW, all 29,175 rows, full-grid banks, 12 threads (verifier)",
     "used": "headline EW CPU, wall clock and memory; every engine-CPU table and figure; validation",
     "code": "agent/ew2 at 918a020, clean tree: the EW engine merged in 8a2eea1"},
    {"id": "shipped_tight", "logs": ["table_shipped_tight_log"],
     "run": "EW, 6000 random rows with the shipped bank; 2000 random rows at tolerance 10⁻¹⁰, 14 threads (verifier)",
     "used": "shipped-bank CPU and memory; tolerance 10⁻¹⁰ on the table; validation",
     "code": "918a020, as above"},
    {"id": "verifier_other", "logs": ["v_soft_log", "v_cal100", "v_table_tu_log"],
     "run": "EW, 18 hardest soft rows at 10⁻¹²; 100-row calibration; rows 0–2999 with KeepTU (verifier)",
     "used": "Sections 3.3–3.5",
     "code": "918a020, as above"},
    {"id": "premerge_full", "logs": ["premerge_full_log"],
     "run": "EW, all 29,175 rows, full-grid banks, 14 threads (implementer, pre-merge run)",
     "used": "conservative pre-merge CPU figure; pre-merge rows of the thread and memory tables",
     "code": "compiled at 03:56 from the agent/ew2 working tree between 829787d (03:23) and ea8f646 (04:13), "
             "with uncommitted changes; without the windowed source search (ea8f646) and the per-point task "
             "scheduling (e223ede, 04:31)"},
    {"id": "premerge_tight_shipped", "logs": ["premerge_tight_log", "premerge_shipped_log"],
     "run": "EW, the same 2000 rows at 10⁻¹⁰ and 6000 shipped-bank rows, 14 threads (implementer)",
     "used": "pre-merge comparison only",
     "code": "compiled at 04:25 from the working tree after ea8f646, before e223ede (04:31); "
             "the shipped run reused this build"},
    {"id": "bench", "logs": ["bench_t1_log", "bench_threads_log", "bench_tol_log", "bench_shipped_log"],
     "run": "EW engine benchmark (ew_engine_bench): 400 rows on 1, 4, 16 threads; 1500 rows at three tolerances "
            "and with the shipped bank",
     "used": "thread scaling, tolerance cost, one-thread wall over CPU",
     "code": "after 918a020 (04:48); the build time is not logged; the verifier reproduced the 1- and 16-thread "
             "figures at 918a020 within 3 %"},
    {"id": "worst", "logs": ["worst_rows_log"],
     "run": "EW worst-row check against a 24-digit reference",
     "used": "Section 3.3",
     "code": "after 918a020, not rebuilt for the run"},
    {"id": "root6", "logs": ["root6_log"],
     "run": "EW, nine new points in the root-6 chamber against 18 old-code runs",
     "used": "Section 3.3",
     "code": "working tree after ea8f646, before 918a020; not rebuilt for the run"},
    {"id": "cal", "logs": ["calibration_log"],
     "run": "EW error-estimate calibration, 300 rows × 2 bosons (cal300b)",
     "used": "Section 3.5",
     "code": "uncommitted working tree between 829787d and ea8f646, which committed the 22/20-digit reference "
             "fallback; this log already reports 0 reference failures (the run just before it, cal300, "
             "skipped 83 of 600 points)"},
    {"id": "perf1", "logs": ["core2_perf"],
     "run": "HEFT + top loop through the matrix-element layer, 29,175 points (perf1)",
     "used": "top-loop CPU per point",
     "code": "compiled at 03:32 from the agent/core2 working tree after 32332df (03:17), before c7aae52 (03:40, "
             "terms evaluated once, only re-requested points re-evaluated)"},
    {"id": "perf_verifier", "logs": ["core2_perf_verifier"],
     "run": "the same test, run twice by the CORE2 verifier",
     "used": "top-loop CPU at c7aae52 (comparison)",
     "code": "agent/core2 at c7aae52, clean tree (the top loop merged before 8a2eea1)"},
    {"id": "stab", "logs": ["core2_stab"],
     "run": "top loop over the 29,175 points against 512-bit MPFR (stabfull)",
     "used": "top-loop accuracy, rescue rates and wall time per point",
     "code": "compiled at 03:41 from the agent/core2 working tree, right after c7aae52 (03:40:50)"},
]


# ---------------------------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------------------------
def q_nearest(sorted_values, q):
    """Quantile with the convention of tests/ew_table.rs: sorted[round((n - 1) q)]."""
    if not sorted_values:
        return float("nan")
    return sorted_values[int(round((len(sorted_values) - 1) * q))]


def describe(values):
    v = sorted(x for x in values if math.isfinite(x))
    return {
        "n": len(v),
        "median": q_nearest(v, 0.5),
        "mean": sum(v) / len(v),
        "p10": q_nearest(v, 0.1),
        "p90": q_nearest(v, 0.9),
        "p99": q_nearest(v, 0.99),
        "max": v[-1],
        "min": v[0],
    }


def read_tsv(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def text(path):
    return Path(path).read_text()


def num(pattern, string, cast=float, group=1, flags=0):
    m = re.search(pattern, string, flags)
    if not m:
        raise ValueError(f"pattern not found: {pattern}")
    return cast(m.group(group))


UPTIME = re.compile(r"^\s*(\d\d:\d\d:\d\d) up .*load average: ([0-9.]+), ([0-9.]+), ([0-9.]+)$", re.M)


def log_blocks(t):
    """Split a log of several cargo runs (run_tables.sh style: uptime, cargo, uptime, ...) into
    one text per run, each from the uptime line before its "Finished" line to the one after it."""
    lines = t.splitlines()
    ups = [i for i, line in enumerate(lines) if UPTIME.match(line)]
    fins = [i for i, line in enumerate(lines) if "Finished `release`" in line]
    if not fins:
        return [t]
    blocks = []
    for f in fins:
        start = max([u for u in ups if u < f], default=0)
        end = min([u for u in ups if u > f], default=len(lines) - 1)
        blocks.append("\n".join(lines[start:end + 1]))
    return blocks


def run_window(path):
    """(start, end) as HH:MM UTC: first and last uptime line, or the modification time minus the
    duration cargo test reports ("finished in N s")."""
    t = text(path)
    times = UPTIME.findall(t)
    if times:
        return times[0][0][:5], times[-1][0][:5]
    import datetime
    end = datetime.datetime.fromtimestamp(Path(path).stat().st_mtime, datetime.timezone.utc)
    dur = max(float(x) for x in re.findall(r"finished in ([0-9.]+)s", t))
    start = end - datetime.timedelta(seconds=dur)
    return start.strftime("%H:%M"), end.strftime("%H:%M")


def parse_table_log(path, block=None):
    """Header and summary lines printed by tests/ew_table.rs (one block of a multi-run log if given)."""
    t = text(path)
    out = {"source": rel(path)}
    if block is not None:
        t = log_blocks(t)[block]
        out["source"] += f" (run {block + 1})"
    m = re.search(r"bank (\w+), (\d+) rows, threads (\d+) \(effective (\d+)\), tolerance ([0-9.e+-]+); "
                  r"load ([0-9.]+) s wall, ([0-9.]+) s CPU", t)
    if m:
        out.update(bank=m.group(1), rows=int(m.group(2)), threads=int(m.group(3)),
                   effective_threads=int(m.group(4)), tolerance=float(m.group(5)),
                   load_wall_s=float(m.group(6)), load_cpu_s=float(m.group(7)))
        for stage in ("systems", "kernels", "projection", "index"):
            mm = re.search(stage + r": StageTime \{ wall: ([0-9.]+)(ms|s|µs)", t)
            if mm:
                scale = {"ms": 1e-3, "s": 1.0, "µs": 1e-6}[mm.group(2)]
                out[f"{stage}_wall_s"] = float(mm.group(1)) * scale
    m = re.search(r"evaluated (\d+) rows in ([0-9.]+) s wall, ([0-9.]+) s process CPU \(([0-9.]+) CPU-s and "
                  r"([0-9.]+) wall-s per row\); peak memory (\d+) MB", t)
    out.update(rows=int(m.group(1)), wall_s=float(m.group(2)), process_cpu_s=float(m.group(3)),
               cpu_per_row=float(m.group(4)), wall_per_row=float(m.group(5)), peak_mb=int(m.group(6)))
    out["peak_mib"] = out["peak_mb"] * MIB_PER_MB  # the log prints VmHWM / 1e6
    out["cores_busy"] = out["process_cpu_s"] / out["wall_s"]
    m = re.search(r"engine CPU per row \(W\+Z\): median ([0-9.]+), mean ([0-9.]+), 90% ([0-9.]+), "
                  r"99% ([0-9.]+), max ([0-9.]+)", t)
    out["engine_cpu"] = dict(zip(("median", "mean", "p90", "p99", "max"), map(float, m.groups())))
    m = re.search(r"\|ME/ME_old - 1\|: median ([0-9.e+-]+), 90% ([0-9.e+-]+), 99% ([0-9.e+-]+), "
                  r"max ([0-9.e+-]+); rungs \{([^}]*)\}; unmet (\d+)", t)
    out["deviation"] = dict(zip(("median", "p90", "p99", "max"), map(float, m.groups()[:4])))
    out["rungs"] = {k.strip(): int(v) for k, v in (p.split(":") for p in m.group(5).split(","))}
    out["unmet"] = int(m.group(6))
    loads = re.findall(r"load average: ([0-9.]+), ([0-9.]+), ([0-9.]+)", t)
    if loads:
        one_minute = [float(a) for a, _, _ in loads]
        out["load_1min_range"] = [min(one_minute), max(one_minute)]
    return out


def parse_bench_blocks(path):
    """Blocks printed by examples/ew_engine_bench.rs."""
    t = text(path)
    blocks = []
    for chunk in re.split(r"\n(?=bank )", t):
        if not chunk.startswith("bank ") and "\nbank " not in chunk[:1]:
            if not chunk.lstrip().startswith("bank"):
                # the first chunk may start with an uptime line
                idx = chunk.find("bank ")
                if idx < 0:
                    continue
                chunk = chunk[idx:]
        b = {}
        m = re.search(r"bank (\w+), tolerance ([0-9.e+-]+), threads (\d+) \(effective (\d+)\): (\d+) points", chunk)
        if not m:
            continue
        b.update(bank=m.group(1), tolerance=float(m.group(2)), threads=int(m.group(3)), points=int(m.group(5)))
        m = re.search(r"batch ([0-9.]+) s wall, ([0-9.]+) s process CPU: ([0-9.]+) wall-s and ([0-9.]+) core-s per point", chunk)
        b.update(wall_s=float(m.group(1)), process_cpu_s=float(m.group(2)),
                 wall_per_point=float(m.group(3)), core_s_per_point=float(m.group(4)))
        b["cores_busy"] = b["process_cpu_s"] / b["wall_s"]
        m = re.search(r"engine CPU per point: median ([0-9.]+), mean ([0-9.]+), 90% ([0-9.]+), 99% ([0-9.]+), max ([0-9.]+)", chunk)
        b["engine_cpu"] = dict(zip(("median", "mean", "p90", "p99", "max"), map(float, m.groups())))
        m = re.search(r"stages per point \(CPU s\): selection ([0-9.e+-]+), conversion ([0-9.e+-]+), "
                      r"transport ([0-9.e+-]+), projection ([0-9.e+-]+), assembly ([0-9.e+-]+)", chunk)
        b["stages"] = dict(zip(("selection", "conversion", "transport", "projection", "assembly"),
                               map(float, m.groups())))
        m = re.search(r"escalated estimates (\d+) of (\d+)", chunk)
        b["escalated"], b["estimates"] = int(m.group(1)), int(m.group(2))
        b["peak_mb"] = num(r"peak memory (\d+) MB", chunk, int)
        m = re.search(r"resident memory: (\d+) MB before the batch, (\d+) MB after it", chunk)
        if m:
            # ew_engine_bench prints VmRSS in kB / 1024, i.e. MiB (labelled "MB")
            b["rss_before_mib"], b["rss_after_mib"] = int(m.group(1)), int(m.group(2))
        for stage in ("systems", "kernels", "projection", "index"):
            m = re.search(stage + r": StageTime \{ wall: ([0-9.]+)(ms|s|µs)", chunk)
            if m:
                b[f"{stage}_wall_s"] = float(m.group(1)) * {"ms": 1e-3, "s": 1.0, "µs": 1e-6}[m.group(2)]
        if "projection_wall_s" in b:
            b["projection_build_s"] = b["projection_wall_s"]
        b["load_wall_s"] = num(r"load ([0-9.]+) s wall", chunk)
        blocks.append(b)
    loads = re.findall(r"load average: ([0-9.]+),", t)
    return blocks, [float(x) for x in loads]


def select_random(n, seed, count=29175):
    """Rows chosen by `random:N:SEED` in tests/ew_table.rs and examples/ew_engine_bench.rs."""
    state, chosen = seed, set()
    while len(chosen) < min(n, count):
        state = (state * 6364136223846793005 + 1442695040888963407) % 2 ** 64
        chosen.add((state >> 33) % count)
    return sorted(chosen)


def tsv_stats(rows):
    dev = [float(r["deviation"]) for r in rows]
    cpu = [float(r["cpu_w"]) + float(r["cpu_z"]) for r in rows]
    return dev, cpu


# ---------------------------------------------------------------------------------------------
# Old table: strata of every row (same code as benchmarks/old_code/make_points.py)
# ---------------------------------------------------------------------------------------------
def bridge_invariants(p):
    a, b, g = p[0], p[1], p[3]
    s = ((a[0] + b[0]) * (a[0] + b[0]) - (a[1] + b[1]) * (a[1] + b[1])
         - (a[2] + b[2]) * (a[2] + b[2]) - (a[3] + b[3]) * (a[3] + b[3]))
    t = ((a[0] - g[0]) * (a[0] - g[0]) - (a[1] - g[1]) * (a[1] - g[1])
         - (a[2] - g[2]) * (a[2] - g[2]) - (a[3] - g[3]) * (a[3] - g[3]))
    return s, t


def stratum_of(s, t):
    sqrt_s = math.sqrt(s)
    eg = (s - MH * MH) / (2.0 * sqrt_s)
    u = MH * MH - s - t
    if sqrt_s >= 2000.0:
        return "multi_tev"
    if sqrt_s >= 1000.0:
        return "tev"
    if eg < 0.1:
        return "threshold_deep"
    if eg < 2.0:
        return "threshold"
    if min(-t, -u) / (s - MH * MH) < 1e-3:
        return "collinear"
    return "bulk"


def table_strata():
    strata = []
    with open(SRC["old_table"]) as handle:
        declared = int(handle.readline())
        for line in handle:
            if not line.strip():
                continue
            x = [float(v) for v in line.split()]
            p = [x[0:4], x[4:8], x[8:12], x[12:16]]
            s, t = bridge_invariants(p)
            strata.append(stratum_of(s, t))
    assert len(strata) == declared == 29175
    return strata


# ---------------------------------------------------------------------------------------------
def main():
    DATA.mkdir(parents=True, exist_ok=True)
    N = {"provenance": {k: rel(v) for k, v in SRC.items()},
         "transcribed": {k: v for k, v in TRANSCRIBED.items()}}

    # ----------------------------------------------------------------- runs and their code
    N["runs"] = []
    for r_ in RUNS:
        windows = [run_window(SRC[k]) for k in r_["logs"]]
        N["runs"].append({**{k: v for k, v in r_.items() if k != "logs"},
                          "logs": [rel(SRC[k]) for k in r_["logs"]],
                          "start": min(w[0] for w in windows), "end": max(w[1] for w in windows)})

    # ----------------------------------------------------------------- EW table runs
    full_rows = read_tsv(SRC["table_full"])
    full_log = parse_table_log(SRC["table_full_log"])
    dev, cpu = tsv_stats(full_rows)
    d = describe(dev)
    c = describe(cpu)
    # cross-check the TSV against the log of the same run
    assert abs(d["median"] - full_log["deviation"]["median"]) <= 0.01 * full_log["deviation"]["median"]
    assert abs(d["max"] - full_log["deviation"]["max"]) <= 0.01 * full_log["deviation"]["max"]
    assert abs(c["median"] - full_log["engine_cpu"]["median"]) < 1e-3
    # the pre-merge run of the same rows: identical per-row deviations, different CPU
    pm_rows = read_tsv(SRC["premerge_full"])
    pm_log = parse_table_log(SRC["premerge_full_log"])
    assert [r["row"] for r in pm_rows] == [r["row"] for r in full_rows]
    assert all(a["deviation"] == b["deviation"] for a, b in zip(pm_rows, full_rows))
    _, pm_cpu = tsv_stats(pm_rows)
    assert abs(describe(pm_cpu)["median"] - pm_log["engine_cpu"]["median"]) < 1e-3
    # Chunk model of the pre-merge scheduling (EwEngine::evaluate before e223ede: batches cut into
    # chunks of 8 points per thread, the next chunk starting when the slowest point of the previous
    # one is done; MatrixElement asks the W and the Z provider one after the other): each chunk
    # lasts at least max(slowest row's engine CPU, the chunk's engine CPU / threads).
    pm_threads = pm_log["threads"]
    chunk = max(8 * pm_threads, 16)
    by_row_pm = sorted(pm_rows, key=lambda r: int(r["row"]))
    chunk_wall = 0.0
    for col in ("cpu_w", "cpu_z"):
        for i in range(0, len(by_row_pm), chunk):
            ch = [float(r[col]) for r in by_row_pm[i:i + chunk]]
            chunk_wall += max(max(ch), sum(ch) / pm_threads)
    N["ew_table_full_premerge"] = {
        "log": pm_log, "engine_cpu": describe(pm_cpu), "engine_cpu_sum_s": sum(pm_cpu),
        "process_over_engine": pm_log["process_cpu_s"] / sum(pm_cpu),
        "deviations_identical": True,
        "chunk_rows": chunk, "chunk_model_wall_s": chunk_wall, "balanced_wall_s": sum(pm_cpu) / pm_threads,
        "rows_over_10s": sum(1 for x in pm_cpu if x > 10.0),
    }
    n = len(full_rows)
    esc_rows = sum(1 for r in full_rows if int(r["escalations"]) > 0)
    proj2 = sum(1 for r in full_rows if r["projections"] == "2")
    proj34 = sum(1 for r in full_rows if r["projections"] in ("3", "4"))
    proj5 = sum(1 for r in full_rows if int(r["projections"]) >= 5)
    mpfr_rows = sum(1 for r in full_rows if int(r["bits_max"]) > 106)
    kesc_rows = sum(1 for r in full_rows if "KernelEscalated" in (r["rung_w"], r["rung_z"]))
    kesc_est = sum((r["rung_w"] == "KernelEscalated") + (r["rung_z"] == "KernelEscalated") for r in full_rows)
    unmet_rows = [r for r in full_rows if r["met"] != "1"]
    above = {f"{k:g}": sum(1 for x in dev if x > k) for k in (1e-5, 1e-6, 1e-8, 1e-10, 1e-12, 1e-14)}
    zeros = sum(1 for x in dev if x == 0.0)
    worst = sorted(full_rows, key=lambda r: -float(r["deviation"]))[:12]
    cpu_sorted = sorted(cpu)
    top300 = sum(cpu_sorted[-300:]) / sum(cpu_sorted)
    N["ew_table_full"] = {
        "log": full_log,
        "deviation": d, "engine_cpu": c,
        "engine_cpu_sum_s": sum(cpu),
        "process_over_engine": full_log["process_cpu_s"] / sum(cpu),
        "rows": n, "zeros": zeros, "above": above,
        "escalated_rows": esc_rows, "escalated_frac": esc_rows / n,
        "projections2_rows": proj2, "projections34_rows": proj34, "projections5plus_rows": proj5,
        "mpfr_transport_rows": mpfr_rows, "kernel_escalated_rows": kesc_rows,
        "kernel_escalated_estimates": kesc_est, "estimates": 2 * n,
        "unmet_rows": [{"row": int(r["row"]), "deviation": float(r["deviation"]), "err_w": float(r["err_w"]),
                        "err_z": float(r["err_z"]), "s": float(r["s"]), "u": float(r["u"])} for r in unmet_rows],
        "above_1e-10_soft": sum(1 for r in full_rows if float(r["deviation"]) > 1e-10
                                and (float(r["s"]) - MH * MH) / float(r["s"]) < 1e-2),
        "above_1e-10_small_tu": sum(1 for r in full_rows if float(r["deviation"]) > 1e-10
                                    and min(abs(float(r["t"])), abs(float(r["u"]))) / float(r["s"]) < 1e-3),
        "rows_over_1s": sum(1 for x in cpu if x > 1.0), "rows_over_10s": sum(1 for x in cpu if x > 10.0),
        "top300_cpu_share": top300,
        # the expensive tail: rows above 1.2 s engine CPU (the largest row of the 400-row bench sample is 1.13 s)
        "tail_threshold_s": 1.2,
        "tail_rows": sum(1 for x in cpu if x > 1.2),
        "tail_cpu_share": sum(x for x in cpu if x > 1.2) / sum(cpu),
        "mean_without_tail": sum(x for x in cpu if x <= 1.2) / sum(1 for x in cpu if x <= 1.2),
        "rows_over_3s": sum(1 for x in cpu if x > 3.0),
        "over_3s_not_soft": [{"row": int(r["row"]), "cpu": float(r["cpu_w"]) + float(r["cpu_z"]),
                              "softness": (float(r["s"]) - MH * MH) / float(r["s"]),
                              "min_tu_over_s": min(abs(float(r["t"])), abs(float(r["u"]))) / float(r["s"])}
                             for r in full_rows if float(r["cpu_w"]) + float(r["cpu_z"]) > 3.0
                             and (float(r["s"]) - MH * MH) / float(r["s"]) >= 1e-4],
        "worst": [{"row": int(r["row"]), "deviation": float(r["deviation"]), "err_w": float(r["err_w"]),
                   "err_z": float(r["err_z"]), "s": float(r["s"]), "t": float(r["t"]), "u": float(r["u"])}
                  for r in worst],
    }

    # softness bins of the full table
    soft_bins = [(1e-1, 1.0), (1e-2, 1e-1), (1e-3, 1e-2), (1e-4, 1e-3), (1e-5, 1e-4), (1e-6, 1e-5), (0.0, 1e-6)]
    soft_rows = []
    for lo, hi in soft_bins:
        sel = [r for r in full_rows
               if lo < (float(r["s"]) - MH * MH) / float(r["s"]) <= hi]
        if not sel:
            continue
        dv, cp = tsv_stats(sel)
        dd, cc = describe(dv), describe(cp)
        soft_rows.append({"lo": lo, "hi": hi, "n": len(sel), "cpu_median": cc["median"], "cpu_mean": cc["mean"],
                          "cpu_max": cc["max"], "dev_median": dd["median"], "dev_p99": dd["p99"],
                          "dev_max": dd["max"],
                          "escalated": sum(1 for r in sel if int(r["escalations"]) > 0)})
    with open(DATA / "softness.csv", "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=list(soft_rows[0].keys()))
        w.writeheader()
        w.writerows(soft_rows)
    N["softness"] = soft_rows

    # tight and shipped runs
    tight_rows = read_tsv(SRC["table_tight"])
    tight_log = parse_table_log(SRC["table_shipped_tight_log"], block=1)
    assert tight_log["bank"] == "legacy" and tight_log["tolerance"] == 1e-10 and tight_log["rows"] == 2000
    tdev, tcpu = tsv_stats(tight_rows)
    N["ew_table_tight"] = {"log": tight_log, "deviation": describe(tdev), "engine_cpu": describe(tcpu),
                           "unmet_rows": [int(r["row"]) for r in tight_rows if r["met"] != "1"],
                           "unmet_s_minus_mh2": [float(r["s"]) - MH * MH for r in tight_rows if r["met"] != "1"]}
    ship_rows = read_tsv(SRC["table_shipped"])
    ship_log = parse_table_log(SRC["table_shipped_tight_log"], block=0)
    assert ship_log["bank"] == "shipped" and ship_log["rows"] == 6000
    sdev, scpu = tsv_stats(ship_rows)
    N["ew_table_shipped"] = {"log": ship_log, "deviation": describe(sdev), "engine_cpu": describe(scpu),
                             "unmet": sum(1 for r in ship_rows if r["met"] != "1")}
    for key, tsv_key, log_key, rows_now in (("ew_table_tight_premerge", "premerge_tight", "premerge_tight_log", tight_rows),
                                            ("ew_table_shipped_premerge", "premerge_shipped", "premerge_shipped_log", ship_rows)):
        rows_pm = read_tsv(SRC[tsv_key])
        assert sorted((r["row"], r["deviation"], r["met"]) for r in rows_pm) == \
            sorted((r["row"], r["deviation"], r["met"]) for r in rows_now), key
        N[key] = {"log": parse_table_log(SRC[log_key]), "deviations_identical": True}
    N["ew_table_superseded"] = parse_table_log_lenient(SRC["table_superseded_log"])
    N["ew_table_superseded"]["peak_gib"] = N["ew_table_superseded"]["peak_mb"] * 1e6 / 2 ** 30

    # verifier runs
    tu_rows = read_tsv(SRC["v_table_tu"])
    tu_log = parse_table_log_lenient(SRC["v_table_tu_log"])
    tudev, tucpu = tsv_stats(tu_rows)
    tu_ids = sorted(int(r["row"]) for r in tu_rows)
    assert tu_ids == list(range(3000))
    st3000 = [float(r["deviation"]) for r in full_rows if int(r["row"]) < 3000]
    N["v_table_tu"] = {"log": tu_log, "deviation": describe(tudev), "rows": len(tu_rows),
                       "above_1e-5": sum(1 for x in tudev if x > 1e-5),
                       "worst_row": int(max(tu_rows, key=lambda r: float(r["deviation"]))["row"]),
                       "keepst_same_rows": describe(st3000),
                       "keepst_same_rows_above_1e-5": sum(1 for x in st3000 if x > 1e-5)}
    snap = text(SRC["v_snapcheck"])
    snaps = re.findall(r"row (\d+) (W legacy|W default|Z): KeepTU vs unsnapped Gram ([0-9.e+-]+); KeepST vs unsnapped "
                       r"Gram ([0-9.e+-]+); estimates ([0-9.e+-]+)[^;]*; unsnapped rung (\w+) cpu ([0-9.]+)s", snap)
    N["v_snapcheck"] = [{"row": int(r), "case": k, "keeptu": float(a), "keepst": float(b), "estimate": float(e),
                         "unsnapped_rung": g, "unsnapped_cpu_s": float(c)}
                        for r, k, a, b, e, g, c in snaps]
    assert len(N["v_snapcheck"]) == 12
    leg = [x for x in N["v_snapcheck"] if x["case"] == "W legacy"]
    z2298 = next(x for x in N["v_snapcheck"] if x["case"] == "Z" and x["row"] == 2298)
    N["snap_summary"] = {
        "rows": sorted({x["row"] for x in leg}),
        "keeptu_legacy_min": min(x["keeptu"] for x in leg), "keeptu_legacy_max": max(x["keeptu"] for x in leg),
        "keepst_legacy_max": max(x["keepst"] for x in leg),
        "keepst_legacy_max_row": max(leg, key=lambda x: x["keepst"])["row"],
        "row1820_default_W": next(x["keeptu"] for x in N["v_snapcheck"] if x["case"] == "W default" and x["row"] == 1820),
        "row1820_default_Z": next(x["keeptu"] for x in N["v_snapcheck"] if x["case"] == "Z" and x["row"] == 1820),
        "row2298_Z_estimate": z2298["estimate"], "row2298_Z_snap": z2298["keeptu"],
    }
    # cost of the unsnapped evaluation against KeepTU (tu3000.tsv, legacy card) at the same rows
    tu_by_row = {int(r["row"]): r for r in tu_rows}
    cheap = [x for x in N["v_snapcheck"] if x["row"] != 1820]
    N["snap_summary"]["unsnapped_cpu_other_rows"] = [min(x["unsnapped_cpu_s"] for x in cheap),
                                                     max(x["unsnapped_cpu_s"] for x in cheap)]
    N["snap_summary"]["keeptu_cpu_other_rows"] = [
        min(min(float(tu_by_row[r]["cpu_w"]), float(tu_by_row[r]["cpu_z"])) for r in {x["row"] for x in cheap}),
        max(max(float(tu_by_row[r]["cpu_w"]), float(tu_by_row[r]["cpu_z"])) for r in {x["row"] for x in cheap})]
    r1820 = {x["case"]: x for x in N["v_snapcheck"] if x["row"] == 1820}
    N["snap_summary"]["row1820_unsnapped_cpu"] = {k: v["unsnapped_cpu_s"] for k, v in r1820.items()}
    N["snap_summary"]["row1820_unsnapped_rung"] = sorted({v["unsnapped_rung"] for v in r1820.values()})
    N["snap_summary"]["row1820_keeptu_cpu"] = {"W": float(tu_by_row[1820]["cpu_w"]), "Z": float(tu_by_row[1820]["cpu_z"])}
    N["snap_summary"]["row1820_keeptu_rung"] = {"W": tu_by_row[1820]["rung_w"], "Z": tu_by_row[1820]["rung_z"]}
    soft = text(SRC["v_soft_log"])
    soft_rows = {int(r["row"]): float(r["deviation"]) for r in read_tsv(SRC["v_soft_tsv"])}
    nine = [13265, 21307, 17360, 8062, 10718, 23961, 27891, 18574, 23930]
    N["v_soft_1e12"] = {"rows": num(r"evaluated (\d+) rows", soft, int),
                        "dev_max": num(r"max ([0-9.e+-]+); rungs", soft),
                        "nine_min": min(soft_rows[r] for r in nine), "nine_max": max(soft_rows[r] for r in nine),
                        "row21226": soft_rows[21226], "row6634": soft_rows[6634]}
    soft_full = {int(r["row"]): r for r in read_tsv(SRC["v_soft_tsv"])}
    N["v_soft_1e12"]["row25222"] = float(soft_full[25222]["deviation"])
    N["v_soft_1e12"]["row25222_err_z"] = float(soft_full[25222]["err_z"])
    N["v_soft_1e12"]["row25222_met"] = soft_full[25222]["met"] == "1"
    # which of the largest deviations of the full run the 24-digit check covered
    worst_ids = [w["row"] for w in N["ew_table_full"]["worst"]]
    checked = [int(x) for x in re.findall(r"^(\d+)\s+\S+\s+\S+\s+[0-9.e+-]+\s+[0-9.e+-]+\s+[0-9.e+-]+, ",
                                         text(SRC["worst_rows_log"]), re.M)]
    ranks = sorted(worst_ids.index(r) + 1 for r in checked)
    skipped = [i + 1 for i, r in enumerate(worst_ids[:max(ranks)]) if r not in checked and i > 0]
    assert ranks == [2, 3, 4, 5, 6, 7, 8, 9, 10, 12] and skipped == [11], (ranks, skipped)
    N["worst_check"] = {"ranks": ranks, "ranks_text": "2–10 and 12", "skipped_rank": skipped[0],
                        "skipped_row": worst_ids[skipped[0] - 1],
                        "skipped_dev": N["ew_table_full"]["worst"][skipped[0] - 1]["deviation"]}
    assert N["worst_check"]["skipped_row"] == 25222
    # |u| of the rows that fail under KeepTU
    bad = [r for r in tu_rows if float(r["deviation"]) > 1e-5]
    N["v_table_tu"]["bad_abs_u_min"] = min(abs(float(r["u"])) for r in bad)
    N["v_table_tu"]["bad_abs_u_max"] = max(abs(float(r["u"])) for r in bad)
    N["v_table_tu"]["bad_abs_t_or_u_min"] = min(min(abs(float(r["u"])), abs(float(r["t"]))) for r in bad)
    N["v_table_tu"]["bad_abs_t_or_u_max"] = max(min(abs(float(r["u"])), abs(float(r["t"]))) for r in bad)

    # deviation histograms
    edges = [x / 4.0 for x in range(-17 * 4, -1 * 4 + 1)]  # log10 from -17 to -1, 0.25 wide
    def hist(values):
        counts = [0] * (len(edges) - 1)
        zero = below = over = 0
        for v in values:
            if v == 0.0:
                zero += 1
                continue
            lv = math.log10(v)
            if lv < edges[0]:
                below += 1
            elif lv >= edges[-1]:
                over += 1
            else:
                counts[min(int((lv - edges[0]) * 4), len(counts) - 1)] += 1
        return zero, below, counts, over
    series = {
        "full_keepst": dev,
        "rows0_2999_keepst": st3000,
        "rows0_2999_keeptu": tudev,
        "shipped6000_keepst": sdev,
        "tight2000_keepst": tdev,
    }
    hists = {k: hist(v) for k, v in series.items()}
    with open(DATA / "ew_deviation_hist.csv", "w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["bin", "log10_lo", "log10_hi"] + list(series))
        w.writerow(["zero", "", ""] + [hists[k][0] for k in series])
        w.writerow(["below", "", edges[0]] + [hists[k][1] for k in series])
        for i in range(len(edges) - 1):
            w.writerow([i, edges[i], edges[i + 1]] + [hists[k][2][i] for k in series])
        w.writerow(["over", edges[-1], ""] + [hists[k][3] for k in series])
    # CPU histogram of the full table (log10 bins, 0.1 wide)
    cedges = [x / 10.0 for x in range(-20, 21)]
    ccounts = [0] * (len(cedges) - 1)
    for v in cpu:
        lv = math.log10(max(v, 1e-9))
        k = int(math.floor((lv - cedges[0]) * 10))
        ccounts[max(0, min(k, len(ccounts) - 1))] += 1
    scounts = [0] * (len(cedges) - 1)
    for v in scpu:
        lv = math.log10(max(v, 1e-9))
        k = int(math.floor((lv - cedges[0]) * 10))
        scounts[max(0, min(k, len(scounts) - 1))] += 1
    with open(DATA / "ew_cpu_hist.csv", "w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["log10_lo", "log10_hi", "full_legacy", "shipped6000"])
        for i in range(len(cedges) - 1):
            w.writerow([cedges[i], cedges[i + 1], ccounts[i], scounts[i]])

    # ----------------------------------------------------------------- benchmarks
    b1, l1 = parse_bench_blocks(SRC["bench_t1_log"])
    bt, lt = parse_bench_blocks(SRC["bench_threads_log"])
    btol, ltol = parse_bench_blocks(SRC["bench_tol_log"])
    bsh, lsh = parse_bench_blocks(SRC["bench_shipped_log"])
    # the JSON lines of the same runs carry the peak memory unrounded (VmHWM / 1e6)
    for js, blks in ((SRC["bench_t1"], b1), (SRC["bench_threads"], bt), (SRC["bench_tol6"], btol[0:1]),
                     (SRC["bench_tol8"], btol[1:2]), (SRC["bench_tol10"], btol[2:3]), (SRC["bench_shipped"], bsh)):
        lines = [json.loads(x) for x in text(js).splitlines() if x.strip()]
        assert len(lines) == len(blks), js
        for j, blk in zip(lines, blks):
            assert abs(j["wall"] - blk["wall_s"]) < 0.01, (js, j["wall"], blk["wall_s"])
            assert j["threads"] == blk["threads"] and j["points"] == blk["points"]
            assert abs(j["peak_mb"] - blk["peak_mb"]) <= 0.5
            blk["peak_mib"] = j["peak_mb"] * MIB_PER_MB
    # threads=16,4 ran in one process (run_bench.sh): VmHWM of the 4-thread batch is the process peak,
    # i.e. that of the preceding 16-thread batch; no separate 4-thread peak exists.
    assert bt[0]["threads"] == 16 and bt[1]["threads"] == 4 and bt[1]["peak_mb"] == bt[0]["peak_mb"]
    bt[1]["peak_is_process_peak_after_16_threads"] = True
    N["bench"] = {
        "t1": b1[0], "t16": bt[0], "t4": bt[1],
        "tol6": btol[0], "tol8": btol[1], "tol10": btol[2],
        "shipped1500": bsh[0],
        "load_1min": {"t1": l1, "threads": lt, "tol": ltol, "shipped": lsh},
    }
    N["bench"]["t1_wall_over_cpu"] = b1[0]["wall_s"] / b1[0]["process_cpu_s"]
    # The random bench samples, located in the full-table run (same rows, engine CPU of that run)
    def sample_in_full(n, seed):
        ids = select_random(n, seed)
        c_ = [float(by_row_full[i]["cpu_w"]) + float(by_row_full[i]["cpu_z"]) for i in ids]
        return {"n": n, "seed": seed, "engine_mean_in_full_run": sum(c_) / len(c_), "engine_max_in_full_run": max(c_),
                "tail_rows": sum(1 for x in c_ if x > 1.2)}
    by_row_full = {int(r["row"]): r for r in full_rows}
    assert [int(r["row"]) for r in ship_rows] == select_random(6000, 23)
    assert sorted(int(r["row"]) for r in tight_rows) == select_random(2000, 17)
    N["bench_samples"] = {"t1_400": sample_in_full(400, 21), "tol6_1500": sample_in_full(1500, 41),
                          "shipped_6000": sample_in_full(6000, 23),
                          "full_engine_mean": sum(cpu) / len(cpu)}
    N["bench_samples"]["t1_400"]["process_cpu_below_full"] = 1 - b1[0]["core_s_per_point"] / full_log["cpu_per_row"]
    N["bench"]["speedup_4"] = b1[0]["wall_s"] / bt[1]["wall_s"]
    N["bench"]["speedup_16"] = b1[0]["wall_s"] / bt[0]["wall_s"]
    N["bench"]["tol8_over_tol6"] = btol[1]["process_cpu_s"] / btol[0]["process_cpu_s"]
    N["bench"]["tol10_over_tol6"] = btol[2]["process_cpu_s"] / btol[0]["process_cpu_s"]
    N["ew_table_tight"]["over_full"] = tight_log["cpu_per_row"] / full_log["cpu_per_row"]
    N["ew_table_tight_premerge"]["over_full"] = (N["ew_table_tight_premerge"]["log"]["cpu_per_row"]
                                                 / pm_log["cpu_per_row"])
    cs = text(SRC["cost_study"])
    N["cost_study"] = {
        "transports": num(r"(\d+) transports", cs, int),
        "planar_ms_per_step": num(r"Planar:.*?([0-9.]+) ms/step", cs),
        "nonplanar_ms_per_step": num(r"Nonplanar:.*?([0-9.]+) ms/step", cs),
        "best_ranked_fastest_frac": num(r"\((\d+)%\)", cs) / 100.0,
    }

    # ----------------------------------------------------------------- calibration, oracles
    cal = text(SRC["calibration_log"])
    blocks = re.findall(r"tolerance (1e-\d+): (\d+) points.*?true error: median ([0-9.e+-]+), 90% ([0-9.e+-]+), "
                        r"max ([0-9.e+-]+); estimate:.*?true / estimate: median ([0-9.e+-]+), 90% ([0-9.e+-]+), "
                        r"99% ([0-9.e+-]+), max ([0-9.e+-]+)", cal, re.S)
    N["calibration"] = [{"tolerance": float(b[0]), "points": int(b[1]), "true_median": float(b[2]),
                         "true_max": float(b[4]), "ratio_median": float(b[5]), "ratio_p99": float(b[7]),
                         "ratio_max": float(b[8])} for b in blocks]
    N["calibration_reference_failed"] = num(r"reference failed at (\d+) of (\d+)", cal, int)
    # the run just before cal300b (cal300) printed no failure count and skipped points instead
    N["calibration_previous_skipped"] = num(r"tolerance 1e-6: \d+ points \((\d+) skipped",
                                            text(SRC["calibration_log_previous"]), int)
    c100 = text(SRC["v_cal100"])
    N["v_calibration"] = re.findall(r"true / estimate: median ([0-9.e+-]+), 90% ([0-9.e+-]+), 99% ([0-9.e+-]+), "
                                    r"max ([0-9.e+-]+)", c100)
    r6 = text(SRC["root6_log"])
    r6pts = re.findall(r"s=([0-9.e+-]+) t=([0-9.e+-]+) (W|Z): max \|value/old - 1\| = ([0-9.e+-]+); "
                       r"estimate ([0-9.e+-]+); ([0-9.]+) CPU-s", r6)
    r6vals = [{"s": float(a), "t": float(b), "boson": c, "max_component": float(dv), "cpu_s": float(cp)}
              for a, b, c, dv, _, cp in r6pts]
    regular = [v for v in r6vals if not ((v["s"] == 1.6e4) or (v["s"] == 4e6) or (v["s"] == 1e6 and v["t"] == -10.0))]
    N["root6"] = {"points": len(r6vals) // 2, "evaluations": len(r6vals),
                  "regular_max": max(v["max_component"] for v in regular), "regular_points": len(regular) // 2,
                  "values": r6vals,
                  "collinear_old_vs_precise": num(r"s=4e6 t=-3.9843024919e6 W:.*?old code vs precise: largest component ([0-9.e+-]+)", r6, float, flags=re.S),
                  "collinear_ours_gram": num(r"s=4e6 t=-3.9843024919e6 W:.*?Gram norm ([0-9.e+-]+)", r6, float, flags=re.S),
                  "soft_max_component": max(v["max_component"] for v in r6vals if v["s"] == 1.6e4),
                  "soft_gram_vs_precise": num(r"s=1.6e4 t=-1.5e2 W:.*?Gram norm ([0-9.e+-]+)", r6, float, flags=re.S),
                  "soft_old_vs_precise": num(r"s=1.6e4 t=-1.5e2 W:.*?old code vs precise: largest component ([0-9.e+-]+)", r6, float, flags=re.S),
                  "t10_max_component": max(v["max_component"] for v in r6vals if v["s"] == 1e6 and v["t"] == -10.0),
                  "collinear_max_component": max(v["max_component"] for v in r6vals if v["s"] == 4e6),
                  "all_max": max(v["max_component"] for v in r6vals)}
    # the points with a precise pp_hj reference, per boson: pp_hj's production value and the old code
    # against that reference (largest relative component, and pp_hj's Gram-norm distance)
    prec = re.findall(r"s=([0-9.e+-]+) t=([0-9.e+-]+) (W|Z): max \|value/old - 1\| = ([0-9.e+-]+);[^\n]*\n"
                      r"(?:test [^\n]*running for over[^\n]*\n)?"  # cargo's progress line may intervene
                      r"\s+precise pp_hj \(estimate [0-9.e+-]+\): pp_hj vs precise: Gram norm ([0-9.e+-]+), "
                      r"largest component ([0-9.e+-]+); old code vs precise: largest component ([0-9.e+-]+)", r6)
    names = {1.6e4: "soft", 4e6: "collinear"}
    N["root6"]["precise"] = {}
    for s_, t_, boson, vs_old, gram, ours, old_ in prec:
        N["root6"]["precise"].setdefault(names[float(s_)], {})[boson] = {
            "vs_old": float(vs_old), "ours_gram": float(gram), "ours_component": float(ours),
            "old_component": float(old_)}
    assert sorted(N["root6"]["precise"]) == ["collinear", "soft"]
    assert all(sorted(v) == ["W", "Z"] for v in N["root6"]["precise"].values())
    col = N["root6"]["precise"]["collinear"]
    N["root6"]["collinear_old_over_ours"] = [min(col[b]["old_component"] / col[b]["ours_component"] for b in "WZ"),
                                             max(col[b]["old_component"] / col[b]["ours_component"] for b in "WZ")]
    vo = text(SRC["v_oracle"])
    vpts = re.findall(r"(q\d) (w|z) \(s=([0-9.e+-]+), t=([0-9.e+-]+)\): max component \|ours/old-1\| ([0-9.e+-]+), "
                      r"Gram ([0-9.e+-]+)", vo)
    vvals = [{"id": a, "boson": b, "max_component": float(e), "gram": float(f)} for a, b, _, _, e, f in vpts]
    reg = [v for v in vvals if v["id"] not in ("q3", "q6")]
    N["v_root6"] = {"points": len({v["id"] for v in vvals}), "regular_points": len({v["id"] for v in reg}),
                    "regular_max_component": max(v["max_component"] for v in reg),
                    "regular_max_gram": max(v["gram"] for v in reg),
                    "q3_gram": max(v["gram"] for v in vvals if v["id"] == "q3"),
                    "q6_gram": max(v["gram"] for v in vvals if v["id"] == "q6"),
                    "q6_max_component": max(v["max_component"] for v in vvals if v["id"] == "q6"),
                    "q6_max_component_z": max(v["max_component"] for v in vvals if v["id"] == "q6" and v["boson"] == "z"),
                    "all_max_component": max(v["max_component"] for v in vvals)}
    r1 = text(SRC["v_round1"])
    r1v = [float(x) for x in re.findall(r"max \|value/old - 1\| = ([0-9.e+-]+)", r1)]
    N["round1"] = {"evaluations": len(r1v), "max": max(r1v)}
    eng = text(SRC["v_engine"])
    N["check_sa_ew"] = {
        "seeds_W": num(r"check_sa from the seeds, mV = 80.38499404477372: deviation ([0-9.e+-]+)", eng),
        "seeds_Z": num(r"check_sa from the seeds, mV = 91.1876: deviation ([0-9.e+-]+)", eng),
        "shipped_W": num(r"check_sa mV = 80.38499404477372: deviation ([0-9.e+-]+)", eng),
        "shipped_Z": num(r"check_sa mV = 91.1876: deviation ([0-9.e+-]+)", eng),
        "shipped_W_cpu": num(r"check_sa mV = 80.38499404477372: deviation [0-9.e+-]+, estimate [0-9.e+-]+, rung \w+, ([0-9.]+) CPU-s", eng),
        "shipped_Z_cpu": num(r"check_sa mV = 91.1876: deviation [0-9.e+-]+, estimate [0-9.e+-]+, rung \w+, ([0-9.]+) CPU-s", eng),
        "ew2": num(r"\|EW\|\^2 = ([0-9.e+-]+), 2 Re", eng),
        "ew_heft": num(r"2 Re\(EW HEFT\^\*\) = ([0-9.e+-]+)", eng),
    }
    wr = text(SRC["worst_rows_log"])
    wrows = re.findall(r"^(\d+)\s+\S+\s+\S+\s+([0-9.e+-]+)\s+([0-9.e+-]+)\s+([0-9.e+-]+), ([0-9.e+-]+)\s+([0-9.e+-]+)", wr, re.M)
    N["worst_rows"] = [{"row": int(a), "pp_old": float(b), "pp_ref": float(c), "est_w": float(d_), "est_z": float(e),
                        "naive_old": float(f)} for a, b, c, d_, e, f in wrows]

    # ----------------------------------------------------------------- old-code baseline
    summ = json.loads(text(SRC["ref_summary"]))
    mc = summ["point_sets"]["mc200"]["summary"]
    cs_ = summ["point_sets"]["check_sa"]["summary"]
    sc = summ["point_sets"]["scan"]["summary"]
    N["old"] = {
        "mc200_timing": {mode: {ch: {"wall": mc["timing"][mode][ch]["wall_s"], "cpu": mc["timing"][mode][ch]["cpu_s"],
                                     "rss": mc["timing"][mode][ch].get("max_rss_mb")}
                                for ch in ("W", "Z", "W+Z", "top", "W+Z+top")} for mode in ("syscall", "persistent")},
        "wz_weighted": mc["w_plus_z_by_stratum"]["population_weighted_mean"],
        "top_weighted": mc["top_by_stratum"]["population_weighted_mean"],
        "wz_strata": mc["w_plus_z_by_stratum"]["strata"],
        "top_strata": mc["top_by_stratum"]["strata"],
        "check_sa": {mode: {ch: {"wall": cs_["timing"][mode][ch]["wall_s"]["median"],
                                 "cpu": cs_["timing"][mode][ch]["cpu_s"]["median"]}
                            for ch in ("W", "Z", "W+Z", "top")} for mode in ("syscall", "persistent")},
        "check_sa_one_off": {ch: cs_["timing"]["persistent"][ch]["first_request_one_off"]["cpu_s"]["median"]
                             for ch in ("W", "Z", "top")},
        "syscall_boot": {ch: mc["timing"]["syscall"][ch]["kernel_boot_s"]["median"] for ch in ("W", "Z", "top")},
        "failures_700_wz": {"mc200": mc["old_time_limit"]["persistent"]["per_w_plus_z_matrix_element"]["n_above"],
                            "scan": sc["old_time_limit"]["persistent"]["per_w_plus_z_matrix_element"]["n_above"]},
        "table_comparison": mc["table_comparison"]["all"],
        "table_comparison_worst": mc["table_comparison"]["worst"],
        "comparisons": summ["comparisons"],
        "kernel_startup": summ["kernel_startup"],
        "scan_timing": {ch: {"cpu": sc["timing"]["persistent"][ch]["cpu_s"], "rss": sc["timing"]["persistent"][ch].get("max_rss_mb")}
                        for ch in ("W+Z", "top")},
    }
    runs = summ["point_sets"]["mc200"]["runs"]
    N["old"]["runs"] = {r["name"]: {k: r.get(k) for k in ("mode", "channels", "workers", "n_kernels", "started_utc",
                                                          "wall_s", "loadavg_start", "mathematica_version",
                                                          "kernels", "host")}
                        for r in runs}
    st = json.loads(text(SRC["ref_startup"]))
    N["old"]["mathematica_version"] = st.get("mathematica_version")
    N["old"]["host"] = st.get("host")

    # ----------------------------------------------------------------- paired mc200
    ref = json.loads(text(SRC["ref_mc200"]))
    pts = json.loads(text(SRC["points_mc200"]))
    shares = {s_["name"]: s_["n_in_table"] / 29175 for s_ in pts["strata"]}
    by_row = {int(r["row"]): r for r in full_rows}
    paired = []
    for r in ref["results"]:
        row = int(r["id"].split("-")[1])
        new = by_row[row]
        wp, zp = r["W"]["persistent"], r["Z"]["persistent"]
        ws, zs = r["W"]["syscall"], r["Z"]["syscall"]
        assert all(e["status"] == "ok" for e in (wp, zp, ws, zs))
        assert float(new["me_old"]) == r["table_me"] or abs(float(new["me_old"]) / r["table_me"] - 1) < 1e-15
        me_ref = r["matrix_elements"]["ew_heft"]
        paired.append({
            "id": r["id"], "row": row, "stratum": r["stratum"], "share": shares[r["stratum"]],
            "old_cpu_persistent": wp["user_s"] + wp["sys_s"] + zp["user_s"] + zp["sys_s"],
            "old_wall_persistent": wp["wall_s"] + zp["wall_s"],
            "old_cpu_syscall": ws["user_s"] + ws["sys_s"] + zs["user_s"] + zs["sys_s"],
            "old_top_cpu_persistent": r["top"]["persistent"]["user_s"] + r["top"]["persistent"]["sys_s"],
            "new_engine_cpu": float(new["cpu_w"]) + float(new["cpu_z"]),
            "new_dev_table": float(new["deviation"]),
            "new_dev_reference": abs(float(new["me_new"]) / me_ref - 1.0),
            "reference_dev_table": abs(r["matrix_elements"]["ew_heft_over_table_minus_1"]),
        })
    with open(DATA / "mc200_paired.csv", "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=list(paired[0].keys()))
        w.writeheader()
        for p in paired:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in p.items()})
    order = [s_["name"] for s_ in pts["strata"]]
    samples = []
    strata_rows = []
    table_str = table_strata()
    counts = {k: table_str.count(k) for k in order}
    assert counts == {s_["name"]: s_["n_in_table"] for s_ in pts["strata"]}, counts
    for name in order:
        sel = [p for p in paired if p["stratum"] == name]
        samples.append((shares[name], [(p["old_cpu_persistent"], p["new_engine_cpu"]) for p in sel]))
        all_rows_cpu = [float(by_row[i]["cpu_w"]) + float(by_row[i]["cpu_z"]) for i, k in enumerate(table_str) if k == name]
        all_rows_dev = [float(by_row[i]["deviation"]) for i, k in enumerate(table_str) if k == name]
        strata_rows.append({
            "stratum": name, "share": shares[name], "n_table": counts[name], "n_sample": len(sel),
            "old_cpu_mean": statistics.fmean(p["old_cpu_persistent"] for p in sel),
            "new_cpu_mean_sample": statistics.fmean(p["new_engine_cpu"] for p in sel),
            "new_cpu_mean_table": statistics.fmean(all_rows_cpu),
            "new_cpu_median_table": statistics.median(all_rows_cpu),
            "dev_median_table": statistics.median(all_rows_dev),
            "dev_max_table": max(all_rows_dev),
        })
    with open(DATA / "strata.csv", "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=list(strata_rows[0].keys()))
        w.writeheader()
        w.writerows(strata_rows)
    # stratified bootstrap with the RNG sequence of benchmarks/old_code/collect_reference.py
    rng = random.Random(20261128)
    olds, news, ratios = [], [], []
    for _ in range(10000):
        o = n_ = 0.0
        for share, points in samples:
            draw = rng.choices(points, k=len(points))
            o += share * sum(p[0] for p in draw) / len(draw)
            n_ += share * sum(p[1] for p in draw) / len(draw)
        olds.append(o)
        news.append(n_)
        ratios.append(o / n_)
    def interval(v):
        v2 = sorted(v)
        pc = lambda q: v2[min(len(v2) - 1, int(q * len(v2)))]
        return {"se": statistics.stdev(v), "ci68": [pc(0.16), pc(0.84)], "ci95": [pc(0.025), pc(0.975)]}
    old_w = sum(s_["share"] * s_["old_cpu_mean"] for s_ in strata_rows)
    new_w = sum(s_["share"] * s_["new_cpu_mean_sample"] for s_ in strata_rows)
    new_all = sum(s_["share"] * s_["new_cpu_mean_table"] for s_ in strata_rows)
    oi = interval(olds)
    # identical draws as the committed bootstrap: same SE for the old code
    assert abs(oi["se"] - N["old"]["wz_weighted"]["persistent"]["bootstrap"]["cpu_s"]["se"]) < 1e-9, oi["se"]
    N["paired"] = {
        "n": len(paired),
        "old_weighted": old_w, "old_boot": oi,
        "new_weighted_sample": new_w, "new_boot": interval(news),
        "new_weighted_table": new_all,
        "ratio": old_w / new_w, "ratio_boot": interval(ratios),
        "per_point_ratio": describe([p["old_cpu_persistent"] / p["new_engine_cpu"] for p in paired]),
        "old_cpu": describe([p["old_cpu_persistent"] for p in paired]),
        "new_cpu": describe([p["new_engine_cpu"] for p in paired]),
        "new_dev_reference": describe([p["new_dev_reference"] for p in paired]),
        "new_dev_reference_above_1e-12": sum(1 for p in paired if p["new_dev_reference"] > 1e-12),
        "new_dev_reference_above_1e-10": sum(1 for p in paired if p["new_dev_reference"] > 1e-10),
        "new_dev_table": describe([p["new_dev_table"] for p in paired]),
        "worst_reference": max(paired, key=lambda p: p["new_dev_reference"])["id"],
    }
    N["strata"] = strata_rows

    # ----------------------------------------------------------------- HEFT, top loop
    ct = text(SRC["core_tests"])
    N["heft"] = {
        "table_max": num(r"maximum ([0-9.e+-]+)\n  below 1e-14", ct),
        "below": {k: num(r"below " + k + r": ([0-9.]+) %", ct) for k in ("1e-14", "1e-13", "1e-12", "1e-11", "1e-10", "1e-9", "1e-8")},
        "table_batch_ms": num(r"batch evaluation of 29175 points: ([0-9.]+)ms", ct),
        "check_sa_heft2_dev": num(r"\|HEFT\|\^2 = [0-9.e+-]+, old [0-9.e+-]+, deviation ([0-9.e+-]+)", ct),
        "check_sa_ew2_dev": num(r"\|EW\|\^2\s+= [0-9.e+-]+, old [0-9.e+-]+, deviation ([0-9.e+-]+)", ct),
        "check_sa_ewheft_dev": num(r"2 Re\(EW HEFT\*\)\s+= [0-9.e+-]+, old [0-9.e+-]+, deviation ([0-9.e+-]+)", ct),
        "ggh_max_dev": max(float(x) for x in re.findall(r"(?:HEFT tree|HEFT virtual|EW x HEFT)[^\n]*deviation ([0-9.e+-]+)", ct)),
        "ggh_values": len(re.findall(r"(?:HEFT tree|HEFT virtual|EW x HEFT)[^\n]*deviation ([0-9.e+-]+)", ct)),
        "end_to_end_ns": num(r"\|HEFT\|\^2 end to end: (\d+)ns per point on one thread", ct),
        "dd_max": num(r"binary64 against double-double on the 200 most deviating rows: maximum ([0-9.e+-]+)", ct),
        "literal_max": num(r"literal old formulas in binary64: maximum ([0-9.e+-]+)", ct),
    }
    pf = text(SRC["core2_perf"])
    N["toploop_perf"] = {
        "t1_wall_us": num(r"threads 1: median wall ([0-9.]+) us/point", pf),
        "t1_cpu_us": num(r"threads 1: median wall [0-9.]+ us/point, median CPU ([0-9.]+) core-us/point", pf),
        "t16_wall_us": num(r"threads 16: median wall ([0-9.]+) us/point", pf),
        "t16_cpu_us": num(r"threads 16: median wall [0-9.]+ us/point, median CPU ([0-9.]+) core-us/point", pf),
        "provider_alone_us": num(r"top-loop provider alone ([0-9.]+) us/point", pf),
        "heft_pc_us": num(r"\|HEFT\|\^2 with precision control ([0-9.]+) us/point", pf),
        "double_double_points": num(r"double_double: (\d+)", pf, int),
        "points": num(r"(\d+) points; load average", pf, int),
        "peak_kb_t1": max(int(x) for x in re.findall(r"threads 1, run \d.*?peak memory (\d+) kB", pf)),
        "peak_kb_t16": max(int(x) for x in re.findall(r"threads 16, run \d.*?peak memory (\d+) kB", pf)),
        "peak_kb_t16_min": min(int(x) for x in re.findall(r"threads 16, run \d.*?peak memory (\d+) kB", pf)),
        "load": num(r"load average before: ([0-9.]+)", pf),
    }
    for k in ("t1", "t16", "t16_min"):
        N["toploop_perf"][f"peak_mib_{k}"] = N["toploop_perf"][f"peak_kb_{k}"] / 1024
    pv = text(SRC["core2_perf_verifier"])
    N["toploop_perf_verifier"] = {
        "t1_cpu_us": [float(x) for x in re.findall(r"threads 1: median wall [0-9.]+ us/point, median CPU ([0-9.]+) core-us/point", pv)],
        "load": [float(x) for x in re.findall(r"load average before: ([0-9.]+)", pv)],
    }
    assert len(N["toploop_perf_verifier"]["t1_cpu_us"]) == 2
    sb = text(SRC["core2_stab"])
    N["toploop_stab"] = {
        "default_median": num(r"default options \(tolerance 1e-10\): true error median ([0-9.e+-]+)", sb),
        "default_max": num(r"default options \(tolerance 1e-10\): true error median [0-9.e+-]+, largest ([0-9.e+-]+)", sb),
        "binary64_points": num(r"binary64 (\d+) points, double-double", sb, int),
        "dd_points": num(r"double-double (\d+), MPFR", sb, int),
        "mpfr_points": num(r"MPFR (\d+)\n", sb, int),
        "ratio_max_b64": num(r"binary64: true error median [0-9.e+-]+, largest [0-9.e+-]+; true/estimated median [0-9.e+-]+, largest ([0-9.e+-]+)", sb),
        "t_default_us": num(r"default options with rescue: ([0-9.]+) us", sb),
        "t_binary64_us": num(r"binary64 ([0-9.]+) us, double-double", sb),
        "t_dd_us": num(r"double-double ([0-9.]+) us, MPFR", sb),
        "t_mpfr_us": num(r"MPFR 256 bits ([0-9.]+) us", sb),
        "t16_wall_us": num(r"16 threads, default options: ([0-9.]+) us per point", sb),
    }
    ti = text(SRC["toploop_integ"])
    grams = [float(x) for x in re.findall(r"Gram distance ([0-9.e+-]+);", ti)]
    N["toploop_old"] = {"points": len(grams), "gram": describe(grams),
                        "check_sa_top2": num(r"check_sa \|top loop\|\^2 = ([0-9.e+-]+)", ti),
                        "check_sa_top2_old": num(r"\(old: ([0-9.e+-]+)\)", ti),
                        "worst_single_ff": num(r"worst single form factor: ([0-9.e+-]+) against the old code", ti)}
    N["toploop_old"]["check_sa_dev"] = abs(N["toploop_old"]["check_sa_top2"] / N["toploop_old"]["check_sa_top2_old"] - 1)
    vo2 = text(SRC["toploop_vorc"])
    rows_v = re.findall(r"^(o\d\d_\S+)\s+\S+\s+\S+\s+\|\s+([0-9.e+-]+)\s+([0-9.e+-]+)\s+([0-9.e+-]+)\s+\|", vo2, re.M)
    vman = [float(r_[2]) for r_ in rows_v]
    N["toploop_vold"] = {"points": len(vman), "failed": len(re.findall(r"OLD CODE FAILED", vo2)),
                         "gram_mandelstam": describe(vman)}
    a3 = text(SRC["core2_all3"])
    N["toploop_new_us_all3"] = num(r"TopLoop::new: ([0-9.]+)µs", a3)

    # ----------------------------------------------------------------- banks
    man_ = json.loads(text(SRC["shipped_manifest"]))
    N["banks"] = {
        "shipped_bytes": SRC["shipped_planar"].stat().st_size + SRC["shipped_nonplanar"].stat().st_size,
        "legacy_planar_bytes": SRC["legacy_planar"].stat().st_size,
        "legacy_nonplanar_bytes": SRC["legacy_nonplanar"].stat().st_size,
        "shipped_records": {f.get("family", f.get("name")): f.get("records") for f in man_.get("files", [])},
    }
    N["banks"]["legacy_bytes"] = N["banks"]["legacy_planar_bytes"] + N["banks"]["legacy_nonplanar_bytes"]
    N["banks"]["shipped_mib"] = N["banks"]["shipped_bytes"] / 2 ** 20
    N["banks"]["legacy_mib"] = N["banks"]["legacy_bytes"] / 2 ** 20
    lm = json.loads(text(SRC["legacy_manifest"]))
    N["banks"]["legacy_records"] = {f["family"]: f["records"] for f in lm["files"]}
    for f in lm["files"]:
        assert f["bytes"] == N["banks"][f"legacy_{f['family']}_bytes"]
    systems = json.loads(text(SRC["integral_systems"]))["systems"]
    N["masters"] = [sy["dimension"] for sy in systems]
    mem_kb = num(r"MemTotal:\s+(\d+) kB", text(SRC["meminfo"]), int)
    cpuinfo = text(SRC["cpuinfo"])
    N["machine"] = {"mem_total_kb": mem_kb, "mem_total_tib": mem_kb * 1024 / 2 ** 40,
                    "cpu_model": num(r"model name\s*:\s*(.+)", cpuinfo, str),
                    "logical_cpus": len(re.findall(r"^processor\s*:", cpuinfo, re.M)),
                    "sockets": len(set(re.findall(r"^physical id\s*:\s*(\d+)", cpuinfo, re.M))),
                    "cores_per_socket": num(r"cpu cores\s*:\s*(\d+)", cpuinfo, int),
                    "numa_nodes": len(list(Path("/sys/devices/system/node").glob("node[0-9]*")))}
    lock = text(SRC["cargo_lock"])
    N["lock"] = {name: re.search(r'name = "' + name + r'"\nversion = "[^"]+"\nsource = "[^"]*#([0-9a-f]+)"', lock).group(1)[:8]
                 for name in ("symbolica", "feynkit-model", "oneloop", "rustred")}
    old_loads = [r["host"]["loadavg"][0] for ps in summ["point_sets"].values() for r in ps["runs"]]
    N["old"]["load_1min_start"] = [min(old_loads), max(old_loads)]

    # ----------------------------------------------------------------- headline figures
    old_p = N["old"]["wz_weighted"]["persistent"]
    old_s = N["old"]["wz_weighted"]["syscall"]
    top_p = N["old"]["top_weighted"]["persistent"]
    top_s = N["old"]["top_weighted"]["syscall"]
    # EW: process CPU per row of the full table, merged code (918a020 rerun); the pre-merge run is
    # kept as a conservative figure.
    new_ew = full_log["cpu_per_row"]
    new_ew_pm = pm_log["cpu_per_row"]
    # top loop: CPU of HEFT + top loop through the matrix-element layer (median of three runs, one thread).
    # The provider-alone figure is a single wall-clock run and is reported separately.
    new_top = N["toploop_perf"]["t1_cpu_us"] * 1e-6
    grow = N["old"]["comparisons"]["hj1l_grow"]["sum_ratio"]
    # the W+Z persistent baseline is the ageing kernel as the old code runs it (no ClearSystemCache[]);
    # on 160 common bulk evaluations it is this much slower in total than a cleared kernel
    clear = N["old"]["comparisons"]["clear_cache"]["bulk_per_clearcache"]["sum_ratio"]
    t1_ratio = N["bench"]["t1_wall_over_cpu"]
    N["headline"] = {
        "old_ew_persistent": old_p["cpu_s"], "old_ew_persistent_se": old_p["bootstrap"]["cpu_s"]["se"],
        "old_ew_syscall": old_s["cpu_s"], "old_ew_syscall_se": old_s["bootstrap"]["cpu_s"]["se"],
        "old_ew_persistent_wall": old_p["wall_s"], "old_ew_persistent_wall_se": old_p["bootstrap"]["wall_s"]["se"],
        "old_top_persistent": top_p["cpu_s"], "old_top_persistent_se": top_p["bootstrap"]["cpu_s"]["se"],
        "old_top_syscall": top_s["cpu_s"], "old_top_syscall_se": top_s["bootstrap"]["cpu_s"]["se"],
        "old_ew_clearcache_ratio": clear,
        "old_ew_persistent_cleared_estimate": old_p["cpu_s"] / clear,
        "new_ew_full": new_ew, "new_ew_full_premerge": new_ew_pm,
        "new_ew_full_threads": full_log["threads"], "new_ew_full_premerge_threads": pm_log["threads"],
        "new_ew_shipped": ship_log["cpu_per_row"],
        "new_ew_shipped_premerge": N["ew_table_shipped_premerge"]["log"]["cpu_per_row"],
        "new_ew_t1": b1[0]["core_s_per_point"],
        "new_ew_t1_wall": b1[0]["wall_per_point"],
        # one-core wall-clock estimate for a table-representative point: the full-table process CPU per
        # row times the wall-over-CPU excess of the one-thread run (the one-thread bench sample of 400
        # rows contains none of the expensive tail, so its own per-point figure is not used)
        "new_ew_one_core_estimate": new_ew * t1_ratio,
        "new_ew_one_core_estimate_premerge": new_ew_pm * t1_ratio,
        "new_top": new_top,
        "new_top_provider_wall": N["toploop_perf"]["provider_alone_us"] * 1e-6,
        "speedup_ew_persistent": old_p["cpu_s"] / new_ew,
        "speedup_ew_syscall": old_s["cpu_s"] / new_ew,
        "speedup_ew_persistent_premerge": old_p["cpu_s"] / new_ew_pm,
        "speedup_ew_syscall_premerge": old_s["cpu_s"] / new_ew_pm,
        "speedup_ew_persistent_shipped": old_p["cpu_s"] / ship_log["cpu_per_row"],
        "speedup_ew_syscall_shipped": old_s["cpu_s"] / ship_log["cpu_per_row"],
        "speedup_ew_persistent_cleared_estimate": old_p["cpu_s"] / clear / new_ew,
        "speedup_top_persistent": top_p["cpu_s"] / new_top,
        "speedup_top_syscall": top_s["cpu_s"] / new_top,
        "old_sum_persistent": old_p["cpu_s"] + top_p["cpu_s"],
        "new_sum": new_ew + new_top,
        # old top loop with the grid growing as in the old production: at least 2.5 times cheaper
        "old_top_grow_ratio": grow,
        "old_top_persistent_grow": top_p["cpu_s"] / grow,
        "old_sum_persistent_grow": old_p["cpu_s"] + top_p["cpu_s"] / grow,
    }
    N["headline"]["speedup_sum"] = N["headline"]["old_sum_persistent"] / N["headline"]["new_sum"]
    N["headline"]["speedup_sum_grow"] = N["headline"]["old_sum_persistent_grow"] / N["headline"]["new_sum"]
    N["headline"]["speedup_top_grow"] = N["headline"]["old_top_persistent_grow"] / new_top

    # ----------------------------------------------------------------- ranges over all new-code runs
    logs = [full_log, tight_log, ship_log, pm_log, N["ew_table_tight_premerge"]["log"],
            N["ew_table_shipped_premerge"]["log"]]
    blocks_all = [b1[0], bt[0], bt[1], btol[0], btol[1], btol[2], bsh[0]]
    # 1-minute load in every uptime line of the pp_hj EW logs that numbers are taken from
    load_logs = ["table_full_log", "table_shipped_tight_log", "premerge_full_log", "premerge_tight_log",
                 "premerge_shipped_log", "bench_t1_log", "bench_threads_log", "bench_tol_log", "bench_shipped_log",
                 "v_soft_log", "v_table_tu_log", "v_cal100"]
    loads = [float(m[1]) for k in load_logs for m in UPTIME.findall(text(SRC[k]))]
    N["load_logs"] = [rel(SRC[k]) for k in load_logs]
    proj = [lg["projection_wall_s"] for lg in logs] + [b["projection_build_s"] for b in blocks_all
                                                         if b.get("projection_build_s", 0) > 1]
    systems = [lg["systems_wall_s"] for lg in logs] + [b["systems_wall_s"] for b in blocks_all]
    index_legacy = ([lg["index_wall_s"] for lg in logs if lg["bank"] == "legacy"]
                    + [b["index_wall_s"] for b in blocks_all if b["bank"] == "legacy"])
    index_shipped = ([lg["index_wall_s"] for lg in logs if lg["bank"] == "shipped"]
                     + [b["index_wall_s"] for b in blocks_all if b["bank"] == "shipped"])
    kernels = [lg["kernels_wall_s"] for lg in logs] + [b["kernels_wall_s"] for b in blocks_all]
    load_total = [lg["load_wall_s"] for lg in logs] + [b["load_wall_s"] for b in blocks_all if b["load_wall_s"] > 1]
    N["ranges"] = {
        "new_load_1min": [min(loads), max(loads)],
        "projection_build_s": [min(proj), max(proj)],
        "systems_s": [min(systems), max(systems)],
        "kernels_s": [min(kernels), max(kernels)],
        "index_legacy_s": [min(index_legacy), max(index_legacy)],
        "index_shipped_s": [min(index_shipped), max(index_shipped)],
        "load_total_s": [min(load_total), max(load_total)],
        "toploop_new_us": [min(TRANSCRIBED["toploop_new_us"]["value"], N["toploop_new_us_all3"]),
                           max(TRANSCRIBED["toploop_new_us"]["value"], N["toploop_new_us_all3"])],
    }
    row6634 = N["ew_table_full"]["unmet_rows"][0]
    row6634["s_minus_mh2"] = row6634["s"] - MH * MH

    with open(DATA / "numbers.json", "w") as handle:
        json.dump(N, handle, indent=1, sort_keys=False, default=float)
    print("wrote", DATA)


def parse_table_log_lenient(path):
    """Like parse_table_log, for logs without the header line (filtered) or with a failed assertion."""
    t = text(path)
    out = {"source": rel(path)}
    m = re.search(r"evaluated (\d+) rows in ([0-9.]+) s wall, ([0-9.]+) s process CPU \(([0-9.]+) CPU-s and "
                  r"([0-9.]+) wall-s per row\); peak memory (\d+) MB", t)
    out.update(rows=int(m.group(1)), wall_s=float(m.group(2)), process_cpu_s=float(m.group(3)),
               cpu_per_row=float(m.group(4)), wall_per_row=float(m.group(5)), peak_mb=int(m.group(6)))
    out["peak_mib"] = out["peak_mb"] * MIB_PER_MB  # the log prints VmHWM / 1e6
    m = re.search(r"threads (\d+) \(effective", t)
    if m:
        out["threads"] = int(m.group(1))
    m = re.search(r"\|ME/ME_old - 1\|: median ([0-9.e+-]+), 90% ([0-9.e+-]+), 99% ([0-9.e+-]+), max ([0-9.e+-]+)", t)
    out["deviation"] = dict(zip(("median", "p90", "p99", "max"), map(float, m.groups())))
    m = re.search(r"(\d+) rows deviate by more than", t)
    out["failed_rows"] = int(m.group(1)) if m else 0
    return out


if __name__ == "__main__":
    main()
