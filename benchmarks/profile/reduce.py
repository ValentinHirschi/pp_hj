#!/usr/bin/env python3
"""Reduce measurements to the numbers of the report: docs/benchmark/data/report.json.

    python3 benchmarks/profile/reduce.py [--results benchmarks/profile/results] [--old-qcd DIR] [--out FILE]

Inputs, all in the repository unless named otherwise:

* benchmarks/profile/results/*.json   pp_hj measurements of measure.py and stability.py (schemas pp_hj.profile.v1,
                                      pp_hj.stability.v1). Suites missing there are left out of the report.
* benchmarks/reference/*.json         the old code's measurements (see benchmarks/old_code/REFERENCE.md): per-point
                                      times and memory of W, Z and the top loop, the stage profile.
* --old-qcd DIR                       the old code's QCD campaign: campaign2.jsonl and campaign2_timing.jsonl
                                      (benchmarks/old_code/README.md: how they are produced).
* --stage-split FILE                  stage totals of the EW engine (examples/ew_engine_bench.rs, json= output).

Statistics: medians and 5/25/75/95 % quantiles of per-point values; time means one process, one point.
"""

import argparse
import json
import math
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402


def stats(values):
    values = [v for v in values if v is not None and math.isfinite(v)]
    if not values:
        return None
    q = common.quantiles(values)
    return {"n": len(values), "min": q[0], "p5": q[1], "p25": q[2], "median": q[3], "p75": q[4], "p95": q[5], "max": q[6],
            "mean": statistics.fmean(values)}


# ------------------------------------------------------------------ digits
DIGIT_EDGES = (3, 5, 8, 10, 12, 14, 15)


def digit_classes(deviations):
    """Counts of the digit classes < 3, 3-5, 5-8, 8-10, 10-12, 12-14, 14-15, >= 15 (a zero deviation is >= 15)."""
    counts = [0] * (len(DIGIT_EDGES) + 1)
    for d in deviations:
        if d is None:
            continue
        digits = 16.0 if d == 0 else -math.log10(d)
        counts[sum(digits >= e for e in DIGIT_EDGES)] += 1
    return counts


# ------------------------------------------------------------------ pp_hj measurements
def load_results(directory):
    out = {}
    for path in sorted(Path(directory).glob("*.json")):
        if path.name.startswith("smoke-"):
            continue
        try:
            out[path.stem] = json.load(open(path))
        except json.JSONDecodeError:
            print("skipped", path)
    return out


def runs_of(document, threads):
    """All successful timing runs of one thread count: per-point wall and CPU lists by round."""
    good = [r for r in document["time"].get(str(threads), []) if "error" not in r]
    return good


def per_point_times(document):
    """One-core times by point id: median over rounds (and repeats) of the wall time, plus CPU."""
    runs = runs_of(document, 1)
    by_id = {}
    for run in runs:
        for rep_wall, rep_cpu in zip(run["wall_s"], run["cpu_s"]):
            for pid, w, c in zip(run["ids"], rep_wall, rep_cpu):
                by_id.setdefault(pid, []).append((w, c))
    return {pid: (common.median([w for w, _ in v]), common.median([c for _, c in v])) for pid, v in by_id.items()}


def batch_times(document, threads):
    """Wall per point of whole-batch calls (one value per repetition and round) with `threads` threads."""
    out = []
    for run in runs_of(document, threads):
        out.extend(run["wall_s"])
    return out


def thread_summary(document):
    """Summary of a suite's timing runs."""
    points = per_point_times(document)
    ids = list(points)
    times = [points[i][0] for i in ids]
    cpu = [points[i][1] for i in ids]
    summary = {"one_core": {"wall": stats(times), "cpu": stats(cpu), "n": len(ids)}}
    for threads in (int(k) for k in document["time"] if k != "1"):
        batch = batch_times(document, threads)
        if batch:
            summary[f"t{threads}"] = {"wall": stats(batch), "threads": threads, "cpu": stats([c for r in runs_of(document, threads) for c in r["cpu_s"]])}
    # startup: cost of the first use, outside the per-point times
    for run in runs_of(document, 1):
        summary.setdefault("startup_s", []).append(run.get("startup_s"))
        summary.setdefault("first_call_s", []).append(run.get("first_call_s"))
    return summary


def rss_summary(document):
    one = [r["result"].get("peak_rss_bytes") for r in document.get("rss", []) if r["mode"] == "one point"]
    batch = [r["result"].get("peak_rss_bytes") for r in document.get("rss", []) if r["mode"] == "batch"]
    # the timing children also report a peak (several points in one process)
    timed = [r.get("peak_rss_bytes") for runs in document["time"].values() for r in runs if "error" not in r]
    return {"one_point": stats(one), "batch": stats(batch), "timing_process": stats(timed)}


# ------------------------------------------------------------------ the old code
def old_per_point():
    """The old code's per-point times of W + Z and of the top loop, and its memory, at the mc200 and scan points."""
    result = {"ew": {}, "top": {}}
    for name in ("mc200", "scan"):
        document = json.load(open(common.REFERENCE / f"{name}.json"))
        for r in document["results"]:
            wz = {}
            for channel in ("W", "Z", "top"):
                block = r.get(channel) or {}
                for mode in ("persistent", "syscall"):
                    b = block.get(mode)
                    if b and b.get("status") == "ok":
                        wz[(channel, mode)] = b
            entry = {}
            for mode in ("persistent", "syscall"):
                if ("W", mode) in wz and ("Z", mode) in wz:
                    entry[f"{mode}_wall"] = wz[("W", mode)]["wall_s"] + wz[("Z", mode)]["wall_s"]
            if ("W", "syscall") in wz and ("Z", "syscall") in wz:
                entry["syscall_rss"] = max(wz[("W", "syscall")]["max_rss_kb"], wz[("Z", "syscall")]["max_rss_kb"]) * 1024
            if entry:
                result["ew"][r["id"]] = entry
            if ("top", "persistent") in wz or ("top", "syscall") in wz:
                top = {}
                if ("top", "persistent") in wz:
                    top["persistent_wall"] = wz[("top", "persistent")]["wall_s"]
                if ("top", "syscall") in wz:
                    top["syscall_wall"] = wz[("top", "syscall")]["wall_s"]
                    top["syscall_rss"] = wz[("top", "syscall")]["max_rss_kb"] * 1024
                result["top"][r["id"]] = top
    return result


def old_channel_summary(points, channel):
    """Distributions of the old code's W + Z or top-loop times and memory."""
    pick = lambda key: [p[key] for p in points.values() if key in p]
    return {
        "persistent_wall": stats(pick("persistent_wall")),
        "syscall_wall": stats(pick("syscall_wall")),
        "syscall_rss": stats(pick("syscall_rss")),
    }


# ------------------------------------------------------------------ the stage profiles of the two codes
def stage_split(path):
    """The EW engine's stage means (seconds per point of W and Z together) from an ew_engine_bench JSON."""
    d = json.load(open(path))
    keys = ("transport", "projection", "conversion", "selection", "assembly")
    total = sum(d[k] for k in keys if isinstance(d.get(k), (int, float)))
    return {
        "points": d["points"],
        "mean_core_s": d["mean"],
        "stages": {k: d[k] for k in keys if isinstance(d.get(k), (int, float))},
        "unattributed": max(d["mean"] - total, 0.0),
        "bank": d.get("bank"),
        "median_core_s": d.get("median"),
        "load_wall_s": d.get("load_wall"),
    }


OLD_GROUPS = [
    ("setup", "kernel, inputs, set-up", ["inputs and per-family setup", "writing the boundary values"]),
    ("segments", "contour and segments", ["start point and boundary file", "singularities and segments of the contour"]),
    ("expansion", "expansion of the DE", ["expansion of the DE on each segment"]),
    ("integration", "integration in eps", ["integration order by order in eps"]),
    ("matching", "matching and checks", ["matching at the segment boundaries", "error estimate and consistency checks"]),
    ("projection", "masters, projection, output", ["masters, projection, output"]),
]


def old_stage_split(channel):
    document = json.load(open(common.REFERENCE / "old_profile.json"))
    groups = document["persistent"][channel]["all"]["groups"]
    own = document["persistent"][channel]["all"]["own_wall_s"]["median"]
    out = {}
    for key, _, names in OLD_GROUPS:
        out[key] = sum(groups.get(n, [0.0])[0] for n in names)
    total = sum(out.values())
    return {"median_wall_s": own, "groups": out, "sum_of_group_medians_s": total}


# ------------------------------------------------------------------ the report's rows
def row(key, group, label, **fields):
    entry = {"key": key, "group": group, "label": label}
    entry.update(fields)
    return entry


def build_rows(results, old):
    rows = []
    notes = []

    def add(key, group, label, suite, old_channel=None, digits=None, note=None, provisional=False, **extra):
        document = results.get(suite)
        if not document:
            return
        entry = row(key, group, label, note=note, provisional=provisional)
        summary = thread_summary(document)
        entry["new"] = summary
        entry["new_rss"] = rss_summary(document)
        entry["startup_s"] = common.median([x for x in summary.get("startup_s", []) if x is not None])
        if old_channel:
            o = old_channel_summary(old[old_channel], old_channel)
            entry["old"] = {"persistent_wall": o["persistent_wall"], "syscall_wall": o["syscall_wall"], "syscall_rss": o["syscall_rss"]}
        if digits:
            entry["digits"] = digits
        entry.update(extra)
        rows.append(entry)
        return entry

    d = results.get("stability", {}).get("points", {}) if results.get("stability") else {}

    def dev_rows(key):
        return [r for r in d.get(key, {}).get("rows", []) if "deviation" in r and r["deviation"] is not None]

    def digit_summary(keys):
        rows_ = [r for k in keys for r in dev_rows(k)]
        if not rows_:
            return None
        return {"classes": digit_classes([r["deviation"] for r in rows_]), "n": len(rows_),
                "worst_digits": min(16.0 if r["deviation"] == 0 else -math.log10(r["deviation"]) for r in rows_)}

    def honesty(keys):
        ratios = [r["deviation"] / r["estimate"] for k in keys for r in dev_rows(k) if r.get("estimate") and r["estimate"] > 0]
        if not ratios:
            return None
        return {**stats(ratios), "above_1": sum(x > 1 for x in ratios) / len(ratios)}

    def reproducibility(keys):
        flags = [r["reproducible"] for k in keys for r in dev_rows(k) if r.get("reproducible") is not None]
        return {"points": len(flags), "identical": sum(bool(f) for f in flags)} if flags else None

    add("heft", "g g → H g", "HEFT", "heft", digits=digit_summary(["heft"]))
    add("top", "g g → H g", "top loop, one loop", "top", old_channel="top", digits=digit_summary(["top"]),
        old_digits=reproducibility(["top"]), honesty=honesty(["top"]))
    ew = add("ew_full", "Two-loop mixed QCD–EW (W and Z)", "EW, full grid", "ew_full", old_channel="ew",
             digits=digit_summary(["ew_w", "ew_z"]), old_digits=reproducibility(["ew_w", "ew_z"]), honesty=honesty(["ew_w", "ew_z"]))
    add("ew_shipped", "Two-loop mixed QCD–EW (W and Z)", "EW, shipped bank", "ew_shipped", old_channel="ew")
    add("ggh", "g g → H", "EW virtual and HEFT pieces", "ggh")
    for process, key in (("g g > h g", "qcd1l_gg"), ("d d~ > h g", "qcd1l_dd"), ("d g > h d", "qcd1l_dg")):
        pass
    return rows


def qcd_measured(results):
    """Per point class: one-core times of all pieces and subprocesses of a point, and memory (measure.py qcd2l)."""
    document = results.get("qcd2l")
    if not document:
        return None
    classes = {p["id"]: p.get("class") for p in document["points"]}
    times = per_point_times(document)
    out = {}
    for cls in sorted(set(classes.values())):
        ids = [i for i in times if classes.get(i) == cls]
        if not ids:
            continue
        out[cls] = {"n": len(ids), "one_core": stats([times[i][0] for i in ids])}
    t16 = {}
    for threads in (int(k) for k in document["time"] if k != "1"):
        for run in runs_of(document, threads):
            t16.setdefault(threads, []).extend(run["wall_s"])
    out["batches"] = {str(k): stats(v) for k, v in t16.items()}
    out["rss"] = rss_summary(document)
    out["points_total"] = len(times)
    return out


def qcd1l_rows(results):
    """One-loop quark channels: per-point time (one core) of the closed forms, one file per process."""
    out = {}
    for name, document in results.items():
        if not name.startswith("qcd1l"):
            continue
        summary = thread_summary(document)
        process = document["settings"].get("qcd_process", "?")
        out[process] = {"one_core": summary["one_core"]["wall"], "t16": (summary.get("t16") or {}).get("wall"), "n": summary["one_core"]["n"]}
    return out or None


CATEGORY_CLASS = {"bulk": "bulk", "edge": "edge", "below": "below", "threshold": "threshold", "mass": "mass", "beyond": "beyond"}


def old_qcd(directory):
    """Per point class: the old code's wall time, CPU time and peak memory of a point (all requests of both mass modes),
    and how many points it did not finish. Input: campaign2_timing.jsonl of the old QCD campaign (one line per point)."""
    path = Path(directory) / "campaign2_timing.jsonl"
    if not path.exists():
        return None
    lines = [json.loads(line) for line in open(path) if line.strip()]
    grouped = {}
    for d in lines:
        cls = CATEGORY_CLASS.get(d.get("category"))
        if cls is None:  # calibration points
            continue
        grouped.setdefault(cls, []).append(d)
    out = {}
    for cls, group in grouped.items():
        done = [d for d in group if str(d.get("status")) in ("ok", "done") and (d.get("wall_main_requests_s") or 0) > 0]
        statuses = {}
        for d in group:
            statuses[d.get("status")] = statuses.get(d.get("status"), 0) + 1
        out[cls] = {
            "n": len(group), "finished": len(done), "statuses": statuses,
            "wall_s": stats([d["wall_main_requests_s"] for d in done]),
            "cpu_s": stats([d.get("cpu_main_s") for d in done]),
            "rss_bytes": stats([d.get("peak_rss_bytes") for d in done]),
            "segments_2l": stats([d.get("segments_2L") for d in done]),
        }
    return out or None


def old_profile_extras():
    document = json.load(open(common.REFERENCE / "old_profile.json"))
    return {
        "ew": old_stage_split("W+Z"),
        "top": old_stage_split("top"),
        "ew_call": {"startup_s": document["per_call"]["W+Z"]["kernel_start_s"]["median"],
                    "loading_s": document["per_call"]["W+Z"]["loading_s"]["median"],
                    "parse_s": document["per_call"]["W+Z"]["parse_inputs_s"]["median"],
                    "transports_s": document["per_call"]["W+Z"]["transports_s"]["median"],
                    "process_s": document["per_call"]["W+Z"]["process_wall_s"]["median"]},
    }


def factors(rows, results, provisional=None):
    """The measured gain of each main factor of the speed-up (a range where the benchmark gives one)."""
    ref = json.load(open(Path(__file__).resolve().parent / "kernel_reference.json"))
    by_key = {r["key"]: r for r in rows}

    def median_of(key, name="one_core"):
        r = by_key.get(key)
        return r["new"][name]["wall"]["median"] if r else None

    out = []
    k = ref["ew_transport_kernel_ms"]
    o = ref["ew_transport_old_s"]["median"]
    out.append({"key": "kernel_ew", "low": o / (k["max"] * 1e-3), "high": o / (k["min"] * 1e-3)})
    g, n = ref["qcd_general_route_s"], ref["qcd_kernel_s"]
    out.append({"key": "kernel_qcd", "low": g["min"] / n["max"], "high": g["max"] / n["min"]})
    m = ref["mpfr_over_dd"]
    out.append({"key": "precision", "low": m["min"], "high": m["max"]})
    full, shipped = median_of("ew_full"), median_of("ew_shipped")
    if full and shipped:
        out.append({"key": "grid", "low": shipped / full, "high": shipped / full})
    for key, name in (("ew_full", "threads_ew"),):
        r = by_key.get(key)
        if r and "t16" in r["new"]:
            out.append({"key": name, "low": r["new"]["one_core"]["wall"]["median"] / r["new"]["t16"]["wall"]["median"],
                        "high": r["new"]["one_core"]["wall"]["median"] / r["new"]["t16"]["wall"]["median"]})
    profile = old_profile_extras()["ew_call"]
    overhead = (profile["startup_s"] + profile["loading_s"] + profile["parse_s"]) / profile["process_s"]
    out.append({"key": "persistent", "low": 1 / (1 - overhead), "high": 1 / (1 - overhead), "overhead_fraction": overhead})
    # whole QCD point: the old code's wall time of the same points (provisional numbers)
    if provisional and "classes" in provisional:
        ratios = [c["old_topbottom_s"]["median"] / c["new_s"]["median"] for c in provisional["classes"].values()]
        out.append({"key": "total_qcd", "low": min(ratios), "high": max(ratios)})
    # whole-program gains of the rows with both codes (median over points)
    for key in ("top", "ew_full", "ew_shipped"):
        r = by_key.get(key)
        if r and r.get("old") and r["old"].get("persistent_wall"):
            out.append({"key": f"total_{key}", "low": r["old"]["persistent_wall"]["median"] / r["new"]["one_core"]["wall"]["median"],
                        "high": r["old"]["persistent_wall"]["median"] / r["new"]["one_core"]["wall"]["median"]})
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", default=str(common.RESULTS))
    parser.add_argument("--stage-split", help="ew_engine_bench JSON (EW engine stage split)")
    parser.add_argument("--old-qcd", help="directory of the old QCD campaign: campaign2_timing.jsonl")
    parser.add_argument("--qcd-provisional", help="docs/benchmark/data/qcd_provisional.json (provisional QCD numbers)")
    parser.add_argument("--out", default=str(common.REPOSITORY / "docs" / "benchmark" / "data" / "report.json"))
    args = parser.parse_args()
    results = load_results(args.results)
    print("results:", sorted(results))
    old = old_per_point()
    document = {
        "schema": "pp_hj.report.v1",
        "rows": build_rows(results, old),
        "old_profile": old_profile_extras(),
    }
    if args.stage_split:
        document["ew_stage_split"] = stage_split(args.stage_split)
    if args.qcd_provisional and Path(args.qcd_provisional).exists():
        document["qcd_provisional"] = json.load(open(args.qcd_provisional))
    provisional = document.get("qcd_provisional")
    document["factors"] = factors(document["rows"], results, provisional)
    if args.old_qcd:
        document["old_qcd"] = old_qcd(args.old_qcd)
    document["qcd_measured"] = qcd_measured(results)
    document["qcd1l"] = qcd1l_rows(results)
    document["hosts"] = {k: v.get("host") for k, v in results.items() if isinstance(v, dict)}
    document["old_transport_wall_s"] = {
        "per_transport": "see old_profile",
    }
    common.write_json(args.out, document)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
