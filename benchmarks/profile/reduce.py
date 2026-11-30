#!/usr/bin/env python3
"""Reduce measurements to the numbers of the report: docs/benchmark/data/report.json.

    python3 benchmarks/profile/reduce.py [--results DIR] [--old-qcd DIR] [--out FILE]

Inputs, in the repository:

* benchmarks/profile/results/*.json   measurements: amplitudes.json (measure_amplitudes.py), ew_full.json and ew_shipped.json
                                      (measure.py), stability.json (stability.py), ew_stage_split.json (ew_engine_bench)
* benchmarks/reference/*.json         the old code's measurements and its stage profile
* docs/benchmark/data/qcd_provisional.json   two-loop QCD until the final campaigns
* --old-qcd DIR                       the old code's QCD campaign (campaign2.jsonl), replaces its provisional numbers

Statistics: medians and quantiles over the points; a point's time is the median over the rounds.
"""

import argparse
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402
from reduce_amplitudes import old_two_loop, reduce_amplitudes  # noqa: E402

ABOVE_ROUNDING = 1e-14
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


def load_results(directory):
    return {p.stem: json.load(open(p)) for p in sorted(Path(directory).glob("*.json")) if not p.name.startswith("smoke-")}


def median_times(document):
    """Medians of the W and Z pair's time per point (one core) and of its batch on several threads (wall per point)."""
    by_id = {}
    for run in document["time"]["1"]:
        if "error" not in run:
            for row in run["wall_s"]:
                for pid, wall in zip(run["ids"], row):
                    by_id.setdefault(pid, []).append(wall)
    one = common.median([common.median(v) for v in by_id.values()])
    many = common.median([w for k, runs in document["time"].items() if k != "1" for r in runs if "error" not in r for w in r["wall_s"]])
    return one, many


def digits(stability):
    """Digit classes of the amplitudes compared by stability.py, at the default and the tight tolerance, and the ratio of true
    to reported error: over all values (deviation / (estimate + 1e-15): 1e-15 is the rounding of the binary64 numbers that both
    codes print) and over the values whose deviation is above that rounding (1e-14)."""
    out = {}
    for name, runs in stability["amplitudes"].items():
        entry = {}
        for label, run in runs.items():
            done = [r for r in run["rows"] if "deviation" in r]
            ratios = [r["deviation"] / (r["estimate"] + 1e-15) for r in done]
            above = [r["deviation"] / r["estimate"] for r in done if r["deviation"] > ABOVE_ROUNDING]
            q = common.quantiles(ratios)
            entry[label] = {"tolerance": run["tolerance"], "n": len(done), "failures": len(run["rows"]) - len(done),
                            "classes": digit_classes([r["deviation"] for r in done]),
                            "worst_digits": min(16.0 if r["deviation"] == 0 else -math.log10(r["deviation"]) for r in done),
                            "ratio": {"median": q[3], "p99": sorted(ratios)[int(0.99 * len(ratios))], "max": q[6], "above_1": sum(x > 1 for x in ratios)},
                            "ratio_above_rounding": {"n": len(above), "median": common.median(above), "max": max(above, default=None)}}
        out[name] = entry
    return out


# ------------------------------------------------------------------ stage profiles and causes
def stage_split(d):
    """The electroweak engine's stage means (CPU seconds per point, W and Z together)."""
    keys = ("transport", "projection", "conversion", "selection", "assembly")
    stages = {k: d[k] for k in keys}
    return {"points": d["points"], "mean_core_s": d["mean"], "stages": stages, "unattributed": max(d["mean"] - sum(stages.values()), 0.0)}


OLD_GROUPS = {
    "setup": ["inputs and per-family setup", "writing the boundary values"],
    "segments": ["start point and boundary file", "singularities and segments of the contour"],
    "expansion": ["expansion of the DE on each segment"],
    "integration": ["integration order by order in eps"],
    "matching": ["matching at the segment boundaries", "error estimate and consistency checks"],
    "projection": ["masters, projection, output"],
}


def old_stage_split(profile, channel):
    everything = profile["persistent"][channel]["all"]
    groups = everything["groups"]
    return {"median_wall_s": everything["own_wall_s"]["median"],
            "groups": {k: sum(groups.get(n, [0.0])[0] for n in names) for k, names in OLD_GROUPS.items()}}


def factors(results, amplitudes, profile):
    """The measured gain of each cause (a range where it depends on the amplitude, the point or the transport)."""
    ref = json.load(open(Path(__file__).resolve().parent / "kernel_reference.json"))
    out = []

    def add(key, low, high):
        out.append({"key": key, "low": low, "high": high})

    old, kernel = ref["ew_transport_old_s"]["median"], ref["ew_transport_kernel_ms"]
    add("kernel_ew", old / (kernel["max"] * 1e-3), old / (kernel["min"] * 1e-3))
    g, n = ref["qcd_transport_old_s"], ref["qcd_kernel_s"]
    add("kernel_qcd", g["min"] / n["max"], g["max"] / n["min"])
    add("precision", ref["mpfr_over_dd"]["min"], ref["mpfr_over_dd"]["max"])
    for key, group, names in (("closed_forms", "one", ("top", "bottom")), ("products", "two", ("mix2",))):
        ratios = [c["ratio"] for r in amplitudes["rows"] if r["group"] == group and r["amplitude"] in names for c in r["cells"].values() if c["ratio"]]
        add(key, min(ratios), max(ratios))
    if "ew_full" in results and "ew_shipped" in results:
        full, full_many = median_times(results["ew_full"])
        shipped, _ = median_times(results["ew_shipped"])
        add("grid", shipped / full, shipped / full)
        add("threads_ew", full / full_many, full / full_many)
    for row in amplitudes["rows"]:
        if row["group"] == "ew":
            gain = row["one_core"]["median"] / row["t16"]["median"]
            add(f"threads_{row['amplitude']}", gain, gain)
    call = profile["per_call"]["W+Z"]
    overhead = sum(call[k]["median"] for k in ("kernel_start_s", "loading_s", "parse_inputs_s")) / call["process_wall_s"]["median"]
    add("persistent", 1 / (1 - overhead), 1 / (1 - overhead))
    return out


def main():
    data = common.REPOSITORY / "docs" / "benchmark" / "data"
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", default=str(common.RESULTS))
    parser.add_argument("--old-qcd", help="directory of the old QCD campaign (campaign2.jsonl)")
    parser.add_argument("--out", default=str(data / "report.json"))
    args = parser.parse_args()
    results = load_results(args.results)
    provisional = json.load(open(data / "qcd_provisional.json"))
    profile = json.load(open(common.REFERENCE / "old_profile.json"))
    campaign = old_two_loop(Path(args.old_qcd) / "campaign2.jsonl") if args.old_qcd else None
    amplitudes = reduce_amplitudes(results, provisional, campaign)
    document = {
        "schema": "pp_hj.report.v2",
        "amplitudes": amplitudes,
        "catalog": json.load(open(Path(__file__).resolve().parent / "amplitudes.json")),
        "digits": digits(results["stability"]),
        "old_profile": {"ew": old_stage_split(profile, "W+Z"), "top": old_stage_split(profile, "top")},
        "ew_stage_split": stage_split(results["ew_stage_split"]),
        "factors": factors(results, amplitudes, profile),
        "qcd_provisional": provisional,
        "hosts": {k: v["host"] for k, v in results.items() if "host" in v},
    }
    common.write_json(args.out, document)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
