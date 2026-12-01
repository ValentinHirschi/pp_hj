#!/usr/bin/env python3
"""The old code's two-loop QCD numbers and the validation summary of the report: docs/benchmark/data/qcd.json.

    python3 -I benchmarks/profile/qcd_reference.py --oracle2 DIR [--out FILE]

DIR holds the old code's validation campaign and its comparison with pp_hj (ORACLE2): campaign2.jsonl,
campaign2_timing.jsonl, validation.json and validate/compare_values.jsonl.

* old_times: per two-loop group, subprocess and point class, the old code's CPU seconds per point. A value is the transports
  that the group's pieces need (the point's first request in that mass mode does all of them) plus that subprocess's own
  plug-in evaluation (the form factors; the median over the subprocess's processes and orientations), from the old worker's
  stage times (wall), scaled by the mass mode's CPU / wall.
  ytqcd + ytmt: mode top, systems 1L, 2L; ybqcd + ybmb: mode topbottom, 1L, 2L; ytmb + ybmt: topbottom, 1L, He.
  Classes: the campaign's categories; its calibration points (reruns of the first campaign's points) by their id: K-N node,
  K-C near, K-F bulk. Points the old code did not finish are counted in old_timeouts.
* point_time: the whole point (every piece, subprocess and orientation, three scales) on both sides, from validation.json.
* digits: per piece, the digit classes of |pp_hj - old| / scale over every compared value, and the ratio of the deviation
  to the combined estimate (pp_hj's estimate + 1e-13 of the scale for the old code's precision). Points are counted as
  kinematic points: a calibration rerun K-X is the point X, the validation point's two mass sets are one point.
* old_2l_one_segment: the old code's two-loop transports of one segment (CPU seconds, scaled like old_times).
"""

import argparse
import json
import math
from pathlib import Path

DIGIT_EDGES = (3, 5, 8, 10, 12, 14, 15)
GROUPS = {"top2": ("top", ("1L", "2L")), "bot2": ("topbottom", ("1L", "2L")), "mix2": ("topbottom", ("1L", "He"))}
SUB = {"g g > h g": "gg", "d d~ > h g": "qqbar", "d~ d > h g": "qqbar", "d g > h d": "qg", "g d > h d": "qg",
       "d~ g > h d~": "qg", "g d~ > h d~": "qg"}
PIECES = ("yt", "yb", "ytqcd", "ytmt", "ybqcd", "ybmb", "ytmb", "ybmt")
CALIBRATION = {"N": "node", "C": "near", "F": "bulk"}


def point_class(category, pid):
    if category == "calibration":
        return CALIBRATION[pid.split("-")[1][0]]
    return category


def kinematic_point(pid):
    """K-X (a calibration rerun of X) is the point X; VAL-grid_exact and VAL-mg_card are the validation point."""
    if pid.startswith("K-"):
        return pid[2:]
    return "VAL" if pid.startswith("VAL") else pid


def median(values):
    v = sorted(values)
    n = len(v)
    return None if n == 0 else (v[n // 2] if n % 2 else 0.5 * (v[n // 2 - 1] + v[n // 2]))


def digit_class(d):
    digits = 16.0 if d == 0 else -math.log10(d)
    return sum(digits >= e for e in DIGIT_EDGES)


def old_times(directory):
    scale, memory, status = {}, {}, {}
    for line in open(directory / "campaign2_timing.jsonl"):
        d = json.loads(line)
        if d["status"] == "pending":
            continue
        status[d["id"]] = (point_class(d["category"], d["id"]), d["status"])
        if d["status"] == "ok":
            memory[d["id"]] = d["peak_rss_bytes"]
        for mode, m in (d.get("modes") or {}).items():
            if m.get("wall_requests_s") and m.get("cpu_s"):
                scale[(d["id"], mode)] = m["cpu_s"] / m["wall_requests_s"]
    transports, plugin, one_segment = {}, {}, []
    for line in open(directory / "campaign2.jsonl"):
        d = json.loads(line)
        pid = d["point"]["id"]
        if d.get("point_status") != "ok":
            continue
        timing = d.get("timing") or {}
        for field in ("first_2L_transports", "first_1L_transports"):
            for t in timing.get(field) or []:
                transports.setdefault((pid, d["mode"]), []).append((t["system"], t["stage_s"]))
                if field == "first_2L_transports" and t["system"] == "2L" and t.get("segments") == 1 and (t.get("integration_s") or 0) > 10:
                    one_segment.append(t["stage_s"] * scale[(pid, d["mode"])])  # a real transport, not a cached lookup
        # the plug-in time: from the worker's own account, or (transports already done) the whole first request
        value = (timing.get("first_2L_benchmark") or {}).get("IntegralsWritten->FormFactorsComputed")
        if value is None and not timing.get("first_2L_transports"):
            value = timing.get("first_2L_request_s")
        if value is not None:
            plugin.setdefault((pid, d["mode"], SUB[d["process"].split(" [")[0]]), []).append(value)
    out = {}
    for (pid, mode, sub), values in sorted(plugin.items()):
        cls = status[pid][0]
        for group, (want, systems) in GROUPS.items():
            if mode != want:
                continue
            moved = sum(s for system, s in transports.get((pid, mode), []) if system in systems)
            cpu = scale[(pid, mode)]
            cell = out.setdefault(group, {}).setdefault(sub, {}).setdefault(cls, {"ids": [], "cpu_s": []})
            cell["ids"].append(pid)  # one value per point: the median over the subprocess's processes and orientations
            cell["cpu_s"].append(round((moved + median(values)) * cpu, 4))
    classes = sorted({c for c, _ in status.values()})
    finished = {c: sum(1 for k, s in status.values() if k == c and s == "ok") for c in classes}
    timeouts = {c: sum(1 for k, s in status.values() if k == c and s == "timeout") for c in classes}
    mem = {}
    for pid, b in memory.items():
        mem.setdefault(status[pid][0], []).append(b)
    one_segment.sort()
    segments = {"n": len(one_segment), "min": one_segment[0], "median": median(one_segment), "max": one_segment[-1]}
    return out, {"finished": finished, "timeouts": timeouts}, {c: [min(v), max(v)] for c, v in mem.items()}, segments


def point_time(validation):
    """Points where both codes finished and pp_hj served every piece when timed (the refused ones were timed without them)."""
    refused = sorted({p for p, _ in validation["pp_hj_refusals"]})
    rows = [p for p in validation["per_point_timing"] if p.get("old_code_status") == "ok" and p.get("old_code_cpu_s") and p.get("pp_hj_cpu_s_1_thread")
            and p["id"] not in refused]
    ratios = sorted(p["old_code_cpu_s"] / p["pp_hj_cpu_s_1_thread"] for p in rows)
    by_class = {}
    for p in rows:
        by_class.setdefault(point_class(p["category"], p["id"]), []).append(p)
    def summary(ps):
        r = [p["old_code_cpu_s"] / p["pp_hj_cpu_s_1_thread"] for p in ps]
        return {"points": len(ps), "old_cpu_s": median([p["old_code_cpu_s"] for p in ps]), "pp_hj_cpu_s": median([p["pp_hj_cpu_s_1_thread"] for p in ps]),
                "ratio_median": median(r), "ratio_min": min(r), "ratio_max": max(r)}
    timeouts = {}
    for t in validation["timeouts"]:
        timeouts.setdefault(t["category"], []).append(t["pp_hj_cpu_s_1_thread"])
    return {"all": {**summary(rows), "ratio_p5": ratios[int(0.05 * len(ratios))], "ratio_p95": ratios[int(0.95 * len(ratios))], "left_out": refused},
            "classes": {c: summary(ps) for c, ps in sorted(by_class.items())},
            "timeouts": {c: {"points": len(v), "pp_hj_cpu_s_median": median(v), "pp_hj_cpu_s_max": max(v)} for c, v in timeouts.items()},
            "definition": validation["time_definitions"]}


def digits(path):
    out = {p: {"n": 0, "classes": [0] * (len(DIGIT_EDGES) + 1), "old_off": 0, "points": set(), "worst": 16.0, "ratios": []} for p in PIECES}
    for line in open(path):
        d = json.loads(line)
        e = out.get(d["piece"])
        if e is None:
            continue
        e["n"] += 1
        e["points"].add(kinematic_point(d["where"].split()[0]))
        if d["ratio_comb"] > 1:  # the old code's errors (exact relations, section 4 of VALIDATION.md)
            e["old_off"] += 1
            continue
        e["classes"][digit_class(d["dev"])] += 1
        e["worst"] = min(e["worst"], 16.0 if d["dev"] == 0 else -math.log10(d["dev"]))
        e["ratios"].append(d["ratio_comb"])
    result, pooled, every = {}, [], set()
    for p, e in out.items():
        r = sorted(e.pop("ratios"))
        pooled += r
        every |= e["points"]
        result[p] = {**e, "points": len(e["points"]), "ratio_median": median(r), "ratio_p99": r[int(0.99 * len(r))], "ratio_max": r[-1]}
    pooled.sort()
    result["pooled"] = {"n": len(pooled), "points": len(every), "old_off": sum(e["old_off"] for e in result.values()), "ratio_median": median(pooled),
                        "ratio_p99": pooled[int(0.99 * len(pooled))], "ratio_max": pooled[-1]}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--oracle2", required=True)
    parser.add_argument("--out", default=str(Path(__file__).resolve().parents[2] / "docs" / "benchmark" / "data" / "qcd.json"))
    args = parser.parse_args()
    directory = Path(args.oracle2)
    validation = json.load(open(directory / "validation.json"))
    times, counts, memory, segments = old_times(directory)
    digit_table = digits(directory / "validate" / "compare_values.jsonl")
    s = validation["summary"]
    document = {
        "schema": "pp_hj.report.qcd.v1",
        "old_times": times,
        "old_points": counts,
        "old_memory_bytes": memory,
        "point_time": point_time(validation),
        "digits": digit_table,
        "old_2l_one_segment": segments,
        "validation": {"values": s["values"], "explained_pairs": len(validation["old_code_precision_exceptions"]),
                       "values_old_off": s["values_above_estimate_in_explained_pairs"], "ratio_max_others": s["max_ratio_comb_others"][0],
                       "median_deviation_others": s["median_others"], "reference_points": digit_table["pooled"]["points"]},
    }
    Path(args.out).write_text(json.dumps(document, indent=1) + "\n")
    print("wrote", args.out)


if __name__ == "__main__":
    main()
