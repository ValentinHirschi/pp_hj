"""Per-amplitude numbers of the report (used by reduce.py): results/amplitudes.json, the old code's references and the
provisional two-loop QCD numbers, as rows amplitude x subprocess x point class. The one-loop amplitudes have a memory row only:
pp_hj evaluates closed forms there and the old code transports numerically, so their times are not compared.

A cell holds the distributions of both codes' time per point (seconds, one core) and their ratio of medians. The subprocess
"quarks" of the two-loop QCD groups pools the points of q qbar > H g and q g > H q.
"""

import json

import common
from measure_amplitudes import region

SUBS = ("gg", "qqbar", "qg")
CLASSES = ("node", "bulk", "edge", "outside", "threshold", "mass")
MEASURED = {"bulk": ("bulk",), "edge": ("edge",), "outside": ("below", "beyond"), "threshold": ("threshold",), "mass": ("mass",)}
PROCESS = {"g g > h g": "gg", "d d~ > h g": "qqbar", "d g > h d": "qg"}
REGIONS = ("bulk", "soft", "collinear")


def stats(values):
    q = common.quantiles(values)
    if q is None:
        return None
    data = [v for v in values if v is not None]
    return {"n": len(data), "min": q[0], "p5": q[1], "p25": q[2], "median": q[3], "p75": q[4], "p95": q[5], "max": q[6]}


def cell(new, old):
    a, b = stats(new), stats(old)
    return {"new": a, "old": b, "ratio": b["median"] / a["median"] if a and b else None}


def per_point(entry):
    """Wall time per point (one core): {id: median over the rounds}."""
    values = {}
    for run in entry["one_core"]:
        if "error" in run:
            continue
        for row in run["wall_s"]:
            for pid, wall in zip(run["ids"], row):
                values.setdefault(pid, []).append(wall)
    return {pid: common.median(v) for pid, v in values.items()}


def batch(entry):
    """Wall time per point of the batch on several threads, one value per round."""
    return [w for run in entry["threads"] if "error" not in run for w in run["wall_s"]]


def peak(entry, key):
    return common.median([r.get("peak_rss_bytes") for r in entry[key] if "error" not in r])


def old_references():
    """The old code's per-point times (one persistent kernel) of W and Z, and memory (one process) of W, Z and the top loop."""
    out = {name: {"times": {r: [] for r in REGIONS}, "memory": []} for name in ("w", "z", "top")}
    for name in ("mc200", "scan"):
        document = json.load(open(common.REFERENCE / f"{name}.json"))
        for r in document["results"]:
            where = region({"stratum": r.get("stratum"), "s": r["s"], "t": r["t"]})
            for key, channel in (("w", "W"), ("z", "Z"), ("top", "top")):
                block = r.get(channel) or {}
                if key != "top" and (block.get("persistent") or {}).get("status") == "ok":
                    out[key]["times"][where].append(block["persistent"]["wall_s"])
                if (block.get("syscall") or {}).get("status") == "ok":
                    out[key]["memory"].append(block["syscall"]["max_rss_kb"] * 1024)
    return out


def old_two_loop(path):
    """The old code's time of every two-loop group, subprocess and point class, from its campaign's JSON lines (one per
    point, mass mode and process): the transports that the group's pieces need (first_2L_transports, first_1L_transports of
    the point and mode) and one plug-in evaluation (first_2L_benchmark, IntegralsWritten->FormFactorsComputed)."""
    cls_of = {c: k for k, v in MEASURED.items() for c in v}
    plug, stages = {}, {}
    for line in open(path):
        d = json.loads(line)
        cls = cls_of.get(d.get("category"))
        if cls is None or d.get("point_status") != "ok":
            continue
        key = (cls, d["point"]["id"], d["mode"])
        timing = d.get("timing") or {}
        for field in ("first_2L_transports", "first_1L_transports"):
            for t in timing.get(field) or []:
                stages.setdefault(key, {})[(t["system"], t["stage_s"])] = t["stage_s"]
        sub = PROCESS.get(d["process"])
        # the plug-in time: from the worker's own account, or (transports already cached) the whole first request
        value = (timing.get("first_2L_benchmark") or {}).get("IntegralsWritten->FormFactorsComputed")
        if value is None and not timing.get("first_2L_transports"):
            value = timing.get("first_2L_request_s")
        if sub and value is not None:
            plug[(*key, sub)] = value
    out = {}
    need = {"top2": ("top", ("1L", "2L")), "bot2": ("topbottom", ("1L", "2L")), "mix2": ("topbottom", ("1L", "He"))}
    for (cls, pid, mode, sub), value in plug.items():
        for group, (want, systems) in need.items():
            if mode == want:
                transports = sum(v for (system, _), v in stages.get((cls, pid, mode), {}).items() if system in systems)
                out.setdefault(group, {}).setdefault(sub, {}).setdefault(cls, []).append(transports + value)
    return out


def reduce_amplitudes(results, provisional, campaign=None):
    entries = results["amplitudes"]["entries"]
    old = old_references()
    two = provisional["two_loop"]
    rows = []

    def add(group, amplitude, sub, cells, key):
        entry = entries[key]
        rows.append({"group": group, "amplitude": amplitude, "sub": sub, "cells": cells, "t16": stats(batch(entry)),
                     "one_core": stats(list(per_point(entry).values())),
                     "memory": {"one_point": peak(entry, "rss_one_point"), "batch": peak(entry, "rss_batch")}})

    for sub in SUBS:
        add("eff", "heft", sub, {"all": cell(list(per_point(entries[f"heft/{sub}"]).values()), [])}, f"heft/{sub}")
    for name in ("top", "bottom"):
        for sub in SUBS:
            entry = entries[f"{name}/{sub}"]
            rows.append({"group": "one", "amplitude": name, "sub": sub, "memory": {"one_point": peak(entry, "rss_one_point"), "batch": peak(entry, "rss_batch")}})
    def two_loop_times(group, sub, cls):
        key = f"{group}/{sub}"
        sixteen = two[group][sub].get(cls, {"new": [], "old": []})
        if cls == "node":
            new = list(per_point(entries[key]).values())
        else:  # measured with pp_hj's transport where the classes were run, else the provisional campaign
            measured = [f"{key}@{c}" for c in MEASURED[cls] if f"{key}@{c}" in entries]
            new = [t for m in measured for t in per_point(entries[m]).values()] or sixteen["new"]
        return new, (campaign or {}).get(group, {}).get(sub, {}).get(cls) or sixteen["old"]

    for group in ("top2", "bot2", "mix2"):
        for sub, parts in (("gg", ("gg",)), ("quarks", ("qqbar", "qg"))):
            cells = {}
            for cls in CLASSES:
                pairs = [two_loop_times(group, part, cls) for part in parts]
                new, reference = [t for n, _ in pairs for t in n], [t for _, o in pairs for t in o]
                if new or reference:
                    cells[cls] = cell(new, reference)
            keys = [f"{group}/{part}" for part in parts]
            rows.append({"group": "two", "amplitude": group, "sub": sub, "cells": cells,
                         "t16": stats([w for k in keys for w in batch(entries[k])]),
                         "one_core": stats([t for k in keys for t in per_point(entries[k]).values()]),
                         "memory": {f: max(peak(entries[k], f"rss_{f}") for k in keys) for f in ("one_point", "batch")}})
    for name in ("w", "z"):
        key = f"{name}/gg"
        times = per_point(entries[key])
        where = {p["id"]: p["region"] for p in entries[key]["points"]}
        cells = {r: cell([times[i] for i in times if where[i] == r], old[name]["times"][r]) for r in REGIONS}
        cells["all"] = cell(list(times.values()), [t for r in REGIONS for t in old[name]["times"][r]])
        add("ew", name, "gg", cells, key)
    for piece in ("heft_born", "heft_virtual", "ew_heft_born", "ew_heft_virtual"):
        key = f"{piece}/ggh"
        add("ggh", piece, "ggh", {"all": cell(list(per_point(entries[key]).values()), [])}, key)
    return {"rows": rows, "old_memory": {k: stats(v["memory"]) for k, v in old.items()}}
