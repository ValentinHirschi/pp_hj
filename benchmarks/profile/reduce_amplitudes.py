"""Per-amplitude numbers of the report (used by reduce.py): results/amplitudes.json, the old code's references and its
two-loop QCD times (docs/benchmark/data/qcd.json, qcd_reference.py), as rows amplitude x subprocess x point class. The one-loop
amplitudes have a memory row only: pp_hj evaluates closed forms there and the old code transports numerically, so they are not
compared.

A cell holds the distributions of both codes' time per point (seconds of one core: CPU seconds where the run recorded them, else
wall) and their ratio of medians. The two-loop QCD groups have the subprocesses "all" (the points of all three pooled), "gg" and
"quarks" (q qbar > H g and q g > H q pooled). Points a run refused (entry "refused") are left out.
"""

import json

import common
from measure_amplitudes import region

SUBS = ("gg", "qqbar", "qg")
CLASSES = ("node", "near", "bulk", "edge", "threshold", "below", "beyond", "mass")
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
    """Time per point (one core; CPU seconds where recorded, else wall): {id: median over the rounds}."""
    values = {}
    refused = set(entry.get("refused") or ())
    for run in entry["one_core"]:
        if "error" in run:
            continue
        for row in run.get("cpu_s") or run["wall_s"]:
            for pid, t in zip(run["ids"], row):
                if pid not in refused:
                    values.setdefault(pid, []).append(t)
    return {pid: common.median(v) for pid, v in values.items()}


def first_use(entry):
    """The first call on one thread (kernels built, coefficients compiled), seconds."""
    return common.median([r["first_call_s"] for r in entry["one_core"] if "error" not in r and r.get("first_call_s") is not None])


def batch(entry):
    """Wall time per point of the batch on several threads, one value per round; none for an entry with refused points (its
    batch includes them, and a refusal costs almost nothing)."""
    if entry.get("refused"):
        return []
    return [w for run in entry["threads"] if "error" not in run for w in run["wall_s"]]


def peak(entry, key):
    return common.median([r.get("peak_rss_bytes") for r in entry[key] if "error" not in r])


def old_references():
    """The old code's per-point times (one persistent kernel) and memory (one process) of W and Z."""
    out = {name: {"times": {r: [] for r in REGIONS}, "memory": []} for name in ("w", "z")}
    for name in ("mc200", "scan"):
        document = json.load(open(common.REFERENCE / f"{name}.json"))
        for r in document["results"]:
            where = region({"stratum": r.get("stratum"), "s": r["s"], "t": r["t"]})
            for key, channel in (("w", "W"), ("z", "Z")):
                block = r.get(channel) or {}
                if (block.get("persistent") or {}).get("status") == "ok":
                    out[key]["times"][where].append(block["persistent"]["wall_s"])
                if (block.get("syscall") or {}).get("status") == "ok":
                    out[key]["memory"].append(block["syscall"]["max_rss_kb"] * 1024)
    return out


def reduce_amplitudes(results, qcd):
    entries = results["amplitudes"]["entries"]
    old = old_references()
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
    counts = qcd["old_points"]
    for group in ("top2", "bot2", "mix2"):
        for sub, parts in (("all", SUBS), ("gg", ("gg",)), ("quarks", ("qqbar", "qg"))):
            cells = {}
            keys_all = []
            for cls in CLASSES:
                keys = [f"{group}/{p}" + ("" if cls == "node" else f"@{cls}") for p in parts]
                keys = [k for k in keys if k in entries]
                keys_all += keys
                new = [t for k in keys for t in per_point(entries[k]).values()]
                reference = [t for p in parts for t in qcd["old_times"].get(group, {}).get(p, {}).get(cls, {}).get("cpu_s", [])]
                if new or reference:
                    c = cell(new, reference)
                    c.update({"old_points": counts["finished"].get(cls, 0), "old_timeouts": counts["timeouts"].get(cls, 0),
                              "refused": sorted({i for k in keys for i in entries[k].get("refused") or ()}),
                              "t16": stats([w for k in keys for w in batch(entries[k])]),
                              "memory": {f: max(peak(entries[k], f"rss_{f}") for k in keys) for f in ("one_point", "batch")} if keys else None,
                              "first_use": common.median([first_use(entries[k]) for k in keys]) if keys else None})
                    cells[cls] = c
            node = [f"{group}/{p}" for p in parts]
            rows.append({"group": "two", "amplitude": group, "sub": sub, "cells": cells,
                         "t16": stats([w for k in node for w in batch(entries[k])]),
                         "one_core": stats([t for k in node for t in per_point(entries[k]).values()]),
                         "memory": {f: max(peak(entries[k], f"rss_{f}") for k in keys_all) for f in ("one_point", "batch")},
                         "first_use": [min(first_use(entries[k]) for k in keys_all), max(first_use(entries[k]) for k in keys_all)]})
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
