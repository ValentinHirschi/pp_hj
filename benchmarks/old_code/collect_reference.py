#!/usr/bin/env python3
"""Merge the result files of run_benchmark.py into one reference document per point set.

Writes benchmarks/reference/<set>.json (schema pp_hj.old_code_reference.v1, documented in
benchmarks/old_code/REFERENCE.md): for every point the inputs, the old code's form factors per channel and
mode with all printed digits, status and failure reason, the measurements, and the squared matrix elements
assembled from the form factors as the old plugin did (old_me.py). A timing and failure summary is embedded
under "summary". Only the Python standard library is used.

Usage:
  collect_reference.py --points benchmarks/points/mc200.json --runs RUN [RUN ...] [--out FILE]
where each RUN is a directory written by run_benchmark.py (it holds results.jsonl). When a channel and mode
occurs in several runs, the first run listed provides the reference entry and the others are used as
repetitions for the determinism check.
"""

import argparse
import hashlib
import json
import pathlib
import statistics

import old_me

SCHEMA = "pp_hj.old_code_reference.v1"
CHANNELS = ("W", "Z", "top")
MODES = ("syscall", "persistent")
EVAL_KEYS = {
    "syscall": ("status", "failure_reason", "values", "wall_s", "user_s", "sys_s", "max_rss_kb", "exit_code",
                "kernel_boot_s", "script_wall_s", "script_cpu_s", "kernel_max_memory_bytes",
                "involuntary_context_switches", "cpu", "loadavg_start", "started_utc"),
    "persistent": ("status", "failure_reason", "values", "wall_s", "user_s", "sys_s", "max_rss_kb",
                   "peak_bytes_during", "mem_in_use_bytes", "index_in_kernel", "kernel_generation", "cpu",
                   "loadavg_end", "finished_utc"),
}


def load_run(directory):
    """(header, evaluations, kernel records, end record) of a run directory.

    The run is named after its directory (a run that was renamed afterwards keeps its original name under
    `name_at_start`)."""
    header, evals, kernels, end = None, [], [], None
    with open(pathlib.Path(directory) / "results.jsonl") as handle:
        for line in handle:
            record = json.loads(line)
            kind = record["type"]
            if kind == "run":
                header = record
            elif kind == "eval":
                evals.append(record)
            elif kind == "kernel":
                kernels.append(record)
            elif kind == "end":
                end = record
    name = pathlib.Path(directory).resolve().name
    if header.get("name") != name:
        header["name_at_start"] = header.get("name")
        header["name"] = name
    return header, evals, kernels, end


def compact_eval(record, mode):
    entry = {key: record.get(key) for key in EVAL_KEYS[mode]}
    if mode == "persistent" and record.get("transports") is not None:
        entry["time_to_transports_done_s"] = (record.get("marks") or {}).get("transports_done")
        entry["time_to_form_factors_done_s"] = (record.get("marks") or {}).get("ff_done")
        entry["transports"] = [
            {"family": t["family"], "crossing": t["crossing"], "segments": t["segments"],
             "distance": t["distance"], "start": t["from_float"], "end": t["to_float"],
             "delta_start": t["delta0"], "delta_end": t["delta"], "wall_s": t["wall_s"]}
            for t in record["transports"]
        ]
    return entry


def percentile(values, fraction):
    ordered = sorted(values)
    if not ordered:
        return None
    position = fraction * (len(ordered) - 1)
    low = int(position)
    high = min(low + 1, len(ordered) - 1)
    return ordered[low] + (ordered[high] - ordered[low]) * (position - low)


def stats(values):
    values = [value for value in values if value is not None]
    if not values:
        return {"n": 0}
    return {"n": len(values), "median": statistics.median(values), "mean": statistics.fmean(values),
            "p10": percentile(values, 0.10), "p90": percentile(values, 0.90), "min": min(values), "max": max(values)}


def reason_class(entry):
    """A short, stable label for a failure."""
    if entry["status"] == "timeout":
        return "timeout"
    reason = entry.get("failure_reason") or ""
    # The old error log entry reads {{"text"}, ": p0 -> p1"}; keep the text only.
    for opener in ('{{"', '"'):
        if reason.startswith(opener):
            reason = reason[len(opener):]
            break
    text = reason.split('"')[0].split(":")[0].strip()
    return f"{entry['status']}: {text[:60]}" if text else entry["status"]


def by_stratum(results, strata, channels):
    """Cost per point of `channels` (summed) for each stratum, and the mean weighted with the strata's shares
    of the old table.

    The sample over-represents the expensive regions on purpose; the weighted mean estimates what an average
    point of the old Monte Carlo table costs. A point counts when all of `channels` succeeded in the mode;
    `max_rss_mb` is the largest peak resident memory among its evaluations.
    """
    total = sum(stratum["n_in_table"] for stratum in strata)
    out = {"channels": list(channels), "strata": {}, "population_weighted_mean": {}}
    for mode in MODES:
        weighted_wall, weighted_cpu, complete = 0.0, 0.0, True
        for stratum in strata:
            walls, cpus, rss, failed = [], [], [], 0
            for r in results:
                if r.get("stratum") != stratum["name"]:
                    continue
                group = [r[c][mode] for c in channels if r.get(c) and mode in r[c]]
                if len(group) != len(channels):
                    continue
                if all(e["status"] == "ok" for e in group):
                    walls.append(sum(e["wall_s"] for e in group))
                    cpus.append(sum(e["user_s"] + e["sys_s"] for e in group))
                    rss.append(max(e["max_rss_kb"] for e in group) / 1024.0)
                else:
                    failed += 1
            if not walls:
                complete = False
                continue
            share = stratum["n_in_table"] / total
            out["strata"].setdefault(stratum["name"], {"share_of_table": share, "definition": stratum["definition"]})[mode] = {
                "n_points": len(walls), "n_failed": failed, "wall_s": stats(walls), "cpu_s": stats(cpus),
                "max_rss_mb": stats(rss)}
            weighted_wall += share * statistics.fmean(walls)
            weighted_cpu += share * statistics.fmean(cpus)
        if complete:
            out["population_weighted_mean"][mode] = {"wall_s": weighted_wall, "cpu_s": weighted_cpu}
    return out


def summarise(results):
    summary = {"timing": {}, "failures": {}, "agreement": {}, "transports": {}}
    for mode in MODES:
        for channel in CHANNELS:
            entries = [r[channel][mode] for r in results if r.get(channel) and mode in r[channel]]
            if not entries:
                continue
            ok = [e for e in entries if e["status"] == "ok"]
            block = {
                "n_evaluations": len(entries), "n_ok": len(ok),
                "wall_s": stats([e["wall_s"] for e in ok]),
                "cpu_s": stats([e["user_s"] + e["sys_s"] for e in ok if e["user_s"] is not None]),
                "max_rss_mb": stats([e["max_rss_kb"] / 1024.0 for e in ok if e["max_rss_kb"]]),
                "wall_s_all_including_failures": stats([e["wall_s"] for e in entries]),
            }
            if mode == "syscall":
                block["kernel_boot_s"] = stats([e.get("kernel_boot_s") for e in ok])
                block["script_wall_s"] = stats([e.get("script_wall_s") for e in ok])
            else:
                steady = [e for e in ok if e.get("index_in_kernel") != 1]
                block["wall_s_excluding_first_request_of_each_kernel"] = stats([e["wall_s"] for e in steady])
                block["peak_bytes_during_request_mb"] = stats(
                    [e["peak_bytes_during"] / 1048576.0 for e in ok if e.get("peak_bytes_during")])
            summary["timing"].setdefault(mode, {})[channel] = block
            failures = {}
            for entry in entries:
                if entry["status"] != "ok":
                    label = reason_class(entry)
                    failures[label] = failures.get(label, 0) + 1
            summary["failures"].setdefault(mode, {})[channel] = {
                "n_evaluations": len(entries), "n_failed": len(entries) - len(ok),
                "failure_rate": (len(entries) - len(ok)) / len(entries), "by_reason": failures}
        # W + Z per point: what one phase-space point costs for the EW amplitude; W + Z + top: all form
        # factors of the old plugin at one point.
        for label, group_channels in (("W+Z", ("W", "Z")), ("W+Z+top", ("W", "Z", "top"))):
            combined_wall, combined_cpu = [], []
            for r in results:
                group = [r[c][mode] for c in group_channels if r.get(c) and mode in r[c]]
                if len(group) == len(group_channels) and all(e["status"] == "ok" for e in group):
                    combined_wall.append(sum(e["wall_s"] for e in group))
                    combined_cpu.append(sum(e["user_s"] + e["sys_s"] for e in group))
            if combined_wall:
                summary["timing"].setdefault(mode, {})[label] = {
                    "n_points": len(combined_wall), "wall_s": stats(combined_wall), "cpu_s": stats(combined_cpu)}
    for channel in CHANNELS:
        both = [r[channel] for r in results if r.get(channel) and all(m in r[channel] for m in MODES)]
        if not both:
            continue
        ok_both = [c for c in both if all(c[m]["status"] == "ok" for m in MODES)]
        summary["agreement"][channel] = {
            "n_points_with_both_modes": len(both),
            "n_ok_in_both": len(ok_both),
            "n_identical_printed_digits": sum(1 for c in ok_both if c["syscall"]["values"] == c["persistent"]["values"]),
            "n_same_status": sum(1 for c in both if c["syscall"]["status"] == c["persistent"]["status"]),
        }
        repeats = [c["repetitions"] for c in (r[channel] for r in results if r.get(channel)) if c.get("repetitions")]
        if repeats:
            flat = [rep for group in repeats for rep in group]
            summary["agreement"][channel]["n_repetitions"] = len(flat)
            summary["agreement"][channel]["n_repetitions_identical"] = sum(1 for rep in flat if rep["identical_to_reference"])
    for channel in CHANNELS:
        transports = [t for r in results if r.get(channel) and "persistent" in r[channel]
                      for t in (r[channel]["persistent"].get("transports") or [])]
        moved = [t for t in transports if t["segments"]]
        if transports:
            summary["transports"][channel] = {
                "n_transports": len(transports), "n_already_on_grid": len(transports) - len(moved),
                "segments": stats([t["segments"] for t in moved]),
                "distance": stats([t["distance"] for t in moved]),
                "wall_s": stats([t["wall_s"] for t in moved]),
                "by_family_wall_s": {family: stats([t["wall_s"] for t in moved if t["family"] == family])
                                     for family in sorted({t["family"] for t in moved})},
            }
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--points", type=pathlib.Path, required=True)
    parser.add_argument("--runs", nargs="+", type=pathlib.Path, required=True)
    parser.add_argument("--out", type=pathlib.Path)
    args = parser.parse_args()
    points_text = args.points.read_bytes()
    points_doc = json.loads(points_text)
    out = args.out or pathlib.Path(__file__).resolve().parents[1] / "reference" / f"{points_doc['name']}.json"

    by_point = {point["id"]: {} for point in points_doc["points"]}
    runs = []
    for directory in args.runs:
        header, evals, kernels, end = load_run(directory)
        mode = header["mode"]
        run_info = {key: header.get(key) for key in (
            "name", "mode", "channels", "timeout_s", "preload", "hj1l_reset", "clear_cache", "workers", "cpus", "host",
            "mathematica_version", "environment", "started_utc")}
        run_info["n_evaluations"] = len(evals)
        run_info["complete"] = end is not None
        if header.get("name_at_start"):
            run_info["name_at_start"] = header["name_at_start"]
        if end:
            run_info["wall_s"] = end["wall_s"]
            run_info["licence_retries"] = end.get("licence_retries")
            run_info["loadavg_end"] = end.get("loadavg")
        if kernels:
            ready = [k["startup"]["ready_s"] for k in kernels if k.get("startup")]
            boot = [k["startup"]["boot_s"] for k in kernels if k.get("startup")]
            run_info["kernels"] = {
                "n": len(kernels),
                "boot_s": stats(boot),
                "boot_plus_load_s": stats(ready),
                "final_max_rss_mb": stats([k["max_rss_kb"] / 1024.0 for k in kernels]),
                "requests_per_kernel": stats([k["requests_settled"] for k in kernels]),
                "problems": [k["problem"] for k in kernels if k.get("problem")],
            }
        runs.append(run_info)
        for record in evals:
            if record["point_id"] not in by_point:
                continue
            slot = by_point[record["point_id"]].setdefault(record["channel"], {})
            entry = compact_eval(record, mode)
            entry["run"] = header["name"]
            if mode not in slot:
                slot[mode] = entry
            else:
                reference = slot[mode]
                slot.setdefault("repetitions", []).append({
                    "run": header["name"], "mode": mode, "status": entry["status"], "values": entry["values"],
                    "wall_s": entry["wall_s"],
                    "identical_to_reference": entry["status"] == reference["status"] and entry["values"] == reference["values"]})

    results = []
    for point in points_doc["points"]:
        entry = {"id": point["id"], "s": point["s"], "t": point["t"], "mH": point["mH"],
                 "alpha_s": point["alpha_s"], "old_code_args": point["old_code_args"], "tags": point["tags"]}
        for key in ("stratum", "table_me", "sqrt_s", "pt"):
            if key in point:
                entry[key] = point[key]
        channels = by_point[point["id"]]
        best = {}
        for channel in CHANNELS:
            if channel not in channels:
                continue
            entry[channel] = channels[channel]
            modes_present = [m for m in MODES if m in channels[channel]]
            if len(modes_present) == 2:
                a, b = channels[channel]["syscall"], channels[channel]["persistent"]
                entry[channel]["modes_agree"] = a["status"] == b["status"] and a["values"] == b["values"]
            for mode in modes_present:
                if channels[channel][mode]["status"] == "ok":
                    best.setdefault(channel, channels[channel][mode]["values"])
        entry["matrix_elements"] = old_me.matrix_elements(
            point["s"], point["t"], point["alpha_s"], best.get("W"), best.get("Z"), best.get("top"))
        if "table_me" in point and entry["matrix_elements"]["ew_heft"] is not None:
            entry["matrix_elements"]["ew_heft_over_table_minus_1"] = entry["matrix_elements"]["ew_heft"] / point["table_me"] - 1.0
        results.append(entry)

    ew = old_me.electroweak()
    document = {
        "schema": SCHEMA,
        "point_set": points_doc["name"],
        "points_file": f"benchmarks/points/{args.points.name}",
        "points_sha256": hashlib.sha256(points_text).hexdigest(),
        "old_code": {
            "plugin": "higgsew (aschweitzer-higgsew-b117233073e7), scripts expew.wls / expew_fifo.wls / exphj1l.wls",
            "masses_passed": {"W": "%.17e" % ew["MW"], "Z": "%.17e" % old_me.LEGACY["MZ"], "top": "%.17e" % old_me.LEGACY["MT"]},
            "parameters_for_matrix_elements": dict(old_me.LEGACY, MW=ew["MW"]),
        },
        "conventions": {
            "values": "eight strings exactly as the old code printed them: Re F1..F4, then Im F1..F4, in the old "
                      "normalisation (two-loop: including -1/(4 pi)^4 and mV^-4; one-loop: i/(16 pi^2) and mT^-3)",
            "times": "seconds; syscall: whole process from wait4 (wall, user and system CPU time), persistent: "
                     "measured inside the kernel per request",
            "max_rss_kb": "peak resident set size; syscall: of the process, persistent: VmHWM of the kernel "
                          "at the end of the request (cumulative over the kernel's life)",
            "matrix_elements": "helicity- and colour-summed, averaged squared matrix elements assembled with "
                               "old_me.py from the old form factors and the point's alpha_s",
        },
        "runs": runs,
        "summary": summarise(results),
        "results": results,
    }
    if points_doc.get("strata"):
        document["summary"]["w_plus_z_by_stratum"] = by_stratum(results, points_doc["strata"], ("W", "Z"))
        document["summary"]["top_by_stratum"] = by_stratum(results, points_doc["strata"], ("top",))
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(document, indent=None, separators=(",", ":")) + "\n")
    print(f"wrote {out} ({out.stat().st_size / 1e6:.2f} MB, {len(results)} points)")
    print(json.dumps(document["summary"]["agreement"], indent=1))
    print(json.dumps(document["summary"]["failures"], indent=1))


if __name__ == "__main__":
    main()
