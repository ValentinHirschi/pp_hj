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
repetitions for the determinism check. The timing statistics use every evaluation of the reference run
(the reference entry and its repetitions within that run, e.g. from --repeat); repetitions from other runs
(other configurations or other times) enter only the determinism check.
"""

import argparse
import hashlib
import json
import pathlib
import random
import statistics

import old_me

SCHEMA = "pp_hj.old_code_reference.v1"
CHANNELS = ("W", "Z", "top")
MODES = ("syscall", "persistent")
# The old grid filler gave one W + Z matrix element 700 s (the benchmark runs allow 700 s per boson).
OLD_LIMIT_PER_MATRIX_ELEMENT_S = 700.0
# Stratified bootstrap of the table-weighted means: fixed seed, so that the collection is reproducible.
BOOTSTRAP_REPLICATES = 10000
BOOTSTRAP_SEED = 20261128
# Thresholds for counting points in the comparison with the old Monte Carlo table.
TABLE_THRESHOLDS = (1e-12, 1e-10)
# Measurements kept with a repetition (enough to use it in the timing statistics of its run).
REPETITION_KEYS = {
    "syscall": ("wall_s", "user_s", "sys_s", "max_rss_kb", "kernel_boot_s", "script_wall_s", "cpu"),
    "persistent": ("wall_s", "user_s", "sys_s", "max_rss_kb", "peak_bytes_during", "index_in_kernel",
                   "kernel_generation", "cpu"),
}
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


def cpu_of(entry):
    return entry["user_s"] + entry["sys_s"] if entry.get("user_s") is not None else None


def reference_run_evaluations(channel_block, mode):
    """The reference entry of a channel and mode followed by its repetitions within the same run (--repeat):
    every evaluation made under the reference configuration, in the order of the run's result file.
    Repetitions from other runs (other configurations or other times) only enter the determinism check."""
    reference = channel_block[mode]
    return [reference] + [rep for rep in channel_block.get("repetitions", [])
                          if rep["mode"] == mode and rep["run"] == reference["run"]]


def first_request_one_off(groups):
    """Paired estimate of the one-off cost (first-use autoloading) of the first request of a channel in a
    persistent kernel.

    `groups` holds, per point, the evaluations of one channel in the reference run. A kernel is identified
    by (run, cpu, kernel_generation). Wherever the first request of the channel in a kernel was repeated
    later in the same kernel (same point), the estimate is the first request's time minus the median time
    of the repeats. A plain comparison of first and later requests over different points would instead
    measure the kinematics of whichever points came first."""
    def kernel(entry):
        return entry["run"], entry.get("cpu"), entry.get("kernel_generation")

    first_index = {}
    for entry in (e for group in groups for e in group if e.get("index_in_kernel") is not None):
        key = kernel(entry)
        first_index[key] = min(first_index.get(key, entry["index_in_kernel"]), entry["index_in_kernel"])
    wall, cpu = [], []
    for group in groups:
        by_kernel = {}
        for entry in group:
            if entry.get("index_in_kernel") is not None:
                by_kernel.setdefault(kernel(entry), []).append(entry)
        for key, entries in by_kernel.items():
            entries.sort(key=lambda e: e["index_in_kernel"])
            first, later = entries[0], [e for e in entries[1:] if e["status"] == "ok"]
            if first["index_in_kernel"] != first_index[key] or first["status"] != "ok" or not later:
                continue
            wall.append(first["wall_s"] - statistics.median(e["wall_s"] for e in later))
            cpu.append(cpu_of(first) - statistics.median(cpu_of(e) for e in later))
    return {"n_kernels": len(first_index), "n_pairs": len(wall), "wall_s": stats(wall), "cpu_s": stats(cpu)}


def bootstrap_interval(values):
    ordered = sorted(values)
    return {"se": statistics.stdev(values), "ci68": [percentile(ordered, 0.16), percentile(ordered, 0.84)],
            "ci95": [percentile(ordered, 0.025), percentile(ordered, 0.975)]}


def stratified_bootstrap(samples, replicates=BOOTSTRAP_REPLICATES, seed=BOOTSTRAP_SEED):
    """Sampling uncertainty of a table-weighted mean.

    `samples` lists (share, [(wall, cpu), ...]) per stratum, in a fixed order. Each replicate draws as many
    points as the stratum has, with replacement, within every stratum and recomputes the weighted means of
    wall and CPU time from the same draw. Returns the standard deviation of the replicates (`se`) and the
    central 68 % and 95 % intervals."""
    rng = random.Random(seed)
    walls, cpus = [], []
    for _ in range(replicates):
        wall = cpu = 0.0
        for share, points in samples:
            draw = rng.choices(points, k=len(points))
            wall += share * sum(p[0] for p in draw) / len(draw)
            cpu += share * sum(p[1] for p in draw) / len(draw)
        walls.append(wall)
        cpus.append(cpu)
    return {"method": "stratified bootstrap: the points of each stratum are resampled with replacement, the "
                      "strata's shares of the table are kept fixed; sampling uncertainty of the sampled points "
                      "only (not the run-to-run spread from the host load)",
            "replicates": replicates, "seed": seed, "wall_s": bootstrap_interval(walls),
            "cpu_s": bootstrap_interval(cpus)}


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
    point of the old Monte Carlo table costs, with its sampling uncertainty from a stratified bootstrap. A
    point counts when all of `channels` succeeded in the mode (its reference evaluations);
    `max_rss_mb` is the largest peak resident memory among its evaluations.
    """
    total = sum(stratum["n_in_table"] for stratum in strata)
    out = {"channels": list(channels), "strata": {}, "population_weighted_mean": {}}
    for mode in MODES:
        weighted_wall, weighted_cpu, complete, samples = 0.0, 0.0, True, []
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
            samples.append((share, list(zip(walls, cpus))))
        if complete:
            out["population_weighted_mean"][mode] = {"wall_s": weighted_wall, "cpu_s": weighted_cpu,
                                                     "bootstrap": stratified_bootstrap(samples)}
    return out


def table_comparison(results, strata):
    """|2 Re(EW HEFT^*) / table - 1|: the squared matrix element assembled from the reference form factors
    against the value the old production stored in its Monte Carlo table, overall and per stratum."""
    rows = [(r, abs(r["matrix_elements"]["ew_heft_over_table_minus_1"])) for r in results
            if r["matrix_elements"].get("ew_heft_over_table_minus_1") is not None]
    if not rows:
        return None

    def block(values):
        out = stats(values)
        for threshold in TABLE_THRESHOLDS:
            out[f"n_above_{threshold:.0e}"] = sum(1 for v in values if v > threshold)
        return out

    worst = max(rows, key=lambda row: row[1])
    return {
        "quantity": "|2 Re(EW HEFT^*) from the reference form factors / value in the old table - 1|",
        "all": block([v for _, v in rows]),
        "by_stratum": {name: block([v for r, v in rows if r.get("stratum") == name]) for name in strata
                       if any(r.get("stratum") == name for r, _ in rows)},
        "worst": {"id": worst[0]["id"], "stratum": worst[0].get("stratum"), "value": worst[1]},
    }


def summarise(results):
    summary = {"timing": {}, "failures": {}, "agreement": {}, "transports": {}, "old_time_limit": {}}
    limit = OLD_LIMIT_PER_MATRIX_ELEMENT_S
    for mode in MODES:
        for channel in CHANNELS:
            groups = [reference_run_evaluations(r[channel], mode) for r in results if r.get(channel) and mode in r[channel]]
            if not groups:
                continue
            entries = [entry for group in groups for entry in group]
            ok = [e for e in entries if e["status"] == "ok"]
            block = {
                "n_points": len(groups), "n_evaluations": len(entries), "n_ok": len(ok),
                "wall_s": stats([e["wall_s"] for e in ok]),
                "cpu_s": stats([cpu_of(e) for e in ok]),
                "max_rss_mb": stats([e["max_rss_kb"] / 1024.0 for e in ok if e["max_rss_kb"]]),
                "wall_s_all_including_failures": stats([e["wall_s"] for e in entries]),
            }
            if len(entries) > len(groups):
                block["first_evaluation_wall_s"] = stats([g[0]["wall_s"] for g in groups if g[0]["status"] == "ok"])
                block["first_evaluation_cpu_s"] = stats([cpu_of(g[0]) for g in groups if g[0]["status"] == "ok"])
            if mode == "syscall":
                block["kernel_boot_s"] = stats([e.get("kernel_boot_s") for e in ok])
                block["script_wall_s"] = stats([e.get("script_wall_s") for e in ok])
            else:
                block["first_request_one_off"] = first_request_one_off(groups)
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
            walls = [e["wall_s"] for e in entries if e["wall_s"] is not None]
            summary["old_time_limit"].setdefault(mode, {}).setdefault("per_evaluation", {})[channel] = {
                "n_evaluations": len(walls), "n_above": sum(1 for w in walls if w > limit),
                "max_wall_s": max(walls) if walls else None}
        # W + Z per point: what one phase-space point costs for the EW amplitude; W + Z + top: all form
        # factors of the old plugin at one point. Evaluations repeated within the reference run are paired
        # in their order (the k-th W with the k-th Z).
        for label, group_channels in (("W+Z", ("W", "Z")), ("W+Z+top", ("W", "Z", "top"))):
            combined_wall, combined_cpu, points, above = [], [], 0, []
            for r in results:
                lists = [reference_run_evaluations(r[c], mode) for c in group_channels if r.get(c) and mode in r[c]]
                if len(lists) != len(group_channels):
                    continue
                counted = False
                for k in range(min(len(entries) for entries in lists)):
                    group = [entries[k] for entries in lists]
                    if all(e["status"] == "ok" for e in group):
                        combined_wall.append(sum(e["wall_s"] for e in group))
                        combined_cpu.append(sum(cpu_of(e) for e in group))
                        counted = True
                        if label == "W+Z" and combined_wall[-1] > limit:
                            above.append({"id": r["id"], "stratum": r.get("stratum"),
                                          "wall_s": combined_wall[-1], "cpu_s": combined_cpu[-1]})
                points += counted
            if combined_wall:
                summary["timing"].setdefault(mode, {})[label] = {
                    "n_points": points, "n_evaluations": len(combined_wall),
                    "wall_s": stats(combined_wall), "cpu_s": stats(combined_cpu)}
            if label == "W+Z" and combined_wall:
                summary["old_time_limit"].setdefault(mode, {})["per_w_plus_z_matrix_element"] = {
                    "n_points": points, "n_evaluations": len(combined_wall), "n_above": len(above),
                    "above": sorted(above, key=lambda a: -a["wall_s"])}
    if summary["old_time_limit"]:
        summary["old_time_limit"] = {
            "limit_s": limit,
            "note": "the old grid filler allowed 700 s per W + Z matrix element (three attempts); the benchmark "
                    "runs allow 700 s per evaluation, i.e. per boson (one attempt). Counts of evaluations "
                    "(per_evaluation) and of W + Z sums (per_w_plus_z_matrix_element, successful evaluations "
                    "only) whose wall time exceeds the limit",
            **summary["old_time_limit"]}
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
                repetition = {"run": header["name"], "mode": mode, "status": entry["status"], "values": entry["values"]}
                repetition.update({key: entry.get(key) for key in REPETITION_KEYS[mode]})
                repetition["identical_to_reference"] = (entry["status"] == reference["status"]
                                                        and entry["values"] == reference["values"])
                slot.setdefault("repetitions", []).append(repetition)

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
            "masses_passed": {"W": "%.17e" % ew["MW"], "Z": "%.17e" % old_me.OLD_CARD["MZ"], "top": "%.17e" % old_me.OLD_CARD["MT"]},
            "parameters_for_matrix_elements": dict(old_me.OLD_CARD, MW=ew["MW"]),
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
            "summary_timing": "statistics over every evaluation of the reference run of a channel and mode (the "
                              "reference entry and its repetitions within that run); repetitions from other runs "
                              "enter only the determinism check",
        },
        "runs": runs,
        "summary": summarise(results),
        "results": results,
    }
    if points_doc.get("strata"):
        document["summary"]["w_plus_z_by_stratum"] = by_stratum(results, points_doc["strata"], ("W", "Z"))
        document["summary"]["top_by_stratum"] = by_stratum(results, points_doc["strata"], ("top",))
    comparison = table_comparison(results, [stratum["name"] for stratum in points_doc.get("strata") or []])
    if comparison:
        document["summary"]["table_comparison"] = comparison
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(document, indent=None, separators=(",", ":")) + "\n")
    print(f"wrote {out} ({out.stat().st_size / 1e6:.2f} MB, {len(results)} points)")
    print(json.dumps(document["summary"]["agreement"], indent=1))
    print(json.dumps(document["summary"]["failures"], indent=1))


if __name__ == "__main__":
    main()
