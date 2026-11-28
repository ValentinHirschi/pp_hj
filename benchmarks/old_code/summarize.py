#!/usr/bin/env python3
"""Write SUMMARY.md (next to this script) and benchmarks/reference/summary.json from the reference documents,
extra_measurements.json and kernel_startup.json.

The tables give, per point set, mode and channel: the number of successful evaluations, the wall time
(median, mean, 10th and 90th percentile, maximum), the CPU time and the peak resident memory, followed by
the failure counts, the agreement between the modes and the transport statistics. Only the Python standard
library is used.
"""

import argparse
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent


def fmt(value, digits=1):
    return "-" if value is None else f"{value:.{digits}f}"


def row(cells):
    return "| " + " | ".join(str(cell) for cell in cells) + " |"


def timing_table(summary):
    lines = [
        row(["mode", "channel", "ok / all", "wall median", "mean", "p10", "p90", "max", "CPU median", "CPU mean",
             "RSS median (MB)", "RSS max (MB)"]),
        row(["---"] * 12),
    ]
    for mode in ("syscall", "persistent"):
        for channel in ("W", "Z", "W+Z", "top", "W+Z+top"):
            block = summary["timing"].get(mode, {}).get(channel)
            if not block:
                continue
            wall, cpu = block["wall_s"], block["cpu_s"]
            rss = block.get("max_rss_mb", {})
            count = (f"{block['n_ok']} / {block['n_evaluations']}" if "n_ok" in block else f"{block['n_points']} points")
            lines.append(row([
                mode, channel, count, fmt(wall.get("median")), fmt(wall.get("mean")), fmt(wall.get("p10")),
                fmt(wall.get("p90")), fmt(wall.get("max")), fmt(cpu.get("median")), fmt(cpu.get("mean")),
                fmt(rss.get("median"), 0), fmt(rss.get("max"), 0)]))
    return lines


def section(document):
    summary = document["summary"]
    lines = [f"## {document['point_set']} ({len(document['results'])} points)", ""]
    for run in document["runs"]:
        host = run.get("host") or {}
        load = host.get("loadavg") or [None]
        lines.append(
            f"- run `{run['name']}`: {run['mode']}, channels {', '.join(run['channels'])}, {run['workers']} pinned "
            f"kernels, {run['n_evaluations']} evaluations, started {run['started_utc']}, 1-minute load average "
            f"{fmt(load[0], 0)} on {host.get('logical_cpus')} logical CPUs"
            + (f", wall {fmt(run.get('wall_s'), 0)} s" if run.get("wall_s") else "")
            + (f", licence retries {run['licence_retries']}" if run.get("licence_retries") else "")
            + ("" if run.get("complete", True) else ", stopped before the end"))
    lines += ["", "Times in seconds per evaluation (successful evaluations only).", ""]
    lines += timing_table(summary)
    extra = []
    for channel in ("W", "Z", "top"):
        block = summary["timing"].get("syscall", {}).get(channel)
        if block and block.get("kernel_boot_s", {}).get("n"):
            extra.append(f"- syscall {channel}: kernel start-up median {fmt(block['kernel_boot_s']['median'])} s "
                         f"(max {fmt(block['kernel_boot_s']['max'])}), script proper median "
                         f"{fmt(block['script_wall_s']['median'])} s (mean {fmt(block['script_wall_s']['mean'])})")
        block = summary["timing"].get("persistent", {}).get(channel)
        if block and block.get("wall_s_excluding_first_request_of_each_kernel", {}).get("n"):
            steady = block["wall_s_excluding_first_request_of_each_kernel"]
            extra.append(f"- persistent {channel}: without the first request of each kernel, median "
                         f"{fmt(steady['median'])} s, mean {fmt(steady['mean'])} s ({steady['n']} evaluations)")
    for run in document["runs"]:
        kernels = run.get("kernels")
        if kernels:
            extra.append(
                f"- run `{run['name']}`: {kernels['n']} kernels, start-up median {fmt(kernels['boot_s'].get('median'))} s, "
                f"start-up plus one-off loading median {fmt(kernels['boot_plus_load_s'].get('median'))} s, "
                f"requests per kernel median {fmt(kernels['requests_per_kernel'].get('median'), 0)}, peak RSS at kernel "
                f"exit median {fmt(kernels['final_max_rss_mb'].get('median'), 0)} MB, max "
                f"{fmt(kernels['final_max_rss_mb'].get('max'), 0)} MB")
    if extra:
        lines += [""] + extra
    for key, title in (("w_plus_z_by_stratum", "W + Z"), ("top_by_stratum", "Top loop")):
        strata = summary.get(key)
        if not strata or not strata["strata"]:
            continue
        lines += ["", f"{title} per point by stratum (seconds; the sample over-represents the expensive regions, "
                  "the last row weights the stratum means with the strata's shares of the old Monte Carlo table; "
                  "RSS is the largest peak resident memory of the point's evaluations):", "",
                  row(["stratum", "share of table", "points", "syscall wall median", "mean", "max", "syscall CPU mean",
                       "syscall RSS max (MB)", "persistent wall median", "mean", "max", "persistent CPU mean"]),
                  row(["---"] * 12)]
        for name, block in strata["strata"].items():
            a, b = block.get("syscall"), block.get("persistent")
            lines.append(row([
                name, f"{100 * block['share_of_table']:.2f} %", (a or b)["n_points"],
                fmt(a and a["wall_s"]["median"]), fmt(a and a["wall_s"]["mean"]), fmt(a and a["wall_s"]["max"]),
                fmt(a and a["cpu_s"]["mean"]), fmt(a and a["max_rss_mb"]["max"], 0),
                fmt(b and b["wall_s"]["median"]), fmt(b and b["wall_s"]["mean"]), fmt(b and b["wall_s"]["max"]),
                fmt(b and b["cpu_s"]["mean"])]))
        a, b = strata["population_weighted_mean"].get("syscall"), strata["population_weighted_mean"].get("persistent")
        lines.append(row(["**table-weighted mean**", "100 %", "", "", fmt(a and a["wall_s"]), "", fmt(a and a["cpu_s"]),
                          "", "", fmt(b and b["wall_s"]), "", fmt(b and b["cpu_s"])]))
    lines += ["", "Failures:", ""]
    any_failure = False
    for mode in ("syscall", "persistent"):
        for channel in ("W", "Z", "top"):
            block = summary["failures"].get(mode, {}).get(channel)
            if not block:
                continue
            detail = "; ".join(f"{count} x {label}" for label, count in sorted(block["by_reason"].items())) or "none"
            lines.append(f"- {mode} {channel}: {block['n_failed']} of {block['n_evaluations']} "
                         f"({100 * block['failure_rate']:.1f} %): {detail}")
            any_failure = any_failure or block["n_failed"] > 0
    lines += ["", "Agreement between the modes and repeatability (all printed digits):", ""]
    if not summary["agreement"]:
        lines.append("- no point of this set was evaluated in both modes or repeated")
    for channel, block in summary["agreement"].items():
        text = (f"- {channel}: {block['n_identical_printed_digits']} of {block['n_ok_in_both']} points that succeeded "
                f"in both modes are identical; same status on {block['n_same_status']} of "
                f"{block['n_points_with_both_modes']} points")
        if "n_repetitions" in block:
            text += f"; {block['n_repetitions_identical']} of {block['n_repetitions']} repeated evaluations identical"
        lines.append(text)
    if summary["transports"]:
        lines += ["", "Transports (persistent mode; distance is the Euclidean distance in (s, t, mH^2)/mV^2 between "
                  "the start point on the grid and the requested point, as used by the old nearest-point search):", ""]
        for channel, block in summary["transports"].items():
            seg, dist, wall = block["segments"], block["distance"], block["wall_s"]
            lines.append(
                f"- {channel}: {block['n_transports']} transports, {block['n_already_on_grid']} already on the grid; "
                f"segments median {fmt(seg.get('median'), 0)}, mean {fmt(seg.get('mean'), 2)}, max {fmt(seg.get('max'), 0)}; "
                f"distance median {dist.get('median', 0):.3g}, max {dist.get('max', 0):.3g}; time per transport median "
                f"{fmt(wall.get('median'), 2)} s, mean {fmt(wall.get('mean'), 2)} s, max {fmt(wall.get('max'), 1)} s"
                + "".join(f"; {family} median {fmt(s.get('median'), 2)} s" for family, s in block["by_family_wall_s"].items()))
    table = [r["matrix_elements"].get("ew_heft_over_table_minus_1") for r in document["results"]]
    table = [abs(x) for x in table if x is not None]
    if table:
        ordered = sorted(table)
        lines += ["", f"Old Monte Carlo table: |2 Re(EW HEFT^*) / table - 1| over {len(table)} points: median "
                  f"{ordered[len(ordered) // 2]:.1e}, maximum {ordered[-1]:.1e}."]
    return lines + [""]


def startup_section(document):
    lines = ["## Kernel start-up (`kernel_startup.json`)", "",
             f"Mathematica {document['mathematica_version']}; {document['host'].get('cpu_model')}, "
             f"{document['host']['logical_cpus']} logical CPUs; 1-minute load average "
             f"{fmt(document['host']['loadavg'][0], 0)} (first measurement). Medians over the repetitions of an empty "
             "script, and one evaluation of the check_sa W point through `run_syscall.wl`. The `fresh_userbase_*` "
             "configurations give every start a new, empty user base directory, i.e. they are the first start of a "
             "fresh installation (see `README.md`).", "",
             row(["configuration", "threads", "empty: wall", "user", "sys", "RSS (MB)",
                  "W call: wall", "user", "sys", "RSS (MB)", "email digits"]),
             row(["---"] * 11)]
    for name, block in document["configurations"].items():
        median = block["empty_script"]["median"]
        call = block.get("check_sa_W_call") or {}
        lines.append(row([
            name, fmt(median.get("threads"), 0), fmt(median.get("wall_s")), fmt(median.get("user_s")),
            fmt(median.get("sys_s")), fmt((median.get("max_rss_kb") or 0) / 1024, 0),
            fmt(call.get("wall_s")), fmt(call.get("user_s")), fmt(call.get("sys_s")),
            fmt(call["max_rss_kb"] / 1024 if call.get("max_rss_kb") else None, 0),
            {True: "identical", False: "DIFFERENT", None: "-"}[call.get("reproduces_email")]]))
    return lines + [""]


def spread(block, digits=2):
    return (f"median {fmt(block.get('median'), digits)}, mean {fmt(block.get('mean'), digits)}, "
            f"p10 {fmt(block.get('p10'), digits)}, p90 {fmt(block.get('p90'), digits)}, max {fmt(block.get('max'), digits)}")


def extra_section(document):
    lines = ["## Paired comparisons (`extra_measurements.json`)", "",
             "Each comparison uses the evaluations (point and channel) that succeeded in both runs.", ""]
    comparisons = document["comparisons"]
    for name, block in (comparisons.get("syscall_overhead") or {}).items():
        lines.append(
            f"- **Per-call overhead of system-call mode** (`{block['runs']['syscall_script']}` vs "
            f"`{block['runs']['persistent']}`, {block['n_common_ok']} evaluations"
            + (f", {block['n_left_out_slow_kernel_start']} with a slow kernel start left out"
               if block.get("n_left_out_slow_kernel_start") else "")
            + "): script proper minus persistent "
            f"request, in seconds: {spread(block['syscall_script_minus_persistent_s'])}; ratio of the summed times "
            f"{block['sum_ratio']:.3f}; kernel start-up in addition: median "
            f"{fmt(block['syscall_kernel_boot_s'].get('median'), 2)} s. Identical printed digits in "
            f"{block['n_identical_printed_digits']} of {block['n_common_ok']}.")
    block = comparisons.get("preload")
    if block:
        lines.append(
            f"- **Loading static data once** (`{block['runs']['once']}` vs `{block['runs']['per_request']}`, "
            f"{block['n_common_ok']} evaluations): time per request when everything is reloaded as in the original fifo "
            f"script minus time with preloading, in seconds: {spread(block['per_request_minus_once_s'])}; ratio of the "
            f"summed times {block['sum_ratio']:.3f}. Identical printed digits in {block['n_identical_printed_digits']} "
            f"of {block['n_common_ok']}.")
    for name, block in (comparisons.get("clear_cache") or {}).items():
        as_is, cleared = block["memory_as_is"], block["memory_cleared"]
        ageing = "; ".join(
            f"{entry['memory_in_use_gb_from']} to {entry['memory_in_use_gb_to']} GB: {entry['median_ratio']:.2f} "
            f"({entry['n']})" for entry in block["time_ratio_as_is_over_cleared_by_memory_in_use"])
        lines.append(
            f"- **Memory growth of the persistent kernel, channels {', '.join(block['channels'])}** "
            f"(`{block['runs']['as_is']}` vs `{block['runs']['cleared']}`, {block['n_common_ok']} evaluations): memory "
            f"in use grows per request by {spread(block['growth_per_request_as_is_mb'], 0)} MB as the old code runs, "
            f"and by {spread(block['growth_per_request_cleared_mb'], 0)} MB with `ClearSystemCache[]` after each "
            f"request. Peak resident memory of the kernel while serving these points: median "
            f"{fmt(as_is['vm_hwm_mb'].get('median'), 0)} MB (max {fmt(as_is['vm_hwm_mb'].get('max'), 0)}) as is, median "
            f"{fmt(cleared['vm_hwm_mb'].get('median'), 0)} MB (max {fmt(cleared['vm_hwm_mb'].get('max'), 0)}) cleared. "
            f"Time per request as is minus cleared, in seconds: {spread(block['as_is_minus_cleared_s'])}; ratio of the "
            f"summed times {block['sum_ratio']:.3f}. Median time ratio as is / cleared by the memory in use of the "
            f"as-is kernel (number of evaluations): {ageing}. Identical printed digits in "
            f"{block['n_identical_printed_digits']} of {block['n_common_ok']}.")
    block = comparisons.get("hj1l_grow")
    if block:
        lines.append(
            f"- **One-loop script with a growing grid, system-call mode** (`{block['runs']['reset']}` vs "
            f"`{block['runs']['grow']}`, {block['n_common_ok']} evaluations): seconds per call with the grid reset "
            f"before each call: {spread(block['reset_s'])}; with the grid growing as in the old production: "
            f"{spread(block['grow_s'])}; "
            f"ratio of the summed times {block['sum_ratio']:.2f}. Identical printed digits in "
            f"{block['n_identical_printed_digits']} of {block['n_common_ok']}; largest difference of a printed number "
            f"relative to the largest printed number of its point {block['max_difference_relative_to_largest_value']:.1e} "
            f"(component by component up to {block['max_relative_difference_of_values']:.1e}, in components that "
            f"nearly cancel).")
    return lines + [""]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = pathlib.Path(__file__).resolve().parents[1] / "reference"
    parser.add_argument("--reference", type=pathlib.Path, default=default)
    parser.add_argument("--sets", default="check_sa,mc200,scan")
    args = parser.parse_args()
    lines = ["# Old-code baseline: timing, memory and failure summary", "",
             "Generated by `summarize.py` from the reference documents in `benchmarks/reference`; do not edit by "
             "hand. Definitions and the measurement protocol are in `README.md`, the schemas in `REFERENCE.md`.", ""]
    machine = {}
    for name in args.sets.split(","):
        path = args.reference / f"{name}.json"
        if path.exists():
            document = json.loads(path.read_text())
            lines += section(document)
            machine[name] = {"runs": document["runs"], "summary": document["summary"]}
    output = {"schema": "pp_hj.old_code_summary.v1", "point_sets": machine}
    extra = args.reference / "extra_measurements.json"
    if extra.exists():
        comparisons = json.loads(extra.read_text())
        lines += extra_section(comparisons)
        output["comparisons"] = comparisons["comparisons"]
    startup = args.reference / "kernel_startup.json"
    if startup.exists():
        startup_document = json.loads(startup.read_text())
        lines += startup_section(startup_document)
        output["kernel_startup"] = {
            name: {"empty_script_median": block["empty_script"]["median"],
                   "check_sa_W_call": {key: (block.get("check_sa_W_call") or {}).get(key) for key in
                                       ("wall_s", "user_s", "sys_s", "max_rss_kb", "reproduces_email")}}
            for name, block in startup_document["configurations"].items()}
    (HERE / "SUMMARY.md").write_text("\n".join(lines))
    (args.reference / "summary.json").write_text(json.dumps(output, indent=1) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
