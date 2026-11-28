#!/usr/bin/env python3
"""Write SUMMARY.md and summary.json from the reference documents, extra_measurements.json and
kernel_startup.json.

The tables give, per point set, mode and channel: the number of successful evaluations, the wall time
(median, mean, 10th and 90th percentile, maximum), the CPU time and the peak resident memory, followed by
the failure counts, the agreement between the modes and the transport statistics. Only the Python standard
library is used.

summary.json is written into the --reference directory. SUMMARY.md goes to --summary-out; by default that
is the committed SUMMARY.md next to this script when --reference is the default directory
(benchmarks/reference), and SUMMARY.md inside the --reference directory otherwise, so that summarising a
scratch copy never overwrites the committed tables.
"""

import argparse
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
DEFAULT_REFERENCE = HERE.parent / "reference"


def fmt(value, digits=1):
    return "-" if value is None else f"{value:.{digits}f}"


def plural(count, word):
    return f"{count} {word}" + ("" if count == 1 else "s")


def summary_path(reference, summary_out=None):
    """Where SUMMARY.md goes: --summary-out if given; the committed file next to this script for the default
    reference directory; otherwise inside the reference directory."""
    if summary_out is not None:
        return summary_out
    if reference.resolve() == DEFAULT_REFERENCE.resolve():
        return HERE / "SUMMARY.md"
    return reference / "SUMMARY.md"


def first_request_one_off_reference(documents):
    """Per channel, the paired one-off cost of the first persistent request (median wall time) from the first
    document that could measure it (a point repeated within one kernel, i.e. check_sa)."""
    found = {}
    for name, document in documents.items():
        for channel, block in document["summary"]["timing"].get("persistent", {}).items():
            one_off = block.get("first_request_one_off") or {}
            if one_off.get("n_pairs") and channel not in found:
                found[channel] = (name, one_off)
    return found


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
            if "n_ok" in block:
                count = f"{block['n_ok']} / {block['n_evaluations']}"
            else:
                count = plural(block["n_points"], "point")
                if block.get("n_evaluations", block["n_points"]) != block["n_points"]:
                    count += f", {block['n_evaluations']} sums"
            lines.append(row([
                mode, channel, count, fmt(wall.get("median")), fmt(wall.get("mean")), fmt(wall.get("p10")),
                fmt(wall.get("p90")), fmt(wall.get("max")), fmt(cpu.get("median")), fmt(cpu.get("mean")),
                fmt(rss.get("median"), 0), fmt(rss.get("max"), 0)]))
    return lines


def section(document, one_off_reference=None):
    summary = document["summary"]
    one_off_reference = one_off_reference or {}
    lines = [f"## {document['point_set']} ({plural(len(document['results']), 'point')})", ""]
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
    repeated = any(block.get("first_evaluation_wall_s") for mode in summary["timing"].values()
                   for block in mode.values())
    lines += ["", "Times in seconds per evaluation, over all successful evaluations of the reference run"
              + (" (every point of this set was evaluated several times in that run, and every evaluation "
                 "counts; the W + Z sums pair the k-th W with the k-th Z evaluation)" if repeated else "")
              + ".", ""]
    lines += timing_table(summary)
    extra = []
    for mode in ("syscall", "persistent"):
        for channel in ("W", "Z", "top"):
            block = summary["timing"].get(mode, {}).get(channel)
            if block and block.get("first_evaluation_wall_s", {}).get("n"):
                extra.append(f"- {mode} {channel}: first evaluation of the run {fmt(block['first_evaluation_wall_s']['median'])} s "
                             f"wall, {fmt(block['first_evaluation_cpu_s']['median'])} s CPU (median of all "
                             f"{block['n_evaluations']}: {fmt(block['wall_s']['median'])} s wall, "
                             f"{fmt(block['cpu_s']['median'])} s CPU)")
    for channel in ("W", "Z", "top"):
        block = summary["timing"].get("syscall", {}).get(channel)
        if block and block.get("kernel_boot_s", {}).get("n"):
            extra.append(f"- syscall {channel}: kernel start-up median {fmt(block['kernel_boot_s']['median'])} s "
                         f"(max {fmt(block['kernel_boot_s']['max'])}), script proper median "
                         f"{fmt(block['script_wall_s']['median'])} s (mean {fmt(block['script_wall_s']['mean'])})")
        block = summary["timing"].get("persistent", {}).get(channel)
        one_off = (block or {}).get("first_request_one_off")
        if not one_off:
            continue
        if one_off["n_pairs"]:
            extra.append(
                f"- persistent {channel}: one-off cost of the first {channel} request of a kernel, paired with the "
                f"repeats of the same point in the same kernel (first minus median of the repeats): "
                f"{fmt(one_off['wall_s']['median'], 2)} s wall, {fmt(one_off['cpu_s']['median'], 2)} s CPU "
                f"(median over {plural(one_off['n_pairs'], 'pair')})")
        elif channel in one_off_reference and block["n_evaluations"]:
            source, reference = one_off_reference[channel]
            cost = reference["wall_s"]["median"]
            extra.append(
                f"- persistent {channel}: {one_off['n_kernels']} of the {block['n_evaluations']} evaluations were the "
                f"first {channel} request of their kernel; with the one-off cost measured on `{source}` "
                f"({fmt(cost, 2)} s, no point was repeated within a kernel here) they raise the mean by about "
                f"{one_off['n_kernels'] * cost / block['n_evaluations']:.2f} s")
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

        def with_se(block, key):
            if not block:
                return "-"
            boot = block.get("bootstrap")
            return fmt(block[key]) + (f" ± {fmt(boot[key]['se'])}" if boot else "")

        lines.append(row(["**table-weighted mean ± bootstrap SE**", "100 %", "", "", with_se(a, "wall_s"), "",
                          with_se(a, "cpu_s"), "", "", with_se(b, "wall_s"), "", with_se(b, "cpu_s")]))
        boots = [(mode, block) for mode, block in (("syscall", a), ("persistent", b)) if block and block.get("bootstrap")]
        if boots:
            boot = boots[0][1]["bootstrap"]
            lines += ["", f"Sampling uncertainty of the table-weighted means: stratified bootstrap ({boot['replicates']} "
                      f"replicates, seed {boot['seed']}; the points of each stratum resampled with replacement, the "
                      "shares fixed). It does not include the run-to-run spread from the host load (`README.md`)."]
            for mode, block in boots:
                for key, unit in (("cpu_s", "core-s"), ("wall_s", "s wall")):
                    interval = block["bootstrap"][key]
                    lines.append(f"- {mode}: {fmt(block[key])} {unit}, SE {fmt(interval['se'], 2)}, 68 % interval "
                                 f"{fmt(interval['ci68'][0])} to {fmt(interval['ci68'][1])}, 95 % interval "
                                 f"{fmt(interval['ci95'][0])} to {fmt(interval['ci95'][1])}")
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
    limit = summary.get("old_time_limit") or {}
    for mode in ("syscall", "persistent"):
        block = limit.get(mode)
        if not block:
            continue
        per_eval = block.get("per_evaluation", {})
        text = (f"- {mode}, {fmt(limit['limit_s'], 0)} s limit: evaluations above it (the benchmark's limit per "
                "evaluation): " + ", ".join(f"{channel} {b['n_above']} of {b['n_evaluations']} (max "
                                            f"{fmt(b['max_wall_s'])} s)" for channel, b in per_eval.items()))
        me = block.get("per_w_plus_z_matrix_element")
        if me:
            text += (f"; W + Z matrix elements above it (the old grid filler's limit; at the measured times "
                     f"these would have been failures, those within a few per cent of it depending on the load): {me['n_above']} of {me['n_evaluations']}"
                     + (" (" + ", ".join(f"{a['id']}" + (f" {a['stratum']}" if a.get("stratum") else "")
                                         + f" {fmt(a['wall_s'])} s" for a in me["above"]) + ")" if me["above"] else ""))
        lines.append(text)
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
    table = summary.get("table_comparison")
    if table:
        def cells(name, block):
            return row([name, block["n"], f"{block['median']:.1e}", f"{block['p90']:.1e}", f"{block['max']:.1e}",
                        block["n_above_1e-12"], block["n_above_1e-10"]])

        overall = table["all"]
        lines += ["", f"Old Monte Carlo table: |2 Re(EW HEFT^*) / table - 1|, the squared matrix element assembled "
                  f"from the reference form factors against the value the old production stored (accuracy of the "
                  f"EW channel; largest at `{table['worst']['id']}`"
                  + (f", {table['worst']['stratum']}" if table["worst"].get("stratum") else "") + "):", "",
                  row(["stratum", "points", "median", "p90", "max", "above 1e-12", "above 1e-10"]), row(["---"] * 7)]
        lines += [cells(name, block) for name, block in table["by_stratum"].items()]
        lines.append(cells("**all**", overall))
    return lines + [""]


def startup_section(document):
    lines = ["## Kernel start-up (`kernel_startup.json`)", "",
             f"Mathematica {document['mathematica_version']}; {document['host'].get('cpu_model')}, "
             f"{document['host']['logical_cpus']} logical CPUs; 1-minute load average "
             f"{fmt(document['host']['loadavg'][0], 0)} (first measurement). Medians over the repetitions of an empty "
             "script, and one evaluation of the check_sa W point through `run_syscall.wl` (whole process; start-up "
             "and script proper as the kernel measured them). The `fresh_userbase_*` configurations give every "
             "start a new, empty user base directory, i.e. they are the first start of a fresh installation (see "
             "`README.md`).", "",
             row(["configuration", "threads", "empty: wall", "user", "sys", "RSS (MB)",
                  "W call: wall", "user", "sys", "RSS (MB)", "start-up", "script wall", "script CPU", "email digits"]),
             row(["---"] * 14)]
    for name, block in document["configurations"].items():
        median = (block.get("empty_script") or {}).get("median") or {}
        call = block.get("check_sa_W_call") or {}
        lines.append(row([
            name, fmt(median.get("threads"), 0), fmt(median.get("wall_s")), fmt(median.get("user_s")),
            fmt(median.get("sys_s")), fmt(median["max_rss_kb"] / 1024 if median.get("max_rss_kb") else None, 0),
            fmt(call.get("wall_s")), fmt(call.get("user_s")), fmt(call.get("sys_s")),
            fmt(call["max_rss_kb"] / 1024 if call.get("max_rss_kb") else None, 0),
            fmt(call.get("boot_s")), fmt(call.get("script_wall_s")), fmt(call.get("script_cpu_s")),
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


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reference", type=pathlib.Path, default=DEFAULT_REFERENCE,
                        help="directory with the reference documents; summary.json is written into it")
    parser.add_argument("--summary-out", type=pathlib.Path,
                        help="where to write SUMMARY.md (default: the committed SUMMARY.md next to this script for "
                             "the default --reference, else SUMMARY.md inside the --reference directory)")
    parser.add_argument("--sets", default="check_sa,mc200,scan")
    parser.add_argument("--quiet", action="store_true", help="do not print SUMMARY.md")
    args = parser.parse_args(argv)
    lines = ["# Old-code baseline: timing, memory and failure summary", "",
             "Generated by `summarize.py` from the reference documents in `benchmarks/reference`; do not edit by "
             "hand. Definitions and the measurement protocol are in `README.md`, the schemas in `REFERENCE.md`.", ""]
    documents = {}
    for name in args.sets.split(","):
        path = args.reference / f"{name}.json"
        if path.exists():
            documents[name] = json.loads(path.read_text())
    one_off_reference = first_request_one_off_reference(documents)
    machine = {}
    for name, document in documents.items():
        lines += section(document, one_off_reference)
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
            name: {"empty_script_median": (block.get("empty_script") or {}).get("median"),
                   "check_sa_W_call": {key: (block.get("check_sa_W_call") or {}).get(key) for key in
                                       ("wall_s", "user_s", "sys_s", "max_rss_kb", "boot_s", "script_wall_s",
                                        "script_cpu_s", "reproduces_email")}}
            for name, block in startup_document["configurations"].items()}
    target = summary_path(args.reference, args.summary_out)
    target.write_text("\n".join(lines))
    (args.reference / "summary.json").write_text(json.dumps(output, indent=1) + "\n")
    if not args.quiet:
        print("\n".join(lines))
    print(f"wrote {target} and {args.reference / 'summary.json'}")


if __name__ == "__main__":
    main()
