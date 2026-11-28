#!/usr/bin/env python3
"""Paired comparisons between benchmark runs: what the variants of persistent mode cost or save.

Writes benchmarks/reference/extra_measurements.json (schema pp_hj.old_code_extra.v1) with up to four
comparisons, each made on the evaluations (point, channel) that succeeded in both runs of a pair:

  preload        persistent mode with static data loaded once  vs  reloaded per request (the original fifo
                 behaviour): time per request;
  clear_cache    persistent mode as is  vs  with ClearSystemCache[] after each request: memory and time;
  hj1l_grow      one-loop script with its grid reset before each request  vs  growing as in the old
                 production: time, and whether the printed digits still agree;
  syscall_overhead  system-call mode (script proper, without kernel start-up)  vs  persistent mode: the
                 per-call cost of loading the package and data and of first-use autoloading.

Only the Python standard library is used.
"""

import argparse
import json
import pathlib
import statistics

from collect_reference import load_run, stats

HERE = pathlib.Path(__file__).resolve().parent
# A kernel start-up above this many seconds is one of the slow starts before the paclet index existed.
SLOW_BOOT_S = 3.0


def evaluations(directory):
    header, evals, kernels, _ = load_run(directory)
    return header, {(r["point_id"], r["channel"]): r for r in evals}, kernels


def digits_agree(a, b):
    """Largest relative difference between two lists of printed numbers (None if either is missing)."""
    if not a or not b:
        return None
    worst = 0.0
    for x, y in zip(a, b):
        x, y = float(x), float(y)
        scale = max(abs(x), abs(y))
        if scale > 0:
            worst = max(worst, abs(x - y) / scale)
    return worst


def largest_value_difference(a, b):
    """max_i |a_i - b_i| / max_i |a_i|: the difference measured on the scale of the point's largest printed
    number (components that nearly cancel make the component-wise relative difference meaningless)."""
    if not a or not b:
        return None
    x, y = [float(v) for v in a], [float(v) for v in b]
    scale = max(abs(v) for v in x)
    return max(abs(u - v) for u, v in zip(x, y)) / scale if scale > 0 else 0.0


def pair(run_a, run_b, label_a, label_b, time_key_a="wall_s", time_key_b="wall_s", keep=None):
    """Statistics over the evaluations that succeeded in both runs (and, with `keep`, whose record of run_a
    satisfies keep(record))."""
    header_a, a, kernels_a = evaluations(run_a)
    header_b, b, kernels_b = evaluations(run_b)
    keys = [key for key in a if key in b and a[key]["status"] == "ok" and b[key]["status"] == "ok"
            and (keep is None or keep(a[key]))]
    if not keys:
        return None
    ta = [a[key][time_key_a] for key in keys]
    tb = [b[key][time_key_b] for key in keys]
    differences = [x - y for x, y in zip(ta, tb)]
    relative = [digits_agree(a[key]["values"], b[key]["values"]) for key in keys]
    block = {
        "runs": {label_a: header_a["name"], label_b: header_b["name"]},
        "n_common_ok": len(keys),
        f"{label_a}_s": stats(ta),
        f"{label_b}_s": stats(tb),
        f"{label_a}_minus_{label_b}_s": stats(differences),
        "sum_ratio": sum(ta) / sum(tb),
        "n_identical_printed_digits": sum(1 for key in keys if a[key]["values"] == b[key]["values"]),
        "max_relative_difference_of_values": max(relative),
        "max_difference_relative_to_largest_value": max(
            largest_value_difference(a[key]["values"], b[key]["values"]) for key in keys),
    }
    return block, a, b, keys, kernels_a, kernels_b


def memory_block(evals, keys):
    in_use = [evals[key]["mem_in_use_bytes"] / 1048576.0 for key in keys if evals[key].get("mem_in_use_bytes")]
    rss = [evals[key]["max_rss_kb"] / 1024.0 for key in keys if evals[key].get("max_rss_kb")]
    return {"mem_in_use_after_request_mb": stats(in_use), "vm_hwm_mb": stats(rss)}


def growth_per_request(evals):
    """Median increase of the memory in use from one request of a kernel to the next, in MB."""
    by_kernel = {}
    for record in evals.values():
        if record.get("mem_in_use_bytes") is not None:
            by_kernel.setdefault((record["worker"], record.get("kernel_generation")), []).append(record)
    steps = []
    for records in by_kernel.values():
        records.sort(key=lambda r: r["index_in_kernel"])
        steps.extend((later["mem_in_use_bytes"] - earlier["mem_in_use_bytes"]) / 1048576.0
                     for earlier, later in zip(records, records[1:]))
    return stats(steps)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--preload", nargs=2, type=pathlib.Path, metavar=("ONCE", "PER_REQUEST"))
    parser.add_argument("--clear-cache", nargs=2, type=pathlib.Path, action="append", metavar=("AS_IS", "CLEARED"))
    parser.add_argument("--hj1l-grow", nargs=2, type=pathlib.Path, metavar=("RESET", "GROW"))
    parser.add_argument("--syscall-overhead", nargs=2, type=pathlib.Path, action="append", metavar=("SYSCALL", "PERSISTENT"))
    parser.add_argument("--out", type=pathlib.Path, default=HERE.parent / "reference" / "extra_measurements.json")
    args = parser.parse_args()
    document = {"schema": "pp_hj.old_code_extra.v1", "comparisons": {}}
    if args.preload:
        result = pair(args.preload[1], args.preload[0], "per_request", "once")
        if result:
            block, a, b, keys, _, _ = result
            block["note"] = ("same points, same kernel layout; per_request is the original fifo behaviour of "
                             "re-reading the differential-equation data, the grid index and FFlist.mx for every request")
            document["comparisons"]["preload"] = block
    for runs in args.clear_cache or []:
        result = pair(runs[0], runs[1], "as_is", "cleared")
        if result:
            block, a, b, keys, _, _ = result
            block["memory_as_is"] = memory_block(a, keys)
            block["memory_cleared"] = memory_block(b, keys)
            block["growth_per_request_as_is_mb"] = growth_per_request({k: a[k] for k in a})
            block["growth_per_request_cleared_mb"] = growth_per_request({k: b[k] for k in b})
            # Does a kernel slow down as it ages? Time ratio as_is / cleared against the memory the as-is
            # kernel had in use after the request.
            ageing = {}
            for key in keys:
                gigabytes = int(a[key]["mem_in_use_bytes"] / 1073741824.0)
                ageing.setdefault(gigabytes, []).append(a[key]["wall_s"] / b[key]["wall_s"])
            block["time_ratio_as_is_over_cleared_by_memory_in_use"] = [
                {"memory_in_use_gb_from": gb, "memory_in_use_gb_to": gb + 1, "n": len(values),
                 "median_ratio": statistics.median(values)} for gb, values in sorted(ageing.items())]
            block["channels"] = sorted({key[1] for key in keys})
            block["note"] = ("as_is: the kernel is left as the old code leaves it, so later requests are served by a "
                             "kernel that has grown; cleared: ClearSystemCache[] after each request")
            document["comparisons"].setdefault("clear_cache", {})[block["runs"]["cleared"]] = block
    if args.hj1l_grow:
        result = pair(args.hj1l_grow[0], args.hj1l_grow[1], "reset", "grow")
        if result:
            block, a, b, keys, _, _ = result
            block["note"] = ("one-loop script, system-call mode; reset: the grid is restored before each call "
                             "(reference values); grow: every evaluated point stays in the worker's copy of the grid, "
                             "as in the old production, so later calls start from nearer points and the result "
                             "depends on the order of the calls")
            document["comparisons"]["hj1l_grow"] = block
    for runs in args.syscall_overhead or []:
        # Kernel starts before the paclet index existed (README) took about 7 s and also slowed the script
        # proper by about 2 s; such evaluations are left out.
        result = pair(runs[0], runs[1], "syscall_script", "persistent", time_key_a="script_wall_s",
                      keep=lambda record: (record.get("kernel_boot_s") or 0.0) <= SLOW_BOOT_S)
        if result:
            block, a, b, keys, _, _ = result
            block["n_left_out_slow_kernel_start"] = sum(
                1 for key in a if key in b and (a[key].get("kernel_boot_s") or 0.0) > SLOW_BOOT_S)
            later = [key for key in keys if b[key].get("index_in_kernel") != 1]
            block["syscall_script_minus_persistent_excluding_first_requests_s"] = stats(
                [a[key]["script_wall_s"] - b[key]["wall_s"] for key in later])
            block["syscall_kernel_boot_s"] = stats([a[key]["kernel_boot_s"] for key in keys])
            block["note"] = ("syscall_script is the time of the old script inside the kernel, without the kernel "
                             "start-up, which is listed separately; evaluations whose kernel start-up exceeded "
                             f"{SLOW_BOOT_S} s (before the paclet index existed) are left out")
            document["comparisons"].setdefault("syscall_overhead", {})[block["runs"]["syscall_script"]] = block
    args.out.write_text(json.dumps(document, indent=1) + "\n")
    print(json.dumps(document, indent=1))


if __name__ == "__main__":
    main()
