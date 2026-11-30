#!/usr/bin/env python3
"""Measure what a Wolfram kernel start costs on this host, and why its CPU time can exceed its wall time.

When the kernel has to build its paclet index at start-up (every start of a fresh installation until the
index is written to the user base directory), it runs parallel regions with one OpenMP worker thread per
logical CPU, and these workers spin-wait (libiomp5, KMP_BLOCKTIME = 200 ms) afterwards. With 384 logical
CPUs this burns tens of CPU-seconds that have nothing to do with the old code, before any SetSystemOptions
call of a script can take effect. The configurations (all by default; choose with --configurations):

  default_unpinned        the environment of SCRATCHPAD/ops/env.sh as is (OMP_NUM_THREADS=1, MKL_NUM_THREADS=1)
  quiet_unpinned          plus OMP_THREAD_LIMIT=1 and KMP_BLOCKTIME=0 (no worker pool, no spinning)
  quiet_pinned            the same, pinned to one logical CPU with taskset: the benchmark configuration
  fresh_userbase_default  as default_unpinned, but every start gets a new, empty user base directory
                          (MATHEMATICA_USERBASE, WOLFRAM_USERBASE), i.e. the first start of a fresh installation
  fresh_userbase_quiet    the same with the quiet environment of quiet_unpinned
  fresh_userbase_default_pinned  fresh_userbase_default pinned to one logical CPU
                          (the fresh_userbase_* configurations are not in the default list)

For each, an empty script is run --repeat times and, with --call, the check_sa W point is evaluated once
through run_syscall.wl (in a fresh configuration with a new, empty user base directory of its own; the
Wolfram drivers are kept outside this repository, PP_HJ_OLD_CODE_DRIVERS names their directory).
--call-only skips the empty script and only evaluates the point. Wall time, user and system CPU time, peak
resident memory and the number of threads are written to a JSON document (--merge adds the measured
configurations to an existing document; with --call-only it adds the call to the configuration's existing
entry and keeps its empty-script measurements). Only the Python standard library is used.

Do not run the unpinned fresh configurations on a shared host without need: every start spins one OpenMP
worker thread per logical CPU for several seconds.
"""

import argparse
import json
import os
import pathlib
import statistics
import subprocess
import tempfile
import time

import run_benchmark

HERE = pathlib.Path(__file__).resolve().parent
PROBE = (
    'Print["THREADS ", Length[FileNames["*", "/proc/" <> ToString[$ProcessID] <> "/task"]]];\n'
    'Print["BOOT ", SessionTime[]];\n'
    'Print["USERBASE ", $UserBaseDirectory];\n'
)
CHECK_SA_W = ["1.00000000000000000e+06", "-2.95745822106593405e+05", "1.25090000000000003e+02", "8.03849940447737197e+01"]
EMAIL_W = ["1.4975814776786e-14", "8.165537650467662e-15", "-2.0295037707602994e-14", "2.337502335716104e-14",
           "-6.85770425950888e-14", "-1.6960500322174485e-14", "1.1779994961757748e-14", "-7.28554176367769e-14"]


# name: (quiet environment, pinned, fresh user base directory per start)
CONFIGURATIONS = {
    "default_unpinned": (False, False, False),
    "quiet_unpinned": (True, False, False),
    "quiet_pinned": (True, True, False),
    "fresh_userbase_default": (False, False, True),
    "fresh_userbase_quiet": (True, False, True),
    "fresh_userbase_default_pinned": (False, True, True),
}


def environment(quiet, extra=None):
    env = dict(os.environ)
    for key in ("OMP_THREAD_LIMIT", "KMP_BLOCKTIME"):
        env.pop(key, None)
    if quiet:
        env.update({"OMP_THREAD_LIMIT": "1", "KMP_BLOCKTIME": "0"})
    env.update(extra or {})
    return env


def measure(command, env, log_path):
    result = run_benchmark.run_process(command, env, log_path, 900)
    text = run_benchmark.read_text(log_path)
    for line in text.split("\n"):
        line = line.replace('"', "")
        if line.startswith("THREADS "):
            result["threads"] = int(line.split()[1])
        if line.startswith("BOOT "):
            result["kernel_boot_s"] = float(line.split()[1].split("`")[0])
        if line.startswith("USERBASE "):
            result["user_base_directory"] = line.split(" ", 1)[1].strip()
    return result


def median_of(records, key):
    values = [record[key] for record in records if record.get(key) is not None]
    return statistics.median(values) if values else None


def merge_configurations(previous, document, call_only):
    """Add the configurations measured in `document` to `previous`. A configuration measured with
    --call-only only gains (or replaces) its check_sa_W_call; everything else replaces the entry."""
    for name, block in document["configurations"].items():
        if call_only and name in previous["configurations"]:
            previous["configurations"][name]["check_sa_W_call"] = block["check_sa_W_call"]
        else:
            previous["configurations"][name] = block
    previous.setdefault("additional_measurements", []).append(
        {key: document[key] for key in ("host", "pinned_cpu", "started_utc")}
        | {"configurations": sorted(document["configurations"]),
           "measured": "check_sa_W_call only" if call_only else "empty script" + (
               " and check_sa_W_call" if any("check_sa_W_call" in b for b in document["configurations"].values()) else "")})


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--repeat", type=int, default=5)
    parser.add_argument("--call", action="store_true", help="also evaluate the check_sa W point once per configuration")
    parser.add_argument("--call-only", action="store_true",
                        help="evaluate only the check_sa W point (no empty-script runs)")
    parser.add_argument("--configurations", default="default_unpinned,quiet_unpinned,quiet_pinned",
                        help="comma list out of " + ", ".join(CONFIGURATIONS))
    parser.add_argument("--merge", action="store_true",
                        help="add the measured configurations to the existing --out document instead of replacing it")
    parser.add_argument("--runtree", type=pathlib.Path, default=run_benchmark.RUNTREE_DEFAULT)
    parser.add_argument("--work", type=pathlib.Path, default=run_benchmark.WORK_DEFAULT)
    parser.add_argument("--kernel", default=os.environ.get("WOLFRAM_KERNEL"))
    parser.add_argument("--out", type=pathlib.Path,
                        default=HERE.parent / "reference" / "kernel_startup.json")
    args = parser.parse_args()
    if not args.kernel:
        raise SystemExit("set WOLFRAM_KERNEL (source SCRATCHPAD/ops/env.sh) or pass --kernel")
    manifest = json.loads((args.runtree / "manifest.json").read_text())
    cpus, locks = run_benchmark.pick_cpus(1, args.work.resolve() / "cpu_locks")
    cpu = cpus[0]["cpu"]
    document = {
        "schema": "pp_hj.old_code_kernel_startup.v1",
        "host": run_benchmark.host_info(),
        "mathematica_version": manifest["hash_version"],
        "pinned_cpu": cpus[0],
        "started_utc": run_benchmark.utc_now(),
        "configurations": {},
    }
    try:
        with tempfile.TemporaryDirectory(dir=args.work) as scratch:
            scratch = pathlib.Path(scratch)
            probe = scratch / "probe.wl"
            probe.write_text(PROBE)
            base = [args.kernel, "-noinit", "-noprompt", "-script"]
            for name in args.configurations.split(","):
                quiet, pinned, fresh = CONFIGURATIONS[name]
                prefix = ["taskset", "-c", str(cpu)] if pinned else []

                def userbase_env(label):
                    if not fresh:
                        return {}
                    userbase = scratch / f"{name}_userbase_{label}"
                    userbase.mkdir()
                    return {"MATHEMATICA_USERBASE": str(userbase), "WOLFRAM_USERBASE": str(userbase)}

                empty = []
                for index in range(0 if args.call_only else args.repeat):
                    record = measure(prefix + base + [str(probe)], environment(quiet, userbase_env(index)),
                                     scratch / f"{name}_{index}.log")
                    record["loadavg"] = list(os.getloadavg())
                    empty.append(record)
                    print(name, "empty script", {k: round(v, 2) if isinstance(v, float) else v for k, v in record.items()
                                                 if k in ("wall_s", "user_s", "sys_s", "max_rss_kb", "threads")}, flush=True)
                block = {
                    "environment": {"OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS"),
                                    "MKL_NUM_THREADS": os.environ.get("MKL_NUM_THREADS"),
                                    "OMP_THREAD_LIMIT": "1" if quiet else None, "KMP_BLOCKTIME": "0" if quiet else None},
                    "pinned": pinned,
                    "fresh_user_base_directory": fresh,
                }
                if empty:
                    block["empty_script"] = {
                        "runs": empty,
                        "median": {key: median_of(empty, key) for key in
                                   ("wall_s", "user_s", "sys_s", "max_rss_kb", "threads", "kernel_boot_s",
                                    "involuntary_context_switches")},
                    }
                if args.call or args.call_only:
                    out_file = scratch / f"{name}.tmp"
                    extra = {
                        "PPHJ_OLD_SCRIPT": str(args.runtree / "ew" / "expew.wls"),
                        "PPHJ_OLD_ARGS": json.dumps(CHECK_SA_W + [str(out_file)]),
                        "PPHJ_OLD_META": str(scratch / f"{name}.meta"),
                        "PPHJ_OLD_HASH_VERSION": manifest["hash_version"],
                    } | userbase_env("call")
                    time.sleep(1)
                    started_call = run_benchmark.utc_now()
                    record = measure(prefix + base + [str(run_benchmark.driver("run_syscall.wl"))], environment(quiet, extra),
                                     scratch / f"{name}_call.log")
                    status, values = run_benchmark.classify(run_benchmark.parse_stream(run_benchmark.read_text(out_file)))
                    record.update(status=status, values=values, reproduces_email=(values == EMAIL_W),
                                  loadavg=list(os.getloadavg()), started_utc=started_call)
                    record.update({key: value for key, value in run_benchmark.parse_meta(scratch / f"{name}.meta").items()
                                   if key in ("boot_s", "script_wall_s", "script_cpu_s")})
                    block["check_sa_W_call"] = record
                    print(name, "check_sa W", {k: round(v, 2) if isinstance(v, float) else v for k, v in record.items()
                                               if k in ("wall_s", "user_s", "sys_s", "max_rss_kb", "reproduces_email")}, flush=True)
                document["configurations"][name] = block
    finally:
        for lock in locks:
            lock.unlink(missing_ok=True)
    if args.merge and args.out.exists():
        previous = json.loads(args.out.read_text())
        merge_configurations(previous, document, args.call_only)
        document = previous
    args.out.write_text(json.dumps(document, indent=1) + "\n")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
