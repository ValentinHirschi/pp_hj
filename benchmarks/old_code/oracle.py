#!/usr/bin/env python3
"""Ask the old code for the form factors at one phase-space point (system-call mode, original scripts).

Examples (after `source SCRATCHPAD/ops/env.sh`):

  oracle.py --s 1.0e6 --t -2.95745822106593405e5 --channel W
  oracle.py --s 1.0e6 --t -2.95745822106593405e5 --channel top --mt 173
  oracle.py --s 1.0e6 --t -2.95745822106593405e5 --channel Z --json

s and t are in GeV^2 (s = (p1 + p2)^2, t = (p1 - p_gluon)^2); they are passed to the old code as the old C++
bridge printed them (%.17e). The eight numbers are printed as the old code wrote them: Re F1..F4, then
Im F1..F4, in the old normalisation. Exit status 0 on success, 1 if the old code produced no numbers.

The call is safe to run next to other oracle calls on the same run tree: an exclusive lock per (point,
channel) prevents two kernels from sharing the old code's temporary boundary files, the one-loop script
gets a private copy of its growing grid, and the kernel is pinned to a reserved CPU. (A benchmark run does
not take these locks: do not ask for a point of a benchmark set while that set is being run.)
A W or Z call takes 20 s to several minutes depending on the kinematics (median about 30 s, up to 10 min
near the collinear limit at multi-TeV energies); a top call starts from the shipped grid every time and
takes 8 s to 2.5 min (median about 1 min; see SUMMARY.md).
The Wolfram driver run_syscall.wl is kept outside this Mathematica-free repository: PP_HJ_OLD_CODE_DRIVERS
names its directory (see README.md). Only the Python standard library is used.
"""

import argparse
import hashlib
import json
import os
import pathlib
import shutil
import sys
import tempfile
import time

import run_benchmark

HERE = pathlib.Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--s", type=float, required=True, help="s in GeV^2")
    parser.add_argument("--t", type=float, required=True, help="t in GeV^2")
    parser.add_argument("--channel", choices=("W", "Z", "top"), required=True)
    parser.add_argument("--mh", type=float, default=125.09, help="Higgs mass in GeV (the old code needs 125.09 for W and Z)")
    parser.add_argument("--mv", type=float, help="boson mass in GeV (default: 80.38499404477372 for W, 91.1876 for Z)")
    parser.add_argument("--mt", type=float, default=173.0, help="top mass in GeV (top channel)")
    parser.add_argument("--timeout", type=int, default=1500)
    parser.add_argument("--json", action="store_true", help="print one JSON object with values and measurements")
    parser.add_argument("--runtree", type=pathlib.Path, default=run_benchmark.RUNTREE_DEFAULT)
    parser.add_argument("--work", type=pathlib.Path, default=run_benchmark.WORK_DEFAULT)
    parser.add_argument("--kernel", default=os.environ.get("WOLFRAM_KERNEL"))
    args = parser.parse_args()
    if not args.kernel:
        raise SystemExit("set WOLFRAM_KERNEL (source SCRATCHPAD/ops/env.sh) or pass --kernel")
    runtree = args.runtree.resolve()
    manifest = json.loads((runtree / "manifest.json").read_text())
    mass = args.mt if args.channel == "top" else (args.mv or run_benchmark.MASSES[args.channel])
    script_args = ["%.17e" % args.s, "%.17e" % args.t, "%.17e" % args.mh, "%.17e" % mass]

    work = args.work.resolve()
    (work / "oracle_locks").mkdir(parents=True, exist_ok=True)
    key = hashlib.sha1(" ".join(script_args[:3] + [args.channel]).encode()).hexdigest()[:20]
    point_lock = None
    while point_lock is None:
        point_lock = run_benchmark.acquire_lock(work / "oracle_locks", key)
        if point_lock is None:
            time.sleep(2.0)
    cpus, cpu_locks = run_benchmark.pick_cpus(1, work / "cpu_locks")
    cpu = cpus[0]["cpu"]
    scratch = pathlib.Path(tempfile.mkdtemp(prefix="oracle_", dir=work))
    try:
        out_file, meta_file, log_file = scratch / "out.tmp", scratch / "meta.txt", scratch / "kernel.log"
        if args.channel == "top":
            tree = scratch / "hj1l"
            shutil.copytree(runtree / "hj1l", tree)
            script, call_args = tree / "exphj1l.wls", script_args
        else:
            script, call_args = runtree / "ew" / "expew.wls", script_args + [str(out_file)]
        env = run_benchmark.kernel_env({
            "PPHJ_OLD_SCRIPT": str(script), "PPHJ_OLD_ARGS": json.dumps(call_args), "PPHJ_OLD_META": str(meta_file),
            "PPHJ_OLD_HASH_VERSION": manifest["hash_version"]})
        command = ["taskset", "-c", str(cpu), args.kernel, "-noinit", "-noprompt", "-script", str(run_benchmark.driver("run_syscall.wl"))]
        measured = run_benchmark.run_process(command, env, log_file, args.timeout)
        stdout = run_benchmark.read_text(log_file)
        source = stdout if args.channel == "top" else run_benchmark.read_text(out_file)
        status, values = run_benchmark.classify(run_benchmark.parse_stream(source))
        meta = run_benchmark.parse_meta(meta_file)
        reason = None
        if measured["timed_out"]:
            status, values, reason = "timeout", None, f"killed after {args.timeout} s"
        elif status != "ok":
            reason = meta.get("error") or stdout[-400:]
            if meta.get("error"):
                status = "error"
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
        for lock in cpu_locks + [point_lock]:
            lock.unlink(missing_ok=True)
    if args.json:
        print(json.dumps({
            "channel": args.channel, "args": script_args, "status": status, "failure_reason": reason, "values": values,
            "wall_s": measured["wall_s"], "user_s": measured["user_s"], "sys_s": measured["sys_s"],
            "max_rss_kb": measured["max_rss_kb"], "kernel_boot_s": meta.get("boot_s"),
            "script_wall_s": meta.get("script_wall_s"), "cpu": cpu}))
    elif status == "ok":
        print("\n".join(values))
    else:
        print(f"{status}: {reason}", file=sys.stderr)
    return 0 if status == "ok" else 1


if __name__ == "__main__":
    sys.exit(main())
