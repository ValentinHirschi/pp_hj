#!/usr/bin/env python3
"""Measure pp_hj's running time and peak memory with the Python module, one core and several threads.

    python3 benchmarks/profile/measure.py SUITE [options] --out benchmarks/profile/results/SUITE.json

SUITE: heft, top, ew, ggh, qcd1l, qcd2l (see worker.py).

Every configuration runs in a fresh child process, pinned with taskset to idle cores. One core: points one by one,
one call per point. Several threads: the whole point set in one call, pinned to that many idle cores. Runs of the
configurations are interleaved over `--rounds`. Peak memory: ru_maxrss of fresh processes, one point each
(`--rss-points`) and one batch each (`--rss-batches`). Results go to --out (JSON, read by reduce.py); the file
keeps every per-point time, so distributions come from it.

The point set: benchmarks/points/mc200.json and scan.json for heft, top, ew (the old code's points, 300 of them) and
benchmarks/points/qcd_classes.json for qcd1l, qcd2l (filtered with --classes). ew needs the old mass ratios only for
values (stability.py); its timing uses the default masses of the old parameter card, MH = 125.09, MT = 173.
"""

import argparse
import json
import math
import random
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

REFERENCE_CARD = {"mh": "125.09", "mt": "173", "ymt": "173", "aewm1": "132.2319"}


def load_points(suite, args):
    """Points of a suite (s, t, alpha_s ...), a deterministic subset in smoke mode."""
    if suite in ("heft", "top", "ew"):
        points = []
        for name in ("mc200", "scan"):
            document = json.load(open(common.POINTS / f"{name}.json"))
            for p in document["points"]:
                point = {"id": p["id"], "s": p["s"], "t": p["t"], "u": p["mH"] ** 2 - p["s"] - p["t"], "alpha_s": p["alpha_s"]}
                points.append(point)
        if args.points:
            points = points[: args.points]
        elif args.smoke:
            points = points[:: max(1, len(points) // 6)][:6]
        return points
    if suite == "ggh":
        return [{"id": f"call{i}", "s": 1.0, "t": -1.0} for i in range(args.points or (5 if args.smoke else 50))]
    if suite == "qcd1l":
        # closed forms, independent of the boundary grid: random physical points (fixed seed)
        rng = random.Random(20261130)
        count = args.points or (8 if args.smoke else 300)
        points = []
        for i in range(count):
            s = math.exp(rng.uniform(math.log(130.0), math.log(30000.0))) ** 2
            t = -(s - 125.0**2) * rng.uniform(0.01, 0.99)
            points.append({"id": f"random{i}", "class": "random", "s": s, "t": t, "u": 125.0**2 - s - t})
        return points
    if suite == "qcd2l":
        document = json.load(open(common.POINTS / "qcd_classes.json"))
        classes = args.classes.split(",") if args.classes else None
        points = []
        for p in document["points"]:
            if classes and p["class"] not in classes:
                continue
            if p["mt"] != "125*Sqrt[23/12]":
                if suite == "qcd1l":
                    continue
            from fractions import Fraction

            points.append(
                {
                    "id": p["id"],
                    "class": p["class"],
                    "mt": p["mt"],
                    "s": float(Fraction(p["s"])),
                    "t": float(Fraction(p["t"])),
                    "u": float(Fraction(p["u"])),
                }
            )
        if args.points:
            per = {}
            kept = []
            for p in points:
                if per.setdefault(p["class"], 0) < args.points:
                    per[p["class"]] += 1
                    kept.append(p)
            points = kept
        return points
    raise SystemExit(f"unknown suite {suite}")


# Warm-up points outside the measured sets: the MadGraph check point (g g > H g) and a node of the QCD grid that is
# not one of the campaign's nodes (sqrt(s) = 999 GeV, z = 403/1400).
WARM_POINTS = {
    "gghg": {"id": "warm", "s": 1.0e6, "t": -2.95745822106593405e5, "u": 125.09**2 - 1.0e6 + 2.95745822106593405e5, "alpha_s": 0.118},
    "qcd": {"id": "warm", "s": 998001.0, "t": -282783.94857142857, "u": 125.0**2 - 998001.0 + 282783.94857142857},
}


def base_spec(suite, args, points):
    spec = {"suite": suite, "points": points, "target": args.target, "repeat": args.repeat}
    if suite in ("heft", "top", "ew"):
        spec["warm_point"] = WARM_POINTS["gghg"]
    if suite in ("qcd1l", "qcd2l"):
        spec["warm_point"] = WARM_POINTS["qcd"]
    if suite in ("heft", "top", "ew"):
        spec["parameters"] = REFERENCE_CARD
    if suite == "ggh":
        spec["parameters"] = {"mh": "125.09", "mt": "173", "ymt": "173"}
    spec["chunk"] = 50 if suite == "qcd1l" else 1
    spec["replicas"] = {"heft": 20000, "top": 1000}.get(suite, 1) if not args.smoke else {"heft": 2000, "top": 100}.get(suite, 1)
    if suite == "ew" and args.banks:
        spec["banks"] = args.banks
    if suite in ("qcd1l", "qcd2l"):
        spec["transport"] = args.transport
        if args.banks:
            spec["qcd_banks"] = args.banks
        if args.transport_charts:
            spec["qcd_transport_charts"] = args.transport_charts
        if args.transport_seconds:
            spec["qcd_transport_seconds"] = args.transport_seconds
        if args.qcd_process:
            spec["process"] = args.qcd_process
    return spec


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("suite", choices=["heft", "top", "ew", "ggh", "qcd1l", "qcd2l"])
    parser.add_argument("--out", required=True)
    parser.add_argument("--threads", default="1,16", help="thread counts of the timing runs")
    parser.add_argument("--rounds", type=int, default=3, help="interleaved rounds of every configuration")
    parser.add_argument("--repeat", type=int, default=1, help="repetitions inside one child process")
    parser.add_argument("--points", type=int, help="limit the number of points (per class for qcd)")
    parser.add_argument("--classes", help="QCD point classes, comma-separated")
    parser.add_argument("--target", type=float, default=1e-5)
    parser.add_argument("--banks", action="append", help="point banks (EW) or QCD banks")
    parser.add_argument("--transport", default="default", help="QCD transport route (default: the module's)")
    parser.add_argument("--transport-charts", type=int)
    parser.add_argument("--transport-seconds", type=float)
    parser.add_argument("--qcd-process", default="g g > h g")
    parser.add_argument("--rss-points", type=int, default=0, help="peak memory of fresh processes: how many one-point runs")
    parser.add_argument("--rss-batches", type=int, default=0, help="peak memory of batches: how many")
    parser.add_argument("--timeout", type=float, default=3600)
    parser.add_argument("--no-pin", action="store_true")
    parser.add_argument("--seed", type=int, default=20261130)
    parser.add_argument("--smoke", action="store_true", help="a quick test run: few points, one round")
    args = parser.parse_args()
    if args.smoke:
        args.rounds, args.repeat = 1, 1
        args.rss_points, args.rss_batches = min(args.rss_points, 1), min(args.rss_batches, 1)
    threads_list = [int(x) for x in args.threads.split(",")]
    rng = random.Random(args.seed)
    points = load_points(args.suite, args)
    print(f"{args.suite}: {len(points)} points, threads {threads_list}, rounds {args.rounds}", flush=True)
    document = {
        "schema": "pp_hj.profile.v1",
        "suite": args.suite,
        "host": common.host(),
        "settings": common.public_settings({k: v for k, v in vars(args).items() if k not in ("out",)}),
        "points": points,
        "time": {str(t): [] for t in threads_list},
        "rss": [],
    }
    # rounds of timing runs, interleaved over the thread counts
    for round_index in range(args.rounds):
        for threads in threads_list:
            spec = base_spec(args.suite, args, points)
            spec.update({"kind": "time", "threads": threads})
            cores = None if args.no_pin else common.idle_cores(threads)
            t0 = time.time()
            result = common.run_child(spec, cores=cores, timeout=args.timeout)
            result["round"] = round_index
            result["cores"] = cores
            result["loadavg_start"] = list(common.os.getloadavg())
            document["time"][str(threads)].append(result)
            ok = "error" not in result
            print(f"  round {round_index} threads {threads}: {'ok' if ok else result['error'][:200]} ({time.time() - t0:.1f} s)", flush=True)
    # peak memory: one fresh process per point (one core) and per batch (largest thread count)
    if args.rss_points:
        order = list(range(len(points)))
        rng.shuffle(order)
        for index in order[: args.rss_points]:
            spec = base_spec(args.suite, args, [points[index]])
            spec.update({"kind": "rss", "threads": 1})
            result = common.run_child(spec, cores=None if args.no_pin else common.idle_cores(1), timeout=args.timeout)
            document["rss"].append({"id": points[index]["id"], "class": points[index].get("class"), "mode": "one point", "threads": 1, "result": result})
        print(f"  peak memory, {args.rss_points} one-point processes: done", flush=True)
    for batch in range(args.rss_batches):
        threads = max(threads_list)
        sample = [points[i] for i in sorted(rng.sample(range(len(points)), min(len(points), args.points or len(points))))]
        sample = sample[: max(1, len(sample))]
        spec = base_spec(args.suite, args, sample)
        spec.update({"kind": "rss", "threads": threads})
        result = common.run_child(spec, cores=None if args.no_pin else common.idle_cores(threads), timeout=args.timeout)
        document["rss"].append({"mode": "batch", "threads": threads, "n_points": len(sample), "result": result})
        print(f"  peak memory, batch {batch}: {result.get('peak_rss_bytes', result.get('error'))}", flush=True)
    document["finished_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    common.write_json(args.out, document)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
