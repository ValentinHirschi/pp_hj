#!/usr/bin/env python3
"""Time and peak memory of the W and Z pair, 2 Re(EW HEFT*), one core and several threads.

    python3 benchmarks/profile/measure.py [--banks DIR] --out benchmarks/profile/results/ew_full.json

--banks: the directory of the full boundary grid (default: the bank that ships with the module). Points: the 300 points of
mc200 and scan. Every configuration runs --rounds times in fresh processes, pinned to idle cores and interleaved; one core:
one point per call, several threads: the whole batch per call.
"""

import argparse
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

REFERENCE_CARD = {"mh": "125.09", "mt": "173", "ymt": "173", "aewm1": "132.2319"}
# Warm-up points outside the measured sets: MadGraph's check point (g g > H g) and a node of the QCD grid that is not one of
# the measured ones (sqrt(s) = 999 GeV, z = 403/1400).
WARM_POINTS = {
    "gghg": {"id": "warm", "s": 1.0e6, "t": -2.95745822106593405e5, "u": 125.09**2 - 1.0e6 + 2.95745822106593405e5, "alpha_s": 0.118},
    "qcd": {"id": "warm", "s": 998001.0, "t": -282783.94857142857, "u": 125.0**2 - 998001.0 + 282783.94857142857},
}


def old_code_points():
    """The points of the old code's reference runs (mc200 and scan), with u = mH^2 - s - t."""
    points = []
    for name in ("mc200", "scan"):
        for p in json.load(open(common.POINTS / f"{name}.json"))["points"]:
            points.append({"id": p["id"], "s": p["s"], "t": p["t"], "u": p["mH"] ** 2 - p["s"] - p["t"], "alpha_s": p["alpha_s"], "stratum": p.get("stratum")})
    return points


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", required=True)
    parser.add_argument("--banks")
    parser.add_argument("--threads", default="1,16")
    parser.add_argument("--rounds", type=int, default=3)
    parser.add_argument("--timeout", type=float, default=3600)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    points = old_code_points()[:: 100 if args.smoke else 1]
    threads_list = [int(x) for x in args.threads.split(",")]
    document = {"schema": "pp_hj.profile.v1", "suite": "ew", "host": common.host(), "settings": common.public_settings(vars(args)),
                "points": points, "time": {str(t): [] for t in threads_list}}
    for round_index in range(1 if args.smoke else args.rounds):
        for threads in threads_list:
            spec = {"suite": "amplitude", "term": "2Re(EW HEFT*)", "process": "g g > h g", "kind": "time", "points": points, "threads": threads,
                    "parameters": REFERENCE_CARD, "warm_point": WARM_POINTS["gghg"]}
            if args.banks:
                spec["banks"] = [args.banks]
            started = time.time()
            result = common.run_child(spec, cores=common.idle_cores(threads), timeout=args.timeout)
            document["time"][str(threads)].append(result)
            print(f"round {round_index}, {threads} threads: {result.get('error', 'ok')[:200]} ({time.time() - started:.1f} s)", flush=True)
    common.write_json(args.out, document)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
