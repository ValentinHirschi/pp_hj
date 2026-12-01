#!/usr/bin/env python3
"""Time and peak memory of every named amplitude, per subprocess (one core, several threads, fresh pinned processes).

    python3 benchmarks/profile/measure_amplitudes.py --out benchmarks/profile/results/amplitudes.json \
        [--ew-banks DIR] [--qcd-banks DIR] [--groups eff,one,ew2,two,ggh] [--smoke]

One entry per (amplitude or group of amplitudes, subprocess): |A|^2 of the amplitude for the tree-level, one-loop and
electroweak amplitudes; for the two-loop QCD ones the groups top (ytqcd + ytmt), bottom (ybqcd + ybmb) and top-bottom
(ytmb + ybmt), which share their master integrals, at points of the classes --classes of qcd_classes.json. Points: the 300 points of mc200
and scan for W, Z, and the effective theory and top loop of g g > H g (the old code's points; W and Z labelled by region), 300
random physical points for the other one-loop amplitudes. A call evaluates a cheap point many times (no result is cached).
Every configuration runs --rounds times in fresh processes, interleaved; per-point wall and CPU times are kept. Two-loop QCD
classes off the grid's nodes warm up at a point off the nodes, so that the transport kernels are built before the timed calls
(their cost is first_call_s, the first use).
"""

import argparse
import json
import math
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402
from measure import REFERENCE_CARD, WARM_POINTS, old_code_points  # noqa: E402

SUBPROCESS = {"gg": "g g > h g", "qqbar": "d d~ > h g", "qg": "d g > h d"}
QCD_GROUPS = {"top2": "|ytqcd+ytmt|^2", "bot2": "|ybqcd+ybmb|^2", "mix2": "|ytmb+ybmt|^2"}
_S = 1000.7**2
_T = -(_S - 125.0**2) * 0.4437
WARM_OFF_NODE = {"id": "warm-off-node", "s": _S, "t": _T, "u": 125.0**2 - _S - _T}  # in no class of qcd_classes.json


def random_points(count, seed=20261130):
    rng = random.Random(seed)
    points = []
    for i in range(count):
        s = math.exp(rng.uniform(math.log(130.0), math.log(30000.0))) ** 2
        t = -(s - 125.0**2) * rng.uniform(0.01, 0.99)
        points.append({"id": f"random{i}", "s": s, "t": t, "u": 125.0**2 - s - t})
    return points


def region(point):
    """Region of a point of mc200 or scan: soft (s - mH^2 small), collinear (t or u small) or bulk."""
    if point.get("stratum") in ("threshold", "threshold_deep"):
        return "soft"
    if point.get("stratum") == "collinear":
        return "collinear"
    if point.get("stratum"):
        return "bulk"
    mh2 = 125.09**2
    s, t = point["s"], point["t"]
    u = mh2 - s - t
    return "collinear" if min(-t, -u) < 1e-3 * (s - mh2) else "soft" if math.sqrt(s) - 125.09 < 2.0 else "bulk"


def ew_points():
    return [{**p, "region": region(p)} for p in old_code_points()]


def class_points(cls, limit=None):
    """Points of one class of qcd_classes.json (evenly spread over the class when limited)."""
    document = json.load(open(common.POINTS / "qcd_classes.json"))
    points = [
        {"id": p["id"], "s": float(Fraction(p["s"])), "t": float(Fraction(p["t"])), "u": float(Fraction(p["u"]))}
        for p in document["points"]
        if p["class"] == cls
    ]
    if limit and len(points) > limit:
        points = [points[i * len(points) // limit] for i in range(limit)]
    return points


def tasks(args):
    """(key, spec, points) of every measurement."""
    out = []
    wanted = set(args.groups.split(","))
    rnd = random_points(8 if args.smoke else 300)
    old_points = ew_points()[:: 100 if args.smoke else 1]
    replicas = {"heft": 2000, "top": 50, "bottom": 50}
    for name in ("heft", "top", "bottom"):
        group = "eff" if name == "heft" else "one"
        if group not in wanted:
            continue
        for key, process in SUBPROCESS.items():
            spec = {"term": f"|{name}|^2", "process": process, "replicas": replicas[name]}
            if key == "gg" and name != "bottom":
                out.append((f"{name}/{key}", {**spec, "parameters": REFERENCE_CARD, "warm_point": WARM_POINTS["gghg"]}, old_points))
            else:
                out.append((f"{name}/{key}", {**spec, "warm_point": WARM_POINTS["qcd"]}, rnd))
    if "ew2" in wanted:
        pts = old_points
        for name in ("w", "z"):
            spec = {"term": f"|{name}|^2", "process": SUBPROCESS["gg"], "parameters": REFERENCE_CARD, "warm_point": WARM_POINTS["gghg"]}
            if args.ew_banks:
                spec["banks"] = [args.ew_banks]
            out.append((f"{name}/gg", spec, pts))
    if "two" in wanted:
        for cls in args.classes.split(","):
            points = class_points(cls, 2 if args.smoke else args.per_class)
            for group, term in QCD_GROUPS.items():
                for key, process in SUBPROCESS.items():
                    warm = WARM_POINTS["qcd"] if cls == "node" else WARM_OFF_NODE
                    spec = {"term": term, "process": process, "warm_point": warm, "transport": args.transport}
                    if cls == "mass":  # the top mass off the grid's ratio
                        spec["parameters"] = {"mt": "173.0547", "ymt": "173.0547"}
                    if args.qcd_banks:
                        spec["qcd_banks"] = [args.qcd_banks]
                    out.append((f"{group}/{key}" + ("" if cls == "node" else f"@{cls}"), spec, points))
    if "ggh" in wanted:
        calls = [{"id": f"call{i}", "s": 1.0, "t": -1.0} for i in range(5 if args.smoke else 50)]
        for piece in ("heft_born", "heft_virtual", "ew_heft_born", "ew_heft_virtual"):
            out.append((f"{piece}/ggh", {"ggh": piece, "parameters": {"mh": "125.09", "mt": "173", "ymt": "173"}}, calls))
    return out


def compact(document):
    """Times with five significant digits (wall and CPU per point; no batch totals)."""
    def short(x):
        return [short(v) for v in x] if isinstance(x, list) else float(f"{x:.5g}")

    for entry in document["entries"].values():
        for field in ("one_core", "threads"):
            for run in entry[field]:
                run.pop("batch_wall_s", None)
                for key in ("wall_s", "cpu_s"):
                    if key in run:
                        run[key] = short(run[key])
    return document


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", required=True)
    parser.add_argument("--groups", default="eff,one,ew2,two,ggh")
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--rounds", type=int, default=3)
    parser.add_argument("--ew-banks")
    parser.add_argument("--qcd-banks")
    parser.add_argument("--classes", default="node", help="two-loop QCD point classes (qcd_classes.json); node needs no transport")
    parser.add_argument("--per-class", type=int, default=8, help="points per class")
    parser.add_argument("--transport", default="default", help="QCD transport route")
    parser.add_argument("--timeout", type=float, default=3600)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    if args.smoke:
        args.rounds = 1
    document = {"schema": "pp_hj.amplitudes.v1", "host": common.host(), "settings": common.public_settings(vars(args)), "entries": {}}
    todo = tasks(args)
    for key, spec, points in todo:
        document["entries"][key] = {"spec": common.public_settings({k: v for k, v in spec.items() if k not in ("warm_point",)}),
                                    "points": points, "one_core": [], "threads": [], "rss_one_point": [], "rss_batch": []}
    for round_index in range(args.rounds):
        for key, spec, points in todo:
            entry = document["entries"][key]
            base = {"suite": "amplitude", "points": points, "repeat": 1, "replicas": 1, **spec}
            quiet = {**base, "replicas": 1}
            one = common.run_child({**base, "kind": "time", "threads": 1}, cores=common.idle_cores(1), timeout=args.timeout)
            entry["one_core"].append(one)
            many = common.run_child({**base, "kind": "time", "threads": args.threads}, cores=common.idle_cores(args.threads), timeout=args.timeout)
            entry["threads"].append(many)
            if round_index == 0:
                rss = common.run_child({**quiet, "kind": "rss", "threads": 1, "points": points[:1]}, cores=common.idle_cores(1), timeout=args.timeout)
                entry["rss_one_point"].append(rss)
                rss = common.run_child({**quiet, "kind": "rss", "threads": args.threads}, cores=common.idle_cores(args.threads), timeout=args.timeout)
                entry["rss_batch"].append(rss)
            bad = [r["error"][:120] for r in (one, many) if "error" in r]
            print(f"round {round_index} {key}: {'ok' if not bad else bad}", flush=True)
    with open(args.out, "w") as f:  # compact: the file keeps every per-point time
        json.dump(compact(document), f, separators=(",", ":"))
        f.write("\n")
    print("wrote", args.out)


if __name__ == "__main__":
    main()
