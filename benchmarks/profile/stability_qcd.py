#!/usr/bin/env python3
"""Stable digits of the QCD form factors against the old code (one- and two-loop pieces), and the honesty of the estimates.

    python3 benchmarks/profile/stability_qcd.py --reference campaign2.jsonl[.gz] --out results/stability_qcd.json

The reference is the old worker's per-point output: one JSON line per point, mass mode and process (the lines of the
old-code campaigns, e.g. campaign2.jsonl; fields: point.id, point.s, point.t, point.u, process, mode, form_factors
{one_loop|two_loop: {piece: {order: [[re, im], ...]}}} at mu = 125 in the old plugin's normalisation (Yukawa included),
corrected_two_loop_eps0 (qqhg3 only)). pp_hj evaluates qcd_form_factors(..., plugin=True) at the same point, same orders.

Conventions (as in pp_hj's own comparison with the old code): the two-loop eps^0 pieces of q~ g > H q~ and g q~ > H q~
use the corrected values; the quark-channel ytmb and ybmt eps^0 carry the old normalisation of the double-logarithm
integrals, smaller than pp_hj's by 4/3 ln(m^2/GeV^2) F1/(16 pi^2) with m the Higgs-coupled loop mass, which is added;
the deviation of a value is relative to the largest |value| of the same form factor over its eps orders. ratio =
deviation / (pp_hj's error estimate + 4e-16 of that scale, for the old code's binary64 output).
"""

import argparse
import gzip
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

PI2 = math.pi**2
MT2 = 359375 / 12  # (125 sqrt(23/12))^2, GeV^2
MB2 = (21 / 5) ** 2
PIECE = {"yt": "top", "yb": "bottom"}


def lines(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as f:
        for line in f:
            if line.strip():
                yield json.loads(line)


def evaluator_spec(points, args):
    spec = {"kind": "values", "suite": "qcd_ff", "points": points, "threads": 1, "processes": args.processes, "requests": [], "transport": args.transport}
    if args.banks:
        spec["qcd_banks"] = args.banks
    return spec


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--points", default=str(common.POINTS / "qcd_classes.json"))
    parser.add_argument("--classes", help="classes of points to include, comma-separated (default: every class of the point set)")
    parser.add_argument("--ids", help="point ids, comma-separated")
    parser.add_argument("--processes", default="g g > h g,d d~ > h g,d~ d > h g,d g > h d,g d > h d,d~ g > h d~,g d~ > h d~")
    parser.add_argument("--transport", default="default")
    parser.add_argument("--banks", action="append")
    parser.add_argument("--limit", type=int, help="first N points of the selection")
    parser.add_argument("--smoke", action="store_true", help="one point")
    parser.add_argument("--timeout", type=float, default=7200)
    args = parser.parse_args()
    args.processes = args.processes.split(",")
    from fractions import Fraction

    classes = args.classes.split(",") if args.classes else None
    points = {}
    for p in json.load(open(args.points))["points"]:
        if classes and p["class"] not in classes:
            continue
        points[p["id"]] = p
    if args.ids:
        points = {i: points[i] for i in args.ids.split(",") if i in points}
    reference = defaultdict(list)
    for d in lines(args.reference):
        reference[d["point"]["id"]].append(d)
    ids = [i for i in points if i in reference]
    if args.smoke:
        ids = ids[:1]
    if args.limit:
        ids = ids[: args.limit]
    print(f"{len(ids)} points with reference values", flush=True)
    # piece -> set of orders, from the reference
    requests = []
    seen = set()
    for i in ids:
        for d in reference[i]:
            for loop, pieces in d["form_factors"].items():
                for piece, orders in pieces.items():
                    for order in orders:
                        key = (piece, int(order))
                        if key not in seen:
                            seen.add(key)
                            requests.append([PIECE.get(piece, piece), int(order)])
    # pp_hj's values: one child per orientation set (crossed points for g g > h g)
    ours = {}
    for crossed in (False, True):
        pts = []
        for i in ids:
            p = points[i]
            s, t, u = float(Fraction(p["s"])), float(Fraction(p["t"])), float(Fraction(p["u"]))
            pts.append({"id": i, "s": s, "t": u if crossed else t, "u": t if crossed else u})
        spec = evaluator_spec(pts, args)
        spec["requests"] = requests
        spec["processes"] = ["g g > h g"] if crossed else args.processes
        result = common.run_child(spec, cores=common.idle_cores(1), timeout=args.timeout)
        if "error" in result:
            print("error:", result["error"][:800])
            sys.exit(1)
        for record in result["points"]:
            ours[(record["id"] + ("[tu]" if crossed else ""), None)] = record["pieces"]
    # comparison
    samples = []
    missing = []
    for i in ids:
        for d in reference[i]:
            process = d["process"]
            mine_id = i + ("[tu]" if "[t<->u]" in process else "")
            base = process.replace(" [t<->u]", "")
            mine = ours.get((mine_id, None), {}).get(base)
            if mine is None:
                missing.append([i, process])
                continue
            defect = d.get("corrected_two_loop_eps0") or {}
            one_loop = {PIECE.get(p, p): o for p, o in d["form_factors"].get("one_loop", {}).items()}
            for loop, pieces in d["form_factors"].items():
                for piece, orders in pieces.items():
                    if loop == "two_loop" and defect and piece in defect:
                        orders = {**orders, "0": defect[piece]}
                    name = PIECE.get(piece, piece)
                    record = mine.get(name)
                    if record is None:
                        missing.append([i, process, piece])
                        continue
                    nff = len(next(iter(orders.values())))
                    offset = None
                    if not base.startswith("g g") and piece in ("ytmb", "ybmt"):
                        partner = "yt" if piece == "ytmb" else "yb"
                        mass = MT2 if piece == "ytmb" else MB2
                        f1 = mine.get(PIECE[partner], {}).get("0")
                        if f1:
                            offset = [4 / 3 * math.log(mass) / (16 * PI2) * complex(*z) for z in f1["values"]]
                    for ff in range(nff):
                        ours_abs = max(abs(complex(*record[o]["values"][ff])) for o in orders if o in record)
                        theirs_abs = max(abs(complex(*orders[o][ff])) for o in orders)
                        scale = max(ours_abs, theirs_abs)
                        if scale == 0:
                            continue
                        for o, vals in orders.items():
                            if o not in record:
                                continue
                            want = complex(*vals[ff]) + (offset[ff] if offset is not None and o == "0" else 0)
                            got = complex(*record[o]["values"][ff])
                            error = record[o]["errors"][ff]
                            diff = abs(got - want)
                            samples.append({"id": i, "process": process, "piece": piece, "loop": loop, "order": o, "ff": ff,
                                            "deviation": diff / scale, "ratio": diff / (error + 4e-16 * scale)})
    digits = defaultdict(list)
    ratios = defaultdict(list)
    for s in samples:
        digits[s["loop"]].append(s["deviation"])
        ratios[s["loop"]].append(s["ratio"])
    summary = {}
    edges = (3, 5, 8, 10, 12, 14, 15)
    for loop in digits:
        dv = digits[loop]
        dig = [16.0 if x == 0 else -math.log10(x) for x in dv]
        counts = [0] * (len(edges) + 1)
        for x in dig:
            counts[sum(x >= e for e in edges)] += 1
        rs = sorted(ratios[loop])
        summary[loop] = {"digit_classes": counts, "n": len(dv), "worst_digits": min(dig),
                         "ratio": {"p50": rs[len(rs) // 2], "p95": rs[int(len(rs) * 0.95)], "max": rs[-1], "above_1": sum(x > 1 for x in rs) / len(rs)}}
        print(loop, summary[loop])
    common.write_json(args.out, {"schema": "pp_hj.stability_qcd.v1", "host": common.host(), "settings": common.public_settings(vars(args)), "points": ids,
                                 "missing": missing[:50], "summary": summary})


if __name__ == "__main__":
    main()
