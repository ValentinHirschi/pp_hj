#!/usr/bin/env python3
"""Stable digits of pp_hj against independent references, with the honesty of its error estimates.

    python3 benchmarks/profile/stability.py --out benchmarks/profile/results/stability.json [--smoke] [--ew-bank DIR]

For every point: the relative deviation of pp_hj from a reference (digits = -log10), pp_hj's own error estimate of
the same quantity (relative), and their ratio true / reported.

* ew    the W and Z form factors at the 300 points of mc200 and scan, against the old code's numbers (benchmarks/
        reference): the old code was run at its grid's mass ratios mH^2/mV^2 = 13074/5399 (W) and 14631/7775 (Z), so
        pp_hj evaluates the same points (the Higgs mass that gives the ratio exactly). Deviation: the helicity-summed
        Gram norm of the difference over that of the old value (the norm of pp_hj's error estimates), in exact
        rational arithmetic.
* top   the top-loop form factors at the same points, against the old code's one-loop script.
* heft  |HEFT|^2 against exact rational arithmetic (the closed form), normalised at the first point: this tests the
        relative accuracy over the points, not the absolute normalisation (which the check-point test covers).
"""

import argparse
import json
import math
import sys
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402

getcontext().prec = 60
PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494459")
OLD_AEWM1 = Decimal("132.2319")
GF = Decimal("1.16639e-5")
MZ = Decimal("91.1876")
B_W = Fraction(13074, 5399)
B_Z = Fraction(14631, 7775)


def old_boson_masses():
    """mW (from aEWM1, Gf, MZ: the old parameter card) and mZ, as Decimals."""
    alpha = 1 / OLD_AEWM1
    half = MZ * MZ / 2
    root = (half * half - PI * alpha * MZ * MZ / (Decimal(2).sqrt() * GF)).sqrt()
    return (half + root).sqrt(), MZ


def higgs_mass(boson):
    """The Higgs mass at which mH^2/mV^2 is the old grid's ratio exactly (40 digits)."""
    mw, mz = old_boson_masses()
    ratio, mass = (B_W, mw) if boson == "w" else (B_Z, mz)
    return (Decimal(ratio.numerator) / Decimal(ratio.denominator)).sqrt() * mass


def load_reference(names=("mc200", "scan")):
    """The old code's points and its W, Z and top form factors (8 strings: Re F1..F4, Im F1..F4)."""
    points = []
    for name in names:
        document = json.load(open(common.REFERENCE / f"{name}.json"))
        for r in document["results"]:
            entry = {"id": r["id"], "set": name, "s": Decimal(r["old_code_args"]["s"]), "t": Decimal(r["old_code_args"]["t"]), "mh_args": r["old_code_args"].get("mH")}
            for key in ("W", "Z", "top"):
                values = None
                if key in r:
                    for mode in ("persistent", "syscall"):
                        block = r[key].get(mode)
                        if block and block.get("status") == "ok" and block.get("values"):
                            values = [float(x) for x in block["values"]]
                            break
                entry[key] = values
                repeated = [rep for rep in (r.get(key) or {}).get("repetitions", []) if rep.get("status") == "ok"]
                entry[f"{key}_reproducible"] = (
                    all(rep.get("identical_to_reference") for rep in repeated) if repeated else None
                )
            points.append(entry)
    return points


def gram_exact(s, t, u):
    """The Gram matrix of the four tensor structures (benchmarks/old_code/old_me.py) as exact rationals."""
    s, t, u = Fraction(s), Fraction(t), Fraction(u)
    g = [[Fraction(0)] * 4 for _ in range(4)]
    g[0][0] = s**3 * t / (2 * u)
    g[0][1] = -(s**2) * u / 4
    g[0][2] = s**2 * t**2 / (4 * u)
    g[0][3] = s**2 * t / 2
    g[1][1] = s * u**3 / (2 * t)
    g[1][2] = -s * t * u / 4
    g[1][3] = -s * u**2 / 2
    g[2][2] = s * t**3 / (2 * u)
    g[2][3] = s * t**2 / 2
    g[3][3] = s * t * u
    for i in range(4):
        for j in range(i):
            g[i][j] = g[j][i]
    return g


def consistent_point(p, mh2):
    """The point as binary64 (the doubles nearest to the old code's decimal strings) with u = mH^2 - s - t from those doubles
    (exact, then rounded): the three invariants belong together, as they do in pp_hj. The old code used the decimal strings
    themselves, up to half a unit in the last place of s and t away."""
    s, t = float(p["s"]), float(p["t"])
    return {"id": p["id"], "s": s, "t": t, "u": float(mh2 - Decimal(s) - Decimal(t))}


def deviation(ours, theirs, s, t, u):
    """Relative distance of two form-factor vectors in the helicity-summed Gram norm (pp_hj's own norm, the one its error
    estimate refers to), evaluated in exact rational arithmetic on the binary64 values: |F - F'|_G / |F'|_G, theirs = the old
    code's (four real parts, then four imaginary parts). Exact because the Gram matrix is nearly singular next to the
    collinear limits, where the individual form factors are ill determined but their norm is not."""
    a = [(Fraction(re), Fraction(im)) for re, im in ours]
    b = [(Fraction(theirs[k]), Fraction(theirs[4 + k])) for k in range(4)]
    g = gram_exact(s, t, u)

    def norm2(v):  # Re(v^dagger G v), G real symmetric
        total = Fraction(0)
        for i in range(4):
            for j in range(4):
                total += g[i][j] * (v[i][0] * v[j][0] + v[i][1] * v[j][1])
        return total

    diff = [(x[0] - y[0], x[1] - y[1]) for x, y in zip(a, b)]
    reference = norm2(b)
    distance = norm2(diff)
    if reference <= 0:
        return None
    ratio = distance / reference
    return math.sqrt(ratio) if ratio > 0 else 0.0


def exact_heft(s, t, mh2):
    """Closed form of |HEFT|^2 up to a constant: (mH^8 + s^4 + t^4 + u^4)/(s t u) (exact rationals)."""
    s, t, mh2 = Fraction(s), Fraction(t), Fraction(mh2)
    u = mh2 - s - t
    return (mh2**4 + s**4 + t**4 + u**4) / (s * t * u)


def run(args):
    reference = load_reference()
    if args.smoke:
        reference = reference[:3] + reference[200:202]
    document = {"schema": "pp_hj.stability.v1", "host": common.host(), "smoke": args.smoke, "points": {}}
    mw, mz = old_boson_masses()
    # ---- electroweak: one process per boson at the old mass ratios
    for boson, mass in (("w", mw), ("z", mz)):
        key = boson.upper()
        mh = higgs_mass(boson)
        mh2 = mh * mh
        use = [p for p in reference if p[key]]
        points = [consistent_point(p, mh2) for p in use]
        kin = {q["id"]: (q["s"], q["t"], q["u"]) for q in points}
        spec = {
            "kind": "values", "suite": "ff", "contribution": boson, "points": points, "threads": args.threads,
            "parameters": {"mh": str(mh), "mt": "173", "ymt": "173", "aewm1": "132.2319"},
            "tolerance": args.tolerance,
        }
        if args.ew_bank:
            spec["banks"] = [args.ew_bank]
        result = common.run_child(spec, cores=common.idle_cores(args.threads), timeout=args.timeout)
        if "error" in result:
            print(f"ew {boson}: {result['error'][:500]}", flush=True)
            continue
        rows = []
        for p, value, error, failure in zip(use, result["values"], result["relative_errors"], result["failures"]):
            if failure or any(not math.isfinite(x) for pair in value for x in pair):
                rows.append({"id": p["id"], "failure": failure or "non-finite"})
                continue
            rows.append({"id": p["id"], "deviation": deviation(value, p[key], *kin[p["id"]]), "estimate": error,
                         "reproducible": p[f"{key}_reproducible"]})
        document["points"][f"ew_{boson}"] = {"tolerance": result["tolerance"], "rows": rows}
        print(f"ew {boson}: {len(rows)} points", flush=True)
    # ---- top loop
    use = [p for p in reference if p["top"]]
    mh2_top = Decimal("125.09") ** 2
    points = [consistent_point(p, mh2_top) for p in use]
    kin = {q["id"]: (q["s"], q["t"], q["u"]) for q in points}
    spec = {"kind": "values", "suite": "ff", "contribution": "top", "points": points, "threads": args.threads,
            "parameters": {"mh": "125.09", "mt": "173", "ymt": "173"}, "tolerance": args.tolerance}
    result = common.run_child(spec, cores=common.idle_cores(args.threads), timeout=args.timeout)
    if "error" in result:
        print("top:", result["error"][:500], flush=True)
    else:
        rows = []
        for p, value, error, failure in zip(use, result["values"], result["relative_errors"], result["failures"]):
            if failure:
                rows.append({"id": p["id"], "failure": failure})
                continue
            rows.append({"id": p["id"], "deviation": deviation(value, p["top"], *kin[p["id"]]), "estimate": error, "reproducible": p["top_reproducible"]})
        document["points"]["top"] = {"tolerance": result["tolerance"], "rows": rows}
        print(f"top: {len(rows)} points", flush=True)
    # ---- HEFT against exact arithmetic
    use = reference
    points = [consistent_point(p, Decimal("125.09") ** 2) for p in use]
    spec = {"kind": "values", "suite": "heft", "points": points, "threads": args.threads, "parameters": {"mh": "125.09", "mt": "173", "ymt": "173"}}
    result = common.run_child(spec, cores=common.idle_cores(args.threads), timeout=args.timeout)
    if "error" in result:
        print("heft:", result["error"][:500], flush=True)
    else:
        rows = []
        values = result["values"]
        exact = [exact_heft(p["s"], p["t"], Fraction(str(Decimal("125.09") ** 2))) for p in points]
        # normalise at the first point: pp_hj's prefactor
        scale = None
        for p, value, e in zip(points, values, exact):
            if math.isfinite(value) and value != 0:
                scale = Fraction(value) / Fraction(float(e)) if scale is None else scale
                break
        for p, value, e, error in zip(points, values, exact, result["relative_errors"]):
            ideal = float(Fraction(scale) * e) if scale else None
            if ideal is None or not math.isfinite(value):
                continue
            rows.append({"id": p["id"], "deviation": abs(value - ideal) / abs(ideal), "estimate": error})
        document["points"]["heft"] = {"rows": rows, "note": "normalisation fixed at the first point"}
        print(f"heft: {len(rows)} points", flush=True)
    common.write_json(args.out, document)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", required=True)
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--tolerance", type=float, default=None, help="form-factor tolerance (default: the module's)")
    parser.add_argument("--ew-bank", help="directory of the full grid banks (default: the shipped bank)")
    parser.add_argument("--timeout", type=float, default=7200)
    parser.add_argument("--smoke", action="store_true")
    run(parser.parse_args())
