#!/usr/bin/env python3
"""Stable digits of pp_hj against independent references, and the ratio of true to reported error.

    python3 benchmarks/profile/stability.py --out benchmarks/profile/results/stability.json [--smoke] [--ew-bank DIR]

For every value: the relative deviation of pp_hj from a reference and pp_hj's own error estimate, at the default tolerance and
at a tight one (1e-13).

* w, z  the form factors at the 300 points of mc200 and scan against the old code's numbers (benchmarks/reference). The old code
        does not evaluate the requested point: it replaces s/mV^2 and t/mV^2 by rationals within an absolute 1e-16, which moves a
        small t by up to 5e-11 of itself, and takes its grid's mass ratio (13074/5399 for W, 14631/7775 for Z). pp_hj evaluates
        the point that the old code recorded (the end points of its transports), at the Higgs mass that gives the ratio.
* top   the top-loop form factors at the same points against the old one-loop script, which squares the binary64 mH.
* heft  |HEFT|^2 against exact rational arithmetic (the closed form), normalised at the first point: a test of the relative
        accuracy over the points; the absolute normalisation is covered by the repository's check-point tests.

The deviation of form factors is measured in the helicity-summed Gram norm, the norm of pp_hj's error estimates. The ratio is
deviation / (estimate + 1e-15); 1e-15 covers the rounding of the binary64 numbers that both codes return.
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
OLD_MH = Decimal(125.09)  # the binary64 number that the old scripts square
RATIO = {"w": Fraction(13074, 5399), "z": Fraction(14631, 7775)}
TIGHT = 1e-13


def old_boson_masses():
    """mW (from aEWM1, Gf, MZ: the old parameter card) and mZ, as Decimals."""
    alpha = 1 / OLD_AEWM1
    half = MZ * MZ / 2
    root = (half * half - PI * alpha * MZ * MZ / (Decimal(2).sqrt() * GF)).sqrt()
    return (half + root).sqrt(), MZ


def higgs_mass(boson):
    """The Higgs mass at which mH^2/mV^2 is the old grid's ratio exactly (to the 60 digits of the arithmetic)."""
    mass = old_boson_masses()[0 if boson == "w" else 1]
    ratio = RATIO[boson]
    return (Decimal(ratio.numerator) / Decimal(ratio.denominator)).sqrt() * mass


def recorded_point(entry, boson):
    """(s, t, u)/mV^2 of the point that the old code evaluated: the end points of its transports to the crossings
    (s, u) and (s, t), recorded as doubles."""
    ends = {t["crossing"]: t["end"] for t in entry[boson.upper()]["persistent"]["transports"]}
    return Fraction(ends[2][0]), Fraction(ends[2][1]), Fraction(ends[1][1])


def load_reference(names=("mc200", "scan")):
    """The old code's records of the points, with the printed form factors of W, Z and top (Re F1..F4, Im F1..F4)."""
    out = []
    for name in names:
        for r in json.load(open(common.REFERENCE / f"{name}.json"))["results"]:
            out.append({"id": r["id"], "record": r, "s": float(r["old_code_args"]["s"]), "t": float(r["old_code_args"]["t"])})
    return out


def printed(entry, channel):
    return [float(x) for x in entry["record"][channel]["persistent"]["values"]]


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


def deviation(ours, theirs, s, t, u):
    """|F - F'| / |F'| in the helicity-summed Gram norm, in exact rational arithmetic on the binary64 values (next to the
    collinear limits the Gram matrix is nearly singular). ours: four [re, im]; theirs: four real, then four imaginary parts."""
    a = [(Fraction(re), Fraction(im)) for re, im in ours]
    b = [(Fraction(theirs[k]), Fraction(theirs[4 + k])) for k in range(4)]
    g = gram_exact(s, t, u)

    def norm2(v):
        return sum(g[i][j] * (v[i][0] * v[j][0] + v[i][1] * v[j][1]) for i in range(4) for j in range(4))

    ratio = norm2([(x[0] - y[0], x[1] - y[1]) for x, y in zip(a, b)]) / norm2(b)
    return math.sqrt(ratio) if ratio > 0 else 0.0


def exact_heft(s, t, mh2):
    """Closed form of |HEFT|^2 up to a constant: (mH^8 + s^4 + t^4 + u^4)/(s t u), exact rationals."""
    s, t, mh2 = Fraction(s), Fraction(t), Fraction(mh2)
    u = mh2 - s - t
    return (mh2**4 + s**4 + t**4 + u**4) / (s * t * u)


def form_factors(contribution, points, parameters, tolerance, args, banks=None):
    spec = {"kind": "values", "suite": "ff", "contribution": contribution, "points": points, "threads": args.threads, "parameters": parameters, "tolerance": tolerance}
    if banks:
        spec["banks"] = [banks]
    result = common.run_child(spec, cores=common.idle_cores(args.threads), timeout=args.timeout)
    if "error" in result:
        sys.exit(f"{contribution}: {result['error'][:500]}")
    return result


def compare(contribution, channel, reference, points, parameters, args, banks=None):
    """Rows (id, deviation, estimate) at the default and at the tight tolerance."""
    out = {}
    for label, tolerance in (("default", None), ("tight", TIGHT)):
        result = form_factors(contribution, points, parameters, tolerance, args, banks)
        rows = []
        for entry, p, values, estimate, failure in zip(reference, points, result["values"], result["relative_errors"], result["failures"]):
            if failure:
                rows.append({"id": entry["id"], "failure": failure})
            else:
                rows.append({"id": entry["id"], "deviation": deviation(values, printed(entry, channel), p["s"], p["t"], p["u"]), "estimate": estimate})
        out[label] = {"tolerance": result["tolerance"], "rows": rows}
        worst = max(r["deviation"] for r in rows if "deviation" in r)
        print(f"{contribution} {label}: {len(rows)} points, largest deviation {worst:.1e}", flush=True)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", required=True)
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--ew-bank", help="directory of the full grid banks (default: the shipped bank)")
    parser.add_argument("--timeout", type=float, default=3600)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    reference = load_reference()
    if args.smoke:
        reference = reference[:3] + reference[200:202]
    document = {"schema": "pp_hj.stability.v2", "host": common.host(), "smoke": args.smoke, "amplitudes": {}}
    masses = dict(zip("wz", old_boson_masses()))
    for boson in "wz":
        mv2 = Fraction(masses[boson] ** 2)
        points = []
        for entry in reference:
            s, t, u = recorded_point(entry["record"], boson)
            points.append({"id": entry["id"], "s": float(s * mv2), "t": float(t * mv2), "u": float(u * mv2)})
        parameters = {"mh": str(higgs_mass(boson)), "mt": "173", "ymt": "173", "aewm1": str(OLD_AEWM1)}
        document["amplitudes"][boson] = compare(boson, boson.upper(), reference, points, parameters, args, args.ew_bank)
    points = [{"id": e["id"], "s": e["s"], "t": e["t"], "u": float(OLD_MH**2 - Decimal(e["s"]) - Decimal(e["t"]))} for e in reference]
    parameters = {"mh": str(OLD_MH), "mt": "173", "ymt": "173"}
    document["amplitudes"]["top"] = compare("top", "top", reference, points, parameters, args)
    spec = {"kind": "values", "suite": "heft", "points": points, "threads": args.threads, "parameters": parameters}
    result = common.run_child(spec, cores=common.idle_cores(args.threads), timeout=args.timeout)
    exact = [exact_heft(p["s"], p["t"], Fraction(OLD_MH**2)) for p in points]
    scale = Fraction(result["values"][0]) / exact[0]
    rows = [{"id": p["id"], "deviation": abs(float(Fraction(v) / (scale * e) - 1)), "estimate": err} for p, v, e, err in zip(points, result["values"], exact, result["relative_errors"])]
    document["amplitudes"]["heft"] = {"default": {"tolerance": None, "rows": rows}}
    common.write_json(args.out, document)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
