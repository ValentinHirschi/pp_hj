#!/usr/bin/env python3
"""Build the benchmark phase-space point sets in benchmarks/points (schema pp_hj.points.v1).

Three sets are written:

  check_sa.json  the single reference point of the user's email (MadGraph check_sa, sqrt(s) = 1 TeV);
  mc200.json     200 points drawn with a fixed seed from the old Monte Carlo table
                 Results/cross_sections/MadFKS/sampling_points/processed_v3_fm_grid_30k.dat of the old
                 plugin, stratified in the kinematic regions that matter for the comparison;
  scan.json      a regular 10 x 10 scan in sqrt(s) and cos(theta*) for plots.

Only the Python standard library is used. The script is deterministic: running it again reproduces the
committed files byte for byte.

Conventions (identical to the old plugin, see fortran_bridge_ggHg_EW.cpp:162-164 of the old code):
  * momenta are (E, px, py, pz) in GeV in MadGraph leg order g(p1) g(p2) > H(p3) g(p4);
  * s = (p1 + p2)^2 and t = (p1 - p4)^2 are evaluated in IEEE double precision with exactly the
    expression of the old C++ bridge (component-wise sums, squares, then E^2 - px^2 - py^2 - pz^2),
    and u = mH^2 - s - t;
  * the old code receives s, t, mH, mV printed with 17 significant digits ("%.17e").
"""

import argparse
import json
import math
import os
import pathlib
import random

SCHEMA = "pp_hj.points.v1"
MH = 125.09
SEED = 20261127
# Workspace that holds this checkout and the SCRATCHPAD work area (old plugin, grids, run trees).
# Set PP_HJ_WORKSPACE to override; the default is the parent directory of the repository checkout.
WS = pathlib.Path(os.environ.get("PP_HJ_WORKSPACE", pathlib.Path(__file__).resolve().parents[3]))
OLD_DEFAULT = WS / "SCRATCHPAD/old_impl/higgsew_zip/aschweitzer-higgsew-b117233073e7"
TABLE = "Results/cross_sections/MadFKS/sampling_points/processed_v3_fm_grid_30k.dat"

# Strata of the Monte Carlo sample, tested in this order; a row belongs to the first one it matches.
# (name, number of points drawn, human-readable definition)
STRATA = [
    ("multi_tev", 20, "sqrt_s >= 2000 GeV"),
    ("tev", 20, "1000 GeV <= sqrt_s < 2000 GeV"),
    ("threshold_deep", 25, "gluon energy in the partonic rest frame E_g* < 0.1 GeV (soft, sqrt_s - mH < 0.1 GeV)"),
    ("threshold", 25, "0.1 GeV <= E_g* < 2 GeV (soft, near threshold)"),
    ("collinear", 30, "min(-t, -u) / (s - mH^2) < 1e-3, i.e. 1 - |cos(theta*)| < 2e-3, and not soft"),
    ("bulk", 80, "everything else"),
]

CONVENTIONS = {
    "units": "GeV for momenta and masses, GeV^2 for invariants",
    "momenta": "four rows (E, px, py, pz) in MadGraph leg order g(p1) g(p2) > H(p3) g(p4); p1, p2 incoming",
    "s": "(p1 + p2)^2",
    "t": "(p1 - p4)^2, p4 the outgoing gluon",
    "u": "mH^2 - s - t",
    "invariant_arithmetic": "s and t are computed in IEEE double precision with the expression of the old C++ "
    "bridge; they are the authoritative inputs of the form-factor codes",
    "old_code_args": "s, t, mH as the old bridge printed them (%.17e); the boson or top mass is appended by the runner",
    "G": "strong coupling g_s = sqrt(4 pi alpha_s) used for the table value",
    "mu_r": "renormalisation scale in GeV",
    "derived": "sqrt_s; pt = transverse momentum of the gluon; eg_star = (s - mH^2) / (2 sqrt_s); "
    "cos_theta_star = 1 + 2 t / (s - mH^2) (angle between p1 and the gluon in the partonic rest frame)",
}


def bridge_invariants(momenta):
    """s and t exactly as fortran_bridge_ggHg_EW.cpp computes them from (p1, p2, p_gluon_out)."""
    p = [momenta[0], momenta[1], momenta[3]]
    s = (
        (p[0][0] + p[1][0]) * (p[0][0] + p[1][0])
        - (p[0][1] + p[1][1]) * (p[0][1] + p[1][1])
        - (p[0][2] + p[1][2]) * (p[0][2] + p[1][2])
        - (p[0][3] + p[1][3]) * (p[0][3] + p[1][3])
    )
    t = (
        (p[0][0] - p[2][0]) * (p[0][0] - p[2][0])
        - (p[0][1] - p[2][1]) * (p[0][1] - p[2][1])
        - (p[0][2] - p[2][2]) * (p[0][2] - p[2][2])
        - (p[0][3] - p[2][3]) * (p[0][3] - p[2][3])
    )
    return s, t


def derived(s, t, pt):
    """Kinematic summary variables used for tags and plots."""
    sqrt_s = math.sqrt(s)
    return {
        "sqrt_s": sqrt_s,
        "pt": pt,
        "eg_star": (s - MH * MH) / (2.0 * sqrt_s),
        "cos_theta_star": 1.0 + 2.0 * t / (s - MH * MH),
    }


def tags_for(s, t, pt):
    """All descriptive tags of a point (a point can carry several)."""
    d = derived(s, t, pt)
    u = MH * MH - s - t
    tags = []
    if d["sqrt_s"] >= 2000.0:
        tags.append("multi_tev")
    elif d["sqrt_s"] >= 1000.0:
        tags.append("tev")
    if d["eg_star"] < 2.0:
        tags.append("soft")
        tags.append("near_threshold")
    if d["eg_star"] < 0.1:
        tags.append("deep_soft")
    if min(-t, -u) / (s - MH * MH) < 1e-3:
        tags.append("collinear")
    if pt < 1.0:
        tags.append("low_pt")
    # Coverage of the old boundary grid (understand/read-old-numerics.md, section 4).
    if d["sqrt_s"] > 4381.0 or pt < 0.0053 or pt > 2183.0:
        tags.append("outside_old_grid_range")
    return tags


def stratum_of(s, t, pt):
    d = derived(s, t, pt)
    u = MH * MH - s - t
    if d["sqrt_s"] >= 2000.0:
        return "multi_tev"
    if d["sqrt_s"] >= 1000.0:
        return "tev"
    if d["eg_star"] < 0.1:
        return "threshold_deep"
    if d["eg_star"] < 2.0:
        return "threshold"
    if min(-t, -u) / (s - MH * MH) < 1e-3:
        return "collinear"
    return "bulk"


def point_record(pid, momenta, s, t, g, mu_r, tags, extra=None):
    pt = math.hypot(momenta[3][1], momenta[3][2])
    rec = {
        "id": pid,
        "momenta": momenta,
        "s": s,
        "t": t,
        "u": MH * MH - s - t,
        "mH": MH,
        "G": g,
        "alpha_s": g * g / (4.0 * math.pi),
        "mu_r": mu_r,
        "old_code_args": {"s": "%.17e" % s, "t": "%.17e" % t, "mH": "%.17e" % MH},
        "tags": tags,
    }
    rec.update(derived(s, t, pt))
    if extra:
        rec.update(extra)
    return rec


def write_set(path, name, description, points, extra_header=None):
    doc = {"schema": SCHEMA, "name": name, "description": description, "conventions": CONVENTIONS}
    if extra_header:
        doc.update(extra_header)
    doc["n_points"] = len(points)
    doc["points"] = points
    path.write_text(json.dumps(doc, indent=1) + "\n")
    print(f"wrote {path} ({len(points)} points)")


def make_check_sa(out):
    g = math.sqrt(4.0 * math.pi * 0.118)
    momenta = [
        [500.0, 0.0, 0.0, 500.0],
        [500.0, 0.0, 0.0, -500.0],
        [507.8238, 109.1886, 437.8703, -196.4304],
        [492.1762, -109.1886, -437.8703, 196.4304],
    ]
    # The email prints the momenta with seven digits only; the invariants below are the ones the old
    # bridge printed with 17 digits and are authoritative.
    s, t = 1.00000000000000000e06, -2.95745822106593405e05
    rec = point_record("check_sa", momenta, s, t, g, MH, ["check_sa", "tev", "bulk"], {"momenta_exact": False})
    write_set(
        out / "check_sa.json",
        "check_sa",
        "The MadGraph check_sa point of the user's email (reference/email_description.txt): sqrt(s) = 1 TeV, "
        "RAMBO with the fixed seed of check_sa.f. The momenta are known to the seven printed digits only "
        "(momenta_exact = false); s and t are the 17-digit values the old bridge passed to Mathematica.",
        [rec],
        {
            "parameters": {
                "aEWM1": 132.2319,
                "Gf": 1.16639e-5,
                "aS": 0.118,
                "MZ": 91.1876,
                "MH": MH,
                "MT": 173.0,
                "ymt": 173.0,
                "MW": 80.38499404477372,
                "note": "legacy param_card.dat of the old UFO model; MW follows from (MZ, Gf, aEWM1)",
            }
        },
    )


def make_mc200(out, old_root):
    table = old_root / TABLE
    rows = []
    with table.open() as handle:
        declared = int(handle.readline())
        for line in handle:
            rows.append([float(x) for x in line.split()])
    assert len(rows) == declared == 29175, (len(rows), declared)
    by_stratum = {name: [] for name, _, _ in STRATA}
    kin = []
    for index, row in enumerate(rows):
        momenta = [row[0:4], row[4:8], row[8:12], row[12:16]]
        s, t = bridge_invariants(momenta)
        pt = math.hypot(row[13], row[14])
        kin.append((momenta, s, t, pt))
        by_stratum[stratum_of(s, t, pt)].append(index)
    rng = random.Random(SEED)
    points = []
    population = {}
    for name, count, _ in STRATA:
        population[name] = len(by_stratum[name])
        for index in sorted(rng.sample(by_stratum[name], count)):
            momenta, s, t, pt = kin[index]
            row = rows[index]
            points.append(
                point_record(
                    "mc200-%05d" % index,
                    momenta,
                    s,
                    t,
                    row[16],
                    row[17],
                    tags_for(s, t, pt),
                    {"stratum": name, "table_row": index, "table_me": row[18]},
                )
            )
    write_set(
        out / "mc200.json",
        "mc200",
        "200 phase-space points of g g > H g drawn with a fixed seed from the old Monte Carlo table "
        f"{TABLE} (29175 rows; per row 16 momentum components, G, MU_R and the matrix element). "
        "table_row is the zero-based row index after the header line and table_me the table's value, which is "
        "the old code's helicity- and colour-summed and averaged 2 Re(EW HEFT^*) at that point. The sample is "
        "stratified: the strata are tested in the listed order and a row belongs to the first one it matches.",
        points,
        {
            "source_table": TABLE,
            "seed": SEED,
            "sampler": "python random.Random(seed).sample(sorted row indices of the stratum, n), strata in listed order",
            "strata": [
                {"name": name, "n_drawn": count, "n_in_table": population[name], "definition": text}
                for name, count, text in STRATA
            ],
        },
    )


def make_scan(out):
    g = math.sqrt(4.0 * math.pi * 0.118)
    sqrt_s_values = [130.0, 160.0, 200.0, 250.0, 350.0, 500.0, 750.0, 1000.0, 2000.0, 4000.0]
    # Only cos(theta*) >= 0: the mirror point t <-> u is the (u, t) crossing the old code evaluates anyway.
    cos_values = [0.0, 0.2, 0.4, 0.6, 0.8, 0.9, 0.95, 0.99, 0.999, 0.9999]
    points = []
    for i, sqrt_s in enumerate(sqrt_s_values):
        for j, cos_theta in enumerate(cos_values):
            e_beam = sqrt_s / 2.0
            e_g = (sqrt_s * sqrt_s - MH * MH) / (2.0 * sqrt_s)
            sin_theta = math.sqrt(1.0 - cos_theta * cos_theta)
            gluon = [e_g, e_g * sin_theta, 0.0, e_g * cos_theta]
            higgs = [sqrt_s - e_g, -gluon[1], 0.0, -gluon[3]]
            momenta = [[e_beam, 0.0, 0.0, e_beam], [e_beam, 0.0, 0.0, -e_beam], higgs, gluon]
            s, t = bridge_invariants(momenta)
            pt = math.hypot(gluon[1], gluon[2])
            points.append(
                point_record(
                    "scan-%02d-%02d" % (i, j),
                    momenta,
                    s,
                    t,
                    g,
                    MH,
                    tags_for(s, t, pt),
                    {"scan_sqrt_s": sqrt_s, "scan_cos_theta_star": cos_theta},
                )
            )
    write_set(
        out / "scan.json",
        "scan",
        "Regular 10 x 10 scan for plots: sqrt(s) in {130, 160, 200, 250, 350, 500, 750, 1000, 2000, 4000} GeV "
        "times cos(theta*) in {0, 0.2, 0.4, 0.6, 0.8, 0.9, 0.95, 0.99, 0.999, 0.9999}, theta* being the angle "
        "between p1 and the outgoing gluon in the partonic rest frame (momenta are given in that frame, the "
        "gluon in the x-z plane). alpha_s = 0.118, mu_r = mH.",
        points,
        {"scan_axes": {"sqrt_s": sqrt_s_values, "cos_theta_star": cos_values}},
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--old-root", type=pathlib.Path, default=OLD_DEFAULT, help="unpacked old plugin")
    parser.add_argument(
        "--out",
        type=pathlib.Path,
        default=pathlib.Path(__file__).resolve().parents[1] / "points",
        help="output directory (default: benchmarks/points)",
    )
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    make_check_sa(args.out)
    make_mc200(args.out, args.old_root)
    make_scan(args.out)


if __name__ == "__main__":
    main()
