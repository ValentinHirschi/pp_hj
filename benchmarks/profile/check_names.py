#!/usr/bin/env python3
"""Compare amplitudes.json with the running pp_hj module: names, sums, subprocesses, eps orders and g g > H pieces.

    python3 benchmarks/profile/check_names.py [--qcd-banks DIR]

--qcd-banks: the QCD boundary grid (the eps orders and quark channels of the two-loop pieces need it; without it they are
checked at the shipped nodes). Prints the differences; exit status 1 if there is any.
"""

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np

import pp_hj

catalog = json.load(open(Path(__file__).resolve().parent / "amplitudes.json"))
problems = []


def check(condition, text):
    if not condition:
        problems.append(text)
        print("DIFFERENT:", text)


parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--qcd-banks")
args = parser.parse_args()

# the names the parser knows (its own error message lists them)
try:
    pp_hj.term_name("|no_such_amplitude|^2")
    known = set()
except Exception as error:
    listed = re.search(r"known: ([^)]*)\)", str(error)).group(1)
    known = {name.strip().lower() for name in listed.split(",")}
documented = {a["name"] for a in catalog["amplitudes"]} | {s["name"] for s in catalog["sums"]}
check(known == documented, f"names: module {sorted(known - documented)} / catalog {sorted(documented - known)}")
for name in documented:
    pp_hj.term_name(f"|{name}|^2")

# subprocesses and eps orders at a node of the QCD grid
kwargs = {"qcd_banks": [args.qcd_banks]} if args.qcd_banks else {}
calc = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4), **kwargs)
s, t = np.array([998001.0]), np.array([-282783.94857142857])
u = np.array([125.0**2 - s[0] - t[0]])
for a in catalog["amplitudes"]:
    for key, process in catalog["subprocesses"].items():
        try:
            out = calc.evaluate(s=s, t=t, u=u, terms=[f"|{a['name']}|^2"], process=process, detailed=True)
            works = out["failures"][0] is None
        except pp_hj.UnsupportedError:
            works = False
        check(works == (key in a["subprocesses"]), f"{a['name']} for {process}: module {works}, catalog {key in a['subprocesses']}")
    if a["group"] in ("one", "top2", "mix2", "bot2"):
        lo, hi = (0, 2) if a["loops"] == 1 else (-2, 0)
        for order in range(-3, 4):
            try:
                calc.qcd_form_factors(a["name"], s=s, t=t, u=u, process="g g > h g", eps_order=order)
                works = True
            except pp_hj.UnsupportedError:
                works = False
            check(works == (lo <= order <= hi), f"{a['name']} at eps^{order}: module {works}, catalog {lo <= order <= hi}")

reference = pp_hj.Calculator(pp_hj.Parameters.electroweak_reference())
for piece in catalog["ggh"]:
    try:
        reference.ggh(piece["name"])
    except Exception as error:  # noqa: BLE001
        check(False, f"ggh {piece['name']}: {error}")
print("checked", len(documented), "names,", len(catalog["ggh"]), "g g > H pieces:", "differences found" if problems else "all agree")
sys.exit(1 if problems else 0)
