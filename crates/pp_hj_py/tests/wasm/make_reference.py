"""Write ``reference.json``: the values of the native build that the browser build (the
Pyodide wheel of ``just wasm-wheel``) must reproduce, with their error estimates.

    python crates/pp_hj_py/tests/wasm/make_reference.py            # rewrite reference.json
    python crates/pp_hj_py/tests/wasm/make_reference.py --check    # compare with the file, write nothing

Run it with the native module (``just dev-install``) and a Symbolica licence. It evaluates
without a grid, as the browser build does: ``PP_HJ_CACHE_DIR`` names an empty directory and the
QCD banks are the 44 shipped nodes of ``data/cache/qcd`` (the files the browser build embeds),
so both builds start from the same stored data. The off-node two-loop point takes one to two
minutes (41 Taylor charts from the nearest shipped node).

``test_browser_build.py`` (``just wasm-test``) compares every number: bit for bit for the terms
a case lists under ``exact``, else within the sum of the two error estimates.
"""

import json
import os
import pathlib
import sys
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
REPOSITORY = HERE.parents[3]
REFERENCE = HERE / "reference.json"

# no grid: an empty grid directory, and no data directory either
_scratch = tempfile.mkdtemp(prefix="pp_hj_reference_")
os.environ["PP_HJ_CACHE_DIR"] = os.path.join(_scratch, "grid")
os.environ["XDG_DATA_HOME"] = os.path.join(_scratch, "data")
os.makedirs(os.environ["PP_HJ_CACHE_DIR"])

import numpy as np  # noqa: E402

import pp_hj  # noqa: E402

MH2 = 125.0**2

# (s, t) in GeV^2. The first is a node of the shipped QCD subset (sqrt(s) = 999 GeV,
# z = 403/1400), the second lies between the nodes, the last is MadGraph's check point.
S = [998001.0, 640000.0, 250000.0, 1.0e6]
T = [-282783.94857142857, -211000.0, -90000.0, -2.95745822106593405e5]
# two nodes of the shipped QCD subset: sqrt(s) = 999 GeV, z = 403/1400 and 2001 GeV, z = 667/1400
NODE_S = [998001.0, 2001.0**2]
NODE_T = [-(998001.0 - MH2) * 403.0 / 1400.0, -(2001.0**2 - MH2) * 667.0 / 1400.0]

# The W and Z scan of the example notebook (example/notebook.py), formed as the notebook forms
# it: the page of `just wasm-notebook` is compared with these values (`just wasm-notebook-test`).
SCAN_Z = np.linspace(0.04, 0.96, 13)
SCAN_S = np.full_like(SCAN_Z, 500.0**2)
SCAN_T = -SCAN_Z * (SCAN_S - MH2)

# What the cases compute. `exact` lists the terms that the WebAssembly build gives bit for bit
# as the native build (found so with the builds this file was made with, in Pyodide 314.0.0 and
# 314.0.7); the other terms agree within their error estimates and differ by a few units in the
# last place: the two builds use different arithmetic (GMP and MPFR natively, Symbolica's
# pure-Rust numbers in the browser), another C library for the elementary functions, and
# RustFlow's double-double kernel with or without a fused multiply-add.
CASES = [
    {
        "name": "closed forms, g g > H g",
        "qcd": {"nf": 4},
        "process": "g g > h g",
        "s": S,
        "t": T,
        "terms": ["|HEFT|^2", "|top|^2", "|bottom|^2", "2Re(top HEFT*)"],
        "exact": ["|HEFT|^2", "|top|^2", "|bottom|^2"],
    },
    {
        "name": "closed forms, d d~ > H g",
        "qcd": {"nf": 4},
        "process": "d d~ > h g",
        "s": S[:2],
        "t": T[:2],
        "terms": ["|top|^2", "2Re(top HEFT*)"],
        "exact": [],
    },
    {
        "name": "closed forms, d g > H d",
        "qcd": {"nf": 4},
        "process": "d g > h d",
        "s": S[:2],
        "t": T[:2],
        "terms": ["|top|^2", "2Re(top HEFT*)"],
        "exact": [],
    },
    {
        "name": "electroweak, g g > H g",
        "qcd": {"nf": 4},
        "process": "g g > h g",
        "s": S[:3],
        "t": T[:3],
        "terms": ["2Re(W HEFT*)", "2Re(Z HEFT*)", "|EW|^2"],
        "exact": ["2Re(W HEFT*)", "2Re(Z HEFT*)", "|EW|^2"],
    },
    {
        "name": "the notebook's W and Z scan, g g > H g",
        "qcd": {"nf": 4},
        "process": "g g > h g",
        "s": [float(x) for x in SCAN_S],
        "t": [float(x) for x in SCAN_T],
        "terms": ["2Re(W HEFT*)", "2Re(Z HEFT*)", "|HEFT|^2"],
        "exact": ["2Re(W HEFT*)", "2Re(Z HEFT*)", "|HEFT|^2"],
    },
    {
        "name": "two-loop QCD at shipped nodes, g g > H g",
        "qcd": {"nf": 4},
        "process": "g g > h g",
        "s": NODE_S,
        "t": NODE_T,
        "terms": ["2Re(ytqcd top*)", "2Re(qcd2l qcd1l*)"],
        "exact": [],
    },
    {
        "name": "two-loop QCD off the nodes, g g > H g",
        "qcd": {"nf": 4},
        "process": "g g > h g",
        "s": S[1:2],
        "t": T[1:2],
        "terms": ["2Re(ytqcd top*)"],
        "exact": ["2Re(ytqcd top*)"],
        "slow": True,
    },
]

GGH = ["heft_born", "heft_virtual", "ew_heft_born", "ew_heft_virtual"]


def compute() -> dict:
    banks = [str(REPOSITORY / "data" / "cache" / "qcd")]
    calculators: dict[str, pp_hj.Calculator] = {}
    cases = []
    for case in CASES:
        key = json.dumps(case["qcd"], sort_keys=True)
        if key not in calculators:
            calculators[key] = pp_hj.Calculator(qcd=pp_hj.QcdOptions(**case["qcd"]), qcd_banks=banks)
        calculator = calculators[key]
        print(f"{case['name']} ...", file=sys.stderr, flush=True)
        out = calculator.evaluate(s=case["s"], t=case["t"], terms=case["terms"], process=case["process"], detailed=True)
        if not all(failure is None for failure in out["failures"]):
            raise SystemExit(f"{case['name']}: a point failed: {out['failures']}")
        cases.append(
            {
                **case,
                "values": {term: [float(x) for x in out["values"][term]] for term in case["terms"]},
                "errors": {term: [float(x) for x in out["errors"][term]] for term in case["terms"]},
                "hex": {term: [float(x).hex() for x in out["values"][term]] for term in case["terms"]},
            }
        )
    # the electroweak pieces of g g > H exist at the masses of the old electroweak code
    print("g g > H ...", file=sys.stderr, flush=True)
    reference = pp_hj.Calculator(pp_hj.Parameters.electroweak_reference())
    ggh = {piece: float(reference.ggh(piece)) for piece in GGH}
    inputs = {key: value for key, value in pp_hj.Calculator().inputs().items() if isinstance(value, float)}
    status = pp_hj.grids.status()
    if status["kind"] != "none":
        raise SystemExit(f"a grid was found ({status['directory']}): the reference must be made without one")
    return {
        "about": (
            "Values of the native build of pp_hj without a grid (the electroweak bank inside the library and the 44 "
            "shipped QCD nodes), for the tests of the browser build. Written by make_reference.py; do not edit."
        ),
        "made_with": {"pp_hj": pp_hj.__version__, "build": pp_hj.build_info(), "numpy": np.__version__},
        "cases": cases,
        "ggh": {"values": ggh, "exact": True},
        "inputs": {"values": inputs, "exact": True},
    }


def main() -> int:
    if pp_hj.build_info()["platform"] != "native" or pp_hj.build_info()["arithmetic"] != "gmp-mpfr":
        raise SystemExit("the reference is made with the native build (GMP and MPFR)")
    reference = compute()
    text = json.dumps(reference, indent=1) + "\n"
    if "--check" in sys.argv[1:]:
        if not REFERENCE.exists() or REFERENCE.read_text() != text:
            print(f"{REFERENCE} differs from what this build computes", file=sys.stderr)
            return 1
        print(f"{REFERENCE} is what this build computes")
        return 0
    REFERENCE.write_text(text)
    print(f"wrote {REFERENCE}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
