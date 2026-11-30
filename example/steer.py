#!/usr/bin/env python3
"""Steer a pp_hj calculation: every two-loop matrix element of p p -> H j and g g -> H.

    python example/steer.py            # the tour: grid nodes, off-grid points, a scan
    python example/steer.py --smoke    # grid nodes only (a quick check, e.g. in CI)

A live monitor runs on standard error when it is a terminal, and Ctrl-C stops the
calculation cleanly at any time. The two-loop QCD pieces read their master integrals
from the QCD grid: in a source checkout the shipped subset serves its nodes (used here);
points off the nodes need the full grid: the archive of the pre-filled grids (1.64 GB,
example/README.md),

    curl -fL -C - -O https://github.com/ValentinHirschi/pp_hj/releases/download/grids-v1/pp_hj-grids-v1.tar.zst
    tar -I zstd -xf pp_hj-grids-v1.tar.zst -C /a/directory/with/4.3GB/free
    export PP_HJ_CACHE_DIR=/a/directory/with/4.3GB/free/pp_hj-grids-v1

or the QCD grid alone (3.5 GB):

    cargo build --release -p pp_hj --bins
    export PP_HJ_CACHE_DIR=/a/directory/with/4GB/free
    ./target/release/pp_hj_cache qcd fetch

Without it the off-grid part is skipped with a note.
"""

import argparse
import os
import sys
import time
from pathlib import Path

import numpy as np

import pp_hj

MH = 125.0

# The two-loop QCD pieces, each against the one-loop amplitude of its Yukawa coupling
# (named amplitudes: pp_hj.amplitudes(); "qcd2l" is the sum of the six, "qcd1l" top + bottom).
TWO_LOOP_QCD = [
    "2Re(ytqcd top*)",
    "2Re(ytmt top*)",
    "2Re(ytmb top*)",
    "2Re(ybqcd bottom*)",
    "2Re(ybmb bottom*)",
    "2Re(ybmt bottom*)",
    "2Re(qcd2l qcd1l*)",
]
# q is any light quark (u, d, s, c, b give the same amplitudes)
CHANNELS = ["g g > h g", "q q~ > h g", "q g > h q"]


def invariants(points):
    """(s, t) in GeV^2 from (sqrt(s) in GeV, z = -t/(s - MH^2))."""
    s = np.array([root**2 for root, _ in points])
    t = np.array([-z * (root**2 - MH**2) for root, z in points])
    return s, t


# Two nodes of the QCD grid that the shipped subset holds, and two points between nodes.
NODES = [(999.0, 403 / 1400), (2001.0, 667 / 1400)]
OFF_GRID = [(750.0, 0.37), (1230.0, 0.62)]


def full_grid() -> bool:
    """Whether the full QCD grid is installed in $PP_HJ_CACHE_DIR/qcd (its two-loop banks
    are 1.6-1.7 GB each; the shipped subset's are small)."""
    root = os.environ.get("PP_HJ_CACHE_DIR")
    banks = [Path(root or ".") / "qcd" / f"qcd-2l-{mass}.pphj" for mass in ("top", "bottom")]
    return bool(root) and all(bank.exists() and bank.stat().st_size > 10**9 for bank in banks)


def section(title):
    print(f"\n== {title} " + "=" * max(3, 76 - len(title)), flush=True)


def main(smoke: bool) -> None:
    # A calculator at pp_hj's defaults (MH = 125, MT = 125 sqrt(23/12), MB = 4.2: the QCD
    # grid's masses), four light flavours (the bottom quark is the massive loop), a
    # precision target of 1e-6 on every quantity, 8 threads and a live monitor.
    # Ctrl-C stops a call within about a second; the calculator stays usable afterwards.
    calc = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4), precision_target=1e-6, threads=8, progress=True)
    section("inputs")
    print(calc.inputs().to_text())

    section("two-loop QCD at two grid nodes, the plugin's output (orders:0,0)")
    s, t = invariants(NODES)
    for process in CHANNELS:
        print(calc.evaluate(s=s, t=t, terms=TWO_LOOP_QCD, process=process, detailed=True).to_text())

    section("output modes at a node: Laurent coefficients and the IR-subtracted remainder")
    # The output mode is an option of the calculator (QcdOptions.output).
    for output in ("laurent:-2", "laurent:-1", "laurent:0", "remainder"):
        mode = pp_hj.Calculator(qcd=pp_hj.QcdOptions(nf=4, output=output), threads=8)
        value = mode.evaluate(s=s[:1], t=t[:1], terms="2Re(ytqcd top*)")["2Re(ytqcd top*)"][0]
        print(f"  {output:<11} 2Re(ytqcd top*) = {value: .10e}")
    # The poles of the two-loop pieces against Catani's prediction (they cancel in the remainder).
    for piece in ("ytqcd", "ybqcd"):
        check = calc.qcd_pole_check(piece, s=s[:1], t=t[:1])
        print(f"  {piece}: poles eps^-2, eps^-1 equal Catani's to {check['relative'][0][0]:.1e}, {check['relative'][0][1]:.1e}")

    section("per helicity and summed (q q~ > h g, the helicities of p1, p2, p4)")
    summed = calc.evaluate(s=s[:1], t=t[:1], terms="|top|^2", process="q q~ > h g")["|top|^2"][0]
    parts = [calc.evaluate(s=s[:1], t=t[:1], terms="|top|^2", process="q q~ > h g", helicity=h)["|top|^2"][0] for h in range(8)]
    print(f"  |top|^2 summed {summed:.12e}; the eight helicities add up to {sum(parts):.12e}")

    section("two-loop mixed QCD-electroweak, g g > h g (W and Z)")
    print(calc.evaluate(s=s, t=t, terms=["2Re(W HEFT*)", "2Re(Z HEFT*)", "|EW|^2"], detailed=True).to_text())

    section("g g > H: HEFT and the electroweak pieces (electroweak reference masses, MH = 125.09 GeV)")
    ew_ref = pp_hj.Calculator(pp_hj.Parameters.electroweak_reference())
    for piece in ("heft_born", "heft_virtual", "ew_heft_born", "ew_heft_virtual"):
        print(f"  {piece:<16} {ew_ref.ggh(piece): .10e} GeV^2")

    if smoke:
        return
    if not full_grid():
        section("off-grid points: skipped")
        print(
            "  The full QCD grid is not installed (the shipped subset holds 44 nodes, from which other\n"
            "  points take minutes). Unpack the pre-filled grids, pp_hj-grids-v1.tar.zst (see\n"
            "  example/README.md), and point PP_HJ_CACHE_DIR at them, or fetch the QCD grid alone with\n"
            "      export PP_HJ_CACHE_DIR=/a/directory/with/4GB/free; ./target/release/pp_hj_cache qcd fetch\n"
            "  and run this script again."
        )
        return

    section("two-loop QCD between the nodes (transported master integrals)")
    s, t = invariants(OFF_GRID)
    for process in CHANNELS:
        print(calc.evaluate(s=s, t=t, terms=TWO_LOOP_QCD, process=process, detailed=True).to_text())

    section("a scan in sqrt(s) at z = 0.37, g g > h g (orders:0,0, mu_r = MH): two loops / one loop (relative error)")
    scan = [(root, 0.37) for root in np.geomspace(300.0, 3000.0, 8)]
    s, t = invariants(scan)
    terms = ["2Re(qcd2lt top*)", "|top|^2", "2Re(qcd2lb bottom*)", "|bottom|^2"]
    out = calc.evaluate(s=s, t=t, terms=terms, detailed=True)
    values, errors = out["values"], out["relative_errors"]
    for i, (root, _) in enumerate(scan):
        top = values["2Re(qcd2lt top*)"][i] / values["|top|^2"][i]
        bottom = values["2Re(qcd2lb bottom*)"][i] / values["|bottom|^2"][i]
        print(
            f"  sqrt(s) = {root:7.1f} GeV   top {top: .8f} ({errors['2Re(qcd2lt top*)'][i]:.0e})"
            f"   bottom {bottom: .8f} ({errors['2Re(qcd2lb bottom*)'][i]:.0e})"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--smoke", action="store_true", help="grid nodes only (a quick check)")
    arguments = parser.parse_args()
    start = time.monotonic()
    try:
        main(arguments.smoke)
    except KeyboardInterrupt:
        print(f"\nstopped cleanly after {time.monotonic() - start:.1f} s (Ctrl-C)", file=sys.stderr)
        sys.exit(130)
    except pp_hj.MissingBankError as error:
        print(f"\nThe QCD grid is not available: {error}", file=sys.stderr)
        sys.exit(2)
    print(f"\ndone in {time.monotonic() - start:.1f} s")
