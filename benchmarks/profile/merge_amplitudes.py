#!/usr/bin/env python3
"""Merge pp_hj.amplitudes.v1 files (measure_amplitudes.py) into one: later files replace the entries of earlier ones.

    python3 -I benchmarks/profile/merge_amplitudes.py OUT IN [IN ...] [--prefix top2/ --prefix bot2/ ...] [--refused FILE]

--prefix      take only the entries whose key starts with one of these from the inputs after the first
--refused     a pp_hj.repin_perf.v1 summary: its refused points (cells no transport reached when it was measured) are recorded
              as the entry's "refused" ids, which reduce_amplitudes.py leaves out of the one-thread statistics
"""

import argparse
import json


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("out")
    parser.add_argument("inputs", nargs="+")
    parser.add_argument("--prefix", action="append", default=[])
    parser.add_argument("--refused")
    args = parser.parse_args()
    documents = [json.load(open(p)) for p in args.inputs]
    merged = documents[0]
    refused = {}
    if args.refused:
        refused = {k: v["refused_points"] for k, v in json.load(open(args.refused))["amplitude_groups"]["entries"].items()}
    for document in documents[1:]:
        for key, entry in document["entries"].items():
            if not args.prefix or any(key.startswith(p) for p in args.prefix):
                if key in refused:
                    entry["refused"] = refused[key]
                merged["entries"][key] = entry
        merged.setdefault("merged", []).append({"host": document.get("host"), "settings": document.get("settings"),
                                                "entries": sorted(k for k in document["entries"] if not args.prefix or any(k.startswith(p) for p in args.prefix))})
    with open(args.out, "w") as f:
        json.dump(merged, f, indent=None, separators=(",", ":"))
        f.write("\n")
    print("wrote", args.out, len(merged["entries"]), "entries")


if __name__ == "__main__":
    main()
