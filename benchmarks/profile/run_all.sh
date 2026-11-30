#!/usr/bin/env bash
# Measure every suite of the report with the pp_hj Python module (the EW, HEFT, top-loop, g g > H and QCD suites)
# into benchmarks/profile/results/, then reduce them to docs/benchmark/data/report.json.
#
#   PP_HJ_FULL_GRID=/path/to/full-grid  benchmarks/profile/run_all.sh [--smoke]
#
# PP_HJ_FULL_GRID names the directory with planar-full.pphj and nonplanar-full.pphj (release grid-v1 of the
# repository; README, "Caches"); without it the electroweak suites use the bank that ships with the module only.
# --smoke runs a few points each in a minute or two, into results/smoke-*.json, to test the installation.
# The QCD suites need the boundary grid (pp_hj_cache qcd fetch, 3.5 GB) and are started by hand with measure.py
# qcd2l (transports off the grid take minutes per point with the general route).
set -euo pipefail
cd "$(dirname "$0")/../.."
SMOKE=()
PREFIX=""
if [ "${1:-}" = "--smoke" ]; then SMOKE=(--smoke); PREFIX="smoke-"; fi
OUT=benchmarks/profile/results
PY="${PYTHON:-python3}"
FULL=()
[ -n "${PP_HJ_FULL_GRID:-}" ] && FULL=(--banks "$PP_HJ_FULL_GRID")
"$PY" benchmarks/profile/measure.py heft --threads 1,16 --rounds 3 "${SMOKE[@]}" --rss-points 12 --out "$OUT/${PREFIX}heft.json"
"$PY" benchmarks/profile/measure.py top --threads 1,16 --rounds 3 "${SMOKE[@]}" --rss-points 12 --rss-batches 2 --out "$OUT/${PREFIX}top.json"
"$PY" benchmarks/profile/measure.py ggh --threads 1 --rounds 3 "${SMOKE[@]}" --rss-points 3 --out "$OUT/${PREFIX}ggh.json"
"$PY" benchmarks/profile/measure.py ew --threads 1,16 --rounds 3 "${SMOKE[@]}" --rss-points 30 --rss-batches 4 --out "$OUT/${PREFIX}ew_shipped.json"
if [ ${#FULL[@]} -gt 0 ]; then
  "$PY" benchmarks/profile/measure.py ew --threads 1,16 --rounds 3 "${SMOKE[@]}" --rss-points 30 --rss-batches 4 "${FULL[@]}" --out "$OUT/${PREFIX}ew_full.json"
  "$PY" benchmarks/profile/stability.py "${SMOKE[@]}" --ew-bank "$PP_HJ_FULL_GRID" --out "$OUT/${PREFIX}stability.json"
else
  "$PY" benchmarks/profile/stability.py "${SMOKE[@]}" --out "$OUT/${PREFIX}stability.json"
fi
