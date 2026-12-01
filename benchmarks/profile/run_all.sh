#!/usr/bin/env bash
# Every measurement of the report into benchmarks/profile/results/ (a Symbolica licence is assumed: SYMBOLICA_LICENSE set).
#
#   PP_HJ_FULL_GRID=/path/to/full-grid  PP_HJ_QCD_GRID=/path/to/qcd-grid  benchmarks/profile/run_all.sh [--smoke]
#
# PP_HJ_FULL_GRID: the directory with planar-full.pphj and nonplanar-full.pphj (the grid of pp_hj grids fetch). PP_HJ_QCD_GRID:
# the directory with the qcd-*.pphj files (default: the grid's qcd/, $PP_HJ_CACHE_DIR/qcd). --smoke: a few points
# each, into results/smoke-*.json.
set -euo pipefail
cd "$(dirname "$0")/../.."
PP_HJ_FULL_GRID="${PP_HJ_FULL_GRID:-${PP_HJ_CACHE_DIR:?set PP_HJ_CACHE_DIR (the grid of just grids) or PP_HJ_FULL_GRID}}"
SMOKE=()
PREFIX=""
if [ "${1:-}" = "--smoke" ]; then SMOKE=(--smoke); PREFIX="smoke-"; fi
OUT=benchmarks/profile/results
PY="${PYTHON:-python3}"
QCD=()
[ -n "${PP_HJ_QCD_GRID:-}" ] && QCD=(--qcd-banks "$PP_HJ_QCD_GRID")
"$PY" benchmarks/profile/check_names.py "${QCD[@]}"
"$PY" benchmarks/profile/measure_amplitudes.py "${SMOKE[@]}" --ew-banks "$PP_HJ_FULL_GRID" "${QCD[@]}" --out "$OUT/${PREFIX}amplitudes.json"
# two-loop QCD off the grid's nodes: one round per class, merged into amplitudes.json
mkdir -p "$OUT/two"
CLASSES=()
for CLASS in near bulk edge threshold below beyond mass; do
  CLASSES+=("$OUT/two/${PREFIX}$CLASS.json")
  "$PY" benchmarks/profile/measure_amplitudes.py "${SMOKE[@]}" --groups two --classes "$CLASS" --rounds 1 "${QCD[@]}" --out "${CLASSES[-1]}"
done
"$PY" benchmarks/profile/merge_amplitudes.py "$OUT/${PREFIX}amplitudes.json" "$OUT/${PREFIX}amplitudes.json" "${CLASSES[@]}"
"$PY" benchmarks/profile/measure.py "${SMOKE[@]}" --banks "$PP_HJ_FULL_GRID" --out "$OUT/${PREFIX}ew_full.json"
"$PY" benchmarks/profile/measure.py "${SMOKE[@]}" --out "$OUT/${PREFIX}ew_shipped.json"
"$PY" benchmarks/profile/stability.py "${SMOKE[@]}" --ew-bank "$PP_HJ_FULL_GRID" --out "$OUT/${PREFIX}stability.json"
