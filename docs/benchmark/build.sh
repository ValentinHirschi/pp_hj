#!/usr/bin/env bash
# Build docs/benchmark.pdf: reduce the measurements to benchmark/data/report.json, then typeset.
#   docs/benchmark/build.sh            needs python3 and Typst 0.15 (env TYPST) with the font Noto Sans
#   docs/benchmark/build.sh --preview  also writes docs/benchmark/preview/page-*.png
#   docs/benchmark/build.sh --no-reduce  only typesets the committed data/report.json
# Without Nix's Typst on the host: nix shell nixpkgs#typst nixpkgs#noto-fonts -c docs/benchmark/build.sh
# (fontconfig must see Noto Sans; or set TYPST_FONT_PATHS to its directory).
set -euo pipefail
cd "$(dirname "$0")/../.."
TYPST="${TYPST:-}"
if [ -z "$TYPST" ]; then
  for c in "$(command -v typst || true)" /nix/store/*-typst-0.15.1/bin/typst; do
    [ -x "$c" ] && TYPST="$c" && break
  done
fi
[ -n "$TYPST" ] || { echo "Typst 0.15 not found; set TYPST=/path/to/typst" >&2; exit 1; }
if [ "${1:-}" != "--no-reduce" ]; then
  # --stage-split: the EW engine's stage totals (examples/ew_engine_bench.rs json= output, one thread, full grid)
  STAGES="${PP_HJ_EW_STAGES:-benchmarks/profile/results/ew_stage_split.json}"
  ARGS=()
  [ -f "$STAGES" ] && ARGS+=(--stage-split "$STAGES")
  [ -f docs/benchmark/data/qcd_provisional.json ] && ARGS+=(--qcd-provisional docs/benchmark/data/qcd_provisional.json)
  python3 benchmarks/profile/reduce.py "${ARGS[@]}"
fi
"$TYPST" compile --root docs docs/benchmark.typ docs/benchmark.pdf
if [ "${1:-}" = "--preview" ]; then
  mkdir -p docs/benchmark/preview
  "$TYPST" compile --root docs --format png --ppi 110 docs/benchmark.typ docs/benchmark/preview/page-{p}.png
fi
echo "wrote docs/benchmark.pdf"
