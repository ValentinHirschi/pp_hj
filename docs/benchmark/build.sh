#!/usr/bin/env bash
# Build docs/benchmark.pdf: reduce the measurements to benchmark/data/report.json, then typeset.
#   docs/benchmark/build.sh              needs python3 and Typst 0.15 (env TYPST) with the font Noto Sans
#   docs/benchmark/build.sh --preview    also writes PNG pages to docs/benchmark/preview/ (or $PREVIEW_DIR)
#   docs/benchmark/build.sh --no-reduce  only typesets the committed data/report.json
# PP_HJ_ORACLE2=DIR: first rewrite data/qcd.json from the old code's validation campaign (benchmarks/profile/qcd_reference.py).
# Without Nix's Typst on the host: nix shell nixpkgs#typst nixpkgs#noto-fonts -c docs/benchmark/build.sh
# (fontconfig must see Noto Sans; or set TYPST_FONT_PATHS to its directory).
set -euo pipefail
cd "$(dirname "$0")/../.."
TYPST="${TYPST:-}"
if [ -z "$TYPST" ]; then
  for c in "$(command -v typst || true)" /nix/store/*-typst-0.15.1-env/bin/typst /nix/store/*-typst-0.15.1/bin/typst; do
    [ -x "$c" ] && TYPST="$c" && break
  done
fi
[ -n "$TYPST" ] || { echo "Typst 0.15 not found; set TYPST=/path/to/typst" >&2; exit 1; }
if [ "${1:-}" != "--no-reduce" ]; then
  [ -n "${PP_HJ_ORACLE2:-}" ] && python3 -I benchmarks/profile/qcd_reference.py --oracle2 "$PP_HJ_ORACLE2"
  python3 benchmarks/profile/reduce.py
fi
"$TYPST" compile --root docs docs/benchmark.typ docs/benchmark.pdf
if [ "${1:-}" = "--preview" ]; then
  DIR="${PREVIEW_DIR:-docs/benchmark/preview}"
  mkdir -p "$DIR"
  "$TYPST" compile --root docs --format png --ppi 110 docs/benchmark.typ "$DIR/page-{p}.png"
fi
echo "wrote docs/benchmark.pdf"
