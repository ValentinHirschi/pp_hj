# Benchmark document (`docs/benchmark.pdf`)

`docs/benchmark.typ` is the Typst source of `docs/benchmark.pdf`. It contains no measured number:
every number is read with `json(...)` from `data/numbers.json`, and the figures are the committed
`figures/*.svg`. `SOURCES.md` lists the origin of every printed number.

| path | content |
| --- | --- |
| `data/numbers.json` | all numbers of the document, with the absolute paths of the raw sources (`provenance`) and the few numbers copied from reports (`transcribed`, with file and line) |
| `data/*.csv` | reduced tables: deviation and CPU histograms, the 200 paired points, strata, softness bins |
| `scripts/reduce.py` | raw logs and TSVs (outside the repository) -> `data/` (standard library only) |
| `scripts/plot.py` | `data/` -> `figures/*.svg` (matplotlib, numpy) |
| `figures/*.svg` | the four figures |

## Rebuild

The PDF builds from the repository alone (data and figures are committed):

```
nix shell nixpkgs#typst -c typst compile --ignore-system-fonts docs/benchmark.typ docs/benchmark.pdf
```

Only the fonts embedded in Typst are used (Libertinus Serif, New Computer Modern Math, DejaVu Sans Mono),
so the output does not depend on the host's fonts.

To regenerate the data and figures from the raw sources (on the host that holds them):

```
python3 docs/benchmark/scripts/reduce.py
env -u LD_LIBRARY_PATH nix shell --impure --expr \
  'let p = (builtins.getFlake "nixpkgs").legacyPackages.x86_64-linux;
   in p.python3.withPackages (ps: [ ps.matplotlib ps.numpy ])' \
  -c python3 docs/benchmark/scripts/plot.py
```

(`env -u LD_LIBRARY_PATH` avoids a glibc mismatch with libraries exported by the login environment.)
Render pages for a visual check with
`env -u LD_LIBRARY_PATH nix shell nixpkgs#poppler-utils -c pdftoppm -r 70 -png docs/benchmark.pdf /tmp/page`.

## Final campaign

The document is provisional (development branches as of 2026-11-28). The final campaign replaces the
raw sources: point `SRC` in `scripts/reduce.py` at the new runs (keeping the output keys), rerun the two
scripts and recompile. Text that names a specific row, run or commit should be re-read afterwards, and
`SOURCES.md` updated with the new files and lines.
