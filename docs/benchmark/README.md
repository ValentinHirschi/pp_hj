# Benchmark document (`docs/benchmark.pdf`)

`docs/benchmark.typ` is the Typst source of `docs/benchmark.pdf`. The numbers in its tables and
figures, and most numbers in its text, are read with `json(...)` from `data/numbers.json`, and the
figures are the committed `figures/*.svg`. The prose also names specific rows, runs, counts and sample
sizes by hand (for example "rank 1 is row 6634", "at nine of them", "a cache of the 7 s projection
build"); these must be re-read when the data change. `SOURCES.md` lists the origin of every printed number.

| path | content |
| --- | --- |
| `data/numbers.json` | all numbers of the document, with the locations of the raw sources (`provenance`: repository-relative, or relative to `$PP_HJ_WORKSPACE`), the runs and the code each was built from (`runs`), and the few numbers copied from reports (`transcribed`, with file and line); memory in MiB (keys `*_mib`, `*_gib`) |
| `data/*.csv` | reduced tables: deviation and CPU histograms, the 200 paired points, strata, softness bins |
| `scripts/reduce.py` | raw logs and TSVs (outside the repository, under `$PP_HJ_WORKSPACE/SCRATCHPAD`) -> `data/` (standard library only) |
| `scripts/plot.py` | `data/` -> `figures/*.svg` (matplotlib, numpy) |
| `figures/*.svg` | the four figures |

## Rebuild

The PDF builds from the repository alone (data and figures are committed):

```
nix shell nixpkgs#typst -c typst compile --ignore-system-fonts docs/benchmark.typ docs/benchmark.pdf
```

Only the fonts embedded in Typst are used (Libertinus Serif, New Computer Modern Math, DejaVu Sans Mono),
so the output does not depend on the host's fonts.

To regenerate the data and figures from the raw sources (on the host that holds them; `PP_HJ_WORKSPACE` is the
directory that holds the checkout next to `SCRATCHPAD`, default the parent directory of the checkout):

```
PP_HJ_WORKSPACE=<workspace> python3 docs/benchmark/scripts/reduce.py
env -u LD_LIBRARY_PATH nix shell --impure --expr \
  'let p = (builtins.getFlake "nixpkgs").legacyPackages.x86_64-linux;
   in p.python3.withPackages (ps: [ ps.matplotlib ps.numpy ])' \
  -c python3 docs/benchmark/scripts/plot.py
```

(`env -u LD_LIBRARY_PATH` avoids a glibc mismatch with libraries exported by the login environment.)
Render pages for a visual check with
`env -u LD_LIBRARY_PATH nix shell nixpkgs#poppler-utils -c pdftoppm -r 70 -png docs/benchmark.pdf <dir>/page`, and check
the text with `pdftotext` (in Typst markup a `;` right after an embedded expression ends it and is dropped: write `#expr\;`).

## Final campaign

The document is provisional (development branches as of 2026-11-28). The final campaign replaces the
raw sources: point `SRC` in `scripts/reduce.py` at the new runs (keeping the output keys), record the build of
each run in `RUNS` (same file; every run should then be built from one recorded commit), rerun the two scripts
and recompile. Text that names a specific row, run or commit should be re-read afterwards, and `SOURCES.md`
updated with the new files and lines.
