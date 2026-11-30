# Benchmark report (`docs/benchmark.pdf`)

`docs/benchmark.typ` is the source of `docs/benchmark.pdf`, a short report of pp_hj's running time, peak memory and stable
digits against the old Mathematica code. Its numbers come from the JSON files of `data/`; the sources of every number are
listed in [SOURCES.md](SOURCES.md). The style and the inline graphics are in `lib/`.

| path | content |
| --- | --- |
| `data/report.json` | the numbers of the report, written by `benchmarks/profile/reduce.py` |
| `data/validation.json` | honesty of the error estimates and the old table's comparison (constants with sources, two-loop QCD memory ranges) |
| `data/qcd_provisional.json` | the QCD rows (provisional) |
| `data/meta.json` | host and version block |
| `lib/` | `base.typ` (colours, number formats), `graphics.typ` (inline charts), `layout.typ` (headings) |
| `build.sh` | reduce and typeset (`--no-reduce`: only typeset, `--preview`: PNG pages) |

## Rebuild

```sh
docs/benchmark/build.sh              # needs python3, Typst 0.15 (TYPST=...) and the font Noto Sans
```

`nix shell nixpkgs#typst nixpkgs#noto-fonts -c docs/benchmark/build.sh` provides both. The measurements that the numbers come
from (`benchmarks/profile`) are repeated with `benchmarks/profile/run_all.sh`.
