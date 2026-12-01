# Benchmark report (`docs/benchmark.pdf`)

`docs/benchmark.typ` is the source of `docs/benchmark.pdf`, a short report of pp_hj's running time, peak memory and stable
digits against the old Mathematica code. Its numbers come from the JSON files of `data/`; the sources of every number are
listed in [SOURCES.md](SOURCES.md). The style and the inline graphics are in `lib/`.

| path | content |
| --- | --- |
| `data/report.json` | the numbers of the report, written by `benchmarks/profile/reduce.py` |
| `data/qcd.json` | the old code's two-loop QCD times and memory, and the comparison of every QCD form factor with it, written by `benchmarks/profile/qcd_reference.py` |
| `data/validation.json` | honesty of the error estimates (constants with their sources) |
| `data/meta.json` | host, dates, commits and host load of the measurements |
| `lib/` | `base.typ` (colours, number formats), `graphics.typ` (inline charts), `layout.typ` (headings), `graphs.typ` and `feynman.typ` (graph drawings) |
| `build.sh` | reduce and typeset (`--no-reduce`: only typeset, `--preview`: PNG pages) |

## Rebuild

```sh
docs/benchmark/build.sh              # needs python3, Typst 0.15 (TYPST=...) and the font Noto Sans
```

`nix shell nixpkgs#typst nixpkgs#noto-fonts -c docs/benchmark/build.sh` provides both. The measurements that the numbers come
from (`benchmarks/profile`) are repeated with `benchmarks/profile/run_all.sh`; `PP_HJ_ORACLE2=DIR docs/benchmark/build.sh`
also rewrites `data/qcd.json` from the old code's validation campaign.
