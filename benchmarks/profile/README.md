# Profiling pp_hj (`benchmarks/profile`)

Scripts that measure pp_hj's running time, peak memory and stable digits through its Python module, and reduce them to the
numbers of `docs/benchmark.pdf`. Standard library and numpy only, plus the `pp_hj` module (`maturin develop --release` in
`crates/pp_hj_py`). The old code's numbers are read from `benchmarks/reference`.

| file | purpose |
| --- | --- |
| `run_all.sh` | every suite of the report into `results/`, with `--smoke` (a few points, two minutes) |
| `measure.py SUITE` | one suite: `heft`, `top`, `ew`, `ggh`, `qcd1l`, `qcd2l`; times on one core and several threads, peak memory of fresh processes |
| `stability.py` | stable digits against the old code's values and exact arithmetic, and the ratio true / reported error |
| `stability_qcd.py` | stable digits of the QCD form factors against the old code's campaign (one JSON line per point, mode and process) |
| `test_profile.py` | unit tests of the helpers (`python3 -m unittest discover -s benchmarks/profile`) |
| `worker.py`, `common.py` | the measured child process (fresh, pinned with `taskset`) and helpers |
| `reduce.py` | `results/*.json` and `benchmarks/reference` to `docs/benchmark/data/report.json` |
| `kernel_reference.json` | constants of the speed-up section from dependency benchmarks |
| `results/` | the measurements of the report (smoke results are not committed) |

## Run

```sh
python3 -m venv .venv && . .venv/bin/activate
pip install maturin numpy && (cd crates/pp_hj_py && maturin develop --release)
export SYMBOLICA_LICENSE=...                      # several threads
export PP_HJ_FULL_GRID=/path/to/full-grid         # planar-full.pphj, nonplanar-full.pphj (release grid-v1)
export PP_HJ_CACHE_DIR=/path/with/4GB             # QCD: pp_hj_cache qcd fetch
benchmarks/profile/run_all.sh --smoke             # test; then without --smoke
python3 benchmarks/profile/measure.py qcd2l --classes node,near,bulk --transport default --threads 1,16 \
    --rss-points 4 --out benchmarks/profile/results/qcd2l.json
docs/benchmark/build.sh                           # reduce and typeset
```

The QCD stability needs the old code's reference values (the old campaign's `campaign2.jsonl`, with its
per-point `campaign2_timing.jsonl` for the old times, `reduce.py --old-qcd DIR`); see `benchmarks/old_code/README.md`.

```sh
python3 benchmarks/profile/stability_qcd.py --reference campaign2.jsonl --classes bulk --transport default     --out benchmarks/profile/results/stability_qcd.json
```

`measure.py` options: `--threads`, `--rounds` (interleaved repetitions), `--points` (limit per class), `--classes`,
`--transport` (passed to the calculator as its QCD transport keyword; unknown names are an error), `--banks`,
`--transport-charts`, `--transport-seconds`, `--rss-points`, `--rss-batches`, `--smoke`, `--no-pin`.

## Output format

`results/SUITE.json` (schema `pp_hj.profile.v1`): `host`, `settings`, `points` (id, s, t, u, alpha_s, class), `time` (per
thread count, a list of runs: `wall_s` per point and repetition, `cpu_s`, `startup_s`, `peak_rss_bytes`, `ids`) and `rss`
(one-point and batch processes). `stability.json` (schema `pp_hj.stability.v1`): per contribution, `rows` with the point id, the
relative deviation from the reference, pp_hj's own estimate and whether the old code's numbers were identical in its
repetitions. The QCD values are provisional until the boundary-grid transport is final: see `docs/benchmark/SOURCES.md`.
