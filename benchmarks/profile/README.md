# Profiling pp_hj (`benchmarks/profile`)

Scripts that measure pp_hj's running time, peak memory and stable digits through its Python module and reduce them to the
numbers of `docs/benchmark.pdf`. Standard library, numpy and the `pp_hj` module; a Symbolica licence is assumed
(`SYMBOLICA_LICENSE` set). The old code's numbers are read from `benchmarks/reference`.

| file | purpose |
| --- | --- |
| `run_all.sh` | every measurement of the report into `results/`; `--smoke` for a quick test |
| `amplitudes.json`, `check_names.py` | the named amplitudes, and their comparison with the running module |
| `measure_amplitudes.py` | time and peak memory of every named amplitude per subprocess (and two-loop QCD point class) |
| `measure.py SUITE` | `ew`, `top`, `heft`, `ggh`: the W and Z pair with either boundary grid (full or shipped) and thread counts |
| `stability.py` | digits against the old code's values and exact arithmetic |
| `stability_qcd.py` | digits of the QCD form factors against the old code's campaign (JSON lines) |
| `worker.py`, `common.py` | the measured child process (fresh, pinned with `taskset`) and helpers |
| `merge_amplitudes.py` | merges `amplitudes.json` files (the two-loop QCD class runs into the main one) |
| `qcd_reference.py` | the old code's two-loop QCD times and the comparison of every QCD form factor, to `docs/benchmark/data/qcd.json` |
| `reduce.py`, `reduce_amplitudes.py` | `results/*.json`, `benchmarks/reference` and `qcd.json` to `docs/benchmark/data/report.json` |
| `kernel_reference.json` | constants of the causes figure, with their sources |
| `test_profile.py` | unit tests (`python3 -m unittest discover -s benchmarks/profile`) |
| `results/` | the measurements of the report |

```sh
(cd crates/pp_hj_py && maturin develop --release)
pp_hj grids fetch --dir /path/to/grid              # the official grid (release grids-v1)
export PP_HJ_FULL_GRID=/path/to/grid               # its planar-full.pphj, nonplanar-full.pphj
export PP_HJ_CACHE_DIR=/path/to/grid               # its QCD banks, qcd/
benchmarks/profile/run_all.sh --smoke              # then without --smoke
docs/benchmark/build.sh                            # reduce and typeset
```

The old code's numbers are read from `benchmarks/reference` and `docs/benchmark/data/qcd.json` (two-loop QCD; written by
`qcd_reference.py --oracle2 DIR` from the old code's validation campaign). `run_all.sh` runs the two-loop QCD point classes off the
grid nodes (`measure_amplitudes.py --groups two --classes CLASS --rounds 1`) and merges them into `amplitudes.json`
(`merge_amplitudes.py`); `--transport NAME` is passed to the calculator as its QCD transport keyword.
Output formats: `pp_hj.amplitudes.v1` (`measure_amplitudes.py`: per entry `amplitude/subprocess[@class]` the points and the runs:
`one_core[*].wall_s` and `cpu_s` per point, `threads[*].wall_s` per point of a batch, `rss_one_point`, `rss_batch`; an entry's
optional `refused` lists points left out of the one-core statistics), `pp_hj.profile.v1`
(`measure.py`) and `pp_hj.stability.v2` (per amplitude and tolerance: `rows` of id, deviation, estimate).
