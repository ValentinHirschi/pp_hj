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
| `reduce.py`, `reduce_amplitudes.py` | `results/*.json` and `benchmarks/reference` to `docs/benchmark/data/report.json` |
| `kernel_reference.json` | constants of the causes figure, with their sources |
| `test_profile.py` | unit tests (`python3 -m unittest discover -s benchmarks/profile`) |
| `results/` | the measurements of the report |

```sh
(cd crates/pp_hj_py && maturin develop --release)
export PP_HJ_FULL_GRID=/path/to/full-grid          # planar-full.pphj, nonplanar-full.pphj (release grid-v1)
export PP_HJ_CACHE_DIR=/path/with/4GB              # QCD grid: pp_hj_cache qcd fetch
benchmarks/profile/run_all.sh --smoke              # then without --smoke
python3 benchmarks/profile/measure_amplitudes.py --groups two --classes node,bulk,edge,below,beyond,threshold,mass \
    --transport NAME --out two.json                # two-loop QCD, with a transport route
docs/benchmark/build.sh                            # reduce and typeset
```

`--transport NAME` is passed to the calculator as its QCD transport keyword; a name that the module does not know is an error.
Output formats: `pp_hj.amplitudes.v1` (`measure_amplitudes.py`: per entry `amplitude/subprocess[@class]` the points and the runs:
`one_core[*].wall_s` per point, `threads[*].wall_s` per point of a batch, `rss_one_point`, `rss_batch`), `pp_hj.profile.v1`
(`measure.py`) and `pp_hj.stability.v1`.
