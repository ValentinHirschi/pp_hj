# Sources of the numbers in `docs/benchmark.pdf`

The PDF is typeset by `docs/benchmark.typ` from `docs/benchmark/data/`:

| file | content | source |
| --- | --- | --- |
| `data/report.json` | every number of the overview, time, memory and stability tables, the stage split and the factors | `benchmarks/profile/reduce.py` (below) |
| `data/validation.json` | honesty of the error estimates, the full-table result | listed under "Validation" |
| `data/qcd_provisional.json` | the QCD rows: **provisional** (see "QCD") | listed under "QCD" |
| `data/meta.json` | host and version block | written by hand |

Build: `docs/benchmark/build.sh` (one command: reduce, typeset).

## Measured with the Python module

`benchmarks/profile/run_all.sh` (`measure.py`, `stability.py`, `worker.py`), run on 2026-11-30 on the host of the report
(AMD EPYC 9754, 384 logical CPUs, shared; load average 190-240), pp_hj 0.1.0, commit `8c373a8`. Every configuration is a
fresh process pinned to idle cores; runs are interleaved; results in `benchmarks/profile/results/`. The point sets are
`benchmarks/points` (`mc200`: 200 points drawn from the old Monte Carlo table in strata; `scan`: a regular grid).

* One core: median over the rounds of the wall time of each point (one point per call; HEFT and the top loop evaluate a
  point 20,000 and 1,000 times per call so that the Python call costs nothing).
* 16 threads: wall time per point of one batch of all points.
* RAM: `ru_maxrss` of fresh processes, one point each (one core), and of one batch (16 threads).
* Stable digits of EW (W, Z) and the top loop: against the old code's printed numbers in `benchmarks/reference` (`mc200`
  and `scan`, 300 points), the electroweak amplitudes evaluated at the old code's mass ratios (the Higgs mass that gives
  mH^2/mW^2 = 13074/5399 and mH^2/mZ^2 = 14631/7775 exactly), in the helicity-summed Gram norm (the norm of pp_hj's own error
  estimates; evaluated in exact rational arithmetic, since the Gram matrix is nearly singular next to the collinear
  limits). HEFT: |HEFT|^2 against exact rational arithmetic, normalised at
  the first point (a test of the relative accuracy over the points; the absolute normalisation is covered by the
  repository's check-point tests). The comparison evaluates pp_hj at the
  doubles nearest to the old code's decimal strings (u from those doubles, so that s + t + u = mH^2 exactly); next to the collinear
  limits one unit in the last place of s or t moves the amplitude by up to 1e-10. The worst EW points and an open
  difference at a few collinear points are described in the report; the script and its results are in `benchmarks/profile`.
* "Old code, run to run": repetitions and modes of the old runs give identical printed digits (`benchmarks/reference`).

## The old code

Times and memory of the old code: `benchmarks/reference/{mc200,scan}.json` (`benchmarks/old_code/REFERENCE.md`; runs and
commands: `benchmarks/old_code/RUNS.md`): one persistent Mathematica kernel per point (the old code's normal mode) for the
times, the peak memory of fresh kernels per point (system-call mode). The stage split: `benchmarks/reference/old_profile.json`
(`benchmarks/old_code/PROFILE.md`).

## The EW stage split

`benchmarks/profile/results/ew_stage_split.json`: `cargo run --release -p pp_hj --example ew_engine_bench -- rows=random:400:21
threads=1 tolerance=1e-6` (full grid; the example's stage times summed over W and Z; build of the reviewed RustFlow kernel).

## Factors of the speed-up

Measured factors (grid, threads, whole-evaluation ratios, persistent kernel) come from the results above and from
`old_profile.json`; `benchmarks/profile/kernel_reference.json` holds the remaining constants with their sources (RustFlow's
`docs/gg-hg-transport-benchmark.md`, the QCD transport benchmarks of RustFlow's `AlgebraicKernel`, the old code's transports).

## QCD (provisional)

`data/qcd_provisional.json` (one-off conversion, not a repository script):

* pp_hj: RustFlow's single-pass transport kernel behind pp_hj's `MasterTransport` trait, 32 points (16 phase-space points and
  their crossings), 7 subprocesses, 8 pieces, 8 threads on the host above (`$PP_HJ_WORKSPACE/SCRATCHPAD/work/qcd/u1/adapter/runs/
  campaign_kernel_fast_fix.jsonl`): core-seconds per point of all pieces and subprocesses (transports and form factors).
* Old code: the first old-code campaign (16 points, top and top+bottom modes, all orientations; host heavily loaded,
  `$PP_HJ_WORKSPACE/SCRATCHPAD/work/qcd/oracle/campaign1_summary.json`).
* Digits: pp_hj's form factors against the old worker's (21,600 two-loop and 8,640 one-loop comparisons; the old code's qqhg3
  files are excluded, `corrected` values used). The deviation is relative to the form factor's scale; the old code's
  own rounding (about 1e-14) limits the comparison.

## Validation

* EW error calibration: 1,200 evaluations (300 rows of the old Monte Carlo table, W and Z, two tolerances) against 24-, 22-
  or 20-digit references: `cargo test --release -p pp_hj --test ew_calibration -- --ignored`.
* Top loop: 29,175 points of the old Monte Carlo table against 512-bit MPFR at tolerance 1e-10 (true error median 3.4e-14, largest
  2.8e-12; largest ratio of true to reported error 0.045), a measurement of the top loop's development, whose log is outside the
  repository; `cargo test --release -p pp_hj --test matrix_element_top_loop` checks multi-precision references at hard points.
* Old Monte Carlo table (29,175 points): `cargo test --release -p pp_hj --test ew_table -- --ignored` (full grid, the
  old code's point convention): median deviation 1.78e-15, 99 % 1.79e-12, largest 1.80e-8; one row refused, none above 1e-5.
* QCD transports: RustFlow's error-estimate tests (126 two-loop transports against 316-bit references; largest ratio of true
  to reported error 0.023 in double-double and 0.048 at 188 bits).
