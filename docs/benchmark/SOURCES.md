# Sources of the numbers in `docs/benchmark.pdf`

`docs/benchmark.typ` reads `docs/benchmark/data/`: `report.json` (written by `benchmarks/profile/reduce.py`),
`validation.json`, `meta.json` (by hand). Build: `docs/benchmark/build.sh`.

| page | numbers | source |
| --- | --- | --- |
| speed-up, running time | pp_hj, every amplitude and subprocess but the one-loop ones (not compared: pp_hj has closed forms there, the old code transports numerically) | `benchmarks/profile/results/amplitudes.json` (`measure_amplitudes.py`) |
| | old code: `w`, `z` | `benchmarks/reference/{mc200,scan}.json` (one persistent Mathematica kernel; `benchmarks/old_code`) |
| | old code: two-loop QCD; pp_hj between the nodes and at the collinear edge | `data/qcd_provisional.json`, see below |
| peak memory | pp_hj | `results/amplitudes.json` (fresh processes, one point; 16 threads, one batch) |
| | old code (W, Z, two-loop QCD) | `benchmarks/reference` (system-call mode, one process per point); kernel kept for 50 points: `benchmarks/old_code/SUMMARY.md` (run `mc200_per`, W and Z); two-loop QCD: the ranges of `validation.json` (`qcd_memory`) |
| stable digits, true over reported error (old code) | `heft`, `top`, `w`, `z` | `results/stability.json` (`stability.py`), see below |
| | `bottom` and the two-loop QCD amplitudes | `data/qcd_provisional.json` |
| true over reported error | the rows against 20 to 24 digits, 512-bit and 316-bit references: `data/validation.json` | see below |
| causes | times: the medians of page 3; shares of the old code | `benchmarks/reference/old_profile.json` (`benchmarks/old_code/PROFILE.md`) |
| | shares, pp_hj (W and Z together) | `results/ew_stage_split.json` (`examples/ew_engine_bench.rs`, `rows=random:400:21 threads=1`, full grid, an earlier build of the same engine) |
| | gains | `reduce.py` (`factors`) and `benchmarks/profile/kernel_reference.json` (constants with their sources) |
| named amplitudes | names, subprocesses, powers of eps | `benchmarks/profile/amplitudes.json`, compared with the running module by `check_names.py` |

Measured on 2026-11-30 on the host of the report (AMD EPYC 9754, shared, load 190-280 of 384), pp_hj 0.1.0 at `8c373a8`, with
a Symbolica licence. Every configuration is a fresh process pinned to idle cores, three interleaved rounds; per-point times are
medians over the rounds. A cheap point is evaluated many times per call, so that the Python call costs nothing.

Point sets (`benchmarks/points`): `mc200` and `scan` (300 points: `heft` and `top` of g g > H g, `w`, `z`; regions: soft = the
threshold strata, collinear = the collinear stratum or |t|, |u| below 1e-3 (s - mH^2)), 300 random points for the other one-loop
amplitudes, `qcd_classes` (246 QCD points by class) for the two-loop QCD ones.

## Two-loop QCD (provisional)

`data/qcd_provisional.json`, a one-off conversion of two campaigns at the same 16 points (4 grid nodes; 10 between the nodes; 2 at
the collinear edge):

* pp_hj between the nodes and at the edge: RustFlow's single-pass transport kernel behind pp_hj's `MasterTransport`, at 16 + 4
  digits (`$PP_HJ_WORKSPACE/SCRATCHPAD/work/qcd/u1/adapter/runs/campaign_kernel_fast_fix.jsonl`). The time of a row is the transports
  of the master integrals that its amplitudes need plus their form factors. Memory: 0.9 GB for the whole campaign on 8 threads.
* old code: `$PP_HJ_WORKSPACE/SCRATCHPAD/work/qcd/oracle/campaign1_summary.json` (loaded host). The time of a row is the transports
  that its amplitudes need (`ytqcd + ytmt`: one- and two-loop top; `ybqcd + ybmb`: bottom; `ytmb + ybmt`: one-loop and the
  product family) plus one evaluation of the old form-factor plug-in, which computes all pieces of a mass mode at once.
* digits: 30,240 form factors of both codes at the same points, relative to the form factor's scale.

The final data replace it without changes to the report: `measure_amplitudes.py --groups two --classes ... --transport ...` on the
pp_hj side and `reduce.py --old-qcd DIR` (`campaign2.jsonl`) on the old-code side.

In the two-loop QCD rows the subprocesses q qbar > H g and q g > H q are pooled (the points of both).

## Stable digits against the old code: the evaluated point

The old electroweak script does not evaluate the requested point: `expew.wls` replaces s/mV^2 and t/mV^2 by rationals within an
absolute 1e-16, which moves a small t by up to 4.7e-11 of itself (26 of the 600 W and Z values by more than 1e-12). At the
requested point pp_hj and the old code therefore differ by the same amount, at any pp_hj tolerance; e.g. 8.7e-12 (W, mc200-25448),
1.9e-11 (W) and 4.7e-11 (Z) at mc200-17856. The transports in `benchmarks/reference` record the end points that the old code
used (`W/Z.persistent.transports[].end`): `stability.py` evaluates pp_hj there (the Higgs mass of the old grid's ratio). All 600 values
agree: W median 7.5e-16, largest 1.1e-8 (default tolerance, 2.5e-6 on the amplitude) and 5.9e-14 (tolerance 1e-13); Z 2.0e-16, 2.0e-8
and 1.0e-13; each within pp_hj's estimate + 1e-15 (the rounding of the printed binary64 numbers), the largest ratio 0.98 / 0.53 at the
default tolerance, and 1.1 for a single Z value at the tight one (1.2e-15 against an estimate of 2.8e-17: the rounding itself).
The old top script squares the binary64 mH: pp_hj is run with the exact binary64 value and u = mH^2 - s - t.
`ratio_above_rounding` of `report.json` restricts the ratio to the deviations above 1e-14 (the rows "old code" of the figure: W 28,
Z 25, `top` 261 values).

## True over reported error

* W and Z: 1,200 evaluations against 24-, 22- or 20-digit references, `cargo test --release -p pp_hj --test ew_calibration -- --ignored`.
* `top`: 29,175 points of the old Monte Carlo table against 512-bit arithmetic, a measurement of the top loop's development
  (log outside the repository); the ratio is that of the binary64 points.
* two-loop QCD transports: 126 transports against 316-bit ones (RustFlow's error-estimate tests).
