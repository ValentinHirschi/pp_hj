# Sources of the numbers in `docs/benchmark.pdf`

`docs/benchmark.typ` reads `docs/benchmark/data/`: `report.json` (written by `benchmarks/profile/reduce.py`), `qcd.json` (written
by `benchmarks/profile/qcd_reference.py`), `validation.json` and `meta.json` (by hand, with their sources). Build:
`docs/benchmark/build.sh`.

| page | numbers | source |
| --- | --- | --- |
| speed-up, running time | pp_hj, two-loop QCD (`ytqcd + ytmt`, `ybqcd + ybmb`, `ytmb + ybmt`), every point class | `benchmarks/profile/results/amplitudes.json`, entries `top2/`, `bot2/`, `mix2/` (`measure_amplitudes.py`, see below) |
| | pp_hj, every other amplitude and subprocess but the one-loop ones (not compared: pp_hj has closed forms there, the old code transports numerically) | `results/amplitudes.json`, the other entries |
| | old code: `w`, `z` | `benchmarks/reference/{mc200,scan}.json` (one persistent Mathematica kernel; `benchmarks/old_code`) |
| | old code: two-loop QCD | `data/qcd.json` (`old_times`, `old_points`), see below |
| | a whole point, same points | `data/qcd.json` (`point_time`), see below |
| peak memory | pp_hj | `results/amplitudes.json` (fresh processes, one point; 16 threads, one batch) |
| | old code, W and Z | `benchmarks/reference` (system-call mode, one process per point); kernel kept for 50 points: `benchmarks/old_code/SUMMARY.md` (run `mc200_per`) |
| | old code, two-loop QCD | `data/qcd.json` (`old_memory_bytes`: peak of the worker of a whole point, both mass modes) |
| stable digits, true over reported error (old code) | `heft`, `top`, `w`, `z` | `results/stability.json` (`stability.py`), see below |
| | one- and two-loop QCD pieces | `data/qcd.json` (`digits`), see below |
| true over reported error | the rows against 20 to 24 digits, 512-bit and 316-bit references, and the formerly refused pieces | `data/validation.json` (constants with their sources) |
| causes | times: the medians of page 3; shares of the old code | `benchmarks/reference/old_profile.json` (`benchmarks/old_code/PROFILE.md`) |
| | shares, pp_hj (W and Z together) | `results/ew_stage_split.json` (`examples/ew_engine_bench.rs`, `rows=random:400:21 threads=1`, full grid, an earlier build of the same engine) |
| | gains | `reduce.py` (`factors`), `benchmarks/profile/kernel_reference.json` (constants with their sources) and, for the old code's two-loop transport of one segment, `data/qcd.json` (`old_2l_one_segment`) |
| named amplitudes | names, subprocesses, powers of eps | `benchmarks/profile/amplitudes.json`, compared with the running module by `check_names.py` |

All measurements on the host of the report (AMD EPYC 9754, 384 logical CPUs, shared) with a Symbolica licence. Every
configuration is a fresh process pinned to idle cores; per-point times are medians over the rounds. A cheap point is evaluated many
times per call, so that the Python call costs nothing.

## pp_hj

* **Two-loop QCD** (`top2/`, `bot2/`, `mix2/` of `results/amplitudes.json`): measured on 2026-12-01 with pp_hj `244b2b1` on RustFlow main
  `681d581d`, load 170-570 (1-minute average at the start of each run); `$PP_HJ_WORKSPACE/SCRATCHPAD/work/repin/perf/` (its README and `summary.json`). Grid nodes: three rounds;
  the other classes: 8 points each, one round, kernels built at an off-node warm-up point first (their cost is the first use).
  One core: CPU seconds. Merged with `merge_amplitudes.py --prefix top2/ --prefix bot2/ --prefix mix2/ --refused summary.json`: the
  points that no transport reached at the time (bottom at 6 of 8 collinear-edge and 2 of 8 below-grid points, top at 1 of 8 below-grid
  points) are left out of the one-core statistics and marked † in the report; an entry with such points has no 16-thread time (its
  batch includes them). pp_hj serves those points now, through complex kinematics; they were not timed again.
  16 threads: the wall time of a batch (the points of one entry) over its number of points; a row pools its entries' batches.
* **Every other amplitude:** measured on 2026-11-30 with pp_hj `8c373a8`, load 220-340, three interleaved rounds, wall time of one-thread
  processes. The electroweak values are bitwise identical on RustFlow `681d581d`; its engine benchmark shows no slowdown (REPIN report,
  `$PP_HJ_WORKSPACE/SCRATCHPAD/work/repin/REPORT.md`, section 3).

Point sets (`benchmarks/points`): `mc200` and `scan` (300 points: `heft` and `top` of g g > H g, `w`, `z`; regions: soft = the
threshold strata, collinear = the collinear stratum or |t|, |u| below 1e-3 (s - mH^2)), 300 random points for the other one-loop
amplitudes, `qcd_classes` (246 two-loop QCD points by class: node, near, bulk, edge, threshold, below, beyond, mass; the first campaign's
16 points and those of the old code's validation campaign).

In the two-loop QCD rows the subprocesses g g > H g, q qbar > H g and q g > H q are pooled (the points of all three).

## The old code, two-loop QCD (`data/qcd.json`)

`qcd_reference.py --oracle2 DIR` reads the old code's validation campaign (ORACLE2, 2026-11-30/12-01;
`$PP_HJ_WORKSPACE/SCRATCHPAD/work/qcd/oracle2`, its `VALIDATION.md`): `campaign2.jsonl`, `campaign2_timing.jsonl`, `validation.json` and
`validate/compare_values.jsonl`. One kernel per point, pinned to one core, load 170-700.

* **Time per amplitude** (`old_times`): the transports that the amplitude's pieces need (the point's first request in that mass mode does
  all of them: `ytqcd + ytmt` mode top, systems 1L and 2L; `ybqcd + ybmb` mode topbottom, 1L and 2L; `ytmb + ybmt` topbottom, 1L and He)
  plus the subprocess's own form-factor evaluation (the median over its processes and orientations), from the old worker's stage times,
  scaled to CPU seconds by the mass mode's CPU / wall. Classes: the campaign's categories; its calibration points (reruns of the first
  campaign's points) by their id: K-N2 node, K-C3 and K-C6 near, K-F1, K-F2, K-F4 between the nodes. Points: node 1, near 2, between the
  nodes 14, collinear edge 9, threshold 10, below the grid 3 (6 more did not finish in 4 h), other top mass 10, beyond the grid 0 (9 did
  not finish in 4 h). The first campaign's own timings (wall only, load 600-700) are not used.
* **A whole point** (`point_time`): every piece (`yt`, `yb` and the six two-loop pieces) of every subprocess and orientation, three scales,
  on both sides; pp_hj at `e7da273` (RustFlow `d68b338a`), one thread, CPU seconds, after the first use. The 43 points where both codes
  finished and pp_hj served every piece at the time; the 6 points where it then refused pieces (B002, B003, B026, B029, B039, L009) are left
  out, since they were timed without them.
* **Digits** (`digits`): |pp_hj - old| / scale (the largest |value| of the form factor over the powers of eps of the piece, both codes) of
  every compared value at 60 kinematic points (every piece, subprocess, orientation, power of eps, scale, `nf` and scheme); the ratio to pp_hj's
  estimate plus 1e-13 of the scale (the old code's precision). The 554 values of the 8 pieces outside that estimate, in the 14 point-piece
  pairs where exact relations (Catani's double pole, the vacuum-polarisation relation of `ytmt`) or two independent pp_hj transports show
  that the old code is off (`VALIDATION.md`, section 4), are counted in `old_off` and left out of the digit classes and ratios.
* **Points.** VALIDATION.md counts 66 reference points: the 49 ORACLE2 points the old code finished, campaign 1's 16 and the
  validation point. Six of the 49 (K-N2, K-C3, K-C6, K-F1, K-F2, K-F4) rerun campaign-1 points and the validation point has two
  mass sets, so the report counts 60 kinematic points, as DOCUMENTATION.md does (59 points where the old code finished, and the
  validation point).
* **The old code's two-loop transport of one segment** (`old_2l_one_segment`, the factor "two-loop QCD: one compiled transport pass"
  on page 5): the 51 ORACLE2 transports of the two-loop systems with one segment (415-953 CPU-s, median 477; cached lookups left
  out), scaled to CPU like `old_times`; the factor is that median over pp_hj's kernel time per segment (0.33-0.71 s,
  `kernel_reference.json`). It replaces the first campaign's wall times (420-541 s).
* **Formerly refused pieces** (`validation.json`, `qcd_complex`): the 14 point-piece pairs that pp_hj refused at the validation (cells of
  the singular set without a grid record), now served through complex kinematics: 3,612 values within pp_hj's estimate plus the old
  code's precision, largest ratio 0.51 (`$PP_HJ_WORKSPACE/SCRATCHPAD/work/qcd/complex/REPORT.md`, section 4.1).

The test `crates/pp_hj/tests/qcd_oracle2.rs` (ignored; full grid) compares the old code's values with the running code.

## Stable digits against the old code: the evaluated point (electroweak)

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
* QCD form factors against the old code: `data/qcd.json` (`digits.pooled`), see above.

## Rebuild

```sh
benchmarks/profile/run_all.sh                     # measurements into benchmarks/profile/results (Symbolica licence)
PP_HJ_ORACLE2=/path/to/oracle2 docs/benchmark/build.sh   # optional: rewrite data/qcd.json from the old code's campaign
docs/benchmark/build.sh                           # reduce and typeset
```
