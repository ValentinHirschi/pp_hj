# Sources of every number in `docs/benchmark.pdf` (provisional, 2026-11-28)

Every number the PDF prints is read by `docs/benchmark.typ` from `docs/benchmark/data/numbers.json`
(or computed in Typst from two of its entries, e.g. a ratio or a percentage). `numbers.json` is written by
`docs/benchmark/scripts/reduce.py` from the raw sources below; the script records their absolute paths
under `provenance` and copies the few report-only numbers under `transcribed` (each with file and line).
The column "key" names the `numbers.json` entry (dots for nesting); "source" is the raw origin.

Abbreviations for the raw locations (outside the repository unless stated):

| short | absolute path |
| --- | --- |
| `EW2` | `/shared/vhirschi/t3code/pp_hj/SCRATCHPAD/work/ew2` (EW2 runs of the code merged in integration `8a2eea1`) |
| `VEW2` | `/shared/vhirschi/t3code/pp_hj/SCRATCHPAD/work/verify-ew2` (independent verification of EW2) |
| `REP` | `/shared/vhirschi/t3code/pp_hj/SCRATCHPAD/work/integration/reports` |
| `WORK` | `/shared/vhirschi/t3code/pp_hj/SCRATCHPAD/work` |
| `REF` | `benchmarks/reference` of this repository (old-code baseline; raw runs in `WORK/baseline/runs`) |
| `OLDC` | `benchmarks/old_code` of this repository |
| `TABLE` | `/shared/vhirschi/t3code/pp_hj/SCRATCHPAD/old_impl/higgsew_zip/aschweitzer-higgsew-b117233073e7/Results/cross_sections/MadFKS/sampling_points/processed_v3_fm_grid_30k.dat` (old Monte Carlo table, 29,175 rows) |

Conventions of the derived statistics:
- pp_hj percentiles computed by `reduce.py` from TSV files use the nearest-rank rule of `crates/pp_hj/tests/ew_table.rs`
  (`sorted[round((n-1) q)]`), so they reproduce the logs. Where the log of the same run prints a statistic, the PDF uses the
  log's value (printed from full-precision values; the TSV stores 3 or 4 digits).
- Old-code statistics come from `REF/summary.json` (interpolated percentiles, `OLDC/collect_reference.py`).
- "Engine CPU" = per-point thread CPU (`CLOCK_THREAD_CPUTIME_ID`, `cpu_w + cpu_z` columns of the TSV); "process CPU" =
  user + system time of the process from `/proc/self/stat` over the batch (log line "evaluated ..."); both in
  `crates/pp_hj/src/ew/timing.rs:78-99`.

## Title page ("At a glance")

| printed | key | source |
| --- | --- | --- |
| 44.0 ± 3.2 core-s (persistent), 53.0 ± 2.9 (fresh process) | `headline.old_ew_persistent(_se)`, `headline.old_ew_syscall(_se)` | `REF/summary.json` `point_sets.mc200.summary.w_plus_z_by_stratum.population_weighted_mean.{persistent,syscall}.cpu_s` and `.bootstrap.cpu_s.se` (= `OLDC/SUMMARY.md` lines 116, 119, 121) |
| 0.2191 (legacy banks, 14 threads) | `headline.new_ew_full` = `ew_table_full.log.cpu_per_row` | `EW2/table/final_legacy.log:9` (6391.5 s process CPU / 29,175 rows) |
| 0.3414 (shipped bank) | `headline.new_ew_shipped` | `EW2/table/shipped_random.log:8` |
| ×201, ×129 | `headline.speedup_ew_persistent`, `..._shipped` | 44.018 / 0.2191; 44.018 / 0.3414 |
| 49.1 ± 1.6, 56.1 ± 1.7 (top) | `headline.old_top_*` | `REF/summary.json` `...mc200.summary.top_by_stratum.population_weighted_mean` (= `OLDC/SUMMARY.md:134-139`) |
| 2.232 × 10^-5 (top) | `headline.new_top` = `toploop_perf.provider_alone_us` × 1e-6 | `WORK/core2/perf1.log:15` ("top-loop provider alone 22.32 us/point") |
| ×2.2 × 10^6 | `headline.speedup_top_persistent` | 49.094 / 2.232e-5 |
| 44.9 ± 3.2 s wall (persistent) | `headline.old_ew_persistent_wall(_se)` | `REF/summary.json` `...population_weighted_mean.persistent.wall_s`, `.bootstrap.wall_s.se` |
| 0.1314 s (1 thread, 400 random rows) | `bench.t1.wall_per_point` | `EW2/bench/threads1.log:4` |
| median 1.67e-15, max 5.56e-6 | `ew_table_full.log.deviation` | `EW2/table/final_legacy.log:11` |
| 340 MB per fresh process | `old.mc200_timing.syscall.W.rss.median` | `REF/summary.json` `...mc200.summary.timing.syscall.W.max_rss_mb.median` (= `OLDC/SUMMARY.md:82`) |
| 3,375 MB persistent after 50 requests | `old.runs.mc200_per.kernels.final_max_rss_mb.median` | `REF/summary.json` `point_sets.mc200.runs[name=mc200_per].kernels` (= `OLDC/SUMMARY.md:99`); 50 = `requests_per_kernel.median` |
| 326 MB (1 thread), 2815 MB (14 threads) | `bench.t1.peak_mb`, `ew_table_full.log.peak_mb` | `EW2/bench/threads1.log:8`; `EW2/table/final_legacy.log:9` |
| 29,175 | (fixed) | rows of `TABLE`, asserted in `reduce.py` (`table_strata`) |
| commit `ba601522`, PRs #33-#35, REQUEST_CHANGES | (text) | `/shared/vhirschi/t3code/pp_hj/SCRATCHPAD/wt/rustflow-perf` `git log -1` = `ba601522`; `WORK/rustflow4/reviews/pr3{3,4,5}-gemini.md:2-3` |
| 7 s projection build | (text, rounded) | `ranges.projection_build_s` (6.66-7.65 s, see Section 4.5) |

## 1 Setup

| printed | key | source |
| --- | --- | --- |
| 2 × AMD EPYC 9754 128-Core Processor, 256 cores, 384 logical CPUs, 8 NUMA nodes | `machine.*` | `/proc/cpuinfo` (model name, physical id, cpu cores, processor count) and `/sys/devices/system/node/node*` read by `reduce.py`; same as `lscpu` (2 sockets × 128 cores × 2 threads) |
| 1.11 TiB, MemTotal 1,188,445,264 kB | `machine.mem_total_kb`, `.mem_total_tib` | `/proc/meminfo` |
| load 160 to 293 (old) | `old.load_1min_start` | min/max of `host.loadavg[0]` over all runs in `REF/summary.json` (`OLDC/RUNS.md:4` says "between 160 and 300") |
| load 78.6 to 149 (EW runs) | `ranges.new_load_1min` | min/max of the 1-minute load in the `uptime` lines of `EW2/table/{final_legacy,tight_legacy,shipped_random}.log`, `VEW2/table/{full,shipped_tight}.log`, `EW2/bench/{threads1,threads,tolerances,shipped}.log` (min `VEW2/table/full.log:1`, max `EW2/table/final_legacy.log:16`) |
| load 174.8 (HEFT + top timing) | `toploop_perf.load` | `WORK/core2/perf1.log:6` |
| plugin revision, MG5_aMC 2.7.3 | (text) | `REF/mc200.json` `old_code.plugin`; `/shared/vhirschi/t3code/pp_hj/SCRATCHPAD/old_impl/higgsew_zip/aschweitzer-higgsew-b117233073e7/README.md:10` |
| Mathematica 15.0.1 for Linux x86 (64-bit) (July 2, 2026) | `old.mathematica_version` | `REF/kernel_startup.json` `mathematica_version` |
| `8a2eea1` (2026-11-28 07:28 UTC), `918a020` | (text) | `git log -1 --format=%ci 8a2eea1` in `/shared/vhirschi/t3code/pp_hj/pp_hj`; `REP/impl_ew2.md:54-55` |
| RustFlow `8a084e10`, patch to `ba601522` | (text) | `Cargo.toml` (`symbolica-amflow` rev and `[patch."https://github.com/alphal00p/RustFlow"]`); `git log -1` in the patched worktree |
| Symbolica 3.0.2 `4b15efef`, FeynKIT `bbe81189`, OneLoopMaster `a4b16f70`, rustred `7142e80e` | `lock.*` | `Cargo.lock` (`source = ...#<commit>` of `symbolica`, `feynkit-model`, `oneloop`, `rustred`); version 3.0.2 from `Cargo.toml` |
| rustc 1.99.1 | (text) | `rustc --version` on the host at the time of writing (not recorded by the build logs) |
| 1,177 records per family, 14,887,432 B | `banks.shipped_records`, `banks.shipped_bytes` | `data/cache/MANIFEST.json` `files[].records`; file sizes of `data/cache/{planar,nonplanar}.pphj` |
| 32,689 / 32,687 records, 395,335,491 B | `banks.legacy_records`, `banks.legacy_bytes` | `data/cache/LEGACY_MANIFEST.json` `files[]`; sizes of `WORK/cache/legacy_{planar,nonplanar}.pphj` (169,015,735 + 226,319,756 B, also `REP/impl_cache.md:8`) |
| 8 kernels, 200 points, 6 strata, 10,000 replicates, 700 s | (text) | `OLDC/RUNS.md:8`; `benchmarks/points/mc200.json` (`strata`); `REF/summary.json` (`bootstrap.replicates`, `old_time_limit.limit_s`) |
| 13.9 % process over engine CPU | `ew_table_full.process_over_engine` | 6391.5 s (`final_legacy.log:9`) / 5609.99 s (sum of `cpu_w + cpu_z` in `EW2/table/final_legacy.tsv`) - 1 |
| 1, 4, 14, 16 threads | (text) | thread counts in the log headers listed above |

## 2 Physics scope and conventions

| printed | source |
| --- | --- |
| 50 rational coefficients (top loop) | `transcribed.toploop_coefficients`: `REP/impl_toploop.md:4` |
| 48 planar, 61 non-planar masters | `masters`: `data/gg_hg/integral-systems.json:21` and `:9435` (`dimension`) |
| four crossings (s,u), (s,t), (u,t), (t,s); 7 transports per boson, 14 for W+Z | `OLDC/REFERENCE.md:148`; `transcribed.transports_per_boson`: `REP/impl_ew.md:2` |
| 8 helicity configurations | `REP/impl_core.md:15-17` |
| aEW^-1 = 132.2319487142026, mW = 80.385; legacy 132.2319, mW = 80.38499404477372 | `/shared/vhirschi/t3code/pp_hj/SCRATCHPAD/ops/COORDINATOR_STATE.md:35`; `REP/impl_core.md:61`; `REF/mc200.json` `old_code.parameters_for_matrix_elements` |
| target 1e-5 (user-settable) | `COORDINATOR_STATE.md:36`; `REP/impl_core2.md:29` |
| amplitude tolerance 1e-6 | `REP/impl_ew2.md:17`, table line 113 |
| double-double 106 bit; MPFR when digits + guard > 27 | `REP/impl_ew2.md:8`; `REP/impl_rustflow-perf.md:7` |
| top-loop ladder binary64, double-double, MPFR 256/512/1024 | `REP/impl_toploop.md:6`; `REP/impl_core2.md:20` |
| snapping tolerance 1e-4, ratios 13074/5399 and 14631/7775 | `transcribed.old_snap_tolerance`: `OLDC/README.md:245-246` |

## 3 Validation

### 3.1 HEFT and the assembly

| printed | key | source |
| --- | --- | --- |
| check_sa abs(HEFT)^2: 0 | `heft.check_sa_heft2_dev` | `WORK/core/alltests3.log:121` |
| 1.3e-15, 8.9e-16 | `heft.check_sa_ew2_dev`, `heft.check_sa_ewheft_dev` | `WORK/core/alltests3.log:122-123` |
| 8 g g > H values, max 2.2e-15 | `heft.ggh_values`, `heft.ggh_max_dev` | `WORK/core/alltests3.log:112-119` (largest: line 118) |
| 87.55 %, 99.18 %, 99.986 %, max 8.27e-9 | `heft.below`, `heft.table_max` | `WORK/core/alltests3.log:70-78` |
| 1.78e-15 (200 rows), 5.68e-6 | `heft.dd_max`, `heft.literal_max` | `WORK/core/alltests3.log:87-88` |

### 3.2 Top-quark loop

| printed | key | source |
| --- | --- | --- |
| check_sa 1.3e-15 | `toploop_old.check_sa_dev` | abs(1.1756452683972104e-3 / 1.1756452683972119e-3 - 1) from `WORK/toploop/integ.log:6` (also `REP/impl_toploop.md:77`) |
| 44 points; median 9.73e-15, max 1.02e-12 | `toploop_old.points`, `.gram` | the 44 "Gram distance" values of `WORK/toploop/integ.log:9-52` (median computed, nearest rank); max also line 53 |
| coverage of the 44 points | (text) | `REP/impl_toploop.md:81` |
| 20 points; median 3.92e-15, max 3.87e-13; 2 old-code failures at s = 4 mt^2 | `toploop_vold.*` | column `Gram(man,old)` of `WORK/verify-toploop/v2/compare_oracle.txt` (rows o02-o22 without the 2 "OLD CODE FAILED" rows); `REP/verify_toploop_r2.md:58` |
| 29,175 points: median 3.43e-14, max 2.77e-12; ratio 0.0453 | `toploop_stab.*` | `WORK/core2/stabfull.log:29` and `:7` |
| 1.20e-10 single component | `toploop_old.worst_single_ff` | `WORK/toploop/integ.log:53`; attribution `REP/impl_toploop.md:84` |
| 1e-13 amplitude agreement; no licence, no boundary data | (text) | `REP/impl_toploop.md:84`, `:10` |

### 3.3 Electroweak (table "EW validation sets")

| row of the table | key | source |
| --- | --- | --- |
| check_sa W 0, Z 2.22e-16 | `check_sa_ew.*` | `VEW2/ew_engine_nocapture.log:12-16` |
| full table: 29,175; 1.67e-15 / 1.74e-12 / 5.56e-6; 1 unmet; 0 above 1e-5 | `ew_table_full.log.*`, `ew_table_full.above` | `EW2/table/final_legacy.log:11`; counts from `EW2/table/final_legacy.tsv` (column `deviation`) |
| rerun: 1.67e-15 / 1.74e-12 / 5.56e-6 | `v_table_full.deviation` | `VEW2/table/full.log:10` |
| 1e-10: 2,000 rows; 1.67e-15 / 6.88e-13 / 6.95e-10; 3 unmet, rows 2733, 12038; s - mH^2 = 0.016 and 0.10 GeV^2 | `ew_table_tight.*` | `EW2/table/tight_legacy.log:12`; unmet rows = rows with `met = 0` in `EW2/table/tight_legacy.tsv`, `unmet_s_minus_mh2` from its `s` column. Note: `REP/impl_ew2.md:208` says "both at s-mH^2 < 0.1 GeV^2"; the raw value for row 12038 is 0.1004 GeV^2 |
| shipped: 6,000 rows; 1.67e-15 / 1.15e-12 / 4.31e-8; 0 unmet | `ew_table_shipped.*` | `EW2/table/shipped_random.log:10`; `met` column of `EW2/table/shipped_random.tsv` |
| KeepTU rows 0-2999: 2.86e-8 / 7.90e-6 / 4.57e-2; 26 above 1e-5 | `v_table_tu.*` | computed from `VEW2/table/tu3000.tsv` (same as `VEW2/table/tu3000.log:4,6`) |
| same rows KeepST: 1.78e-15 / 4.39e-12 / 4.67e-9; 0 above | `v_table_tu.keepst_same_rows*` | rows 0-2999 of `EW2/table/final_legacy.tsv` |
| mc200 vs fresh old-code runs: 200; 4.44e-15 / 5.83e-10 / 1.93e-9; 5 above 1e-10 | `paired.new_dev_reference*` | abs(`me_new` of `final_legacy.tsv` at row = id / `REF/mc200.json` `results[].matrix_elements.ew_heft` - 1) for the 200 points |
| old table vs those runs: max 7.1e-10, median 5.6e-15 | `old.table_comparison` | `REF/summary.json` `...mc200.summary.table_comparison.all` (= `OLDC/SUMMARY.md:175`) |
| round 1: 13 points, max 1.67e-14 | `round1.*` | `VEW2/round1_points.log:1-26` (26 boson evaluations; max at the `s=1e6 t=-8.6e5 W` line) |
| root 6, 9 points, 6 regular, 8.2e-16 | `root6.*` | `EW2/oracle/compare_shipped.log` (18 "max abs(value/old - 1)" lines; regular = all except s=1.6e4, s=4e6 and t=-10); points `EW2/oracle/points.txt` |
| verifier root 6: 8 points, 6 regular, 2.89e-15 | `v_root6.*` | `VEW2/probe_oracle_legacy.log:1-16` |
| counts in the table labels: 13 round-1 points, 9 points / 18 old runs, 8 points / 16 old runs | `round1.evaluations`/2, `root6.points`, `root6.evaluations`, `v_root6.points` | lines of the three logs above; 18 old-code runs = `EW2/oracle/r{1..9}_{w,z}.tmp`; verifier: `REP/verify_ew2.md:14` |
| check_sa "16 numbers" (eight per boson) | (text) | `OLDC/REFERENCE.md:128` ("values: eight strings"), W and Z |
| coordinates of the named points: soft s = 1.6e4, t = -150; t = -10 at s = 1e6; collinear u = -50 at s = 4e6; q6 s = 4e8 | (text) | `EW2/oracle/points.txt` (r5, r6, r7); `VEW2/probe_oracle_legacy.log:11` |
| 24-digit reference (worst rows); 22- and 20-digit references (q3, q6); 30-digit seeds-only references; 24/22/20-digit calibration references, 300 rows × 2 bosons | (text) | `REP/impl_ew2.md:212-215`; `REP/verify_ew2.md:15-17`; `REP/impl_ew2.md:226-228` |
| 18 hardest soft rows | `v_soft_1e12.rows` | `VEW2/table/soft_1e-12.log:8` |
| Figure 1 | `data/ew_deviation_hist.csv` | histograms (0.25 dex) of the `deviation` columns of `final_legacy.tsv` (all rows; rows 0-2999), `VEW2/table/tu3000.tsv`, `shipped_random.tsv`, `tight_legacy.tsv`; 679 = rows with deviation exactly 0 |

### Text of 3.3-3.5

| printed | key | source |
| --- | --- | --- |
| 85 above 1e-10, 8 above 1e-8, 1 above 1e-6 | `ew_table_full.above` | `EW2/table/final_legacy.tsv` |
| of the 85: 85 with min(abs t, abs u)/s < 1e-3, 78 with (s - mH^2)/s < 1e-2 | `ew_table_full.above_1e-10_small_tu`, `.above_1e-10_soft` | `EW2/table/final_legacy.tsv` (`s`, `t`, `u`, `deviation`) |
| nine rows 8.3e-9 to 6.8e-8 (below estimates); row 21226: 2.61e-9 vs reference, 1.99e-8 vs old | `worst_rows` | `EW2/table/worst_rows.log:7-16` (24-digit reference: `REP/impl_ew2.md:215`) |
| 18 hardest rows at 1e-12: nine 4.27e-13 to 3.54e-11; 21226 1.73e-8; 6634 6.83e-6 | `v_soft_1e12.*` | `VEW2/table/soft_1e-12.tsv` (column `deviation`); interpretation `REP/verify_ew2.md:88` |
| root 6: t = -10 point 7.71e-15; soft point 4.76e-13, Gram 7.2e-16; collinear 4.32e-12 (old vs precise), 4.4e-19 | `root6.*` | `EW2/oracle/compare_shipped.log:13-14, 26-29` |
| q3 2.2e-14 (22-digit reference sides with pp_hj), q6 7.14e-12 (undecided) | `v_root6.q3_gram`, `.q6_gram` | `VEW2/probe_oracle_legacy.log:5-6, 11-12`; `REP/verify_ew2.md:15-16` |
| KeepTU: 26 of 3000 (0.87 %), max 4.57e-2 at row 1820, median 2.86e-8 | `v_table_tu.*` | `VEW2/table/tu3000.tsv` |
| unsnapped check: rows 1332, 1820, 2298, 2776; KeepTU 1.60e-7 to 1.65e-7; KeepST up to 0.136 (row 1820) | `snap_summary.*` | `VEW2/probe_snapcheck2.log:1,4,7,10` ("W legacy" lines) |
| u shift 2.3e-3 GeV^2 | `transcribed.verify_ew2_keepst_u_shift_gev2` | `REP/verify_ew2.md:20` |
| abs(u) 0.0046 to 15.6 GeV^2 at the 26 rows | `v_table_tu.bad_abs_u_*` | `u` column of the 26 rows above 1e-5 in `VEW2/table/tu3000.tsv`. Note: `REP/verify_ew2.md:20` says "1e-3 to 1 GeV^2" for the four checked rows; the raw table gives this wider range for all 26 |
| default card: 8.06e-10 (W), 2.74e-9 (Z) at row 1820; row 2298 Z estimate 7.5e-11 vs 2.68e-9 | `snap_summary.*` | `VEW2/probe_snapcheck2.log:2,3,6` |
| row 6634: s - mH^2 = 0.0462 GeV^2, u = -1.26e-6, Z estimate 8.07e-2, deviation 5.56e-6 | `ew_table_full.unmet_rows[0]` | `EW2/table/final_legacy.tsv` row 6634 (`s`, `u`, `err_z`, `deviation`; mH = 125.09). Note: `REP/impl_ew2.md:201` says s - mH^2 = 0.035 GeV^2; the raw TSV value is used |
| binary64 u ~1e-6 relative input error | (text) | `REP/verify_ew2.md:88` |
| calibration: 600; 0.0136 / 0.0279; 99 % 0.216; max 0.514; true max 7.6e-10 | `calibration` | `EW2/calibration/cal300b.log:6-12` |
| verifier 200 evaluations, max 0.30 | `v_calibration`, `transcribed.kclass_cal_points_verifier` | `VEW2/cal100.log:10`; count `REP/verify_ew2.md:78` |
| seeds-only: 17 points, 1.6e-16, ratio 0.13 | `transcribed.verify_ew2_seeds_*` | `REP/verify_ew2.md:17` |

## 4 Timing

| printed | key | source |
| --- | --- | --- |
| Figure 2 values | `headline.*` | as on the title page; W+Z+top sums `old_sum_persistent` = 44.018 + 49.094, `new_sum` = 0.2191 + 2.232e-5 |
| 0.1986 rerun (12 threads) | `headline.new_ew_full_verifier` | `VEW2/table/full.log:8` |
| 0.127 (1 thread) | `headline.new_ew_t1` = `bench.t1.core_s_per_point` | `EW2/bench/threads1.log:4` |
| ×242, ×347 | `headline.speedup_ew_syscall`, `.speedup_ew_t1` | 53.011 / 0.2191; 44.018 / 0.1270 |
| 54.7 ± 3.0 s wall (fresh process) | `old.wz_weighted.syscall.wall_s`, `.bootstrap.wall_s.se` | `REF/summary.json` |
| 3.734e-5 at tolerance 1e-10 | `toploop_stab.t_default_us` | `WORK/core2/stabfull.log:32` |
| HEFT 1.85e-7 | `toploop_perf.heft_pc_us` | `WORK/core2/perf1.log:15` |
| HEFT + top 2.296e-5 (1 thr.), 2.708e-5 (16 thr.) | `toploop_perf.t1_cpu_us`, `.t16_cpu_us` | `WORK/core2/perf1.log:10, 14` |
| 95 % interval 38.5-50.9 | `old.wz_weighted.persistent.bootstrap.cpu_s.ci95` | `REF/summary.json` |
| 0.84-1.14 | `transcribed.old_run_to_run_*` | `OLDC/README.md:403` |
| start-up 1.3 s (W, Z, top) | `old.syscall_boot` | `REF/summary.json` `...mc200.summary.timing.syscall.{W,Z,top}.kernel_boot_s.median` |
| 3.55 s script minus persistent | `old.comparisons.syscall_overhead.mc200_sys...median` | `REF/summary.json` `comparisons.syscall_overhead.mc200_sys` (= `OLDC/SUMMARY.md:219`) |
| 5-6 s fresh installation | `transcribed.old_fresh_install_extra_wall_*` | `OLDC/README.md:225-226` |
| 2.5 times less (growing grid) | `old.comparisons.hj1l_grow.sum_ratio` | `REF/summary.json` (2.503) |
| Table 2 (strata) | `strata`, `paired` | `data/strata.csv`; old: mean of `user_s + sys_s` (W + Z, persistent) per stratum from `REF/mc200.json` (equals `OLDC/SUMMARY.md:110-115`); pp_hj: mean `cpu_w + cpu_z` of `final_legacy.tsv` over the sampled rows and over all rows of the stratum (strata of every row recomputed with the code of `OLDC/make_points.py` from `TABLE`; counts asserted equal to `benchmarks/points/mc200.json`) |
| 0.149 ± 0.014; ratio 295, 95 % 238-354; per-point median 284, min 29.1, max 1,787 | `paired.*` | stratified bootstrap in `reduce.py` with the RNG sequence of `OLDC/collect_reference.py` (seed 20261128, 10,000 replicates); asserted to reproduce the committed old-code SE 3.164 |
| deep threshold 1.66 vs 4.21 (411 rows) | `strata[2]` | as Table 2 |
| Figure 3 | `data/mc200_paired.csv` | per-point `old_cpu_persistent` and `new_engine_cpu` |
| distribution table, old rows | `old.mc200_timing.{persistent,syscall}.W+Z.cpu` | `REF/summary.json` `...mc200.summary.timing.<mode>.W+Z.cpu_s` |
| distribution table, pp_hj rows | `paired.new_cpu`; `ew_table_full.log.engine_cpu`; `ew_table_shipped.log.engine_cpu`; `bench.t1.engine_cpu` | `final_legacy.tsv` (200 rows); `final_legacy.log:10`; `shipped_random.log:9`; `threads1.log:5` |
| 150 rows above 1 s, 34 above 10 s, top 300 use 31 % | `ew_table_full.rows_over_1s`, `.rows_over_10s`, `.top300_cpu_share` | `final_legacy.tsv` |
| old failures under 700 s per W+Z: 2 of 200, 7 of 100 | `old.failures_700_wz` | `REF/summary.json` `old_time_limit.persistent.per_w_plus_z_matrix_element.n_above` (mc200, scan) |
| Figure 4 | `data/ew_cpu_hist.csv`, `ew_table_full.engine_cpu` | 0.1-dex histogram of `cpu_w + cpu_z` of `final_legacy.tsv`; median/mean/99 %/max from the TSV (match `final_legacy.log:10`) |
| Table 3 (softness) | `softness`, `data/softness.csv` | `final_legacy.tsv` binned in (s - mH^2)/s, mH = 125.09 GeV; "escalated" = rows with `escalations > 0` |
| threads table | `bench.t1`, `bench.t4`, `bench.t16`, `bench.tol6`, `bench.shipped1500`, `ew_table_full.log` | `EW2/bench/threads1.log:4,8`; `EW2/bench/threads.log:4,8,12`; `EW2/bench/tolerances.log:4,8`; `EW2/bench/shipped.log:4,8`; `final_legacy.log:9` |
| speed-up 4.1 and 15.2 | `bench.speedup_4`, `.speedup_16` | 52.55 / 12.79, 52.55 / 3.45 s |
| bit-identical 1 vs 16 threads | (text) | `REP/impl_ew2.md:27`; `REP/verify_ew2.md:106-108` |
| 2 to 4 GB per kernel | `transcribed.old_kernel_rss_gb_*` | `OLDC/README.md:374-375` |
| one-off: 2.17 / 3.38 / 3.11 s CPU | `old.check_sa_one_off` | `REF/summary.json` `...check_sa.summary.timing.persistent.<ch>.first_request_one_off.cpu_s.median` |
| 1.1 % (preload) | `old.comparisons.preload.sum_ratio` | `REF/summary.json` (1.0108) |
| projection 6.66-7.65 s; systems 0.53-0.65 s; kernels 0.017-0.020 s; index 0.27-0.32 s / 0.010 s; total 7.32-8.79 s | `ranges.*` | `EngineLoadTimes` and "load ... s wall" in the log headers: `EW2/table/{final_legacy,tight_legacy,shipped_random}.log`, `VEW2/table/{full,shipped_tight}.log`, `EW2/bench/*.log` (projection also from the bench headers) |
| 2,470 coefficients | `transcribed.projection_coefficients` | `REP/impl_ew2.md:11` |
| Parameters 93-205 ms; top-loop evaluator 218-222 µs | `transcribed.params_first_ms_*`, `ranges.toploop_new_us` | `REP/impl_core.md:286`; `REP/impl_core2.md:180` (218 µs) and `WORK/core2/all3.log:352` (222.04 µs) |

## 5 Memory

| printed | key | source |
| --- | --- | --- |
| W 340 (868), Z 340 (966), top 649 (1,222) MB | `old.mc200_timing.syscall.{W,Z,top}.rss` | `REF/summary.json` `...timing.syscall.<ch>.max_rss_mb` (= `OLDC/SUMMARY.md:82-85`) |
| growth 23.1 MB/request (mean 63.4); 3,375 MB after 50 requests (max 4,227) | `old.comparisons.clear_cache.bulk_per_clearcache.growth_per_request_as_is_mb`; `old.runs.mc200_per.kernels.final_max_rss_mb` | `REF/summary.json` |
| cleared 358 / 502 MB | `...memory_cleared.vm_hwm_mb` | `REF/summary.json` |
| 326 MB (240 before), 1260 MB | `bench.t1.peak_mb`, `.rss_before_mb`, `bench.t16.peak_mb` | `EW2/bench/threads1.log:8-9`; `EW2/bench/threads.log:8` |
| 1144, 1374, 2131 MB | `bench.tol{6,8,10}.peak_mb` | `EW2/bench/tolerances.log:8,16,24` |
| 2815 MB (rerun 2114 MB) | `ew_table_full.log.peak_mb`, `v_table_full.peak_mb` | `final_legacy.log:9`; `VEW2/table/full.log:8` |
| 857 MB (214 before) | `bench.shipped1500.*` | `EW2/bench/shipped.log:8-9` |
| 1040 MB (rerun 931 MB) | `ew_table_shipped.log.peak_mb`, `v_shipped.peak_mb` | `shipped_random.log:8`; `VEW2/table/shipped_tight.log:8` |
| HEFT + top 42.8 MB, 61.8-95.2 MB | `toploop_perf.peak_kb_*` / 1024 | `WORK/core2/perf1.log:7-9, 11-13` (kB) |
| disk 14.9 MB, 395 MB | `banks.*` / 1e6 | file sizes |
| repeating a batch does not grow memory; MPFR transients hundreds of MB per thread | (text) | `REP/impl_ew2.md:330`, `:362` |
| superseded run 12.6 GB | `ew_table_superseded.peak_mb` | `EW2/table/full_legacy.log:8` (02:34 UTC, 16 threads, an earlier commit; its 15 failed rows, line 13, show it is not the final code). Note: `COORDINATOR_STATE.md:56` labels "2.8 GB (shipped bank) / 12.6 GB (full legacy)"; the raw logs show 2,815 MB is the final legacy-bank run and 1,040 MB the shipped-bank run, so the raw logs are used |

## 6 Precision control

| printed | key | source |
| --- | --- | --- |
| 1,915 rows (6.56 %) escalate | `ew_table_full.escalated_rows` | rows with `escalations > 0` in `final_legacy.tsv` |
| 27,260 (93.4 %) with 2 projections; 1,824 (6.25 %) with 3-4; 91 with 5+ | `ew_table_full.projections*` | `projections` column of `final_legacy.tsv`. Note: `REP/impl_ew2.md:318` says "5.2 % use 3-4" (that is the share with exactly 4); the raw count is used |
| 40 rows MPFR (149 bits) | `ew_table_full.mpfr_transport_rows` | rows with `bits_max > 106` (all 149) in `final_legacy.tsv` |
| 29 rows, 50 of 58,350 estimates re-transported | `ew_table_full.kernel_escalated_*` | `rung_w`, `rung_z` columns (`KernelEscalated`); 50 also `final_legacy.log:11` |
| checked transport never needed | (text) | no `Checked` rung in `final_legacy.tsv`; `REP/impl_ew2.md:318` |
| 0.12 % escalation above 0.1 | `softness[0]` | 27 / 21,816 |
| 38 of 800; 170 of 3000 | `bench.t1.escalated`, `bench.tol6.escalated` | `EW2/bench/threads1.log:7`; `EW2/bench/tolerances.log:7` |
| tolerance table | `bench.tol6/8/10`, `bench.tol8_over_tol6`, `bench.tol10_over_tol6`, `ew_table_tight.log`, `ew_table_tight.over_full` | `EW2/bench/tolerances.log:4-5, 12-13, 20-21, 8, 16, 24`; `EW2/table/tight_legacy.log:10-11`; 0.8902 / 0.2191 |
| cosine above 0.9 | `transcribed.interference_cosine_min` | `REP/impl_ew2.md:354` |
| top loop: 21 of 29,175 (0.072 %) double-double | `toploop_perf.double_double_points`, `.points` | `WORK/core2/perf1.log:6-10` |
| 1,238 (4.2 %) double-double, 0 MPFR at 1e-10 | `toploop_stab.dd_points`, `.mpfr_points` | `WORK/core2/stabfull.log:29` |

## 7 Limitations

| printed | source |
| --- | --- |
| PR #33, #34, #35 REQUEST_CHANGES; Dyson counterexample 61.0, 75.67, 111.0; other majors | `WORK/rustflow4/reviews/pr33-gemini.md:2`, `pr34-gemini.md:3-25`, `pr35-gemini.md:2` (`transcribed.review_*`) |
| escalation budget 120 s; 557-662 s at u = -1e-4, s = 4e6 | `transcribed.escalation_budget_s` (`REP/impl_ew2.md:125`); `transcribed.verify_ew2_budget_wall_*` (`REP/verify_ew2.md:128`) |
| unlicensed abort from another thread; bisection about 3n | `REP/verify_ew2.md:26, 29` |
| one restricted thread per user; licence needed for parallel MC | `COORDINATOR_STATE.md:66` |
| coverage: (s - mH^2)/mH^2 = 1e-7, t = -1e-6 at s = 1e6, 11-15 s | `transcribed.coverage_fail_s_*`: `REP/verify_ew2.md:228` |
| core3 items | `COORDINATOR_STATE.md:55` |
| FeynKIT `bbe81189` not on branch head; OneLoopMaster differs from the community pin | `COORDINATOR_STATE.md:14`; `REP/impl_toploop.md:236` |

## 8 Reproduction

Commands are copied (shortened) from `OLDC/RUNS.md:14-50`, `REP/impl_ew2.md:390-426`,
`EW2/run_tables.sh`, `EW2/run_bench.sh` and `REP/impl_core2.md:280`.
