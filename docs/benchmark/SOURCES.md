# Sources of every number in `docs/benchmark.pdf` (provisional, 2026-11-28)

The numbers in the tables and figures of the PDF, and most numbers in its text, are read by `docs/benchmark.typ` from
`docs/benchmark/data/numbers.json` (or computed in Typst from two of its entries, e.g. a ratio or a percentage).
`numbers.json` is written by `docs/benchmark/scripts/reduce.py` from the raw sources below; the script records their
locations under `provenance`, the build of every run under `runs`, and copies the few report-only numbers under
`transcribed` (each with file and line). Some prose (named rows, counts such as "nine", sample sizes in labels) is
written by hand; this file gives its sources too. The column "key" names the `numbers.json` entry (dots for
nesting); "source" is the raw origin.

Locations are written without local absolute paths: files of this repository relative to its root, raw
sources relative to `$PP_HJ_WORKSPACE`, the directory that holds the repository checkout next to the
`SCRATCHPAD` work area (`reduce.py` reads this environment variable and defaults to the parent directory of the
checkout). Line numbers of files in `benchmarks/old_code` (`OLDC`) refer to this branch's base `8a2eea1`; on
integration, commit `36583f7` inserts four lines into `OLDC/README.md` after its line 36, so the README lines cited
here from 37 on are four lines further down there (`RUNS.md`, `SUMMARY.md` and `REFERENCE.md` keep their numbering).
Abbreviations:

| short | location |
| --- | --- |
| `EW2` | `$PP_HJ_WORKSPACE/SCRATCHPAD/work/ew2` (the EW implementer's runs; its table runs are pre-merge builds, see "Runs and code versions") |
| `VEW2` | `$PP_HJ_WORKSPACE/SCRATCHPAD/work/verify-ew2` (independent verification of EW2 on the clean `918a020` tree: the EW table numbers of the merged code) |
| `REP` | `$PP_HJ_WORKSPACE/SCRATCHPAD/work/integration/reports` |
| `WORK` | `$PP_HJ_WORKSPACE/SCRATCHPAD/work` |
| `OPS` | `$PP_HJ_WORKSPACE/SCRATCHPAD/ops` |
| `REF` | `benchmarks/reference` of this repository (old-code baseline; raw runs in `WORK/baseline/runs`) |
| `OLDC` | `benchmarks/old_code` of this repository |
| `TABLE` | `$PP_HJ_WORKSPACE/SCRATCHPAD/old_impl/higgsew_zip/aschweitzer-higgsew-b117233073e7/Results/cross_sections/MadFKS/sampling_points/processed_v3_fm_grid_30k.dat` (old Monte Carlo table, 29,175 rows) |

Conventions of the derived statistics:
- pp_hj percentiles computed by `reduce.py` from TSV files use the nearest-rank rule of `crates/pp_hj/tests/ew_table.rs`
  (`sorted[round((n-1) q)]`), so they reproduce the logs. Where the log of the same run prints a statistic, the PDF uses the
  log's value (printed from full-precision values; the TSV stores 3 or 4 digits).
- Old-code statistics come from `REF/summary.json` (interpolated percentiles, `OLDC/collect_reference.py`).
- "Engine CPU" = per-point thread CPU (`CLOCK_THREAD_CPUTIME_ID`, `cpu_w + cpu_z` columns of the TSV); "process CPU" =
  user + system time of the process from `/proc/self/stat` over the batch (log line "evaluated ..."); both in
  `crates/pp_hj/src/ew/timing.rs:78-99`. "Cores busy" = process CPU / batch wall time.
- **Memory unit: MiB (2^20 B) everywhere in the PDF.** The pp_hj EW logs print the peak resident memory as `VmHWM` bytes / 1e6,
  i.e. decimal MB (`crates/pp_hj/src/ew/timing.rs:132-137` with `tests/ew_table.rs:347`, `examples/ew_engine_bench.rs:304,326`);
  `reduce.py` converts them (`peak_mib` = `peak_mb` × 10^6 / 2^20), using the unrounded `peak_mb` of the bench JSON files where they
  exist and the integer MB of the table logs otherwise (±0.5 MB). Already in MiB (kB / 1024): the old-code `max_rss_mb`,
  `final_max_rss_mb`, `vm_hwm_mb`, `growth_per_request_*_mb` (`OLDC/collect_reference.py:224,281,408`, `OLDC/collect_extra.py:86-102`),
  the "resident memory ... before the batch" lines of `ew_engine_bench` (`examples/ew_engine_bench.rs:40-49`, VmRSS kB / 1024; key
  `rss_before_mib`) and the HEFT + top-loop peaks (VmHWM kB of `tests/matrix_element_performance.rs:61-71`, divided by 1024). Disk
  sizes are bytes / 2^20. The old code's `growth_per_request_*_mb` is the growth of Mathematica's `MemoryInUse[]`
  (`mem_in_use_bytes`, `OLDC/collect_extra.py:92-102`), not of the resident memory.
- The random row samples `random:N:SEED` of `tests/ew_table.rs:97-108` and `examples/ew_engine_bench.rs:58-75` (the same linear
  congruential sequence) are reproduced in `reduce.py` (`select_random`), asserted against the row lists of `VEW2/table/shipped6000.tsv`
  (6000:23) and `VEW2/table/tight2000.tsv` (2000:17), and located in `VEW2/table/full.tsv` (`bench_samples`).

## Runs and code versions (Section 1.4, `runs`)

Times are UTC on 2026-11-28: the first and last `uptime` line of a log, or its modification time minus the duration that
cargo test prints ("finished in N s"). Commit times: `git reflog --date=iso agent/ew2` and `agent/core2` in the pp_hj
repository (agent/ew2: 829787d 03:23:33, ea8f646 04:13:21, e223ede 04:31:15, f338184 04:33:31, 918a020 04:48:36;
agent/core2: 32332df 03:17:24, c7aae52 03:40:50). A log whose cargo lines show `Compiling pp_hj` was rebuilt for the run;
`Finished ... in 0.4 s` without it reused an existing build.

| run | evidence for the code version |
| --- | --- |
| `VEW2/table/full.log` (05:37-05:47, 12 threads), `VEW2/table/shipped_tight.log` (07:19-07:32), `VEW2/table/{soft_1e-12,tu3000}.log`, `VEW2/cal100.log` | `REP/verify_ew2.md:5` ("Verified agent/ew2 at 918a020 in .../wt/ew. The tree is clean."); not rebuilt (`full.log:2`, `shipped_tight.log:2,16`); build directory of the wt/ew worktree (line 3). 918a020 is the second parent of `8a2eea1` (`git merge-base --is-ancestor`) |
| `EW2/table/final_legacy.log` (03:56-04:25, 14 threads) | `final_legacy.log:1-2`: uptime 03:56:24, `Compiling pp_hj v0.1.0 (.../wt/ew/crates/pp_hj)`, i.e. the agent/ew2 working tree when HEAD was 829787d. Uncommitted changes: the log reports `1 filtered out` (line 14), but `git show 829787d:crates/pp_hj/tests/ew_table.rs` has one `#[test]`; the second (`worst_rows`) arrived with ea8f646. Chunked scheduling: `git show e223ede -- crates/pp_hj/src/ew/engine.rs` removes `CHUNK_PER_THREAD = 8`, `MIN_CHUNK = 16` and the loop over `points.chunks(chunk)` (commit message: "one expensive point no longer holds up a chunk") |
| `EW2/table/tight_legacy.log` (04:25-04:41), `EW2/table/shipped_random.log` (04:41-04:44) | `tight_legacy.log:1-3` (uptime 04:25:24, `Compiling`); `shipped_random.log:2` (not rebuilt) |
| `EW2/bench/{threads1,threads,tolerances,shipped}.log` (05:06-05:36) | uptime lines; after 918a020 (`REP/impl_ew2.md:2`: committed at 918a020, tree clean); the example binary's build time is not logged; `REP/verify_ew2.md:11`: the verifier measured 0.1312 (1 thread) and 0.1310 (16 threads) core-s per point at 918a020, "within 3%" |
| `EW2/table/worst_rows.log` (04:53-05:28) | modification time 05:28:15 minus 2063 s; line 1 not rebuilt; after 918a020 |
| `EW2/oracle/compare_shipped.log` (04:20-04:38) | modification time 04:38:32 minus 1092 s; line 1 not rebuilt; the test `old_code_in_the_root6_chamber` was committed in ea8f646 |
| `EW2/calibration/cal300b.log` (03:34-03:46) | modification time 03:46:39 minus 727.5 s; line 1 not rebuilt; before ea8f646, whose message says "calibration reference falls back to 22 and 20 digits". `cal300b.log:6` prints "reference failed at 0 of 600 points", a line the preceding run `cal300.log` (03:24-03:33) does not print; `cal300.log:6` skipped 83 of 600 points |
| `WORK/core2/perf1.log` (03:32) | line 1 `Compiling pp_hj v0.1.0 (.../wt/core/crates/pp_hj)`; modification time 03:32:47; before c7aae52 (03:40:50, "MatrixElement: evaluate the terms once and only re-evaluate re-requested points") |
| `WORK/verify-core2/perf.log` (04:14) | `REP/verify_core2.md:5` (HEAD c7aae52, tree clean); 1-thread medians 23.65 and 25.02 core-µs per point (lines 6, 19; load 188.85 and 190.46, lines 2, 13) |
| `WORK/core2/stabfull.log` (03:42-03:45) | lines 1-2 (`Compiling`, 1 min 46 s); modification time 03:45:14 minus 156.8 s; the compilation began at about 03:40:51, right after c7aae52 |

## Title page ("At a glance")

| printed | key | source |
| --- | --- | --- |
| 44.0 ± 3.2 core-s (persistent), 53.0 ± 2.9 (fresh process) | `headline.old_ew_persistent(_se)`, `headline.old_ew_syscall(_se)` | `REF/summary.json` `point_sets.mc200.summary.w_plus_z_by_stratum.population_weighted_mean.{persistent,syscall}.cpu_s` and `.bootstrap.cpu_s.se` (= `OLDC/SUMMARY.md` lines 116, 119, 121) |
| kernel cleared after every request about 8.5 % faster | `headline.old_ew_clearcache_ratio` | `REF/summary.json` `comparisons.clear_cache.bulk_per_clearcache.sum_ratio` = 1.0852 (`OLDC/SUMMARY.md:222`) |
| 0.1986 (all rows, merged code, 12 threads) | `headline.new_ew_full` = `ew_table_full.log.cpu_per_row` | `VEW2/table/full.log:8` (5793.7 s process CPU / 29,175 rows, 527.6 s wall) |
| 0.2191 (all rows, pre-merge build, 14 threads) | `headline.new_ew_full_premerge` = `ew_table_full_premerge.log.cpu_per_row` | `EW2/table/final_legacy.log:9` (6391.5 s / 29,175 rows) |
| 0.3395 (6000 random rows, shipped bank, merged code) | `headline.new_ew_shipped` | `VEW2/table/shipped_tight.log:8` (rows `random:6000:23`) |
| ×222 / ×267; ×201 / ×242; ×130 / ×156 | `headline.speedup_ew_{persistent,syscall}`, `..._premerge`, `..._shipped` | 44.018 and 53.011 divided by 0.1986, 0.2191 and 0.3395 |
| 49.1 ± 1.6, 56.1 ± 1.7 (top, reset grid) | `headline.old_top_*` | `REF/summary.json` `...mc200.summary.top_by_stratum.population_weighted_mean` (= `OLDC/SUMMARY.md:134-139`) |
| 2.296 × 10^-5 (HEFT + top loop, 1 thread) | `headline.new_top` = `toploop_perf.t1_cpu_us` × 1e-6 | `WORK/core2/perf1.log:10` ("threads 1: ... median CPU 22.96 core-us/point"; process CPU, median of the three runs on lines 7-9; `tests/matrix_element_performance.rs:108-119`); build before c7aae52 (above). This is the CPU time of the whole matrix-element layer with the top-loop and HEFT terms at the 1e-5 target, an upper bound on the top loop alone |
| ×2.1 × 10^6 persistent | `headline.speedup_top_persistent` | 49.094 / 2.296e-5 |
| 44.9 ± 3.2 s wall (persistent) | `headline.old_ew_persistent_wall(_se)` | `REF/summary.json` `...population_weighted_mean.persistent.wall_s`, `.bootstrap.wall_s.se` |
| ≈ 0.21 s one-core wall clock (estimate) | `headline.new_ew_one_core_estimate` | 0.1986 × 1.0344 (`bench.t1_wall_over_cpu` = 52.55 s wall / 50.8 s CPU, `EW2/bench/threads1.log:4`); Section 4 below |
| median 1.67e-15, max 5.56e-6 | `ew_table_full.log.deviation` | `VEW2/table/full.log:10` (identical in `EW2/table/final_legacy.log:11`) |
| KeepTU: 0.87 % of rows 0-2999 above 1e-5 | `v_table_tu.above_1e-5`, `.rows` | 26 / 3000 from `VEW2/table/tu3000.tsv` |
| 340 MiB per fresh process | `old.mc200_timing.syscall.W.rss.median` | `REF/summary.json` `...mc200.summary.timing.syscall.W.max_rss_mb.median` (MiB; = `OLDC/SUMMARY.md:82`) |
| 3,375 MiB persistent after 50 requests | `old.runs.mc200_per.kernels.final_max_rss_mb.median` | `REF/summary.json` `point_sets.mc200.runs[name=mc200_per].kernels` (MiB; = `OLDC/SUMMARY.md:99`); 50 = `requests_per_kernel.median` |
| 311 MiB (1 thread, 400 rows), 2,016 MiB (12 threads, merged code), 2,685 MiB (pre-merge, 14 threads) | `bench.t1.peak_mib`, `ew_table_full.log.peak_mib`, `ew_table_full_premerge.log.peak_mib` | 325.853184 MB (`EW2/bench/threads1.json`, = `threads1.log:8`), 2114 MB (`VEW2/table/full.log:8`) and 2815 MB (`EW2/table/final_legacy.log:9`), converted to MiB |
| 29,175 | (fixed) | rows of `TABLE`, asserted in `reduce.py` (`table_strata`) |
| commit `ba601522`, PRs #33-#35, REQUEST_CHANGES | (text) | `$PP_HJ_WORKSPACE/SCRATCHPAD/wt/rustflow-perf` `git log -1` = `ba601522`; `WORK/rustflow4/reviews/pr3{3,4,5}-gemini.md:2-3` |
| 7 s projection build | (text, rounded) | `ranges.projection_build_s` (6.66-7.65 s, see Section 4.5) |
| core3 + api merged after 8a2eea1 in 5cf5c73 | (text) | `git log --date=iso 8a2eea1..integration`: 5c136d3 (core3) and 5cf5c73 (api), both 10:08:14 UTC |

## 1 Setup

| printed | key | source |
| --- | --- | --- |
| 2 × AMD EPYC 9754 128-Core Processor, 256 cores, 384 logical CPUs, 8 NUMA nodes | `machine.*` | `/proc/cpuinfo` (model name, physical id, cpu cores, processor count) and `/sys/devices/system/node/node*` read by `reduce.py`. `lscpu` agrees: Socket(s) 2, Core(s) per socket 128, CPU(s) 384 (on-line 0-383), NUMA node(s) 8; 256 distinct (socket, core) pairs. Its "Thread(s) per core: 2" is the maximum, not every core exposes a second thread (2 × 128 × 2 would be 512) |
| 1.11 TiB, MemTotal 1,188,445,264 kB | `machine.mem_total_kb`, `.mem_total_tib` | `/proc/meminfo` |
| load 160 to 293 (old, at the start of each run) | `old.load_1min_start` | min/max of `host.loadavg[0]` over all runs in `REF/summary.json` (`OLDC/RUNS.md:4` says "between 160 and 300") |
| load 78.6 to 163 (EW runs) | `ranges.new_load_1min` | min/max of the 1-minute load in every `uptime` line of the EW logs listed under `load_logs` (the table runs of both builds, the four bench logs, `VEW2/table/{soft_1e-12,tu3000}.log`, `VEW2/cal100.log`); min `VEW2/table/full.log:1`, max `VEW2/table/soft_1e-12.log:1`; no readings during the runs |
| load 174.8 (HEFT + top timing) | `toploop_perf.load` | `WORK/core2/perf1.log:6` |
| plugin revision, MG5_aMC 2.7.3 | (text) | `REF/mc200.json` `old_code.plugin`; `$PP_HJ_WORKSPACE/SCRATCHPAD/old_impl/higgsew_zip/aschweitzer-higgsew-b117233073e7/README.md:10` |
| Mathematica 15.0.1 for Linux x86 (64-bit) (July 2, 2026) | `old.mathematica_version` | `REF/kernel_startup.json` `mathematica_version` |
| `8a2eea1` (2026-11-28 07:28 UTC), `918a020`, `c7aae52` | (text) | `git log -1 --format=%ci 8a2eea1` in the pp_hj repository; `REP/impl_ew2.md:54-55`; `REP/impl_core2.md:50`; both commits are ancestors of 8a2eea1 |
| RustFlow `8a084e10`, patch to `ba601522` | (text) | `Cargo.toml` (`symbolica-amflow` rev and `[patch."https://github.com/alphal00p/RustFlow"]`); `git log -1` in the patched worktree |
| Symbolica 3.0.2 `4b15efef`, FeynKIT `bbe81189`, OneLoopMaster `a4b16f70`, rustred `7142e80e` | `lock.*` | `Cargo.lock` (`source = ...#<commit>` of `symbolica`, `feynkit-model`, `oneloop`, `rustred`); version 3.0.2 from `Cargo.toml` |
| rustc 1.99.1 | (text) | `rustc --version` on the host at the time of writing (not recorded by the build logs) |
| 1,177 records per family, 14,887,432 B | `banks.shipped_records`, `banks.shipped_bytes` | `data/cache/MANIFEST.json` `files[].records`; file sizes of `data/cache/{planar,nonplanar}.pphj` |
| full-grid banks within the certified errors, values rounded 24 bits below each record's error, rounding added to the stored error | (text) | `REP/impl_cache.md:11` |
| 32,689 / 32,687 records, 395,335,491 B | `banks.legacy_records`, `banks.legacy_bytes` | `data/cache/GRID_MANIFEST.json` `files[]` (then `LEGACY_MANIFEST.json`); sizes of `WORK/cache/legacy_{planar,nonplanar}.pphj` (169,015,735 + 226,319,756 B, also `REP/impl_cache.md:8`) |
| 8 kernels, 200 points, 6 strata, 10,000 replicates, 700 s | (text) | `OLDC/RUNS.md:8`; `benchmarks/points/mc200.json` (`strata`); `REF/summary.json` (`bootstrap.replicates`, `old_time_limit.limit_s`) |
| W+Z kernel not cleared; top-loop reference with `--clear-cache` | (text) | `OLDC/RUNS.md:16, 19` (`mc200_per` without, `mc200_top_per` with `--clear-cache`) |
| 8.8 % process over engine CPU (13.9 % pre-merge) | `ew_table_full.process_over_engine`, `ew_table_full_premerge.process_over_engine` | 5793.7 s (`VEW2/table/full.log:8`) / 5327.24 s (sum of `cpu_w + cpu_z` in `VEW2/table/full.tsv`) - 1; 6391.5 s (`final_legacy.log:9`) / 5609.99 s (`EW2/table/final_legacy.tsv`) - 1 |
| 1, 4, 12, 14, 16 threads | (text) | thread counts in the log headers listed above |
| Table 1 (runs) | `runs` | "Runs and code versions" above |

## 2 Physics scope and conventions

| printed | source |
| --- | --- |
| 50 rational coefficients (top loop) | `transcribed.toploop_coefficients`: `REP/impl_toploop.md:4` |
| 48 planar, 61 non-planar masters | `masters`: `data/gg_hg/integral-systems.json:21` and `:9435` (`dimension`) |
| four crossings (s,u), (s,t), (u,t), (t,s); 7 transports per boson, 14 for W+Z | `OLDC/REFERENCE.md:148`; `transcribed.transports_per_boson`: `REP/impl_ew.md:2` |
| 8 helicity configurations | `REP/impl_core.md:15-17` |
| aEW^-1 = 132.2319487142026, mW = 80.385; old card 132.2319, mW = 80.38499404477372 | `OPS/COORDINATOR_STATE.md:35`; `REP/impl_core.md:61`; `REF/mc200.json` `old_code.parameters_for_matrix_elements` |
| target 1e-5 (user-settable) | `OPS/COORDINATOR_STATE.md:36`; `REP/impl_core2.md:29` |
| amplitude tolerance 1e-6 | `REP/impl_ew2.md:17`, table line 113 |
| double-double 106 bit; MPFR when digits + guard > 27 | `REP/impl_ew2.md:8`; `REP/impl_rustflow-perf.md:7` |
| top-loop ladder binary64, double-double, MPFR 256/512/1024 | `REP/impl_toploop.md:6`; `REP/impl_core2.md:20` |
| snapping tolerance 1e-4, ratios 13074/5399 and 14631/7775 | `transcribed.old_snap_tolerance`: `OLDC/README.md:245-246` |

## 3 Validation

The per-row deviations of the merged-code table runs (VEW2) and of the pre-merge runs (EW2) are identical: `reduce.py`
asserts equal `deviation` columns row by row for the full table, and equal `(row, deviation, met)` sets for the 2000-row
and 6000-row runs.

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
| full table (merged code): 29,175; 1.67e-15 / 1.74e-12 / 5.56e-6; 1 unmet; 0 above 1e-5 | `ew_table_full.log.*`, `ew_table_full.above` | `VEW2/table/full.log:10`; counts from `VEW2/table/full.tsv` (column `deviation`) |
| same, pre-merge build: 1.67e-15 / 1.74e-12 / 5.56e-6 | `ew_table_full_premerge.log.deviation` | `EW2/table/final_legacy.log:11`; per-row identity asserted |
| 1e-10: 2000 rows; 1.67e-15 / 6.88e-13 / 6.95e-10; 3 unmet, rows 2733, 12038; s - mH^2 = 0.016 and 0.10 GeV^2 | `ew_table_tight.*` | `VEW2/table/shipped_tight.log:24` (second run); unmet rows = rows with `met = 0` in `VEW2/table/tight2000.tsv`, `unmet_s_minus_mh2` from its `s` column (identical in `EW2/table/tight_legacy.{log:12,tsv}`). Note: `REP/impl_ew2.md:208` says "both at s-mH^2 < 0.1 GeV^2"; the raw value for row 12038 is 0.1004 GeV^2 |
| shipped: 6000 rows; 1.67e-15 / 1.15e-12 / 4.31e-8; 0 unmet | `ew_table_shipped.*` | `VEW2/table/shipped_tight.log:10` (first run); `met` column of `VEW2/table/shipped6000.tsv` (identical in `EW2/table/shipped_random.{log:10,tsv}`) |
| KeepTU rows 0-2999: 2.86e-8 / 7.90e-6 / 4.57e-2; 26 above 1e-5 | `v_table_tu.*` | computed from `VEW2/table/tu3000.tsv` (same as `VEW2/table/tu3000.log:4,6`) |
| same rows KeepST: 1.78e-15 / 4.39e-12 / 4.67e-9; 0 above | `v_table_tu.keepst_same_rows*` | rows 0-2999 of `VEW2/table/full.tsv` |
| mc200 vs fresh old-code runs: 200; 4.44e-15 / 5.83e-10 / 1.93e-9; 5 above 1e-10 | `paired.new_dev_reference*` | abs(`me_new` of `VEW2/table/full.tsv` at row = id / `REF/mc200.json` `results[].matrix_elements.ew_heft` - 1) for the 200 points |
| old table vs those runs: max 7.1e-10, median 5.6e-15 | `old.table_comparison` | `REF/summary.json` `...mc200.summary.table_comparison.all` (= `OLDC/SUMMARY.md:175`) |
| round 1: 13 points, max 1.67e-14 | `round1.*` | `VEW2/round1_points.log:1-26` (26 boson evaluations; max at the `s=1e6 t=-8.6e5 W` line) |
| root 6: 9 points, max 4.87e-12 over all points (collinear point r7, Z); 6 regular points 8.2e-16 | `root6.all_max`, `root6.regular_max`, `root6.regular_points` | `EW2/oracle/compare_shipped.log` (18 "max abs(value/old - 1)" lines; max at line 34, `s=4e6 ... Z`; regular = all except s=1.6e4, s=4e6 and t=-10); points `EW2/oracle/points.txt` |
| verifier root 6: 8 points, max 6.75e-4 over all points (q6 W, a suppressed component); 6 regular points 2.89e-15 | `v_root6.all_max_component`, `v_root6.regular_max_component` | `VEW2/probe_oracle_legacy.log:1-16` (q6 W line 11) |
| counts in the table labels: 13 round-1 points, 9 points / 18 old runs, 8 points / 16 old runs | `round1.evaluations`/2, `root6.points`, `root6.evaluations`, `v_root6.points` | lines of the three logs above; 18 old-code runs = `EW2/oracle/r{1..9}_{w,z}.tmp`; verifier: `REP/verify_ew2.md:14` |
| check_sa "16 numbers" (eight per boson) | (text) | `OLDC/REFERENCE.md:128` ("values: eight strings"), W and Z |
| coordinates of the named points: soft s = 1.6e4, t = -150; t = -10 at s = 1e6; collinear u = -50 at s = 4e6; q6 s = 4e8 | (text) | `EW2/oracle/points.txt` (r5, r6, r7); `VEW2/probe_oracle_legacy.log:11` |
| 24-digit reference (worst rows); 22- and 20-digit references (q3, q6); 30-digit seeds-only references; 24/22/20-digit calibration references, 300 rows × 2 bosons | (text) | `REP/impl_ew2.md:212-215`; `REP/verify_ew2.md:15-17`; `REP/impl_ew2.md:226-228` |
| 18 hardest soft rows | `v_soft_1e12.rows` | `VEW2/table/soft_1e-12.log:8` |
| Figure 1 | `data/ew_deviation_hist.csv` | histograms (0.25 dex) of the `deviation` columns of `VEW2/table/full.tsv` (all rows; rows 0-2999), `VEW2/table/tu3000.tsv`, `VEW2/table/shipped6000.tsv`, `VEW2/table/tight2000.tsv` (unchanged from the pre-merge files, the deviations being identical); 679 = rows with deviation exactly 0. Caption (b): KeepTU vs unsnapped 1.6e-7 (W, old card) and 2.7e-9 (Z) from `VEW2/probe_snapcheck2.log`, so the bulk of the outline mixes both snapping errors |

### Text of 3.3-3.5

| printed | key | source |
| --- | --- | --- |
| 85 above 1e-10, 8 above 1e-8, 1 above 1e-6 | `ew_table_full.above` | `VEW2/table/full.tsv` |
| of the 85: all 85 with min(abs t, abs u)/s < 1e-3, 78 with (s - mH^2)/s < 1e-2 | `ew_table_full.above_1e-10_small_tu`, `.above_1e-10_soft` | `VEW2/table/full.tsv` (`s`, `t`, `u`, `deviation`) |
| ranks 2-10 and 12 checked; rank 11 = row 25222 (8.65e-9) not checked; rank 1 = row 6634 (hand-written) | `worst_check.*` | ranks of the rows of `EW2/table/worst_rows.log:7-16` among the largest deviations of `VEW2/table/full.tsv` (`ew_table_full.worst`), asserted in `reduce.py`; "too slow": `REP/impl_ew2.md:49, 215, 345` |
| nine rows 8.3e-9 to 6.8e-8 (below estimates); row 21226: 2.61e-9 vs reference, 1.99e-8 vs old | `worst_rows` | `EW2/table/worst_rows.log:7-16` (24-digit reference: `REP/impl_ew2.md:215`); "nine" and "row 21226" are written by hand |
| 18 hardest rows at 1e-12: nine 4.27e-13 to 3.54e-11; 21226 1.73e-8; 6634 6.83e-6; 25222 8.65e-9 with Z estimate 6.96e-9 (unmet); "Two rows stay undecided" (hand-written) | `v_soft_1e12.*` | `VEW2/table/soft_1e-12.tsv` (columns `deviation`, `err_z`, `met`); interpretation `REP/verify_ew2.md:88` |
| root 6: t = -10 point 7.71e-15; soft point vs old 1.01e-13 (W), 4.76e-13 (Z); vs the precise reference pp_hj 1.0e-13 / 4.7e-13, old code 1.5e-15 / 6.8e-15, Gram 7.20e-16 / 2.45e-16; collinear point: old code 4.32e-12 / 4.33e-12, pp_hj 5.75e-13 / 6.73e-13 (6.4-7.5 times less), Gram 4.4e-19 / 1.5e-18 | `root6.t10_max_component`, `root6.precise.{soft,collinear}.{W,Z}.*`, `root6.collinear_old_over_ours` | `EW2/oracle/compare_shipped.log:13-14, 19-21, 26-29, 34-35` ("pp_hj vs precise: Gram norm ..., largest component ...; old code vs precise: largest component ...") |
| q3 2.2e-14 (22-digit reference sides with pp_hj), q6 7.14e-12 (undecided); q6 component 6.8e-4 (W), 3.6e-4 (Z) | `v_root6.q3_gram`, `.q6_gram`, `.q6_max_component`, `.q6_max_component_z` | `VEW2/probe_oracle_legacy.log:5-6, 11-12`; `REP/verify_ew2.md:15-16` |
| KeepTU: 26 of 3000 (0.87 %), max 4.57e-2 at row 1820, median 2.86e-8 | `v_table_tu.*` | `VEW2/table/tu3000.tsv` |
| unsnapped check: rows 1332, 1820, 2298, 2776; KeepTU 1.60e-7 to 1.65e-7; KeepST up to 0.136 (row 1820) | `snap_summary.*` | `VEW2/probe_snapcheck2.log:1,4,7,10` ("W legacy" lines) |
| cost of the unsnapped evaluation: 0.4-0.8 CPU-s at rows 2298, 2776, 1332 against KeepTU 0.43-0.76 s; row 1820: 9.2 s (W) and 19.5 s (Z), KernelEscalated, against KeepTU 0.88 s and 7.3 s; "about ten times more for W" (hand-written) | `snap_summary.unsnapped_cpu_other_rows`, `.keeptu_cpu_other_rows`, `.row1820_*` | `VEW2/probe_snapcheck2.log:1-12` ("unsnapped rung ... cpu"); KeepTU: `cpu_w`, `cpu_z`, `rung_*` of rows 1332, 1820, 2298, 2776 in `VEW2/table/tu3000.tsv`. Note: `REP/verify_ew2.md` summarises "0.4-0.8 CPU-s", which holds only at the three rows other than 1820 |
| u shift 2.3e-3 GeV^2 | `transcribed.verify_ew2_keepst_u_shift_gev2` | `REP/verify_ew2.md:20` |
| abs(u) 0.0046 to 15.6 GeV^2 at the 26 rows | `v_table_tu.bad_abs_u_*` | `u` column of the 26 rows above 1e-5 in `VEW2/table/tu3000.tsv`. Note: `REP/verify_ew2.md:20` says "1e-3 to 1 GeV^2" for the four checked rows; the raw table gives this wider range for all 26 |
| default card: 8.06e-10 (W), 2.74e-9 (Z) at row 1820; row 2298 Z estimate 7.5e-11 vs 2.68e-9 | `snap_summary.*` | `VEW2/probe_snapcheck2.log:2,3,6` |
| row 6634: s - mH^2 = 0.0462 GeV^2, u = -1.26e-6, Z estimate 8.07e-2, deviation 5.56e-6 | `ew_table_full.unmet_rows[0]` | `VEW2/table/full.tsv` row 6634 (`s`, `u`, `err_z`, `deviation`; mH = 125.09). Note: `REP/impl_ew2.md:201` says s - mH^2 = 0.035 GeV^2; the raw TSV value is used |
| binary64 u ~1e-6 relative input error | (text) | `REP/verify_ew2.md:88` |
| calibration: 600; 0.0136 / 0.0279; 99 % 0.216 / 0.228; max 0.514 at both; true max 7.6e-10; 83 of 600 skipped in the run before | `calibration`, `calibration_previous_skipped` | `EW2/calibration/cal300b.log:6-12`; `EW2/calibration/cal300.log:6`; code version: "Runs and code versions" above |
| verifier 200 evaluations, max 0.30 | `v_calibration`, `transcribed.kclass_cal_points_verifier` | `VEW2/cal100.log:10`; count `REP/verify_ew2.md:78` |
| seeds-only: 17 points, 1.6e-16, ratio 0.13 | `transcribed.verify_ew2_seeds_*` | `REP/verify_ew2.md:17` |

## 4 Timing

| printed | key | source |
| --- | --- | --- |
| Figure 2 values | `headline.*` | as on the title page; W+Z+top sums `old_sum_persistent` = 44.018 + 49.094, `new_sum` = 0.1986 + 2.296e-5 (×469) |
| Figure 2 ticks: growing grid ≤ 19.6 s (top), ≤ 63.6 s (W+Z+top); speed-ups ≤ ×0.9 million (in the text ≤ ×8.5 × 10^5) and ≤ ×320 | `headline.old_top_persistent_grow`, `.old_sum_persistent_grow`, `.speedup_top_grow`, `.speedup_sum_grow` | 49.094 / 2.503 (`old.comparisons.hj1l_grow.sum_ratio`, `REF/summary.json`; "at least 2.5 times cheaper, less still later": `OLDC/README.md:343-347, 382-387`); 44.018 + 19.61 = 63.63; 63.63 / 0.1986 |
| Figure 2 caption: pre-merge 0.2191 | `headline.new_ew_full_premerge` | `EW2/table/final_legacy.log:9` |
| 0.3395 (pre-merge 0.3414) | `headline.new_ew_shipped`, `.new_ew_shipped_premerge` | `VEW2/table/shipped_tight.log:8`; `EW2/table/shipped_random.log:8` |
| 0.127 (1 thread, 400 random rows), marked "not used" | `headline.new_ew_t1` = `bench.t1.core_s_per_point` | `EW2/bench/threads1.log:4` |
| 54.7 ± 3.0 s wall (fresh process) | `old.wz_weighted.syscall.wall_s`, `.bootstrap.wall_s.se` | `REF/summary.json` |
| ≈ 0.21 s wall per point, one core (estimate; ≈ 0.23 s pre-merge) | `headline.new_ew_one_core_estimate`, `..._premerge` | 0.1986 × 1.0344 = 0.2054 and 0.2191 × 1.0344 = 0.2266 |
| one-thread sample paragraph: largest row 1.13 s; 120 rows above 1.2 s carry 31.5 % of the engine CPU; mean without them 0.126 s; same 400 rows 0.123 engine-s in the full run vs 0.183 for all rows; 0.127 / 0.125 / 0.132 core-s on 1 / 4 / 16 threads; 36 % below; wall over CPU +3.4 % (52.55 s vs 50.8 s); 1-16 thread spread 5 % | `bench.t1.engine_cpu.max`, `ew_table_full.tail_*`, `.mean_without_tail`, `bench_samples.t1_400.*`, `bench_samples.full_engine_mean`, `bench.t{1,4,16}.core_s_per_point`, `bench_samples.t1_400.process_cpu_below_full`, `bench.t1_wall_over_cpu` | `EW2/bench/threads1.log:4-5`; `VEW2/table/full.tsv` (engine CPU of every row; the 400 rows of `random:400:21` located there); `EW2/bench/threads.log:4,12`; 1 - 0.1270 / 0.1986; 0.1316 / 0.1254 - 1 |
| top loop 2.296e-5 core-s (1 thread, build before c7aae52), 2.708e-5 (16 threads); at c7aae52 2.365e-5 and 2.502e-5 | `toploop_perf.t1_cpu_us`, `.t16_cpu_us`, `toploop_perf_verifier.t1_cpu_us` | `WORK/core2/perf1.log:10, 14` (process CPU, median of three runs, `tests/matrix_element_performance.rs:108-119`); `WORK/verify-core2/perf.log:6, 19` |
| ×2.1 × 10^6 / ×2.4 × 10^6 (top loop, persistent / fresh) | `headline.speedup_top_persistent`, `.speedup_top_syscall` | 49.094 / 2.296e-5; 56.147 / 2.296e-5 |
| top loop wall s, one thread: 2.232e-5 provider alone (first tolerance 2.5e-6, one run); 3.734e-5 at tolerance 1e-10 | `headline.new_top_provider_wall` = `toploop_perf.provider_alone_us` × 1e-6; `toploop_stab.t_default_us` | `WORK/core2/perf1.log:15` (`Instant` wall clock of a single run, `tests/matrix_element_performance.rs:153-176`); `WORK/core2/stabfull.log:32` (`Instant`, `tests/top_loop_stability.rs:262-283`) |
| HEFT 1.85e-7 wall s, one thread | `toploop_perf.heft_pc_us` | `WORK/core2/perf1.log:15` (`Instant`, `tests/matrix_element_performance.rs:162-176`) |
| 95 % interval 38.5-50.9 | `old.wz_weighted.persistent.bootstrap.cpu_s.ci95` | `REF/summary.json` |
| 0.84-1.14 | `transcribed.old_run_to_run_*` | `OLDC/README.md:403` |
| start-up 1.3 s (W, Z, top) | `old.syscall_boot` | `REF/summary.json` `...mc200.summary.timing.syscall.{W,Z,top}.kernel_boot_s.median` |
| 3.55 s script minus persistent | `old.comparisons.syscall_overhead.mc200_sys...median` | `REF/summary.json` `comparisons.syscall_overhead.mc200_sys` (= `OLDC/SUMMARY.md:219`) |
| 5-6 s fresh installation | `transcribed.old_fresh_install_extra_wall_*` | `OLDC/README.md:225-226` |
| ageing paragraph: 160 bulk evaluations 8.5 % less with `ClearSystemCache[]`, identical digits; about 40.6 core-s and ×204; 1.1 standard errors; top loop 1.36 on 68 evaluations | `old.comparisons.clear_cache.bulk_per_clearcache.{n_common_ok,sum_ratio}`, `headline.old_ew_persistent_cleared_estimate`, `headline.speedup_ew_persistent_cleared_estimate`, `old.comparisons.clear_cache.mc200_top_per.{sum_ratio,n_common_ok}` | `REF/summary.json` (`OLDC/SUMMARY.md:222-223`); 44.018 / 1.0852 = 40.56; 40.56 / 0.1986; (44.018 - 40.56) / 3.164 |
| 2.5 times less (growing grid; system-call mode, about 25 earlier calls per grid) | `old.comparisons.hj1l_grow.sum_ratio` | `REF/summary.json` (2.503, `note`: "one-loop script, system-call mode"); "about 25" (hand-written) `OLDC/README.md:343-347` |
| Table 2 (strata) | `strata`, `paired` | `data/strata.csv`; old: mean of `user_s + sys_s` (W + Z, persistent) per stratum from `REF/mc200.json` (equals `OLDC/SUMMARY.md:110-115`); pp_hj: mean `cpu_w + cpu_z` of `VEW2/table/full.tsv` over the sampled rows and over all rows of the stratum (strata of every row recomputed with the code of `OLDC/make_points.py` from `TABLE`; counts asserted equal to `benchmarks/points/mc200.json`) |
| 0.139 ± 0.013; ratio 317, 95 % 254-383; per-point median 299, min 27.1, max 1,735 | `paired.*` | stratified bootstrap in `reduce.py` with the RNG sequence of `OLDC/collect_reference.py` (seed 20261128, 10,000 replicates); asserted to reproduce the committed old-code SE 3.164 |
| deep threshold 1.60 vs 4.37 (411 rows) | `strata[2]` | as Table 2 |
| Figure 3 | `data/mc200_paired.csv` | per-point `old_cpu_persistent` and `new_engine_cpu` (`VEW2/table/full.tsv`) |
| distribution table, old rows | `old.mc200_timing.{persistent,syscall}.W+Z.cpu` | `REF/summary.json` `...mc200.summary.timing.<mode>.W+Z.cpu_s` |
| distribution table, pp_hj rows | `paired.new_cpu`; `ew_table_full.log.engine_cpu`; `ew_table_shipped.log.engine_cpu`; `bench.t1.engine_cpu` | `VEW2/table/full.tsv` (200 rows); `VEW2/table/full.log:9`; `VEW2/table/shipped_tight.log:9`; `EW2/bench/threads1.log:5` |
| 142 rows above 1 s, 34 above 10 s, top 300 use 34 % | `ew_table_full.rows_over_1s`, `.rows_over_10s`, `.top300_cpu_share` | `VEW2/table/full.tsv` |
| old failures under 700 s per W+Z: 2 of 200, 7 of 100 | `old.failures_700_wz` | `REF/summary.json` `old_time_limit.persistent.per_w_plus_z_matrix_element.n_above` (mc200, scan) |
| Figure 4 | `data/ew_cpu_hist.csv`, `ew_table_full.engine_cpu` | 0.1-dex histogram of `cpu_w + cpu_z` of `VEW2/table/full.tsv`; median/mean/99 %/max from the TSV (match `VEW2/table/full.log:9`) |
| Figure 4 caption: 41 rows above 3 s, 39 with (s - mH^2)/s < 1e-4; exceptions row 1820 (9.1 s, softness 0.23, min(abs t, abs u)/s 2e-7) and row 25207 (3.1 s, 8.3e-4, 2e-8) | `ew_table_full.rows_over_3s`, `.over_3s_not_soft` | `VEW2/table/full.tsv` (`s`, `t`, `u`, `cpu_w`, `cpu_z`) |
| Table 4 (softness) | `softness`, `data/softness.csv` | `VEW2/table/full.tsv` binned in (s - mH^2)/s, mH = 125.09 GeV; "escalated" = rows with `escalations > 0` |
| threads table | `bench.t1`, `bench.t4`, `bench.t16`, `bench.tol6`, `bench.shipped1500`, `ew_table_full.log`, `ew_table_full_premerge.log` (`cores_busy` = process CPU / wall) | `EW2/bench/threads1.log:4,8`; `EW2/bench/threads.log:4,8,12`; `EW2/bench/tolerances.log:4,8`; `EW2/bench/shipped.log:4,8`; `VEW2/table/full.log:8`; `EW2/table/final_legacy.log:9`; peaks in MiB from `EW2/bench/{threads1,threads,tol6,shipped}.json` `peak_mb` |
| 4-thread peak "not measured" (footnote; process peak 1,202 MiB) | `bench.t4.peak_is_process_peak_after_16_threads` | `EW2/run_bench.sh:7` (`threads=16,4` in one process); `EW2/bench/threads.log:16-17` (peak 1260 MB, 1166 MiB resident before the 4-thread batch); identical `peak_mb` 1260.11392 for both lines of `EW2/bench/threads.json` |
| 4 tail rows in the 1500-row sample | `bench_samples.tol6_1500.tail_rows` | rows of `random:1500:41` above 1.2 s in `VEW2/table/full.tsv` |
| speed-up 4.1 and 15.2 | `bench.speedup_4`, `.speedup_16` | 52.55 / 12.79, 52.55 / 3.45 s |
| super-linear 4.1: wall over CPU +3 % on 1 thread; 3.92 cores busy and 1 % less CPU on 4 threads | `bench.t1_wall_over_cpu`; `bench.t4.process_cpu_s / bench.t4.wall_s`; 1 - `bench.t4.process_cpu_s / bench.t1.process_cpu_s` | `threads1.log:4` (52.55 s wall, 50.8 s CPU); `threads.log:12` (12.79 s wall, 50.2 s CPU) |
| "The two full-table runs": chunks of 8 points per thread, 112 rows on 14 threads; 34 rows above 10 engine-s, up to 94 s; 3.8 of 14 cores busy (27 %); chunk model 1,389 s of 1,685 s, balanced 401 s; 11.0 of 12 (92 %); 9 % lower CPU (0.1986 vs 0.2191); 25 % lower peak (2,016 vs 2,685 MiB); load 78.6-109 vs 110-149; 2000 rows at 1e-10: 0.7128 core-s and 1,589 MiB vs 0.8902 and 2,815 MiB; 2.4 of 14 cores; slowest 89 engine-s | `ew_table_full_premerge.{chunk_rows,rows_over_10s,chunk_model_wall_s,balanced_wall_s,log.*}`, `ew_table_full.log.*`, `ew_table_tight.log.*`, `ew_table_tight_premerge.log.*` | `git show e223ede -- crates/pp_hj/src/ew/engine.rs` (removed `CHUNK_PER_THREAD = 8`, `MIN_CHUNK = 16`, chunk loop); W and Z asked one after the other: `crates/pp_hj/src/matrix_element.rs:1921-1925` at 8a2eea1 (loop over the contributions in `Run::start`). Model in `reduce.py` (rows in table order, chunks of 112, sum over the W and Z columns of max(slowest row, chunk sum / 14)) from `EW2/table/final_legacy.tsv`; logs `VEW2/table/full.log:1,8,19`, `EW2/table/final_legacy.log:1,9,16`, `VEW2/table/shipped_tight.log:22-23`, `EW2/table/tight_legacy.log:10` (2952 MB) |
| bit-identical 1 vs 16 threads | (text) | `REP/impl_ew2.md:27`; `REP/verify_ew2.md:106-108` |
| 44.9 s divided by N; 2 to 4 GiB per kernel | `headline.old_ew_persistent_wall`; `transcribed.old_kernel_rss_gb_*` | `REF/summary.json`; `OLDC/README.md:374-375` (its "GB" comes from MiB values, `vm_hwm_mb` p10 2,450 to max 4,227 MiB, `REF/summary.json` `comparisons.clear_cache.bulk_per_clearcache.memory_as_is`) |
| one-off: 2.17 / 3.38 / 3.11 s CPU | `old.check_sa_one_off` | `REF/summary.json` `...check_sa.summary.timing.persistent.<ch>.first_request_one_off.cpu_s.median` |
| 1.1 % (preload) | `old.comparisons.preload.sum_ratio` | `REF/summary.json` (1.0108) |
| projection 6.66-7.65 s; systems 0.51-0.65 s; kernels 0.017-0.022 s; index 0.26-0.32 s / 0.010-0.011 s; total 7.32-8.79 s | `ranges.*` | `EngineLoadTimes` and "load ... s wall" in the log headers of the table runs of both builds (`VEW2/table/{full,shipped_tight}.log`, `EW2/table/{final_legacy,tight_legacy,shipped_random}.log`) and of every block of `EW2/bench/{threads1,threads,tolerances,shipped}.log` (minimum systems 0.514 s: 4-thread block of `threads.log:11`; minimum legacy index 0.261 s: `tolerances.log:11`; shipped index 0.0101 s `VEW2/table/shipped_tight.log:6` to 0.0113 s `EW2/bench/shipped.log`); the projection minimum and the total exclude the second block of `threads.log`, which reuses the evaluator (1.45 µs, load 0.91 s) |
| 2,470 coefficients | `transcribed.projection_coefficients` | `REP/impl_ew2.md:11` |
| Parameters 93-205 ms; top-loop evaluator 218-222 µs | `transcribed.params_first_ms_*`, `ranges.toploop_new_us` | `REP/impl_core.md:286`; `REP/impl_core2.md:180` (218 µs) and `WORK/core2/all3.log:352` (222.04 µs) |

## 5 Memory (all MiB)

| printed | key | source |
| --- | --- | --- |
| W 340 (868), Z 340 (966), top 649 (1,222) | `old.mc200_timing.syscall.{W,Z,top}.rss` | `REF/summary.json` `...timing.syscall.<ch>.max_rss_mb` (MiB; = `OLDC/SUMMARY.md:82-85`) |
| memory in use (`MemoryInUse[]`) grows 23.1 MiB/request (mean 63.4); peak RSS 3,375 after 50 requests (max 4,227) | `old.comparisons.clear_cache.bulk_per_clearcache.growth_per_request_as_is_mb`; `old.runs.mc200_per.kernels.final_max_rss_mb` | `REF/summary.json` (MiB); growth from `mem_in_use_bytes` (`OLDC/collect_extra.py:92-102`), peak RSS from `final_max_rss_mb` |
| cleared 358 / 502 | `...memory_cleared.vm_hwm_mb` | `REF/summary.json` (MiB) |
| 311 (240 resident before), 1,202 (16 threads; 4 threads not measured separately) | `bench.t1.peak_mib`, `.rss_before_mib`, `bench.t16.peak_mib` | 325.853184 MB (`EW2/bench/threads1.json`; log `threads1.log:8-9`); 1260.11392 MB (`EW2/bench/threads.json`; log `threads.log:8`) |
| 1,091, 1,310, 2,032 | `bench.tol{6,8,10}.peak_mib` | 1144.086528, 1373.802496, 2131.124224 MB (`EW2/bench/tol{6,8,10}.json`; log `tolerances.log:8,16,24`) |
| full table 2,016 (merged code, 12 threads); 2,685 (pre-merge, 14 threads) | `ew_table_full.log.peak_mib`, `ew_table_full_premerge.log.peak_mib` | 2114 MB (`VEW2/table/full.log:8`); 2815 MB (`EW2/table/final_legacy.log:9`) |
| 2000 rows at 1e-10: 1,589 (merged code); 2,815 (pre-merge) | `ew_table_tight.log.peak_mib`, `ew_table_tight_premerge.log.peak_mib` | 1666 MB (`VEW2/table/shipped_tight.log:22`); 2952 MB (`EW2/table/tight_legacy.log:10`) |
| 817 (214 before) | `bench.shipped1500.peak_mib`, `.rss_before_mib` | 856.690688 MB (`EW2/bench/shipped.json`); `EW2/bench/shipped.log:8-9` |
| shipped 6000 rows: 888 (merged code); 992 (pre-merge) | `ew_table_shipped.log.peak_mib`, `ew_table_shipped_premerge.log.peak_mib` | 931 MB (`VEW2/table/shipped_tight.log:8`); 1040 MB (`EW2/table/shipped_random.log:8`) |
| HEFT + top 43 (1 thread), 62-95 (16 threads) | `toploop_perf.peak_mib_*` | `WORK/core2/perf1.log:7-9, 11-13` (VmHWM kB / 1024) |
| disk 14.2, 377 | `banks.shipped_mib`, `banks.legacy_mib` | file sizes / 2^20 |
| repeating a batch does not grow memory; MPFR transients hundreds of MiB per thread | (text) | `REP/impl_ew2.md:330`, `:362` |
| superseded run 11.8 GiB | `ew_table_superseded.peak_gib` | 12627 MB, `EW2/table/full_legacy.log:8` (02:34 UTC, 16 threads, an earlier commit; its 15 failed rows, line 13, show it is not the final code). Note: `OPS/COORDINATOR_STATE.md:56` labels "2.8 GB (shipped bank) / 12.6 GB (full legacy)"; the raw logs show 2,815 MB is the pre-merge full-grid run and 1,040 MB the pre-merge shipped-bank run, so the raw logs are used |

## 6 Precision control

| printed | key | source |
| --- | --- | --- |
| 1,915 rows (6.56 %) escalate | `ew_table_full.escalated_rows` | rows with `escalations > 0` in `VEW2/table/full.tsv` |
| 27,260 (93.4 %) with 2 projections; 1,824 (6.25 %) with 3-4; 91 with 5+ | `ew_table_full.projections*` | `projections` column of `VEW2/table/full.tsv`. Note: `REP/impl_ew2.md:318` says "5.2 % use 3-4" (that is the share with exactly 4); the raw count is used |
| 40 rows MPFR (149 bits) | `ew_table_full.mpfr_transport_rows` | rows with `bits_max > 106` (all 149) in `VEW2/table/full.tsv` |
| 29 rows, 49 of 58,350 estimates re-transported | `ew_table_full.kernel_escalated_*` | `rung_w`, `rung_z` columns (`KernelEscalated`) of `VEW2/table/full.tsv`; 49 also `VEW2/table/full.log:10` (50 in the pre-merge run, `final_legacy.log:11`) |
| checked transport never needed | (text) | no `Checked` rung in `VEW2/table/full.tsv`; `REP/impl_ew2.md:318` |
| 0.12 % escalation above 0.1 | `softness[0]` | 27 / 21,816 |
| 38 of 800; 170 of 3000 | `bench.t1.escalated`, `bench.tol6.escalated` | `EW2/bench/threads1.log:7`; `EW2/bench/tolerances.log:7` |
| tolerance table ("slowest point" = largest engine CPU per point; peaks in MiB) | `bench.tol6/8/10`, `bench.tol8_over_tol6`, `bench.tol10_over_tol6`, `ew_table_tight.log`, `ew_table_tight.over_full`, `ew_table_tight_premerge.*` | `EW2/bench/tolerances.log:4-5, 12-13, 20-21`, peaks from `EW2/bench/tol{6,8,10}.json`; `VEW2/table/shipped_tight.log:22-23` (peak 1666 MB = 1,589 MiB), 0.7128 / 0.1986; pre-merge `EW2/table/tight_legacy.log:10-11` (peak 2952 MB = 2,815 MiB), 0.8902 / 0.2191 |
| cosine above 0.9 | `transcribed.interference_cosine_min` | `REP/impl_ew2.md:354` |
| top loop: 21 of 29,175 (0.072 %) double-double | `toploop_perf.double_double_points`, `.points` | `WORK/core2/perf1.log:6-10` |
| 1,238 (4.2 %) double-double, 0 MPFR at 1e-10 | `toploop_stab.dd_points`, `.mpfr_points` | `WORK/core2/stabfull.log:29` |

## 7 Limitations

| printed | source |
| --- | --- |
| PR #33, #34, #35 REQUEST_CHANGES; Dyson counterexample 61.0, 75.67, 111.0; other majors | `WORK/rustflow4/reviews/pr33-gemini.md:2`, `pr34-gemini.md:3-25`, `pr35-gemini.md:2` (`transcribed.review_*`) |
| escalation budget 120 s; 557-662 s at u = -1e-4, s = 4e6 | `transcribed.escalation_budget_s` (`REP/impl_ew2.md:125`); `transcribed.verify_ew2_budget_wall_*` (`REP/verify_ew2.md:128`) |
| root-6 surface within a relative 1e-12 at s = 1e6: error after 72-79 s (shipped bank), 1.25 s with the earlier banks | `transcribed.root6_surface_fail_s_*`, `transcribed.root6_surface_legacy_s`: `REP/verify_ew2.md:27, 123, 168` |
| unlicensed abort from another thread; bisection about 3n | `REP/verify_ew2.md:26, 29` |
| one restricted thread per user; licence needed for parallel MC | `OPS/COORDINATOR_STATE.md:66` |
| coverage: (s - mH^2)/mH^2 = 1e-7 after 0.3-9.4 s; t = -1e-6 at s = 1e6 after 11-15 s; both banks | `transcribed.coverage_soft_fail_s_*`, `transcribed.coverage_t_fail_s_*`: `REP/verify_ew2.md:123` (times), `:228` (both banks) |
| core3 items; merged into integration after 8a2eea1 (5c136d3, 5cf5c73), not yet measured | `OPS/COORDINATOR_STATE.md:55`; `git log 8a2eea1..integration` |
| FeynKIT `bbe81189` not on branch head; OneLoopMaster differs from the community pin | `OPS/COORDINATOR_STATE.md:14`; `REP/impl_toploop.md:236` |

## 8 Reproduction

Commands are copied (shortened) from `OLDC/RUNS.md:14-50`, `REP/impl_ew2.md:390-426`,
`EW2/run_tables.sh`, `EW2/run_bench.sh` and `REP/impl_core2.md:280`; the thread counts of the merged-code table runs
from the headers of `VEW2/table/full.log:6` (12) and `VEW2/table/shipped_tight.log:6,20` (14).
