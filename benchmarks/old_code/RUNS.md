# The runs behind the committed reference files

All runs were made on 2026-11-27/28 (UTC) on host itphlies (2 x AMD EPYC 9754, 384 logical CPUs, shared;
1-minute load average between 160 and 300 at the starts of the runs; each run's value is stored in the
reference files) with Mathematica 15.0.1, after
`source SCRATCHPAD/ops/env.sh`, from the directory `benchmarks`, with the run tree built by
`python3 old_code/setup_runtree.py`, and the Wolfram drivers (`run_syscall.wl`, `run_persistent.wl`,
`persist_common.wl`; kept outside this Mathematica-free repository, in the directory `$PP_HJ_OLD_CODE_DRIVERS`,
see `README.md`) as they were in this directory at the time. `R` stands for `python3 old_code/run_benchmark.py`; every run used the
default time limit of 700 s per evaluation and at most 8 kernels, each pinned to its own CPU. The raw
output (`results.jsonl` per run, kernel logs) is under
`$PP_HJ_WORKSPACE/SCRATCHPAD/work/baseline/runs/<name>` and is not part of the repository.

| run | command | used for |
| --- | --- | --- |
| `mc200_sys` | `R --points points/mc200.json --mode syscall --channels Z,W --name mc200_sys --workers 8 --clean-view` | mc200 W, Z system-call (57 evaluations started before the paclet cache existed; kept as repetitions) |
| `mc200_sys2` | `R --points points/mc200.json --mode syscall --channels Z,W --name mc200_sys2 --workers 8 --ids <40 ids>` | system-call reference for 40 points: the 29 points with a slow kernel start in `mc200_sys` and the 11 further pilot points (5 pilot points are among the 29); `mc200_sys` then serves as their repetition |
| `mc200_per` | `R --points points/mc200.json --mode persistent --channels Z,W --name mc200_per --workers 8` | mc200 W, Z persistent |
| `pilot_per` | `R --points points/mc200.json --mode persistent --channels Z,W --name pilot_per --workers 8 --keep-logs --clean-view --ids <16 ids>` | repetition (16 points taken from all strata) |
| `mc200_top_sys` | `R --points points/mc200.json --mode syscall --channels top --name mc200_top_sys --workers 5` | mc200 top system-call |
| `mc200_top_per` | `R --points points/mc200.json --mode persistent --channels top --name mc200_top_per --workers 8 --clear-cache` | mc200 top persistent (see `README.md` for why with `--clear-cache`) |
| `mc200_top_per_asis` | the same without `--clear-cache`, stopped after 68 evaluations | ageing of the one-loop persistent kernel (`extra_measurements.json`) |
| `cs_sys`, `cs_per` | `R --points points/check_sa.json --mode syscall --channels Z,W --name cs_sys --workers 2 --repeat 3 --keep-logs`; `... --mode persistent ... --name cs_per --workers 1 --repeat 3` | check_sa W, Z, three evaluations per mode |
| `cs_top_sys`, `cs_top_per` | the same with `--channels top --workers 1` | check_sa top, three evaluations per mode |
| `ab_nopreload`, `ab_preload` | `R --points points/mc200.json --mode persistent --channels Z,W --workers 8 --ids <16 bulk ids>` with and without `--preload none` | cost of reloading static data per request (`extra_measurements.json`) |
| `bulk_per_clearcache` | `R --points points/mc200.json --mode persistent --channels Z,W --workers 8 --clear-cache --ids <80 bulk ids>` | memory with `ClearSystemCache[]` (`extra_measurements.json`); repetition |
| `mc200_top_sys_grow` | `R --points points/mc200.json --mode syscall --channels top --workers 8 --hj1l-grow` | one-loop script with a growing grid, as in the old production (`extra_measurements.json`) |
| `scan_per`, `scan_top_per` | `R --points points/scan.json --mode persistent --channels Z,W --name scan_per --workers 8`; `... --channels top --name scan_top_per --clear-cache` | scan (persistent mode only) |
| (start-up) | `python3 old_code/measure_startup.py --call` (01:24 UTC) | `kernel_startup.json`, configurations `default_unpinned`, `quiet_unpinned`, `quiet_pinned` |
| (first starts) | `python3 old_code/measure_startup.py --configurations fresh_userbase_default --repeat 3 --merge` (02:47 UTC), then the same with `--configurations fresh_userbase_quiet,fresh_userbase_default_pinned` (02:48 UTC), after all benchmark runs | `kernel_startup.json`, configurations `fresh_userbase_*` (listed under `additional_measurements`) |
| (fresh W call) | `python3 old_code/measure_startup.py --configurations fresh_userbase_default_pinned --call-only --merge` (04:15 UTC; one pinned check_sa W call with a new, empty user base directory, a single diagnostic; the unpinned fresh call was deliberately not made, see `README.md`) | `kernel_startup.json`, `fresh_userbase_default_pinned.check_sa_W_call` |

The id lists: the 16 pilot points are `mc200-03929, 07889, 17199, 02607, 18535, 22508, 00056, 09315, 18592,
00142, 06714, 18628, 00613, 09657, 18938, 01141` (three per stratum, one bulk point); the 29 slow-start
points of `mc200_sys2` are those with an evaluation in `mc200_sys` that reports `kernel_boot_s` > 3 (57
evaluations, all started before 22:15 UTC, see `README.md`); the bulk ids are the points of stratum `bulk`
in file order (the first 16 for the `ab_*` runs).

Collection:

```
W=$PP_HJ_WORKSPACE/SCRATCHPAD/work/baseline/runs
python3 old_code/collect_reference.py --points points/check_sa.json --runs $W/cs_sys $W/cs_per $W/cs_top_sys $W/cs_top_per
python3 old_code/collect_reference.py --points points/mc200.json \
    --runs $W/mc200_sys2 $W/mc200_sys $W/mc200_per $W/mc200_top_sys $W/mc200_top_per $W/pilot_per $W/bulk_per_clearcache \
           $W/ab_preload $W/ab_nopreload $W/mc200_top_per_asis
python3 old_code/collect_reference.py --points points/scan.json --runs $W/scan_per $W/scan_top_per
python3 old_code/collect_extra.py --preload $W/ab_preload $W/ab_nopreload \
    --clear-cache $W/mc200_per $W/bulk_per_clearcache --clear-cache $W/mc200_top_per_asis $W/mc200_top_per \
    --hj1l-grow $W/mc200_top_sys $W/mc200_top_sys_grow \
    --syscall-overhead $W/mc200_sys $W/mc200_per --syscall-overhead $W/mc200_top_sys $W/mc200_top_per
python3 old_code/summarize.py
```

(`measure_startup.py` writes `kernel_startup.json` directly, see the table above.) In the collection the
first run listed for a channel and mode provides the reference entry and every later one is a repetition;
the timing statistics use the reference run's own evaluations (for check_sa the three of `--repeat 3`),
the repetitions from other runs only the determinism check. The commands are deterministic (the bootstrap
of the table-weighted means uses the fixed seed 20261128) and reproduce the committed files byte for byte.
`summarize.py` overwrites the committed `SUMMARY.md` only with the default `--reference`; to summarise a
copy elsewhere, pass `--reference DIR` (it then writes `DIR/SUMMARY.md`) or `--summary-out FILE`.

Deviations from a clean protocol, for the record:

- While the stages were being re-ordered by hand at 00:20 UTC, a second top run started next to the running
  one and 13 kernels were alive for about 15 seconds; it was stopped and repeated later (`mc200_top_per`).
  The evaluations of `mc200_top_sys` in progress at that moment may carry a slightly longer wall time.
- The first complete attempt at the persistent top run (without `--clear-cache`) was stopped after 68 of
  200 evaluations when it became clear that the kernel slows down as it grows; its records are kept as
  `mc200_top_per_asis`.
- A diagnostic run evaluated the same (non-benchmark) point in two kernels at once and produced the failure
  described in `README.md`; no benchmark run was involved.
- The run tree's `manifest.json` has no `ew` section (no link or glued-line counts): the two-loop part of
  the run tree was built by an earlier version of `setup_runtree.py`, before that section was added, and was
  not rebuilt afterwards (a rebuild needs Wolfram kernels for the Hash values). It is equivalent to what the
  committed `setup_runtree.py` builds: an independent rebuild into a fresh run tree (made during the
  verification on 2026-11-28) has the same 32597 links per family with the same names and targets, the same
  six index files (16300 W and 16296 Z points per family; glued lines repaired in three of them: 1 in
  Planar-Z, 2 in NP-W, 1 in NP-Z), the same 93 and 91 unlisted files left out, and byte-identical scripts, derived
  persistent scripts, diffs, `FFlist`, `atilde_*` and `preCan_functions_*` files. A read-only comparison of
  the two trees (no kernel) finds them identical except for the old code's own log files (`err_log.txt`,
  `logcut_log.txt`, `srcut_log.txt`), which the runs (and the verifier's error-path tests) write to.
