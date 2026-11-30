# The old code as a reproducible baseline (`benchmarks/old_code`)

The old MadGraph plugin "higgsew" obtained the form factors of g g > H g from Mathematica: `expew.wls`
for the two-loop mixed QCD-electroweak amplitude (one call per boson, W or Z) and `exphj1l.wls` for the
one-loop top amplitude. This directory makes that code runnable on this host as it was meant to run, so
that it can serve as

- the **oracle** for validating pp_hj (reference numbers with all printed digits), and
- the **baseline** of the timing and memory comparison in `docs/benchmark.pdf`.

Nothing of this is part of the pp_hj crate. Mathematica is used here only to run the old code, and the
repository itself is Mathematica-free: the Wolfram-language drivers that run the old code (`run_syscall.wl`,
`run_persistent.wl`, `persist_common.wl`, and the stage timers `profile_stages.wl` of `PROFILE.md`) are kept
outside it, next to the old code, in a directory that the environment variable `PP_HJ_OLD_CODE_DRIVERS`
names (default `$PP_HJ_WORKSPACE/SCRATCHPAD/oracle_tools/old_code`, see below). The Python tools in this
directory read them from there. The Python tools also carry the patches to the old Mathematica code as strings
(`old_code_edits.py`, the stage timers inserted by `profile_stages.py`, the hash probe of `setup_runtree.py` and the
empty probe of `measure_startup.py`), used only to run and benchmark the old code.

Results and measurements are in `benchmarks/reference`; the tables made from them are in `SUMMARY.md`
and the schemas of the point sets and of the reference documents in `REFERENCE.md` (both in this directory).

## Files

| file | purpose |
| --- | --- |
| `setup_runtree.py` | builds the private "run tree": verified copies of the original scripts, the derived persistent scripts, and a view of the boundary grid keyed for the installed Mathematica |
| `old_code_edits.py` | the complete list of edits that derive the persistent scripts from the originals, each with its reason |
| `run_syscall.wl` (outside the repository, `$PP_HJ_OLD_CODE_DRIVERS`) | loader for system-call mode: runs one ORIGINAL script unchanged for one point |
| `run_persistent.wl`, `persist_common.wl` (outside the repository, `$PP_HJ_OLD_CODE_DRIVERS`) | loader and measurement probes for persistent mode |
| `run_benchmark.py` | runs a point set in either mode on pinned kernels and records results and measurements |
| `collect_reference.py`, `summarize.py` | merge runs into `benchmarks/reference/<set>.json`; write `SUMMARY.md` and `benchmarks/reference/summary.json` |
| `collect_extra.py` | paired comparisons between runs (preloading, cache clearing, growing one-loop grid, system-call overhead): `benchmarks/reference/extra_measurements.json` |
| `REFERENCE.md`, `SUMMARY.md` | schemas of the JSON files; generated timing, memory and failure tables |
| `RUNS.md` | the runs behind the committed reference files: exact command lines, collection commands, deviations |
| `oracle.py` | the old code as an oracle for single points (below) |
| `old_me.py` | squared matrix elements assembled from the old form factors (the old plugin's normalisation) |
| `make_points.py` | builds the point sets in `benchmarks/points` |
| `measure_startup.py` | measures the cost of a bare kernel start in several runtime configurations, including the first start of a fresh installation |
| `test_old_code_tools.py` | regression tests of the collection and summary tools (no kernel is started): `python3 -m unittest discover -s benchmarks/old_code -p 'test_*.py'` |

All Python is standard library only (Python 3.9 or later).

`$PP_HJ_WORKSPACE` below is the directory that holds this repository checkout next to the `SCRATCHPAD` work area
(unpacked old plugin, boundary grids, run trees, and an `ops/env.sh` that sets `WOLFRAM_KERNEL` and `WOLFRAMINIT`).
The scripts read the same environment variable and default to the parent directory of the checkout.
`$PP_HJ_OLD_CODE_DRIVERS` is the directory of the Wolfram drivers (default
`$PP_HJ_WORKSPACE/SCRATCHPAD/oracle_tools/old_code`); a tool that needs a driver it cannot find there stops
and names the variable.

## Quick start

```
source $PP_HJ_WORKSPACE/SCRATCHPAD/ops/env.sh        # WOLFRAM_KERNEL, WOLFRAMINIT
cd benchmarks
python3 old_code/setup_runtree.py                                  # about 80 s; default run tree under SCRATCHPAD/work/baseline
python3 old_code/run_benchmark.py --points points/check_sa.json --mode syscall    --channels Z,W --name cs_sys --workers 2
python3 old_code/run_benchmark.py --points points/check_sa.json --mode persistent --channels Z,W --name cs_per --workers 1
python3 old_code/collect_reference.py --points points/check_sa.json --runs <work>/runs/cs_sys <work>/runs/cs_per --out /tmp/cs.json
```

One point by hand, exactly the recipe of the email (system-call mode, W boson at the check_sa point):

```
R=$PP_HJ_WORKSPACE/SCRATCHPAD/work/baseline/runtree
PPHJ_OLD_SCRIPT=$R/ew/expew.wls \
PPHJ_OLD_ARGS='["1.00000000000000000e+06","-2.95745822106593405e+05","1.25090000000000003e+02","8.03849940447737197e+01","/absolute/path/out.tmp"]' \
OMP_THREAD_LIMIT=1 KMP_BLOCKTIME=0 taskset -c <cpu> "$WOLFRAM_KERNEL" -noinit -noprompt -script "$PP_HJ_OLD_CODE_DRIVERS/run_syscall.wl"
```

`out.tmp` then holds `START_OUTPUT_STREAM`, four real parts, four imaginary parts, `END_OUTPUT_STREAM`.
For the one-loop script use `$R/hj1l/exphj1l.wls` with the four arguments s, t, mH, mT; its result is
printed on standard output (and it appends to the grid inside `$R/hj1l`, see below).

## The two modes

**System-call mode** is what the plugin did by default and what the email describes: for every phase-space
point and boson the C++ bridge starts `expew.wls s t mH mV outfile` and reads the eight numbers from the
output file (for the top loop: `exphj1l.wls s t mH mT`, read from standard output). `run_syscall.wl` runs
the **original, byte-identical script** (the run tree's copies are checked against SHA-256 sums). Time and
memory are those of the whole process: wall time, user and system CPU time and peak resident set size
from `wait4()`, i.e. what `/usr/bin/time -v` reports.

**Persistent mode** is what the old fifo mode (`set_IO_mode fifo`, `expew_fifo.wls`) was for: the kernel
stays alive and serves many points. The scripts run here are derived from `expew_fifo.wls` and
`expewmi_fifo.m` by the edits listed below; the numerical statements are untouched, and the two modes
agree to all printed digits on every point of the reference sets. With preloading (the default) the
kernel reads the differential-equation matrices, derives the letter lists, parses the index of grid
points and loads the form-factor expressions once; `--preload none` reproduces the original fifo
behaviour of repeating this for every request. Time and memory are measured inside the kernel for every
request. The old code has no fifo variant of the one-loop script; `exphj1l_persistent.wls` is derived
from `exphj1l.wls` in the same way.

## Every change relative to the original files

### 1. Changes around the old code (both modes; the old scripts themselves are unchanged)

1. **Mathematica 15 Hash values.** The boundary grid consists of files
   `BClist_<family>_p<Hash[{s,t,b}]>.txt`, the name being Mathematica's expression hash of the list of
   three exact rationals. Mathematica 15.0.1 returns other values than the version that produced the grid
   (for the planar base point {-1/10, -1/25, -1/50}: 4954499880451656909 then, 2756420209868435926 now), so
   the unchanged code cannot find a single boundary file. Fix: `setup_runtree.py` reads the point stored in
   the head of each grid file, asks the installed kernel for its Hash, and creates a symbolic link with
   that name in the run tree's `BClist` directory. The old code then runs with the kernel's native Hash,
   with no override and no cost per call. The loaders refuse to run if the kernel version differs from the
   one the view was keyed for.
2. **Script arguments.** The scripts read `$ScriptCommandLine`, which `wolframscript` fills but which is
   empty when a kernel is started with `-script` on a loader file. The loader supplies it with
   `Block[{$ScriptCommandLine = {script, args...}}, Get[script]]`.
3. **The grid is never written to.** The old code uses its grid directory as scratch space: every call
   writes eight new boundary files into `BClist`, reads them back and deletes them. In the run tree
   `BClist` is a real directory that contains links to the grid files, so new files are created next to
   the links and the 7 GB grid stays read-only. Log files of the old code (`err_log.txt`,
   `logcut_log.txt`, `srcut_log.txt`) also land in the run tree.
4. **Glued lines in the `Exists` index.** The index of grid points is a text file with one `{s, t, b}` per
   line, appended to by concurrent processes. Four lines are glued (`{..}{..}`, a lost newline): one in
   Planar-Z, two in NP-W, one in NP-Z. Mathematica reads such a line as the element-wise product of the
   two points, i.e. a bogus grid point without a boundary file; whenever it is the nearest neighbour of a
   request, the old code fails. The run tree's copies of the six index files have these lines split
   (16300 W and 16296 Z points per family afterwards). The grid's own files are not modified.
5. **Unlisted boundary files.** The grid holds 93 (planar) and 91 (non-planar) boundary files whose points
   are not in any index: leftovers of calls that did not delete their temporary files. The old code never
   uses them as start points and would overwrite them if such a point were requested again. They are not
   linked into the view, which is equivalent and makes it impossible to write through a link.
6. **The binary `FFlist.mx`.** The form-factor expressions are loaded from a Mathematica 12 `DumpSave`
   file. It loads under 15.0.1 (0.05 s) and the loaded `fflist` is identical (`===`) to the portable
   `FFlist.txt` (0.56 s to read). It is therefore used as is.
7. **Runtime configuration.** `SetSystemOptions["ParallelOptions" -> {"ParallelThreadNumber" -> 1,
   "MKLThreadNumber" -> 1}]` in the loaders, and the environment `OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
   OMP_THREAD_LIMIT=1 KMP_BLOCKTIME=0`; each kernel is pinned to one logical CPU with `taskset`. See
   "CPU time versus wall time" below for why.
8. **Probes.** `$Epilog` writes the kernel's own view of the call (start-up time, time of the script
   proper, peak memory) to a side file when the kernel exits. A definition on `PutAppend` remembers the
   text the old code appends to `err_log.txt`, so that the reason of an abort can be recorded; the entry
   is written exactly as before.

### 2. Persistent mode: edits to `expew_fifo.wls` and `expewmi_fifo.m`

The derived files are produced by exact-string replacement (`old_code_edits.py`; every anchor must occur
exactly once in the original) and the unified diffs are written next to them in the run tree
(`ew/expew_persistent.diff`, `ew/expewmi_persistent.diff`). The edits, by kind:

- **Source of requests** (`ew-2`, `ew-3`, `ew-7`): a list file with one request per line
  (`id s t mH mV outfile`) replaces the named pipe, which the original polls with an external `cat` and
  `Pause[1]`, i.e. with up to one second of latency per request that is not charged to the old code here.
- **Robustness** (`ew-1`, `ew-3`, `ew-7`): in the original a failing point ends the listener, because
  `PrintAndSaveErrorAbort` ends with `If[$script, Quit[], Abort[]]` and `$script` is `True` (the old grid
  filler restarted its listeners every 30 minutes and retried each point up to three times). Here
  `$script=False`, the request body is wrapped in `CheckAbort`, the working directory is restored after an
  abort (the old code changes into the family directory and would not find its scripts again), and
  `saveQ=True` is reset per request (the abort handler clears it, after which a surviving kernel would
  neither write nor find its boundary values). `TimeConstrained` applies the per-request limit of 700 s
  that the old grid filler enforced from outside.
- **The global delete flag** (`ew-3`): `$delQ=True` is set once before the loop in the original, and
  `expewmi_fifo.m` sets it to `False` whenever a requested point is already on the grid (so that grid
  files are not deleted). It is never set back, so from then on that kernel leaves all temporary boundary
  files behind. It is now set at the start of every request, which is the system-call behaviour.
- **Load once** (`ew-2`, `ew-4`, `ew-5`, `mi-1` to `mi-4`, `mi-7`): `atilde_<family>.txt`,
  `preCan_functions_<family>.txt`, the derived lists (`DEFactors`, `DEFactorsRat`,
  `AlgebraicArguments`), the index of grid points of the boson and `FFlist.mx` are loaded once per kernel
  and kept; the original repeats this for every request. Switch off with `--preload none`.
- **Probes** (`ew-3`, `ew-5`, `ew-6`, `mi-4` to `mi-7`): time stamps, memory counters and one record per
  transport (start point, end point, number of segments, error estimates, time).

Not changed: every statement that produces numbers, the output through `python3 -c "open(...).write(...)"`
into the per-request file, the start-point search, and the fact that the kernel's memory grows from request
to request (see "Behaviour of the old code").

Optional, and not something the old code did: with `--clear-cache` the loader (`persist_common.wl`) calls
`ClearSystemCache[]` after the measurements of each request. It is used for the one-loop persistent
reference runs and for the memory comparison, never for the two-loop reference runs.

### 3. One-loop script (`exphj1l.wls`, engine `ExpCan3_Resc.m`, family HJ1L)

- System-call mode runs the original script unchanged, with the same loader.
- The grid of this script (363 small files in the plugin repository, 317 of them listed) is **copied**
  into the run tree and re-keyed like the two-loop grid (the 46 unlisted files are left out).
- **The grid grows.** `HJ1L.m` calls `SaveRes[]` for every crossing of every call, which writes the new
  boundary file and appends the point to the index, without locking. A result therefore depends on which
  points were evaluated before, and concurrent calls race on the index. For the benchmark every worker
  gets a private copy of the grid, and the copy is reset to its pristine content before each evaluation
  (`--hj1l-grow` disables the reset: each worker's copy then keeps everything its earlier calls added, as
  the old production's single grid did). Within one call the four crossings still see each other's
  results, as in the original. With the reset the two modes agree to all printed digits and repeated runs
  are identical.
- Persistent mode: `exphj1l_persistent.wls` and `HJ1L/HJ1L_persistent.m` are derived by the edits `hj-1`
  to `hj-6` and `hm-1` to `hm-6` (request loop, load once, probes, and `PrintAndSaveErrorAbort` redefined
  to abort the request instead of `Quit[]`, exactly as `expew_fifo.wls` does for the two-loop code). One
  missing semicolon had to be added (`hj-5`) because the statement now sits inside a loop. The old code
  has no persistent mode for this script, so this mode is a construction of the benchmark; its reference
  runs use `--clear-cache` (see "Persistent mode grows in memory" below for why).

## CPU time versus wall time, and the cost of a kernel start

The first measurement on this host showed 47 s wall but 111 s user CPU for one W call. Neither number
describes the old code: part of the excess (about 5 of the 12.5 s of excess wall time and 40 of the 78 s
of excess user CPU over a warm call) came from the start-up of a freshly installed Mathematica, which
differs from every later start (what the measurements below account for, and what they do not, is
summed up at the end of the next paragraph).

**First starts of a fresh installation.** Until 22:15 UTC on the evening of the measurements every kernel
start took about 7 s. At 22:15:16 an automatic paclet update of one of the kernels wrote
`~/.Wolfram/Paclets/Configuration/pacletData_15.0.1.0_*.pmd3` into the user base directory; from then on
a kernel starts in 1.3 s. Before, each start rebuilt the paclet index, and while doing so the kernel ran
parallel regions with one OpenMP worker thread per logical CPU (394 threads in total on this host with 384
logical CPUs); with Intel's OpenMP runtime the workers spin for `KMP_BLOCKTIME` = 200 ms after each region
before they sleep. `measure_startup.py` reproduces this by giving each start a new, empty user base
directory (configurations `fresh_userbase_*` in `kernel_startup.json`, medians of three starts of an empty
script): with the environment as is and not pinned, 7.3 s wall, 41 s user and 7.6 s system CPU, 394
threads; with `OMP_THREAD_LIMIT=1 KMP_BLOCKTIME=0`, 5.9 s wall, 2.5 s user, 1.9 s system, 11 threads;
pinned to one CPU (environment as is), 6.1 s wall, 2.8 s user, 2.1 s system, 394 threads. A call to
`SetSystemOptions[... "ParallelThreadNumber" -> 1]` in a script comes too late to prevent this, and
`OMP_NUM_THREADS=1` does not prevent it. One check_sa W call on a fresh installation, pinned
(`fresh_userbase_default_pinned`, a single diagnostic call at a 1-minute load average of 176 to 198) took
42.0 s wall and 38.6 s CPU (34.5 s user, 4.1 s system): 7.0 s kernel start-up and 34.3 s wall (33.1 s CPU)
for the script proper, which is what the script proper costs with a warm user base (34.6 s, 33.9 s CPU
pinned). Pinned, on a fresh installation only the start-up costs more (script proper 34.3 s against
34.6 s warm). Whether the script proper runs parallel regions when it is not pinned was not measured:
pinning would hide them, so they are a candidate for the unexplained remainder below. Adding a fresh unpinned start (7.3 s wall,
41.2 s user, 7.6 s system) to the script proper of a warm unpinned call (34.5 s wall, 32.8 s user, 1.0 s
system for the whole call, of which the start-up takes 1.9 s, 1.3 s and 0.2 s) gives about 40 s wall,
73 s user and 81 s of CPU in total. The fresh start thus accounts for about 5 of the 12.5 s of excess wall
time (43 %) and about 40 of the 78 s of excess user CPU (51 %) of the first measurement over a warm call;
the remaining 7 s wall and 38 s user are not explained by these measurements. The unpinned fresh W call itself was not repeated, because it spins 394 threads on
the shared host.

**Every later start.** With the paclet index in place a kernel starts with 9 threads in 1.9 s wall and
1.3 s user CPU, whether the environment is quiet or not (configurations `default_unpinned`,
`quiet_unpinned`, `quiet_pinned`: 1.9, 2.0 and 1.5 s wall), and one W call at the check_sa point costs
34.5 s wall and 33.8 s CPU unpinned, 36.1 s wall and 35.4 s CPU pinned (one call each, at a 1-minute load
average of about 160). The quiet environment is kept in all runs as a safeguard; it changes nothing
measurable now. After the start-up the old code is strictly single-threaded: in persistent mode the main
thread accounts for 99.6 % of the user CPU time of the requests (from `/proc/<pid>/task/*/stat`), so there
is no hidden parallelism and no parallel garbage collection to account for.

The 57 system-call evaluations of the mc200 set that had started before 22:15 were repeated afterwards
(run `mc200_sys2`), so that the reference timings all refer to the 1.3 s start-up; the earlier ones are
kept as repetitions. A comparison with figures obtained on a fresh installation (or with a user base
directory that is not writable, so that the index is rebuilt at every start) must add about 5 to 6 s of
wall time per call (5.4 s unpinned, 5.8 s pinned; whole W call, fresh default against warm quiet
environment), and, unpinned on a many-core host, about 45
CPU-seconds per call.

The benchmark runs every kernel with the quiet environment and pinned to its own CPU, and records wall
time **and** CPU time. Pinned, user plus system time is 96 to 99 % of the wall time in the median; on this
shared host (1-minute load average 160 to 300 on 384 logical CPUs during the runs) the CPU time of the
pinned process is the more robust figure. The kernel start-up is part of every system-call evaluation, is
reported separately (`kernel_boot_s`), and is absent from persistent-mode times.

The CPUs are chosen at the start of a run among the idlest ones, judged together with their hyper-thread
sibling (cores without an active sibling are preferred), and reserved through lock files so that concurrent
runs never share a CPU. The idle fraction of each chosen CPU and the load average are stored with the run.

## Behaviour of the old code that a fair comparison must take into account

- **Inputs are rationalised.** s, t, mH and mV are read as decimal strings with 17 significant digits,
  converted to exact rationals, and the ratios s/mV^2, t/mV^2 are rationalised with tolerance 1e-16. The
  old code thus evaluates at a point that differs from the requested one at the 1e-16 level.
- **The mass ratio is snapped.** mH^2/mV^2 must be within 1e-4 of 13074/5399 (W) or 14631/7775 (Z) and is
  replaced by that rational; otherwise the call aborts ("no mass ratio"). The overall factor mV^-4 uses
  the mass passed in. With MW = 80.38499404477372 (the old param_card) the snapped ratio differs from the true one
  by 1.5e-7 relative: a code that uses the physical ratio differs from the old numbers at that level, and
  the old code cannot be run for other masses.
- **Accuracy of the printed digits, per channel.** The transport stops when its own error estimate on the
  master integrals is below 1e-16 (absolute, on quantities of order 1 to 1e3); the form factors are
  printed as doubles after `Rationalize[..., 1e-32]`. The code is deterministic and reproduces every digit,
  but not every digit is meaningful. How far they can be trusted shows when the start point of a transport
  changes, and differs between the channels:
  - **Top loop: about 1e-13 of the largest form factor.** With the one-loop grid growing as in the old
    production (`--hj1l-grow`), 137 of the 200 mc200 points differ in some printed digit from the
    reference, by at most 4.9e-13 of the largest printed number of the point, and |M_top|^2 by at most
    1.3e-15 relative; single components that nearly cancel can differ completely (relative differences of
    order 1 on numbers 1e-13 times smaller than the largest).
  - **Electroweak (W, Z): up to about 1e-9 relative at collinear points and 1e-11 at deep-threshold points,
    about 1e-14 elsewhere
    (at most 6e-13).** The old Monte Carlo table (made by the old production, whose grid state is not known)
    agrees with the 2 Re(EW HEFT^*) assembled from the reference form factors to 5.6e-15 relative in the
    median over the 200 points. Per stratum (`SUMMARY.md`, `summary.table_comparison`): medians 8e-16 to
    3e-14 and maxima 8.5e-14 (multi-TeV), 8.1e-14 (TeV), 5.8e-13 (threshold) and 4.7e-14 (bulk), but at
    deep-threshold points median 1.3e-12 and maximum 1.3e-11 (15 of 25 above 1e-12) and at collinear points
    median 1.4e-12 and maximum 7.1e-10 (18 of 30 above 1e-12, 2 above 1e-10). The contraction with the HEFT
    amplitude does not cancel at the largest differences (sum of the absolute values of the terms over the
    absolute value of the sum: 2.2 at `mc200-01820`, 9.0 at `mc200-07841`), so the EW form factors
    themselves differ at that level between the old production and the reference.

  A comparison should therefore use a tolerance relative to the size of the amplitude (for instance the
  helicity-summed norm of the form factors, or the squared matrix element), not component by component,
  and it must allow about 1e-9 relative for the EW channel at collinear and deep-threshold points.
- **Cost depends on the kinematics.** Each evaluation performs eight transports (two families at four
  crossings; the non-planar (s,u) crossing is computed but never used by the form factors), each from the
  nearest of about 4000 grid points per crossing region. Their number of expansion segments varies with the
  point; see `SUMMARY.md` for the distribution. The grid was built from sampled events of the old runs and
  covers sqrt(s) from 125.1 to 4381 GeV and pT from 0.005 to 2183 GeV.
- **Newly computed boundary values are thrown away.** With `$grid=False; $delQ=True` (production setting)
  the eight boundary files of a call are deleted after use: the grid does not improve with use, and a
  repeated point costs the same again (the plugin's only reuse is an in-memory cache of the last 1000
  points with an exact-match key).
- **Failure handling.** In system-call mode an abort prints `NaN` on standard output only, which the
  bridge discards; the bridge then finds no numbers in the output file. The benchmark records the abort
  reason from the old code's error log instead. The old grid filler allowed 700 s per matrix element (W
  plus Z) and three attempts; here the limit is 700 s per boson and there is one attempt.
- **Observed failures: none under the benchmark's limit; 2 of 200 (mc200) and 7 of 100 (scan) under
  the old one.** No reference evaluation failed: 0 of 1200 on mc200 (W, Z and top, both modes), 0 of 300
  on the scan, 0 of 18 at check_sa, and none of the repetitions. The slowest evaluation took 615 s (scan,
  sqrt(s) = 4 TeV, cos(theta*) = 0.9999, Z), below the limit of 700 s per boson. Under the old grid
  filler's limit of 700 s per W + Z matrix element, however, the W + Z sum exceeds 700 s at the measured
  times (this host, load 160-300) on 2 of the 200 mc200 points in both modes: `mc200-07841` (collinear, 780.6 s as system calls, 765.3 s persistent) and `mc200-00058`
  (deep threshold, 723.0 s and 719.5 s); and 7 of the 100 scan points (persistent mode, 702 to 1208 s, all
  at sqrt(s) of 1 TeV or more with cos(theta*) of 0.99 or more, six of them collinear). The work is
  deterministic but the wall time is not (run-to-run ratio 0.84-1.14, see Conditions): `mc200-00058`
  (719.5 s), `scan-08-08` (702.5 s) and `scan-09-07` (707.4 s) are within 3 % of the limit, so whether
  they would have failed depends on the load; the other six exceed it clearly. Both counts are in `SUMMARY.md` ("Failures") and in
  `summary.old_time_limit`. The 8 mc200 points
  outside the range of the boundary grid (3 at sqrt(s) above 4381 GeV, 5 with pT below 0.0053 GeV) did
  not fail either; the one at 7.3 TeV starts its transports at a distance of 7.2e3 from the nearest grid
  point and costs 561 s for W + Z. Aborts do occur for input the old code rejects: an unphysical point
  (t > 0) aborts with "non-phys point" in both modes (checked in a test run; the persistent kernel then
  serves the next request normally), and a mass ratio away from the two snapped values aborts with "no
  mass ratio" (from the code: `PrintAndSaveErrorAbort["no mass ratio"]` in `expew.wls`). Failure modes that
  the original production met (aborted listeners, shared temporary files, glued index lines) are
  prevented by the changes listed above, so the failure rate measured here is that of the algorithm
  itself.
- **Persistent mode grows in memory, and a grown kernel is slower.** The kernel's memory in use grows with
  every new point: for the two-loop code by 23 MB per request in the median (mean 63 MB), to a peak
  resident size of 3.4 GB in the median (4.2 GB at most) after the 50 requests of a kernel; for the
  one-loop script by 140 MB per request in the median (mean 345 MB). It is not a leak in the old code's
  definitions: Mathematica keeps results of symbolic and numerical operations in internal caches, and
  these fill up with the ever-changing kinematics. Repeating the same point does not grow the kernel, and
  `ClearSystemCache[]` after each request (`--clear-cache`, called after the request's measurements; not
  something the old code did) keeps the kernel at the size of a single call. Two-loop requests served by
  kernels with 2 to 3 GB (3 to 4 GB) in use took 1.06 (1.10) times as long as the same requests in kernels
  that clear their caches; over the 80 bulk points the summed time ratio is 1.085, an upper bound on the
  effect, because the two runs were made at different host load (1-minute load average 293 and 184).
  One-loop requests took 1.03 times as long below 1 GB in use, 1.25 times at 1 to 2 GB, 1.6 at 2 to 3 GB
  and 1.7 at 3 to 4 GB, i.e. within ten requests. Hence: the two-loop persistent reference (`mc200_per`,
  `scan_per`) is run exactly as the old code ran, without clearing (the old production restarted its
  listeners every 30 minutes, i.e. after a few tens of requests, which is the regime measured here, and
  the effect of ageing is at most 8.5 %); the one-loop persistent reference (`mc200_top_per`,
  `scan_top_per`) is run with `--clear-cache`, because the old code had no persistent mode for this script
  at all and without clearing the baseline would be unfairly slow. The partial run without clearing is
  kept (`mc200_top_per_asis`, 68 evaluations, identical digits). With `--clear-cache` the recorded memory
  in use is that before the clearing.
- **Two processes must not evaluate the same point at the same time.** The temporary boundary files are
  named after the point, so two kernels working on the same point and boson share them; the one that
  finishes first deletes them and the other then fails or, worse, prints an unevaluated symbolic
  expression instead of numbers (observed here in a diagnostic run). The runner never schedules the same
  point and channel in two kernels at once.
- **One-loop script.** Its grid grows with every call (see above), most of the shipped grid points are at
  the unphysical mH^2/mT^2 = 1/2, and it works at 200 digits. From the shipped grid a call is far from cheap
  away from the few points the authors had evaluated: 63 s per system call in the median over the mc200
  points (about 6 expansion segments per transport), whereas the check_sa point, which is on the grid up to
  the rationalisation (distance 5e-18), takes 7.2 s as a system call (median of three; the first took 8.9 s)
  and 1.2 s in persistent mode (median of three). The first request of the persistent kernel took 4.3 s:
  paired with the two repeats of the same point in the same kernel, the first top request of a kernel
  carries 3.2 s of one-off autoloading (for W and Z, measured the same way at check_sa: 2.2 s and 3.5 s;
  one pair each, about +-1 s).
  With the grid growing as in the old production (`--hj1l-grow`; 8 workers, so each worker's grid gained the
  points of about 25 earlier calls) the same 200 calls took 2.5 times less in total (median 21 s instead of
  63 s), and the results then depend on the order of the calls (see "Accuracy of the printed digits"). In a
  long Monte Carlo run the old one-loop code therefore becomes cheaper with time, and its cost per point is
  not a fixed number; the reference values are those with the reset grid.

## Recommended comparison protocol

The figures quoted here are from `SUMMARY.md` (mc200 set unless stated otherwise). "Table-weighted" means
the stratum means weighted with the strata's shares of the old Monte Carlo table, i.e. the expected cost
of an average point of that table; the plain median and mean over the mc200 sample are dominated by the
deliberately over-sampled expensive strata. Each table-weighted figure is given with its sampling
uncertainty from a stratified bootstrap of the 200 points (10000 replicates, fixed seed 20261128; the
points of each stratum are resampled with replacement, the shares are fixed): "± SE" is the standard
deviation of the replicates, the 95 % interval their central 95 %. This covers the choice of the 200
points only, not the run-to-run spread from the host load (see "Conditions").

- **Throughput in a Monte Carlo run** (the use case of pp_hj, and the primary metric: core-seconds per
  phase-space point for W and Z together): compare with **persistent mode with preloading**, per-request
  CPU time (user plus system), W and Z summed per point. It is the most favourable configuration the old
  code offers: no kernel start-up, no reloading, no pipe latency. Reference: **44.0 ± 3.2 core-seconds per
  point table-weighted** (95 % interval 38.5 to 50.9; wall 44.9 ± 3.2 s); per stratum (mean core-seconds)
  bulk 39.1, threshold 41.8, TeV 70.4, multi-TeV 148.6, deep threshold 228.1, collinear 273.4; over the
  sample median 45.9, mean 112.3, 10th/90th percentile 25.9/268.8, maximum 754.9. The figure includes the
  one-off autoloading of the first W and Z request of each of the 8 kernels (2.2 s and 3.5 s, measured at
  check_sa, one pair each, about +-1 s); these requests fell on multi-TeV points, so they add about 0.005 core-s to the table-weighted
  mean (0.23 s to the plain sample mean). This is consistent, within one standard error, with the "about
  47 core-seconds per point" of the old production, which ran fifo listeners (these also reloaded the
  static data for every request, which costs 1 % more, and aged for up to 30 minutes). When pp_hj is timed
  on the same 200 points, weight it with the same strata and bootstrap both codes with the same resampled
  points, so that the comparison is like for like. The old code is single-threaded, so with
  N kernels on N free cores the wall time per point is this figure divided by N, at 2 to 4 GB of memory
  per kernel (below).
- **Out-of-the-box cost of one matrix element** (a user of the old plugin calling it from MadGraph):
  **system-call mode**, whole process, W plus Z: 53.0 ± 2.9 core-seconds per point table-weighted (95 %
  interval 47.9 to 59.4; wall 54.7 ± 3.0 s).
  Of the difference to persistent mode, 2 x 1.3 s is the kernel start-up (a property of Mathematica and of
  this host) and about 3.5 s per call the loading of the package and data and first-use autoloading inside
  the script.
- **Top loop:** the reference values come from the reset grid. Persistent mode (with `--clear-cache`):
  49.1 ± 1.6 core-seconds per point table-weighted (95 % interval 45.9 to 52.1); system-call mode:
  56.1 ± 1.7 (52.8 to 59.3). With the grid growing as in the old
  production the same calls cost 2.5 times less after about 25 calls per grid, and less still later, so
  quote the reset-grid figure as the reference and the growing-grid figure as the old production's
  behaviour.
- **Memory:** peak resident set size of one system-call process: two-loop median 340 MB (maximum 966 MB),
  one-loop median 649 MB (maximum 1222 MB). Persistent two-loop kernels grow by 23 MB per request in the
  median, to 3.4 GB (maximum 4.2 GB) after 50 requests; with `ClearSystemCache[]` they stay at 0.4 GB
  (maximum 0.5 GB). Quote the growth per request and the value after a stated number of requests.
- **Accuracy and robustness:** compare with a tolerance relative to the size of the amplitude (see "Accuracy
  of the printed digits"): for the top loop about 1e-13 of the largest form factor; for the EW channel about
  1e-14 relative on the squared matrix element in general (at most 6e-13) but about 1e-9 at collinear and
  deep-threshold points; and in both cases at least the snapped mass ratio (1.5e-7 relative for the W boson
  with the old param_card). Compare failure rates on the same points (`SUMMARY.md`, "Failures"), and state the
  time limit: under the old grid filler's 700 s per W + Z matrix element the old code fails on 2 of the 200
  mc200 points and 7 of the 100 scan points; under 700 s per boson on none.
- **Conditions:** run both codes pinned to one CPU each, on cores without an active hyper-thread sibling,
  and record the host load; prefer CPU time to wall time when the host is shared (pinned, CPU time is 96
  to 99 % of the wall time here). Timings on this host depend on its load (1-minute load average 160 to
  300 during these runs): the same evaluations repeated in another run took a median 0.92 to 1.02 times
  as long, with 10th/90th percentiles 0.84 and 1.14. This spread comes on top of the bootstrap
  uncertainty above. Compare medians of repeated runs, or runs made at the same time. Single-point
  figures such as check_sa are medians over repeated evaluations (`--repeat`); the first evaluation of a
  persistent kernel is slower (one-off autoloading) and is listed separately in `SUMMARY.md`.

## The oracle for single points

```
python3 old_code/oracle.py --s 1.0e6 --t -2.95745822106593405e5 --channel W          # eight numbers
python3 old_code/oracle.py --s 1.0e6 --t -2.95745822106593405e5 --channel top --json # with measurements
```

`oracle.py` runs the original script once in system-call mode on a reserved CPU. It takes an exclusive lock
per point and channel (see the previous section) and gives the one-loop script a private copy of its grid,
so that concurrent oracle calls cannot disturb each other. For many points write a point set
(`REFERENCE.md`) and use `run_benchmark.py --mode persistent`, which is faster per point.

## Reproducing the reference files

```
source $PP_HJ_WORKSPACE/SCRATCHPAD/ops/env.sh
cd benchmarks
python3 old_code/make_points.py                      # point sets (deterministic)
python3 old_code/setup_runtree.py                    # run tree
W=$PP_HJ_WORKSPACE/SCRATCHPAD/work/baseline/runs
for set in check_sa mc200; do
  python3 old_code/run_benchmark.py --points points/$set.json --mode syscall    --channels Z,W --name ${set}_sys
  python3 old_code/run_benchmark.py --points points/$set.json --mode persistent --channels Z,W --name ${set}_per
  python3 old_code/run_benchmark.py --points points/$set.json --mode syscall    --channels top --name ${set}_top_sys
  python3 old_code/run_benchmark.py --points points/$set.json --mode persistent --channels top --name ${set}_top_per --clear-cache
  python3 old_code/collect_reference.py --points points/$set.json \
      --runs $W/${set}_sys $W/${set}_per $W/${set}_top_sys $W/${set}_top_per
done
python3 old_code/measure_startup.py --call
python3 old_code/summarize.py
```

This is the shape of the procedure. The committed files were made with the runs listed in their `runs`
entries; `RUNS.md` gives the exact command line of every run (with the repetitions and the extra runs
behind `extra_measurements.json`) and the exact collection commands. Repetitions for the determinism check
are further runs appended to `--runs`, or evaluations repeated within a run (`--repeat 3` for check_sa);
only the latter enter the timing statistics, because they share the reference run's configuration and
time. The collection is deterministic (the bootstrap uses a fixed seed): re-running the commands gives
byte-identical files. `summarize.py` writes the committed `SUMMARY.md` only when `--reference` is the
default `benchmarks/reference`; for any other directory it writes `SUMMARY.md` into that directory, or
wherever `--summary-out` says. Two two-loop runs should not use the
same run tree at the same time (the runner keeps one point and channel out of two kernels only within a
run, and `--clean-view` would delete the other run's temporary files); a two-loop run and a top run can.

Options of `run_benchmark.py` worth knowing: `--preload none` (reload static data per request, the
original fifo behaviour), `--clear-cache` (bounded memory in persistent mode), `--hj1l-grow` (let the
one-loop grid grow), `--timeout` (default 700 s per evaluation), `--ids`, `--limit`, `--repeat`,
`--workers` (at most 8), `--cpus`, `--keep-logs`, `--clean-view`.
