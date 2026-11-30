# Where the old code spends its time: a stage profile

This profile answers, for the old code only, the question behind the speed-up figures of
`docs/benchmark.pdf`: which parts of an evaluation cost what. It covers the two-loop electroweak form
factors (`expew.wls`, one evaluation per boson W or Z) and the one-loop top amplitude (`exphj1l.wls`).
The pp_hj side (its own stage timers and ablations) is measured separately on the final code.

Files: `profile_stages.wl` (the stage timers; a Wolfram driver, kept outside this Mathematica-free repository
in `$PP_HJ_OLD_CODE_DRIVERS`, see `README.md`), `profile_stages.py` (instrumented run tree, sample, runs,
reduction), the reduced result `benchmarks/reference/old_profile.json`. Raw outputs (stage records of every
request, `old_profile_full.json`, rendered tables `old_profile_tables.md`) are under
`$PP_HJ_WORKSPACE/SCRATCHPAD/work/speedup/old`.

## Method

- **Instrumented copy, never the original.** `profile_stages.py setup` copies the scripts of the baseline run
  tree (`README.md`) into a separate tree and inserts calls of the timers at the stage boundaries listed
  in `INSERTIONS` (121 insertions in ten files; the diffs are written next to the copies as
  `*.profile.diff`). Every copy is checked to differ from its source by insertions only, so no statement
  of the old code is changed, moved or removed. The tree has its own view of the boundary grid (links to
  the same files), so its temporary files never meet those of the baseline tree.
- **Accounting.** `profSwitch[name]` ends the running stage and starts the next, so every second of a
  request falls into exactly one stage, whatever the control flow (the old code jumps back with `Goto`
  after a too-large error estimate and aborts with `Abort[]`). Wall time (`AbsoluteTime`) and kernel CPU
  time (`TimeUsed`) are accumulated per request, per transport (one integral family at one crossing) and
  per expansion segment. Operation counts (segments, series order, iterations, restarts, solver calls,
  matrix sizes, monomials) and the precision actually carried (`Precision`/`Accuracy` of the expanded DE,
  of the boundary values and of the solution, and the working precisions passed to `NSolve`) are recorded
  as notes. Probes that compute something run in a stage of their own (`_probe`) that is excluded from the
  stage times.
- **Runs** (`profile_stages.py run`, which calls `run_benchmark.py` unchanged): persistent mode as in the
  reference (preloaded static data; W and Z without cache clearing, top with `--clear-cache`), each kernel
  pinned to its own CPU with the quiet environment. The instrumented run and an uninstrumented control run
  on the baseline tree ran **at the same time** on 4 + 4 kernels, on the same points. A second
  instrumented W, Z run on 8 kernels (with two extra counters, the series products) serves as repetition.
  System-call mode (one kernel per evaluation) was run once on 6 points for the start-up share. At most 8
  kernels ran at any time.
- **Sample** (`profile_stages.py sample`, deterministic): from each stratum of `points/mc200.json` the three
  points at the 1/6, 1/2 and 5/6 quantiles of the reference W+Z CPU time, i.e. the middles of the three
  thirds of the stratum's cost distribution: 18 points, W, Z and top. The first request of every kernel is
  a cheap warm-up point outside the sample, which takes the one-off autoloading (below) and is left out.
- **Host load:** 1-minute load average 149 to 280 on 384 logical CPUs during the requests (medians 205 for
  W, Z, 216 for top, 188 for the repetition, 174 to 181 in system-call mode). Absolute seconds depend on it;
  the stage **fractions** and the **counts** do not (the counts are deterministic).

## The stages and the code they correspond to

Per evaluation the old code performs one *transport* per integral family and crossing: two families
(`Planar_EW1`, 48 master integrals; `NP_EW1`, 61) at four crossings for W or Z, one family (`HJ1L`, 9 masters)
at four crossings for the top loop. A transport starts at the nearest point of the boundary grid, follows a
straight line in (s, t, mH^2)/mV^2, cut into *segments* around the singularities, and on each segment
solves the canonical DE as a series in the line parameter, order by order in eps (orders 0 to 4).

| stage group | stages (profile names) | code |
| --- | --- | --- |
| start point and boundary file | `start_point_search` / `grid_index_read`, `start_point`; `read_boundary` | `Setp0` (sign filter and `Nearest` over the ~16300 grid points of the boson; one-loop: `ImportBC` re-reads its growing index each crossing), `SetGlobalV` (three `Get`s of the start point's file) |
| singularities and segments of the contour | `singularities`, `segmentation`, `contour_setup`, `contour_checks` | `FindExpSegments` (`NSolve` for the zeros of every letter on the line at 320 / 520 digits), `CheckEndPSing`, `CheckSegments`, `IntersectionSpuriousPhysicalQ` |
| expansion of the DE on each segment | `segment_setup`, `de_on_contour`, `root_branch_series`, `dlog_setup`, `truncation_order_search`, `dlog_series` (two-loop), `de_series_assembly` (one-loop), `de_checks` | `ContourExpandMV` up to the eps loop: substitute the line into the DE (`DEcov`, `Expand`), series of the square-root letters (order 200/220 at 300/420 digits) for the branch, the `While` loop that raises the series order until the expanded letters match at the segment ends, the series of the dlogs |
| integration order by order in eps | `eps_integration`, `solution_assembly` | `solordp[oo]=intexp[Expand[dxse.solord[oo-1]],x,prec]` (product of the expanded DE matrix with the previous order, truncation, rule-based integration with the table of primitives), collection and rescaling |
| matching at the segment boundaries | `boundary_prepare`, `bc_equations`, `bc_solve`, `bc_apply` | matching equations at the boundary point, `NSolve[..., WorkingPrecision -> 2 acc]` (two-loop) / `Solve` (one-loop) for the integration constants, `SetAccuracy`, `Rationalize` |
| error estimate and consistency checks | `error_estimate`, `consistency_checks`, `spurious_log_check`, `sqrt_cut_check`, `transport_finish` | `esterr`, `CheckSmallDenCan`, `CheckSpuriousLogs`, `CheckSpuriousSR` |
| writing the boundary values | `save_boundary` | `SaveExpmRegion` / `SaveExpm`: series at the end point, `Put` of the boundary file (one-loop: appended to the grid) |
| masters, projection, output | `read_masters`, `projection`, `delete_temp_files`, `output`, `load_ff_expressions` | the eight (four) files read back, substitution into `FFlist`, `Rationalize`, output (two-loop: through an external `python3`) |
| inputs and per-family setup | `parse_inputs`, `load_de_matrices`, `load_grid_index`, `family_loop`, start-up stages | argument parsing and rationalisation; per family the DE data (a cache lookup when preloaded) |

`profile_stages.py` (`STAGES`) has a one-line definition of every stage; `old_profile.json` repeats them.

## Checks

- **Results unchanged:** every evaluation of the instrumented tree printed the same digits as the reference
  (`benchmarks/reference/mc200.json`, same mode): W, Z persistent 44 + 52 (both runs, warm-ups included),
  top persistent 22, system-call 12 (W, Z) and 6 (top). The control runs also reproduced the reference.
- **Total time unchanged:** instrumented over control, same points at the same time, per evaluation CPU
  time: median 1.003 (0.975 to 1.029, 36 evaluations) for W, Z and 1.000 (0.953 to 1.037, 18) for top.
  Against the reference runs (two days earlier): 0.963 for W, Z (the control also 0.963: younger kernels,
  see caveats) and 1.002 for top; system-call wall time 0.985 (W, Z) and 0.965 (top).
- **Coverage:** the stages account for 99.4 % (W, Z) and 99.8 % (top) of the request wall time; the probes
  took 0.56 % and 0.17 % (1.7 % in the repetition with the product counters).

## Results: two-loop W and Z form factors (persistent mode, per evaluation, i.e. per boson)

Median seconds per evaluation and, in brackets, the stage group's share of the stratum's summed time (%).
"Table-weighted" weights the strata with their shares of the old Monte Carlo table (bulk 87 %), i.e. it is
the profile of the average point of that table (mean 17.0 s per boson in this sample).

| stage group | bulk | threshold | threshold_deep | collinear | tev | multi_tev | all | table-weighted share |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| start point and boundary file | 0.681 (4.7) | 0.732 (4.2) | 0.732 (0.8) | 0.753 (0.6) | 0.739 (2.3) | 0.759 (1.1) | 0.738 (1.2) | 4.1 |
| singularities and segments of the contour | 0.633 (4.3) | 0.656 (3.7) | 0.656 (0.7) | 0.658 (0.5) | 0.649 (2.0) | 0.654 (0.9) | 0.652 (1.1) | 3.7 |
| expansion of the DE on each segment | 3.02 (21.8) | 3.37 (20.2) | 20 (19.6) | 23 (17.9) | 5.29 (20.0) | 6.75 (16.8) | 5.42 (18.6) | 21.2 |
| integration order by order in eps | 5.02 (38.1) | 7.78 (46.1) | 62 (61.4) | 71 (59.5) | 11 (53.8) | 24 (64.0) | 15 (58.9) | 42.2 |
| matching at the segment boundaries | 2.25 (16.0) | 2.36 (13.4) | 7.82 (7.4) | 11 (8.9) | 4.14 (11.8) | 4.4 (9.5) | 3.76 (9.4) | 14.6 |
| error estimate and consistency checks | 1.06 (8.8) | 1.27 (7.3) | 9.43 (8.4) | 13 (11.3) | 1.9 (7.1) | 2.83 (6.3) | 2.03 (8.8) | 8.7 |
| writing the boundary values | 0.263 (1.8) | 0.238 (1.4) | 0.73 (1.0) | 0.874 (0.7) | 0.255 (0.9) | 0.296 (0.5) | 0.29 (0.8) | 1.7 |
| masters, projection, output | 0.636 (4.3) | 0.631 (3.6) | 0.631 (0.7) | 0.669 (0.5) | 0.644 (2.0) | 0.638 (0.9) | 0.639 (1.1) | 3.7 |
| inputs and per-family setup | 0.0194 (0.1) | 0.0196 (0.1) | 0.0184 (<0.1) | 0.021 (<0.1) | 0.0197 (<0.1) | 0.0204 (<0.1) | 0.0195 (<0.1) | 0.1 |
| **total** | 15 | 17 | 101 | 121 | 25 | 41 | 28 | 100 |

Largest single stages (table-weighted share; pooled share in brackets): `eps_integration` 40.9 % (56.9),
`dlog_series` 14.0 % (12.1), `bc_solve` (the `NSolve` calls) 12.9 % (7.4), `error_estimate` 6.3 % (7.7),
`start_point_search` 3.5 % (1.1), `projection` 3.4 % (1.0), `de_on_contour` 3.2 % (1.6),
`truncation_order_search` 2.3 % (3.6), `contour_checks` 2.1 % (0.6); everything else below 2 % each.
The repetition reproduces the group shares within 1.2 percentage points (writing the boundary values: 0.8
then 2.3 %, file-system latency).

Operation counts per evaluation (median; maximum in brackets):

| count | bulk | threshold | threshold_deep | collinear | tev | multi_tev | all |
| --- | --- | --- | --- | --- | --- | --- | --- |
| segments (8 transports) | 8 (8) | 8 (8) | 20.5 (29) | 24 (24) | 8 (13) | 8 (24) | 8 (29) |
| segments per transport | 1 (1) | 1 (1) | 2.5 (5) | 3 (3) | 1 (4) | 1 (3) | 1 (5) |
| series order per segment | 15 (20) | 20 (25) | 35 (85) | 35 (80) | 20 (65) | 25 (65) | 25 (85) |
| order-search iterations per segment | 2 (3) | 3 (4) | 6 (16) | 6 (15) | 3 (12) | 4 (12) | 4 (16) |
| restarts after a too-large error estimate | 0 (2) | 0 (0) | 0 (1) | 6 (11) | 2 (6) | 6 (12) | 1 (12) |
| `NSolve` calls for integration constants | 32 (40) | 32 (32) | 86 (116) | 120 (140) | 54 (64) | 56 (144) | 48 (144) |
| digits of the series coefficients (acc + order) | 115 (120) | 120 (125) | 135 (185) | 135 (180) | 120 (165) | 125 (165) | 125 (185) |
| monomials of the expanded DE per segment | 8652 (14770) | 10710 (17210) | 20520 (56930) | 19330 (53620) | 13900 (43690) | 13900 (43690) | 14260 (56930) |
| coefficient products formed by `Expand` (repetition) | 2.5e6 | 4.2e6 | 4.4e7 | 5.0e7 | 5.9e6 | 1.4e7 | 8.4e6 (7.9e7) |

**Precision.** `acc = 100` digits; the expanded DE carries 101 to 178 digits (median 115), the boundary
values are set to accuracy 150, the integration constants are solved with `WorkingPrecision -> 200`, the
singularities of the line with 320 digits, and the square-root letters are expanded to order 200 at 300
digits. The masters at the end of a segment are accurate to about 118 digits (absolute; 106 to 120), while
the target of the transport is 1e-16 and 16 significant digits are printed; `$MaxExtraPrecision` is 100.

**Cost per transport does not depend on the distance.** Almost all transports have one segment; their wall
time is 2.6 to 3.9 s (median per distance bin) whether the start point is 1e-4 or more than 10 away
(distance median 0.015 in units of mV^2: the grid was filled with points of the old runs). The cost is the
fixed price of one symbolic high-precision expansion of a 48 x 48 or 61 x 61 DE at order 15 or more; the
expensive strata pay more segments, higher orders and restarts near thresholds and collinear limits. The
non-planar family takes 68 % of the transport time. The non-planar transport at the (s,u) crossing, which
no form factor uses, costs 15.6 % of the W, Z time (13.5 % in bulk).

## Results: one-loop top amplitude (persistent mode, reset grid as in the reference)

| stage group | bulk | threshold | threshold_deep | collinear | tev | multi_tev | all | table-weighted share |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| start point and boundary file | 0.114 (0.3) | 0.11 (0.2) | 0.105 (0.1) | 0.109 (0.2) | 0.107 (2.6) | 0.108 (0.7) | 0.108 (0.2) | 0.3 |
| singularities and segments of the contour | 0.652 (1.5) | 0.646 (0.9) | 0.664 (0.7) | 0.664 (1.0) | 0.764 (18.7) | 0.667 (4.5) | 0.655 (1.3) | 1.4 |
| expansion of the DE on each segment | 44 (83.7) | 56 (85.6) | 85 (87.8) | 57 (84.8) | 2.43 (65.4) | 12 (81.2) | 47 (85.4) | 84.0 |
| integration order by order in eps | 5.18 (10.4) | 6.59 (10.0) | 8.66 (8.7) | 5.94 (8.9) | 0.372 (9.2) | 1.51 (10.8) | 5.47 (9.4) | 10.3 |
| matching at the segment boundaries | 0.721 (1.5) | 0.91 (1.4) | 1.18 (1.2) | 0.788 (1.2) | 0.0289 (0.7) | 0.151 (1.0) | 0.744 (1.3) | 1.5 |
| error estimate and consistency checks | 1.1 (2.1) | 0.935 (1.4) | 1.36 (1.4) | 1.49 (2.2) | 0.0549 (1.3) | 0.164 (1.2) | 0.963 (1.7) | 2.0 |
| writing the boundary values | 0.123 (0.5) | 0.214 (0.4) | 0.125 (0.1) | 0.102 (1.7) | 0.0312 (0.9) | 0.0464 (0.3) | 0.0984 (0.6) | 0.5 |
| masters, projection, output | 0.0323 (<0.1) | 0.0329 (<0.1) | 0.0312 (<0.1) | 0.0366 (<0.1) | 0.0323 (0.8) | 0.0312 (0.2) | 0.0321 (<0.1) | <0.1 |
| **total** | 52 | 66 | 97 | 66 | 3.84 | 14 | 56 | 100 |

One stage dominates: `truncation_order_search` takes 81.6 % (table-weighted; 82.6 % pooled). In this
older engine (`ExpCan3_Resc.m`) the loop raises the series order in steps of 10 from 1 and, at every step,
recomputes the series of all 19 dlogs from scratch at 200 digits and compares them with the exact values;
it needs a median of 6 iterations (up to 8) per segment to reach order 61 (up to 81). `eps_integration`
follows with 9.5 %, everything else is below 1.5 % each. The two-loop engine (`ExpCan4_Reg.wl`) searches
the order on the cheaper series of 1/letters (2.3 %) and expands the dlogs once (`dlog_series`).

Counts per evaluation (median, maximum): 4 transports; 25 (66) segments, i.e. 4 (22) per transport;
series order 61 (81); 100 (264) `Solve` calls; 9 masters, 23 letters, 927 monomials in the expanded DE;
3.1e6 coefficient products in the eps integration. Precision: `acc = 200`; series coefficients at 211 to
281 digits (median 261), singularities with 520 digits, square-root letters to order 220 at 420 digits.

**Grid lookup and growth.** The grid lookup is cheap (`grid_index_read` 0.1 s per evaluation, 0.2 %): the
index of 317 points (plus the points written by earlier crossings of the same call) is re-read and parsed at
every crossing, filtered to the 74 to 149 points of the same sign region, and the nearest is taken. The
transports are long because the grid is sparse (start-point distance median 6.6 in units of mT^2), hence
4 segments per transport against 1 for W, Z. 15 of the 72 crossings started from a point that an earlier
crossing of the same call had just added. With the reset grid (reference) nothing survives the call; in the
old production the grid kept growing (`README.md`: 2.5 times cheaper after about 25 calls per grid), which
shortens the transports but leaves the cost per segment (median 1.7 s) unchanged.

## Results: start-up (paid once per kernel in persistent mode, once per call in system-call mode)

- **Persistent kernel, once:** script start at 1.9 s of session time (kernel start and loaders), package
  0.66 s (definitions and the symbolic table of primitives of Log^n x^m, built with `Integrate`), the four
  grid indices of W and Z 0.78 s, the DE matrices and letter lists 0.25 s, `FFlist.mx` 0.03 s: ready after
  3.6 s (top: 2.9 s). The first request of a kernel adds about 3 s of autoloading: the first
  `ImportString[..., "CSV"]` (argument parsing) loads the Import framework (3.1 and 3.3 s in two kernel
  starts; 5 ms afterwards).
- **System-call mode, per evaluation** (W, Z: 12 calls, median 39 s; top: 6 calls, median 54 s):

| part of a call | W, Z median s (fraction %) | top median s (fraction %) |
| --- | --- | --- |
| kernel start (session time when the script starts) | 1.3 (3.5) | 1.57 (4.6) |
| loading: package, DE matrices, grid index, form factors | 1.43 (3.9) | 0.695 (1.4) |
| first use of `ImportString` CSV in the argument parsing | 2.99 (8.4) | 3.06 (6.2) |
| transports | 32 (79.9) | 47 (86.2) |
| process exit after the output | 0.336 (0.7) | 0.476 (1.0) |

## Main findings

1. **W, Z:** 96 % of an evaluation (table-weighted; 99 % pooled) is spent in the eight transports; the
   start-point search and boundary files, and the projection and output, are about 4 % each. Inside the
   transports the cost is symbolic series arithmetic at about 110 to 185 digits: the order-by-order
   integration (`Expand` of the DE matrix times the previous
   order, then rule-based integration; 42 % table-weighted, 59 % pooled, 2.5e6 coefficient products for a
   bulk point and up to 8e7), the series expansion of the DE on each segment (21 %), and the matching of
   integration constants with `NSolve` at 200 digits, 4 calls per segment (15 %); error estimates and
   checks add 9 %.
2. **Steps per transport:** one segment for bulk, threshold and TeV points (median), 2.5 to 3 for deep
   threshold and collinear points (maximum 5); series order 15 (bulk) to 35, at most 85; restarts after a
   too-large error estimate at collinear and multi-TeV points (6 per evaluation). The cost of a transport is
   fixed (~2 to 4 s per segment) rather than proportional to the distance travelled, and one of the eight
   transports (15.6 % of the time) is never used.
3. **Top loop:** 82 % is the repeated, from-scratch series expansion of the dlogs in the order search at
   200 digits; the transports are long (4 segments, order about 60 to 80) because its grid is sparse.
4. **Precision:** the old code carries roughly 100 digits more than the 16 it prints (two-loop: 100 to 185
   digits in the series, 200 in the solver, 320 for the singularities; one-loop: 200 to 281, 520).
5. **Start-up** is a small part in persistent mode (3.6 s per kernel plus about 3 s on the first request)
   and about 13 % (top) to 17 % (W, Z) of a call in system-call mode, half of it the first-use
   autoloading of `ImportString`.

## Caveats

- Three points per stratum, at the middles of the terciles of each stratum's cost; the most expensive sixth
  of a stratum (which looks like the collinear and deep-threshold profile: more segments, higher orders, a
  larger eps-integration share) is not sampled, so the table-weighted shares are indicative, and the
  table-weighted mean (17.0 s per boson) is below the reference mean (22 s per boson). Per-stratum medians
  are over 6 evaluations (W and Z) or 3 (top).
- Seconds depend on the host load (load average 150 to 280); compare fractions and counts. Stage times are
  wall times; CPU time is 98.3 to 98.4 % of the wall time in the stages, and its shares are in the JSON
  (`cpu_share`).
- The kernels of these runs served 2 to 4 requests each; those of the two-loop reference served about 25
  without clearing their caches, which makes requests up to about 8 % slower (`README.md`); this matches
  the instrumented and control runs both at 0.963 of the reference.
- A stage ends at a statement boundary of the old code; for example `eps_integration` is the single
  statement `intexp[Expand[dxse.solord[oo-1]],x,prec]`, so the product, the truncation and the rule-based
  integration are not separated (the product count says how large the product is).
- The coefficient-product counters were added after the first W, Z run; they come from the repetition.
  `de_precision` is the minimum `Precision` over the numbers of the expanded DE, ignoring inexact zeros.
- One-off autoloading is excluded from the persistent figures (warm-up requests) and measured separately.

## Reproducing

```
source $PP_HJ_WORKSPACE/SCRATCHPAD/ops/env.sh                  # WOLFRAM_KERNEL, WOLFRAMINIT
cd benchmarks/old_code
python3 profile_stages.py setup                                # instrumented tree: SCRATCHPAD/work/speedup/old/runtree
python3 profile_stages.py sample                               # sample.json
python3 profile_stages.py run --name prof_ew_per  --control ctl_ew_per  --workers 4
python3 profile_stages.py run --name prof_top_per --control ctl_top_per --workers 4 --channels top
python3 profile_stages.py run --name prof_ew_sys  --mode syscall --channels Z,W --workers 4 --ids <6 ids>
python3 profile_stages.py run --name prof_top_sys --mode syscall --channels top --workers 4 --ids <6 ids>
python3 profile_stages.py run --name prof_ew_per2 --workers 8
python3 profile_stages.py reduce --markdown $PP_HJ_WORKSPACE/SCRATCHPAD/work/speedup/old/old_profile_tables.md
```

The 6 system-call points are the middle point of each stratum: `mc200-15654, 10772, 25310, 09657, 22508,
22444`. The runs were made on 2026-11-29 between 02:06 and 02:42 UTC (Mathematica 15.0.1); the command lines
are logged in `SCRATCHPAD/work/speedup/old/runs/commands.txt`. The setup that added the product counters
was rerun between the first W, Z run and the top runs (the first W, Z run used the tree without them).
