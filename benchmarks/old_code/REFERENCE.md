# Schemas of the point sets and of the old-code reference results

The JSON files live in `benchmarks/points` (inputs) and `benchmarks/reference` (results of the old code
with the measurements taken while producing them). Everything in `benchmarks/reference` is generated; see
`README.md` in this directory for how, and `SUMMARY.md` for the timing, memory and failure tables.

| file | content |
| --- | --- |
| `points/check_sa.json` | the check_sa point of the user's email |
| `points/mc200.json` | 200 points drawn with a fixed seed from the old Monte Carlo table, stratified |
| `points/scan.json` | regular 10 x 10 scan in sqrt(s) and cos(theta*) for plots |
| `reference/check_sa.json` | check_sa: W, Z and top form factors in both modes, with repetitions |
| `reference/mc200.json` | the 200 Monte Carlo points: W, Z and top in both modes |
| `reference/scan.json` | the scan (persistent mode only) |
| `reference/kernel_startup.json` | cost of a bare kernel start in several runtime configurations (`measure_startup.py`) |
| `reference/extra_measurements.json` | paired comparisons between runs: preloading, cache clearing, growing one-loop grid, system-call overhead (`collect_extra.py`) |
| `reference/summary.json` | the statistics behind `SUMMARY.md`, per point set (`summarize.py`) |

## Schema `pp_hj.points.v1` (point sets)

One JSON object: `name`, `description`, `conventions` (the definitions below, repeated in every file),
set-specific header keys (`parameters` for check_sa; `source_table`, `seed`, `sampler`, `strata` for
mc200; `scan_axes` for the scan), `n_points` and `points`. Each point has

- `id`: unique name (`mc200-<row>` carries the zero-based row of the old table).
- `momenta`: four rows (E, px, py, pz) in GeV in MadGraph leg order g(p1) g(p2) > H(p3) g(p4), p1 and p2
  incoming. `momenta_exact: false` (check_sa only) marks momenta known to the printed digits only.
- `s`, `t`, `u`: s = (p1 + p2)^2, t = (p1 - p4)^2, u = mH^2 - s - t in GeV^2. `s` and `t` are the
  authoritative inputs of the form-factor codes: they are computed in IEEE double precision with exactly
  the expression of the old C++ bridge (for check_sa they are the values the old bridge printed).
- `mH` (GeV), `G` (strong coupling g_s), `alpha_s` = G^2 / (4 pi), `mu_r` (renormalisation scale, GeV).
- `old_code_args`: `s`, `t`, `mH` as the strings the old bridge passed to Mathematica (`%.17e`); the runner
  appends the boson or top mass.
- `sqrt_s`, `pt` (transverse momentum of the gluon), `eg_star` = (s - mH^2) / (2 sqrt_s) (gluon energy in
  the partonic rest frame), `cos_theta_star` = 1 + 2 t / (s - mH^2).
- `tags`: any of `multi_tev` (sqrt_s >= 2 TeV), `tev` (1 to 2 TeV), `soft` and `near_threshold`
  (eg_star < 2 GeV), `deep_soft` (eg_star < 0.1 GeV), `collinear` (min(-t, -u)/(s - mH^2) < 1e-3),
  `low_pt` (pt < 1 GeV), `outside_old_grid_range` (sqrt_s > 4381 GeV or pt outside 0.0053 to 2183 GeV, the
  range covered by the old boundary grid), `check_sa`, `bulk`.
- mc200 only: `stratum` (the stratum the point was drawn from), `table_row`, `table_me` (the value stored
  in the old table: the old code's averaged 2 Re(EW HEFT^*) at that point with the row's G).
- scan only: `scan_sqrt_s`, `scan_cos_theta_star`.

## Schema `pp_hj.old_code_reference.v1`

One JSON object per point set:

- `point_set`, `points_file`, `points_sha256`: the point set the results belong to (the SHA-256 is of the
  file in `benchmarks/points`).
- `old_code`: the old plugin revision, the masses passed to the scripts (as the `%.17e` strings the old C++
  bridge printed) and the parameters used for `matrix_elements`.
- `conventions`: a short reminder of the conventions below.
- `runs`: one entry per run of `run_benchmark.py` that contributed, named after its directory (`name`;
  `name_at_start` if the directory was renamed afterwards; `complete` is false for a run stopped before
  its end): mode, channels, number of pinned
  kernels and the chosen CPUs with their idle fraction, host description with the load average at the
  start, Mathematica version, runtime environment, time limit, start time, total wall time, and for
  persistent runs the kernel statistics (start-up time, start-up plus one-off loading, peak memory at exit).
- `summary`: the numbers behind `SUMMARY.md`. Every statistics block holds `n`, `median`, `mean`, `p10`,
  `p90`, `min`, `max`.
  - `timing.<mode>.<channel>` for the channels `W`, `Z`, `top`: `n_evaluations`, `n_ok`, `wall_s`, `cpu_s`
    (user plus system), `max_rss_mb`, `wall_s_all_including_failures`; syscall also `kernel_boot_s` and
    `script_wall_s`; persistent also `wall_s_excluding_first_request_of_each_kernel` and
    `peak_bytes_during_request_mb`. Statistics are over successful evaluations.
  - `timing.<mode>.W+Z` and `timing.<mode>.W+Z+top`: `n_points`, `wall_s`, `cpu_s` of the sum over the
    channels at one point, for the points where all of them succeeded.
  - `failures.<mode>.<channel>`: `n_evaluations`, `n_failed`, `failure_rate`, `by_reason` (counts per
    short failure label).
  - `agreement.<channel>`: `n_points_with_both_modes`, `n_ok_in_both`, `n_identical_printed_digits`,
    `n_same_status`, and with repetitions `n_repetitions`, `n_repetitions_identical`.
  - `transports.<channel>` (persistent mode): `n_transports`, `n_already_on_grid`, and statistics of
    `segments`, `distance` and `wall_s` per transport (`by_family_wall_s` per integral family).
  - mc200 only, `w_plus_z_by_stratum` and `top_by_stratum`: `channels`, `strata.<name>` with
    `share_of_table` (fraction of the old table's rows in the stratum), `definition`, and per mode
    `n_points`, `n_failed`, `wall_s`, `cpu_s` (per point, summed over the channels) and `max_rss_mb`;
    `population_weighted_mean.<mode>` with `wall_s` and `cpu_s`: the stratum means weighted with the
    strata's shares, i.e. the expected cost of an average point of the old Monte Carlo table.
- `results`: one entry per point, in the order of the point set:
  - `id`, `s`, `t`, `mH`, `alpha_s`, `old_code_args`, `tags` (and `stratum`, `table_me`, `sqrt_s`, `pt`
    when the point set has them): copied from the point set.
  - `W`, `Z`, `top`: the channels that were run. Each holds `syscall` and/or `persistent` (described
    below), `modes_agree` (same status and identical printed digits in both modes) and, when a channel and
    mode was evaluated more than once, `repetitions` (run, mode, status, values, `identical_to_reference`).
  - `matrix_elements`: helicity- and colour-summed, averaged squared matrix elements assembled from the
    old form factors with `old_me.py` and the point's `alpha_s`: `heft2` = |HEFT|^2, `ew2` = |EW|^2 (W and
    Z coherent), `ew_heft` = 2 Re(EW HEFT^*), `ew_heft_w` / `ew_heft_z` (one boson only), `top2` =
    |top loop|^2; `null` when a form factor is missing. `ew_heft_over_table_minus_1` compares with the
    value stored in the old Monte Carlo table.

### An evaluation (`syscall` or `persistent`)

Common keys:

- `status`: `ok`; `error` (the old code aborted with an entry in its error log, text in
  `failure_reason`); `timeout` (time limit reached); `nan`, `malformed`, `no_output` (no usable output
  stream); `crash` (persistent kernel died).
- `values`: eight strings exactly as the old code printed them, Re F1..F4 then Im F1..F4, or `null`.
  Two-loop channels: the old normalisation including -1/(4 pi)^4 and mV^-4. Top: including i/(16 pi^2)
  and mT^-3.
- `wall_s`, `user_s`, `sys_s`: seconds. `max_rss_kb`: peak resident set size in kB.
- `cpu`: the logical CPU the kernel was pinned to. `run`: name of the run.

`syscall` (one kernel start per evaluation; times and memory are those of the whole process, from
`wait4`): additionally `kernel_boot_s` (session time when the loader starts, i.e. the kernel start-up),
`script_wall_s`, `script_cpu_s` (the old script proper, measured inside the kernel),
`kernel_max_memory_bytes` (Mathematica's own peak), `exit_code`, `involuntary_context_switches`,
`loadavg_start`, `started_utc`.

`persistent` (one kernel for many evaluations; everything is measured inside the kernel for this
request): `wall_s` is elapsed time, `user_s` / `sys_s` the CPU time of the process during the request,
`max_rss_kb` the kernel's `VmHWM` at the end of the request (cumulative), `peak_bytes_during`
(`MaxMemoryUsed` of the request above the memory in use at its start), `mem_in_use_bytes` (after the
request), `index_in_kernel` (1 for the first request a kernel served: it carries about 3 s of one-off
autoloading), `kernel_generation`, `time_to_transports_done_s`, `time_to_form_factors_done_s`, and
`transports`: one entry per master-integral transport (two families times four crossings):
`family`, `crossing` (1..4: (s,u), (s,t), (u,t), (t,s)), `segments` (number of series-expansion segments;
0 if the point was already on the grid), `distance` and `start` / `end` (Euclidean distance and the
points in (s, t, mH^2)/mV^2), `delta_start` / `delta_end` (the old code's accumulated error estimate),
`wall_s`.

## Schema `pp_hj.old_code_extra.v1` (`extra_measurements.json`)

`comparisons` holds up to four kinds of paired comparison, each over the evaluations (point and channel)
that succeeded in both runs of a pair: `runs` (the two run names under their labels), `n_common_ok`,
statistics of the time per evaluation in each run (`<label>_s`) and of the difference
(`<label_a>_minus_<label_b>_s`), `sum_ratio` (ratio of the summed times), `n_identical_printed_digits`,
`max_relative_difference_of_values` (component by component), `max_difference_relative_to_largest_value`
(max_i |a_i - b_i| / max_i |a_i| per evaluation, maximised over the evaluations), `note`.

- `preload` (labels `per_request`, `once`): static data reloaded per request as in the original fifo script
  versus loaded once.
- `clear_cache.<cleared run>` (labels `as_is`, `cleared`): persistent kernels as the old code leaves them
  versus `ClearSystemCache[]` after each request; also `channels`, `memory_as_is` / `memory_cleared`
  (statistics of the memory in use after the request and of `VmHWM`, MB), `growth_per_request_as_is_mb` /
  `growth_per_request_cleared_mb` (increase of the memory in use from one request of a kernel to the next,
  over all evaluations of the run), and `time_ratio_as_is_over_cleared_by_memory_in_use` (median time
  ratio binned by the memory the as-is kernel had in use, in GB).
- `hj1l_grow` (labels `reset`, `grow`): one-loop script in system-call mode with the grid reset before
  each call versus growing as in the old production.
- `syscall_overhead.<syscall run>` (labels `syscall_script`, `persistent`): time of the old script inside
  the system-call kernel (without the kernel start-up) versus the persistent request; also
  `syscall_script_minus_persistent_excluding_first_requests_s`, `syscall_kernel_boot_s` and
  `n_left_out_slow_kernel_start` (evaluations whose kernel start-up exceeded 3 s, see `README.md`).

## Schema `pp_hj.old_code_summary.v1` (`summary.json`)

`point_sets.<set>`: `runs` and `summary` copied from the reference document of the set (above);
`comparisons`: the `comparisons` of `extra_measurements.json`; `kernel_startup.<configuration>`:
`empty_script_median` and the main numbers of `check_sa_W_call` from `kernel_startup.json`.

## Schema `pp_hj.old_code_kernel_startup.v1`

`host`, `mathematica_version`, `pinned_cpu`, `started_utc`; `configurations.<name>`: `environment`,
`pinned`, `fresh_user_base_directory` (every start with a new, empty user base directory, i.e. as the
first start of a fresh installation), `empty_script.runs[]` and `.median` (wall, user and system time,
peak memory, thread count, kernel start-up time and, for the fresh configurations, the user base
directory the kernel reported, of a kernel that runs an empty script) and `check_sa_W_call` (the same for
one evaluation of the check_sa W point through `run_syscall.wl`, with `reproduces_email`; not for the
fresh configurations). `additional_measurements[]`: host state and configuration names of later
measurements merged into the document with `--merge`.
