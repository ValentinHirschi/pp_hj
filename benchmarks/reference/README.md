# Old-code reference results (`benchmarks/reference`)

Results of the old higgsew Mathematica code on the point sets of `benchmarks/points`, with the
measurements taken while producing them. Everything here is generated; see
`benchmarks/old_code/README.md` for how, and `SUMMARY.md` for the timing, memory and failure tables.

| file | content |
| --- | --- |
| `check_sa.json` | the check_sa point of the user's email: W, Z and top form factors in both modes, with repetitions |
| `mc200.json` | the 200 Monte Carlo points: W, Z and top in both modes |
| `scan.json` | the regular scan (persistent mode only), if present |
| `kernel_startup.json` | cost of a bare kernel start in three runtime configurations (`measure_startup.py`) |
| `SUMMARY.md` | tables made from the documents above (`summarize.py`) |

## Schema `pp_hj.old_code_reference.v1`

One JSON object per point set:

- `point_set`, `points_file`, `points_sha256`: the point set the results belong to (the SHA-256 is of the
  file in `benchmarks/points`).
- `old_code`: the old plugin revision, the masses passed to the scripts (as the `%.17e` strings the old C++
  bridge printed) and the parameters used for `matrix_elements`.
- `conventions`: a short reminder of the conventions below.
- `runs`: one entry per run of `run_benchmark.py` that contributed: mode, channels, number of pinned
  kernels and the chosen CPUs with their idle fraction, host description with the load average at the
  start, Mathematica version, runtime environment, time limit, start time, total wall time, and for
  persistent runs the kernel statistics (start-up time, start-up plus one-off loading, peak memory at exit).
- `summary`: timing statistics, failure counts, agreement between the modes and transport statistics
  (the numbers behind `SUMMARY.md`).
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

## Schema `pp_hj.old_code_kernel_startup.v1`

`configurations.<name>.empty_script.runs[]` and `.median`: wall, user and system time, peak memory and
thread count of a kernel that runs an empty script; `check_sa_W_call`: the same for one evaluation of the
check_sa W point through `run_syscall.wl`, with `reproduces_email`.
