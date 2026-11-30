// pp_hj provisional benchmark document.
// The numbers in tables, figures and formatted expressions are read from benchmark/data/numbers.json;
// the figures are benchmark/figures/*.svg. The prose also names specific rows, runs, counts and sample
// sizes by hand; re-read it when the data change. Rebuild: see benchmark/README.md.
// Sources of every number: benchmark/SOURCES.md.

#let N = json("benchmark/data/numbers.json")
#let H = N.headline
#let F = N.ew_table_full
#let B = N.bench
#let O = N.old
#let TR = N.transcribed
#let tv(k) = TR.at(k).value

// ------------------------------------------------------------------ number formatting
#let _pad(s, n) = {
  let parts = s.split(".")
  let ip = parts.at(0)
  if n <= 0 { return ip }
  let fp = if parts.len() > 1 { parts.at(1) } else { "" }
  while fp.len() < n { fp = fp + "0" }
  ip + "." + fp.slice(0, n)
}
#let _minus(s) = s.replace("-", "−")
#let _group(s) = {
  // thousands separators in the integer part
  let neg = s.starts-with("-")
  let body = if neg { s.slice(1) } else { s }
  let parts = body.split(".")
  let ip = parts.at(0)
  let out = ""
  let k = ip.len()
  for (i, ch) in ip.clusters().enumerate() {
    if i > 0 and calc.rem(k - i, 3) == 0 { out += "," }
    out += ch
  }
  let res = if parts.len() > 1 { out + "." + parts.at(1) } else { out }
  if neg { "-" + res } else { res }
}
#let fixed(x, n) = _pad(str(calc.round(float(x), digits: n)), n)
#let _e10(x) = {
  let a = calc.abs(float(x))
  let e = int(calc.floor(calc.log(a, base: 10)))
  if a >= calc.pow(10.0, e + 1) { e += 1 }
  if a < calc.pow(10.0, e) { e -= 1 }
  e
}
// scientific notation, d significant digits
#let sci(x, d: 3) = {
  let x = float(x)
  if x == 0 { return [0] }
  let e = _e10(x)
  let m = x / calc.pow(10.0, e)
  let mr = calc.round(m, digits: d - 1)
  if calc.abs(mr) >= 10 { mr = mr / 10; e += 1 }
  let ms = _minus(fixed(mr, d - 1))
  [#ms#h(0.1em)×#h(0.1em)10#super(typographic: false)[#_minus(str(e))]]
}
// plain or scientific depending on the magnitude, d significant digits
#let num(x, d: 3) = {
  let x = float(x)
  if x == 0 { return [0] }
  let a = calc.abs(x)
  if a >= 1e-3 and a < 1e6 {
    let e = _e10(x)
    let dec = calc.max(0, d - 1 - e)
    [#_minus(_group(fixed(x, dec)))]
  } else { sci(x, d: d) }
}
#let ig(n) = [#_group(str(calc.round(float(n))).split(".").at(0))]
#let pct(x, d: 2) = [#fixed(100 * float(x), d)~%]
#let pmv(x, se, d: 1) = [#fixed(x, d)~±~#fixed(se, d)]
#let xr(x, d: 3) = [#sym.times#num(x, d: d)]
#let rng(a, b, d: 2) = [#num(a, d: d)–#num(b, d: d)]
// memory in MiB (2^20 B), rounded to an integer
#let mib(x) = ig(x)

// ------------------------------------------------------------------ page and text
#let provisional-red = rgb("#b42318")
#set document(title: "pp_hj benchmark (provisional)", author: "pp_hj", date: datetime(year: 2026, month: 11, day: 28))
#set page(
  paper: "a4",
  margin: (x: 1.8cm, top: 2.2cm, bottom: 1.9cm),
  header: context {
    if counter(page).get().first() > 1 {
      set text(size: 7.5pt)
      grid(columns: (1fr, auto), align: (left, right),
        [pp\_hj against the higgsew plugin: validation, timing, memory],
        box(fill: provisional-red, inset: (x: 4pt, y: 2pt), radius: 1.5pt,
          text(fill: white, weight: "bold")[PROVISIONAL · development branches, 2026-11-28]))
      v(-2pt)
      line(length: 100%, stroke: 0.4pt + luma(170))
    }
  },
  footer: context {
    set text(size: 7.5pt, fill: luma(90))
    grid(columns: (1fr, auto), [Numbers will be replaced by the final campaign.],
      [#counter(page).display() / #counter(page).final().first()])
  },
)
#set text(font: "Libertinus Serif", size: 9.6pt, lang: "en")
#set par(justify: true, leading: 0.56em, spacing: 0.85em)
#set heading(numbering: "1.1")
#show heading.where(level: 1): it => { v(0.5em); set text(size: 12.5pt); it; v(0.15em) }
#show heading.where(level: 2): it => { v(0.2em); set text(size: 10.5pt); it }
#show raw: set text(font: "DejaVu Sans Mono", size: 7.6pt)
#show figure.caption: set text(size: 8.4pt)
#set figure(gap: 0.5em)
#show figure: set block(above: 0.9em, below: 0.9em)
#set table(inset: (x: 4pt, y: 2.6pt))
#show table: set text(size: 8.2pt)
#show table: set par(justify: false)
#show table.cell.where(y: 0): set text(weight: "bold")

#let note(body) = block(fill: luma(244), inset: 6pt, radius: 2pt, width: 100%, text(size: 8.6pt, body))
#let btable(columns: auto, align: auto, header: (), ..rows) = table(
  columns: columns, align: align, stroke: none,
  table.hline(stroke: 0.7pt),
  table.header(..header),
  table.hline(stroke: 0.4pt),
  ..rows,
  table.hline(stroke: 0.7pt),
)

// ------------------------------------------------------------------ title page
#align(center)[
  #v(0.4cm)
  #text(size: 19pt, weight: "bold")[pp\_hj against the higgsew plugin]
  #v(0.15cm)
  #text(size: 13pt)[Validation, timing and memory of the two-loop $p p -> h j$ amplitudes]
  #v(0.25cm)
  #text(size: 10pt)[pp\_hj · 28 November 2026]
]
#v(0.3cm)
#block(width: 100%, stroke: 1.6pt + provisional-red, inset: 9pt, radius: 3pt)[
  #text(fill: provisional-red, weight: "bold", size: 13pt)[PROVISIONAL]
  #h(0.5em) #text(weight: "bold")[Numbers from development branches as of 2026-11-28.]
  The final measurement campaign will replace every number in this document. The numbers in tables and
  figures, and most numbers in the text, are generated from the data files (`benchmark/data`); the prose also
  names specific rows, runs and sample sizes and will be revised with the new data. Expected changes:
  - *Code versions:* the EW timing and memory figures come from the verifier's reruns of the merged EW
    code (`918a020`); the implementer's earlier runs were built before the last EW commits and appear only
    as pre-merge comparisons. Section 1.4 gives the build of every run.
  - *EW engine (ew3, in flight):* exact, unsnapped $m_H^2\/m_V^2$ as the default instead of snapping
    to the grid ratio; enforcement of the per-point escalation deadline; safety without a Symbolica
    licence; reduced peak memory; a cache of the 7 s projection build.
  - *RustFlow kernel:* the numbers here use the round-1 canonical kernel (local branch,
    commit `ba601522`). The upstream pull requests \#33--\#35 were reviewed with REQUEST_CHANGES and are
    being fixed (rustflow4); the final numbers will use the merged kernel.
  - *Thread scaling* at 1, 4 and 16 threads and *full timing through the final API* (CLI and Python
    module of core3 + api, merged into integration after `8a2eea1` in `5cf5c73` and not yet measured),
    with EW, top loop and HEFT evaluated together per phase-space point.
  - *Memory* after the ew3 reduction; top-loop and per-helicity comparisons on the same 200 points
    as the EW timing.
]
#v(0.25cm)
*At a glance.* The primary metric is CPU core-seconds per phase-space point (W and Z together for
the electroweak part), averaged over the 29,175 points of the old Monte Carlo table. Old code:
table-weighted mean of 200 stratified points with its bootstrap standard error; the W+Z kernel is aged
as the old code runs it (a kernel cleared after every request is about #pct(H.old_ew_clearcache_ratio - 1, d: 1) faster, Section 4.1).
pp\_hj: process CPU over all 29,175 rows with the full-grid banks, from the merged EW code (`918a020`),
and from an earlier pre-merge build as a conservative figure; over 6000 random rows with the shipped bank; top loop:
HEFT and top loop together through the matrix-element layer on all rows. The one-core wall clock of
pp\_hj is an estimate (Section 4.1). Memory is in MiB ($2^20$ bytes). Details and caveats are in Sections 1.4 and 3--5.
#v(0.1cm)
#let FP = N.ew_table_full_premerge
#let TUg = N.v_table_tu
#btable(
  columns: (2.3fr, 2.3fr, 2.5fr, 1.45fr),
  align: (left, left, left, left),
  header: ([quantity], [old code (Mathematica)], [pp\_hj (provisional)], [speed-up]),
  [EW two-loop W+Z, core-s per point, full-grid banks], [#pmv(H.old_ew_persistent, H.old_ew_persistent_se) persistent kernel \ #pmv(H.old_ew_syscall, H.old_ew_syscall_se) fresh process per call],
    [#num(H.new_ew_full, d: 4) (all rows, merged code, #H.new_ew_full_threads threads)], [#xr(H.speedup_ew_persistent) persistent \ #xr(H.speedup_ew_syscall) fresh process],
  [same, pre-merge build (conservative)], [as above], [#num(H.new_ew_full_premerge, d: 4) (all rows, #H.new_ew_full_premerge_threads threads)], [#xr(H.speedup_ew_persistent_premerge) persistent \ #xr(H.speedup_ew_syscall_premerge) fresh process],
  [same, shipped bank], [as above], [#num(H.new_ew_shipped, d: 4) (#N.ew_table_shipped.log.rows random rows, merged code)], [#xr(H.speedup_ew_persistent_shipped) persistent \ #xr(H.speedup_ew_syscall_shipped) fresh process],
  [Top-quark loop, core-s per point], [#pmv(H.old_top_persistent, H.old_top_persistent_se) persistent (reset grid) \ #pmv(H.old_top_syscall, H.old_top_syscall_se) fresh process], [#sci(H.new_top, d: 4) (HEFT + top loop, 1 thread)], [#sym.times#sci(H.speedup_top_persistent, d: 2) persistent],
  [Wall clock per W+Z point on one core], [#pmv(H.old_ew_persistent_wall, H.old_ew_persistent_wall_se) s (persistent)], [#sym.approx~#num(H.new_ew_one_core_estimate, d: 2) s (estimate: process CPU per row #sym.times one-thread wall/CPU, Section 4.1)], [],
  [EW validation, all 29,175 table rows (old snapping convention KeepST, full-grid banks)], [reference], [median #sci(F.log.deviation.median), max #sci(F.log.deviation.max). With the provider default KeepTU, #pct(TUg.at("above_1e-5") / TUg.rows) of rows 0--#(TUg.rows - 1) deviate by more than $10^(-5)$, where the old table's own snapping is wrong (Section 3.4)], [],
  [Peak memory, EW (MiB)], [#mib(O.mc200_timing.syscall.W.rss.median) per fresh process (median); #mib(O.runs.mc200_per.kernels.final_max_rss_mb.median) persistent kernel after 50 requests (median)], [#mib(B.t1.peak_mib) (1 thread, #B.t1.points rows) to #mib(F.log.peak_mib) (#F.log.threads threads, full table, merged code; pre-merge build, #FP.log.threads threads: #mib(FP.log.peak_mib))], [],
)
#v(0.1cm)
#note[
  *Reading guide.* "Old code" is the higgsew MadGraph5_aMC\@NLO plugin, whose form factors come from
  Mathematica series expansions; Mathematica is used here only to run the old code. "pp\_hj" is the
  pure-Rust re-implementation (RustFlow canonical transport kernel in double-double and MPFR,
  Symbolica, HEPKit/FeynKIT, OneLoopMaster for the top loop). Relative deviations are
  $|"ME"_"new" \/ "ME"_"old" - 1|$ on squared matrix elements unless a Gram-norm distance of form
  factors is stated. All numbers are traceable through `benchmark/SOURCES.md`.
]

#pagebreak()
#outline(depth: 2, indent: 1.2em)
#v(0.3cm)

= Setup

== Machine
All measurements ran on the shared host itphlies: #N.machine.sockets #sym.times #N.machine.cpu_model
(#(N.machine.sockets * N.machine.cores_per_socket) cores, #N.machine.logical_cpus logical CPUs, #N.machine.numa_nodes NUMA nodes) with #fixed(N.machine.mem_total_tib, 2) TiB of
memory (MemTotal #ig(N.machine.mem_total_kb) kB). The host was shared with other users throughout: the 1-minute load average
was #num(O.load_1min_start.at(0), d: 3) to #num(O.load_1min_start.at(1), d: 3) at the starts of the old-code runs, #num(N.ranges.new_load_1min.at(0), d: 3) to #num(N.ranges.new_load_1min.at(1), d: 3) in
the `uptime` readings at the start and end of the pp\_hj EW runs used here, and #num(N.toploop_perf.load, d: 4) before the HEFT + top-loop timing. CPU time is therefore the more robust metric; wall times are given where
they were measured.

== Software
#btable(
  columns: (1.1fr, 3.4fr),
  align: (left, left),
  header: ([side], [versions]),
  [old code], [higgsew plugin, revision `aschweitzer-higgsew-b117233073e7`, written for MadGraph5\_aMC\@NLO 2.7.3
    (plugin README). The benchmark runs the plugin's Mathematica scripts directly (`expew.wls` per boson for the
    two-loop W/Z form factors, `exphj1l.wls` for the top loop), with the plugin's boundary grid; MadGraph itself is
    not run. Kernel: #O.mathematica_version.],
  [pp\_hj], [integration commit `8a2eea1` (2026-11-28 07:28 UTC; EW engine of branch `agent/ew2` at `918a020`,
    top loop and matrix-element layer of `agent/core2` at `c7aae52`). Not every run was built from exactly this
    code; Section 1.4 gives the build of each run.
    RustFlow (`symbolica-amflow`): manifest pin `8a084e10`, overridden by a local path patch to branch
    `pp-hj/fast-transport` at `ba601522` (round-1 canonical kernel, before the review of PRs \#33--\#35).
    Symbolica 3.0.2, community branch #raw(N.lock.symbolica)\; FeynKIT (gammaloop branch `feynkit`) #raw(N.lock.at("feynkit-model"))\;
    OneLoopMaster #raw(N.lock.oneloop)\; rustred #raw(N.lock.rustred) (all from `Cargo.lock`). Release profile; rustc 1.99.1 is the
    compiler on the host's path at the time of writing.],
  [boundary data], [shipped bank (`data/cache`): #ig(N.banks.shipped_records.planar) records per family,
    #ig(N.banks.shipped_bytes) B. Full-grid banks (the old grid converted within its certified errors: each value
    rounded to the binary grid 24 bits below its record's error, the rounding added to the stored error): #ig(N.banks.legacy_records.planar) planar and
    #ig(N.banks.legacy_records.nonplanar) non-planar records, #ig(N.banks.legacy_bytes) B. The comparisons with the old code use the full-grid
    banks, i.e. the same boundary data as the old code, unless "shipped" is stated.],
)

== How each side was measured
#btable(
  columns: (1fr, 3.5fr),
  align: (left, left),
  header: ([], [protocol]),
  [old code], [Each Mathematica kernel pinned to its own logical CPU, single-threaded environment
    (`OMP_NUM_THREADS=1`, `KMP_BLOCKTIME=0`, Mathematica thread options 1); up to 8 kernels at a time.
    *Persistent mode* (the primary baseline): one kernel serves many points, static data loaded once, no kernel
    start-up and no pipe latency charged; CPU = user + system time of the kernel during the request.
    *Fresh-process mode*: one kernel start per point and boson, as the plugin's default system call does; whole-process
    time and peak RSS from `wait4`. Sample: 200 points drawn from the old table in 6 strata
    (`benchmarks/points/mc200.json`); the table-weighted mean reweights the strata to their shares of the
    29,175-row table, with a stratified bootstrap (10,000 replicates). Time limit 700 s per evaluation.
    The W+Z persistent kernel is left as the old code leaves it (no `ClearSystemCache[]`, its memory grows); the
    top-loop reference clears the kernel after every request (`--clear-cache`), see Section 4.1.],
  [pp\_hj], [Release build, private rayon pool of 1, 4, 12, 14 or 16 threads, not pinned. *Process CPU* (user + system time
    of the whole process from `/proc/self/stat`) over the evaluation batch only; one-off costs (bank loading, projection build) are measured separately.
    *Engine CPU per point*: thread CPU time (`CLOCK_THREAD_CPUTIME_ID`) of the work recorded for the point; a lower bound that omits discarded
    escalation attempts (the process CPU of the full-table run exceeds the summed engine CPU by
    #pct(F.process_over_engine - 1, d: 1), in the pre-merge run by #pct(FP.process_over_engine - 1, d: 1)). The old parameter card for every comparison with old numbers;
    $alpha_s$ of each table row.],
)

== Runs and the code they were built from
The EW numbers attributed to the merged code come from the verifier's reruns on the clean `agent/ew2` tree at
`918a020`. The implementer's table runs were built earlier, from working trees before the last EW commits; their
per-row deviations are identical to those of the reruns (checked row by row in `reduce.py`), so the validation
does not depend on the build, but CPU time, wall time and memory do (Section 4.4). Times are UTC on
2026-11-28, from the `uptime` lines of the logs or from their modification time minus the reported duration.
#figure(
  btable(
    columns: (2.5fr, 0.75fr, 3.1fr, 2fr),
    align: (left, left, left, left),
    header: ([run], [UTC], [code], [used for]),
    ..N.runs.map(r => ([#r.run], [#(r.start)--#(r.end)], [#r.code], [#r.used])).flatten(),
  ),
  caption: [Runs behind the pp\_hj numbers and their builds ("compiled" = rebuilt at the start of the run; commit
    times from the branch reflogs). The old-code baseline is described in Section 1.3.],
) <tab:runs>

= Physics scope and conventions
pp\_hj computes the form factors $F_1 dots F_4$ of $g g -> H g$ (tensor structures of the old UFO model) and the
squared matrix elements of the old plugin:
- *HEFT*: closed-form tree form factors; $|"HEFT"|^2$.
- *Top-quark loop* (finite $m_t$, one loop): #tv("toploop_coefficients") rational coefficients times scalar integrals $B_0$, $C_0$, $D_0$ from
  OneLoopMaster; binary64 with automatic rescue in double-double and MPFR.
- *EW two-loop W and Z* (mixed QCD-EW): the canonical master integrals of a planar (#N.masters.at(0)) and a non-planar (#N.masters.at(1))
  family are transported numerically from stored boundary values with RustFlow's canonical kernel, then projected
  onto the form factors by a compiled Symbolica evaluator. The masters are needed at four crossings of the
  invariants, $(s,u)$, $(s,t)$, $(u,t)$, $(t,s)$; the non-planar $(s,u)$ crossing has zero weight, so a boson needs #tv("transports_per_boson")
  transports (#(2 * tv("transports_per_boson")) for W+Z).
- *Mixed QCD-EW combination as in the old code*: $|"EW"|^2$ (W and Z coherent), $2 "Re"("EW" dot "HEFT"^*)$ (the
  quantity stored in the old Monte Carlo table), $|"top"|^2$, $2 "Re"("top" dot "HEFT"^*)$, and the
  $g g -> H$ values of the old interface (HEFT tree and virtual, EW #sym.times HEFT at LO and NLO).
- Helicity-summed and per-helicity results (8 configurations, the same colour factor and average as the sum),
  and complex helicity amplitudes in HELAS phase conventions.

*Electroweak inputs.* Default: exact $alpha_"EW"^(-1) = 132.2319487142026$, giving $m_W = 80.385$ GeV exactly. The
truncated card value $alpha_"EW"^(-1) = 132.2319$ ($m_W = 80.38499404477372$ GeV) is kept as the old-card preset and is
used for every comparison with old-code numbers in this document.

*Precision target and escalation.* The user-settable target is the relative precision of the final squared matrix
elements, default $10^(-5)$. The EW engine receives an amplitude tolerance in the helicity-summed Gram norm (default
$10^(-6)$ for the $10^(-5)$ target) and climbs a ladder per point: double-double (106-bit) kernel transport from the
best-ranked source; other candidate sources; more digits, in MPFR when digits plus guard exceed 27; re-projection in
MPFR; finally RustFlow's checked transport. The top loop escalates binary64 #sym.arrow double-double #sym.arrow MPFR
(256, 512, 1024 bits). The matrix-element layer re-requests only the dominant contributions at the points that miss
the target.

*Mass-ratio snapping.* The old code accepts only $m_H^2 \/ m_V^2$ within #sci(tv("old_snap_tolerance"), d: 1) of the grid ratios 13074/5399 (W) or
14631/7775 (Z) and replaces it by that rational, keeping $s$ and $t$ ("KeepST"), so $u = m_H^2 - s - t$ moves by
$(b_"snap" - b) m_V^2$. The EW provider of `8a2eea1` also snaps but keeps $t$ and $u$ from the momenta ("KeepTU");
comparisons with the old numbers use KeepST. The exact, unsnapped ratio becomes the default with ew3 (pending);
Section 3.4 shows why it matters.

= Validation

== HEFT and the assembly
#btable(
  columns: (2.6fr, 1fr, 3fr),
  align: (left, right, left),
  header: ([comparison set], [points], [relative deviation from the old code]),
  [check_sa point, $|"HEFT"|^2$], [1], [#num(N.heft.check_sa_heft2_dev) (identical digits)],
  [check_sa, $|"EW"|^2$ and $2"Re"("EW" "HEFT"^*)$ from the old form factors], [1], [#sci(N.heft.check_sa_ew2_dev, d: 2) and #sci(N.heft.check_sa_ewheft_dev, d: 2)],
  [$g g -> H$ values of the old interface], [#N.heft.ggh_values], [max #sci(N.heft.ggh_max_dev, d: 2)],
  [old 29,175-row $|"HEFT"|^2$ table], [29,175], [below $10^(-14)$: #fixed(N.heft.below.at("1e-14"), 2)~%; below $10^(-12)$: #fixed(N.heft.below.at("1e-12"), 2)~% (so the median is below $10^(-14)$ and the 99th percentile below $10^(-12)$); below $10^(-9)$: #fixed(N.heft.below.at("1e-9"), 3)~%; max #sci(N.heft.table_max)],
)
The residuals of the HEFT table are the old code's: the binary64 result agrees with a double-double evaluation of the
same momenta to #sci(N.heft.dd_max) on the 200 most deviating rows, while the old code's literal formulas
(naive $t$, $u = m_H^2 - s - t$) evaluated in binary64 deviate by up to #sci(N.heft.literal_max).

== Top-quark loop
#btable(
  columns: (2.5fr, 0.8fr, 3fr),
  align: (left, right, left),
  header: ([comparison set], [points], [deviation]),
  [check_sa, $|"top"|^2$ against the old number], [1], [#sci(N.toploop_old.check_sa_dev, d: 2) relative],
  [form factors against fresh runs of the original `exphj1l.wls` (125 GeV to 100 TeV, thresholds, soft, low $p_T$, $m_H$ 125--500 GeV, $m_t$ 4.18--1000 GeV)], [#N.toploop_old.points], [Gram-norm distance: median #sci(N.toploop_old.gram.median), max #sci(N.toploop_old.gram.max)],
  [independent verifier oracle points (fresh copies of the old directory)], [#N.toploop_vold.points], [Gram-norm distance: median #sci(N.toploop_vold.gram_mandelstam.median), max #sci(N.toploop_vold.gram_mandelstam.max)\; the old code itself fails at #N.toploop_vold.failed further points exactly at $s = 4 m_t^2$],
  [all old-table points against 512-bit MPFR (default tolerance $10^(-10)$)], [29,175], [true error median #sci(N.toploop_stab.default_median), max #sci(N.toploop_stab.default_max)\; true/estimate #sym.lt.eq #num(N.toploop_stab.ratio_max_b64) in binary64],
)
A single suppressed form factor can be worse than the Gram norm: at one soft point the worst component differs by
#sci(N.toploop_old.worst_single_ff) relative to the largest form factor, attributed to pp\_hj's binary64 rounding (the
amplitude agrees to $10^(-13)$). The top loop needs no Symbolica licence and no boundary data.

== Electroweak two-loop W and Z
#let T = N.ew_table_tight
#let Sh = N.ew_table_shipped
#let TU = N.v_table_tu
#let Pd = N.paired
#figure(
  btable(
    columns: (3.2fr, 0.8fr, 1fr, 1fr, 1fr, 1.9fr),
    align: (left, right, right, right, right, left),
    header: ([comparison set (old code = reference)], [rows], [median], [99 %], [max], [notes]),
    [check_sa form factors (16 numbers), shipped bank / seeds only], [1], [], [], [#sci(N.check_sa_ew.shipped_Z, d: 3)], [W #num(N.check_sa_ew.shipped_W), Z #sci(N.check_sa_ew.shipped_Z)],
    [*full old table*, full-grid banks, KeepST, tolerance $10^(-6)$ (merged code)], [#ig(F.rows)], [#sci(F.log.deviation.median)], [#sci(F.log.deviation.p99)], [#sci(F.log.deviation.max)], [#F.log.unmet unmet estimate; #F.above.at("1e-05") rows above $10^(-5)$],
    [same, pre-merge build], [#ig(FP.log.rows)], [#sci(FP.log.deviation.median)], [#sci(FP.log.deviation.p99)], [#sci(FP.log.deviation.max)], [identical deviation in every row],
    [random rows, tolerance $10^(-10)$], [#ig(T.log.rows)], [#sci(T.log.deviation.median)], [#sci(T.log.deviation.p99)], [#sci(T.log.deviation.max)], [#T.log.unmet unmet estimates (rows #T.unmet_rows.map(str).join(", ")); pre-merge build identical],
    [random rows, shipped bank], [#ig(Sh.log.rows)], [#sci(Sh.log.deviation.median)], [#sci(Sh.log.deviation.p99)], [#sci(Sh.log.deviation.max)], [#Sh.unmet unmet; pre-merge build identical],
    [rows 0--2999, *KeepTU* (provider default)], [#ig(TU.rows)], [#sci(TU.deviation.median)], [#sci(TU.deviation.p99)], [#sci(TU.deviation.max)], [#TU.at("above_1e-5") rows above $10^(-5)$ (Section 3.4)],
    [same rows, KeepST], [#ig(TU.keepst_same_rows.n)], [#sci(TU.keepst_same_rows.median)], [#sci(TU.keepst_same_rows.p99)], [#sci(TU.keepst_same_rows.max)], [#TU.at("keepst_same_rows_above_1e-5") rows above $10^(-5)$],
    [mc200 points against fresh old-code runs (baseline reference form factors)], [#Pd.n], [#sci(Pd.new_dev_reference.median)], [#sci(Pd.new_dev_reference.p99)], [#sci(Pd.new_dev_reference.max)], [#Pd.at("new_dev_reference_above_1e-10") above $10^(-10)$],
    [old-code reference points of round 1, full-grid banks], [#calc.quo(N.round1.evaluations, 2)], [], [], [#sci(N.round1.max)], [form factors, per component, W and Z],
    [new points near the root-6 surface ($4 - b + s = 0$), #N.root6.evaluations old runs], [#N.root6.points], [], [], [#sci(N.root6.all_max, d: 3)], [per component; the #N.root6.regular_points regular points #sci(N.root6.regular_max, d: 2)\; see text],
    [verifier points near the root-6 surface, #(2 * N.v_root6.points) old runs], [#N.v_root6.points], [], [], [#sci(N.v_root6.all_max_component)], [per component (q6, undecided); the #N.v_root6.regular_points regular points #sci(N.v_root6.regular_max_component)\; see text],
  ),
  caption: [EW validation sets. "Rows": table rows or points; deviations are $|"ME"_"new"\/"ME"_"old" - 1|$ of
    $2"Re"("EW" "HEFT"^*)$ unless "form factors" or "per component" is stated (largest relative component deviation over all points of the set). Percentiles use the
    nearest-rank convention of the test harness. The mc200 comparison uses the matrix elements that the baseline
    assembled from its own old-code runs; the old production table itself differs from those runs by up to
    #sci(O.table_comparison.max, d: 2) (median #sci(O.table_comparison.median, d: 2)).],
) <tab:ew>

#figure(
  image("benchmark/figures/ew_deviation_hist.svg", width: 100%),
  caption: [Distribution of $log_10 |"ME"_"new"\/"ME"_"old" - 1|$ for $2"Re"("EW" "HEFT"^*)$ on the old Monte Carlo table.
    (a) all #ig(F.rows) rows with the full-grid banks and the old snapping convention, tolerance $10^(-6)$;
    #ig(F.zeros) rows agree to all printed digits ("=0"). The vertical line marks $10^(-5)$.
    (b) rows 0--2999 with the old convention (bars) and with the provider default KeepTU (outline): the outline is
    the KeepTU--KeepST difference; above $10^(-5)$ it is dominated by the old table's own snapping error (Section 3.4).],
) <fig:dev>

*Hard regions.* Of the #ig(F.rows) rows, #F.above.at("1e-10") deviate by more than $10^(-10)$, #F.above.at("1e-08") by more
than $10^(-8)$ and #F.above.at("1e-06") by more than $10^(-6)$. Of these #F.above.at("1e-10"), #if F.at("above_1e-10_small_tu") == F.above.at("1e-10") [all] else [#F.at("above_1e-10_small_tu")] have $min(|t|,|u|)\/s < 10^(-3)$ and
#F.at("above_1e-10_soft") of them also lie in the soft region $(s - m_H^2)\/s < 10^(-2)$ (@tab:soft). The deviations of ranks
#N.worst_check.ranks_text (rank 1 is row 6634) were re-evaluated against a 24-digit MPFR reference: at nine of them the deviation is pp\_hj's own
production error at tolerance $10^(-6)$ (#sci(N.worst_rows.at(9).pp_ref, d: 2) to #sci(N.worst_rows.at(0).pp_ref, d: 2), each below its
estimate), and at row 21226 the old code is off (pp\_hj vs reference #sci(N.worst_rows.at(4).pp_ref, d: 3), pp\_hj vs old
#sci(N.worst_rows.at(4).pp_old, d: 3)). Rank #N.worst_check.skipped_rank, row #N.worst_check.skipped_row (#sci(N.worst_check.skipped_dev, d: 3)), was not
checked: its reference was too slow. A verifier repeated the #N.v_soft_1e12.rows hardest soft rows at tolerance $10^(-12)$: the deviations of
the nine fall to #sci(N.v_soft_1e12.nine_min, d: 2)--#sci(N.v_soft_1e12.nine_max, d: 2) and row 21226 stays at #sci(N.v_soft_1e12.row21226, d: 3)
(old side). Two rows stay undecided, both with an unmet estimate at $10^(-12)$: row 6634 at #sci(N.v_soft_1e12.row6634, d: 3) and row
#N.worst_check.skipped_row at #sci(N.v_soft_1e12.row25222, d: 3) (Z estimate #sci(N.v_soft_1e12.row25222_err_z, d: 3)).

*Root-6 chamber.* The non-planar chamber $4 - b + s > 0$ (small $|t|$ or $|u|$) is reachable only through the old grid.
#let RP = N.root6.precise
At the #N.root6.points points of the implementer, the #N.root6.regular_points regular ones agree per component to
#sci(N.root6.regular_max, d: 2) and the point $t = -10$ GeV#super[2] at $s = 10^6$ GeV#super[2] to #sci(N.root6.t10_max_component, d: 3). At two points a
precise pp\_hj reference decides; all numbers below are largest relative component differences unless a Gram norm is named.
At the soft point ($s = 1.6 times 10^4$ GeV#super[2], $t = -150$ GeV#super[2]) pp\_hj differs from the old code by #sci(RP.soft.W.vs_old, d: 3) (W) and
#sci(RP.soft.Z.vs_old, d: 3) (Z), and the difference is pp\_hj's: against the reference its production value differs by
#sci(RP.soft.W.ours_component, d: 2) and #sci(RP.soft.Z.ours_component, d: 2) in a suppressed component (binary64 rounding of that form factor), the old code by
#sci(RP.soft.W.old_component, d: 2) and #sci(RP.soft.Z.old_component, d: 2)\; in the Gram norm pp\_hj agrees with the reference to
#sci(RP.soft.W.ours_gram, d: 3) (W) and #sci(RP.soft.Z.ours_gram, d: 3) (Z). At the collinear point ($u = -50$ GeV#super[2], $s = 4 times 10^6$ GeV#super[2]) it is the
other way round: the old code differs from the reference by #sci(RP.collinear.W.old_component, d: 3) (W) and #sci(RP.collinear.Z.old_component, d: 3) (Z),
pp\_hj's production value by #sci(RP.collinear.W.ours_component, d: 3) and #sci(RP.collinear.Z.ours_component, d: 3), i.e.
#num(N.root6.collinear_old_over_ours.at(0), d: 2)--#num(N.root6.collinear_old_over_ours.at(1), d: 2) times less\; in the Gram norm pp\_hj agrees to
#sci(RP.collinear.W.ours_gram, d: 2) (W) and #sci(RP.collinear.Z.ours_gram, d: 2) (Z). At the verifier's #N.v_root6.points points, #N.v_root6.regular_points agree to
#sci(N.v_root6.regular_max_component, d: 3) per component; at q3 the Gram-norm difference is #sci(N.v_root6.q3_gram, d: 2) (a 22-digit
reference sides with pp\_hj) and at q6 ($s = 4 times 10^8$ GeV#super[2]) #sci(N.v_root6.q6_gram, d: 3), where a suppressed component
differs by #sci(N.v_root6.q6_max_component, d: 2) (W\; #sci(N.v_root6.q6_max_component_z, d: 2) for Z). At q6 the 20-digit reference
shares the old boundary data, and the case is not decided.

== The snapping issue: KeepST, KeepTU and the old table
With KeepTU, #TU.at("above_1e-5") of the first 3000 rows (#pct(TU.at("above_1e-5") / TU.rows)) deviate from the table by more than
$10^(-5)$, up to #sci(TU.deviation.max) at row #TU.worst_row (median #sci(TU.deviation.median)), whereas KeepST reproduces all of
them (@fig:dev b). An evaluation without snapping (transport in $b = m_H^2\/m_V^2$) decides which convention is right
at #N.snap_summary.rows.len() such rows (rows #N.snap_summary.rows.map(str).join(", ")\; old card, W): KeepTU differs from the
unsnapped value by #sci(N.snap_summary.keeptu_legacy_min, d: 3) to #sci(N.snap_summary.keeptu_legacy_max, d: 3), KeepST by up to
#sci(N.snap_summary.keepst_legacy_max, d: 3) (row #N.snap_summary.keepst_legacy_max_row). The snapped ratio shifts $u$ by about
#sci(tv("verify_ew2_keepst_u_shift_gev2"), d: 2) GeV#super[2], which matters where $|u|$ is small: at the #TU.at("above_1e-5") failing rows
$|u|$ lies between #num(TU.bad_abs_u_min, d: 2) and #num(TU.bad_abs_u_max, d: 3) GeV#super[2]. *The old table is therefore itself wrong at about
#pct(TU.at("above_1e-5") / TU.rows, d: 1) of its rows* (in this sample), through its own snapping, and agreement with it under KeepST
validates pp\_hj's transport and projection, not the physics at those rows. With the default card the snapping error of
KeepTU at row 1820 is #sci(N.snap_summary.row1820_default_W, d: 3) (W) and #sci(N.snap_summary.row1820_default_Z, d: 3) (Z), and it is not
included in the error estimate of `8a2eea1` (at row 2298 the Z estimate is #sci(N.snap_summary.row2298_Z_estimate, d: 2) while
snapping alone contributes #sci(N.snap_summary.row2298_Z_snap, d: 3)). The exact unsnapped
default (ew3) removes this. In the verifier's check the unsnapped evaluation cost about the same as KeepTU at three of the
four rows (#num(N.snap_summary.unsnapped_cpu_other_rows.at(0), d: 1)--#num(N.snap_summary.unsnapped_cpu_other_rows.at(1), d: 1) CPU-s per boson against
#num(N.snap_summary.keeptu_cpu_other_rows.at(0), d: 2)--#num(N.snap_summary.keeptu_cpu_other_rows.at(1), d: 2) s), but at row 1820 it escalated
(`KernelEscalated`) and took #num(N.snap_summary.row1820_unsnapped_cpu.at("W legacy"), d: 2) s (W) and #num(N.snap_summary.row1820_unsnapped_cpu.at("Z"), d: 3) s (Z)
against #num(N.snap_summary.row1820_keeptu_cpu.W, d: 2) s and #num(N.snap_summary.row1820_keeptu_cpu.Z, d: 2) s with KeepTU, i.e. about ten times more for W.
The cost of the ew3 default is pending measurement.

== Unmet precision and error estimates
- *Full table:* one row misses its target: row #F.unmet_rows.at(0).row ($s - m_H^2 = #num(F.unmet_rows.at(0).s_minus_mh2, d: 3)$ GeV#super[2],
  $u = #sci(F.unmet_rows.at(0).u, d: 3)$ GeV#super[2]), where the Z estimate is #sci(F.unmet_rows.at(0).err_z, d: 3) because the
  old boundary digits do not support more; its deviation from the table is #sci(F.unmet_rows.at(0).deviation, d: 3). The old
  code's binary64 $u$ there carries about $10^(-6)$ relative input error, so no reference decides this row.
- *Tolerance $10^(-10)$:* #T.log.unmet unmet estimates at rows #T.unmet_rows.map(str).join(" and "), where $s - m_H^2$ =
  #T.unmet_s_minus_mh2.map(x => num(x, d: 2)).join(" and ") GeV#super[2].
- *Calibration* against 24/22/20-digit MPFR references on #N.calibration.at(0).points evaluations (300 rows #sym.times 2 bosons):
  the reference never failed and no true error exceeded its estimate; true/estimate median
  #num(N.calibration.at(0).ratio_median) (tolerance $10^(-6)$) and #num(N.calibration.at(1).ratio_median) ($10^(-10)$), 99 %
  #num(N.calibration.at(0).ratio_p99) and #num(N.calibration.at(1).ratio_p99), max #num(N.calibration.at(0).ratio_max) #if N.calibration.at(0).ratio_max == N.calibration.at(1).ratio_max [at both] else [and #num(N.calibration.at(1).ratio_max)]\; largest true error
  #sci(N.calibration.at(0).true_max, d: 2) at tolerance $10^(-6)$. This run used an uncommitted working tree before `ea8f646`,
  the commit that added the 22- and 20-digit reference fallback (@tab:runs)\; it reports no reference failure, while the run just
  before it skipped #N.calibration_previous_skipped of #N.calibration.at(0).points points. A verifier's #tv("kclass_cal_points_verifier") further evaluations gave
  max #num(float(N.v_calibration.at(0).at(3)), d: 2). Seeds-only 30-digit references at #tv("verify_ew2_seeds_hard_points") hard points,
  independent of the old grid, agree with the full-grid production to #sci(tv("verify_ew2_seeds_max_dev"), d: 2), every difference
  within its estimate (max ratio #num(tv("verify_ew2_seeds_max_ratio"), d: 2)).
- These are *estimates, not bounds*: the double-double rounding term is heuristic with a thin margin, and the review of
  the RustFlow kernel found that its weighted Dyson bound can underestimate error growth (Section 7).

= Timing

== Core-seconds per phase-space point
#figure(
  image("benchmark/figures/timing_bars.svg", width: 100%),
  caption: [CPU core-seconds per phase-space point, mean over the old Monte Carlo table, logarithmic axis. Old code:
    persistent Mathematica kernel, table-weighted mean of 200 stratified points (EW) and of the same points for the
    top loop (reset grid). With the grid growing as in the old production the old top loop costs at least
    #num(H.old_top_grow_ratio, d: 2) times less (ticks), and W+Z+top then gains at most about #xr(H.speedup_sum_grow, d: 2) instead of #xr(H.speedup_sum).
    pp\_hj EW: process CPU over all 29,175 rows (full-grid banks, merged code `918a020`, #H.new_ew_full_threads threads\; the pre-merge
    build gave #num(H.new_ew_full_premerge, d: 4)); top loop: CPU of HEFT and top loop through
    the matrix-element layer at the $10^(-5)$ target, 29,175 rows, one thread (median of three runs). The W+Z+top bars
    are sums of the two means.],
) <fig:bars>

#btable(
  columns: (2fr, 1.65fr, 1.65fr, 2.6fr, 1.1fr),
  align: (left, right, right, left, right),
  header: ([contribution], [old, persistent], [old, fresh process], [pp\_hj], [speed-up, persistent / fresh]),
  [EW W+Z (core-s)], [#pmv(H.old_ew_persistent, H.old_ew_persistent_se)], [#pmv(H.old_ew_syscall, H.old_ew_syscall_se)], [#num(H.new_ew_full, d: 4) all rows, merged code, #H.new_ew_full_threads thr.], [#xr(H.speedup_ew_persistent) / #xr(H.speedup_ew_syscall)],
  [], [], [], [#num(H.new_ew_full_premerge, d: 4) all rows, pre-merge build, #H.new_ew_full_premerge_threads thr. (conservative)], [#xr(H.speedup_ew_persistent_premerge) / #xr(H.speedup_ew_syscall_premerge)],
  [], [], [], [#num(H.new_ew_shipped, d: 4) shipped bank, #Sh.log.rows random rows, merged code (pre-merge build #num(H.new_ew_shipped_premerge, d: 4))], [#xr(H.speedup_ew_persistent_shipped) / #xr(H.speedup_ew_syscall_shipped)],
  [], [], [], [#num(H.new_ew_t1, d: 3) 1 thread, #B.t1.points random rows with none of the expensive tail (see below)], [not used],
  [EW W+Z, wall s per point (one core)], [#pmv(H.old_ew_persistent_wall, H.old_ew_persistent_wall_se)], [#pmv(O.wz_weighted.syscall.wall_s, O.wz_weighted.syscall.bootstrap.wall_s.se)], [#sym.approx~#num(H.new_ew_one_core_estimate, d: 2) (estimate, see below\; pre-merge build #sym.approx~#num(H.new_ew_one_core_estimate_premerge, d: 2))], [],
  [Top loop (core-s)], [#pmv(H.old_top_persistent, H.old_top_persistent_se)], [#pmv(H.old_top_syscall, H.old_top_syscall_se)], [#sci(H.new_top, d: 4) HEFT + top loop through the matrix element, target $10^(-5)$, 1 thr., build before `c7aae52` (16 thr.: #sci(N.toploop_perf.t16_cpu_us * 1e-6, d: 4)\; at `c7aae52`, 1 thr.: #N.toploop_perf_verifier.t1_cpu_us.map(x => sci(x * 1e-6, d: 4)).join([ and ]))], [#sym.times#sci(H.speedup_top_persistent, d: 2) / #sym.times#sci(H.speedup_top_syscall, d: 2)],
  [Top loop (wall s, one thread)], [], [], [#sci(H.new_top_provider_wall, d: 4) provider alone (first tolerance $2.5 times 10^(-6)$, one run)\; #sci(N.toploop_stab.t_default_us * 1e-6, d: 4) at tolerance $10^(-10)$], [],
  [HEFT (wall s, one thread)], [not measured], [not measured], [#sci(N.toploop_perf.heft_pc_us * 1e-6, d: 3) with precision control], [],
)
*The one-thread sample and the one-core wall clock.* The #B.t1.points random rows of the one-thread run contain none of the
expensive tail of the table: their largest row costs #num(B.t1.engine_cpu.max, d: 3) engine-s, while in the full table the
#N.ew_table_full.tail_rows rows above #num(N.ew_table_full.tail_threshold_s, d: 2) s carry #pct(N.ew_table_full.tail_cpu_share, d: 1) of the engine CPU
(mean without them #num(N.ew_table_full.mean_without_tail, d: 3) s). In the full-table run the same #B.t1.points rows cost
#num(N.bench_samples.t1_400.engine_mean_in_full_run, d: 3) engine-s on average, against #num(N.bench_samples.full_engine_mean, d: 3) for all rows, and on these rows
1, 4 and 16 threads give #num(B.t1.core_s_per_point, d: 3), #num(B.t4.core_s_per_point, d: 3) and #num(B.t16.core_s_per_point, d: 3) core-s per point. Its process
CPU is therefore #pct(N.bench_samples.t1_400.process_cpu_below_full, d: 0) below the full-table value through sampling, not threading, and it gives no
speed-up. On one thread the wall time exceeded the CPU time by #pct(B.t1_wall_over_cpu - 1, d: 1) (#num(B.t1.wall_s, d: 4) s against
#num(B.t1.process_cpu_s, d: 3) s). The one-core wall-clock estimate is therefore the full-table process CPU per row times this
excess, #num(H.new_ew_full, d: 4) #sym.times #fixed(B.t1_wall_over_cpu, 3) #sym.approx #num(H.new_ew_one_core_estimate, d: 2) s
(#num(H.new_ew_full_premerge, d: 4) #sym.times #fixed(B.t1_wall_over_cpu, 3) #sym.approx #num(H.new_ew_one_core_estimate_premerge, d: 2) s from the pre-merge run). It assumes that the
process CPU per row measured on #H.new_ew_full_threads threads also holds on one thread\; on the #(B.t1.points)-row sample the CPU per point on 1, 4 and 16
threads differs by up to #pct(calc.max(B.t1.core_s_per_point, B.t4.core_s_per_point, B.t16.core_s_per_point) / calc.min(B.t1.core_s_per_point, B.t4.core_s_per_point, B.t16.core_s_per_point) - 1, d: 0). A one-thread
run of the whole table is part of the final campaign.

The old-code figures carry the bootstrap standard error of the 200-point sample (95 % interval
#rng(O.wz_weighted.persistent.bootstrap.cpu_s.ci95.at(0), O.wz_weighted.persistent.bootstrap.cpu_s.ci95.at(1), d: 3) core-s for EW
persistent), not the run-to-run spread from the host load (repeated evaluations took #num(tv("old_run_to_run_p10"), d: 2)--#num(tv("old_run_to_run_p90"), d: 3)
times as long, 10th/90th percentiles). The fresh-process numbers include the kernel start-up (median #num(O.syscall_boot.W, d: 2) s per call) and the
reloading of package and data in every call (script proper minus persistent request, median
#num(O.comparisons.syscall_overhead.mc200_sys.syscall_script_minus_persistent_s.median, d: 3) s per evaluation). On a fresh Mathematica
installation every kernel start costs #tv("old_fresh_install_extra_wall_lo_s")--#tv("old_fresh_install_extra_wall_hi_s") s more wall time.

*Ageing of the old kernel.* The W+Z persistent baseline is the kernel as the old code runs it: it is never cleared,
its memory in use grows with every request (Section 5) and later requests are slower. With `ClearSystemCache[]` after each
request, #O.comparisons.clear_cache.bulk_per_clearcache.n_common_ok common bulk evaluations took #pct(H.old_ew_clearcache_ratio - 1, d: 1) less time in total (identical printed digits).
Dividing the baseline by this factor, an approximation since the factor was measured on bulk points only, gives about
#num(H.old_ew_persistent_cleared_estimate, d: 3) core-s and a speed-up of about #xr(H.speedup_ew_persistent_cleared_estimate) instead of #xr(H.speedup_ew_persistent), a change of
#num((H.old_ew_persistent - H.old_ew_persistent_cleared_estimate) / H.old_ew_persistent_se, d: 2) bootstrap standard errors. The
top-loop reference does use the cleared kernel (`--clear-cache`), because the one-loop kernel ages faster
(#num(O.comparisons.clear_cache.mc200_top_per.sum_ratio, d: 3) times the cleared time on #O.comparisons.clear_cache.mc200_top_per.n_common_ok evaluations).

The old top-loop cost depends on the state of its grid: with the grid growing as in the old production the same calls
took #num(O.comparisons.hj1l_grow.sum_ratio, d: 2) times less in total (system-call mode, about 25 earlier calls per grid, and less still
later); the reference uses the reset grid. With the growing grid the top-loop speed-up is at most about
#sym.times#sci(H.speedup_top_grow, d: 2) and that of W+Z+top at most about #xr(H.speedup_sum_grow, d: 2) (@fig:bars). The HEFT part of the old code (Fortran in the MadGraph standalone output) was not part of the baseline.

== Same points, stratum by stratum
#let St = N.strata
#figure(
  btable(
    columns: (1.5fr, 0.9fr, 0.9fr, 1.3fr, 1.5fr, 1.5fr, 1fr),
    align: (left, right, right, right, right, right, right),
    header: ([stratum], [share], [sample], [old, mean CPU-s], [pp\_hj, same points], [pp\_hj, all rows of stratum], [ratio]),
    ..St.map(s => (
      [#s.stratum.replace("_", " ")], [#pct(s.share, d: 2)], [#s.n_sample], [#num(s.old_cpu_mean, d: 3)],
      [#num(s.new_cpu_mean_sample, d: 3)], [#num(s.new_cpu_mean_table, d: 3) (#ig(s.n_table))],
      [#xr(s.old_cpu_mean / s.new_cpu_mean_table)],
    )).flatten(),
    table.hline(stroke: 0.4pt),
    [table-weighted], [100~%], [#Pd.n], [#pmv(Pd.old_weighted, Pd.old_boot.se)], [#num(Pd.new_weighted_sample, d: 3) ± #num(Pd.new_boot.se, d: 2)], [#num(Pd.new_weighted_table, d: 4) (29,175)], [#xr(Pd.old_weighted / Pd.new_weighted_table)],
  ),
  caption: [W+Z CPU per point by stratum of the old table: old persistent kernel (user + system CPU) against pp\_hj
    *engine* CPU (per-point thread CPU, full-table run of the merged code, full-grid banks). "Same points": the 200 mc200 points; "all rows":
    every table row of the stratum. Ratio: old mean over the pp\_hj all-rows mean. Engine CPU omits about
    #pct(F.process_over_engine - 1, d: 0) of process overhead, so the process-CPU ratio of the previous table is the conservative one.],
) <tab:strata>

On the same 200 points the paired, table-weighted ratio is #num(Pd.ratio, d: 3) (stratified bootstrap with the old
code's resampling sequence: 95 % interval #rng(Pd.ratio_boot.ci95.at(0), Pd.ratio_boot.ci95.at(1), d: 3)); per point the ratio has
median #num(Pd.per_point_ratio.median, d: 3), minimum #num(Pd.per_point_ratio.min, d: 3) and maximum #num(Pd.per_point_ratio.max, d: 3). The
200-point sample underestimates pp\_hj's mean in the deep-threshold stratum (#num(St.at(2).new_cpu_mean_sample, d: 3) s on the
#St.at(2).n_sample sampled points against #num(St.at(2).new_cpu_mean_table, d: 3) s over its #St.at(2).n_table rows), because pp\_hj's cost there has a
heavy tail; the old code's table-weighted mean comes from the same kind of sample and may be biased the same way, which
these data cannot tell. The headline therefore uses pp\_hj's full-table process CPU (#xr(H.speedup_ew_persistent)).

#figure(
  image("benchmark/figures/mc200_cpu_ecdf.svg", width: 100%),
  caption: [Cumulative distribution of the W+Z CPU per point on the same 200 points of the old table (the sample
    over-represents expensive strata). Old code: persistent kernel; pp\_hj: engine CPU in the full-table run of the merged code.],
) <fig:ecdf>

== Distributions
#let Ot = O.mc200_timing
#btable(
  columns: (2.6fr, 0.8fr, 1fr, 1fr, 1fr, 1fr, 1fr),
  align: (left, right, right, right, right, right, right),
  header: ([W+Z CPU-s per point], [points], [median], [mean], [90 %], [99 %], [max]),
  [old, persistent (mc200 sample)], [#Ot.persistent.at("W+Z").cpu.n], [#num(Ot.persistent.at("W+Z").cpu.median)], [#num(Ot.persistent.at("W+Z").cpu.mean, d: 4)], [#num(Ot.persistent.at("W+Z").cpu.p90, d: 4)], [–], [#num(Ot.persistent.at("W+Z").cpu.max, d: 4)],
  [old, fresh process (mc200 sample)], [#Ot.syscall.at("W+Z").cpu.n], [#num(Ot.syscall.at("W+Z").cpu.median)], [#num(Ot.syscall.at("W+Z").cpu.mean, d: 4)], [#num(Ot.syscall.at("W+Z").cpu.p90, d: 4)], [–], [#num(Ot.syscall.at("W+Z").cpu.max, d: 4)],
  [pp\_hj engine, same 200 points], [#Pd.new_cpu.n], [#num(Pd.new_cpu.median)], [#num(Pd.new_cpu.mean)], [#num(Pd.new_cpu.p90)], [#num(Pd.new_cpu.p99)], [#num(Pd.new_cpu.max)],
  [pp\_hj engine, full table, full-grid banks], [#ig(F.engine_cpu.n)], [#num(F.log.engine_cpu.median, d: 4)], [#num(F.log.engine_cpu.mean, d: 4)], [#num(F.log.engine_cpu.p90, d: 4)], [#num(F.log.engine_cpu.p99, d: 4)], [#num(F.log.engine_cpu.max, d: 3)],
  [pp\_hj engine, shipped bank, random rows], [#ig(Sh.log.rows)], [#num(Sh.log.engine_cpu.median, d: 4)], [#num(Sh.log.engine_cpu.mean, d: 4)], [#num(Sh.log.engine_cpu.p90, d: 4)], [#num(Sh.log.engine_cpu.p99, d: 4)], [#num(Sh.log.engine_cpu.max, d: 3)],
  [pp\_hj engine, 1 thread, 400 random rows (no tail rows)], [#B.t1.points], [#num(B.t1.engine_cpu.median)], [#num(B.t1.engine_cpu.mean)], [#num(B.t1.engine_cpu.p90)], [#num(B.t1.engine_cpu.p99)], [#num(B.t1.engine_cpu.max)],
)
Old percentiles interpolate (baseline convention); pp\_hj percentiles are nearest-rank. In the full table, #F.rows_over_1s rows
cost more than 1 s and #F.rows_over_10s more than 10 s; the #ig(300) most expensive rows use #pct(F.top300_cpu_share, d: 0) of the
engine CPU. Under the old grid filler's limit of 700 s per W+Z matrix element the old code would have failed at
#O.failures_700_wz.mc200 of the 200 mc200 points and at #O.failures_700_wz.scan of 100 points of a regular scan; pp\_hj's slowest row
took #num(F.log.engine_cpu.max, d: 3) engine-s.

#figure(
  image("benchmark/figures/ew_cpu_hist.svg", width: 100%),
  caption: [pp\_hj engine CPU per row (W+Z) over the old table, full-grid banks, tolerance $10^(-6)$, merged code, #F.log.threads threads. The tail
    above a few seconds is mostly the soft corner $(s - m_H^2)\/s < 10^(-4)$ (@tab:soft): of the #N.ew_table_full.rows_over_3s rows above 3 s,
    #(N.ew_table_full.rows_over_3s - N.ew_table_full.over_3s_not_soft.len()) lie there. The exceptions are near-collinear:
    #N.ew_table_full.over_3s_not_soft.map(x => [row #x.row (#num(x.cpu, d: 2) s, softness #num(x.softness, d: 2), $min(|t|,|u|)\/s =$ #sci(x.min_tu_over_s, d: 1))]).join([ and ]).],
) <fig:cpu>

#figure(
  btable(
    columns: (1.6fr, 0.9fr, 1.2fr, 1.2fr, 1.2fr, 1.2fr, 1.2fr),
    align: (left, right, right, right, right, right, right),
    header: ([$(s - m_H^2)\/s$], [rows], [median CPU-s], [mean CPU-s], [escalated], [median dev.], [max dev.]),
    ..N.softness.map(b => (
      [#if b.lo == 0 [$<= 10^(-6)$] else [#sci(b.lo, d: 1)--#sci(b.hi, d: 1)]], [#ig(b.n)], [#num(b.cpu_median, d: 3)], [#num(b.cpu_mean, d: 3)],
      [#pct(b.escalated / b.n, d: 1)], [#sci(b.dev_median, d: 2)], [#sci(b.dev_max, d: 2)],
    )).flatten(),
  ),
  caption: [Full table (full-grid banks, KeepST, tolerance $10^(-6)$) binned in the softness $(s - m_H^2)\/s$: engine CPU per
    row, fraction of rows with an escalation, and deviation from the table.],
) <tab:soft>

== Threads and wall clock
#btable(
  columns: (2.7fr, 0.8fr, 1.1fr, 1.1fr, 1.1fr, 0.9fr, 1fr),
  align: (left, right, right, right, right, right, right),
  header: ([pp\_hj EW, tolerance $10^(-6)$], [threads], [batch wall s], [wall s / point], [core-s / point], [cores busy], [peak MiB]),
  [#B.t1.points random table rows (no tail rows), full-grid banks], [1], [#num(B.t1.wall_s, d: 4)], [#num(B.t1.wall_per_point, d: 4)], [#num(B.t1.core_s_per_point, d: 4)], [#num(B.t1.cores_busy, d: 2)], [#mib(B.t1.peak_mib)],
  [same], [4], [#num(B.t4.wall_s, d: 4)], [#num(B.t4.wall_per_point, d: 3)], [#num(B.t4.core_s_per_point, d: 4)], [#num(B.t4.cores_busy, d: 3)], [not measured#super[a]],
  [same], [16], [#num(B.t16.wall_s, d: 3)], [#num(B.t16.wall_per_point, d: 2)], [#num(B.t16.core_s_per_point, d: 4)], [#num(B.t16.cores_busy, d: 3)], [#mib(B.t16.peak_mib)],
  [#B.tol6.points random table rows (#N.bench_samples.tol6_1500.tail_rows tail rows), full-grid banks], [16], [#num(B.tol6.wall_s, d: 4)], [#num(B.tol6.wall_per_point, d: 3)], [#num(B.tol6.core_s_per_point, d: 4)], [#num(B.tol6.cores_busy, d: 3)], [#mib(B.tol6.peak_mib)],
  [#B.shipped1500.points random rows, *shipped bank*], [16], [#num(B.shipped1500.wall_s, d: 4)], [#num(B.shipped1500.wall_per_point, d: 3)], [#num(B.shipped1500.core_s_per_point, d: 4)], [#num(B.shipped1500.cores_busy, d: 3)], [#mib(B.shipped1500.peak_mib)],
  [all #ig(F.rows) rows, full-grid banks, merged code], [#F.log.threads], [#num(F.log.wall_s, d: 4)], [#num(F.log.wall_per_row, d: 3)], [#num(F.log.cpu_per_row, d: 4)], [#num(F.log.cores_busy, d: 3)], [#mib(F.log.peak_mib)],
  [same rows, pre-merge build (chunked batches)], [#FP.log.threads], [#num(FP.log.wall_s, d: 5)], [#num(FP.log.wall_per_row, d: 3)], [#num(FP.log.cpu_per_row, d: 4)], [#num(FP.log.cores_busy, d: 2)], [#mib(FP.log.peak_mib)],
)
#text(size: 8.2pt)[#super[a] The 4-thread batch ran in the same process right after the 16-thread batch (`threads=16,4`); the process peak
after it, #mib(B.t4.peak_mib) MiB, is that of the 16-thread batch and only bounds the 4-thread peak from above. The final campaign measures it separately.]

Speed-up of the 400-row batch: #num(B.speedup_4, d: 2) on 4 threads and #num(B.speedup_16, d: 3) on 16. The super-linear value on 4 threads
is not a property of the code: the 1-thread batch ran in its own process at another time and its wall time exceeded its CPU time by
#pct(B.t1_wall_over_cpu - 1, d: 0), while the 4-thread batch, in the already warm process after the 16-thread batch, kept
#num(B.t4.process_cpu_s / B.t4.wall_s, d: 3) cores busy and used #pct(1 - B.t4.process_cpu_s / B.t1.process_cpu_s, d: 0) less CPU. One and 16 threads give
bit-identical results (licensed). The old code is single-threaded: $N$ kernels on $N$ free cores divide its persistent wall
time per point (#num(H.old_ew_persistent_wall, d: 3) s) by $N$, at #tv("old_kernel_rss_gb_lo") to #tv("old_kernel_rss_gb_hi") GiB per persistent kernel.
Thread scaling through the final API is pending.

*The two full-table runs.* They differ mainly in how a batch is scheduled. The pre-merge build cut a batch into
chunks of 8 points per thread (#FP.chunk_rows rows on #FP.log.threads threads) and started the next chunk only when the slowest point of the
current one was done. With #FP.rows_over_10s rows above 10 engine-s (up to #num(FP.log.engine_cpu.max, d: 2) s), many chunks ran on a single
thread for most of their time, and the process kept #num(FP.log.cores_busy, d: 2) of #FP.log.threads cores busy
(#pct(FP.log.cores_busy / FP.log.threads, d: 0) parallel efficiency). A model of this schedule from that run's per-row engine CPU (each
chunk lasts as long as its slowest row or as its total engine CPU over #FP.log.threads threads, whichever is longer, with the W and the Z
batch one after the other) gives #ig(FP.chunk_model_wall_s) s of the measured #ig(FP.log.wall_s) s, against #ig(FP.balanced_wall_s) s
for a perfectly balanced batch. Commit `e223ede` made every point an independent task of the thread pool, and the merged
code keeps #num(F.log.cores_busy, d: 3) of #F.log.threads cores busy (#pct(F.log.cores_busy / F.log.threads, d: 0)). Its process CPU per row is
#pct(1 - F.log.cpu_per_row / FP.log.cpu_per_row, d: 0) lower (#num(F.log.cpu_per_row, d: 4) against #num(FP.log.cpu_per_row, d: 4) core-s) and its
peak memory #pct(1 - F.log.peak_mib / FP.log.peak_mib, d: 0) lower (#mib(F.log.peak_mib) against #mib(FP.log.peak_mib) MiB), through the code changes in between
(windowed source search in `ea8f646`\; only the points in flight hold transported vectors since `e223ede`) and a lower host load
(#num(F.log.load_1min_range.at(0), d: 3)--#num(F.log.load_1min_range.at(1), d: 3) against #num(FP.log.load_1min_range.at(0), d: 3)--#num(FP.log.load_1min_range.at(1), d: 3)), which these two runs cannot
separate. On #T.log.rows random rows at tolerance $10^(-10)$ the merged code needed #num(T.log.cpu_per_row, d: 4) core-s per row and
#mib(T.log.peak_mib) MiB against #num(N.ew_table_tight_premerge.log.cpu_per_row, d: 4) and #mib(N.ew_table_tight_premerge.log.peak_mib) MiB before\; that run keeps only
#num(T.log.cores_busy, d: 2) of #T.log.threads cores busy also with per-point tasks, its wall time being set by a few slow rows (the slowest
took #num(T.log.engine_cpu.max, d: 2) engine-s).

== One-off costs, separated from the per-point cost
#btable(
  columns: (1.9fr, 3fr),
  align: (left, left),
  header: ([cost], [value]),
  [old: kernel start-up], [median #num(O.syscall_boot.W, d: 2) s per fresh process (W; Z #num(O.syscall_boot.Z, d: 2) s, top #num(O.syscall_boot.top, d: 2) s); #tv("old_fresh_install_extra_wall_lo_s")--#tv("old_fresh_install_extra_wall_hi_s") s more on the first starts of a fresh installation],
  [old: first request of a persistent kernel], [one-off autoloading #num(O.check_sa_one_off.W, d: 3) s (W), #num(O.check_sa_one_off.Z, d: 3) s (Z), #num(O.check_sa_one_off.top, d: 3) s (top) CPU, one pair each at check_sa],
  [old: static data per call], [reloading in every request as in the original fifo script costs #pct(O.comparisons.preload.sum_ratio - 1, d: 1) more in total],
  [pp\_hj: projection evaluator build], [#num(N.ranges.projection_build_s.at(0), d: 3)--#num(N.ranges.projection_build_s.at(1), d: 3) s once per process (#ig(tv("projection_coefficients")) coefficients compiled into one Symbolica evaluator)],
  [pp\_hj: integral systems, kernels], [#num(N.ranges.systems_s.at(0), d: 2)--#num(N.ranges.systems_s.at(1), d: 2) s and #num(N.ranges.kernels_s.at(0), d: 2)--#num(N.ranges.kernels_s.at(1), d: 2) s],
  [pp\_hj: bank index], [#num(N.ranges.index_legacy_s.at(0), d: 2)--#num(N.ranges.index_legacy_s.at(1), d: 2) s (full-grid banks, lazy payload loading), #num(N.ranges.index_shipped_s.at(0), d: 2)--#num(N.ranges.index_shipped_s.at(1), d: 2) s (shipped)],
  [pp\_hj: total engine start], [#num(N.ranges.load_total_s.at(0), d: 3)--#num(N.ranges.load_total_s.at(1), d: 3) s wall, dominated by the projection build (ew3 caches it)],
  [pp\_hj: parameters, top loop], [first `Parameters` construction in a process #tv("params_first_ms_lo")--#tv("params_first_ms_hi") ms; a top-loop evaluator #num(N.ranges.toploop_new_us.at(0), d: 3)--#num(N.ranges.toploop_new_us.at(1), d: 3) µs],
)

= Memory
#let cc = O.comparisons.clear_cache.bulk_per_clearcache
All memory figures are in MiB ($2^20$ bytes). pp\_hj's logs print the peak resident memory (`VmHWM`) in decimal MB
($10^6$ bytes), converted here; the old-code baseline and the resident-memory lines of the pp\_hj benchmark record kB / 1024.
#btable(
  columns: (2.7fr, 3fr),
  align: (left, left),
  header: ([configuration], [peak resident memory (RSS), MiB, unless stated]),
  [old, fresh process per call (mc200)], [W median #mib(Ot.syscall.W.rss.median) (max #mib(Ot.syscall.W.rss.max)), Z median #mib(Ot.syscall.Z.rss.median) (max #mib(Ot.syscall.Z.rss.max)), top median #mib(Ot.syscall.top.rss.median) (max #mib(Ot.syscall.top.rss.max))],
  [old, persistent W+Z kernel as the old code runs], [memory in use (Mathematica's `MemoryInUse[]`, not RSS) grows by #num(cc.growth_per_request_as_is_mb.median) MiB per request (median\; mean #num(cc.growth_per_request_as_is_mb.mean))\; peak RSS #mib(O.runs.mc200_per.kernels.final_max_rss_mb.median) after 50 requests (median of 8 kernels, max #mib(O.runs.mc200_per.kernels.final_max_rss_mb.max))],
  [old, persistent with `ClearSystemCache[]` (not in the old code)], [#mib(cc.memory_cleared.vm_hwm_mb.median) median, #mib(cc.memory_cleared.vm_hwm_mb.max) max],
  [pp\_hj EW, full-grid banks, 1 thread, #B.t1.points rows], [#mib(B.t1.peak_mib) (#B.t1.rss_before_mib resident before the batch)],
  [pp\_hj EW, full-grid banks, 16 threads, #B.t16.points rows], [#mib(B.t16.peak_mib) (4 threads: not measured separately, at most this)],
  [pp\_hj EW, full grid, 16 threads, #B.tol6.points rows at $10^(-6)$, $10^(-8)$, $10^(-10)$], [#mib(B.tol6.peak_mib), #mib(B.tol8.peak_mib), #mib(B.tol10.peak_mib)],
  [pp\_hj EW, full grid, full table], [#mib(F.log.peak_mib) (merged code, #F.log.threads threads)\; #mib(FP.log.peak_mib) (pre-merge build, #FP.log.threads threads)],
  [pp\_hj EW, full grid, #T.log.rows rows at $10^(-10)$, #T.log.threads threads], [#mib(T.log.peak_mib) (merged code)\; #mib(N.ew_table_tight_premerge.log.peak_mib) (pre-merge build)],
  [pp\_hj EW, shipped bank, 16 threads, #B.shipped1500.points rows], [#mib(B.shipped1500.peak_mib) (#B.shipped1500.rss_before_mib before the batch)],
  [pp\_hj EW, shipped bank, #Sh.log.threads threads, #Sh.log.rows rows], [#mib(Sh.log.peak_mib) (merged code)\; #mib(N.ew_table_shipped_premerge.log.peak_mib) (pre-merge build)],
  [pp\_hj HEFT + top loop, 29,175 points], [#num(N.toploop_perf.peak_mib_t1, d: 2) (1 thread), #num(N.toploop_perf.peak_mib_t16_min, d: 2)--#num(N.toploop_perf.peak_mib_t16, d: 2) (16 threads)],
  [boundary data on disk], [shipped #num(N.banks.shipped_mib, d: 3) (embedded in the library by default)\; full grid #num(N.banks.legacy_mib, d: 3)],
)
Repeating a batch does not grow pp\_hj's memory. Peak memory rises with threads and with escalations (transient MPFR
allocations in the kernel's series steps, hundreds of MiB per thread on restarts); ew3 targets this peak. An earlier
development run of the full table (16 threads, before the final ew2 commits) peaked at #num(N.ew_table_superseded.peak_gib, d: 3) GiB;
it is superseded and not used for any other number.

= Precision control
#btable(
  columns: (3.2fr, 2.4fr),
  align: (left, left),
  header: ([full table, full-grid banks, tolerance $10^(-6)$], [rows]),
  [rows with any escalation], [#ig(F.escalated_rows) (#pct(F.escalated_frac, d: 2))],
  [only the double-double projection (one per boson)], [#ig(F.projections2_rows) (#pct(F.projections2_rows / F.rows, d: 1))],
  [3--4 projections (MPFR re-projection)], [#ig(F.projections34_rows) (#pct(F.projections34_rows / F.rows, d: 2))],
  [5 or more projections], [#F.projections5plus_rows],
  [transport restarted in MPFR (149 bits)], [#F.mpfr_transport_rows (#pct(F.mpfr_transport_rows / F.rows, d: 2))],
  [re-transport at more digits], [#F.kernel_escalated_rows rows, #F.kernel_escalated_estimates of #ig(F.estimates) estimates],
  [checked RustFlow transport], [never needed],
  [target not met], [#F.log.unmet (row #F.unmet_rows.at(0).row)],
)
Escalation is concentrated in the soft corner: every row with $(s - m_H^2)\/s < 10^(-2)$ escalates, against
#pct(N.softness.at(0).escalated / N.softness.at(0).n, d: 2) of the rows above 0.1 (@tab:soft). On 400 and 1500 random rows,
#B.t1.escalated of #B.t1.estimates and #B.tol6.escalated of #B.tol6.estimates estimates escalated.

#btable(
  columns: (2.4fr, 1.2fr, 1.2fr, 1.2fr, 1.1fr, 1fr),
  align: (left, right, right, right, right, right),
  header: ([amplitude tolerance (1500 rows, 16 thr.)], [core-s / point], [relative cost], [batch wall s], [slowest point, engine CPU-s], [peak MiB]),
  [$10^(-6)$ (default, target $10^(-5)$)], [#num(B.tol6.core_s_per_point, d: 4)], [1], [#num(B.tol6.wall_s, d: 4)], [#num(B.tol6.engine_cpu.max, d: 3)], [#mib(B.tol6.peak_mib)],
  [$10^(-8)$], [#num(B.tol8.core_s_per_point, d: 4)], [#num(B.tol8_over_tol6, d: 3)], [#num(B.tol8.wall_s, d: 4)], [#num(B.tol8.engine_cpu.max, d: 3)], [#mib(B.tol8.peak_mib)],
  [$10^(-10)$], [#num(B.tol10.core_s_per_point, d: 4)], [#num(B.tol10_over_tol6, d: 3)], [#num(B.tol10.wall_s, d: 4)], [#num(B.tol10.engine_cpu.max, d: 3)], [#mib(B.tol10.peak_mib)],
  [$10^(-10)$, #T.log.rows table rows, #T.log.threads thr., merged code], [#num(T.log.cpu_per_row, d: 4)], [#num(T.over_full, d: 3) (vs full table)], [#num(T.log.wall_s, d: 4)], [#num(T.log.engine_cpu.max, d: 4)], [#mib(T.log.peak_mib)],
  [same rows, pre-merge build], [#num(N.ew_table_tight_premerge.log.cpu_per_row, d: 4)], [#num(N.ew_table_tight_premerge.over_full, d: 3) (vs its full table)], [#num(N.ew_table_tight_premerge.log.wall_s, d: 4)], [#num(N.ew_table_tight_premerge.log.engine_cpu.max, d: 4)], [#mib(N.ew_table_tight_premerge.log.peak_mib)],
)
The $10^(-5)$ target on squared matrix elements maps to $10^(-6)$ on the amplitude; for $2"Re"("EW" "HEFT"^*)$ the
amplitude error is divided by the cosine between the two amplitudes (above #tv("interference_cosine_min") on the old sample). In the top loop the
$10^(-5)$ target sends #N.toploop_perf.double_double_points of #ig(N.toploop_perf.points) points (#pct(N.toploop_perf.double_double_points / N.toploop_perf.points, d: 3))
to double-double and none to MPFR, with no re-request; at the top loop's own default tolerance $10^(-10)$,
#ig(N.toploop_stab.dd_points) points (#pct(N.toploop_stab.dd_points / 29175, d: 1)) go to double-double and #N.toploop_stab.mpfr_points to MPFR.

= Known limitations and open items
- *RustFlow kernel review.* PRs \#33 (stage timing), \#34 (canonical kernel) and \#35 (Higgs+jet public API) were
  reviewed with REQUEST_CHANGES. The major finding of \#34: the weighted Dyson bound swaps a maximum and an integral and
  can strictly underestimate error growth (counterexample: bound #fixed(tv("review_dyson_bound"), 1) against a true order-2 growth of
  #fixed(tv("review_true_growth"), 2)\; the componentwise bound, #fixed(tv("review_componentwise"), 1), is valid but the smaller one is selected). Further majors: singular-point distances near the
  segment end, real-root checks for degree #sym.gt.eq 3, unvalidated boundaries and NaN/negative errors. Fixes are in
  progress (rustflow4). The kernel's error estimates used here are therefore estimates under review, not proofs; the
  calibration and old-code comparisons above found no violation.
- *Pending from ew3* (verifier of `8a2eea1`): exact unsnapped mass ratio and the snapping error in the estimate; the
  per-point escalation budget (#tv("escalation_budget_s") s) is not enforced (#tv("verify_ew2_budget_wall_min_s")--#tv("verify_ew2_budget_wall_max_s") s wall, ending in a flagged value, at a collinear point
  $u = -10^(-4)$ GeV#super[2], $s = 4 times 10^6$ GeV#super[2], beyond the old table's coverage), and a point within a relative
  $10^(-12)$ of the root-6 surface at $s = 10^6$ GeV#super[2] ends in an error only after #tv("root6_surface_fail_s_lo")--#tv("root6_surface_fail_s_hi") s with
  the shipped bank (the full-grid banks serve it in #tv("root6_surface_legacy_s") s); without a licence a call from a
  thread other than the constructing one aborts; one failing point in a batch makes the matrix-element layer bisect
  (about $3n$ evaluations); per-point CPU accounting omits discarded attempts; memory peak.
- *Unlicensed Symbolica:* one restricted thread per user (a file lock); a second unlicensed thread or process of the same
  user aborts. Parallel Monte Carlo jobs need a Symbolica licence. The top loop and HEFT need none.
- *Coverage:* points beyond the old table's coverage end in an error: $(s - m_H^2)\/m_H^2 = 10^(-7)$ after
  #tv("coverage_soft_fail_s_lo")--#tv("coverage_soft_fail_s_hi") s, and $t = -10^(-6)$ GeV#super[2] at $s = 10^6$ GeV#super[2] after
  #tv("coverage_t_fail_s_lo")--#tv("coverage_t_fail_s_hi") s (both banks)\; the region will be documented and pre-checked.
- *core3 and api, merged into integration after `8a2eea1` (`5c136d3`, `5cf5c73`) and not yet measured here:* closure-defect
  consistency of per-helicity values, pessimistic per-helicity flags, tolerance floor on the first request; the calculator
  facade, `pp_hj` command line, Python module and README.
- *Dependency pins:* RustFlow comes from a local path patch (to be replaced by upstream main after the merge); the
  FeynKIT revision `bbe81189` is no longer on its branch head; OneLoopMaster `a4b16f70` differs from the revision that the
  Symbolica community branch pins.
- *Not yet measured:* pp\_hj top loop and HEFT on the 200 mc200 points (the old reference values exist), EW at the
  default exact card through the final API, and per-helicity comparisons beyond check_sa.

= Reproduction
*Old code* (from `benchmarks/old_code/RUNS.md`, which lists every run with its exact command line; Mathematica only to
run the old code; `env.sh` sets the kernel path; `W` is the raw-run directory `SCRATCHPAD/work/baseline/runs`):
```
source SCRATCHPAD/ops/env.sh; cd benchmarks; python3 old_code/setup_runtree.py
R="python3 old_code/run_benchmark.py --points points/mc200.json --workers 8"
$R --mode persistent --channels Z,W --name mc200_per
$R --mode syscall --channels Z,W --name mc200_sys --clean-view
$R --mode persistent --channels top --name mc200_top_per --clear-cache
python3 old_code/collect_reference.py --points points/mc200.json --runs $W/mc200_sys2 $W/mc200_sys ...
python3 old_code/summarize.py
```
*pp\_hj* (worktree of `agent/ew2` at `918a020`, the EW engine of `8a2eea1`; `CARGO_BUILD_BUILD_DIR` left as exported; the
table runs as the verifier repeated them, the implementer's pre-merge runs are `SCRATCHPAD/work/ew2/run_tables.sh`
with 14 threads throughout; benchmarks `run_bench.sh`):
```
export PPHJ_FULL_GRID=SCRATCHPAD/work/cache   # the full-grid banks (the runs used this variable's former name)
T="cargo test --release -p pp_hj --test ew_table -- --ignored --nocapture old_monte_carlo_table_interference"
PPHJ_EW_THREADS=12 PPHJ_TABLE_ROWS=all PPHJ_TABLE_OUT=full.tsv $T
export PPHJ_EW_THREADS=14
PPHJ_EW_BANK=shipped PPHJ_TABLE_ROWS=random:6000:23 PPHJ_TABLE_OUT=shipped6000.tsv $T
PPHJ_TABLE_ROWS=random:2000:17 PPHJ_TABLE_TOLERANCE=1e-10 PPHJ_TABLE_OUT=tight2000.tsv $T
cargo build --release -p pp_hj --example ew_engine_bench   # B = the built example
$B rows=random:400:21 threads=1;  $B rows=random:400:21 threads=16,4
$B rows=random:1500:41 threads=16 tolerance=1e-6           # then 1e-8, 1e-10; bank=shipped
cargo test --release -p pp_hj --test matrix_element_performance -- --ignored --nocapture
```
*This document*: `PP_HJ_WORKSPACE=<workspace> python3 docs/benchmark/scripts/reduce.py` (raw logs #sym.arrow `docs/benchmark/data`), `plot.py`
(data #sym.arrow figures), `typst compile --ignore-system-fonts docs/benchmark.typ` (`docs/benchmark/README.md`).
