// pp_hj profiling report. Data: benchmark/data/report.json (written by benchmarks/profile/reduce.py) and
// benchmark/data/validation.json. Build: docs/benchmark/build.sh
#import "benchmark/lib/base.typ": *
#import "benchmark/lib/graphics.typ": *
#import "benchmark/lib/layout.typ": *

#let D = json("benchmark/data/report.json")
#let V = json("benchmark/data/validation.json")
#let M = json("benchmark/data/meta.json")
#let Q = D.at("qcd_provisional", default: none)
#let rows-of(key) = D.rows.filter(r => r.key == key)
#let row(key) = { let r = rows-of(key); if r.len() > 0 { r.first() } else { none } }
#let get(x, path) = { let v = x; for k in path.split("/") { if type(v) != dictionary or k not in v { return none }; v = v.at(k) }; v }

#set document(title: "pp_hj profiling", author: "pp_hj developers")
#set page(paper: "a4", margin: (x: 11mm, top: 15mm, bottom: 13mm),
  header: context {
    if counter(page).get().first() > 1 {
      set text(tiny, fill: ink2)
      grid(columns: (1fr, auto), [*pp_hj* profiling · #M.host.cpu_short], [#M.date])
      v(-5pt); line(length: 100%, stroke: hair)
    }
  },
  footer: context { set text(tiny, fill: ink2); align(center, counter(page).display("1 / 1", both: true)) })
#set text(font: sans, size: body-size, fill: ink, lang: "en", number-type: "lining", number-width: "tabular")
#set par(justify: false, leading: 0.5em)
#set table(stroke: none, inset: 0pt)

#let provisional-any = Q != none

// ---------------------------------------------------------- data helpers of the pages
#let qstats(cls, key) = if Q == none { none } else { get(Q, "classes/" + cls + "/" + key) }
#let med(st) = if st == none { none } else { st.median }

// One entry per line of the overview. `new`: one-core median, `t16`: median wall per point on 16 threads,
// `rss`: one-core peak memory, `old`: median per point of the old code, `old_rss`, `digits`: class counts.
#let overview-entries = {
  let out = ()
  let heft = row("heft"); let top = row("top"); let ewf = row("ew_full"); let ews = row("ew_shipped"); let ggh = row("ggh")
  let entry(r, label, group, proc, old, old-kind, t16-key) = if r != none {
    let nn = get(r, "new/one_core/wall")
    let t16 = get(r, "new/" + t16-key + "/wall")
    ((group: group, label: label, proc: proc, r: r, new: med(nn), t16: med(t16), rss: med(get(r, "new_rss/one_point")), digits: get(r, "digits"), old: med(old), old-kind: old-kind, old-rss: med(get(r, "old/syscall_rss"))),)
  } else { () }
  out += entry(heft, "HEFT", "g g → H g: tree and one loop", none, none, none, "t16")
  out += entry(top, "top loop, one loop", "g g → H g: tree and one loop", none, get(top, "old/persistent_wall"), "one kernel, one point", "t16")
  out += entry(ewf, "EW, full grid", "g g → H g: two-loop mixed QCD–EW, W and Z", none, get(ewf, "old/persistent_wall"), "one kernel, one point", "t16")
  out += entry(ews, "EW, shipped bank", "g g → H g: two-loop mixed QCD–EW, W and Z", none, get(ews, "old/persistent_wall"), "one kernel, one point", "t16")
  out += entry(ggh, "HEFT and EW pieces", "g g → H", none, none, none, "t16")
  let quark = D.at("qcd1l", default: none)
  if quark != none {
    let old1 = if Q == none { none } else { get(Q, "one_loop_old/transport_stage_s") }
    for (process, label) in (("d d~ > h g", [quark channels, d d̄ → H g]), ("d g > h d", [quark channels, d g → H d])) {
      if process in quark {
        let m = quark.at(process)
        out.push((group: "QCD, one loop: quark channels", label: label, proc: none, r: none, new: med(m.one_core), t16: if m.t16 == none { none } else { med(m.t16) }, rss: none, digits: none, old: if old1 == none { none } else { med(old1) }, old-kind: none, old-rss: none))
      }
    }
  }
  out
}

#let ratio-of(e) = if e.old != none and e.new != none { e.old / e.new } else { none }

// QCD lines: one per class of points, from the kernel campaign (provisional)
#let qcd-names = (node: "on a grid node", near: "next to a node", bulk: "between the nodes", edge: "collinear edges", threshold: "top threshold", below: "below 129 GeV", beyond: "above 30 TeV", mass: "off the grid mass")
#let O = D.at("old_qcd", default: none)
#let qcd-class-order = ("node", "near", "bulk", "edge", "threshold", "below", "beyond", "mass")
// pp_hj: measured (measure.py qcd2l) where present, else the provisional kernel campaign; the old code: its large campaign
// (old_qcd) where present, else the provisional campaign of 16 points.
#let qcd-entries = {
  let out = ()
  for c in qcd-class-order {
    let m = if D.at("qcd_measured", default: none) != none { D.qcd_measured.at(c, default: none) } else { none }
    let n = if m != none { m.one_core } else { qstats(c, "new_s") }
    let o = if O != none and c in O { O.at(c).wall_s } else { qstats(c, "old_topbottom_s") }
    if n == none and o == none { continue }
    let t16 = if D.at("qcd_measured", default: none) != none and "batches" in D.qcd_measured and m != none { D.qcd_measured.batches.at("16", default: none) } else { none }
    out.push((cls: c, new: med(n), old: med(o), stat: n, oldstat: o, t16: t16, count: if n != none { n.n } else if o != none { o.n } else { 0 }, rss: if O != none and c in O { med(O.at(c).rss_bytes) } else { none }, measured: m != none))
  }
  out
}
#let all-ratios = overview-entries.map(ratio-of).filter(x => x != none) + qcd-entries.map(e => if e.new != none and e.old != none { e.old / e.new }).filter(x => x != none)

// ============================================================ 1 OVERVIEW ==
#let row-h = 6.4mm
#let rat-lo = 1.0
#let rat-hi = 1e7
#let bar-w = 24mm
#let digit-w = 29mm
#let rat-text(q) = {
  if q >= 1e4 { let e = int(calc.floor(calc.log(q, base: 10))); let m = q / calc.pow(10.0, e); [×#fixed(m, 1)·10#super(typographic: false, size: 0.75em)[#e]] } else if q >= 100 { [×#int-s(calc.round(q / 10) * 10)] } else { [×#sig(q, n: 2)] }
}
#let rat-cells(q, h) = {
  let x = lx(calc.clamp(q, rat-lo, rat-hi), rat-lo, rat-hi) * bar-w
  box(width: bar-w, height: h, {
    place(top + left, ratio-bar(q, rat-lo, rat-hi, bar-w, h))
    let tw = 34pt
    let tx = calc.max(0pt, calc.min(x + 2pt, bar-w - 1pt))
    place(top + left, dx: tx, dy: (h - 6pt) / 2, text(tiny, weight: "medium", rat-text(q)))
  })
}

#let cell-time(t) = align(right + horizon, if t == none { none-mark } else { t-disp(t) })
#let cell-mem(b) = align(right + horizon, if b == none { none-mark } else { mem-disp(b) })
#let label-cell(body, sub: none) = box(height: row-h, width: 100%, align(left + horizon, [#text(body-size)[#body]#if sub != none [ #text(tiny, fill: ink2, sub)]]))

#let overview-table = {
  let cols = (38mm, 19mm, 16mm, 15mm, digit-w, 18mm, bar-w, 16mm)
  let header = ([contribution], [pp_hj\ 1 core], [16 threads], [RAM\ 1 core], [stable digits], [old code\ 1 kernel], [old / pp_hj], [old RAM])
  table(columns: cols, column-gutter: 1.6mm, align: (left + horizon,) + (right + horizon,) * 3 + (left + horizon, right + horizon, left + horizon, right + horizon),
    table.header(..header.enumerate().map(((i, h)) => if i == 6 { align(left + bottom, pad(bottom: 2pt, box(width: bar-w, height: 15pt, { place(top + left, dy: 0pt, text(tiny, fill: ink2)[old / pp_hj]) ; for (t, l) in ((1.0, "1"), (1e3, "10³"), (1e6, "10⁶")) { place(top + left, dx: lx(t, rat-lo, rat-hi) * bar-w - 6pt, dy: 8pt, box(width: 12pt, align(center, text(5.4pt, fill: ink2, l)))) } }))) } else { hd(h, a: if i in (0, 4) { left } else { right }) }), table.hline(stroke: rule-line)),
    ..{
      let cells = ()
      let last = ""
      for e in overview-entries {
        if e.group != last { cells += group-head(e.group, 8); last = e.group }
        let digits = e.digits
        cells.push(label-cell(e.label))
        cells.push(cell-time(e.new)); cells.push(cell-time(e.t16)); cells.push(cell-mem(e.rss))
        cells.push(box(height: row-h, align(left + horizon, if digits == none { none-mark } else { digit-bar(digits.classes, digit-w - 1mm) })))
        cells.push(align(right + horizon, if e.old == none { text(fill: ink3)[–] } else { [#t-disp(e.old)] }))
        cells.push(box(height: row-h, align(left + horizon, { let q = ratio-of(e); if q == none { none-mark } else { box(width: bar-w, height: row-h, { rat-cells(q, row-h); place(dx: 0pt, dy: 0pt, box()) }) } })))
        cells.push(cell-mem(e.old-rss))
        cells.push(table.hline(stroke: hair))
      }
      if qcd-entries.len() > 0 {
        cells += group-head([QCD with exact masses, one and two loops #h(3pt) #provisional-chip], 8)
        for e in qcd-entries {
          let q = if e.new != none and e.old != none { e.old / e.new } else { none }
          cells.push(label-cell(qcd-names.at(e.cls), sub: [#e.count points]))
          cells.push(cell-time(e.new)); cells.push(align(right + horizon, if e.t16 == none { none-mark } else { t-disp(e.t16.median) })); cells.push(align(right + horizon, none-mark))
          let s = get(Q, "digits_by_class/" + e.cls)
          cells.push(box(height: row-h, align(left + horizon, if s != none { digit-bar(s.digit_classes, digit-w - 1mm) } else { none-mark })))
          cells.push(align(right + horizon, if e.old == none { none-mark } else { t-disp(e.old) }))
          cells.push(box(height: row-h, align(left + horizon, if q == none { none-mark } else { rat-cells(q, row-h) })))
          cells.push(cell-mem(e.rss))
          cells.push(table.hline(stroke: hair))
        }
      }
      cells
    })
}

#let t-strip-lo = 1e-7
#let t-strip-hi = 1e4
#let strip-w = 92mm

#let overview = {
  title-block([*pp_hj* #text(weight: "light")[profiling]], ([#M.host.cpu_short · #M.host.logical CPUs · pp_hj #M.version], M.date))
  lg([#dot(new-col) pp_hj], [#dot(old-col) old code (Mathematica, one kernel per point)], [#provisional-chip numbers from a development branch])
  v(1pt)
  lg([stable digits #h(3pt)#digit-names.enumerate().map(((i, n)) => [#sw(digit-cols.at(i))#h(2pt)#n]).join(h(3.6pt))], [times per phase-space point: median over the points; #h(1pt) 16 threads: wall time per point of one batch])
  v(3pt)
  overview-table
}
#overview

// ================================================================= 2 TIMES ==
#let axis-width = 84mm
#let strip-h = 5.2mm
#let legend-marks = lg(
  [#box(width: 8pt, height: 5pt, baseline: 0pt, place(horizon, circle(radius: 2.2pt, fill: new-col, stroke: none))) pp_hj, one core],
  [#box(width: 8pt, height: 5pt, baseline: 0pt, place(horizon, rect(width: 4pt, height: 4pt, fill: white, stroke: 0.9pt + new-col))) pp_hj, 16 threads (wall per point)],
  [#box(width: 8pt, height: 5pt, baseline: 0pt, place(horizon, polygon(fill: old-col, stroke: none, (0pt, 4.4pt), (2.6pt, 0pt), (5.2pt, 4.4pt)))) old code, one kernel],
  [bar 25–75 %, line 5–95 % of the points, mark the median])

#let dist-rows = {
  let out = ()
  for (key, label, group) in (("heft", "HEFT", "g g → H g"), ("top", "top loop", "g g → H g"), ("ew_full", "EW, full grid", "two-loop EW"), ("ew_shipped", "EW, shipped bank", "two-loop EW")) {
    let r = row(key); if r == none { continue }
    out.push((label: label, group: group, one: get(r, "new/one_core/wall"), t16: get(r, "new/t16/wall"), old: get(r, "old/persistent_wall")))
  }
  for e in qcd-entries {
    out.push((label: "QCD, " + qcd-names.at(e.cls), group: "QCD, all pieces of a point (provisional)", one: e.stat, t16: e.t16, old: e.oldstat))
  }
  out
}
#let t-lo = 1e-7
#let t-hi = 1e4
#let strip-axis-names = box(width: axis-width, height: 8pt, { for (t, l) in ((1e-6, "1 µs"), (1e-4, "100 µs"), (1e-2, "10 ms"), (1.0, "1 s"), (1e2, "100 s")) { place(dx: lx(t, t-lo, t-hi) * axis-width - 14pt, dy: 1pt, box(width: 28pt, align(center, text(5.4pt, fill: ink2, l)))) } })

#let times-page = {
  section[Running time per phase-space point]
  legend-marks
  v(2pt)
  let cols = (38mm, 19mm, 19mm, 19mm, axis-width)
  table(columns: cols, column-gutter: 1.6mm, align: (left + horizon, right + horizon, right + horizon, right + horizon, left + horizon),
    table.header(hd(a: left)[contribution], hd[1 core\ median], hd[16 threads], hd[old code\ 1 kernel], align(left + bottom, pad(bottom: 2pt, strip-axis-names)), table.hline(stroke: rule-line)),
    ..{
      let cells = ()
      let last = ""
      for r in dist-rows {
        if r.group != last { cells.push(table.cell(colspan: 5, inset: (top: 5pt, bottom: 1.5pt), text(8.4pt, weight: "bold", fill: navy, r.group))); cells.push(table.hline(stroke: 0.8pt + navy.lighten(35%))); last = r.group }
        cells.push(box(height: strip-h, align(left + horizon, text(body-size, r.label))))
        cells.push(align(right + horizon, if r.one == none { none-mark } else { t-disp(r.one.median) }))
        cells.push(align(right + horizon, if r.t16 == none { none-mark } else { t-disp(r.t16.median) }))
        cells.push(align(right + horizon, if r.old == none { none-mark } else { t-disp(r.old.median) }))
        cells.push(box(width: axis-width, height: strip-h, {
          place(top + left, axis-grid(t-lo, t-hi, axis-width, strip-h))
          if r.old != none { place(top + left, range-strip(r.old, t-lo, t-hi, axis-width, strip-h, col: old-col, shape: "triangle")) }
          if r.one != none { place(top + left, range-strip(r.one, t-lo, t-hi, axis-width, strip-h, col: new-col, shape: "disc")) }
          if r.t16 != none { place(top + left, range-strip(r.t16, t-lo, t-hi, axis-width, strip-h, col: new-col, shape: "square", hollow: true)) }
        }))
        cells.push(table.hline(stroke: hair))
      }
      cells
    })
  note[Old code: one persistent Mathematica kernel (top loop: grid reset and kernel cache cleared after every point); several kernels in parallel divide its times by their number and multiply its memory by it. QCD rows (16 points, kernel and old campaigns on different load levels of one host): all pieces and all subprocesses of a point.]
}
#v(4pt)
#times-page

// ================================================================ 3 MEMORY ==
#let mem-lo = 2e7
#let mem-hi = 4e10
#let mem-labels = ((1e8, "100 MB"), (1e9, "1 GB"), (1e10, "10 GB"))
#let mem-names = box(width: axis-width, height: 8pt, { for (t, l) in mem-labels { place(dx: lx(t, mem-lo, mem-hi) * axis-width - 14pt, dy: 1pt, box(width: 28pt, align(center, text(5.4pt, fill: ink2, l)))) } })
#let mem-rows = {
  let out = ()
  for (key, label, group) in (("top", "top loop", "g g → H g"), ("heft", "HEFT", "g g → H g"), ("ew_full", "EW, full grid", "two-loop EW"), ("ew_shipped", "EW, shipped bank", "two-loop EW")) {
    let r = row(key); if r == none { continue }
    let one = get(r, "new_rss/one_point")
    let batch = get(r, "new_rss/batch")
    out.push((label: label, group: group, one: one, batch: batch, old: get(r, "old/syscall_rss")))
  }
  out
}

#let mem-page = {
  v(6pt)
  section[Peak memory (resident set)]
  lg(
    [#box(width: 8pt, height: 5pt, baseline: 0pt, place(horizon, circle(radius: 2.2pt, fill: new-col, stroke: none))) pp_hj, one process per point],
    [#box(width: 8pt, height: 5pt, baseline: 0pt, place(horizon, rect(width: 4pt, height: 4pt, fill: white, stroke: 0.9pt + new-col))) pp_hj, 16 threads, one batch],
    [#box(width: 8pt, height: 5pt, baseline: 0pt, place(horizon, polygon(fill: old-col, stroke: none, (0pt, 4.4pt), (2.6pt, 0pt), (5.2pt, 4.4pt)))) old code, one process per point],
    [bar 25–75 %, line 5–95 %, mark the median])
  v(2pt)
  let cols = (38mm, 19mm, 19mm, 19mm, axis-width)
  table(columns: cols, column-gutter: 1.6mm, align: (left + horizon, right + horizon, right + horizon, right + horizon, left + horizon),
    table.header(hd(a: left)[contribution], hd[1 process\ per point], hd[16 threads\ batch], hd[old code\ 1 process], align(left + bottom, pad(bottom: 2pt, mem-names)), table.hline(stroke: rule-line)),
    ..{
      let cells = ()
      let last = ""
      for r in mem-rows {
        if r.group != last { cells.push(table.cell(colspan: 5, inset: (top: 5pt, bottom: 1.5pt), text(8.4pt, weight: "bold", fill: navy, r.group))); cells.push(table.hline(stroke: 0.8pt + navy.lighten(35%))); last = r.group }
        cells.push(box(height: strip-h, align(left + horizon, text(body-size, r.label))))
        cells.push(align(right + horizon, if r.one == none { none-mark } else { mem-disp(r.one.median) }))
        cells.push(align(right + horizon, if r.batch == none { none-mark } else { mem-disp(r.batch.median) }))
        cells.push(align(right + horizon, if r.old == none { none-mark } else { mem-disp(r.old.median) }))
        cells.push(box(width: axis-width, height: strip-h, {
          place(top + left, axis-grid(mem-lo, mem-hi, axis-width, strip-h))
          if r.old != none { place(top + left, range-strip(r.old, mem-lo, mem-hi, axis-width, strip-h, col: old-col, shape: "triangle")) }
          if r.one != none { place(top + left, range-strip(r.one, mem-lo, mem-hi, axis-width, strip-h, col: new-col, shape: "disc")) }
          if r.batch != none { place(top + left, range-strip(r.batch, mem-lo, mem-hi, axis-width, strip-h, col: new-col, shape: "square", hollow: true)) }
        }))
        cells.push(table.hline(stroke: hair))
      }
      if Q != none {
        cells.push(table.cell(colspan: 5, inset: (top: 5pt, bottom: 1.5pt), text(8.4pt, weight: "bold", fill: navy, [QCD, all pieces of a point #h(2pt) #provisional-chip])))
        cells.push(table.hline(stroke: 0.8pt + navy.lighten(35%)))
        cells.push(box(height: strip-h, align(left + horizon, text(body-size)[kernel campaign, 8 threads])))
        cells.push(align(right + horizon, none-mark)); cells.push(align(right + horizon, [0.9#thin#text(0.82em, fill: ink2)[GB]])); cells.push(align(right + horizon, [1.4–20#thin#text(0.82em, fill: ink2)[GB]]))
        cells.push(box(width: axis-width, height: strip-h, {
          place(top + left, axis-grid(mem-lo, mem-hi, axis-width, strip-h))
          place(top + left, range-line(1.4e9, 2.0e10, mem-lo, mem-hi, axis-width, strip-h, col: old-col))
          place(top + left, point-mark(0.9e9 * 1.07, mem-lo, mem-hi, axis-width, strip-h, col: new-col, shape: "square"))
        }))
        cells.push(table.hline(stroke: hair))
      }
      cells
    })
  note[One process per point: peak resident set of a fresh process that evaluates one point (pp_hj: the engine of one contribution; old code: one system-call kernel). Batch: 16 threads, all points of the suite at once (EW: 300). A persistent old kernel holds more: median #int-s(V.old_kernel_growth.median_mib)#sym.space.nobreak.narrow MiB after 50 points.]
}
#pagebreak()
#mem-page

// ============================================================ 4 STABILITY ==
#let stab-rows = {
  let out = ()
  for (key, label, ref) in (("heft", "HEFT", "exact rational arithmetic"), ("top", "top loop", "old code"), ("ew_full", "EW, W and Z", "old code")) {
    let r = row(key); if r == none or r.at("digits", default: none) == none { continue }
    out.push((label: label, ref: ref, n: r.digits.n, classes: r.digits.classes, worst: r.digits.worst_digits, honest: none, old: get(r, "old_digits")))
  }
  if Q != none {
    for (key, label) in (("one_loop", "QCD, one loop"), ("two_loop", "QCD, two loops")) {
      let s = get(Q, "stability/" + key)
      out.push((label: label, ref: "old code (provisional)", n: s.n, classes: s.digit_classes, worst: s.worst_digits, honest: none, old: none))
    }
  }
  out
}
#let stability-page = {
  section[Stable digits]
  lg([digits of agreement with the reference per point (helicity-summed norm of the amplitude; HEFT: $|"HEFT"|^2$): #h(2pt)#digit-names.enumerate().map(((i, n)) => [#sw(digit-cols.at(i))#h(2pt)#n]).join(h(3.6pt))])
  v(2pt)
  table(columns: (30mm, 40mm, 14mm, 54mm, 16mm, 1fr), column-gutter: 1.6mm, align: (left + horizon, left + horizon, right + horizon, left + horizon, right + horizon, left + horizon),
    table.header(hd(a: left)[contribution], hd(a: left)[reference], hd[points], hd(a: left)[digits], hd[worst\ digits], hd(a: left)[old code run twice], table.hline(stroke: rule-line)),
    ..{
      let cells = ()
      for r in stab-rows {
        cells.push(box(height: row-h, align(left + horizon, text(body-size, r.label))))
        cells.push(box(height: row-h, align(left + horizon, text(small, r.ref))))
        cells.push(align(right + horizon, text(small, int-s(r.n))))
        cells.push(box(height: row-h, align(left + horizon, digit-bar(r.classes, 52mm))))
        cells.push(align(right + horizon, if r.worst >= 15 { [≥ 15] } else { fixed(r.worst, 1) }))
        cells.push(box(height: row-h, align(left + horizon, text(tiny, fill: ink2, if r.old == none { [–] } else { [identical at #r.old.identical/#r.old.points] }))))
        cells.push(table.hline(stroke: hair))
      }
      cells
    })
  note[Worst points: the largest deviations (up to 1.3 · 10#super[−8], W and Z) lie next to the soft limit, where pp_hj's error at its default tolerance dominates; a tighter request brings them to 10#super[−13]–10#super[−12]. At a few collinear points a difference of up to 5 · 10#super[−11] to the old code stays at a tight tolerance; it is open whether the old code or pp_hj is off.]
  v(4pt)
  section[Honesty of the error estimates]
  lg([true error / reported error against independent high-precision references (an honest estimate is at most 1) #h(6pt) † at tolerances #pow10(-6) and #pow10(-10)])
  v(2pt)
  let hv = V.ew_calibration
  table(columns: (34mm, 42mm, 18mm, 28mm, 24mm, 16mm, 1fr), column-gutter: 1.6mm, align: (left + horizon, left + horizon, right + horizon, right + horizon, right + horizon, right + horizon, left + horizon),
    table.header(hd(a: left)[contribution], hd(a: left)[reference], hd[evaluations], hd[median], hd[99 %], hd[largest], hd(a: left)[above 1], table.hline(stroke: rule-line)),
    ..{
      let line(name, ref, n, median, p99, maximum, above) = (
        box(height: 5mm, align(left + horizon, text(body-size, name))),
        box(height: 5mm, align(left + horizon, text(small, ref))),
        align(right + horizon, text(small, n)),
        align(right + horizon, text(small, median)),
        align(right + horizon, text(small, p99)),
        align(right + horizon, text(small, maximum)),
        box(height: 5mm, align(left + horizon, text(small, above))),
        table.hline(stroke: hair),
      )
      let cells = (
        ..line([EW, W and Z], [24-, 22- or 20-digit transports], int-s(hv.evaluations), [#fixed(hv.at("ratio_median_1e-6"), 3) / #fixed(hv.at("ratio_median_1e-10"), 3)#super(typographic: false)[†]], [#fixed(hv.at("ratio_p99_1e-6"), 2) / #fixed(hv.at("ratio_p99_1e-10"), 2)], fixed(hv.ratio_max, 2), [0]),
        ..line([top loop], [#(V.top_loop_honesty.reference_bits)-bit arithmetic], int-s(V.top_loop_honesty.evaluations), [–], [–], fixed(V.top_loop_honesty.ratio_max, 3), [0]),
        ..line([QCD transports #provisional-chip], [316-bit transports], int-s(V.qcd_transports.transports), [–], [–], fixed(V.qcd_transports.ratio_max_188, 3), [0]),
      )
      cells
    })
}
#v(4pt)
#stability-page

// ================================================================ 5 SPEED-UP ==
#let stage-labels = (setup: "kernel, inputs", segments: "contour, segments", expansion: "expansion of the DE", integration: "integration (QCD: transport)", matching: "matching, checks", projection: "masters, projection (QCD: form factors)", transport: "transport", conversion: "conversion", selection: "source selection", rest: "rest")
#let stage-line(label, total-text, parts, w) = (
  box(height: 6.2mm, align(left + horizon, text(body-size, label))),
  box(height: 6.2mm, align(right + horizon, text(small, total-text))),
  box(height: 6.2mm, align(left + horizon, stage-bar(parts.map(p => (stage-cols.at(p.at(0)), p.at(1))), w, h: 8pt))),
)
#let old-groups-parts = (d) => ("setup", "segments", "expansion", "integration", "matching", "projection").map(k => (k, d.groups.at(k))).filter(p => p.at(1) > 0)
#let ew-new-parts = if "ew_stage_split" in D { let s = D.ew_stage_split.stages; let out = (("transport", s.transport), ("projection", s.projection), ("conversion", s.conversion), ("selection", s.selection)); out.push(("rest", D.ew_stage_split.unattributed)); out } else { () }
#let qcd-old-parts = if Q == none { () } else { let c = Q.classes.near; (("transport", c.old_topbottom_transport_s.mean), ("projection", c.old_topbottom_plugin_s.mean), ("rest", c.old_topbottom_s.mean - c.old_topbottom_transport_s.mean - c.old_topbottom_plugin_s.mean)) }
#let qcd-new-parts = if Q == none { () } else { let c = Q.classes.near; (("transport", c.new_transport_s.mean), ("projection", c.new_form_factor_s.mean)) }

#let factor-names = (
  total_qcd: ([QCD, whole point, provisional], [all pieces and subprocesses, compiled kernel against the old wall time]),
  total_top: ([top loop, whole evaluation], [scalar integrals from closed forms instead of transported expansions]),
  total_ew_full: ([EW, whole evaluation], [persistent kernel, full grid, one core]),
  total_ew_shipped: ([EW, whole evaluation, shipped bank], [persistent kernel, shipped bank, one core]),
  kernel_ew: ([EW transport kernel], [one compiled pass per transport instead of the old Mathematica series expansion]),
  kernel_qcd: ([QCD transport kernel (two loops)], [single-pass kernel instead of the general route]),
  precision: ([double-double arithmetic on demand], [106-bit transports, 163-bit MPFR only where needed]),
  grid: ([full boundary grid instead of the shipped bank], [shorter EW transports from nearer sources]),
  threads_ew: ([16 threads in one process], [wall time of an EW batch against one core]),
  persistent: ([one process for all points], [the old code started and reloaded its kernel per call]),
)
#let factor-list = {
  let fs = D.factors.map(f => f.key)
  let drop = if "total_ew_full" in fs { ("total_ew_shipped",) } else { () }
  D.factors.filter(f => f.key in factor-names.keys() and f.key not in drop).sorted(key: f => -calc.sqrt(f.low * f.high))
}
#let gain-text(f) = if f.low >= 100 { [×#sig2(f.low)–#sig2(f.high)] } else { [×#sig2(f.low)–#sig2(f.high)] }
#let gain-str(f) = if calc.abs(f.high - f.low) / f.high < 0.02 { [×#sig2(f.low)] } else { [×#sig2(f.low)–#sig2(f.high)] }
#let speedup-page = {
  section[Where the speed-up comes from]
  grid(columns: (1fr, 1fr), column-gutter: 8mm,
    {
      sub[Stage split: the old code]
      lg(..("setup", "segments", "expansion", "integration", "matching", "projection").map(k => [#sw(stage-cols.at(k))#h(2pt)#stage-labels.at(k)]))
      v(2pt)
      table(columns: (28mm, 13mm, 1fr), column-gutter: 1.5mm, align: (left, right, left),
        ..stage-line([EW, per boson], [#sig(D.old_profile.ew.median_wall_s, n: 3) s], old-groups-parts(D.old_profile.ew), 44mm),
        ..stage-line([top loop], [#sig(D.old_profile.top.median_wall_s, n: 3) s], old-groups-parts(D.old_profile.top), 44mm),
        ..if Q != none { stage-line([QCD, per point #provisional-chip], [#t-disp(Q.classes.near.old_topbottom_s.mean)], qcd-old-parts, 44mm) } else { () },
      )
    },
    {
      sub[Stage split: pp_hj]
      lg([#sw(stage-cols.transport)#h(2pt)transport], [#sw(stage-cols.projection)#h(2pt)projection, form factors], [#sw(stage-cols.conversion)#h(2pt)conversion], [#sw(stage-cols.selection)#h(2pt)source selection], [#sw(stage-cols.rest)#h(2pt)rest])
      v(2pt)
      table(columns: (28mm, 13mm, 1fr), column-gutter: 1.5mm, align: (left, right, left),
        ..if D.ew_stage_split != none { stage-line([EW, W and Z], [#t-disp(D.ew_stage_split.mean_core_s)], ew-new-parts, 44mm) } else { () },
        ..if Q != none { stage-line([QCD, per point #provisional-chip], [#t-disp(Q.classes.near.new_s.mean)], qcd-new-parts, 44mm) } else { () },
      )
    })
  v(6pt)
  sub[Main factors, ranked by measured gain]
  table(columns: (52mm, 1fr, 30mm, 40mm), column-gutter: 2mm, inset: (x: 0pt, y: 2.2pt), align: (left + horizon, left + horizon, right + horizon, left + horizon),
    table.header(hd(a: left)[factor], hd(a: left)[what it replaces], hd[gain], hd(a: left)[measured on], table.hline(stroke: rule-line)),
    ..{
      let cells = ()
      for f in factor-list {
        let k = f.key
        let (name, what) = factor-names.at(k)
        let where = (kernel_ew: "one transport", kernel_qcd: "one two-loop transport", precision: "one transport", prepare: "one two-loop segment", grid: "one EW point", threads_ew: "one EW batch, 16 threads", persistent: "one call of the old code", total_top: "one point, one core", total_ew_full: "one point, one core", total_ew_shipped: "one point, one core", total_qcd: "one point, one core").at(k, default: "")
        cells.push(text(small, name))
        cells.push(text(small, fill: ink2, what))
        cells.push(text(small, weight: "semibold", gain-str(f)))
        cells.push(text(small, fill: ink2, where))
        cells.push(table.hline(stroke: hair))
      }
      cells
    })
}
#pagebreak()
#speedup-page

// ========================================================= 6 REPRODUCIBILITY ==
#let cmd(body) = box(inset: (x: 3pt, y: 1.2pt), radius: 1.5pt, fill: wash, text(font: "DejaVu Sans Mono", size: 6.6pt, body))
#let row2(k, body) = (align(top + left, text(small, weight: "semibold", k)), align(top + left, text(small, body)))
#let reproducibility = {
  section[Reproducing these numbers]
  grid(columns: (30mm, 1fr), column-gutter: 4mm, row-gutter: 4.2pt,
    ..row2([Set up], [the Python module (#cmd("maturin develop --release") in #cmd("crates/pp_hj_py")), the full EW grid (release #cmd("grid-v1"), named by #cmd("PP_HJ_FULL_GRID")), the QCD boundary grid (#cmd("pp_hj_cache qcd fetch"), 3.5 GB). A Symbolica licence is needed for several threads.]),
    ..row2([Measure pp_hj], [#cmd("PP_HJ_FULL_GRID=… benchmarks/profile/run_all.sh") runs every suite (HEFT, top loop, EW, g g → H; #cmd("--smoke") for a two-minute test) into #cmd("benchmarks/profile/results/")\; one suite with #cmd("python3 benchmarks/profile/measure.py ew …"). Every configuration runs in its own process pinned to idle cores, runs interleaved. The QCD suite is #cmd("measure.py qcd2l --classes … --transport …")\; its transport is a parameter. The QCD digits: #cmd("stability_qcd.py")\.]),
    ..row2([Reduce and build], [#cmd("docs/benchmark/build.sh") reads the results and the old-code data of the repository (#cmd("benchmarks/reference")), writes #cmd("docs/benchmark/data/report.json") and typesets this report (Typst 0.15, Noto Sans).]),
    ..row2([Points], [#cmd("benchmarks/points"): #cmd("mc200") and #cmd("scan") (300 g g → H g points, 200 of them drawn from the old Monte Carlo table), #cmd("qcd_classes") (246 QCD points: on grid nodes, next to nodes, in the bulk, at the collinear edges, around the top threshold, below 129 GeV, above 30 TeV, off the grid's mass). The stable digits are measured against the old code's printed numbers of #cmd("benchmarks/reference") (and, for HEFT, exact rational arithmetic).]),
    ..row2([Old code], [the tools under #cmd("benchmarks/old_code") run the original Mathematica scripts unchanged (one kernel per point, or one persistent kernel) and time their stages; they need Mathematica 15, the unpacked old plugin and its boundary grid. The Wolfram scripts themselves and the old QCD code's driver live outside this repository. Mathematica is not used by pp_hj or by this report's scripts.]),
    ..row2([Validation numbers], [EW error calibration: #cmd("cargo test --release -p pp_hj --test ew_calibration -- --ignored")\; top loop against multi-precision references: #cmd("cargo test --release -p pp_hj --test matrix_element_top_loop")\; the old Monte Carlo table (29,175 points): #cmd("cargo test --release -p pp_hj --test ew_table -- --ignored") (needs the old table and the full grid).]),
    ..row2([Host], [#M.host.cpu · #M.host.logical logical CPUs · #M.host.memory, shared and loaded (load average 190–250 of 384 during the runs). Old code: Mathematica 15.0.1. Typst 0.15.1. pp_hj #M.version; provisional parts: the QCD numbers.]),
  )
}
#v(8pt)
#reproducibility
