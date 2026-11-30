// pp_hj profiling report. Data: benchmark/data/report.json (written by benchmarks/profile/reduce.py) and
// benchmark/data/validation.json, meta.json. Build: docs/benchmark/build.sh
#import "benchmark/lib/base.typ": *
#import "benchmark/lib/graphics.typ": *
#import "benchmark/lib/layout.typ": *
#import "benchmark/lib/graphs.typ" as fg

#let D = json("benchmark/data/report.json")
#let V = json("benchmark/data/validation.json")
#let M = json("benchmark/data/meta.json")
#let Q = D.qcd_provisional
#let rows = D.amplitudes.rows
#let qclasses = ("node", "bulk", "edge", "outside", "threshold", "mass").filter(c => D.amplitudes.rows.any(r => r.group == "two" and c in r.cells))
#let rows-of(group, ..names) = rows.filter(r => r.group == group and (names.pos().len() == 0 or r.amplitude in names.pos()))
#let cat = D.catalog

#set document(title: "pp_hj profiling", author: "pp_hj developers")
#set page(paper: "a4", margin: (x: 11mm, top: 14mm, bottom: 12mm),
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

#let mono(body, size: 7.2pt) = text(font: "DejaVu Sans Mono", size: size, weight: "bold", fill: navy, body)
#let sub-name = (gg: [g g → H g], qqbar: [q q̄ → H g], qg: [q g → H q], ggh: [g g → H])
#let class-name = (node: [grid node], bulk: [between the nodes], edge: [collinear edge], outside: [outside the grid], threshold: [top threshold], mass: [other top mass])
#let region-name = (bulk: [bulk], soft: [soft threshold], collinear: [collinear])
#let group-label = (top2: ([ytqcd + ytmt], [top]), bot2: ([ybqcd + ybmb], [bottom]), mix2: ([ytmb + ybmt], [top–bottom]))

// ============================================================ 1 SPEED-UP ==
#let r-lo = 1.0
#let r-hi = 1e7
#let cell-w = 40mm
#let cell-h = 13.6mm
#let big-x(q, size: 17pt) = {
  let body = if q >= 1e4 { let e = int(calc.floor(calc.log(q, base: 10))); let m = q / calc.pow(10.0, e); [#fixed(m, 1)·10#super(typographic: false, size: 0.62em, baseline: -0.45em)[#e]] } else if q >= 100 { [#int-s(calc.round(q / 10) * 10)] } else { [#sig(q, n: 2)] }
  text(size, weight: "bold", fill: navy)[×#body]
}
#let speed-cell(c, cell-w: cell-w, size: 17pt) = if c == none { none } else {
  box(width: cell-w, height: cell-h, {
    if c.ratio != none {
      place(top + left, dy: 2.0mm, big-x(c.ratio, size: size))
      place(top + right, dy: 2.3mm, text(6pt, fill: navy, align(right)[#t-disp(c.new.median)\ #text(fill: old-col)[#t-disp(c.old.median)]]))
      place(top + left, dy: 8.8mm, {
        box(width: cell-w, height: 3mm, {
          for t in decades(r-lo, r-hi) { place(top + left, dx: lx(t, r-lo, r-hi) * cell-w, line(angle: 90deg, length: 3mm, stroke: hair)) }
          place(top + left, rect(width: calc.max(lx(calc.clamp(c.ratio, r-lo, r-hi), r-lo, r-hi) * cell-w, 0.8pt), height: 2.8mm, fill: old-col, stroke: none, radius: 0.6pt))
        })
      })
    } else if c.new != none {
      place(top + left, dy: 4.4mm, text(9pt, weight: "semibold", fill: navy, t-disp(c.new.median)))
    }
  })
}
#let col-head(..names) = names.pos().map(n => align(left + bottom, pad(bottom: 1.5pt, text(tiny, fill: ink2, n))))
#let mem-pair(a, b) = align(right + horizon, text(small)[#if a == none { none-mark } else { mem-disp(a) } \ #text(fill: old-col, if b == none { none-mark } else { b })])
#let block-title(body, extra: none) = block(above: 9pt, below: 5pt, width: 100%, grid(columns: (1fr, auto), text(9.6pt, weight: "bold", fill: navy, body), text(tiny, fill: ink2, extra)))
#let speed-table(cols, head, ..cells) = table(columns: cols, column-gutter: 4mm, row-gutter: 0pt, align: left + horizon,
  table.header(..head, table.hline(stroke: rule-line)), ..cells)
#let label-w = 31mm
#let mem-w = 20mm
#let three = (cell-w, cell-w, cell-w)

#let page-speed = {
  title-block([*pp_hj* #text(weight: "light")[speed-up over the old code]], ([old code: Mathematica], [#M.host.cpu_short · #M.date]))
  v(0.5pt)
  lg([×N: time of the old code / time of pp_hj, one core each, per phase-space point; bar: 1 to 10#super(typographic: false, size: 0.7em)[7], logarithmic], [#text(fill: navy)[pp_hj] above, #text(fill: old-col)[old code] below; memory: peak, one process])
  // ---- one loop
  block-title([One loop, exact masses])
  speed-table((label-w, ..three, mem-w), col-head([amplitude], sub-name.gg, sub-name.qqbar, sub-name.qg, [memory]),
    ..for a in ("top", "bottom") {
      let rs = rows-of("one", a)
      (mono(a, size: 8pt),) + rs.map(r => speed-cell(r.cells.all)) + (mem-pair(rs.first().memory.one_point, if a == "top" { mem-disp(D.amplitudes.old_memory.top.median) } else { none }), table.hline(stroke: hair))
    })
  // ---- two-loop QCD
  block-title([Two loops, QCD (provisional)], extra: [memory off the nodes: pp_hj ≤ 0.9 GB, #text(fill: old-col)[old code 5.5–20 GB]])
  let qc = qclasses.slice(0, calc.min(4, qclasses.len()))
  let qw = if qc.len() > 3 { 29mm } else { cell-w }
  speed-table((label-w, ..qc.map(c => qw), mem-w), col-head([amplitudes, subprocess], ..qc.map(c => class-name.at(c)), [memory, node]),
    ..for g in ("top2", "bot2", "mix2") {
      let (name, what) = group-label.at(g)
      let out = ()
      for (i, r) in rows-of("two", g).enumerate() {
        out.push(box(height: cell-h, align(left + horizon, [#if i == 0 { mono(name, size: 7.4pt); h(3pt); text(tiny, fill: ink2, what); linebreak() }#text(small, sub-name.at(r.sub))])))
        for c in qc { out.push(speed-cell(r.cells.at(c, default: none), cell-w: qw, size: if qc.len() > 3 { 13pt } else { 17pt })) }
        out.push(if i == 0 { mem-pair(r.memory.one_point, [1.4–2.0#thin#text(0.82em)[GB]]) } else { align(right + horizon, text(small, mem-disp(r.memory.one_point))) })
        out.push(table.hline(stroke: hair))
      }
      out
    })
  // ---- mixed
  block-title([Two loops, mixed QCD–electroweak, g g → H g])
  speed-table((label-w, ..three, mem-w), col-head([amplitude], region-name.bulk, region-name.soft, region-name.collinear, [memory]),
    ..for a in ("w", "z") {
      let r = rows-of("ew", a).first()
      (mono(a, size: 8pt),) + ("bulk", "soft", "collinear").map(c => speed-cell(r.cells.at(c))) + (mem-pair(r.memory.one_point, mem-disp(D.amplitudes.old_memory.at(a).median)), table.hline(stroke: hair))
    })
  // ---- reference rows
  let value(r) = box(height: 6mm, align(left + horizon, text(9pt, fill: navy, weight: "semibold", t-disp(r.cells.all.new.median))))
  block-title([For reference: effective theory and g g → H], extra: [old code: Fortran, not timed])
  speed-table((label-w, ..three, mem-w), col-head([amplitude], sub-name.gg, sub-name.qqbar, sub-name.qg, [memory]),
    ..{
      let rs = rows-of("eff")
      (box(height: 6mm, align(left + horizon, mono([heft], size: 8pt))),) + rs.map(value) + (align(right + horizon, text(small, mem-disp(rs.first().memory.one_point))), table.hline(stroke: hair))
    })
  v(3pt)
  table(columns: (label-w, 31mm, 31mm, 31mm, 31mm, 1fr), column-gutter: 2.4mm, align: left + horizon,
    table.header(..col-head([], ..rows-of("ggh").map(r => mono(r.amplitude, size: 6.4pt)), []), table.hline(stroke: rule-line)),
    box(height: 6mm, align(left + horizon, text(small)[g g → H])), ..rows-of("ggh").map(value), align(right + horizon, text(small, mem-disp(rows-of("ggh").first().memory.one_point))), table.hline(stroke: hair))
}
#page-speed

// ==================================================== 2 NAMED AMPLITUDES ==
#let sub-marks(a) = {
  let s = a.subprocesses
  ("gg", "qqbar", "qg").filter(k => k in s).map(k => sub-name.at(k)).join([, ])
}
#let graph-of(name, kind) = {
  if name == "heft" { fg.heft(if kind == "gg" { "gg" } else { "qq" }) } else if name in ("top", "bottom") { fg.one(if kind == "gg" { "gg" } else { "qq" }, if name == "top" { fg.t-col } else { fg.b-col }, if name == "top" { [t] } else { [b] }) } else if name in ("ytqcd", "ybqcd") { let c = if name == "ytqcd" { (fg.t-col, [t]) } else { (fg.b-col, [b]) }; fg.two-qcd(if kind == "gg" { "gg" } else { "qq" }, c.at(0), c.at(1)) } else if name in ("ytmt", "ytmb", "ybmb", "ybmt") {
    let h = if name.starts-with("yt") { (fg.t-col, [t]) } else { (fg.b-col, [b]) }
    let e = if name.ends-with("mt") { (fg.t-col, [t]) } else { (fg.b-col, [b]) }
    fg.two-bubble(if kind == "gg" { "gg" } else { "qq" }, h.at(0), h.at(1), e.at(0), e.at(1))
  } else if name == "w" { fg.ew([W]) } else if name == "z" { fg.ew([Z]) }
}
#let ggh-graph = (heft_born: fg.ggh-born, heft_virtual: fg.ggh-virtual, ew_heft_born: fg.ggh-ew(), ew_heft_virtual: fg.ggh-ew(gluon-in: true))
#let coupling-name(c) = {
  let m = ("as^(3/2) / v": [α#sub[s]#super[3/2] / v], "yt as^(3/2)": [y#sub[t] α#sub[s]#super[3/2]], "yb as^(3/2)": [y#sub[b] α#sub[s]#super[3/2]], "yt as^(5/2)": [y#sub[t] α#sub[s]#super[5/2]], "yb as^(5/2)": [y#sub[b] α#sub[s]#super[5/2]], "gw^3 as^(3/2) mW": [g#sub[W]#super[3] m#sub[W] α#sub[s]#super[3/2]], "gw^3 as^(3/2) mW, Z": [g#sub[W]#super[3] m#sub[W] α#sub[s]#super[3/2], Z couplings], "as^2 / v^2": [α#sub[s]#super[2] / v#super[2]], "as^3 / v^2": [α#sub[s]#super[3] / v#super[2]], "a^2 as^2": [α#super[2] α#sub[s]#super[2]], "a^2 as^3": [α#super[2] α#sub[s]#super[3]])
  m.at(c)
}
#let am-h = 12.6mm
#let amp-row(a) = (
  box(height: am-h, align(left + horizon, mono(a.name, size: 8.2pt))),
  box(height: am-h, align(left + horizon, graph-of(a.name, "gg"))),
  box(height: am-h, align(left + horizon, if "qqbar" in a.subprocesses { graph-of(a.name, "qq") } else { none })),
  box(height: am-h, align(left + horizon, text(small, a.what))),
  box(height: am-h, align(left + horizon, text(small)[#str(a.loops)\ #coupling-name(a.coupling)])),
  box(height: am-h, align(left + horizon, text(tiny, fill: ink2, sub-marks(a)))),
  box(height: am-h, align(left + horizon, text(small)[#a.eps.replace("-", "−")])),
  table.hline(stroke: hair),
)
#let named-cols = (19mm, 30mm, 30mm, 42mm, 20mm, 21mm, 12mm)
#let named-head = ([name], [g g → H g], [quark channel], [what it is], [loops, couplings], [subprocesses], [powers of ε])
#let amp-groups = ((["eff"], [effective theory, tree level]), (["one"], [one loop, exact masses]), (["top2"], [two loops, QCD, top]), (["mix2"], [two loops, QCD, top–bottom]), (["bot2"], [two loops, QCD, bottom]), (["ew2"], [two loops, mixed QCD–electroweak]))
#let group-names = (eff: [effective theory, tree level], one: [one loop, exact masses], top2: [two loops, QCD, top], bot2: [two loops, QCD, bottom], mix2: [two loops, QCD, top–bottom], ew2: [two loops, mixed QCD–electroweak])
#let page-named = {
  section[Named amplitudes]
  lg([#box(width: 14pt, height: 5pt, baseline: 0.5pt, fg.canvas(5, 1.8, fg.gluon(fg.seg((0.2, 0.9), (4.8, 0.9)), r: 0.45, pitch: 1.0))) gluon], [#box(width: 14pt, height: 5pt, baseline: 0.5pt, fg.canvas(5, 1.8, fg.boson(fg.seg((0.2, 0.9), (4.8, 0.9)), r: 0.45, pitch: 1.5))) W, Z], [#box(width: 14pt, height: 5pt, baseline: 0.5pt, fg.canvas(5, 1.8, fg.quark(fg.seg((0.2, 0.9), (4.8, 0.9))))) quark (grey: light, blue: top, red: bottom)], [#box(width: 14pt, height: 5pt, baseline: 0.5pt, fg.canvas(5, 1.8, fg.higgs(fg.seg((0.2, 0.9), (4.8, 0.9))))) Higgs], [#box(width: 6pt, height: 6pt, baseline: 1pt, circle(radius: 2.6pt, fill: rgb("#f0c36a"), stroke: 0.7pt + ink)) effective vertex], [one representative graph per channel])
  v(1pt)
  table(columns: named-cols, column-gutter: 2mm, align: left + horizon,
    table.header(..named-head.map(h => hd(a: left, h)), table.hline(stroke: rule-line)),
    ..for g in ("eff", "one", "top2", "bot2", "mix2", "ew2") {
      let out = (table.cell(colspan: 7, inset: (top: 4pt, bottom: 2.4pt), text(7.6pt, weight: "bold", fill: navy, group-names.at(g))), table.hline(stroke: 0.6pt + navy.lighten(35%)))
      for a in cat.amplitudes.filter(a => a.group == g) { out += amp-row(a) }
      out
    },
    ..{
      let out = (table.cell(colspan: 7, inset: (top: 4pt, bottom: 2.4pt), text(7.6pt, weight: "bold", fill: navy, [g g → H])), table.hline(stroke: 0.6pt + navy.lighten(35%)))
      for p in cat.ggh {
        out += (box(height: am-h, align(left + horizon, mono(p.name, size: 7pt))), box(height: am-h, align(left + horizon, ggh-graph.at(p.name))), [], box(height: am-h, align(left + horizon, text(small, p.what))), box(height: am-h, align(left + horizon, text(small)[#str(p.loops)\ #coupling-name(p.coupling)])), box(height: am-h, align(left + horizon, text(tiny, fill: ink2, sub-name.ggh))), box(height: am-h, align(left + horizon, text(small)[#p.eps.replace("-", "−")])), table.hline(stroke: hair))
      }
      out
    })
  v(2pt)
  note[Sums: #cat.sums.map(s => [#mono(s.name, size: 6pt) = #s.is]).join([; ]). Terms: |A|#super[2], 2Re(A B\*), |A+B|#super[2], e.g. #mono(size: 6pt)[2Re((ytqcd+ytmt) top\*)], #mono(size: 6pt)[ew2].]
  v(1pt)
  note[QCD: strong interaction. Electroweak: W, Z. Effective theory (HEFT): Higgs–gluon contact vertex for infinite top mass. ε: dimensional regulator. Double-double: about 32 digits from two binary64 numbers. MPFR: arbitrary-precision numbers.]
}
#pagebreak()
#page-named

// ========================================================== 3 RUNNING TIME ==
#let axis-width = 84mm
#let strip-h = 4.4mm
#let t-lo = 1e-7
#let t-hi = 1e4
#let time-axis = box(width: axis-width, height: 8pt, { for (t, l) in ((1e-6, "1 µs"), (1e-4, "100 µs"), (1e-2, "10 ms"), (1.0, "1 s"), (1e2, "100 s")) { place(top + left, dx: lx(t, t-lo, t-hi) * axis-width - 14pt, dy: 1pt, box(width: 28pt, align(center, text(5.4pt, fill: ink2, l)))) } })
#let strip-cell(o, n, t16) = box(width: axis-width, height: strip-h, {
  place(top + left, axis-grid(t-lo, t-hi, axis-width, strip-h))
  if o != none { place(top + left, range-strip(o, t-lo, t-hi, axis-width, strip-h, col: old-col, shape: "triangle")) }
  if n != none { place(top + left, range-strip(n, t-lo, t-hi, axis-width, strip-h, col: new-col, shape: "disc")) }
  if t16 != none { place(top + left, range-strip(t16, t-lo, t-hi, axis-width, strip-h, col: new-col, shape: "square", hollow: true)) }
})
#let legend-marks = lg(
  [#box(width: 8pt, height: 5pt, baseline: 0pt, place(horizon, circle(radius: 2.2pt, fill: new-col, stroke: none))) pp_hj, one core],
  [#box(width: 8pt, height: 5pt, baseline: 0pt, place(horizon, rect(width: 4pt, height: 4pt, fill: white, stroke: 0.9pt + new-col))) pp_hj, 16 threads (wall time per point)],
  [#box(width: 8pt, height: 5pt, baseline: 0pt, place(horizon, polygon(fill: old-col, stroke: none, (0pt, 4.4pt), (2.6pt, 0pt), (5.2pt, 4.4pt)))) old code, one kernel],
  [bar 25–75 %, line 5–95 % of the points, mark the median])
#let tcol(x) = align(right + horizon, text(small, if x == none { none-mark } else { t-disp(x.median) }))
#let time-rows = {
  let out = ()
  let push(label, o, n, t) = out + ((label: label, o: o, n: n, t: t),)
  for (title, group, names) in (([effective theory], "eff", ("heft",)), ([one loop, top and bottom], "one", ("top", "bottom"))) {
    out = out + ((title: title),)
    for r in rows-of(group, ..names) {
      out = out + ((label: [#mono(r.amplitude, size: 6.6pt) #text(small, sub-name.at(r.sub))], o: r.cells.all.old, n: r.cells.all.new, t: r.t16),)
    }
  }
  out = out + ((title: [two loops, QCD (provisional)]),)
  for g in ("top2", "bot2", "mix2") {
    for r in rows-of("two", g) {
      for c in qclasses.filter(c => c in r.cells) {
        out = out + ((label: [#mono(group-label.at(g).at(0), size: 6.2pt) #text(small, sub-name.at(r.sub)), #text(tiny, fill: ink2, class-name.at(c))], o: r.cells.at(c).old, n: r.cells.at(c).new, t: if c == "node" { r.t16 } else { none }),)
      }
    }
  }
  out = out + ((title: [two loops, mixed QCD–electroweak, g g → H g]),)
  for a in ("w", "z") {
    let r = rows-of("ew", a).first()
    for c in ("all", "bulk", "soft", "collinear") {
      out = out + ((label: [#mono(a, size: 6.6pt) #text(small, region-name.at(c, default: [all points]))], o: r.cells.at(c).old, n: r.cells.at(c).new, t: if c == "all" { r.t16 } else { none }),)
    }
  }
  out = out + ((title: [g g → H]),)
  for r in rows-of("ggh") { out = out + ((label: [#mono(r.amplitude, size: 6.4pt)], o: none, n: r.cells.all.new, t: none),) }
  out
}
#let page-time = {
  section[Running time per phase-space point]
  legend-marks
  v(1pt)
  table(columns: (50mm, 15mm, 15mm, 15mm, axis-width), column-gutter: 1.2mm, align: (left + horizon, right + horizon, right + horizon, right + horizon, left + horizon),
    table.header(hd(a: left)[amplitude, subprocess, point class], hd[one core], hd[16 threads], hd[old code], align(left + bottom, pad(bottom: 1pt, time-axis)), table.hline(stroke: rule-line)),
    ..for r in time-rows {
      if "title" in r { (table.cell(colspan: 5, inset: (top: 3pt, bottom: 2pt), text(7.4pt, weight: "bold", fill: navy, r.title)), table.hline(stroke: 0.6pt + navy.lighten(35%))) } else {
        (box(height: strip-h, align(left + horizon, r.label)), tcol(r.n), tcol(r.t), tcol(r.o), strip-cell(r.o, r.n, r.t), table.hline(stroke: hair))
      }
    })
}
#pagebreak()
#page-time

// ============================================ 4 MEMORY, DIGITS, HONESTY ==
#let mem-lo = 3e7
#let mem-hi = 3e10
#let mem-axis = box(width: axis-width, height: 8pt, { for (t, l) in ((1e8, "100 MB"), (1e9, "1 GB"), (1e10, "10 GB")) { place(top + left, dx: lx(t, mem-lo, mem-hi) * axis-width - 14pt, dy: 1pt, box(width: 28pt, align(center, text(5.4pt, fill: ink2, l)))) } })
#let mem-strip(one, batch, old, range: none) = box(width: axis-width, height: strip-h, {
  place(top + left, axis-grid(mem-lo, mem-hi, axis-width, strip-h))
  if range != none { place(top + left, range-line(range.at(0), range.at(1), mem-lo, mem-hi, axis-width, strip-h, col: old-col)) }
  if old != none { place(top + left, range-strip(old, mem-lo, mem-hi, axis-width, strip-h, col: old-col, shape: "triangle")) }
  if one != none { place(top + left, point-mark(one, mem-lo, mem-hi, axis-width, strip-h, col: new-col)) }
  if batch != none { place(top + left, point-mark(batch, mem-lo, mem-hi, axis-width, strip-h, col: new-col, shape: "square")) }
})
#let memory-rows = {
  let out = ()
  let line(label, r, old: none, range: none, old-text: none) = (label: label, one: r.memory.one_point, batch: r.memory.batch, old: old, range: range, old-text: old-text)
  out.push(line(mono([heft], size: 6.6pt), rows-of("eff").first()))
  out.push(line(mono([top], size: 6.6pt), rows-of("one", "top").first(), old: D.amplitudes.old_memory.top))
  out.push(line(mono([bottom], size: 6.6pt), rows-of("one", "bottom").first()))
  for g in ("top2", "bot2", "mix2") {
    for r in rows-of("two", g).filter(r => r.sub in ("gg", "qqbar")) {
      out.push(line([#mono(group-label.at(g).at(0), size: 6.2pt) #text(small, sub-name.at(r.sub))], r, range: (1.4e9, 2.0e9), old-text: [1.4–2.0#thin#text(0.82em, fill: ink2)[GB]]))
    }
  }
  out.push(line(mono([w], size: 6.6pt), rows-of("ew", "w").first(), old: D.amplitudes.old_memory.w))
  out.push(line(mono([z], size: 6.6pt), rows-of("ew", "z").first(), old: D.amplitudes.old_memory.z))
  out
}
#let digit-rows = {
  let out = ()
  let own(name, ref) = if name in D.digits { let d = D.digits.at(name); ((name: name, ref: ref, n: d.n, classes: d.classes, worst: d.worst_digits),) } else { () }
  out += own("heft", [exact rational arithmetic])
  out += own("top", [old code])
  for name in ("bottom", "ytqcd", "ytmt", "ybqcd", "ybmb", "ytmb", "ybmt") {
    let d = Q.digits_by_amplitude.at(name)
    out.push((name: name, ref: [old code], n: d.n, classes: d.digit_classes, worst: d.worst_digits))
  }
  out += own("w", [old code]); out += own("z", [old code])
  out
}
#let page-memory = {
  section[Peak memory]
  lg(
    [#box(width: 8pt, height: 5pt, baseline: 0pt, place(horizon, circle(radius: 2.2pt, fill: new-col, stroke: none))) pp_hj, one point],
    [#box(width: 8pt, height: 5pt, baseline: 0pt, place(horizon, rect(width: 4pt, height: 4pt, fill: white, stroke: 0.9pt + new-col))) pp_hj, 16 threads, one batch],
    [#box(width: 8pt, height: 5pt, baseline: 0pt, place(horizon, polygon(fill: old-col, stroke: none, (0pt, 4.4pt), (2.6pt, 0pt), (5.2pt, 4.4pt)))) old code, one point per process (line: range)],
    [two-loop QCD: at grid nodes])
  v(1pt)
  table(columns: (50mm, 15mm, 15mm, 17mm, axis-width), column-gutter: 1.2mm, align: (left + horizon, right + horizon, right + horizon, right + horizon, left + horizon),
    table.header(hd(a: left)[amplitude], hd[one point], hd[16 threads], hd[old code], align(left + bottom, pad(bottom: 1pt, mem-axis)), table.hline(stroke: rule-line)),
    ..for r in memory-rows {
      (box(height: strip-h, align(left + horizon, r.label)), align(right + horizon, text(small, mem-disp(r.one))), align(right + horizon, text(small, mem-disp(r.batch))),
       align(right + horizon, text(small, if r.old != none { mem-disp(r.old.median) } else if r.old-text != none { r.old-text } else { none-mark })), mem-strip(r.one, r.batch, r.old, range: r.range), table.hline(stroke: hair))
    })
}
#let page-digits = {
  section[Stable digits (two-loop QCD and bottom provisional)]
  lg([digits that agree with the reference, share of the values: #h(2pt)#digit-names.enumerate().map(((i, n)) => [#sw(digit-cols.at(i))#h(2pt)#n]).join(h(3.6pt))])
  v(1pt)
  table(columns: (24mm, 40mm, 17mm, 88mm, 1fr), column-gutter: 1.6mm, align: (left + horizon, left + horizon, right + horizon, left + horizon, right + horizon),
    table.header(hd(a: left)[amplitude], hd(a: left)[reference], hd[values], hd(a: left)[digits], hd[worst], table.hline(stroke: rule-line)),
    ..for r in digit-rows {
      (box(height: 5.2mm, align(left + horizon, mono(r.name, size: 7pt))), text(small, r.ref), text(small, int-s(r.n)), digit-bar(r.classes, 86mm), text(small, if r.worst >= 15 { [≥ 15] } else { fixed(r.worst, 1) }), table.hline(stroke: hair))
    })
  v(2pt)
  note[Open: at a few collinear points W and Z differ from the old code by up to 5 · 10#super[−11], also at a tight tolerance; which of the two is off is not established.]
}
#let honesty-bars = {
  let entries = (
    ([W and Z], [20 to 24 digits], V.ew_calibration.evaluations, V.ew_calibration.ratio_max, V.ew_calibration.at("ratio_p99_1e-6"), V.ew_calibration.at("ratio_median_1e-6")),
    ([top], [512-bit arithmetic], V.top_loop_honesty.evaluations, V.top_loop_honesty.ratio_max, none, none),
    ([two-loop QCD transports], [316-bit transports], V.qcd_transports.transports, V.qcd_transports.ratio_max_188, none, none),
  )
  let w = 88mm
  let lo = 1e-3; let hi = 10.0
  table(columns: (40mm, 34mm, 14mm, w), column-gutter: 4mm, align: (left + horizon, left + horizon, right + horizon, left + horizon),
    table.header(hd(a: left)[amplitude], hd(a: left)[reference], hd[values], align(left + bottom, pad(bottom: 1pt, box(width: w, height: 8pt, { for t in (1e-3, 1e-2, 1e-1, 1.0, 10.0) { place(top + left, dx: lx(t, lo, hi) * w - 12pt, dy: 1pt, box(width: 24pt, align(center, text(5.4pt, fill: ink2, dec-name(t))))) } }))), table.hline(stroke: rule-line)),
    ..for (name, ref, n, mx, p99, md) in entries {
      (box(height: 5.2mm, align(left + horizon, text(small, name))), text(small, ref), text(small, int-s(n)),
       box(width: w, height: 5.2mm, {
         place(top + left, axis-grid(lo, hi, w, 5.2mm))
         place(top + left, dx: lx(1.0, lo, hi) * w, line(angle: 90deg, length: 5.2mm, stroke: (paint: red-text, thickness: 0.9pt, dash: (1.6pt, 1.2pt))))
         place(top + left, dy: 1.6mm, rect(width: lx(mx, lo, hi) * w, height: 2mm, fill: new-col.lighten(55%), stroke: none, radius: 0.5pt))
         if p99 != none { place(top + left, dx: lx(p99, lo, hi) * w - 0.4pt, dy: 1.1mm, rect(width: 0.9pt, height: 3mm, fill: new-col)) }
         if md != none { place(top + left, dx: lx(md, lo, hi) * w - 2.2pt, dy: 1.6mm + 1mm - 2.2pt, circle(radius: 2.2pt, fill: new-col)) }
         place(top + left, dx: lx(mx, lo, hi) * w + 3pt, dy: 1.3mm, text(tiny, fixed(mx, if mx < 0.1 { 3 } else { 2 })))
       }), table.hline(stroke: hair))
    })
}
#let page-honesty = {
  section[True error over reported error (two-loop QCD provisional)]
  lg([bar: largest ratio], [tick: 99 %], [dot: median], [dashed line: an estimate that is too small])
  v(1pt)
  honesty-bars
}
#pagebreak()
#page-memory
#v(9pt)
#page-digits
#v(9pt)
#page-honesty

// ===================================== 5 SPEED-UP CAUSES, REPRODUCIBILITY ==
#let stage-labels = (setup: "set-up, output", segments: "path and singularities", expansion: "expanding the equations", integration: "integrating them", matching: "matching, checks", projection: "form factors", transport: "transport", conversion: "conversion", selection: "source selection", rest: "rest")
#let sc = (setup: rgb("#8d99ae"), segments: rgb("#34466b"), expansion: rgb("#3f7cac"), integration: rgb("#17777f"), matching: rgb("#c9a94f"), projection: rgb("#a8327a"), transport: rgb("#17777f"), conversion: rgb("#b8c0c8"), selection: rgb("#34466b"), rest: rgb("#e0e3e8"), closed: navy)
#let old-parts(d) = ("segments", "expansion", "integration", "matching", "projection", "setup").map(k => (k, d.groups.at(k))).filter(p => p.at(1) > 0)
#let mean(xs) = xs.sum() / xs.len()
#let bulk-parts(g, sub, key) = { let e = Q.two_loop.at(g).at(sub).bulk.at(key); (mean(e.map(x => x.at(0))), mean(e.map(x => x.at(1)))) }
#let stage-row(label, who, col, total, parts) = (
  text(small, label), text(small, fill: col, who), align(right, text(small, weight: "semibold", t-disp(total))),
  box(height: 4.6mm, align(left + horizon, stage-bar(parts.map(p => (sc.at(p.at(0)), p.at(1))), 100mm, h: 9pt))),
)
#let stage-figure = {
  let ew = D.ew_stage_split.stages
  let on = bulk-parts("top2", "gg", "new_parts"); let oo = bulk-parts("top2", "gg", "old_parts")
  lg(..("segments", "expansion", "integration", "matching", "projection", "setup", "conversion", "rest").map(k => [#sw(sc.at(k))#h(2pt)#if k == "integration" [integrating, transporting] else if k == "segments" [path, source selection] else [#stage-labels.at(k)]]), [#sw(navy)#h(2pt)closed forms])
  v(2pt)
  table(columns: (48mm, 14mm, 17mm, 1fr), column-gutter: 2mm, row-gutter: 1.1mm, align: left + horizon,
    ..stage-row([W or Z, g g → H g], [old], old-col, D.old_profile.ew.median_wall_s, old-parts(D.old_profile.ew)),
    ..stage-row([W and Z, g g → H g], [pp_hj], new-col, D.ew_stage_split.mean_core_s, (("selection", ew.selection), ("transport", ew.transport), ("projection", ew.projection), ("conversion", ew.conversion), ("rest", D.ew_stage_split.unattributed))),
    table.hline(stroke: hair),
    ..stage-row([top, g g → H g], [old], old-col, D.old_profile.top.median_wall_s, old-parts(D.old_profile.top)),
    ..stage-row([top, g g → H g], [pp_hj], new-col, rows-of("one", "top").first().cells.all.new.median, (("closed", 1.0),)),
    table.hline(stroke: hair),
    ..stage-row([ytqcd + ytmt, g g → H g, off the nodes], [old], old-col, oo.at(0) + oo.at(1), (("transport", oo.at(0)), ("projection", oo.at(1)))),
    ..stage-row([ytqcd + ytmt, g g → H g, off the nodes], [pp_hj], new-col, on.at(0) + on.at(1), (("transport", on.at(0)), ("projection", on.at(1)))),
  )
}
#let factor-text = (
  closed_forms: [one loop: closed-form integrals instead of transported expansions],
  products: [top–bottom graphs: products of one-loop integrals, no transports of their own],
  kernel_qcd: [two-loop QCD: one compiled transport pass instead of Mathematica series],
  kernel_ew: [W and Z: one compiled transport pass instead of Mathematica series],
  precision: [double-double arithmetic first, MPFR only where needed],
  grid: [W and Z: full boundary grid instead of the small shipped one],
  threads_ew: [beyond page 1: 16 threads in one process (W and Z)],
  persistent: [beyond page 1: one process for all points, no kernel start per call],
)
#let gain-num(q) = if q >= 1e4 { let e = int(calc.floor(calc.log(q, base: 10))); [#fixed(q / calc.pow(10.0, e), 1)·10#super(typographic: false, size: 0.7em)[#e]] } else { sig2(q) }
#let factor-figure = {
  let fs = D.factors.filter(f => f.key in factor-text.keys()).sorted(key: f => -calc.sqrt(f.low * f.high))
  let w = 58mm; let lo = 1.0; let hi = 1e7
  table(columns: (1fr, 27mm, w), column-gutter: 2mm, align: (left + horizon, right + horizon, left + horizon),
    table.header(hd(a: left)[what changed], hd[faster by], align(left + bottom, pad(bottom: 1pt, box(width: w, height: 8pt, { for t in (1.0, 1e2, 1e4, 1e6) { place(top + left, dx: lx(t, lo, hi) * w - 12pt, dy: 1pt, box(width: 24pt, align(center, text(5.4pt, fill: ink2, dec-name(t))))) } }))), table.hline(stroke: rule-line)),
    ..for f in fs {
      let one = calc.abs(f.high - f.low) / f.high < 0.02
      (box(height: 5.2mm, align(left + horizon, text(small, factor-text.at(f.key)))), text(8pt, weight: "bold", fill: navy, if one [×#sig2(f.low)] else if f.high >= 1e4 [×#gain-num(f.low)–#gain-num(f.high)] else [×#sig2(f.low)–#sig2(f.high)]),
       box(width: w, height: 5.2mm, {
         place(top + left, axis-grid(lo, hi, w, 5.2mm))
         place(top + left, dy: 1.3mm, rect(width: calc.max(lx(f.low, lo, hi) * w, 0.8pt), height: 2.6mm, fill: old-col, stroke: none, radius: 0.5pt))
         if not one { place(top + left, dx: lx(f.low, lo, hi) * w, dy: 1.3mm, rect(width: (lx(f.high, lo, hi) - lx(f.low, lo, hi)) * w, height: 2.6mm, fill: old-col.lighten(55%), stroke: none, radius: 0.5pt)) }
       }), table.hline(stroke: hair))
    })
}
#let page-causes = {
  section[Where the speed-up comes from (two-loop QCD provisional)]
  stage-figure
  v(4pt)
  factor-figure
}
#let code-block(body) = block(width: 100%, fill: wash, inset: (x: 5pt, y: 4pt), radius: 2pt, above: 3pt, below: 3pt, text(font: "DejaVu Sans Mono", size: 6.3pt, body))
#let page-repro = {
  section[Reproducing these numbers]
  grid(columns: (1fr, 1fr), column-gutter: 6mm,
    {
      text(small, weight: "semibold")[Install and fetch] + text(small, fill: ink2)[ (a Symbolica licence is assumed: SYMBOLICA_LICENSE set)]
      code-block(raw(block: true, "cd crates/pp_hj_py && maturin develop --release\nexport PP_HJ_CACHE_DIR=/a/directory/with/4GB\npp_hj_cache qcd fetch            # QCD grid, 3.5 GB\n# electroweak grid: release grid-v1, see README\nexport PP_HJ_FULL_GRID=/path/to/full-grid"))
      text(small, weight: "semibold")[Measure]
      code-block(raw(block: true, "benchmarks/profile/run_all.sh    # --smoke: test run\n# one suite, a transport route by name:\npython3 benchmarks/profile/measure_amplitudes.py \\\n    --groups two --transport NAME --out two.json\npython3 benchmarks/profile/stability_qcd.py \\\n    --reference campaign2.jsonl --out qcd.json"))
    },
    {
      text(small, weight: "semibold")[One amplitude with the Python API]
      code-block(raw(block: true, "import pp_hj\ncalc = pp_hj.Calculator(threads=16)\ncalc.evaluate(s=[998001.0], t=[-282783.94857142857],\n    terms=[\"2Re((ytqcd+ytmt) top*)\"],\n    process=\"g g > h g\", detailed=True)\npp_hj.Calculator(pp_hj.Parameters.electroweak_reference()\n    ).ggh(\"ew_heft_virtual\")"))
      text(small, weight: "semibold")[Build this report]
      code-block(raw(block: true, "docs/benchmark/build.sh          # Typst 0.15, Noto Sans"))
      text(small, weight: "semibold")[Old code] + text(small, fill: ink2)[ (needs Mathematica 15 and the old plugins)]
      code-block(raw(block: true, "cd benchmarks; python3 old_code/setup_runtree.py\npython3 old_code/run_benchmark.py --points points/mc200.json \\\n    --mode persistent --channels Z,W --name mc200_per"))
    })
  note[#M.host.cpu, #M.host.logical logical CPUs, shared (load 190–250) · pp_hj #M.version · Mathematica 15.0.1 · points: #mono(size: 6pt)[benchmarks/points], old-code results: #mono(size: 6pt)[benchmarks/reference], sources of every number: #mono(size: 6pt)[docs/benchmark/SOURCES.md].]
}
#pagebreak()
#page-causes
#v(6pt)
#page-repro
