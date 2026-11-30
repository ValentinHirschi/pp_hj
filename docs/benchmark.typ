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
#let sub-name = (gg: [g g → H g], qqbar: [q q̄ → H g], qg: [q g → H q], quarks: [q q̄ → H g, q g → H q], ggh: [g g → H])
#let class-name = (node: [grid node], bulk: [between the nodes], edge: [collinear edge], outside: [outside the grid], threshold: [top threshold], mass: [other top mass])
#let region-name = (all: [all points], bulk: [bulk], soft: [soft threshold], collinear: [collinear])
#let gib-range(lo, hi) = [#sig2(gib(lo))–#sig2(gib(hi))#thin#text(0.82em)[GiB]]
#let pow(e) = super(typographic: false, size: 0.7em)[#str(e).replace("-", "−")]
#let heading-row(body, cols) = (table.cell(colspan: cols, inset: (top: 4pt, bottom: 2.4pt), text(7.6pt, weight: "bold", fill: navy, body)), table.hline(stroke: 0.6pt + navy.lighten(35%)))
// a log axis' tick labels: (value, label) pairs
#let axis-ticks(ticks, lo, hi, w) = box(width: w, height: 8pt, { for (t, l) in ticks { place(top + left, dx: lx(t, lo, hi) * w - 14pt, dy: 1pt, box(width: 28pt, align(center, text(5.2pt, fill: ink2, l)))) } })
#let axis-lines(ticks, lo, hi, w, h) = for (t, _) in ticks { place(top + left, dx: lx(t, lo, hi) * w, line(angle: 90deg, length: h, stroke: hair)) }
#let group-label = (top2: ([ytqcd + ytmt], [top]), bot2: ([ybqcd + ybmb], [bottom]), mix2: ([ytmb + ybmt], [top–bottom]))

// ============================================================ 1 SPEED-UP ==
#let r-lo = 1.0
#let r-hi = 1e7
#let cell-w = 40mm
#let cell-h = 18mm
#let ratio-text(q) = if q >= 1e4 { let e = int(calc.floor(calc.log(q, base: 10))); [#fixed(q / calc.pow(10.0, e), 1)·10#super(typographic: false, size: 0.62em, baseline: -0.45em)[#e]] } else { [#sig2(q)] }
#let big-x(q, size: 17pt) = text(size, weight: "bold", fill: navy)[×#ratio-text(q)]
#let speed-cell(c, w: cell-w, size: 19pt) = if c == none { none } else {
  box(width: w, height: cell-h, if c.ratio != none {
    place(top + left, dy: 3.6mm, big-x(c.ratio, size: size))
    place(top + right, dy: 3.8mm, text(6.4pt, fill: navy, align(right)[#t-disp(c.new.median)\ #text(fill: old-col)[#t-disp(c.old.median)]]))
    place(top + left, dy: 11.4mm, box(width: w, height: 3.6mm, {
      for t in decades(r-lo, r-hi) { place(top + left, dx: lx(t, r-lo, r-hi) * w, line(angle: 90deg, length: 3.6mm, stroke: hair)) }
      place(top + left, rect(width: calc.max(lx(calc.clamp(c.ratio, r-lo, r-hi), r-lo, r-hi) * w, 0.8pt), height: 3.4mm, fill: navy, stroke: none, radius: 0.6pt))
    }))
  })
}
#let ratio-ticks = ((1.0, [1]), (1e2, [10#pow(2)]), (1e4, [10#pow(4)]), (1e6, [10#pow(6)]))
#let speed-head(w, n) = align(left + bottom, { text(tiny, fill: ink2, n); v(-3.5pt); axis-ticks(ratio-ticks, r-lo, r-hi, w); v(-2pt) })
#let label-head(n) = align(left + bottom, pad(bottom: 1.5pt, text(tiny, fill: ink2, n)))
#let mem-head(n) = align(right + bottom, pad(bottom: 1.5pt, text(tiny, fill: ink2, n)))
#let mem-pair(a, b) = align(right + horizon, text(small)[#if a == none { none-mark } else { mem-disp(a) } \ #text(fill: old-col, if b == none { none-mark } else { b })])
#let block-title(body, extra: none) = block(above: 13pt, below: 5pt, width: 100%, grid(columns: (1fr, auto), align: (left + bottom, right + bottom), text(9.6pt, weight: "bold", fill: navy, body), text(tiny, fill: ink2, extra)))
#let speed-table(cols, head, ..cells) = table(columns: cols, column-gutter: 4mm, row-gutter: 0pt, align: left + horizon,
  table.header(..head, table.hline(stroke: rule-line)), ..cells)
#let label-w = 31mm
#let mem-w = 20mm
#let row-label(body, below: none) = box(height: cell-h, align(left + horizon, [#body#if below != none [\ #text(small, fill: ink2, below)]]))

#let page-speed = {
  title-block([*pp_hj* #text(weight: "light")[speed-up over the old code]], ([old code: Mathematica], [#M.host.cpu_short · #M.date]))
  v(0.5pt)
  lg([×N: time of the old code / time of pp_hj per phase-space point, one core each (16 threads: up to a further ×6, page 3)], [#text(fill: navy)[pp_hj] above, #text(fill: old-col)[old code] below; memory: peak, one process])
  // ---- one loop
  block-title([One loop, exact masses (bottom and quark old times provisional)])
  speed-table((label-w, cell-w, cell-w, cell-w, mem-w), (label-head[amplitude], ..("gg", "qqbar", "qg").map(s => speed-head(cell-w, sub-name.at(s))), mem-head[memory]),
    ..for a in ("top", "bottom") {
      let rs = rows-of("one", a)
      (row-label(mono(a, size: 8pt)),) + rs.map(r => speed-cell(r.cells.all)) + (mem-pair(rs.first().memory.one_point, if a == "top" { mem-disp(D.amplitudes.old_memory.top.median) } else { none }), table.hline(stroke: hair))
    })
  // ---- two-loop QCD
  let mem = V.qcd_memory
  block-title([Two loops, strong interaction QCD (provisional)], extra: [memory off the nodes: #text(fill: navy)[pp_hj ≤ #sig2(gib(mem.off_new_bytes))#thin#text(0.82em)[GiB]], #text(fill: old-col)[old code #gib-range(..mem.off_old_bytes)]])
  let qc = qclasses.slice(0, calc.min(4, qclasses.len()))
  let qw = if qc.len() > 3 { 29mm } else { cell-w }
  speed-table((label-w, ..qc.map(c => qw), mem-w), (label-head[amplitudes], ..qc.map(c => speed-head(qw, class-name.at(c))), mem-head[memory, node]),
    ..for g in ("top2", "bot2", "mix2") {
      let out = ()
      for r in rows-of("two", g) {
        out.push(row-label(mono(group-label.at(g).at(0), size: 7.4pt), below: sub-name.at(r.sub)))
        for c in qc { out.push(speed-cell(r.cells.at(c, default: none), w: qw, size: if qc.len() > 3 { 14pt } else { 19pt })) }
        out.push(mem-pair(r.memory.one_point, gib-range(..mem.node_old_bytes)))
        out.push(table.hline(stroke: hair))
      }
      out
    })
  // ---- mixed
  block-title([Two loops, mixed QCD–electroweak, g g → H g])
  let ew-w = 29mm
  let regions = ("all", "bulk", "soft", "collinear")
  speed-table((label-w, ..regions.map(_ => ew-w), mem-w), (label-head[amplitude], ..regions.map(c => speed-head(ew-w, region-name.at(c))), mem-head[memory]),
    ..for a in ("w", "z") {
      let r = rows-of("ew", a).first()
      (row-label(mono(a, size: 8pt)),) + regions.map(c => speed-cell(r.cells.at(c), w: ew-w, size: if c == "all" { 20pt } else { 14pt })) + (mem-pair(r.memory.one_point, mem-disp(D.amplitudes.old_memory.at(a).median)), table.hline(stroke: hair))
    })
  v(4pt)
  note[Grid node: stored boundary point. Between the nodes, collinear edge (|t| or |u| small): transported from the nearest node. Soft: √s close to m#sub[H]. Provisional: 16 points, pp_hj's prototype transport and the first old-code runs.]
}
#page-speed

// ==================================================== 2 NAMED AMPLITUDES ==
#let graph-of(name, kind) = {
  if name == "heft" { fg.heft(if kind == "gg" { "gg" } else { "qq" }) } else if name in ("top", "bottom") { fg.one(if kind == "gg" { "gg" } else { "qq" }, if name == "top" { fg.t-col } else { fg.b-col }, if name == "top" { [t] } else { [b] }) } else if name in ("ytqcd", "ybqcd") { let c = if name == "ytqcd" { (fg.t-col, [t]) } else { (fg.b-col, [b]) }; fg.two-qcd(if kind == "gg" { "gg" } else { "qq" }, c.at(0), c.at(1)) } else if name in ("ytmt", "ytmb", "ybmb", "ybmt") {
    let h = if name.starts-with("yt") { (fg.t-col, [t]) } else { (fg.b-col, [b]) }
    let e = if name.ends-with("mt") { (fg.t-col, [t]) } else { (fg.b-col, [b]) }
    fg.two-bubble(if kind == "gg" { "gg" } else { "qq" }, h.at(0), h.at(1), e.at(0), e.at(1))
  } else if name == "w" { fg.ew([W]) } else if name == "z" { fg.ew([Z]) }
}
#let ggh-graph = (heft_born: fg.ggh-born, heft_virtual: fg.ggh-virtual, ew_heft_born: fg.ggh-ew(), ew_heft_virtual: fg.ggh-ew(gluon-in: true))
#let coupling-name(c) = {
  let m = ("as^(3/2) / v": [α#sub[s]#super[3/2] / v], "yt as^(3/2)": [y#sub[t] α#sub[s]#super[3/2]], "yb as^(3/2)": [y#sub[b] α#sub[s]#super[3/2]], "yt as^(5/2)": [y#sub[t] α#sub[s]#super[5/2]], "yb as^(5/2)": [y#sub[b] α#sub[s]#super[5/2]], "gW^3 mW as^(3/2)": [g#sub[W]#super[3] m#sub[W] α#sub[s]#super[3/2]], "gZ^3 mZ as^(3/2)": [g#sub[Z]#super[3] m#sub[Z] α#sub[s]#super[3/2]], "as^2 / v^2": [α#sub[s]#super[2] / v#super[2]], "as^3 / v^2": [α#sub[s]#super[3] / v#super[2]], "gV^4 as^2": [g#sub[V]#super[4] α#sub[s]#super[2]], "gV^4 as^3": [g#sub[V]#super[4] α#sub[s]#super[3]])
  m.at(c)
}
#let product-name(p) = {
  let h(n) = [HEFT#sub[#n]]; let e(n) = [EW#sub[#n]]
  let m = ("|HEFT0|^2": [|#h(0)|#super[2]], "2 Re(HEFT1 HEFT0*)": [2 Re(#h(1) #h(0)\*)], "2 Re(EW2 HEFT0*)": [2 Re(#e(2) #h(0)\*)], "2 Re(EW3 HEFT0* + EW2 HEFT1*)": [2 Re(#e(3) #h(0)\* + #e(2) #h(1)\*)])
  m.at(p)
}
#let graph-scale = 116%
#let big(g) = scale(graph-scale, reflow: true, origin: top + left, g)
#let am-h = 14.2mm
#let gg-h = 13.4mm
#let centered(body, h: am-h) = box(height: h, align(left + horizon, body))
#let amp-row(a) = (
  centered(mono(a.name, size: 8.2pt)),
  centered(big(graph-of(a.name, "gg"))),
  centered(if "qqbar" in a.subprocesses { big(graph-of(a.name, "qq")) } else { none-mark }),
  centered(text(small, a.what)),
  centered(text(small)[#str(a.loops)]),
  centered(text(small, coupling-name(a.coupling))),
  centered(text(small)[#a.eps.replace("-", "−")]),
  table.hline(stroke: hair),
)
#let named-cols = (17mm, 36mm, 36mm, 1fr, 9mm, 22mm, 13mm)
#let swatch(f) = box(width: 14pt, height: 5pt, baseline: 0.5pt, fg.canvas(5, 1.8, f))
#let page-named = {
  section[Named amplitudes]
  lg([#swatch(fg.gluon(fg.seg((0.2, 0.9), (4.8, 0.9)), r: 0.45, pitch: 1.0)) gluon], [#swatch(fg.boson(fg.seg((0.2, 0.9), (4.8, 0.9)), r: 0.45, pitch: 1.5)) W, Z], [#swatch(fg.quark(fg.seg((0.2, 0.9), (4.8, 0.9)))) quark (grey: light, blue: top, red: bottom)], [#swatch(fg.higgs(fg.seg((0.2, 0.9), (4.8, 0.9)))) Higgs], [#box(width: 6pt, height: 6pt, baseline: 1pt, circle(radius: 2.6pt, fill: rgb("#f0c36a"), stroke: 0.7pt + ink)) effective vertex], [one representative graph per channel], [ε: powers of the dimensional regulator with a non-zero coefficient])
  v(1pt)
  table(columns: named-cols, column-gutter: 2mm, align: left + horizon,
    table.header(..([name], [g g → H g], [q q̄ → H g (q g → H q by crossing)], [what it is], [loops], [couplings], [ε]).map(h => hd(a: left, h)), table.hline(stroke: rule-line)),
    ..for (title, groups) in (([effective theory (HEFT: Higgs effective field theory), tree level], ("eff",)), ([one loop, exact masses], ("one",)), ([two loops, QCD], ("top2", "mix2", "bot2")), ([two loops, mixed QCD–electroweak], ("ew2",))) {
      let out = heading-row(title, 7)
      for a in cat.amplitudes.filter(a => a.group in groups) { out += amp-row(a) }
      out
    })
  v(0pt)
  table(columns: (28mm, 36mm, 56mm, 1fr, 22mm, 13mm), column-gutter: 2mm, align: left + horizon,
    ..heading-row([g g → H (squared and interference pieces)], 6),
    ..([name], [g g → H, highest loop order], [product], [], [couplings], [ε]).map(h => pad(top: 4pt, hd(a: left, h))),
    ..for p in cat.ggh {
      (centered(mono(p.name, size: 7pt), h: gg-h), centered(big(ggh-graph.at(p.name)), h: gg-h), centered(text(8pt, product-name(p.product)), h: gg-h), centered(text(small, fill: ink2, p.what), h: gg-h), centered(text(small, coupling-name(p.coupling)), h: gg-h), centered(text(small)[#p.eps], h: gg-h), table.hline(stroke: hair))
    })
  v(2pt)
  note[Sums: #cat.sums.map(s => [#mono(s.name, size: 6pt) = #s.is]).join([; ]). Terms: |A|#super[2], 2Re(A B\*), |A+B|#super[2], e.g. #mono(size: 6pt)[2Re((ytqcd+ytmt) top\*)]\; #mono(size: 6pt)[ew2] = |#mono(size: 6pt)[ew]|#super[2]. EW#sub[n], HEFT#sub[n]: n loops; g#sub[V]: g#sub[W] or g#sub[Z].]
}
#pagebreak()
#page-named

// ========================================================== 3 RUNNING TIME ==
#let time-w = 85mm
#let strip-h = 5.5mm
#let fast = (lo: 1e-7, hi: 3e2, ticks: ((1e-7, [0.1 µs]), (1e-6, [1 µs]), (1e-5, [10 µs]), (1e-4, [100 µs]), (1e-3, [1 ms]), (1e-2, [10 ms]), (1e-1, [100 ms]), (1.0, [1 s]), (1e1, [10 s]), (1e2, [100 s])))
#let slow = (lo: 1e-3, hi: 4e3, ticks: ((1e-3, [1 ms]), (1e-2, [10 ms]), (1e-1, [100 ms]), (1.0, [1 s]), (1e1, [10 s]), (1e2, [100 s]), (1e3, [1000 s])))
#let strip-cell(ax, o, n, t16) = box(width: time-w, height: strip-h, {
  place(top + left, box(width: time-w, height: strip-h, axis-lines(ax.ticks, ax.lo, ax.hi, time-w, strip-h)))
  if o != none { place(top + left, range-strip(o, ax.lo, ax.hi, time-w, strip-h, col: old-col, shape: "triangle")) }
  if n != none { place(top + left, range-strip(n, ax.lo, ax.hi, time-w, strip-h, col: new-col, shape: "disc")) }
  if t16 != none { place(top + left, dy: 4.4pt, point-mark(t16.median, ax.lo, ax.hi, time-w, strip-h, col: new-col, shape: "square")) }
})
#let mark-disc = box(width: 8pt, height: 5pt, baseline: 0pt, place(horizon, circle(radius: 2.2pt, fill: new-col, stroke: none)))
#let mark-square = box(width: 8pt, height: 5pt, baseline: 0pt, place(horizon, rect(width: 4pt, height: 4pt, fill: white, stroke: 0.9pt + new-col)))
#let mark-triangle(hollow: false) = box(width: 8pt, height: 5pt, baseline: 0pt, place(horizon, polygon(fill: if hollow { white } else { old-col }, stroke: if hollow { 0.8pt + old-col } else { none }, (0pt, 4.4pt), (2.6pt, 0pt), (5.2pt, 4.4pt))))
#let tcol(x) = align(right + horizon, text(small, if x == none { none-mark } else { t-disp(x.median) }))
#let time-table(ax, rows) = table(columns: (25mm, 30mm, 12.5mm, 12.5mm, 12.5mm, time-w), column-gutter: (1.2mm, 1.2mm, 1.2mm, 1.2mm, 5mm), align: (left + horizon, left + horizon, right + horizon, right + horizon, right + horizon, left + horizon),
  table.header([], [], hd[one core], hd[16 threads], hd[old code], align(left + bottom, pad(bottom: 1pt, axis-ticks(ax.ticks, ax.lo, ax.hi, time-w))), table.hline(stroke: rule-line)),
  ..for r in rows {
    if "title" in r { heading-row(r.title, 6) } else {
      (box(height: strip-h, align(left + horizon, r.name)), text(small, fill: ink2, r.label), tcol(r.n), tcol(r.t), tcol(r.o), strip-cell(ax, r.o, r.n, r.t), table.hline(stroke: hair, start: if r.last { 0 } else { 1 }))
    }
  })
#let sub-rows(name, items) = items.enumerate().map(((i, x)) => (name: if i == 0 { name } else { [] }, label: x.at(0), o: x.at(1), n: x.at(2), t: x.at(3), last: i == items.len() - 1))
#let fast-rows = {
  let out = ()
  for (title, group, names) in (([effective theory], "eff", ("heft",)), ([one loop (bottom and quark old times provisional)], "one", ("top", "bottom"))) {
    out.push((title: title))
    for a in names { out += sub-rows(mono(a, size: 6.8pt), rows-of(group, a).map(r => (sub-name.at(r.sub), r.cells.all.old, r.cells.all.new, r.t16))) }
  }
  out.push((title: [g g → H]))
  for r in rows-of("ggh") { out += sub-rows(mono(r.amplitude, size: 6.4pt), (([], none, r.cells.all.new, none),)) }
  out
}
#let slow-rows = {
  let out = ((title: [two loops, QCD (provisional)]),)
  for g in ("top2", "bot2", "mix2") {
    for r in rows-of("two", g) {
      let name = if r.sub == "gg" { [#mono(group-label.at(g).at(0), size: 6.4pt)] } else { text(6pt, fill: ink2, sub-name.quarks) }
      let items = qclasses.filter(c => c in r.cells).map(c => (class-name.at(c), r.cells.at(c).old, r.cells.at(c).new, if c == "node" { r.t16 } else { none }))
      out += sub-rows(name, items)
      if r.sub == "gg" { out.at(out.len() - items.len() + 1).name = text(6pt, fill: ink2, sub-name.gg) }
    }
  }
  out.push((title: [two loops, mixed QCD–electroweak, g g → H g]))
  for a in ("w", "z") {
    let r = rows-of("ew", a).first()
    out += sub-rows(mono(a, size: 6.8pt), ("all", "bulk", "soft", "collinear").map(c => (region-name.at(c), r.cells.at(c).old, r.cells.at(c).new, if c == "all" { r.t16 } else { none })))
  }
  out
}
#let page-time = {
  section[Running time per phase-space point]
  lg([#mark-disc pp_hj, one core], [#mark-square pp_hj, 16 threads: median of the batches (3 per subprocess), wall time per point], [#mark-triangle() old code, one kernel], [bar 25–75 %, line 5–95 % of the points, mark the median; up to 4 points: line from smallest to largest])
  v(1pt)
  time-table(fast, fast-rows)
  v(5pt)
  time-table(slow, slow-rows)
  v(2pt)
  note[16 threads: no gain for #mono(size: 6pt)[heft] (below 1 µs per point) and the one-loop quark channels; two-loop QCD timed at the nodes only.]
}
#pagebreak()
#page-time

// ============================================ 4 MEMORY, DIGITS, HONESTY ==
#let mib = 1048576.0
#let mem-w2 = 64mm
#let mem-lo = 30 * mib
#let mem-hi = 30 * 1024 * mib
#let mem-ticks = ((100 * mib, [100 MiB]), (1024 * mib, [1 GiB]), (10240 * mib, [10 GiB]))
#let mem-strip(r) = box(width: mem-w2, height: strip-h, {
  place(top + left, box(width: mem-w2, height: strip-h, axis-lines(mem-ticks, mem-lo, mem-hi, mem-w2, strip-h)))
  if r.range != none { place(top + left, range-line(r.range.at(0), r.range.at(1), mem-lo, mem-hi, mem-w2, strip-h, col: old-col)) }
  if r.kernel != none { place(top + left, point-mark(r.kernel, mem-lo, mem-hi, mem-w2, strip-h, col: old-col, shape: "triangle", hollow: true)) }
  if r.old != none { place(top + left, range-strip(r.old, mem-lo, mem-hi, mem-w2, strip-h, col: old-col, shape: "triangle")) }
  if r.one != none { place(top + left, dy: -2.6pt, point-mark(r.one, mem-lo, mem-hi, mem-w2, strip-h, col: new-col)) }
  if r.batch != none { place(top + left, dy: 2.6pt, point-mark(r.batch, mem-lo, mem-hi, mem-w2, strip-h, col: new-col, shape: "square")) }
})
#let memory-rows = {
  let out = ()
  let row(name, r, label: [], old: none, range: none, kernel: none) = (name: name, label: label, one: r.memory.one_point, batch: r.memory.batch, old: old, range: range, kernel: kernel)
  let mem = V.qcd_memory
  out.push(row(mono([heft], size: 6.8pt), rows-of("eff").first()))
  out.push(row(mono([top], size: 6.8pt), rows-of("one", "top").first(), old: D.amplitudes.old_memory.top))
  out.push(row(mono([bottom], size: 6.8pt), rows-of("one", "bottom").first()))
  for g in ("top2", "bot2", "mix2") {
    for r in rows-of("two", g) {
      out.push(row(if r.sub == "gg" { mono(group-label.at(g).at(0), size: 6.4pt) } else { [] }, r, label: [#sub-name.at(r.sub), node], range: mem.node_old_bytes))
    }
  }
  out.push((name: text(small)[all six], label: [between the nodes], one: none, batch: mem.off_new_bytes, bound: true, old: none, range: mem.off_old_bytes, kernel: none))
  let kernel = V.old_kernel_growth.median_mib * mib
  out.push(row(mono([w], size: 6.8pt), rows-of("ew", "w").first(), old: D.amplitudes.old_memory.w, kernel: kernel))
  out.push(row(mono([z], size: 6.8pt), rows-of("ew", "z").first(), old: D.amplitudes.old_memory.z, kernel: kernel))
  out
}
#let page-memory = {
  section[Peak memory (two-loop QCD provisional)]
  lg([#mark-disc pp_hj, one point], [#mark-square pp_hj, 16 threads, one batch (between the nodes: #V.qcd_memory.off_new_threads threads)], [#mark-triangle() old code, one process per point (line: range)], [#mark-triangle(hollow: true) old code, kernel kept for #V.old_kernel_growth.after_requests points])
  v(1pt)
  table(columns: (25mm, 39mm, 15mm, 15mm, 22mm, mem-w2), column-gutter: 1.2mm, align: (left + horizon, left + horizon, right + horizon, right + horizon, right + horizon, left + horizon),
    table.header([], [], hd[one point], hd[16 threads], hd[old code], align(left + bottom, pad(bottom: 1pt, axis-ticks(mem-ticks, mem-lo, mem-hi, mem-w2))), table.hline(stroke: rule-line)),
    ..for r in memory-rows {
      (box(height: strip-h, align(left + horizon, r.name)), text(small, fill: ink2, r.label), align(right + horizon, text(small, mem-disp(r.one))), align(right + horizon, text(small, if "bound" in r { [≤ #sig2(gib(r.batch))#thin#text(0.82em, fill: ink2)[GiB]] } else { mem-disp(r.batch) })),
       align(right + horizon, text(small, if r.old != none { [#mem-disp(r.old.median)#if r.kernel != none [, #mem-disp(r.kernel)]] } else if r.range != none { gib-range(..r.range) } else { none-mark })), mem-strip(r), table.hline(stroke: hair))
    })
}
#let digit-rows = {
  let out = ()
  let tol(t) = if t == none { none-mark } else if t < 1e-12 { [10#pow(-13)] } else { [2.5 · 10#pow(-6)] }
  let own(name, ref) = {
    let d = D.digits.at(name)
    let out = ()
    for (label, run) in d { out.push((name: if label == "tight" { [] } else { mono(name, size: 7pt) }, ref: if label == "tight" { [] } else { ref }, tolerance: tol(run.tolerance), points: run.n, n: run.n, classes: run.classes, worst: run.worst_digits)) }
    out
  }
  out += own("heft", [exact rational arithmetic])
  out += own("top", [old code])
  for name in ("bottom", "ytqcd", "ytmt", "ybqcd", "ybmb", "ytmb", "ybmt") {
    let d = Q.digits_by_amplitude.at(name)
    out.push((name: mono(name, size: 7pt), ref: [old code], tolerance: if name == "bottom" { none-mark } else { [10#pow(-16)] }, points: 16, n: d.n, classes: d.digit_classes, worst: d.worst_digits))
  }
  out += own("w", [old code]); out += own("z", [old code])
  out
}
#let page-digits = {
  section[Stable digits (two-loop QCD and bottom provisional)]
  lg([digits that agree with the reference, share of the values: #h(2pt)#digit-names.enumerate().map(((i, n)) => [#sw(digit-cols.at(i))#h(2pt)#n]).join(h(3.6pt))], [tolerance 2.5 · 10#pow(-6): the default], [value: one per point, or every form factor and power of ε (QCD)])
  v(1pt)
  table(columns: (20mm, 34mm, 16mm, 12mm, 15mm, 70mm, 1fr), column-gutter: 1.6mm, align: (left + horizon, left + horizon, right + horizon, right + horizon, right + horizon, left + horizon, right + horizon),
    table.header(hd(a: left)[amplitude], hd(a: left)[reference], hd[tolerance], hd[points], hd[values], hd(a: left)[digits], hd[worst], table.hline(stroke: rule-line)),
    ..for r in digit-rows {
      (box(height: 5.2mm, align(left + horizon, r.name)), text(small, r.ref), text(small, r.tolerance), text(small, int-s(r.points)), text(small, int-s(r.n)), digit-bar(r.classes, 70mm, hh: 6.4pt), text(small, if r.worst >= 15 { [≥ 15] } else { fixed(r.worst, 1) }), table.hline(stroke: hair))
    })
}
#let honesty-bars = {
  let above(name) = D.digits.at(name).default.ratio_above_rounding
  let entries = (
    ([#mono(size: 7pt)[w], #mono(size: 7pt)[z]], [20 to 24 digits], V.ew_calibration.evaluations, V.ew_calibration.ratio_max, V.ew_calibration.at("ratio_p99_1e-6"), V.ew_calibration.at("ratio_median_1e-6")),
    (mono(size: 7pt)[top], [512-bit arithmetic], V.top_loop_honesty.evaluations, V.top_loop_honesty.ratio_max, none, none),
    ..("w", "z", "top").map(n => (mono(size: 7pt)[#n], if n == "top" { [old code] } else { [old code, recorded points] }, above(n).n, above(n).max, none, above(n).median)),
    ([two-loop QCD transports], [316-bit transports], V.qcd_transports.transports, V.qcd_transports.ratio_max_188, none, none),
  )
  let w = 80mm
  let lo = 1e-3; let hi = 10.0
  table(columns: (38mm, 34mm, 12mm, w), column-gutter: 6mm, align: (left + horizon, left + horizon, right + horizon, left + horizon),
    table.header(hd(a: left)[quantity], hd(a: left)[reference], hd[values], align(left + bottom, pad(bottom: 1pt, axis-ticks((1e-3, 1e-2, 1e-1, 1.0, 10.0).map(t => (t, dec-name(t))), lo, hi, w))), table.hline(stroke: rule-line)),
    ..for (name, ref, n, mx, p99, md) in entries {
      (box(height: 5.0mm, align(left + horizon, text(small, name))), text(small, ref), text(small, int-s(n)),
       box(width: w, height: 5.0mm, {
         place(top + left, axis-grid(lo, hi, w, 5.0mm))
         place(top + left, dx: lx(1.0, lo, hi) * w, line(angle: 90deg, length: 5.0mm, stroke: (paint: red-text, thickness: 0.9pt, dash: (1.6pt, 1.2pt))))
         place(top + left, dy: 1.5mm, rect(width: lx(mx, lo, hi) * w, height: 2mm, fill: new-col.lighten(55%), stroke: none, radius: 0.5pt))
         if p99 != none { place(top + left, dx: lx(p99, lo, hi) * w - 0.4pt, dy: 1.0mm, rect(width: 0.9pt, height: 3mm, fill: new-col)) }
         if md != none { place(top + left, dx: lx(md, lo, hi) * w - 2.2pt, dy: 2.5mm - 2.2pt, circle(radius: 2.2pt, fill: new-col)) }
         place(top + left, dx: lx(mx, lo, hi) * w + 3pt, dy: 1.2mm, text(tiny, fixed(mx, if mx < 0.1 { 3 } else { 2 })))
       }), table.hline(stroke: hair))
    })
}
#let page-honesty = {
  section[True error over reported error (two-loop QCD provisional)]
  lg([bar: largest ratio], [tick: 99 %, dot: median (where recorded)], [dashed line: an estimate that is too small], [old code: values with a deviation above the rounding of its printed numbers (10#pow(-14))])
  v(1pt)
  honesty-bars
}
#pagebreak()
#page-memory
#v(10pt)
#page-digits
#v(10pt)
#page-honesty

// ===================================== 5 SPEED-UP CAUSES, REPRODUCIBILITY ==
#let sc = (segments: rgb("#34466b"), expansion: rgb("#3f7cac"), integration: rgb("#17777f"), transport: rgb("#17777f"), matching: rgb("#c9a94f"), projection: rgb("#a8327a"), other: rgb("#b8c0c8"), closed: rgb("#5aa02c"))
#let old-parts(d) = (("segments", d.groups.segments), ("expansion", d.groups.expansion), ("integration", d.groups.integration), ("matching", d.groups.matching), ("projection", d.groups.projection), ("other", d.groups.setup))
#let ew-parts = {
  let e = D.ew_stage_split.stages
  (("segments", e.selection), ("transport", e.transport), ("projection", e.projection), ("other", e.conversion + e.assembly + D.ew_stage_split.unattributed))
}
// mean share of transport and form factors over the points of the class
#let share(key) = { let e = Q.two_loop.top2.gg.bulk.at(key); let f = e.map(x => x.at(0) / (x.at(0) + x.at(1))); let m = f.sum() / f.len(); (("transport", m), ("projection", 1.0 - m)) }
#let medians(group, amp, cls, side, ..pos) = rows-of(group, amp).first().cells.at(cls).at(side).median
#let stage-row(label, who, col, total, parts) = (
  text(small, label), text(small, fill: col, who), align(right, text(small, weight: "semibold", total)),
  box(height: 6.2mm, align(left + horizon, stage-bar(parts.filter(p => p.at(1) > 0).map(p => (sc.at(p.at(0)), p.at(1))), 82mm, h: 13.5pt))),
)
#let stage-figure = {
  let names = (segments: [path, source selection], expansion: [expanding the equations], integration: [integrating, transporting], matching: [matching, checks], projection: [form factors], closed: [closed forms], other: [other])
  let pair(a, b) = [#t-disp(a), #t-disp(b)]
  lg(..("segments", "expansion", "integration", "matching", "projection", "closed", "other").map(k => [#sw(sc.at(k))#h(2pt)#names.at(k)]))
  v(2pt)
  let top-old = rows-of("one", "top").filter(r => r.sub == "gg").first().cells.all.old.median
  let top-new = rows-of("one", "top").filter(r => r.sub == "gg").first().cells.all.new.median
  let two = rows-of("two", "top2").filter(r => r.sub == "gg").first().cells.bulk
  table(columns: (60mm, 12mm, 27mm, 1fr), column-gutter: 2mm, row-gutter: 2.4mm, align: left + horizon,
    ..stage-row([#mono(size: 7pt)[w], #mono(size: 7pt)[z], g g → H g], [old], old-col, pair(rows-of("ew", "w").first().cells.all.old.median, rows-of("ew", "z").first().cells.all.old.median), old-parts(D.old_profile.ew)),
    ..stage-row([#mono(size: 7pt)[w], #mono(size: 7pt)[z], g g → H g], [pp_hj], new-col, pair(rows-of("ew", "w").first().cells.all.new.median, rows-of("ew", "z").first().cells.all.new.median), ew-parts),
    table.hline(stroke: hair),
    ..stage-row([#mono(size: 7pt)[top], g g → H g], [old], old-col, t-disp(top-old), old-parts(D.old_profile.top)),
    ..stage-row([#mono(size: 7pt)[top], g g → H g], [pp_hj], new-col, t-disp(top-new), (("closed", 1.0),)),
    table.hline(stroke: hair),
    ..stage-row([#mono(size: 7pt)[ytqcd + ytmt], g g → H g, between the nodes], [old], old-col, t-disp(two.old.median), share("old_parts")),
    ..stage-row([#mono(size: 7pt)[ytqcd + ytmt], g g → H g, between the nodes], [pp_hj], new-col, t-disp(two.new.median), share("new_parts")),
  )
  v(1pt)
  note[Times: medians of page 3 (first #mono(size: 6pt)[w], then #mono(size: 6pt)[z]). Shares: profiling runs of a subset of the points.]
}
#let factor-text = (
  closed_forms: [one loop: closed-form integrals instead of transported expansions],
  products: [top–bottom graphs: products of one-loop integrals, no transports of their own],
  kernel_qcd: [two-loop QCD: one compiled transport pass instead of Mathematica series],
  kernel_ew: [#mono(size: 7pt)[w], #mono(size: 7pt)[z]: one compiled transport pass instead of Mathematica series],
  precision: [inside that pass: double-double arithmetic first, MPFR only where needed],
  grid: [#mono(size: 7pt)[w], #mono(size: 7pt)[z]: full boundary grid instead of the small shipped one],
  threads_ew: [16 threads, one process (#mono(size: 7pt)[w] + #mono(size: 7pt)[z]\; #mono(size: 7pt)[w] ×#sig2(D.factors.find(f => f.key == "threads_w").low), #mono(size: 7pt)[z] ×#sig2(D.factors.find(f => f.key == "threads_z").low))],
  persistent: [old code in one process per call (kernel start each time)],
)
#let gain-num(q) = if q >= 1e4 { let e = int(calc.floor(calc.log(q, base: 10))); [#fixed(q / calc.pow(10.0, e), 1)·10#pow(e)] } else { sig2(q) }
#let factor-row(f) = {
  let w = 58mm; let lo = 1.0; let hi = 1e7
  let one = calc.abs(f.high - f.low) / f.high < 0.02
  (box(height: 6.4mm, align(left + horizon, text(small, factor-text.at(f.key)))), text(8pt, weight: "bold", fill: navy, if one [×#sig2(f.low)] else [×#gain-num(f.low)–#gain-num(f.high)]),
   box(width: w, height: 6.4mm, {
     place(top + left, axis-grid(lo, hi, w, 6.4mm))
     place(top + left, dy: 1.9mm, rect(width: calc.max(lx(f.low, lo, hi) * w, 0.8pt), height: 2.6mm, fill: navy, stroke: none, radius: 0.5pt))
     if not one { place(top + left, dx: lx(f.low, lo, hi) * w, dy: 1.9mm, rect(width: (lx(f.high, lo, hi) - lx(f.low, lo, hi)) * w, height: 2.6mm, fill: navy.lighten(55%), stroke: none, radius: 0.5pt)) }
   }), table.hline(stroke: hair))
}
#let factor-figure = {
  let w = 58mm
  let by-key = D.factors.map(f => (f.key, f)).to-dict()
  let ranked(keys) = keys.filter(k => k in by-key).map(k => by-key.at(k)).sorted(key: f => -calc.sqrt(f.low * f.high))
  let drives = ranked(("closed_forms", "products", "kernel_qcd", "kernel_ew", "grid"))
  // the sub-factor of the compiled pass follows the row it belongs to
  let pos = drives.position(f => f.key == "kernel_ew")
  drives = drives.slice(0, pos + 1) + (by-key.precision,) + drives.slice(pos + 1)
  table(columns: (1fr, 27mm, w), column-gutter: 2mm, align: (left + horizon, right + horizon, left + horizon),
    table.header(hd(a: left)[what changed], hd[faster by], align(left + bottom, pad(bottom: 1pt, axis-ticks(ratio-ticks, 1.0, 1e7, w))), table.hline(stroke: rule-line)),
    ..heading-row([behind page 1 #h(3pt) #text(tiny, weight: "regular", fill: ink2)[dark: low end, light: high end of the range]], 3),
    ..for f in drives { factor-row(f) },
    ..heading-row([beyond page 1], 3),
    ..for f in ranked(("threads_ew", "persistent")) { factor-row(f) })
  v(1pt)
  note[Double-double: about 32 digits from two 64-bit floats. MPFR: arbitrary-precision numbers.]
}
#let page-causes = {
  section[Where the speed-up comes from (two-loop QCD provisional)]
  stage-figure
  v(10pt)
  factor-figure
}
#let code-block(body) = block(width: 100%, fill: wash, inset: (x: 5pt, y: 4pt), radius: 2pt, above: 3pt, below: 3pt, text(font: "DejaVu Sans Mono", size: 7.4pt, body))
#let code-title(body, extra: none) = text(small, weight: "semibold", body) + if extra != none { text(small, fill: ink2, [ #extra]) }
#let page-repro = {
  section[Reproducing these numbers]
  grid(columns: (1fr, 1fr), column-gutter: 6mm,
    {
      code-title([Install and fetch], extra: [(Symbolica licence assumed: SYMBOLICA_LICENSE set)])
      code-block(raw(block: true, "python3 -m venv .venv && source .venv/bin/activate\npip install maturin numpy\ncargo build --release -p pp_hj --bin pp_hj_cache\n(cd crates/pp_hj_py && maturin develop --release)\nexport PP_HJ_CACHE_DIR=/a/directory/with/4GB\ntarget/release/pp_hj_cache qcd fetch   # QCD grid, 3.5 GB\n# electroweak grid: release grid-v1, see README\nexport PP_HJ_FULL_GRID=/path/to/full-grid"))
      code-title([Measure and build this report])
      code-block(raw(block: true, "benchmarks/profile/run_all.sh  # --smoke: quick test\ndocs/benchmark/build.sh        # Typst 0.15, Noto Sans"))
      note[Old-code and provisional numbers: committed #mono(size: 6pt)[benchmarks/reference], #mono(size: 6pt)[docs/benchmark/data/qcd_provisional.json].]
    },
    {
      code-title([One amplitude with the Python API])
      code-block(raw(block: true, "import pp_hj\ncalc = pp_hj.Calculator(threads=16)\ncalc.evaluate(s=[998001.0], t=[-282783.94857142857],\n    terms=[\"2Re((ytqcd+ytmt) top*)\"],\n    process=\"g g > h g\", detailed=True)\npp_hj.Calculator(pp_hj.Parameters.electroweak_reference()\n    ).ggh(\"ew_heft_virtual\")"))
      code-title([Old code], extra: [(Mathematica 15, old plugins; W, Z and top only)])
      code-block(raw(block: true, "export WOLFRAM_KERNEL=/path/to/WolframKernel\nexport PP_HJ_OLD_CODE_DRIVERS=/path/to/drivers\n(cd benchmarks && python3 old_code/setup_runtree.py \\\n    --old-root /path/to/plugin --grid /path/to/old-grid)\n(cd benchmarks && python3 old_code/run_benchmark.py \\\n    --points points/mc200.json --mode persistent \\\n    --channels Z,W --name mc200_per)"))
    })
  note[2× AMD EPYC 9754 (256 cores, 384 CPUs online, shared, load 190–280) · pp_hj #M.version, commit 8c373a8 · Mathematica 15.0.1 · points: #mono(size: 6pt)[benchmarks/points], sources of every number: #mono(size: 6pt)[docs/benchmark/SOURCES.md].]
}
#pagebreak()
#page-causes
#v(22pt)
#page-repro
