// pp_hj benchmark report. Data: benchmark/data/report.json (written by benchmarks/profile/reduce.py), qcd.json
// (benchmarks/profile/qcd_reference.py), validation.json, meta.json. Build: docs/benchmark/build.sh
#import "benchmark/lib/base.typ": *
#import "benchmark/lib/graphics.typ": *
#import "benchmark/lib/layout.typ": *
#import "benchmark/lib/graphs.typ" as fg

#let D = json("benchmark/data/report.json")
#let V = json("benchmark/data/validation.json")
#let M = json("benchmark/data/meta.json")
#let Q = D.qcd
#let rows = D.amplitudes.rows
#let rows-of(group, ..names) = rows.filter(r => r.group == group and (names.pos().len() == 0 or r.amplitude in names.pos()))
#let two(g) = rows.find(r => r.group == "two" and r.amplitude == g and r.sub == "all")
#let cat = D.catalog

#set document(title: "pp_hj benchmark", author: "Valentin Hirschi")
#set page(paper: "a4", margin: (x: 11mm, top: 14mm, bottom: 12mm),
  header: context {
    if counter(page).get().first() > 1 {
      set text(tiny, fill: ink2)
      grid(columns: (1fr, auto), [*pp_hj* against the old Mathematica code · #M.host.cpu_short], [#M.date])
      v(-5pt); line(length: 100%, stroke: hair)
    }
  },
  footer: context { set text(tiny, fill: ink2); align(center, counter(page).display("1 / 1", both: true)) })
#set text(font: sans, size: body-size, fill: ink, lang: "en", number-type: "lining", number-width: "tabular")
#set par(justify: false, leading: 0.5em)
#set table(stroke: none, inset: 0pt)

#let mono(body, size: 7.2pt) = text(font: "DejaVu Sans Mono", size: size, weight: "bold", fill: navy, body)
#let sub-name = (gg: [g g → H g], qqbar: [q q̄ → H g], qg: [q g → H q], quarks: [q q̄ → H g, q g → H q], ggh: [g g → H], all: [all subprocesses])
#let class-name = (node: [grid node], near: [near a node], bulk: [between the nodes], edge: [collinear edge], threshold: [top threshold], below: [below the grid], beyond: [beyond the grid], mass: [other top mass])
#let region-name = (all: [all points], bulk: [bulk], soft: [soft], collinear: [collinear])
#let pow(e) = super(typographic: false, size: 0.7em)[#str(e).replace("-", "−")]
#let heading-row(body, cols) = (table.cell(colspan: cols, inset: (top: 4pt, bottom: 2.4pt), text(7.6pt, weight: "bold", fill: navy, body)), table.hline(stroke: 0.6pt + navy.lighten(35%)))
// a log axis' tick labels: (value, label) pairs
#let axis-ticks(ticks, lo, hi, w) = box(width: w, height: 8pt, { for (t, l) in ticks { place(top + left, dx: lx(t, lo, hi) * w - 14pt, dy: 1pt, box(width: 28pt, align(center, text(5.2pt, fill: ink2, l)))) } })
#let axis-lines(ticks, lo, hi, w, h) = for (t, _) in ticks { place(top + left, dx: lx(t, lo, hi) * w, line(angle: 90deg, length: h, stroke: hair)) }
#let group-label = (top2: ([ytqcd + ytmt], [Higgs on a top loop]), bot2: ([ybqcd + ybmb], [Higgs on a bottom loop]), mix2: ([ytmb + ybmt], [Higgs on one quark, other quark in a loop]))
// classes where pp_hj did not serve every point when measured (cells that need paths through complex kinematics)
#let partial(c) = ("top2", "bot2", "mix2").any(g => two(g).cells.at(c, default: (refused: ())).refused.len() > 0)
#let dagger = super(typographic: false, size: 0.8em)[†]
#let timeout-text = [old code did not finish in 4 h]

// ============================================================ 1 SPEED-UP ==
#let r-lo = 1.0
#let r-hi = 2e4
#let ratio-text(q) = if q >= 1e4 { let e = int(calc.floor(calc.log(q, base: 10))); [#fixed(q / calc.pow(10.0, e), 1)·10#super(typographic: false, size: 0.62em, baseline: -0.45em)[#e]] } else { [#sig2(q)] }
#let big-x(q, size: 17pt) = text(size, weight: "bold", fill: navy)[×#ratio-text(q)]
#let ratio-ticks = ((1.0, [1]), (1e1, [10]), (1e2, [10#pow(2)]), (1e3, [10#pow(3)]), (1e4, [10#pow(4)]))
#let log-bar(q, w, h: 3.6mm) = box(width: w, height: h, {
  for t in decades(r-lo, r-hi) { place(top + left, dx: lx(t, r-lo, r-hi) * w, line(angle: 90deg, length: h, stroke: hair)) }
  place(top + left, rect(width: calc.max(lx(calc.clamp(q, r-lo, r-hi), r-lo, r-hi) * w, 0.8pt), height: h - 0.2mm, fill: navy, stroke: none, radius: 0.6pt))
})
#let times-pair(c, size: 6.6pt) = text(size)[#text(fill: navy, t-disp(c.new.median)) #h(1pt) #text(fill: old-col, t-disp(c.old.median))]
// a headline cell: large ratio, both medians, a log bar
#let head-cell(c, w, h, size: 28pt) = box(width: w, height: h, {
  place(top + left, dy: 1.2mm, big-x(c.ratio, size: size))
  place(top + right, dy: 2.2mm, align(right, text(7pt)[#text(fill: navy, t-disp(c.new.median))\ #text(fill: old-col, t-disp(c.old.median))]))
  place(bottom + left, dy: -1.6mm, log-bar(c.ratio, w, h: 4.2mm))
})
// a small cell: ratio, both medians, a log bar; the old code's time-outs as text
#let small-cell(c, w, h, cls: none, size: 14pt) = box(width: w, height: h, {
  if c == none { place(horizon + left, none-mark) } else if c.ratio == none and c.old_timeouts > 0 {
    place(top + left, dy: 1.6mm, box(width: w, text(6.3pt, fill: old-col, weight: "semibold", timeout-text)))
    place(bottom + left, dy: -1.6mm, text(6.6pt)[pp_hj #text(fill: navy, t-disp(c.new.median))])
  } else {
    place(top + left, dy: 1.4mm, big-x(c.ratio, size: size))
    place(top + left, dy: 8.2mm, times-pair(c))
    place(bottom + left, dy: -1.6mm, log-bar(c.ratio, w, h: 3mm))
  }
})
#let col-head(n, below: none, ticks: false, w: 10mm, mark: false) = align(left + bottom, pad(bottom: 2.5pt, {
  set par(leading: 0.35em)
  text(6.4pt, weight: "semibold", fill: ink)[#n#if mark { dagger }]
  if below != none { linebreak(); text(5.6pt, fill: ink2, below) }
  if ticks { v(1pt, weak: true); axis-ticks(ratio-ticks, r-lo, r-hi, w) }
}))
#let row-label(name, below, h) = box(height: h, align(left + horizon, [#name\ #text(6.2pt, fill: ink2, below)]))
#let block-title(body, extra: none) = block(above: 11pt, below: 5pt, width: 100%, grid(columns: (1fr, auto), align: (left + bottom, right + bottom), text(10pt, weight: "bold", fill: navy, body), text(tiny, fill: ink2, extra)))

// every point class: one mark per two-loop amplitude on a log axis
#let amp-mark(g, r: 2.3pt) = if g == "top2" { circle(radius: r, fill: navy, stroke: none) } else if g == "bot2" { circle(radius: r, fill: white, stroke: 0.9pt + navy) } else { polygon(fill: navy, stroke: none, (r, 0pt), (2 * r, r), (r, 2 * r), (0pt, r)) }
#let amp-key(g) = box(width: 6pt, height: 5pt, baseline: 0pt, place(horizon + left, dy: -0.8pt, amp-mark(g)))
#let dot-chart = {
  let w = 92mm; let lo = 10.0; let hi = 1e4; let rh = 4.3mm
  let ticks = ((10.0, [×10]), (1e2, [×10#pow(2)]), (1e3, [×10#pow(3)]), (1e4, [×10#pow(4)]))
  let groups = ("top2", "bot2", "mix2")
  table(columns: (28mm, w, 1fr), column-gutter: (2.5mm, 5mm), align: (left + horizon, left + horizon, left + horizon),
    table.header(align(left + bottom, pad(bottom: 2.5pt, text(6.4pt, weight: "semibold")[every point class])), align(left + bottom, pad(bottom: 2.5pt, axis-ticks(ticks, lo, hi, w))),
      align(left + bottom, pad(bottom: 2.5pt, text(6pt, fill: ink2, groups.map(g => [#amp-key(g)#h(1.5pt)#text(font: "DejaVu Sans Mono", size: 5.8pt, weight: "bold", fill: navy, group-label.at(g).at(0))]).join(h(5pt))))), table.hline(stroke: rule-line)),
    ..for c in ("node", "near", "bulk", "edge", "threshold", "below", "mass", "beyond") {
      let cells = groups.map(g => two(g).cells.at(c, default: none))
      let done = cells.all(x => x != none and x.ratio != none)
      (box(height: rh, align(left + horizon, text(6.6pt)[#class-name.at(c)#if partial(c) { dagger }])),
       box(width: w, height: rh, {
         for (t, _) in ticks { place(top + left, dx: lx(t, lo, hi) * w, line(angle: 90deg, length: rh, stroke: hair)) }
         if done { for (g, x) in groups.zip(cells) { place(top + left, dx: lx(calc.clamp(x.ratio, lo, hi), lo, hi) * w - 2.3pt, dy: rh / 2 - 2.3pt, amp-mark(g)) } } else { place(horizon + left, dx: 2pt, text(6.2pt, fill: old-col, weight: "semibold", timeout-text)) }
       }),
       text(6.6pt, if done { cells.map(x => [×#ratio-text(x.ratio)]).join(h(1fr)) } else { [pp_hj #cells.map(x => t-disp(x.new.median)).join[ · ]] }),
       table.hline(stroke: hair))
    })
}

#let page-speed = {
  title-block([*pp_hj* #text(weight: "light")[speed-up over the old code]], ([old code: Mathematica plug-ins], [#M.host.cpu_short · #M.date]))
  v(0.5pt)
  lg([×N: ratio of the medians, old code / pp_hj, per phase-space point, one core each (two-loop QCD: CPU seconds; #mono(size: 6pt)[w], #mono(size: 6pt)[z]: wall seconds)], [#text(fill: navy)[pp_hj] · #text(fill: old-col)[old code]], [bar: ×N on a log scale, 1 to 2·10#pow(4)])
  // ---- two-loop QCD
  let label-w = 28mm
  let hw = 41mm
  let sw = 20mm
  let ch = 21mm
  let others = ("node", "near", "edge", "below", "beyond")
  let counts = Q.old_points
  let old-n(c) = if c == "below" { [old code: #counts.finished.below of #(counts.finished.below + counts.timeouts.below) done] } else { none }
  let mem-new = calc.max(..("top2", "bot2", "mix2").map(g => two(g).memory.one_point))
  let mem-new16 = calc.max(..("top2", "bot2", "mix2").map(g => two(g).memory.batch))
  let mem-old = Q.old_memory_bytes.values()
  block-title([Two loops, QCD], extra: [memory: #text(fill: navy)[pp_hj ≤ #mem-disp(mem-new) per point (#mem-disp(mem-new16) on 16 threads)], #text(fill: old-col)[old code #sig2(gib(calc.min(..mem-old.map(m => m.at(0)))))–#sig2(gib(calc.max(..mem-old.map(m => m.at(1)))))#thin#text(0.82em)[GiB] per whole point]])
  table(columns: (label-w, hw, ..others.map(_ => sw)), column-gutter: (2.5mm, 3.5mm, 2mm, 2mm, 2mm, 2mm), align: left + horizon,
    table.header(col-head([two-loop amplitude], below: [all three subprocesses]), col-head(class-name.bulk, ticks: true, w: hw), ..others.map(c => col-head(class-name.at(c), below: old-n(c), mark: partial(c))), table.hline(stroke: rule-line)),
    ..for g in ("top2", "bot2", "mix2") {
      let r = two(g)
      (row-label(mono(group-label.at(g).at(0), size: 8.6pt), group-label.at(g).at(1), ch), head-cell(r.cells.bulk, hw, ch), ..others.map(c => small-cell(r.cells.at(c, default: none), sw, ch, cls: c)), table.hline(stroke: hair))
    })
  // ---- every point class
  v(2mm)
  dot-chart
  // ---- a whole point, same points
  let pt = Q.point_time.all
  v(2.5mm)
  block(width: 100%, fill: wash, inset: (x: 3mm, y: 2.2mm), radius: 2pt, grid(columns: (label-w - 3mm, auto, 1fr), column-gutter: 3mm, align: left + horizon,
    text(7.4pt, weight: "semibold", fill: navy)[a whole point],
    big-x(pt.ratio_median, size: 19pt),
    text(6.8pt)[all eight QCD pieces (one- and two-loop), every subprocess and orientation, three scales, at the same #pt.points points: medians #text(fill: navy)[#fixed(pt.pp_hj_cpu_s, 1)#thin#text(0.82em, fill: ink2)[s]] · #text(fill: old-col)[#sig(pt.old_cpu_s, n: 3)#thin#text(0.82em, fill: ink2)[s]] (CPU); ×#sig2(pt.ratio_median) is the median of the per-point ratios (#box[×#sig2(pt.ratio_min)–#sig2(pt.ratio_max)]).\ Where the #timeout-text (15 points): pp_hj #sig2(Q.point_time.timeouts.beyond.pp_hj_cpu_s_median)#thin#text(0.82em, fill: ink2)[s] at 30–60 TeV, #sig2(Q.point_time.timeouts.below.pp_hj_cpu_s_median)#thin#text(0.82em, fill: ink2)[s] at 125–126 GeV.]))
  // ---- mixed
  block-title([Two loops, mixed QCD–electroweak, g g → H g], extra: [memory: #text(fill: navy)[pp_hj #mem-disp(rows-of("ew", "w").first().memory.one_point)], #text(fill: old-col)[old code #mem-disp(D.amplitudes.old_memory.w.median)]])
  let ew-others = ("bulk", "soft", "collinear")
  let ew-w = 30mm
  table(columns: (label-w, hw, ..ew-others.map(_ => ew-w)), column-gutter: (2.5mm, 3.5mm, 4mm, 4mm), align: left + horizon,
    table.header(col-head([amplitude], below: [W or Z, light quarks]), col-head(region-name.all, ticks: true, w: hw), ..ew-others.map(c => col-head(region-name.at(c))), table.hline(stroke: rule-line)),
    ..for a in ("w", "z") {
      let r = rows-of("ew", a).first()
      (row-label(mono(a, size: 9pt), [#if a == "w" [W] else [Z] boson], 19mm), head-cell(r.cells.all, hw, 19mm, size: 26pt), ..ew-others.map(c => small-cell(r.cells.at(c), ew-w, 19mm)), table.hline(stroke: hair))
    })
  v(3pt)
  note[*Points.* Grid node: a stored boundary point. Near: next to a node. Between the nodes: inside the grid. Collinear edge: |t| or |u| below 0.5 % of s − m#sub[H]#super[2], beyond the grid's angles. Below the grid: 125 < √s < 129 GeV. Beyond the grid: 30–60 TeV. Soft: √s close to m#sub[H].]
  linebreak()
  note[*Two-loop QCD.* CPU seconds. pp_hj: 8 points per class (4 nodes), each in all three subprocesses. Old code: the points of its validation campaign (node 1, near 2, between 14, collinear edge 9, threshold 10, other top mass 10, below the grid 3 of 9, beyond the grid 0 of 9); per amplitude, its transports for that amplitude plus its form-factor evaluation, from its own stage times.]
  linebreak()
  let held(g, c) = two(g).cells.at(c).refused.len()
  note[#dagger Medians over the points pp_hj served when measured; the points that need paths through complex kinematics are not in them (bottom loop: #held("bot2", "edge") of 8 collinear-edge and #held("bot2", "below") of 8 below-grid points; top loop: #held("top2", "below") of 8 below-grid points). pp_hj serves them now (page 4).]
  linebreak()
  note[*Not compared:* one loop (closed forms in pp_hj, numerical transport in the old code).]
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
#let strip-h = 4.7mm
#let fast = (lo: 1e-7, hi: 1.6e-5, ticks: ((1e-7, [0.1 µs]), (1e-6, [1 µs]), (1e-5, [10 µs])))
#let slow = (lo: 1e-2, hi: 3e4, ticks: ((1e-2, [10 ms]), (1e-1, [100 ms]), (1.0, [1 s]), (1e1, [10 s]), (1e2, [100 s]), (1e3, [1000 s]), (14400.0, [4 h])))
#let four-hours = 14400.0
#let strip-cell(ax, o, n, t16, timeout: false) = box(width: time-w, height: strip-h, {
  place(top + left, box(width: time-w, height: strip-h, axis-lines(ax.ticks, ax.lo, ax.hi, time-w, strip-h)))
  if o != none { place(top + left, range-strip(o, ax.lo, ax.hi, time-w, strip-h, col: old-col, shape: "triangle")) }
  if timeout { place(top + left, point-mark(four-hours, ax.lo, ax.hi, time-w, strip-h, col: old-col, shape: "triangle", hollow: true)); place(top + left, dx: lx(four-hours, ax.lo, ax.hi) * time-w + 3.5pt, dy: 0.6pt, text(6pt, fill: old-col)[→]) }
  if n != none { place(top + left, range-strip(n, ax.lo, ax.hi, time-w, strip-h, col: new-col, shape: "disc")) }
  if t16 != none { place(top + left, dy: 2.8pt, point-mark(t16.median, ax.lo, ax.hi, time-w, strip-h, col: new-col, shape: "square")) }
})
#let mark-disc = box(width: 8pt, height: 5pt, baseline: 0pt, place(horizon, circle(radius: 2.2pt, fill: new-col, stroke: none)))
#let mark-square = box(width: 8pt, height: 5pt, baseline: 0pt, place(horizon, rect(width: 4pt, height: 4pt, fill: white, stroke: 0.9pt + new-col)))
#let mark-triangle(hollow: false) = box(width: 8pt, height: 5pt, baseline: 0pt, place(horizon, polygon(fill: if hollow { white } else { old-col }, stroke: if hollow { 0.8pt + old-col } else { none }, (0pt, 4.4pt), (2.6pt, 0pt), (5.2pt, 4.4pt))))
#let tcol(x, timeout: false) = align(right + horizon, text(small, if timeout and x == none { text(fill: old-col)[> 4#thin#text(0.82em)[h]] } else if x == none { none-mark } else { t-disp(x.median) }))
#let time-table(ax, rows) = table(columns: (25mm, 30mm, 12.5mm, 12.5mm, 12.5mm, time-w), column-gutter: (1.2mm, 1.2mm, 1.2mm, 1.2mm, 5mm), align: (left + horizon, left + horizon, right + horizon, right + horizon, right + horizon, left + horizon),
  table.header([], [], hd[one core], hd[16 threads], hd[old code], align(left + bottom, pad(bottom: 1pt, axis-ticks(ax.ticks, ax.lo, ax.hi, time-w))), table.hline(stroke: rule-line)),
  ..for r in rows {
    if "title" in r { heading-row(r.title, 6) } else {
      let to = r.at("timeout", default: false)
      (box(height: strip-h, align(left + horizon, r.name)), text(small, fill: ink2)[#r.label#if r.at("partial", default: false) { dagger }], tcol(r.n), tcol(r.t), tcol(r.o, timeout: to), strip-cell(ax, r.o, r.n, r.t, timeout: to), table.hline(stroke: hair, start: if r.last { 0 } else { 1 }))
    }
  })
#let sub-rows(name, items) = items.enumerate().map(((i, x)) => (name: if i == 0 { name } else { [] }, label: x.at(0), o: x.at(1), n: x.at(2), t: x.at(3), timeout: x.at(4, default: false), partial: x.at(5, default: false), last: i == items.len() - 1))
#let qcd-classes = ("node", "near", "bulk", "edge", "threshold", "below", "beyond", "mass")
#let fast-rows = {
  let out = ()
  out.push((title: [effective theory]))
  out += sub-rows(mono([heft], size: 6.8pt), rows-of("eff").map(r => (sub-name.at(r.sub), r.cells.all.old, r.cells.all.new, r.t16)))
  out.push((title: [g g → H]))
  for r in rows-of("ggh") { out += sub-rows(mono(r.amplitude, size: 6.4pt), (([], none, r.cells.all.new, none),)) }
  out
}
#let slow-rows = {
  let out = ((title: [two loops, QCD (all three subprocesses)]),)
  for g in ("top2", "bot2", "mix2") {
    let r = two(g)
    let items = qcd-classes.filter(c => c in r.cells).map(c => { let x = r.cells.at(c); (class-name.at(c), x.old, x.new, x.t16, x.old == none and x.old_timeouts > 0, partial(c)) })
    out += sub-rows(mono(group-label.at(g).at(0), size: 6.4pt), items)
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
  lg([#mark-disc pp_hj, one core], [#mark-square pp_hj, 16 threads: wall time of a batch over its number of points (a slow point can dominate, e.g. top threshold)], [#mark-triangle() old code, one kernel], [two-loop QCD: CPU seconds (both codes); the rest: wall seconds], [#mark-triangle(hollow: true)#text(fill: old-col)[→] > 4 h: #timeout-text], [bar 25–75 %, line 5–95 % of the points, mark the median; up to 4 points: line from smallest to largest], [#dagger not every point served when measured (page 1); no 16-thread time where a batch held such points])
  v(1pt)
  time-table(fast, fast-rows)
  v(4pt)
  time-table(slow, slow-rows)
  v(2pt)
  let fu = ("top2", "bot2").map(g => two(g).cells.pairs().filter(((c, x)) => c != "node").map(((c, x)) => x.first_use)).flatten()
  note[First call of a two-loop QCD amplitude off the nodes (builds the kernels, compiles the coefficients): #sig2(calc.min(..fu))–#sig2(calc.max(..fu))#thin#text(0.82em)[s] on one thread, #text(font: "DejaVu Sans Mono", size: 6pt)[ytmb + ybmt] about 1#thin#text(0.82em)[s]. 16 threads: no gain for #mono(size: 6pt)[heft] (below 1 µs per point). Host load: two-loop QCD #M.measured.two_loop_qcd.load, the rest #M.measured.other.load (of #M.host.logical logical CPUs).]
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
#let gib-range(lo, hi) = [#sig2(gib(lo))–#sig2(gib(hi))#thin#text(0.82em, fill: ink2)[GiB]]
#let memory-rows = {
  let out = ()
  let row(name, r, label: [], old: none, range: none, kernel: none) = (name: name, label: label, one: r.memory.one_point, batch: r.memory.batch, old: old, range: range, kernel: kernel)
  let m = Q.old_memory_bytes.values()
  let old-range = (calc.min(..m.map(x => x.at(0))), calc.max(..m.map(x => x.at(1))))
  out.push(row(mono([heft], size: 6.8pt), rows-of("eff").first()))
  out.push(row(mono([top], size: 6.8pt), rows-of("one", "top").first()))
  out.push(row(mono([bottom], size: 6.8pt), rows-of("one", "bottom").first()))
  for g in ("top2", "bot2", "mix2") {
    out.push(row(mono(group-label.at(g).at(0), size: 6.4pt), two(g), label: [largest over the classes], range: old-range))
  }
  let kernel = V.old_kernel_growth.median_mib * mib
  out.push(row(mono([w], size: 6.8pt), rows-of("ew", "w").first(), old: D.amplitudes.old_memory.w, kernel: kernel))
  out.push(row(mono([z], size: 6.8pt), rows-of("ew", "z").first(), old: D.amplitudes.old_memory.z, kernel: kernel))
  out
}
#let page-memory = {
  section[Peak memory]
  lg([#mark-disc pp_hj, one point], [#mark-square pp_hj, 16 threads, one batch], [#mark-triangle() old code, one process per point (two-loop QCD: smallest to largest whole point, every piece)], [#mark-triangle(hollow: true) old code, kernel kept for #V.old_kernel_growth.after_requests requests])
  v(1pt)
  table(columns: (25mm, 39mm, 15mm, 15mm, 22mm, mem-w2), column-gutter: 1.2mm, align: (left + horizon, left + horizon, right + horizon, right + horizon, right + horizon, left + horizon),
    table.header([], [], hd[one point], hd[16 threads], hd[old code], align(left + bottom, pad(bottom: 1pt, axis-ticks(mem-ticks, mem-lo, mem-hi, mem-w2))), table.hline(stroke: rule-line)),
    ..for r in memory-rows {
      (box(height: strip-h, align(left + horizon, r.name)), text(small, fill: ink2, r.label), align(right + horizon, text(small, mem-disp(r.one))), align(right + horizon, text(small, mem-disp(r.batch))),
       align(right + horizon, text(small, if r.old != none { [#mem-disp(r.old.median)#if r.kernel != none [, #mem-disp(r.kernel)]] } else if r.range != none { gib-range(..r.range) } else { none-mark })), mem-strip(r), table.hline(stroke: hair))
    })
}
#let digit-rows = {
  let out = ()
  let tol(t) = if t == none { none-mark } else if t < 1e-12 { [10#pow(-13)] } else { [2.5 · 10#pow(-6)] }
  let own(name, ref) = {
    let d = D.digits.at(name)
    let out = ()
    for (label, run) in d { out.push((name: if label == "tight" { [] } else { mono(name, size: 7pt) }, ref: if label == "tight" { [] } else { ref }, tolerance: tol(run.tolerance), points: run.n, n: run.n, classes: run.classes, worst: run.worst_digits, off: none)) }
    out
  }
  out += own("heft", [exact rational arithmetic])
  out += own("top", [old electroweak code])
  for (piece, name) in (("yt", "top"), ("yb", "bottom"), ("ytqcd", "ytqcd"), ("ytmt", "ytmt"), ("ybqcd", "ybqcd"), ("ybmb", "ybmb"), ("ytmb", "ytmb"), ("ybmt", "ybmt")) {
    let d = Q.digits.at(piece)
    out.push((name: mono(name, size: 7pt), ref: [old QCD code], tolerance: if piece in ("yt", "yb") { none-mark } else { [10#pow(-16)] }, points: d.points, n: d.n, classes: d.classes, worst: d.worst, off: d.old_off))
  }
  out += own("w", [old electroweak code]); out += own("z", [old electroweak code])
  out
}
#let page-digits = {
  section[Stable digits]
  lg([digits that agree with the reference, share of the values: #h(2pt)#digit-names.enumerate().map(((i, n)) => [#sw(digit-cols.at(i))#h(2pt)#n]).join(h(3.6pt))], [tolerance 2.5 · 10#pow(-6): the default; two-loop QCD: transport target], [value: one per point, or one form factor at one power of ε, scale and scheme (QCD, relative to its largest power of ε)], [#text(fill: old-col)[old code off]: values outside pp_hj's estimate + 10#pow(-13) where exact relations show that the old code is off; counted for pp_hj])
  v(1pt)
  table(columns: (17mm, 31mm, 15mm, 11mm, 14mm, 70mm, 10mm, 1fr), column-gutter: 1.6mm, align: (left + horizon, left + horizon, right + horizon, right + horizon, right + horizon, left + horizon, right + horizon, right + horizon),
    table.header(hd(a: left)[amplitude], hd(a: left)[reference], hd[tolerance], hd[points], hd[values], hd(a: left)[digits], hd[worst], hd[old code off], table.hline(stroke: rule-line)),
    ..for r in digit-rows {
      (box(height: 4.8mm, align(left + horizon, r.name)), text(small, r.ref), text(small, r.tolerance), text(small, int-s(r.points)), text(small, int-s(r.n)), digit-bar(r.classes, 70mm, hh: 6pt), text(small, if r.worst >= 15 { [≥ 15] } else { fixed(r.worst, 1) }), text(small, fill: old-col, if r.off == none or r.off == 0 { none-mark } else { int-s(r.off) }), table.hline(stroke: hair))
    })
}
#let footnote-mark = super[\*]
#let honesty-bars = {
  let above(name) = D.digits.at(name).default.ratio_above_rounding
  let p = Q.digits.pooled
  let cx = V.qcd_complex
  let entries = (
    ([#mono(size: 7pt)[w], #mono(size: 7pt)[z]], [20 to 24 digits], V.ew_calibration.evaluations, V.ew_calibration.ratio_max, V.ew_calibration.at("ratio_p99_1e-6"), V.ew_calibration.at("ratio_median_1e-6")),
    (mono(size: 7pt)[top], [512-bit arithmetic], V.top_loop_honesty.evaluations, V.top_loop_honesty.ratio_max, none, none),
    ..("w", "z", "top").map(n => (mono(size: 7pt)[#n], if n == "top" { [old electroweak code] } else { [old electroweak code (its points)] }, above(n).n, above(n).max, none, above(n).median)),
    ([two-loop QCD transports], [316-bit transports], V.qcd_transports.transports, V.qcd_transports.ratio_max_188, none, none),
    ([QCD form factors], [old QCD code + 10#pow(-13)], p.n, p.ratio_max, p.ratio_p99, p.ratio_median),
    ([formerly refused pieces#footnote-mark], [old QCD code + 10#pow(-13)], cx.values, cx.ratio_max, none, none),
  )
  let w = 64mm
  let lo = 1e-4; let hi = 10.0
  table(columns: (36mm, 46mm, 13mm, 11mm, w), column-gutter: 4mm, align: (left + horizon, left + horizon, right + horizon, right + horizon, left + horizon),
    table.header(hd(a: left)[quantity], hd(a: left)[reference], hd[values], hd[largest], align(left + bottom, pad(bottom: 1pt, axis-ticks((1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0).map(t => (t, dec-name(t))), lo, hi, w))), table.hline(stroke: rule-line)),
    ..for (name, ref, n, mx, p99, md) in entries {
      (box(height: 4.6mm, align(left + horizon, text(small, name))), text(small, ref), text(small, int-s(n)), text(small, weight: "semibold", fixed(mx, if mx < 0.1 { 3 } else { 2 })),
       box(width: w, height: 4.6mm, {
         place(top + left, axis-grid(lo, hi, w, 4.6mm))
         place(top + left, dx: lx(1.0, lo, hi) * w, line(angle: 90deg, length: 4.6mm, stroke: (paint: red-text, thickness: 0.9pt, dash: (1.6pt, 1.2pt))))
         place(top + left, dy: 1.3mm, rect(width: lx(mx, lo, hi) * w, height: 2mm, fill: new-col.lighten(55%), stroke: none, radius: 0.5pt))
         if p99 != none { place(top + left, dx: lx(p99, lo, hi) * w - 0.4pt, dy: 0.8mm, rect(width: 0.9pt, height: 3mm, fill: new-col)) }
         if md != none { place(top + left, dx: lx(calc.max(md, lo), lo, hi) * w - 2.2pt, dy: 2.3mm - 2.2pt, circle(radius: 2.2pt, fill: new-col)) }
       }), table.hline(stroke: hair))
    })
}
#let page-honesty = {
  section[True error over reported error]
  lg([bar: largest ratio (column "largest")], [tick: 99 %, dot: median (where recorded)], [dashed line: an estimate that is too small], [old electroweak code: values with a deviation above the rounding of its printed numbers (10#pow(-14))], [QCD: deviation / (pp_hj's estimate + 10#pow(-13) of the scale, the old code's precision), at #Q.validation.reference_points kinematic points; the #int-s(Q.digits.pooled.old_off) values where the old code is off are left out])
  v(1pt)
  honesty-bars
  v(1pt)
  note[#footnote-mark Points that no stored grid point reaches without crossing a singularity of the differential equations; pp_hj now reaches them through complex kinematics (+i0): #int-s(V.qcd_complex.pairs) point–piece pairs at #V.qcd_complex.points points; largest deviation #fixed(V.qcd_complex.deviation_max * 1e8, 1) · 10#pow(-8) of the scale.]
}
#pagebreak()
#page-memory
#v(8pt)
#page-digits
#v(8pt)
#page-honesty

// ===================================== 5 SPEED-UP CAUSES, REPRODUCIBILITY ==
#let sc = (segments: rgb("#34466b"), expansion: rgb("#3f7cac"), integration: rgb("#17777f"), transport: rgb("#17777f"), matching: rgb("#c9a94f"), projection: rgb("#a8327a"), other: rgb("#b8c0c8"))
#let old-parts(d) = (("segments", d.groups.segments), ("expansion", d.groups.expansion), ("integration", d.groups.integration), ("matching", d.groups.matching), ("projection", d.groups.projection), ("other", d.groups.setup))
#let ew-parts = {
  let e = D.ew_stage_split.stages
  (("segments", e.selection), ("transport", e.transport), ("projection", e.projection), ("other", e.conversion + e.assembly + D.ew_stage_split.unattributed))
}
#let stage-row(label, who, col, total, parts) = (
  text(small, label), text(small, fill: col, who), align(right, text(small, weight: "semibold", total)),
  box(height: 6.2mm, align(left + horizon, stage-bar(parts.filter(p => p.at(1) > 0).map(p => (sc.at(p.at(0)), p.at(1))), 82mm, h: 13.5pt))),
)
#let stage-figure = {
  let names = (segments: [path, source selection], expansion: [expanding the equations], integration: [integrating, transporting], matching: [matching, checks], projection: [form factors], other: [other])
  let pair(a, b) = [#t-disp(a), #t-disp(b)]
  lg(..("segments", "expansion", "integration", "matching", "projection", "other").map(k => [#sw(sc.at(k))#h(2pt)#names.at(k)]))
  v(2pt)
  table(columns: (60mm, 12mm, 27mm, 1fr), column-gutter: 2mm, row-gutter: 2.4mm, align: left + horizon,
    ..stage-row([#mono(size: 7pt)[w], #mono(size: 7pt)[z], g g → H g], [old], old-col, pair(rows-of("ew", "w").first().cells.all.old.median, rows-of("ew", "z").first().cells.all.old.median), old-parts(D.old_profile.ew)),
    ..stage-row([#mono(size: 7pt)[w], #mono(size: 7pt)[z], g g → H g], [pp_hj], new-col, pair(rows-of("ew", "w").first().cells.all.new.median, rows-of("ew", "z").first().cells.all.new.median), ew-parts),
  )
  v(1pt)
  note[Bars: shares of each code's time. Times: medians of page 3 (first #mono(size: 6pt)[w], then #mono(size: 6pt)[z]). Shares: profiling runs of a subset of the points.]
}
#let factor-text = (
  products: [top–bottom graphs: products of one-loop integrals, no transports of their own],
  kernel_qcd: [two-loop QCD: one compiled transport pass instead of Mathematica series (one segment)],
  kernel_ew: [#mono(size: 7pt)[w], #mono(size: 7pt)[z]: one compiled transport pass instead of Mathematica series (per transport)],
  precision: [inside that pass: double-double arithmetic first, MPFR only where needed],
  grid: [#mono(size: 7pt)[w], #mono(size: 7pt)[z]: full boundary grid instead of the small shipped one],
  threads_ew: [16 threads, one process (#mono(size: 7pt)[w] + #mono(size: 7pt)[z]\; #mono(size: 7pt)[w] ×#sig2(D.factors.find(f => f.key == "threads_w").low), #mono(size: 7pt)[z] ×#sig2(D.factors.find(f => f.key == "threads_z").low))],
  persistent: [old code in one process per call (kernel start each time)],
)
#let gain-num(q) = if q >= 1e4 { let e = int(calc.floor(calc.log(q, base: 10))); [#fixed(q / calc.pow(10.0, e), 1)·10#pow(e)] } else { sig2(q) }
#let factor-row(f) = {
  let w = 58mm; let lo = 1.0; let hi = r-hi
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
  let drives = ranked(("products", "kernel_qcd", "kernel_ew", "grid"))
  // the sub-factor of the compiled pass follows the row it belongs to
  let pos = drives.position(f => f.key == "kernel_ew")
  drives = drives.slice(0, pos + 1) + (by-key.precision,) + drives.slice(pos + 1)
  table(columns: (1fr, 27mm, w), column-gutter: 2mm, align: (left + horizon, right + horizon, left + horizon),
    table.header(hd(a: left)[what changed], hd[faster by], align(left + bottom, pad(bottom: 1pt, axis-ticks(ratio-ticks, 1.0, r-hi, w))), table.hline(stroke: rule-line)),
    ..heading-row([behind page 1 #h(3pt) #text(tiny, weight: "regular", fill: ink2)[dark: low end, light: high end of the range]], 3),
    ..for f in drives { factor-row(f) },
    ..heading-row([beyond page 1], 3),
    ..for f in ranked(("threads_ew", "persistent")) { factor-row(f) })
  v(1pt)
  note[Double-double: about 32 digits from two 64-bit floats. MPFR: arbitrary-precision numbers.]
}
#let page-causes = {
  section[Where the speed-up comes from]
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
      code-block(raw(block: true, "just dev-install          # pp_hj, pp_hj_cache, Python module (.venv)\nsource .venv/bin/activate\nexport PP_HJ_CACHE_DIR=/path/with/4GB\njust grids                # the official grid (grids-v1), once"))
      code-title([Measure and build this report])
      code-block(raw(block: true, "benchmarks/profile/run_all.sh  # --smoke: quick test\ndocs/benchmark/build.sh        # Typst 0.15, Noto Sans"))
      note[Old-code numbers: committed in #mono(size: 6pt)[benchmarks/reference] and #mono(size: 6pt)[docs/benchmark/data/qcd.json] (from the old code's validation campaign: #mono(size: 6pt)[benchmarks/profile/qcd_reference.py]). Two-loop QCD against the old code: #raw("cargo test --release -p pp_hj --test qcd_oracle2 -- --ignored").]
    },
    {
      code-title([One amplitude with the Python API])
      code-block(raw(block: true, "import pp_hj\ncalc = pp_hj.Calculator(threads=16)\ncalc.evaluate(s=[998001.0], t=[-282783.94857142857],\n    terms=[\"2Re((ytqcd+ytmt) top*)\"],\n    process=\"g g > h g\", detailed=True)\npp_hj.Calculator(pp_hj.Parameters.electroweak_reference()\n    ).ggh(\"ew_heft_virtual\")"))
      code-title([Old code], extra: [(Mathematica 15, old plugins; W, Z and top only)])
      code-block(raw(block: true, "export WOLFRAM_KERNEL=/path/to/WolframKernel\nexport PP_HJ_OLD_CODE_DRIVERS=/path/to/drivers\n(cd benchmarks && python3 old_code/setup_runtree.py \\\n    --old-root /path/to/plugin --grid /path/to/old-grid)\n(cd benchmarks && python3 old_code/run_benchmark.py \\\n    --points points/mc200.json --mode persistent \\\n    --channels Z,W --name mc200_per)"))
    })
  note[2× AMD EPYC 9754 (256 cores, 384 CPUs online, shared) · pp_hj #M.version: two-loop QCD at #M.measured.two_loop_qcd.commit (RustFlow #M.measured.two_loop_qcd.rustflow, #M.measured.two_loop_qcd.date, load #M.measured.two_loop_qcd.load), the rest at #M.measured.other.commit (#M.measured.other.date, load #M.measured.other.load), a whole point (page 1) at #M.measured.whole_point.commit (RustFlow #M.measured.whole_point.rustflow) · Symbolica licensed · Mathematica 15.0.1 · points: #mono(size: 6pt)[benchmarks/points] · sources of every number: #mono(size: 6pt)[docs/benchmark/SOURCES.md].]
}
#pagebreak()
#page-causes
#v(22pt)
#page-repro
