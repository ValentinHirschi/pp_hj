// Inline graphics: digit bars, log ratio bars, range strips, stage bars.
#import "base.typ": *

// Digit-class bar (8 classes): counts -> stacked segments, rare classes keep a hairline.
#let digit-bar(counts, w, hh: 5.6pt, labels: true) = box(width: w, height: hh, {
  let total = calc.max(counts.sum(default: 0), 1)
  let x = 0pt
  let segs = ()
  for (i, n) in counts.enumerate() { segs.push((i, n / total, x)); x += w * n / total }
  for (i, f, x) in segs.filter(s => s.at(1) > 0).sorted(key: s => -s.at(1)) {
    let ww = w * f
    place(dx: calc.min(x, w - 0.7pt), rect(width: calc.max(ww - (if ww > 2pt { 0.4pt } else { 0pt }), 0.7pt), height: hh, fill: digit-cols.at(i), stroke: none))
    if labels and ww > 19pt { place(dx: x, box(width: ww, height: hh, align(center + horizon, text(4.6pt, weight: "medium", fill: if i < 2 or i >= digit-dark { white } else { ink }, digit-names.at(i))))) }
  }
})

// Ratio old/new on a log axis with a dashed x1 line.
#let ratio-bar(q, lo, hi, w, h, col: old-col) = box(width: w, height: h, {
  for t in decades(lo, hi) { place(dx: lx(t, lo, hi) * w, line(angle: 90deg, length: h, stroke: hair)) }
  let x0 = lx(1, lo, hi) * w
  place(dx: x0, line(angle: 90deg, length: h, stroke: (paint: rgb("#a3abb5"), thickness: 0.7pt, dash: (1.2pt, 1.2pt))))
  if q != none {
    let x = lx(calc.clamp(q, lo, hi), lo, hi) * w
    let y = (h - 3pt) / 2
    place(dx: calc.min(x, x0), dy: y, rect(width: calc.max(calc.abs(x - x0), 0.8pt), height: 3pt, fill: col, stroke: none, radius: 0.5pt))
  }
})

// Range strip of one distribution on a log axis: p5–p95 line, p25–p75 box, median marker.
#let range-strip(st, lo, hi, w, h, col: new-col, shape: "disc", hollow: false) = box(width: w, height: h, {
  if st == none { return }
  let px(v) = lx(calc.clamp(v, lo, hi), lo, hi) * w
  let mid = h / 2
  if st.n < 5 {  // too few points for quantiles: smallest to largest
    place(dx: px(st.min), dy: mid - 0.4pt, line(length: px(st.max) - px(st.min), stroke: 0.8pt + col.lighten(35%)))
  } else {
    place(dx: px(st.p5), dy: mid - 0.4pt, line(length: px(st.p95) - px(st.p5), stroke: 0.8pt + col.lighten(35%)))
    place(dx: px(st.p25), dy: mid - 1.6pt, rect(width: calc.max(px(st.p75) - px(st.p25), 1pt), height: 3.2pt, fill: col.lighten(45%), stroke: none, radius: 0.6pt))
  }
  let m = px(st.median)
  let mark = if shape == "disc" { place(dx: m - 2.2pt, dy: mid - 2.2pt, circle(radius: 2.2pt, fill: if hollow { white } else { col }, stroke: 0.9pt + col)) } else if shape == "square" { place(dx: m - 2pt, dy: mid - 2pt, rect(width: 4pt, height: 4pt, fill: if hollow { white } else { col }, stroke: 0.9pt + col)) } else { place(dx: m - 2.6pt, dy: mid - 2.2pt, polygon(fill: if hollow { white } else { col }, stroke: 0.6pt + col, (0pt, 4.4pt), (2.6pt, 0pt), (5.2pt, 4.4pt))) }
  mark
})

// Decade gridlines (and their names) behind a strip column.
#let axis-grid(lo, hi, w, h) = box(width: w, height: h, {
  for t in decades(lo, hi) { place(dx: lx(t, lo, hi) * w, line(angle: 90deg, length: h, stroke: hair)) }
})
#let axis-header(lo, hi, w, unit: none, h: 8pt) = box(width: w, height: h, {
  for t in decades(lo, hi) {
    place(dx: lx(t, lo, hi) * w - 12pt, dy: 1pt, box(width: 24pt, align(center, text(5.4pt, fill: ink2, dec-name(t)))))
  }
})

// Stacked stage bar. parts: list of (colour, seconds)
#let stage-bar(parts, w, h: 5.4pt, scale: none) = {
  let total = parts.map(p => p.at(1)).sum(default: 0.0)
  box(width: w, height: h, {
    let x = 0pt
    for (c, v) in parts {
      if total > 0 { let ww = w * v / total; place(dx: x, rect(width: calc.max(ww - 0.35pt, 0.4pt), height: h, fill: c, stroke: none)); x += ww }
    }
  })
}

// A plain interval (lo..hi) on a log axis, no median: for values known only as a range.
#let range-line(lo, hi, axis-lo, axis-hi, w, h, col: new-col) = box(width: w, height: h, {
  let px(v) = lx(calc.clamp(v, axis-lo, axis-hi), axis-lo, axis-hi) * w
  place(dx: px(lo), dy: h / 2 - 0.8pt, rect(width: calc.max(px(hi) - px(lo), 1.5pt), height: 1.6pt, fill: col, stroke: none, radius: 0.8pt))
})
#let point-mark(v, axis-lo, axis-hi, w, h, col: new-col, shape: "disc", hollow: false) = box(width: w, height: h, {
  let m = lx(calc.clamp(v, axis-lo, axis-hi), axis-lo, axis-hi) * w
  if shape == "triangle" { place(dx: m - 2.6pt, dy: h / 2 - 2.2pt, polygon(fill: if hollow { white } else { col }, stroke: 0.8pt + col, (0pt, 4.4pt), (2.6pt, 0pt), (5.2pt, 4.4pt))) } else if shape == "disc" { place(dx: m - 2.2pt, dy: h / 2 - 2.2pt, circle(radius: 2.2pt, fill: col, stroke: none)) } else { place(dx: m - 2pt, dy: h / 2 - 2pt, rect(width: 4pt, height: 4pt, fill: white, stroke: 0.9pt + col)) }
})
