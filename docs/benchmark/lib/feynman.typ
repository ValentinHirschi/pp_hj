// Feynman graphs in plain Typst (no package): every edge is a sampled curve in millimetres, y downwards.
// Lines: gluon = coil, W/Z = wave, quark = solid with an arrow, Higgs = dashed.
#import "base.typ": *

#let mm-pt(p) = (p.at(0) * 1mm, p.at(1) * 1mm)
#let g-col = rgb("#3a3f47")                 // gluons
#let q-col = rgb("#8d99ae")                 // light quarks
#let t-col = rgb("#123a5e")                 // top
#let b-col = rgb("#c8501f")                 // bottom
#let v-col = rgb("#7a4fb0")                 // W and Z
#let h-col = rgb("#008300")                 // Higgs

// paths: functions of t in [0, 1]
#let seg(a, b) = t => (a.at(0) + (b.at(0) - a.at(0)) * t, a.at(1) + (b.at(1) - a.at(1)) * t)
#let arc(c, r, from, to) = t => { let w = from + (to - from) * t; (c.at(0) + r * calc.cos(w), c.at(1) + r * calc.sin(w)) }
#let at-angle(c, r, w) = (c.at(0) + r * calc.cos(w), c.at(1) + r * calc.sin(w))
#let tangent(f, t) = {
  let e = 0.001
  let a = f(calc.max(t - e, 0.0)); let b = f(calc.min(t + e, 1.0))
  let dx = b.at(0) - a.at(0); let dy = b.at(1) - a.at(1)
  let n = calc.max(calc.sqrt(dx * dx + dy * dy), 1e-9)
  (dx / n, dy / n)
}
#let length-of(f) = {
  let total = 0.0; let last = f(0.0)
  for i in range(1, 41) { let p = f(i / 40); total += calc.sqrt(calc.pow(p.at(0) - last.at(0), 2) + calc.pow(p.at(1) - last.at(1), 2)); last = p }
  total
}
#let polyline(points, stroke) = place(top + left, curve(stroke: stroke, fill: none,
  curve.move(mm-pt(points.first())), ..points.slice(1).map(p => curve.line(mm-pt(p)))))

#let plain(f, stroke, n: 28) = polyline(range(0, n + 1).map(i => f(i / n)), stroke)
#let arrow(f, at: 0.55, col: t-col, size: 0.75) = {
  let p = f(at); let d = tangent(f, at); let n = (-d.at(1), d.at(0))
  let tip = (p.at(0) + d.at(0) * size, p.at(1) + d.at(1) * size)
  let l = (p.at(0) - d.at(0) * size + n.at(0) * size * 0.75, p.at(1) - d.at(1) * size + n.at(1) * size * 0.75)
  let r = (p.at(0) - d.at(0) * size - n.at(0) * size * 0.75, p.at(1) - d.at(1) * size - n.at(1) * size * 0.75)
  place(top + left, polygon(fill: col, stroke: none, mm-pt(tip), mm-pt(l), mm-pt(r)))
}
#let quark(f, col: q-col, at: 0.55) = { plain(f, 0.9pt + col); arrow(f, at: at, col: col) }
#let higgs(f) = plain(f, (paint: h-col, thickness: 0.9pt, dash: (2.2pt, 1.5pt)))
// Coil: one turn per `pitch` mm, radius `r`.
#let gluon(f, r: 0.62, pitch: 1.15, col: g-col) = {
  let len = length-of(f)
  let turns = int(calc.max(2, calc.round(len / pitch)))
  let n = turns * 14
  let pts = range(0, n + 1).map(i => {
    let t = i / n
    let w = 2 * calc.pi * turns * t
    let p = f(t); let d = tangent(f, t); let m = (-d.at(1), d.at(0))
    let along = 0.62 * r * calc.sin(w); let across = r * (1 - calc.cos(w)) - r * 0.0
    let fade = calc.min(1.0, calc.min(t, 1.0 - t) * turns * 2.0)
    (p.at(0) - d.at(0) * along * 1.6 * fade + m.at(0) * across * 0.75 * fade, p.at(1) - d.at(1) * along * 1.6 * fade + m.at(1) * across * 0.75 * fade)
  })
  polyline(pts, 0.7pt + col)
}
#let boson(f, r: 0.55, pitch: 1.9, col: v-col) = {
  let len = length-of(f)
  let waves = int(calc.max(2, calc.round(len / pitch)))
  let n = waves * 14
  let pts = range(0, n + 1).map(i => {
    let t = i / n
    let p = f(t); let d = tangent(f, t); let m = (-d.at(1), d.at(0))
    let a = r * calc.sin(2 * calc.pi * waves * t)
    (p.at(0) + m.at(0) * a, p.at(1) + m.at(1) * a)
  })
  polyline(pts, 0.9pt + col)
}
#let vertex(p, r: 0.42, col: ink) = place(top + left, dx: (p.at(0) - r) * 1mm, dy: (p.at(1) - r) * 1mm, circle(radius: r * 1mm, fill: col, stroke: none))
#let effective(p, r: 1.25) = place(top + left, dx: (p.at(0) - r) * 1mm, dy: (p.at(1) - r) * 1mm, circle(radius: r * 1mm, fill: rgb("#f0c36a"), stroke: 0.8pt + ink))
#let label(p, body, col: ink, size: 5.6pt) = place(top + left, dx: (p.at(0) - 4) * 1mm, dy: (p.at(1) - 1.15) * 1mm, box(width: 8mm, height: 2.3mm, align(center + horizon, text(size, fill: col, body))))
#let canvas(w, h, body) = box(width: w * 1mm, height: h * 1mm, body)

// Closed heavy loop through the listed corner points (solid, one arrow per side).
#let loop-poly(points, col, at: 0.55) = for i in range(points.len()) {
  let a = points.at(i); let b = points.at(calc.rem(i + 1, points.len()))
  quark(seg(a, b), col: col, at: at)
}
// Circular loop (two half arcs with arrows).
#let loop-circle(c, r, col) = { quark(arc(c, r, 0.0, calc.pi), col: col); quark(arc(c, r, calc.pi, 2 * calc.pi), col: col) }
