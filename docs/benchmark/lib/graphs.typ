// Representative Feynman graphs of the named amplitudes (30 mm x 12 mm canvases).
#import "base.typ": *
#import "feynman.typ": *

#let W = 30
#let H = 12
#let gin = ((0.6, 1.0), (0.6, 11.0))         // the two incoming partons
#let hout = (29.4, 1.2)
#let gout = (29.4, 10.8)

// Incoming lines that end at point p: two gluons, or a quark line with an off-shell gluon to p.
#let in-gg(p) = { gluon(seg(gin.at(0), p)); gluon(seg(gin.at(1), p)) }
#let in-qq(p, q: (5.6, 6.0)) = { quark(seg((0.6, 1.0), q), at: 0.6); quark(seg(q, (0.6, 11.0)), at: 0.6); gluon(seg(q, p)); vertex(q, r: 0.35) }

// --- effective vertex
#let heft(kind) = canvas(W, H, {
  let v = (15.5, 6.0)
  if kind == "gg" { in-gg(v) } else { in-qq(v) }
  higgs(seg(v, hout)); gluon(seg(v, gout)); effective(v)
})
// --- one loop: box (g g), triangle with an off-shell gluon (quark channels)
#let one(kind, col, name, inner: none) = canvas(W, H, {
  if kind == "gg" {
    let (a, b, c, d) = ((9.5, 2.6), (19.5, 2.6), (19.5, 9.4), (9.5, 9.4))
    gluon(seg(gin.at(0), a)); gluon(seg(gin.at(1), d))
    if inner != none { inner("box") }
    loop-poly((a, b, c, d), col, at: if inner != none { 0.28 } else { 0.55 })
    higgs(seg(b, hout)); gluon(seg(c, gout))
    for p in (a, b, c, d) { vertex(p, r: 0.35) }
    if inner != none { for p in ((14.5, 2.6), (14.5, 9.4)) { vertex(p, r: 0.35) } }
    label((if inner != none { 17.4 } else { 14.5 }, 6.0), name, col: col)
  } else {
    let (a, b, c) = ((13.5, 6.0), (21.5, 2.2), (21.5, 9.8))
    in-qq(a)
    if inner != none { inner("tri") }
    loop-poly((a, b, c), col, at: if inner != none { 0.8 } else { 0.55 })
    higgs(seg(b, hout)); gluon(seg(c, gout))
    for p in (a, b, c) { vertex(p, r: 0.35) }
    if inner != none { for p in ((17.6, 4.05), (17.6, 7.95)) { vertex(p, r: 0.35) } }
    label((if inner != none { 19.8 } else { 18.8 }, 6.0), name, col: col)
  }
})
// --- two loops: a gluon inside the heavy loop
#let gluon-inside(shape) = {
  if shape == "box" { gluon(seg((14.5, 2.6), (14.5, 9.4)), r: 0.5, pitch: 1.05) } else { gluon(seg((17.6, 4.05), (17.6, 7.95)), r: 0.45, pitch: 1.0) }
}
#let two-qcd(kind, col, name) = one(kind, col, name, inner: gluon-inside)
// --- two loops: a second closed heavy loop on the gluon
#let two-bubble(kind, col, name, col2, name2) = canvas(W, H, {
  let start = (4.8, 6.0)
  if kind == "gg" { gluon(seg((0.9, 0.8), start), r: 0.5, pitch: 1.0); gluon(seg((0.9, 11.2), start), r: 0.5, pitch: 1.0); vertex(start, r: 0.35) } else { quark(seg((0.6, 1.0), start), at: 0.6); quark(seg(start, (0.6, 11.0)), at: 0.6); vertex(start, r: 0.35) }
  gluon(seg(start, (8.6, 6.0)), r: 0.5, pitch: 1.0)
  loop-circle((10.9, 6.0), 2.3, col2)
  gluon(seg((13.2, 6.0), (16.4, 6.0)), r: 0.5, pitch: 1.0)
  let (a, b, c) = ((16.4, 6.0), (22.6, 2.4), (22.6, 9.6))
  loop-poly((a, b, c), col)
  higgs(seg(b, hout)); gluon(seg(c, gout))
  for p in ((8.6, 6.0), (13.2, 6.0), a, b, c) { vertex(p, r: 0.35) }
  label((10.9, 6.0), name2, col: col2); label((20.6, 6.0), name, col: col)
})
// --- two loops, mixed QCD-electroweak: light-quark loop, two W or Z fusing into the Higgs
#let ew(name) = canvas(W, H, {
  let (a, b, c, d, e) = ((7.4, 2.6), (7.4, 9.4), (13.4, 10.6), (16.6, 7.6), (14.6, 1.8))
  let f = (23.2, 4.2)
  gluon(seg(gin.at(0), a)); gluon(seg(gin.at(1), b)); gluon(seg(c, (29.4, 11.2)))
  loop-poly((a, e, d, c, b), q-col)
  boson(seg(e, f)); boson(seg(d, f))
  higgs(seg(f, (29.4, 4.2)))
  for p in (a, b, c, d, e, f) { vertex(p, r: 0.35) }
  label((11.3, 6.0), [q], col: ink2); label((21.6, 7.6), name, col: v-col)
})
// --- g g -> H
#let ggh-born = canvas(W, H, { let v = (15.0, 6.0); in-gg(v); higgs(seg(v, (29.4, 6.0))); effective(v) })
#let ggh-virtual = canvas(W, H, {
  let v = (17.5, 6.0); let a = (8.2, 3.37); let b = (8.2, 8.63)
  gluon(seg(gin.at(0), a)); gluon(seg(a, v)); gluon(seg(gin.at(1), b)); gluon(seg(b, v)); gluon(seg(a, b), r: 0.5, pitch: 1.05)
  higgs(seg(v, (29.4, 6.0))); effective(v); vertex(a, r: 0.35); vertex(b, r: 0.35)
})
#let ggh-ew(gluon-in: false) = canvas(W, H, {
  let (a, b, d, e) = ((7.0, 2.6), (7.0, 9.4), (15.0, 9.4), (15.0, 2.6))
  let f = (22.2, 6.0)
  gluon(seg(gin.at(0), a)); gluon(seg(gin.at(1), b))
  if gluon-in { gluon(seg((9.9, 2.6), (9.9, 9.4)), r: 0.5, pitch: 1.05) }
  loop-poly((a, e, d, b), q-col)
  boson(seg(e, f)); boson(seg(d, f)); higgs(seg(f, (29.4, 6.0)))
  for p in (a, b, d, e, f) { vertex(p, r: 0.35) }
  if gluon-in { for p in ((9.9, 2.6), (9.9, 9.4)) { vertex(p, r: 0.35) } }
  label((if gluon-in { 12.6 } else { 11.0 }, 6.0), [q], col: ink2); label((20.6, 9.6), [W, Z], col: v-col)
})
