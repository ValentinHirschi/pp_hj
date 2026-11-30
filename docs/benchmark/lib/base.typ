// Visual system of the pp_hj profiling report: colours, type, number formats, inline graphics. Data: ../data/report.json.

// ------------------------------------------------------------------ colours
#let ink = rgb("#16202e")
#let ink2 = rgb("#5a6573")
#let ink3 = rgb("#97a0ab")
#let hair = 0.35pt + rgb("#dfe3e8")
#let rule-line = 0.5pt + rgb("#b9c1ca")
#let wash = rgb("#f5f7f9")
#let navy = rgb("#123a5e")                                  // pp_hj
#let teal-deep = rgb("#17777f")
#let rust = rgb("#c8501f")                                 // the old Mathematica code
#let amber = rgb("#b07d00")
#let red-text = rgb("#a32020")
#let new-col = navy
#let old-col = rust
// digit classes: < 3 (red) ... >= 15 (dark teal); one ramp
#let digit-cols = ("#c93a3a", "#f0a9a0", "#e6f1f0", "#bcdcd8", "#7fc1b9", "#429f9b", "#1b6d76", "#0a3f48").map(rgb)
#let digit-names = ("< 3", "3–5", "5–8", "8–10", "10–12", "12–14", "14–15", "≥ 15")
#let digit-dark = 6                                         // from this class on, labels are white
// stages: shared keys of the two codes
#let stage-cols = (
  setup: rgb("#8d99ae"), segments: rgb("#34466b"), expansion: rgb("#3f7cac"), integration: rgb("#17777f"),
  matching: rgb("#c9a94f"), projection: rgb("#a8327a"), selection: rgb("#ddd6c2"), conversion: rgb("#b8c0c8"),
  transport: rgb("#17777f"), rest: rgb("#e5e8ec"),
)
// ------------------------------------------------------------------- type
#let sans = "Noto Sans"
#let body-size = 8pt
#let small = 7pt
#let tiny = 6pt

// ----------------------------------------------------------- number formats
#let thin = sym.space.nobreak.narrow
#let grp(s) = {
  let p = s.split("."); let a = p.at(0); let neg = a.starts-with("-")
  if neg { a = a.slice(1) }
  let out = ()
  while a.len() > 3 { out.insert(0, a.slice(a.len() - 3)); a = a.slice(0, a.len() - 3) }
  out.insert(0, a)
  (if neg { "−" } else { "" }) + out.join(thin) + (if p.len() > 1 { "." + p.at(1) } else { "" })
}
#let fixed(x, d) = {
  let s = str(calc.round(float(x), digits: d))
  let p = s.split("."); let frac = if p.len() > 1 { p.at(1) } else { "" }
  if d == 0 { p.at(0) } else { p.at(0) + "." + frac + "0" * (d - frac.len()) }
}
// two or three significant figures, integers grouped
#let sig(x, n: 3) = {
  if x == 0 { return "0" }
  let a = calc.abs(x)
  let e = int(calc.floor(calc.log(a, base: 10)))
  if a >= calc.pow(10.0, e + 1) { e += 1 }
  if a >= 1000 { let k = e - n + 1; return grp(str(int(calc.round(x / calc.pow(10.0, k))) * int(calc.pow(10, k)))) }
  let d = calc.max(0, n - 1 - e)
  if d > 6 { d = 6 }
  fixed(x, d)
}
#let sig2(x) = if calc.abs(x) >= 100 { let e = int(calc.floor(calc.log(calc.abs(x), base: 10))) - 1; let p = calc.pow(10.0, e); grp(str(int(calc.round(x / p) * p))) } else { sig(x, n: 2) }
#let int-s(x) = grp(str(int(calc.round(x))))
#let dec-name(x) = { let e = int(calc.round(calc.log(x, base: 10))); if e >= -3 and e <= 3 { if e < 0 { fixed(x, -e) } else { grp(str(int(calc.round(x)))) } } else { [10#super(typographic: false, size: 0.75em)[#str(e).replace("-", "−")]] } }
#let pow10(e) = [10#super(typographic: false, size: 0.75em)[#str(e).replace("-", "−")]]
// times: µs, ms, s, min
#let t-fmt(s) = {
  if s == none { return none }
  if s < 1e-3 { (sig(s * 1e6, n: 3), "µs") } else if s < 1 { (sig(s * 1e3, n: 3), "ms") } else if s < 120 { (sig(s, n: 3), "s") } else if s < 7200 { (sig(s / 60, n: 3), "min") } else { (sig(s / 3600, n: 3), "h") }
}
#let t-disp(s) = { if s == none { return [–] }; let (a, u) = t-fmt(s); [#a#thin#text(0.82em, fill: ink2, u)] }
#let gib(x) = x / calc.pow(1024, 3)
#let mem-disp(b) = { if b == none { return [–] }; let g = gib(b); if g >= 1 { [#sig(g, n: 3)#thin#text(0.82em, fill: ink2)[GiB]] } else { [#sig(g * 1024, n: 3)#thin#text(0.82em, fill: ink2)[MiB]] } }

// ----------------------------------------------------------- marks and chips
#let none-mark = text(fill: ink3, "–")
#let dot(c, r: 1.7pt) = box(width: 2 * r, height: 2 * r, baseline: 0pt, circle(radius: r, fill: c, stroke: none))
#let chip(body, col: ink2) = box(inset: (x: 2pt, y: 0.6pt), outset: (y: 0.6pt), radius: 1.5pt, baseline: 0.4pt, stroke: 0.4pt + col, text(0.8em, fill: col, weight: "medium", body))
#let provisional-chip = chip(col: amber, [provisional])
#let sw(c, w: 7pt, h: 4.4pt) = box(width: w, height: h, baseline: 0.3pt, rect(width: w, height: h, fill: c, stroke: none, radius: 0.8pt))
#let lg(..xs) = text(tiny, fill: ink2, xs.pos().map(x => box(x)).join(h(8pt)))
#let hd(body, a: right) = align(a + bottom, pad(bottom: 2pt, text(tiny, fill: ink2, body)))
#let caption-note(body) = text(tiny, fill: ink2, body)

// ---------------------------------------------------------------- log axis
#let lx(x, lo, hi) = (calc.log(x, base: 10) - calc.log(lo, base: 10)) / (calc.log(hi, base: 10) - calc.log(lo, base: 10))
#let decades(lo, hi) = {
  let a = int(calc.ceil(calc.log(lo, base: 10) - 1e-9)); let b = int(calc.floor(calc.log(hi, base: 10) + 1e-9))
  range(a, b + 1).map(e => calc.pow(10.0, e))
}
#let enclosing(xs) = {
  let xs = xs.filter(x => x != none and x > 0)
  if xs.len() == 0 { return (0.1, 10.0) }
  (calc.pow(10.0, calc.floor(calc.log(calc.min(..xs), base: 10))), calc.pow(10.0, calc.ceil(calc.log(calc.max(..xs), base: 10))))
}
