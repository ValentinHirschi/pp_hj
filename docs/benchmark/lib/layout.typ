// Page furniture and tables of the report.
#import "base.typ": *

#let title-block(left-text, right-lines) = {
  grid(columns: (1fr, auto), align: (left + bottom, right + bottom),
    text(21pt, fill: navy, left-text),
    text(small, fill: ink2, right-lines.join(linebreak())))
  v(2pt); line(length: 100%, stroke: 1.4pt + navy); v(2pt)
}

#let section(body) = block(above: 4pt, below: 5pt, { text(13pt, fill: navy, weight: "semibold", body); v(-4pt); line(length: 100%, stroke: 1.1pt + navy) })
#let subhead(body) = block(above: 7pt, below: 3pt, text(9.5pt, fill: navy, weight: "semibold", body))
#let group-head(body, cols) = (table.cell(colspan: cols, inset: (top: 5pt, bottom: 1.5pt), text(8.4pt, weight: "bold", fill: navy, body)), table.hline(stroke: 0.8pt + navy.lighten(35%)))
#let note(body) = text(tiny, fill: ink2, body)
