// First page: the title, a section through a watercourse and the abstract.
#import "style.typ": accent, ink, muted, rule

#let rock = rgb("#e6ebed")
#let water = rgb("#a9c6d3")

// A lake feeds a plant through a pressure tunnel. A river carries the water on
// to a small forebay, from which a second plant discharges into a lower lake.
// Coordinates in mm, from the top left.
#let watercourse = {
  let at(p) = (p.at(0) * 1mm, p.at(1) * 1mm)
  let path(fill: none, stroke: none, ..parts) = place(top + left, curve(
    fill: fill,
    stroke: stroke,
    ..parts.pos().enumerate().map(((i, p)) => {
      if i == 0 { curve.move(at(p)) }
      else if type(p.first()) == array { curve.cubic(..p.map(at)) }
      else { curve.line(at(p)) }
    }),
  ))
  let segment(a, b, stroke) = place(top + left, line(start: at(a), end: at(b), stroke: stroke))
  let label(x, y, body, color: muted, anchor: left) = place(top + left,
    dx: x * 1mm, dy: y * 1mm,
    place(anchor + horizon, text(size: 9pt, fill: color, box(body))))
  let plant(x, y) = place(top + left, dx: (x - 2.2) * 1mm, dy: (y - 2.2) * 1mm,
    circle(radius: 2.2mm, fill: white, stroke: 1.2pt + accent))
  let arrow(x, top-end, bottom-end) = {
    let s = 0.6pt + ink
    segment((x, top-end), (x, bottom-end), s)
    for (y, d) in ((top-end, 1.6), (bottom-end, -1.6)) {
      segment((x - 0.8, y + d), (x, y), s)
      segment((x + 0.8, y + d), (x, y), s)
    }
  }

  block(width: 152mm, height: 98mm, {
    set par(first-line-indent: 0pt, justify: false)
    // Water behind the ground, whose surface then forms the lake beds.
    path(fill: water, (0, 22), (42, 22), (42, 46), (0, 46))
    path(fill: water, (106, 67), (127, 67), (127, 78), (106, 78))
    path(fill: water, (134, 87), (152, 87), (152, 96), (134, 96))
    path(fill: rock,
      (0, 40),
      ((12, 42), (24, 40), (30, 33)),
      ((35, 26), (38, 14), (47, 13)),
      ((60, 12), (66, 40), (80, 56)),
      (86, 59),
      ((96, 61.5), (102, 63), (108, 67)),
      ((112, 73), (117, 74), (122, 73.5)),
      (124.5, 65), (127, 65),
      ((130, 72), (132, 84), (137, 88)),
      ((141, 92), (147, 93), (152, 93)),
      (152, 98), (0, 98))
    // The river, thin on its bed.
    path(stroke: 1.8pt + water, (84, 58), (86, 58.6), ((96, 61), (102, 62.5), (108, 67)))
    // Tunnels and penstocks.
    let tunnel = stroke(paint: water, thickness: 3pt, join: "round")
    path(stroke: tunnel, (28.5, 34.5), (62, 43), (80.5, 58.5))
    path(stroke: tunnel, (120, 73.5), (132, 86))
    plant(81, 58.5)
    plant(132, 86.5)

    // Still-water level, and the head that friction leaves along the tunnel.
    let level = stroke(paint: muted, thickness: 0.5pt, dash: "dotted")
    let head = stroke(paint: accent, thickness: 0.9pt, dash: "dashed")
    segment((36, 22), (92, 22), level)
    segment((28.5, 22), (81, 30), head)
    arrow(89, 22, 30)
    segment((81, 30), (92, 30), level)
    arrow(81, 31, 55.5)

    label(5, 31, [reservoir $V$], color: accent)
    label(91.5, 26, [lost to friction, $R Q abs(Q)$])
    label(83.5, 42.5, [net head $h$], color: ink)
    label(37, 49, [pressure tunnel $Q$], color: accent)
    label(78, 65, [plant $q$, $P$], color: accent, anchor: right)
    label(98, 56.5, [river: water arrives later])
    label(113, 63, [forebay], color: accent)
  })
}

#let cover(title, abstract) = page(footer: none, {
  set par(justify: false, first-line-indent: 0pt)
  v(8mm)
  text(size: 30pt, fill: accent, par(leading: 0.45em, title))
  v(1fr)
  watercourse
  v(1fr)
  line(length: 100%, stroke: 0.6pt + rule)
  v(2mm)
  grid(columns: (30mm, 1fr),
    text(size: 9.5pt, weight: "bold", fill: accent, smallcaps[Abstract]),
    par(justify: true, abstract))
})
