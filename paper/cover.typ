// First page: the title and abstract over a section through a watercourse.
#import "style.typ": accent

#let ridge = rgb("#f3f6f7")
#let rock = rgb("#e4eaed")
#let water = rgb("#9fc0cf")

// A lake feeds a plant through a tunnel. A river leads on to a small forebay
// and a second plant at a lower lake. Coordinates in mm on an A4 page.
#let watercourse = {
  let at(p) = (p.at(0) * 1mm, p.at(1) * 1mm)
  // Points make straight lines, and triples of points Bézier curves.
  let path(fill: none, stroke: none, start, ..parts) = place(top + left, curve(
    fill: fill,
    stroke: stroke,
    curve.move(at(start)),
    ..parts.pos().map(p => {
      if type(p.first()) == array { curve.cubic(..p.map(at)) } else { curve.line(at(p)) }
    }),
  ))
  let plant(x, y) = place(top + left, dx: (x - 1.7) * 1mm, dy: (y - 1.7) * 1mm,
    circle(radius: 1.7mm, fill: accent))

  path(fill: ridge,
    (0, 92), ((22, 86), (30, 104), (48, 100)), ((74, 94), (84, 70), (108, 74)),
    ((136, 79), (146, 122), (168, 130)), ((184, 135), (196, 128), (210, 131)),
    (210, 298), (0, 298))
  // The ground covers the lakes up to their beds.
  path(fill: water, (0, 114), (66, 114), (66, 142), (0, 142))
  path(fill: water, (142, 171), (170, 171), (170, 184), (142, 184))
  path(fill: water, (182, 200), (210, 200), (210, 214), (182, 214))
  path(fill: rock,
    (0, 136), ((18, 140), (36, 137), (44, 126)), ((52, 114), (58, 99), (70, 98)),
    ((90, 97), (98, 140), (118, 156)), ((130, 161), (138, 164), (145, 171)),
    ((150, 179), (158, 181), (164, 180)), (167, 168.5), (170, 168.5),
    ((175, 180), (178, 196), (186, 201)), ((193, 208), (202, 209), (210, 209)),
    (210, 298), (0, 298))
  path(stroke: 1.6pt + water, (117, 155.6), ((130, 161), (138, 164), (145, 171)))
  let tunnel = stroke(paint: water, thickness: 2.2pt, join: "round")
  path(stroke: tunnel, (41, 129.5), (92, 142), (117, 156))
  path(stroke: tunnel, (161, 180.3), (180, 198))
  plant(117, 156)
  plant(180, 198)
}

#let cover(title, abstract) = page(footer: none, background: watercourse, {
  set par(justify: false, first-line-indent: 0pt)
  v(8mm)
  text(size: 30pt, fill: accent, par(leading: 0.45em, title))
  v(1fr)
  par(justify: true, abstract)
})
