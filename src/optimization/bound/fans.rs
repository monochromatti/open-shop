//! Fewer and shorter rows around one curve.
//!
//! A curve between a flow `q` and a water level bounds `q` by many lines, a
//! fan, with one line for each part of the curve. The mean level over a step is
//! a sum of several columns, and every line repeats it:
//!
//! ```text
//! q − k_i Σ_j a_j x_j ≤ c_i        i = 1, 2, …
//! ```
//!
//! An interior-point solver pays for each coefficient in each iteration. The
//! level therefore becomes a column `u` with one equation, and the lines bound a
//! polygon in the plane of `q` and `u`:
//!
//! ```text
//! u = Σ_j a_j x_j,    q − k_i u ≤ c_i
//! ```
//!
//! A line that is no edge of the polygon follows from the others and is left
//! out. The set of feasible `q` and `x` stays the same. The remaining lines and
//! their multipliers are those of the original rows.

use crate::{Bounds, numerics::accuracy::ROUNDING};

/// `lower ≤ Σ terms ≤ upper`.
#[derive(Clone, Debug)]
pub(super) struct Line {
    pub terms: Vec<(usize, f64)>,
    pub lower: f64,
    pub upper: f64,
}

impl Line {
    pub fn limits(&self) -> bool {
        self.lower.is_finite() || self.upper.is_finite()
    }
}

/// Rewrite `lines` over `count` columns with values in `[0, 1]`. A line that
/// is left out loses its limits. Returns the sums that became columns, which
/// have the numbers `count, count + 1, …`.
pub(super) fn compact(lines: &mut [Line], count: usize) -> Vec<Vec<(usize, f64)>> {
    let columns = |i: usize| lines[i].terms.iter().map(|&(j, _)| j);
    let mut order: Vec<usize> = (0..lines.len()).collect();
    order.sort_by(|&a, &b| columns(a).cmp(columns(b)));
    let fans: Vec<Vec<usize>> = order
        .chunk_by(|&a, &b| columns(a).eq(columns(b)))
        .filter(|fan| fan.len() > 1)
        .map(<[usize]>::to_vec)
        .collect();
    let mut sums = Vec::new();
    for fan in fans {
        let ranges = share(lines, &fan, count, &mut sums);
        if let [first, second] = ranges[..] {
            leave_out(lines, &fan, [first, second]);
        }
    }
    sums
}

/// Replace every sum that all lines of the fan contain, up to a factor, by a
/// column. Returns the ranges of the columns that the lines then have.
fn share(
    lines: &mut [Line],
    fan: &[usize],
    count: usize,
    sums: &mut Vec<Vec<(usize, f64)>>,
) -> Vec<Bounds> {
    let first = lines[fan[0]].terms.clone();
    // Terms whose coefficients have the same ratio in every line.
    let mut parts: Vec<Vec<usize>> = Vec::new();
    for (k, &(_, a)) in first.iter().enumerate() {
        let part = parts.iter_mut().find(|part| {
            let ratio = a / first[part[0]].1;
            fan.iter().map(|&i| &lines[i].terms).all(|terms| {
                let (own, other) = (terms[k].1, terms[part[0]].1);
                (own - ratio * other).abs() <= ROUNDING * own.abs()
            })
        });
        match part {
            Some(part) => part.push(k),
            None => parts.push(vec![k]),
        }
    }
    // A line keeps one term of each part. The equation of a sum has all of
    // them and its column.
    let saved: usize = parts.iter().map(|p| (p.len() - 1) * fan.len()).sum();
    let sizes = parts.iter().map(Vec::len);
    let added: usize = sizes.filter(|&size| size > 1).map(|size| size + 1).sum();
    let unit = Bounds::new(0., 1.);
    if saved <= added {
        return vec![unit; first.len()];
    }
    let mut ranges = Vec::with_capacity(parts.len());
    // For each part its column, the term that gives its coefficient, and the
    // factor between them.
    let mut kept = Vec::with_capacity(parts.len());
    for part in &parts {
        let lead = first[part[0]];
        if part.len() == 1 {
            ranges.push(unit);
            kept.push((lead.0, part[0], 1.));
            continue;
        }
        let terms = part.iter().map(|&k| first[k]);
        let largest = terms.clone().fold(0., |m: f64, (_, a)| m.max(a.abs()));
        let sum: Vec<_> = terms.map(|(j, a)| (j, a / largest)).collect();
        ranges.push(Bounds::new(
            sum.iter().map(|&(_, a)| a.min(0.)).sum(),
            sum.iter().map(|&(_, a)| a.max(0.)).sum(),
        ));
        kept.push((count + sums.len(), part[0], largest / lead.1));
        sums.push(sum);
    }
    for &i in fan {
        let terms = kept.iter();
        let terms = terms.map(|&(j, k, factor)| (j, factor * lines[i].terms[k].1));
        lines[i].terms = terms.collect();
    }
    ranges
}

/// Corner of a polygon, and the limit that forms the edge from there to the
/// next: a line, and whether its upper limit.
struct Corner {
    at: (f64, f64),
    edge: Option<(usize, bool)>,
}

/// Remove the limits of the lines that are no edge of the polygon which all of
/// them leave of the rectangle `x` by `y`.
fn leave_out(lines: &mut [Line], fan: &[usize], [x, y]: [Bounds; 2]) {
    let rectangle = [
        (x.min, y.min),
        (x.max, y.min),
        (x.max, y.max),
        (x.min, y.max),
    ];
    let mut corners: Vec<_> = rectangle.map(|at| Corner { at, edge: None }).into();
    for &i in fan {
        let Line {
            ref terms,
            lower,
            upper,
        } = lines[i];
        for (above, limit) in [(true, upper), (false, lower)] {
            if !limit.is_finite() {
                continue;
            }
            let excess = |(p, q): (f64, f64)| {
                let excess = terms[0].1 * p + terms[1].1 * q - limit;
                if above { excess } else { -excess }
            };
            let mut next = Vec::with_capacity(corners.len() + 1);
            for (k, &Corner { at: from, edge }) in corners.iter().enumerate() {
                let to = corners[(k + 1) % corners.len()].at;
                let (e, f) = (excess(from), excess(to));
                if e <= 0. {
                    next.push(Corner { at: from, edge });
                }
                if (e <= 0.) != (f <= 0.) {
                    let share = e / (e - f);
                    next.push(Corner {
                        at: (
                            from.0 + share * (to.0 - from.0),
                            from.1 + share * (to.1 - from.1),
                        ),
                        // The new edge starts where the old one leaves.
                        edge: if e <= 0. { Some((i, above)) } else { edge },
                    });
                }
            }
            corners = next;
        }
    }
    // Rounding decides which lines bound a polygon without area.
    let doubled_area: f64 = (0..corners.len())
        .map(|k| {
            let (p, q) = (corners[k].at, corners[(k + 1) % corners.len()].at);
            p.0 * q.1 - p.1 * q.0
        })
        .sum();
    if doubled_area <= f64::EPSILON.sqrt() {
        return;
    }
    let edge = |side| corners.iter().any(|corner| corner.edge == Some(side));
    for &i in fan {
        if !edge((i, true)) {
            lines[i].upper = f64::INFINITY;
        }
        if !edge((i, false)) {
            lines[i].lower = f64::NEG_INFINITY;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_fan_of_lines_keeps_its_feasible_points_in_fewer_coefficients() {
        // Tangents and chords of a concave outflow of the mean of three levels,
        // and a second fan that only repeats two columns.
        let mean = [0.2, 0.5, 0.3];
        let tangent = |at: f64| (0.5 / at.sqrt(), 0.5 * at.sqrt());
        let mut lines: Vec<Line> = (1..=20)
            .map(|k| {
                let (slope, constant) = tangent(f64::from(k) / 20.);
                let levels = mean.iter().enumerate().map(|(j, a)| (j + 1, -slope * a));
                Line {
                    terms: std::iter::once((0, 1.)).chain(levels).collect(),
                    lower: f64::NEG_INFINITY,
                    // Every other line lies above the curve.
                    upper: constant + f64::from(k % 2),
                }
            })
            .collect();
        for limit in [0.9, 1.4, 5.] {
            lines.push(Line {
                terms: vec![(0, 1.), (1, 1.)],
                lower: -limit,
                upper: limit,
            });
        }
        let before = lines.clone();
        let size = |lines: &[Line]| -> usize {
            let limits = lines.iter().filter(|line| line.limits());
            limits.map(|line| line.terms.len()).sum()
        };
        let sums = compact(&mut lines, 4);
        assert_eq!(sums.len(), 1);
        assert_eq!(lines.iter().filter(|line| line.limits()).count(), 10 + 1);
        assert!(size(&lines) + sums[0].len() < size(&before) / 3);

        let value = |terms: &[(usize, f64)], x: &[f64]| -> f64 {
            terms.iter().map(|&(j, a)| a * x[j]).sum()
        };
        let obeyed = |lines: &[Line], x: &[f64]| {
            let mut values = lines.iter().map(|line| (line, value(&line.terms, x)));
            values.all(|(line, v)| line.lower <= v + 1e-12 && v <= line.upper + 1e-12)
        };
        let (mut inside, steps) = (0, 8);
        for number in 0..(steps + 1_usize).pow(4) {
            let digit = |k| number / (steps + 1_usize).pow(k) % (steps + 1);
            let mut x: Vec<f64> = (0..4).map(|k| digit(k) as f64 / steps as f64).collect();
            let expected = obeyed(&before, &x);
            x.push(value(&sums[0], &x));
            assert_eq!(obeyed(&lines, &x), expected, "{x:?}");
            inside += usize::from(expected);
        }
        assert!(inside > 100);
    }
}
