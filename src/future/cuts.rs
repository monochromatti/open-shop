//! Cuts through sampled incomes.
//!
//! The least concave function that is nowhere below the samples `(V_n, w_n)` is
//!
//! ```text
//! W(V) = max { Σ λ_n w_n : Σ λ_n V_n = V, Σ λ_n = 1, λ ≥ 0 }
//!      = min { a + mᵀV : a + mᵀV_n ≥ w_n for all n }.
//! ```
//!
//! Its graph is the upper side of the convex hull of the samples, and each side is a cut.
//! With `R` reservoirs a side passes through `R + 1` samples. The simplex method finds the
//! side above the mean volume. From there, each side has a neighbour across every ridge of
//! `R` samples: the plane is turned about the ridge until it meets the next sample.
use crate::terminal::CUBIC_METRES_PER_MM3;
use crate::{Error, StorageCoefficient, WaterValueCut};
use nalgebra::{DMatrix, DVector};
use std::collections::{BTreeMap, BTreeSet};

/// Samples in a common plane have several divisions into sides. Moving the incomes by
/// about this share of their range chooses one.
const SEPARATION: f64 = 1e-8;
/// Relative error of a plane through scaled samples.
const COPLANAR: f64 = 1e-10;
const MAX_SIDES: usize = 20_000;

/// Cuts through samples of the income to go.
#[derive(Clone, Debug)]
pub struct SampledIncome {
    pub cuts: Vec<WaterValueCut>,
    /// How far each sample lies below the cuts, in the case currency. A large excess
    /// means that the income is not concave there, and that cuts cannot represent it.
    pub excess: Vec<f64>,
}

/// The least concave function of the volumes that is nowhere below the sampled incomes.
///
/// `volumes` holds the volumes of all `reservoirs` in m³ for each sample. `incomes` are, for
/// example, averages of [`crate::ObjectiveComponents::income_to_go`] over what the next
/// day may bring. The cuts continue linearly beyond the samples, where they say nothing
/// about the income, so sample the whole range that can be reached. They approximate the
/// income between the samples and do not bound it. A volume without a feasible schedule
/// must not be left out: the cuts would give it a finite income.
pub fn cuts_from_incomes(
    reservoirs: &[String],
    volumes: &[Vec<f64>],
    incomes: &[f64],
) -> Result<SampledIncome, Error> {
    let names = reservoirs.join(", ");
    let invalid = |s: &str| Error::Input(format!("cuts for {names}: {s}"));
    let size = reservoirs.len();
    if size == 0 || reservoirs.iter().collect::<BTreeSet<_>>().len() != size {
        return Err(invalid("expected different reservoirs"));
    }
    if volumes.len() != incomes.len() || volumes.iter().any(|v| v.len() != size) {
        return Err(invalid(
            "expected an income and all volumes for each sample",
        ));
    }
    if (volumes.iter().flatten().chain(incomes)).any(|x| !x.is_finite()) {
        return Err(invalid("volumes and incomes must be finite"));
    }
    let samples = Samples::new(volumes, incomes)
        .ok_or_else(|| invalid("expected at least two volumes of each reservoir, not in a line"))?;
    let planes = samples
        .sides()
        .ok_or_else(|| invalid("too many samples to find the cuts; use fewer volumes"))?;
    let heights: Vec<Vec<f64>> = (planes.iter())
        .map(|p| samples.points.iter().map(|x| p.dot(x)).collect())
        .collect();
    let excess = (samples.incomes.iter().enumerate())
        .map(|(n, w)| {
            let least = heights.iter().map(|h| h[n]).fold(f64::INFINITY, f64::min);
            let excess = least - w;
            if excess > SEPARATION {
                excess * samples.unit
            } else {
                0.
            }
        })
        .collect();
    let cuts = (planes.iter().zip(&heights))
        .map(|(plane, height)| {
            // State a cut at a sample that it passes through, to keep small numbers.
            let gap = |n: usize| height[n] - samples.incomes[n];
            let n = (0..volumes.len())
                .min_by(|&a, &b| gap(a).total_cmp(&gap(b)))
                .unwrap();
            let storage = reservoirs.iter().enumerate().map(|(r, name)| {
                let coefficient = StorageCoefficient {
                    reference_mm3: volumes[n][r] / CUBIC_METRES_PER_MM3,
                    value_per_mm3: plane[r + 1] * samples.unit / samples.ranges[r]
                        * CUBIC_METRES_PER_MM3,
                };
                (name.clone(), coefficient)
            });
            WaterValueCut {
                rhs: incomes[n],
                storage: storage.collect(),
                inflow_per_mm3: BTreeMap::new(),
            }
        })
        .collect();
    Ok(SampledIncome { cuts, excess })
}

/// A number between 0 and 1 without any pattern over successive `n`, by the splitmix64
/// generator. A regular sequence would be linear along the rows of a grid, and leave the
/// samples of a plane in a plane.
fn scattered(n: usize) -> f64 {
    let mut x = (n as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    (x ^ (x >> 31)) as f64 / u64::MAX as f64
}

/// Samples with volumes and incomes between 0 and 1. A point is `(1, V_1, …, V_R)`, and a
/// plane its coefficients.
struct Samples {
    points: Vec<DVector<f64>>,
    incomes: Vec<f64>,
    /// Incomes moved apart, which decide where the sides lie.
    separated: Vec<f64>,
    ranges: Vec<f64>,
    unit: f64,
}

impl Samples {
    fn new(volumes: &[Vec<f64>], incomes: &[f64]) -> Option<Self> {
        let range = |values: &mut dyn Iterator<Item = f64>| {
            values.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| {
                (a.min(v), b.max(v))
            })
        };
        let size = volumes.first()?.len();
        let spans: Vec<_> = (0..size)
            .map(|r| range(&mut volumes.iter().map(|v| v[r])))
            .collect();
        if spans.iter().any(|(a, b)| a >= b) {
            return None;
        }
        let point = |v: &Vec<f64>| {
            let scaled = v.iter().zip(&spans).map(|(v, (a, b))| (v - a) / (b - a));
            DVector::from_iterator(size + 1, std::iter::once(1.).chain(scaled))
        };
        let (least, most) = range(&mut incomes.iter().copied());
        let unit = if most > least { most - least } else { 1. };
        let incomes: Vec<_> = incomes.iter().map(|w| (w - least) / unit).collect();
        let separated = (incomes.iter().enumerate())
            .map(|(n, w)| w + SEPARATION * scattered(n))
            .collect();
        let points: Vec<_> = volumes.iter().map(point).collect();
        Some(Self {
            points,
            incomes,
            separated,
            ranges: spans.iter().map(|(a, b)| b - a).collect(),
            unit,
        })
    }

    /// The inverse of the matrix whose rows are the points of a side. Its columns are the
    /// linear functions that are 1 at one point of the side and 0 at the others.
    fn shares(&self, side: &[usize]) -> Option<DMatrix<f64>> {
        let size = side.len();
        let rows = DMatrix::from_fn(size, size, |i, j| self.points[side[i]][j]);
        rows.try_inverse()
            .filter(|m| m.iter().all(|x| x.is_finite()))
    }

    /// The sample that is highest above a plane, if any.
    fn highest(&self, plane: &DVector<f64>) -> Option<usize> {
        let above = |n: usize| self.separated[n] - plane.dot(&self.points[n]);
        (0..self.points.len())
            .max_by(|&a, &b| above(a).total_cmp(&above(b)))
            .filter(|&n| above(n) > COPLANAR)
    }

    fn plane(&self, shares: &DMatrix<f64>, side: &[usize], incomes: &[f64]) -> DVector<f64> {
        shares * DVector::from_iterator(side.len(), side.iter().map(|&n| incomes[n]))
    }

    /// Samples whose volumes span the space, chosen far apart.
    fn spanning(&self) -> Option<Vec<usize>> {
        let mut rest = self.points.clone();
        let mut side = Vec::new();
        for _ in 0..self.points[0].len() {
            let n = (0..rest.len()).max_by(|&a, &b| rest[a].norm().total_cmp(&rest[b].norm()))?;
            let direction = rest[n].clone().try_normalize(1e-6)?;
            for point in &mut rest {
                *point -= &direction * direction.dot(point);
            }
            side.push(n);
        }
        Some(side)
    }

    /// The side above the mean of the spanning samples, by the simplex method.
    fn first(&self) -> Option<Vec<usize>> {
        let mut side = self.spanning()?;
        let mut target = DVector::zeros(side.len());
        for &n in &side {
            target += &self.points[n] / side.len() as f64;
        }
        for _ in 0..MAX_SIDES {
            let shares = self.shares(&side)?;
            let plane = self.plane(&shares, &side, &self.separated);
            let Some(entering) = self.highest(&plane) else {
                return Some(side);
            };
            let of_target = shares.tr_mul(&target);
            let of_entering = shares.tr_mul(&self.points[entering]);
            let leaving = (0..side.len())
                .filter(|&i| of_entering[i] > COPLANAR)
                .min_by(|&a, &b| {
                    let step = |i: usize| of_target[i] / of_entering[i];
                    step(a).total_cmp(&step(b))
                })?;
            side[leaving] = entering;
        }
        None
    }

    /// The different planes of all sides.
    fn sides(&self) -> Option<Vec<DVector<f64>>> {
        let mut first = self.first()?;
        first.sort_unstable();
        let mut seen = BTreeSet::from([first.clone()]);
        let mut open = vec![first];
        let mut planes: Vec<DVector<f64>> = Vec::new();
        while let Some(side) = open.pop() {
            let shares = self.shares(&side)?;
            let plane = self.plane(&shares, &side, &self.incomes);
            if planes
                .iter()
                .all(|p| (p - &plane).amax() > 10. * SEPARATION)
            {
                planes.push(plane);
            }
            let plane = self.plane(&shares, &side, &self.separated);
            for i in 0..side.len() {
                // This function is 1 at sample i and 0 on the ridge through the others.
                let across = shares.column(i);
                let next = (0..self.points.len())
                    .filter_map(|n| {
                        let distance = -across.dot(&self.points[n]);
                        let height = plane.dot(&self.points[n]) - self.separated[n];
                        (distance > 1e-9).then_some((height / distance, n))
                    })
                    .min_by(|a, b| a.0.total_cmp(&b.0));
                let Some((_, n)) = next else { continue };
                let mut neighbour = side.clone();
                neighbour[i] = n;
                neighbour.sort_unstable();
                if self.shares(&neighbour).is_some() && seen.insert(neighbour.clone()) {
                    open.push(neighbour);
                }
            }
            if seen.len() > MAX_SIDES {
                return None;
            }
        }
        // In order of falling slope for one reservoir, and always the same.
        planes.sort_by(|a, b| {
            let order = a.iter().zip(b.iter()).skip(1).map(|(a, b)| b.total_cmp(a));
            order.fold(std::cmp::Ordering::Equal, |x, y| x.then(y))
        });
        Some(planes)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn value(cuts: &[WaterValueCut], names: &[String], v: &[f64]) -> f64 {
        let cut = |c: &WaterValueCut| {
            names.iter().zip(v).fold(c.rhs, |sum, (name, v)| {
                let s = c.storage[name];
                sum + s.value_per_mm3 * (v / 1e6 - s.reference_mm3)
            })
        };
        cuts.iter().map(cut).fold(f64::INFINITY, f64::min)
    }

    #[test]
    fn one_reservoir_gets_the_upper_side_of_the_samples() {
        let names = ["Lake".to_string()];
        // The slope rises after 2 Mm³, so the line from 1 to 3 Mm³ passes above.
        let volumes = [0., 1e6, 2e6, 3e6].map(|v| vec![v]);
        let found = cuts_from_incomes(&names, &volumes, &[0., 40e3, 45e3, 70e3]).unwrap();
        let slopes = found.cuts.iter().map(|c| c.storage["Lake"].value_per_mm3);
        for (slope, expected) in slopes.zip([40e3, 15e3]) {
            assert!((slope - expected).abs() < 1e-6 * expected);
        }
        assert_eq!(found.cuts.len(), 2);
        for (excess, expected) in found.excess.iter().zip([0., 0., 10e3, 0.]) {
            assert!((excess - expected).abs() < 1e-3);
        }
    }

    #[test]
    fn cuts_of_two_and_three_reservoirs_are_tight_at_concave_samples() {
        for size in [2, 3] {
            let names: Vec<_> = (0..size).map(|r| format!("Lake {r}")).collect();
            let mut points = vec![vec![]];
            for _ in 0..size {
                points = (points.iter())
                    .flat_map(|p: &Vec<f64>| {
                        [0., 3e5, 5e5, 1e6].map(|v| [p.as_slice(), &[v]].concat())
                    })
                    .collect();
            }
            // Jointly concave, and linear in some directions, so that many samples share planes.
            let income = |v: &[f64]| {
                let sum: f64 = v.iter().sum();
                1e3 * (sum / 1e5).sqrt() + (0.01 * v[0]).min(4e3) + 1e9
            };
            let incomes: Vec<_> = points.iter().map(|p| income(p)).collect();
            let found = cuts_from_incomes(&names, &points, &incomes).unwrap();
            for (point, income) in points.iter().zip(&incomes) {
                let error = value(&found.cuts, &names, point) - income;
                assert!(error.abs() < 1e-3, "{point:?}: {error}");
            }
            assert!(found.excess.iter().all(|e| *e == 0.));
            // Between samples the cuts stay below a concave income.
            let middle = vec![4e5; size];
            assert!(value(&found.cuts, &names, &middle) <= income(&middle) + 1e-3);
        }
    }

    #[test]
    fn a_common_plane_is_one_cut() {
        let names = ["A".to_string(), "B".to_string()];
        let points: Vec<_> = (0..9)
            .map(|k| vec![(k % 3) as f64, (k / 3) as f64])
            .collect();
        let incomes: Vec<_> = points.iter().map(|p| 2. * p[0] - p[1]).collect();
        let found = cuts_from_incomes(&names, &points, &incomes).unwrap();
        assert_eq!(found.cuts.len(), 1);
    }

    #[test]
    fn flat_parts_of_large_grids_are_few_cuts() {
        for (size, levels) in [(3, 7), (4, 4)] {
            let names: Vec<_> = (0..size).map(|r| format!("Lake {r}")).collect();
            let volume = |n: usize, r: u32| {
                (n / usize::pow(levels, r) % levels) as f64 * 1e6 / (levels - 1) as f64
            };
            let points: Vec<Vec<f64>> = (0..levels.pow(size))
                .map(|n| (0..size).map(|r| volume(n, r)).collect())
                .collect();
            let incomes: Vec<_> = (points.iter())
                .map(|p| 0.1 * p.iter().sum::<f64>().min(2e6))
                .collect();
            let found = cuts_from_incomes(&names, &points, &incomes).unwrap();
            assert_eq!(found.cuts.len(), 2);
        }
    }

    #[test]
    fn malformed_samples_are_refused() {
        let lake = ["Lake".to_string()];
        let both = ["A".to_string(), "B".to_string()];
        for (names, volumes, incomes) in [
            (&lake[..], vec![vec![0.]], vec![1.]),
            (&lake, vec![vec![0.], vec![1.]], vec![1.]),
            (&lake, vec![vec![1.], vec![1.]], vec![1., 2.]),
            (&lake, vec![vec![0.], vec![1.]], vec![1., f64::NEG_INFINITY]),
            // Two reservoirs that always change together.
            (
                &both,
                vec![vec![0., 0.], vec![1., 1.], vec![2., 2.]],
                vec![1., 2., 3.],
            ),
        ] {
            let found = cuts_from_incomes(names, &volumes, &incomes);
            assert!(matches!(found, Err(Error::Input(_))), "{volumes:?}");
        }
    }
}
