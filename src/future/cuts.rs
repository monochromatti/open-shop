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
//! side above the mean of `R + 1` spread samples. From there, each side has a neighbour
//! across every ridge of `R` samples: the plane is turned about the ridge until it meets the
//! next sample.
use crate::{Error, PriceSlice, StorageCoefficient, TerminalValueGroup, WaterValueCut};
use nalgebra::{DMatrix, DVector};
use std::collections::{BTreeMap, BTreeSet};

/// Samples in a common plane have several divisions into sides. Moving the incomes by
/// about this share of their range chooses one.
const SEPARATION: f64 = 1e-8;
/// Relative error of a plane through scaled samples.
const COPLANAR: f64 = 1e-10;
/// Rounding of an income above a plane, far below `SEPARATION`: a first side that only
/// nearly lies on top has neighbours that do not close around the samples.
const ROUNDING: f64 = 1e-13;
/// More than any grid of 3000 samples in up to five reservoirs needs.
const MAX_SIDES: usize = 100_000;

/// Volumes of some reservoirs at which incomes are computed.
#[derive(Clone, Debug)]
pub struct StorageSamples {
    pub(super) reservoirs: Vec<String>,
    /// By sample and reservoir, m³.
    pub(super) volumes: Vec<Vec<f64>>,
    pub(super) transit_to: BTreeMap<String, String>,
}

/// The value of water as cuts through samples of the income to go.
#[derive(Clone, Debug)]
pub struct SampledIncome {
    /// For [`crate::ScheduleCase::terminal_values`].
    pub value: TerminalValueGroup,
    /// How far each sample lies below the cuts, in the case currency. A large excess
    /// means that the income is not concave there, and that cuts cannot represent it.
    pub excess: Vec<f64>,
}

impl StorageSamples {
    /// `volumes` holds the volumes of all `reservoirs` in m³ for each sample. The cuts
    /// continue linearly beyond the samples, where they say nothing about the income, so
    /// sample the whole range that can be reached. `transit_to` names for a river the
    /// sampled reservoir that its water will reach, as in [`TerminalValueGroup::transit_to`].
    pub fn new(
        reservoirs: Vec<String>,
        volumes: Vec<Vec<f64>>,
        transit_to: BTreeMap<String, String>,
    ) -> Result<Self, Error> {
        let samples = Self {
            reservoirs,
            volumes,
            transit_to,
        };
        let size = samples.reservoirs.len();
        if size == 0 || samples.reservoirs.iter().collect::<BTreeSet<_>>().len() != size {
            return Err(samples.invalid("expected different reservoirs"));
        }
        if samples.volumes.iter().any(|v| v.len() != size) {
            return Err(samples.invalid("expected the volumes of all reservoirs for each sample"));
        }
        if samples.volumes.iter().flatten().any(|x| !x.is_finite()) {
            return Err(samples.invalid("volumes must be finite"));
        }
        if let Some((river, lake)) =
            (samples.transit_to.iter()).find(|(_, lake)| !samples.reservoirs.contains(lake))
        {
            return Err(Error::Input(format!(
                "{lake} receives water from {river}, but has no samples"
            )));
        }
        Points::new(&samples.volumes, &vec![0.; samples.volumes.len()])
            .and_then(|points| points.spanning())
            .ok_or_else(|| {
                samples.invalid("expected at least two volumes of each reservoir, not in a line")
            })?;
        Ok(samples)
    }

    /// The least concave function of the volumes that is nowhere below the incomes.
    ///
    /// `incomes` holds one for each sample, for example averages of
    /// [`crate::ObjectiveComponents::income_to_go`] over what the next day may bring. The
    /// cuts approximate the income between the samples and do not bound it. A volume
    /// without a feasible schedule must not be left out: the cuts would give it a finite
    /// income.
    pub fn value(&self, incomes: &[f64]) -> Result<SampledIncome, Error> {
        if incomes.len() != self.volumes.len() || incomes.iter().any(|x| !x.is_finite()) {
            return Err(self.invalid("expected a finite income for each sample"));
        }
        let points = Points::new(&self.volumes, incomes).expect("the samples span the volumes");
        let planes = (points.sides())
            .ok_or_else(|| self.invalid("too many samples to find the cuts; use fewer volumes"))?;
        // By plane and sample.
        let heights: Vec<Vec<f64>> = (planes.iter())
            .map(|p| points.points.iter().map(|x| p.dot(x)).collect())
            .collect();
        let excess = (points.incomes.iter().enumerate())
            .map(|(n, w)| {
                let least = heights.iter().map(|h| h[n]).fold(f64::INFINITY, f64::min);
                let excess = least - w;
                if excess > SEPARATION {
                    excess * points.unit
                } else {
                    0.
                }
            })
            .collect();
        let cuts = (planes.iter().zip(&heights))
            .map(|(plane, height)| {
                // State a cut at a sample that it passes through, to keep small numbers.
                let gap = |n: usize| height[n] - points.incomes[n];
                let n = (0..incomes.len())
                    .min_by(|&a, &b| gap(a).total_cmp(&gap(b)))
                    .unwrap();
                let storage = self.reservoirs.iter().enumerate().map(|(r, name)| {
                    let slope = plane[r + 1] * points.unit / points.ranges[r];
                    let coefficient =
                        StorageCoefficient::per_cubic_metre(self.volumes[n][r], slope);
                    (name.clone(), coefficient)
                });
                WaterValueCut {
                    rhs: incomes[n],
                    storage: storage.collect(),
                    inflow_per_mm3: BTreeMap::new(),
                }
            })
            .collect();
        Ok(SampledIncome {
            value: TerminalValueGroup {
                name: "income of the days ahead".into(),
                slices: vec![PriceSlice { price: None, cuts }],
                transit_to: self.transit_to.clone(),
            },
            excess,
        })
    }

    /// The samples with water added to each reservoir, m³.
    pub(super) fn with_more(&self, water: &[f64]) -> Self {
        let mut samples = self.clone();
        for volumes in &mut samples.volumes {
            volumes.iter_mut().zip(water).for_each(|(v, w)| *v += w);
        }
        samples
    }

    fn invalid(&self, message: &str) -> Error {
        Error::Input(format!(
            "samples of {}: {message}",
            self.reservoirs.join(", ")
        ))
    }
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
struct Points {
    points: Vec<DVector<f64>>,
    incomes: Vec<f64>,
    /// Incomes moved apart, which decide where the sides lie.
    separated: Vec<f64>,
    ranges: Vec<f64>,
    unit: f64,
}

impl Points {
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
    fn weights(&self, side: &[usize]) -> Option<DMatrix<f64>> {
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
            .filter(|&n| above(n) > ROUNDING)
    }

    fn plane(&self, weights: &DMatrix<f64>, side: &[usize], incomes: &[f64]) -> DVector<f64> {
        weights * DVector::from_iterator(side.len(), side.iter().map(|&n| incomes[n]))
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
            let weights = self.weights(&side)?;
            let plane = self.plane(&weights, &side, &self.separated);
            let Some(entering) = self.highest(&plane).filter(|n| !side.contains(n)) else {
                return Some(side);
            };
            let of_target = weights.tr_mul(&target);
            let of_entering = weights.tr_mul(&self.points[entering]);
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
            let weights = self.weights(&side)?;
            let plane = self.plane(&weights, &side, &self.incomes);
            if planes
                .iter()
                .all(|p| (p - &plane).amax() > 10. * SEPARATION)
            {
                planes.push(plane);
            }
            let plane = self.plane(&weights, &side, &self.separated);
            for i in 0..side.len() {
                // This function is 1 at sample i and 0 on the ridge through the others.
                let across = weights.column(i);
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
                if self.weights(&neighbour).is_some() && seen.insert(neighbour.clone()) {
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

    fn sample(volumes: Vec<Vec<f64>>) -> Result<StorageSamples, Error> {
        let names = (0..volumes[0].len()).map(|r| format!("Lake {r}"));
        StorageSamples::new(names.collect(), volumes, BTreeMap::new())
    }

    /// All combinations of the same volumes in several reservoirs.
    fn grid(size: usize, of_each: &[f64]) -> Vec<Vec<f64>> {
        (0..size).fold(vec![vec![]], |points: Vec<Vec<f64>>, _| {
            (points.iter())
                .flat_map(|p| of_each.iter().map(|v| [p.as_slice(), &[*v]].concat()))
                .collect()
        })
    }

    fn cuts(found: &SampledIncome) -> &[WaterValueCut] {
        &found.value.slices[0].cuts
    }

    fn value(found: &SampledIncome, v: &[f64]) -> f64 {
        let cut = |c: &WaterValueCut| {
            v.iter().enumerate().fold(c.rhs, |sum, (r, v)| {
                let (reference, slope) = c.storage[&format!("Lake {r}")].in_cubic_metres();
                sum + slope * (v - reference)
            })
        };
        cuts(found).iter().map(cut).fold(f64::INFINITY, f64::min)
    }

    #[test]
    fn one_reservoir_gets_the_upper_side_of_the_samples() {
        // The slope rises after 2 Mm³, so the line from 1 to 3 Mm³ passes above.
        let samples = sample(grid(1, &[0., 1e6, 2e6, 3e6])).unwrap();
        let found = samples.value(&[0., 40e3, 45e3, 70e3]).unwrap();
        let slopes = cuts(&found)
            .iter()
            .map(|c| c.storage["Lake 0"].value_per_mm3);
        for (slope, expected) in slopes.zip([40e3, 15e3]) {
            assert!((slope - expected).abs() < 1e-6 * expected);
        }
        assert_eq!(cuts(&found).len(), 2);
        for (excess, expected) in found.excess.iter().zip([0., 0., 10e3, 0.]) {
            assert!((excess - expected).abs() < 1e-3);
        }
    }

    #[test]
    fn cuts_of_several_reservoirs_are_tight_at_concave_samples() {
        for size in [2, 3] {
            let points = grid(size, &[0., 3e5, 5e5, 1e6]);
            // Jointly concave, and linear in some directions, so that many samples share planes.
            let income = |v: &[f64]| {
                let sum: f64 = v.iter().sum();
                1e3 * (sum / 1e5).sqrt() + (0.01 * v[0]).min(4e3) + 1e9
            };
            let incomes: Vec<_> = points.iter().map(|p| income(p)).collect();
            let found = sample(points.clone()).unwrap().value(&incomes).unwrap();
            for (point, income) in points.iter().zip(&incomes) {
                let error = value(&found, point) - income;
                assert!(error.abs() < 1e-3, "{point:?}: {error}");
            }
            assert!(found.excess.iter().all(|e| *e == 0.));
            // Between samples the cuts stay below a concave income.
            let middle = vec![4e5; size];
            assert!(value(&found, &middle) <= income(&middle) + 1e-3);
        }
    }

    #[test]
    fn large_grids_have_few_cuts_where_the_income_is_flat() {
        for (size, levels) in [(2, 45), (3, 7), (3, 12), (3, 13), (4, 4), (4, 5), (4, 6)] {
            let of_each: Vec<_> = (0..levels)
                .map(|n| f64::from(n) * 1e6 / f64::from(levels - 1))
                .collect();
            let points = grid(size, &of_each);
            let samples = sample(points.clone()).unwrap();
            for (most, slope, count) in [(2e6_f64, 0., 1), (1e9, 0.1, 1), (1e6, 0.1, 2)] {
                let income = |p: &Vec<f64>| slope * p.iter().sum::<f64>().min(most);
                let incomes: Vec<_> = points.iter().map(income).collect();
                let found = samples.value(&incomes).unwrap();
                assert_eq!(cuts(&found).len(), count, "{size} {levels} {most}");
                assert!(found.excess.iter().all(|e| *e < 1e-3));
            }
        }
    }

    #[test]
    fn malformed_samples_are_refused() {
        let refused = |found: Result<StorageSamples, Error>| {
            assert!(matches!(found, Err(Error::Input(_))), "{found:?}");
        };
        // Two reservoirs that always change together, and others.
        for volumes in [
            vec![vec![0.]],
            vec![vec![1.], vec![1.]],
            vec![vec![0., 0.], vec![1.]],
            vec![vec![0.], vec![f64::NAN]],
            vec![vec![0., 0.], vec![1., 1.], vec![2., 2.]],
        ] {
            refused(sample(volumes));
        }
        let new = |names: &[&str], transit: &[(&str, &str)]| {
            let text = |s: &str| s.to_string();
            StorageSamples::new(
                names.iter().map(|s| text(s)).collect(),
                grid(names.len(), &[0., 1.]),
                transit.iter().map(|(a, b)| (text(a), text(b))).collect(),
            )
        };
        refused(new(&["A", "A"], &[]));
        refused(new(&["A"], &[("River", "B")]));
        let samples = new(&["A"], &[("River", "A")]).unwrap();
        assert!(samples.value(&[1.]).is_err());
        assert!(samples.value(&[1., f64::NEG_INFINITY]).is_err());
    }
}
