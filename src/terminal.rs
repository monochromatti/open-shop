//! Concave terminal income in the joint storage of a group of reservoirs.
//! External cut tables use Mm³. Prepared slopes and hydraulic states use m³.
use crate::{Error, ScheduleCase, operation::data::OperatingData};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

const WEEK: f64 = 168.;
const CUBIC_METRES_PER_MM3: f64 = 1e6;

/// A single continuation value shared by a disjoint set of reservoirs.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TerminalValueGroup {
    pub name: String,
    /// One price-independent slice or strictly increasing price levels.
    pub slices: Vec<PriceSlice>,
    /// River name to the reservoir that its water will reach. The cuts then value the
    /// water still in the river together with the water in that reservoir. Omit a river
    /// to retain its own water value.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub transit_to: BTreeMap<String, String>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PriceSlice {
    /// Currency/MWh. Required for multiple slices.
    #[serde(default)]
    pub price: Option<f64>,
    pub cuts: Vec<WaterValueCut>,
}

/// Affine upper bound on future income, in the case currency.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct WaterValueCut {
    pub rhs: f64,
    /// Every cut in a group must name the same reservoirs.
    pub storage: BTreeMap<String, StorageCoefficient>,
    /// Currency/Mm³ of last-week natural inflow, by receiving reservoir.
    /// Inflow reference offsets are assumed to be included in rhs.
    #[serde(default)]
    pub inflow_per_mm3: BTreeMap<String, f64>,
}

#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StorageCoefficient {
    /// Zero when the reference has already been absorbed into rhs.
    #[serde(default)]
    pub reference_mm3: f64,
    pub value_per_mm3: f64,
}

/// Absolute income and active cuts. Only the change enters the objective.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct TerminalIncome {
    pub group: String,
    pub end_value: f64,
    pub change: f64,
    pub binding: Vec<BindingCut>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct BindingCut {
    pub price: Option<f64>,
    pub weight: f64,
    /// Zero-based within this price slice. First minimizer at ties.
    pub index: usize,
}

/// Cuts through samples of the income to go from one reservoir.
#[derive(Clone, Debug)]
pub struct SampledIncome {
    /// In order of increasing volume, so with falling slopes.
    pub cuts: Vec<WaterValueCut>,
    /// How far each sample lies below the cuts, in the case currency. A large excess
    /// means that the income is not concave there, and that cuts cannot represent it.
    pub excess: Vec<f64>,
}

/// Least concave function that is nowhere below the samples `(V_n, w_n)`:
///
/// ```text
/// W(V) = max { Σ λ_n w_n : Σ λ_n V_n = V, Σ λ_n = 1, λ ≥ 0 }
/// ```
///
/// Its graph is the upper side of the convex hull of the samples, and each side is
/// a cut. The cuts continue linearly beyond the first and last volume, where they
/// say nothing about the income, so sample the whole range that can be reached. It
/// approximates the income between the samples and is not a bound on it.
///
/// `volumes` are in m³ and increase strictly. `incomes` are, for example, averages of
/// [`crate::ObjectiveComponents::income_to_go`] over what the next day may bring.
/// A volume without a feasible schedule must not be left out: the cuts would give
/// it a finite income.
pub fn cuts_from_incomes(
    reservoir: &str,
    volumes: &[f64],
    incomes: &[f64],
) -> Result<SampledIncome, Error> {
    let invalid = |s: &str| Err(Error::Input(format!("cuts for {reservoir}: {s}")));
    if volumes.len() != incomes.len() || volumes.len() < 2 {
        return invalid("expected an income for each of at least two volumes");
    }
    if volumes.iter().chain(incomes).any(|x| !x.is_finite()) {
        return invalid("volumes and incomes must be finite");
    }
    if volumes.windows(2).any(|v| v[0] >= v[1]) {
        return invalid("volumes must increase");
    }
    let slope = |a: usize, b: usize| (incomes[b] - incomes[a]) / (volumes[b] - volumes[a]);
    let mut corners: Vec<usize> = Vec::new();
    for n in 0..volumes.len() {
        while let [.., a, b] = corners[..]
            && slope(a, b) <= slope(b, n)
        {
            corners.pop();
        }
        corners.push(n);
    }
    let mut excess = vec![0.; volumes.len()];
    let mut cuts = Vec::new();
    for side in corners.windows(2) {
        let (a, b) = (side[0], side[1]);
        let m = slope(a, b);
        if !m.is_finite() {
            return invalid("income overflow");
        }
        for n in a + 1..b {
            excess[n] = (m * (volumes[n] - volumes[a]) - (incomes[n] - incomes[a])).max(0.);
        }
        let coefficient = StorageCoefficient {
            reference_mm3: volumes[a] / CUBIC_METRES_PER_MM3,
            value_per_mm3: m * CUBIC_METRES_PER_MM3,
        };
        cuts.push(WaterValueCut {
            rhs: incomes[a],
            storage: BTreeMap::from([(reservoir.into(), coefficient)]),
            inflow_per_mm3: BTreeMap::new(),
        });
    }
    Ok(SampledIncome { cuts, excess })
}

pub(crate) struct TerminalValues {
    pub grouped: Vec<bool>,
    /// Per-reservoir coefficient carried by the conserved-flux objective.
    pub linear: Vec<f64>,
    /// The same by river.
    pub transit: Vec<f64>,
    /// The grouped reservoir that receives the water of each river.
    pub destination: Vec<Option<usize>>,
    groups: Vec<Group>,
}

struct Group {
    name: String,
    slices: Vec<Slice>,
}

struct Slice {
    price: Option<f64>,
    weight: f64,
    initial: f64,
    planes: Vec<Plane>,
    scale: f64,
}

struct Plane {
    /// Difference from the minimum at initial storage, without river water.
    offset: f64,
    slopes: Vec<(usize, f64)>,
}

struct ReservoirData {
    index: usize,
    initial: f64,
    /// Greatest change of the storage and the river water that it will receive, m³.
    range: f64,
    weekly_inflow: f64,
}

impl Slice {
    fn prepare(
        slice: &PriceSlice,
        weight: f64,
        keys: &BTreeMap<String, StorageCoefficient>,
        lakes: &BTreeMap<&str, ReservoirData>,
        invalid: &impl Fn(&str) -> Error,
    ) -> Result<Self, Error> {
        // Remove a common offset before arithmetic on large future incomes.
        let base = slice.cuts[0].rhs;
        let mut planes = Vec::new();
        let mut scale = 1_f64;
        let mut minimum = f64::INFINITY;
        for cut in &slice.cuts {
            if !cut.storage.keys().eq(keys.keys()) {
                return Err(invalid("inconsistent reservoir set"));
            }
            let mut offset = cut.rhs - base;
            for (name, coef) in &cut.inflow_per_mm3 {
                let lake = lakes
                    .get(name.as_str())
                    .ok_or_else(|| invalid("unknown inflow reservoir"))?;
                offset += coef * lake.weekly_inflow;
            }
            let mut slopes = Vec::new();
            let mut variation = 0.;
            for (name, coefficient) in &cut.storage {
                let lake = &lakes[name.as_str()];
                let m = coefficient.value_per_mm3 / CUBIC_METRES_PER_MM3;
                offset += m * (lake.initial - CUBIC_METRES_PER_MM3 * coefficient.reference_mm3);
                variation += m.abs() * lake.range;
                slopes.push((lake.index, m));
            }
            if !offset.is_finite() || !variation.is_finite() {
                return Err(invalid("nonfinite cut"));
            }
            minimum = minimum.min(offset);
            scale = scale.max(variation);
            planes.push(Plane { offset, slopes });
        }
        for plane in &mut planes {
            plane.offset -= minimum;
            if !(plane.offset + scale).is_finite() {
                return Err(invalid("cut range overflow"));
            }
        }
        let initial = base + minimum;
        if !(initial.abs() + scale).is_finite() || !weight.is_finite() {
            return Err(invalid("income overflow"));
        }
        Ok(Self {
            price: slice.price,
            weight,
            initial,
            planes,
            scale,
        })
    }

    fn minimum(&self, change: &impl Fn(usize) -> f64) -> (usize, f64) {
        self.planes
            .iter()
            .enumerate()
            .map(|(i, plane)| {
                let value = plane
                    .slopes
                    .iter()
                    .fold(plane.offset, |v, &(r, m)| v + m * change(r));
                (i, value)
            })
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap()
    }
}

impl TerminalValues {
    pub fn new(case: &ScheduleCase, operating: &OperatingData) -> Result<Self, Error> {
        let reservoirs = &case.system.reservoirs;
        let mut grouped = vec![false; reservoirs.len()];
        let mut linear: Vec<_> = reservoirs.iter().map(|lake| lake.water_value).collect();
        let mut groups = Vec::new();
        let mut transit: Vec<_> = case
            .system
            .rivers
            .iter()
            .map(|river| river.water_value)
            .collect();
        let mut destination = vec![None; transit.len()];
        if case.terminal_values.is_empty() {
            return Ok(Self {
                grouped,
                linear,
                groups,
                transit,
                destination,
            });
        }
        let end = *case.grid.last().unwrap();
        let start = (end - WEEK).max(case.grid[0]);
        let mean = |row: &[f64]| {
            case.grid
                .windows(2)
                .zip(row)
                .map(|(t, x)| (t[1] - t[0].max(start)).max(0.) * x)
                .sum::<f64>()
                / (end - start)
        };
        let price = mean(&operating.prices);
        let mut lakes: BTreeMap<_, _> = reservoirs
            .iter()
            .enumerate()
            .map(|(index, r)| {
                (
                    r.name.as_str(),
                    ReservoirData {
                        index,
                        initial: r.initial_storage,
                        range: r.storage.max - r.storage.min,
                        weekly_inflow: mean(&operating.reservoirs[index].inflow) * WEEK * 3600.
                            / CUBIC_METRES_PER_MM3,
                    },
                )
            })
            .collect();
        let mut names = BTreeSet::new();
        for group in &case.terminal_values {
            let invalid = |s: &str| Error::Input(format!("terminal group {}: {s}", group.name));
            if group.name.is_empty() || !names.insert(&group.name) {
                return Err(invalid("expected a unique nonempty name"));
            }
            let slices = &group.slices;
            let first = slices
                .first()
                .and_then(|s| s.cuts.first())
                .ok_or_else(|| invalid("missing cuts"))?;
            if first.storage.is_empty() {
                return Err(invalid("missing reservoirs"));
            }
            for name in first.storage.keys() {
                let r = lakes
                    .get(name.as_str())
                    .ok_or_else(|| invalid("unknown storage reservoir"))?
                    .index;
                if grouped[r] {
                    return Err(invalid("reservoir belongs to multiple groups"));
                }
                grouped[r] = true;
                linear[r] = 0.;
            }
            if !price.is_finite()
                || slices.iter().any(|s| {
                    s.cuts.is_empty()
                        || s.price.is_some_and(|p| !p.is_finite())
                        || (slices.len() > 1 && s.price.is_none())
                })
                || slices.windows(2).any(|w| w[0].price >= w[1].price)
            {
                return Err(invalid(
                    "expected nonempty cuts and increasing finite price levels",
                ));
            }
            let mut arriving = Vec::new();
            for (river, lake) in &group.transit_to {
                let edge = (case.system.rivers.iter())
                    .position(|r| &r.name == river)
                    .ok_or_else(|| invalid("unknown river for transit valuation"))?;
                if destination[edge].is_some() || !first.storage.contains_key(lake) {
                    return Err(invalid(
                        "duplicate river or transit destination outside group",
                    ));
                }
                let reach = &case.system.rivers[edge];
                let hours = reach.transport.longest_delay().min(end - case.grid[0]);
                let target = lakes.get_mut(lake.as_str()).unwrap();
                target.range += 3600. * reach.capacity * hours;
                destination[edge] = Some(target.index);
                transit[edge] = 0.;
                arriving.push((edge, target.index));
            }
            let mut selected = Vec::new();
            for (i, slice) in slices.iter().enumerate() {
                let weight = weight(slices, i, price);
                let prepared = Slice::prepare(slice, weight, &first.storage, &lakes, &invalid)?;
                if weight > 0. {
                    // A single affine cut has a constant marginal water value.
                    // Compile it into the same conserved fluxes as scalar input.
                    if let [plane] = prepared.planes.as_slice() {
                        for &(r, m) in &plane.slopes {
                            linear[r] += weight * m;
                            for &(edge, _) in arriving.iter().filter(|a| a.1 == r) {
                                transit[edge] += weight * m;
                            }
                        }
                    }
                    selected.push(prepared);
                }
            }
            groups.push(Group {
                name: group.name.clone(),
                slices: selected,
            });
        }
        Ok(Self {
            grouped,
            linear,
            groups,
            transit,
            destination,
        })
    }

    /// Income of each group. `change` is the final storage less the initial one, plus the
    /// river water that will arrive, by reservoir, and `before` the river water at the start.
    pub fn evaluate(
        &self,
        change: impl Fn(usize) -> f64,
        before: impl Fn(usize) -> f64,
    ) -> Vec<TerminalIncome> {
        self.groups
            .iter()
            .map(|g| {
                let mut end_value = 0.;
                let mut delta = 0.;
                let mut binding = Vec::new();
                for slice in &g.slices {
                    let (index, value) = slice.minimum(&change);
                    end_value += slice.weight * (slice.initial + value);
                    delta += slice.weight * (value - slice.minimum(&before).1);
                    binding.push(BindingCut {
                        price: slice.price,
                        weight: slice.weight,
                        index,
                    });
                }
                TerminalIncome {
                    group: g.name.clone(),
                    end_value,
                    change: delta,
                    binding,
                }
            })
            .collect()
    }

    fn envelopes(&self) -> impl Iterator<Item = &Slice> {
        self.groups
            .iter()
            .flat_map(|g| &g.slices)
            .filter(|s| s.planes.len() > 1)
    }

    pub fn has_envelopes(&self) -> bool {
        self.envelopes().next().is_some()
    }

    /// Maximize a separate income variable under each selected lower envelope.
    /// A single plane needs no auxiliary variable or constraint. `change` and `before`
    /// are as in `evaluate`, and `initial` is a guess of the change.
    pub fn income<'m>(
        &self,
        model: &'m oximo::Model,
        zero: oximo::expr::Expr<'m>,
        change: impl Fn(usize) -> oximo::expr::Expr<'m>,
        initial: impl Fn(usize) -> f64,
        before: impl Fn(usize) -> f64,
    ) -> Result<oximo::expr::Expr<'m>, Error> {
        use oximo::prelude::*;
        let mut total = zero;
        let count = self.envelopes().count();
        variable!(model, -1. <= terminal_income[k in 0..count] <= 1.);
        for (k, slice) in self.envelopes().enumerate() {
            let affine = |plane: &Plane| {
                plane
                    .slopes
                    .iter()
                    .fold(zero + plane.offset, |sum, &(r, m)| sum + change(r) * m)
            };
            // The minimum of affine functions varies by at most the largest
            // variation of a constituent plane over the storage and river water.
            let start = slice.minimum(&before).1;
            let y = terminal_income[[k]];
            model.set_initial(y, (slice.minimum(&initial).1 / slice.scale).clamp(-1., 1.))?;
            for plane in &slice.planes {
                constraint!(model, y <= affine(plane) / slice.scale);
            }
            total = total + y * (slice.weight * slice.scale) - slice.weight * start;
        }
        Ok(total)
    }
}

/// Hat functions on the price grid with constant continuation at either end.
fn weight(slices: &[PriceSlice], i: usize, price: f64) -> f64 {
    let Some(p) = slices[i].price else { return 1. };
    if price < p && i > 0 {
        let a = slices[i - 1].price.unwrap();
        ((price - a) / (p - a)).max(0.)
    } else if price > p && i + 1 < slices.len() {
        let b = slices[i + 1].price.unwrap();
        ((b - price) / (b - p)).max(0.)
    } else {
        1.
    }
}
