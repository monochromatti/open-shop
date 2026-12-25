//! Hydraulic work balances, pump characteristics and electrical conversion.

use crate::{
    Bounds, Efficiency, Error, Extrapolation, TableCurve, Unit, UnitMode,
    numerics::curve::Derivatives2,
};
use num_dual::DualNum;
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "PumpData", into = "PumpData")]
pub struct PumpCharacteristic {
    data: PumpData,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct PumpData {
    heads: Vec<f64>,
    discharge: Vec<f64>,
    efficiency: Vec<f64>,
    #[serde(default)]
    head_extrapolation: Extrapolation,
}
impl From<PumpCharacteristic> for PumpData {
    fn from(c: PumpCharacteristic) -> Self {
        c.data
    }
}
impl TryFrom<PumpData> for PumpCharacteristic {
    type Error = Error;
    fn try_from(d: PumpData) -> Result<Self, Error> {
        Self::new(d.heads, d.discharge, d.efficiency, d.head_extrapolation)
    }
}
impl PumpCharacteristic {
    pub fn new(
        heads: Vec<f64>,
        discharge: Vec<f64>,
        efficiency: Vec<f64>,
        head_extrapolation: Extrapolation,
    ) -> Result<Self, Error> {
        if heads.is_empty()
            || heads.len() != discharge.len()
            || heads.len() != efficiency.len()
            || !heads
                .iter()
                .chain(&discharge)
                .all(|v| v.is_finite() && *v > 0.)
            || !efficiency
                .iter()
                .all(|e| e.is_finite() && *e > 0. && *e <= 1.)
            || !heads
                .windows(2)
                .all(|w| w[1] > w[0] && (w[1] - w[0]).is_finite())
            || (heads.len() == 1 && head_extrapolation != Extrapolation::Constant)
            || (heads.len() > 1 && head_extrapolation == Extrapolation::Constant)
        {
            return Err(Error::Input("pump characteristic needs ordered positive heads, positive flow/efficiency and an explicit single-head policy".into()));
        }
        if heads.len() > 1
            && [&discharge, &efficiency].iter().any(|v| {
                v.windows(2)
                    .zip(heads.windows(2))
                    .any(|(y, x)| !((y[1] - y[0]) / (x[1] - x[0])).is_finite())
            })
        {
            return Err(Error::Input("nonfinite pump characteristic slope".into()));
        }
        Ok(Self {
            data: PumpData {
                heads,
                discharge,
                efficiency,
                head_extrapolation,
            },
        })
    }
    pub(crate) fn monotone_flow(&self) -> bool {
        self.data.discharge.windows(2).all(|v| v[0] <= v[1])
            || self.data.discharge.windows(2).all(|v| v[0] >= v[1])
    }
    pub fn heads(&self) -> &[f64] {
        &self.data.heads
    }
    fn check(&self, h: f64) -> Result<(), Error> {
        if !h.is_finite()
            || (self.data.head_extrapolation == Extrapolation::Error
                && (h < self.data.heads[0] || h > *self.data.heads.last().unwrap()))
        {
            return Err(Error::Input("head outside pump characteristic".into()));
        }
        Ok(())
    }
    pub(crate) fn coefficients(&self, h: f64, efficiency: bool) -> (f64, f64, f64) {
        let y = if efficiency {
            &self.data.efficiency
        } else {
            &self.data.discharge
        };
        let x = &self.data.heads;
        if x.len() == 1 {
            return (x[0], y[0], 0.);
        }
        let i = x
            .partition_point(|v| *v <= h)
            .saturating_sub(1)
            .min(x.len() - 2);
        (x[i], y[i], (y[i + 1] - y[i]) / (x[i + 1] - x[i]))
    }
    pub fn discharge(&self, h: f64) -> Result<f64, Error> {
        self.check(h)?;
        Ok(self.trial_discharge(h))
    }
    pub fn efficiency(&self, h: f64) -> Result<f64, Error> {
        self.check(h)?;
        Ok(self.trial_efficiency(h))
    }
    pub(crate) fn trial_discharge(&self, h: f64) -> f64 {
        let (x, y, s) = self.coefficients(h, false);
        y + (h - x) * s
    }
    pub(crate) fn discharge_data(&self, h: f64) -> Derivatives2 {
        let (x, y, s) = self.coefficients(h, false);
        Derivatives2 {
            value: y + (h - x) * s,
            gradient: [0., s],
            hessian: [[0.; 2]; 2],
        }
    }
    pub(crate) fn trial_efficiency<D: DualNum<Primitive = f64> + Copy>(&self, h: D) -> D {
        let (x, y, s) = self.coefficients(h.re(), true);
        (h - x) * s + y
    }
}

pub(crate) fn table_value<D: DualNum<Primitive = f64> + Copy>(c: &TableCurve, x: D) -> D {
    let coordinates = c.coordinates();
    let values = c.values();
    let i = coordinates
        .partition_point(|v| *v <= x.re())
        .saturating_sub(1)
        .min(coordinates.len() - 2);
    (x - coordinates[i]) * ((values[i + 1] - values[i]) / (coordinates[i + 1] - coordinates[i]))
        + values[i]
}

pub(crate) fn hydraulic_efficiency<D: DualNum<Primitive = f64> + Copy>(u: &Unit, q: D, h: D) -> D {
    if let Some(c) = &u.pump_characteristic {
        return c.trial_efficiency(h);
    }
    match &u.efficiency {
        crate::Efficiency::Quadratic {
            peak,
            best_flow,
            flow_curvature,
            best_head,
            head_curvature,
        } => crate::hydraulics::physics::quadratic_efficiency(
            *peak,
            *best_flow,
            *flow_curvature,
            *best_head,
            *head_curvature,
            q,
            h,
        ),
        crate::Efficiency::Table(c) => c.trial_efficiency(q, h),
    }
}

impl crate::PreparedProblem<'_> {
    /// Physical node head bounds for an operating interval.
    pub(crate) fn node_head_bounds(&self, node: usize, interval: usize) -> Bounds {
        let s = &self.case().system;
        if node < s.reservoirs.len() {
            let storage = self.data.operating.reservoirs[node].interval_storage[interval];
            let curve = &s.reservoirs[node].level;
            Bounds::new(
                curve.trial_level(storage.min),
                curve.trial_level(storage.max),
            )
        } else if node < s.reservoirs.len() + s.junctions.len() {
            s.junctions[node - s.reservoirs.len()].head
        } else {
            let head = s.boundaries[node - s.reservoirs.len() - s.junctions.len()].head;
            Bounds::new(head, head)
        }
    }

    pub(crate) fn unit_head_bounds(&self, g: usize, interval: usize) -> Bounds {
        let (a, b) = self.data.topology.unit_nodes[g];
        self.unit_head_from_nodes(
            g,
            interval,
            self.node_head_bounds(a, interval),
            self.node_head_bounds(b, interval),
        )
    }

    /// Operating discharge limits, narrowed to the efficiency table's range
    /// over the permitted head interval.
    pub(crate) fn unit_discharge_bounds(&self, g: usize, interval: usize) -> Bounds {
        let limits = self.data.operating.units[g][interval].flow;
        match &self.case().system.units[g].efficiency {
            crate::Efficiency::Table(table) => {
                let table = table.discharge_bounds(self.unit_head_bounds(g, interval));
                Bounds::new(limits.min.max(table.min), limits.max.min(table.max))
            }
            _ => limits,
        }
    }

    pub(crate) fn unit_head_from_nodes(
        &self,
        g: usize,
        interval: usize,
        source: Bounds,
        outlet: Bounds,
    ) -> Bounds {
        let s = &self.case().system;
        let unit = &s.units[g];
        let p = self.data.topology.unit_plants[g];
        let plant = &s.plants[p];
        let floor = plant.outlet_head_floor.unwrap_or(f64::NEG_INFINITY);
        let outlet = Bounds::new(outlet.min.max(floor), outlet.max.max(floor));
        let tailwater =
            self.data.topology.tailwater[p]
                .as_ref()
                .map_or(Bounds::new(0., 0.), |curve| {
                    let mut max_flow: f64 = self.data.topology.plant_units[p]
                        .iter()
                        .map(|&j| self.data.operating.units[j][interval].flow.max)
                        .sum();
                    // Generating discharges are held over the operating interval.
                    // Fixed-speed pumps can exceed the interval-average plant flow.
                    if unit.mode == UnitMode::Generate {
                        max_flow = max_flow.min(self.data.operating.plants[p][interval].flow.max);
                    }
                    curve.range(0., max_flow)
                });
        net_head_bounds(
            unit,
            source,
            outlet,
            tailwater,
            self.data.operating.units[g][interval].flow,
        )
    }
}

/// Net head over the elevation, tailwater and discharge boxes of an operating
/// interval. The outlet box already includes any minimum outlet level.
pub(crate) fn net_head_bounds(
    unit: &Unit,
    source: Bounds,
    outlet: Bounds,
    tailwater: Bounds,
    discharge: Bounds,
) -> Bounds {
    let low =
        source.min - outlet.max - tailwater.max - unit.loss_factor * discharge.max * discharge.max;
    let high =
        source.max - outlet.min - tailwater.min - unit.loss_factor * discharge.min * discharge.min;
    let (low, high) = match unit.mode {
        UnitMode::Generate => (low, high),
        UnitMode::Pump => (-high, -low),
    };
    Bounds::new(
        low.clamp(unit.head.min, unit.head.max),
        high.clamp(unit.head.min, unit.head.max),
    )
}

/// Enclose electrical power per unit discharge over the admissible flow and
/// head ranges. Nonnegative discharge gives linear power bounds that also
/// hold for duration-weighted averages. A pump with no positive efficiency
/// floor may have an unbounded ratio despite its finite power rating.
pub(crate) fn power_per_discharge_bounds(u: &Unit, flow: Bounds, head: Bounds) -> Bounds {
    let hydraulic_min = 0.00981 * head.min.max(0.);
    let hydraulic_max = 0.00981 * head.max.max(0.);
    let mut efficiency_min = u.minimum_efficiency;
    let mut efficiency_max = 1.;
    if let Some(curve) = &u.pump_characteristic {
        let heads = curve
            .heads()
            .iter()
            .copied()
            .filter(|h| head.min < *h && *h < head.max)
            .chain([head.min, head.max]);
        let (low, high) = heads
            .map(|h| curve.trial_efficiency(h))
            .fold((f64::INFINITY, 0_f64), |(lo, hi), v| (lo.min(v), hi.max(v)));
        efficiency_min = efficiency_min.max(low);
        efficiency_max = high;
    } else if let Efficiency::Quadratic {
        best_flow,
        best_head,
        ..
    } = u.efficiency
    {
        // The separable concave quadratic attains its minimum at a corner
        // and its maximum at the best point projected onto the box.
        let minimum = [flow.min, flow.max]
            .into_iter()
            .flat_map(|q| [head.min, head.max].map(|h| u.efficiency.trial_value(q, h)))
            .fold(f64::INFINITY, f64::min);
        efficiency_min = efficiency_min.max(minimum);
        efficiency_max = u.efficiency.trial_value(
            best_flow.clamp(flow.min, flow.max),
            best_head.clamp(head.min, head.max),
        );
    }
    // Leave rejection of an empty efficiency range to nonlinear dispatch.
    let efficiency_max = efficiency_max.max(efficiency_min);
    let efficiency_max = if efficiency_max > 0. {
        efficiency_max
    } else {
        1.
    };
    match u.mode {
        UnitMode::Generate => {
            let (electrical_min, electrical_max) =
                u.generator_efficiency_curve
                    .as_ref()
                    .map_or((1., 1.), |curve| {
                        curve
                            .values()
                            .iter()
                            .fold((1_f64, 0_f64), |(lo, hi), &v| (lo.min(v), hi.max(v)))
                    });
            Bounds::new(
                hydraulic_min * efficiency_min * electrical_min,
                hydraulic_max * efficiency_max * electrical_max,
            )
        }
        UnitMode::Pump => Bounds::new(
            hydraulic_min / (efficiency_max * motor_efficiency_range(u).max),
            if efficiency_min > 0. {
                hydraulic_max / (efficiency_min * motor_efficiency_range(u).min)
            } else {
                f64::INFINITY
            },
        ),
    }
}

/// Mechanical power delivered to a generator shaft (MW).
pub(crate) fn shaft_power<D: DualNum<Primitive = f64> + Copy>(u: &Unit, q: D, h: D) -> D {
    q * h * 0.00981 * hydraulic_efficiency(u, q, h)
}

/// Power and flow are positive magnitudes. Pumping adds work to the water;
/// generation extracts work. No reciprocal efficiency occurs in this residual.
pub(crate) fn power_balance<D: DualNum<Primitive = f64> + Copy>(u: &Unit, q: D, h: D, p: D) -> D {
    let hydraulic = q * h * 0.00981;
    let eta = hydraulic_efficiency(u, q, h);
    match u.mode {
        UnitMode::Pump => hydraulic - p * eta * motor_efficiency(u, p),
        UnitMode::Generate => hydraulic * eta * generator_efficiency(u, p) - p,
    }
}

pub(crate) fn generator_efficiency<D: DualNum<Primitive = f64> + Copy>(u: &Unit, p: D) -> D {
    u.generator_efficiency_curve
        .as_ref()
        .map_or(D::from(1.), |c| table_value(c, p))
}

/// Pump motor efficiency at electrical input `p` (MW): the tabulated
/// `generator_efficiency_curve` when given, else the constant `motor_efficiency`.
pub(crate) fn motor_efficiency<D: DualNum<Primitive = f64> + Copy>(u: &Unit, p: D) -> D {
    u.generator_efficiency_curve
        .as_ref()
        .map_or(D::from(u.motor_efficiency), |c| table_value(c, p))
}

/// Smallest and largest pump motor efficiency over the on-state input range.
pub(crate) fn motor_efficiency_range(u: &Unit) -> Bounds {
    u.generator_efficiency_curve.as_ref().map_or(
        Bounds::new(u.motor_efficiency, u.motor_efficiency),
        |c| {
            let x = c.coordinates();
            let values = x
                .iter()
                .zip(c.values())
                .filter(|(p, _)| u.power.min < **p && **p < u.power.max)
                .map(|(_, e)| *e)
                .chain([u.power.min, u.power.max].map(|p| c.extended_value(p)));
            values.fold(Bounds::new(f64::INFINITY, f64::NEG_INFINITY), |b, e| {
                Bounds::new(b.min.min(e), b.max.max(e))
            })
        },
    )
}

/// Electrical input `P` (MW) of a pump motor that delivers shaft power `S`:
/// the root of `P η(P) = S`. On a segment `η = a + b P` this is a quadratic.
pub(crate) fn motor_input(u: &Unit, shaft: f64) -> Result<f64, Error> {
    let Some(c) = &u.generator_efficiency_curve else {
        return Ok(shaft / u.motor_efficiency);
    };
    if shaft == 0. {
        return Ok(0.);
    }
    let (x, y) = (c.coordinates(), c.values());
    let i = on_state_segment(x, u.power, |k| x[k] * y[k] >= shaft);
    let b = (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
    let a = y[i] - b * x[i];
    let discriminant = a * a + 4. * b * shaft;
    if !shaft.is_finite() || discriminant < 0. {
        return Err(Error::Input(
            "motor efficiency extension has no real input power".into(),
        ));
    }
    // Stable root of b P² + a P − S = 0 with P η(P) increasing (a + 2bP > 0).
    let p = 2. * shaft / (a + discriminant.sqrt());
    if !p.is_finite() || p <= 0. {
        return Err(Error::Input(
            "motor efficiency extension has no positive input power".into(),
        ));
    }
    Ok(p)
}

/// The table segment that holds the inversion: the first on-state segment
/// whose upper knot reaches the target, else the last on-state segment. Only
/// on-state segments are validated as monotone; the others are never searched.
fn on_state_segment(x: &[f64], on: crate::Bounds, reaches: impl Fn(usize) -> bool) -> usize {
    let segment = |p: f64| {
        x.partition_point(|v| *v <= p)
            .saturating_sub(1)
            .min(x.len() - 2)
    };
    let (first, last) = (segment(on.min), segment(on.max).max(segment(on.min)));
    (first..=last).find(|&i| reaches(i + 1)).unwrap_or(last)
}

pub(crate) fn electrical_power(
    c: &TableCurve,
    on: crate::Bounds,
    shaft: f64,
) -> Result<f64, Error> {
    if shaft == 0. {
        return Ok(0.);
    }
    let x = c.coordinates();
    let y = c.values();
    let i = on_state_segment(x, on, |k| x[k] / y[k] >= shaft);
    let slope = (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
    let intercept = y[i] - slope * x[i];
    let denominator = 1. - shaft * slope;
    if !shaft.is_finite() || denominator <= 0. {
        return Err(Error::Input(
            "generator efficiency extension has no finite positive root".into(),
        ));
    }
    Ok(shaft * intercept / denominator)
}

/// Table segments that overlap the on-state power range.
fn on_state(x: &[f64], on: crate::Bounds) -> impl Iterator<Item = usize> + '_ {
    (0..x.len() - 1).filter(move |&i| x[i + 1] > on.min && x[i] < on.max)
}

pub(crate) fn validate_unit(u: &Unit) -> Result<(), Error> {
    let invalid = |message: &str| Error::Input(format!("{}: {message}", u.name));
    if !u.motor_efficiency.is_finite() || !(0. < u.motor_efficiency && u.motor_efficiency <= 1.) {
        return Err(invalid("motor efficiency must be in (0,1]"));
    }
    match u.mode {
        UnitMode::Pump => {
            if u.head.min <= 0. {
                return Err(invalid("pumping needs positive head"));
            }
            if let Some(c) = &u.generator_efficiency_curve {
                // Shaft power P η(P) must increase with electrical input:
                // on η = a + b P its derivative a + 2 b P is linear, so the
                // ends of each segment within [p_min, p_max] suffice.
                let (x, y) = (c.coordinates(), c.values());
                if u.motor_efficiency != 1.
                    || x[0] > u.power.min
                    || *x.last().unwrap() < u.power.max
                    || on_state(x, u.power)
                        .any(|i| [y[i], y[i + 1]].iter().any(|e| *e <= 0. || *e > 1.))
                    || (0..x.len() - 1).any(|i| {
                        let b = (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
                        let a = y[i] - b * x[i];
                        let (lo, hi) = (x[i].max(u.power.min), x[i + 1].min(u.power.max));
                        lo < hi && [lo, hi].iter().any(|p| a + 2. * b * p <= 0.)
                    })
                {
                    return Err(invalid(
                        "a pump motor curve replaces motor_efficiency, must cover [p_min,p_max] and give increasing shaft power",
                    ));
                }
            }
        }
        UnitMode::Generate => {
            if u.motor_efficiency != 1. || u.pump_characteristic.is_some() {
                return Err(invalid("pump parameters cannot apply to a generating unit"));
            }
        }
    }
    if let Some(c) = &u.pump_characteristic {
        if matches!(u.efficiency, crate::Efficiency::Table(_)) {
            return Err(invalid(
                "supply a fixed-speed characteristic or a variable-flow efficiency table",
            ));
        }
        c.check(u.head.min)?;
        c.check(u.head.max)?;
        for h in c
            .heads()
            .iter()
            .copied()
            .filter(|h| u.head.min < *h && *h < u.head.max)
            .chain([u.head.min, u.head.max])
        {
            let q = c.trial_discharge(h);
            let e = c.trial_efficiency(h);
            if !q.is_finite() || q <= 0. || !e.is_finite() || e <= 0. || e > 1. {
                return Err(invalid(
                    "extended pump characteristic has invalid flow or efficiency",
                ));
            }
        }
    }
    // The table describes the on state [p_min, p_max]; the off state is exact
    // zero work and needs no lookup. On a segment with efficiency a + b P, the
    // shaft power P / (a + b P) increases exactly when the intercept a > 0.
    if let (UnitMode::Generate, Some(c)) = (u.mode, &u.generator_efficiency_curve) {
        let (x, y) = (c.coordinates(), c.values());
        if x[0] > u.power.min
            || *x.last().unwrap() < u.power.max
            || on_state(x, u.power).any(|i| {
                let b = (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
                [y[i], y[i + 1]].iter().any(|e| *e <= 0. || *e > 1.) || y[i] - x[i] * b <= 0.
            })
        {
            return Err(invalid(
                "electrical efficiency must cover [p_min,p_max] and give increasing required shaft power",
            ));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Efficiency};
    use nalgebra::SVector;
    use num_dual::hessian;
    #[test]
    fn work_balance_derivatives_include_power_and_efficiency_couplings() {
        let mut unit = Unit::new(
            "Machine",
            "Station",
            Bounds::new(1., 20.),
            Bounds::new(0., 30.),
            Bounds::new(80., 120.),
            Efficiency::Quadratic {
                peak: 0.9,
                best_flow: 12.,
                flow_curvature: 0.001,
                best_head: 100.,
                head_curvature: 0.00001,
            },
        );
        for mode in [UnitMode::Generate, UnitMode::Pump] {
            unit.mode = mode;
            unit.motor_efficiency = if mode == UnitMode::Pump { 0.95 } else { 1. };
            unit.generator_efficiency_curve = if mode == UnitMode::Generate {
                Some(TableCurve::new(vec![0., 15., 30.], vec![0.85, 0.94, 0.97]).unwrap())
            } else {
                None
            };
            for point in [[7.0_f64, 93., 8.], [15., 107., 22.]] {
                let (value, gradient, h) = hessian(
                    |x| power_balance(&unit, x[0], x[1], x[2]),
                    &SVector::from(point),
                );
                assert!((value - power_balance(&unit, point[0], point[1], point[2])).abs() < 1e-12);
                for axis in 0..3 {
                    let mut plus = point;
                    let mut minus = point;
                    plus[axis] += 1e-4;
                    minus[axis] -= 1e-4;
                    let (p, gp, _) = hessian(
                        |x| power_balance(&unit, x[0], x[1], x[2]),
                        &SVector::from(plus),
                    );
                    let (n, gn, _) = hessian(
                        |x| power_balance(&unit, x[0], x[1], x[2]),
                        &SVector::from(minus),
                    );
                    assert!(((p - n) / 2e-4 - gradient[axis]).abs() < 1e-8);
                    for row in 0..3 {
                        assert!(((gp[row] - gn[row]) / 2e-4 - h[(row, axis)]).abs() < 1e-8);
                    }
                }
            }
        }
    }
}
