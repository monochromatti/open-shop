//! Hydraulic work balances, pump characteristics and electrical conversion.

use crate::hydraulics::physics::WATER_WEIGHT;
use crate::{
    Bounds, Efficiency, Error, Extrapolation, TableCurve, Unit, UnitMode,
    model::Node,
    numerics::curve::Derivatives2,
    operation::{
        breaches::{Breaches, Subject},
        limits::{Machine, Part},
    },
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

/// Efficiency η(P) of the electrical machine at its electrical power P in MW,
/// the output of a generator or the input of a motor:
///
/// ```text
///   generator   P = η(P) · shaft power
///   motor       shaft power = η(P) · P
/// ```
///
/// A curve must cover the power range of the running unit, where shaft power
/// must increase with P. JSON states a constant as a plain number.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum ElectricalEfficiency {
    Constant(f64),
    Curve(TableCurve),
}
impl Default for ElectricalEfficiency {
    fn default() -> Self {
        Self::Constant(1.)
    }
}
impl From<f64> for ElectricalEfficiency {
    fn from(value: f64) -> Self {
        Self::Constant(value)
    }
}
impl From<TableCurve> for ElectricalEfficiency {
    fn from(curve: TableCurve) -> Self {
        Self::Curve(curve)
    }
}

impl ElectricalEfficiency {
    pub(crate) fn at<D: DualNum<Primitive = f64> + Copy>(&self, power: D) -> D {
        match self {
            Self::Constant(value) => D::from(*value),
            Self::Curve(curve) => table_value(curve, power),
        }
    }

    /// Shaft power of a generator at the end `power` of its range.
    pub(crate) fn generator_shaft(&self, power: f64) -> f64 {
        power / self.at(power)
    }

    /// Least and greatest value while the unit runs.
    pub(crate) fn range(&self, on: Bounds) -> Bounds {
        match self {
            Self::Constant(value) => Bounds::new(*value, *value),
            Self::Curve(curve) => curve
                .coordinates()
                .iter()
                .copied()
                .filter(|p| on.min < *p && *p < on.max)
                .chain([on.min, on.max])
                .map(|p| self.at(p))
                .fold(Bounds::new(f64::INFINITY, 0.), |range, value| {
                    Bounds::new(range.min.min(value), range.max.max(value))
                }),
        }
    }

    /// Electrical input `P` (MW) of a pump motor that delivers shaft power `S`:
    /// the root of `P η(P) = S`. On a segment `η = a + b P` this is a quadratic.
    pub(crate) fn motor_input(&self, on: Bounds, shaft: f64) -> Result<f64, Error> {
        let c = match self {
            Self::Constant(value) => return Ok(shaft / value),
            Self::Curve(curve) => curve,
        };
        if shaft == 0. {
            return Ok(0.);
        }
        let (x, y) = (c.coordinates(), c.values());
        let i = on_state_segment(x, on, |k| x[k] * y[k] >= shaft);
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

    /// Output `P` (MW) of a generator that receives shaft power `S`: the root of
    /// `P = S η(P)`. On a segment `η = a + b P` this is `P = a S / (1 − b S)`.
    pub(crate) fn generator_output(&self, on: Bounds, shaft: f64) -> Result<f64, Error> {
        let c = match self {
            Self::Constant(value) => return Ok(shaft * value),
            Self::Curve(curve) => curve,
        };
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

    fn validate(&self, mode: UnitMode, on: Bounds) -> bool {
        let physical = |e: f64| e > 0. && e <= 1.;
        let curve = match self {
            Self::Constant(value) => return physical(*value),
            Self::Curve(curve) => curve,
        };
        let (x, y) = (curve.coordinates(), curve.values());
        x[0] <= on.min
            && on.max <= *x.last().unwrap()
            && on_state(x, on).all(|i| {
                // On η = a + b P, the shaft power of a generator P / (a + b P)
                // increases exactly when a > 0. That of a motor, P (a + b P),
                // has the linear derivative a + 2 b P, so the ends suffice.
                let b = (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
                let a = y[i] - x[i] * b;
                let (lo, hi) = (x[i].max(on.min), x[i + 1].min(on.max));
                physical(y[i])
                    && physical(y[i + 1])
                    && match mode {
                        UnitMode::Generate => a > 0.,
                        UnitMode::Pump => [lo, hi].iter().all(|p| a + 2. * b * p > 0.),
                    }
            })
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

/// How far a unit that does or does not run lies outside its limits on
/// discharge `q`, power `p` and efficiency at the net head `h`, relative to
/// the scale of each. Its head range is left to the caller. `seen` learns what
/// unit `g` breaks at `time`.
pub(crate) fn machine_excess(
    u: &Unit,
    limits: &crate::operation::data::OutputInterval,
    on: bool,
    [q, p, h]: [f64; 3],
    (g, time): (usize, f64),
    seen: &mut Breaches,
) -> f64 {
    let (flow_scale, power_scale) = (u.flow.max.max(1.), u.power.max.max(1.));
    let flow = Subject::Flow(Part::Machine(Machine::Unit(g)));
    let power = Subject::Power(Machine::Unit(g));
    let still = Bounds::new(0., 0.);
    if !on {
        return seen
            .outside(flow, time, q, still, flow_scale)
            .max(seen.outside(power, time, p, still, power_scale));
    }
    let admitted = match (&u.pump_characteristic, &u.efficiency) {
        (Some(pump), _) => {
            let error = q - pump.trial_discharge(h);
            seen.found(flow, time, Some(q), error, error.abs() / flow_scale)
        }
        (None, Efficiency::Table(table)) => {
            let [least, most] = [false, true].map(|upper| table.envelope_data(h, upper).value);
            seen.outside(flow, time, q, Bounds::new(least, most), flow_scale)
        }
        _ => 0.,
    };
    let efficiency = Bounds::new(u.minimum_efficiency, 1.);
    // Water does no work against a negative head.
    let lifted = (-q * h).max(0.) / (flow_scale * crate::numerics::accuracy::HEAD);
    (seen.outside(flow, time, q, limits.flow, flow_scale))
        .max(seen.outside(power, time, p, limits.power, power_scale))
        .max(admitted)
        .max(seen.found(Subject::NetHead(g), time, Some(h), h, lifted))
        .max(seen.outside(
            Subject::Efficiency(g),
            time,
            hydraulic_efficiency(u, q, h),
            efficiency,
            1.,
        ))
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
        let operating = &self.data.operating;
        match self.data.topology.nodes.node(node) {
            Node::Reservoir(r) => {
                let storage = operating.reservoirs[r].interval_storage[interval];
                let curve = &self.case().system.reservoirs[r].level;
                Bounds::new(
                    curve.trial_level(storage.min),
                    curve.trial_level(storage.max),
                )
            }
            Node::Junction(j) => operating.junctions[j][interval],
            Node::Boundary(b) => {
                let head = operating.boundaries[b][interval];
                Bounds::new(head, head)
            }
        }
    }

    pub(crate) fn unit_head_bounds(&self, g: usize, interval: usize) -> Bounds {
        let [a, b] = self.data.topology.plant_of(g).ends;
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
        let mut max_flow: f64 = self.data.topology.plants[p]
            .units
            .iter()
            .map(|&j| self.data.operating.units[j][interval].flow.max)
            .sum();
        // Generating discharges are held over the operating interval.
        // Fixed-speed pumps can exceed the interval-average plant flow.
        if unit.mode == UnitMode::Generate {
            max_flow = max_flow.min(self.data.operating.plants[p][interval].flow.max);
        }
        let topology = &self.data.topology;
        let outlet = topology.plants[p].outlet_levels(Bounds::new(0., max_flow), outlet);
        net_head_bounds(
            unit,
            source,
            outlet,
            self.data.operating.units[g][interval].flow,
        )
    }
}

/// Net head over the elevation and discharge boxes of an operating interval.
/// The outlet box holds the level behind the machines.
pub(crate) fn net_head_bounds(
    unit: &Unit,
    source: Bounds,
    outlet: Bounds,
    discharge: Bounds,
) -> Bounds {
    let low = source.min - outlet.max - unit.loss_factor * discharge.max * discharge.max;
    let high = source.max - outlet.min - unit.loss_factor * discharge.min * discharge.min;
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
    let hydraulic_min = WATER_WEIGHT * head.min.max(0.);
    let hydraulic_max = WATER_WEIGHT * head.max.max(0.);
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
    let electrical = u.electrical_efficiency.range(u.power);
    match u.mode {
        UnitMode::Generate => Bounds::new(
            hydraulic_min * efficiency_min * electrical.min,
            hydraulic_max * efficiency_max * electrical.max,
        ),
        UnitMode::Pump => Bounds::new(
            hydraulic_min / (efficiency_max * electrical.max),
            if efficiency_min > 0. {
                hydraulic_max / (efficiency_min * electrical.min)
            } else {
                f64::INFINITY
            },
        ),
    }
}

/// Mechanical power delivered to a generator shaft (MW).
pub(crate) fn shaft_power<D: DualNum<Primitive = f64> + Copy>(u: &Unit, q: D, h: D) -> D {
    q * h * WATER_WEIGHT * hydraulic_efficiency(u, q, h)
}

/// Power and flow are positive magnitudes. Pumping adds work to the water;
/// generation extracts work. No reciprocal efficiency occurs in this residual.
pub(crate) fn power_balance<D: DualNum<Primitive = f64> + Copy>(u: &Unit, q: D, h: D, p: D) -> D {
    let hydraulic = q * h * WATER_WEIGHT;
    let eta = hydraulic_efficiency(u, q, h);
    match u.mode {
        UnitMode::Pump => hydraulic - p * eta * u.electrical_efficiency.at(p),
        UnitMode::Generate => hydraulic * eta * u.electrical_efficiency.at(p) - p,
    }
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

/// Table segments that overlap the on-state power range.
fn on_state(x: &[f64], on: crate::Bounds) -> impl Iterator<Item = usize> + '_ {
    (0..x.len() - 1).filter(move |&i| x[i + 1] > on.min && x[i] < on.max)
}

pub(crate) fn validate_unit(u: &Unit) -> Result<(), Error> {
    let invalid = |message: &str| Error::Input(format!("{}: {message}", u.name));
    if u.mode == UnitMode::Pump && u.head.min <= 0. {
        return Err(invalid("pumping needs positive head"));
    }
    if u.mode == UnitMode::Generate && u.pump_characteristic.is_some() {
        return Err(invalid("a generating unit has no pump characteristic"));
    }
    if !u.electrical_efficiency.validate(u.mode, u.power) {
        return Err(invalid(
            "electrical efficiency must lie in (0,1], cover [p_min,p_max] and give increasing shaft power",
        ));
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
            unit.electrical_efficiency = match mode {
                UnitMode::Pump => 0.95.into(),
                UnitMode::Generate => TableCurve::new(vec![0., 15., 30.], vec![0.85, 0.94, 0.97])
                    .unwrap()
                    .into(),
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
