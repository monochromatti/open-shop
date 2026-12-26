//! Physical input data. Names are resolved once before numerical assembly.

pub(crate) mod prepared;
pub(crate) mod time_layout;

use crate::Error;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

mod topology;
pub(crate) use topology::Topology;

/// Finite lower and upper bounds, in the quantity's documented units.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Bounds {
    pub min: f64,
    pub max: f64,
}

impl Bounds {
    /// Enclose interval addition with an outward-rounded scalar product.
    pub(crate) fn add_scaled(self, scale: f64, other: Self) -> Self {
        let first = scale * other.min;
        let last = scale * other.max;
        Self::new(
            (self.min + first.min(last).next_down()).next_down(),
            (self.max + first.max(last).next_up()).next_up(),
        )
    }

    pub fn new(min: f64, max: f64) -> Self {
        Self { min, max }
    }
    pub fn contains(self, value: f64) -> bool {
        value.is_finite() && self.min <= value && value <= self.max
    }
    pub(crate) fn validate(self, name: &str) -> Result<(), Error> {
        if self.min.is_finite() && self.max.is_finite() && self.min <= self.max {
            Ok(())
        } else {
            Err(Error::Input(format!(
                "{name}: finite ordered bounds required"
            )))
        }
    }
}

/// Reservoir elevation in metres as a function of storage in m³.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum StorageCurve {
    Polynomial {
        reference_volume: f64,
        elevation: f64,
        slope: f64,
        curvature: f64,
    },
    Table(crate::TableCurve),
}
impl StorageCurve {
    pub fn level(&self, volume: f64) -> Result<f64, Error> {
        if let Self::Table(c) = self {
            return c.value(volume);
        }
        let value = self.trial_level(volume);
        if !volume.is_finite() || !value.is_finite() {
            return Err(Error::Input("nonfinite level coordinate or value".into()));
        }
        Ok(value)
    }
    pub(crate) fn trial_level(&self, volume: f64) -> f64 {
        match self {
            Self::Polynomial {
                reference_volume,
                elevation,
                slope,
                curvature,
            } => {
                let v = volume - reference_volume;
                elevation + slope * v + curvature * v * v
            }
            Self::Table(c) => c.extended_value(volume),
        }
    }
    /// Exact integral mean, symmetric and well-defined at equal volumes.
    pub fn mean_level(&self, before: f64, after: f64) -> Result<f64, Error> {
        if let Self::Table(c) = self {
            return c.mean_value(before, after);
        }
        let value = self.trial_mean_level(before, after);
        if !before.is_finite() || !after.is_finite() || !value.is_finite() {
            return Err(Error::Input(
                "nonfinite mean-level coordinate or value".into(),
            ));
        }
        Ok(value)
    }
    pub(crate) fn trial_mean_level(&self, before: f64, after: f64) -> f64 {
        match self {
            Self::Polynomial {
                reference_volume,
                elevation,
                slope,
                curvature,
            } => crate::hydraulics::physics::polynomial_mean_level(
                *reference_volume,
                *elevation,
                *slope,
                *curvature,
                before,
                after,
            ),
            Self::Table(c) => c.mean_data(before, after).value,
        }
    }
    /// The volume within `range` at which the level is `h`, by bisection:
    /// the level rises with volume.
    pub(crate) fn volume_at(&self, h: f64, range: Bounds) -> f64 {
        let (mut low, mut high) = (range.min, range.max);
        for _ in 0..60 {
            let middle = 0.5 * (low + high);
            if self.trial_level(middle) < h {
                low = middle;
            } else {
                high = middle;
            }
        }
        low
    }

    pub(crate) fn mean_data(
        &self,
        before: f64,
        after: f64,
    ) -> crate::numerics::curve::Derivatives2 {
        match self {
            Self::Table(c) => c.mean_data(before, after),
            Self::Polynomial {
                reference_volume,
                slope,
                curvature,
                ..
            } => {
                let a = before - reference_volume;
                let b = after - reference_volume;
                crate::numerics::curve::Derivatives2 {
                    value: self.trial_mean_level(before, after),
                    gradient: [
                        slope / 2. + curvature * (2. * a + b) / 3.,
                        slope / 2. + curvature * (a + 2. * b) / 3.,
                    ],
                    hessian: [
                        [2. * curvature / 3., curvature / 3.],
                        [curvature / 3., 2. * curvature / 3.],
                    ],
                }
            }
        }
    }
    /// Integral of level from the polynomial reference or first table coordinate, m⁴.
    pub fn potential(&self, volume: f64) -> Result<f64, Error> {
        self.level(volume)?;
        Ok(match self {
            Self::Polynomial {
                reference_volume,
                elevation,
                slope,
                curvature,
            } => {
                let v = volume - reference_volume;
                elevation * v + slope * v * v / 2. + curvature * v * v * v / 3.
            }
            Self::Table(c) => {
                c.mean_value(c.coordinates()[0], volume)? * (volume - c.coordinates()[0])
            }
        })
    }
    pub(crate) fn validate(&self, bounds: Bounds, name: &str) -> Result<(), Error> {
        let valid = match self {
            Self::Polynomial {
                reference_volume,
                elevation,
                slope,
                curvature,
            } => {
                [reference_volume, elevation, slope, curvature]
                    .iter()
                    .all(|v| v.is_finite())
                    && [bounds.min, bounds.max].iter().all(|v| {
                        let derivative = slope + 2. * curvature * (v - reference_volume);
                        derivative.is_finite() && derivative >= 0.
                    })
            }
            Self::Table(c) => {
                c.coordinates()[0] <= bounds.min
                    && bounds.max <= c.coordinates()[c.coordinates().len() - 1]
                    && c.values().windows(2).all(|w| w[1] >= w[0])
            }
        };
        if !valid
            || ![bounds.min, bounds.max]
                .iter()
                .all(|&v| self.level(v).is_ok())
        {
            return Err(Error::Input(format!(
                "{name}: storage level curve must cover storage bounds and be finite and nondecreasing"
            )));
        }
        Ok(())
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Reservoir {
    pub name: String,
    pub storage: Bounds,
    pub initial_storage: f64,
    #[serde(default)]
    pub operation: crate::ReservoirOperation,
    pub level: StorageCurve,
    /// Terminal marginal value, in currency/m³.
    #[serde(default)]
    pub water_value: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Boundary {
    pub name: String,
    pub head: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Junction {
    pub name: String,
    pub head: Bounds,
}

/// Signed flow through a passive pressure connection. A closed opening
/// disconnects pressure and fixes flow to zero; it does not equate the heads.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Tunnel {
    pub name: String,
    pub source: String,
    pub target: String,
    pub capacity: f64,
    pub loss_factor: f64,
    /// Forward water destination; target remains the pressure reference.
    #[serde(default)]
    pub discharge_river: Option<String>,
    /// Head multiplier in `[0, 1]` when no gate-loss curve is supplied.
    pub opening: f64,
    #[serde(default)]
    pub gate_positions: Vec<f64>,
    /// Continuously adjustable open range `[min, max]` with `min > 0`, chosen
    /// per control interval and held over hydraulic steps. `gate_positions`
    /// may then list only `0`, which permits exact closure.
    #[serde(default)]
    pub continuous_opening: Option<Bounds>,
    #[serde(default)]
    pub initial_opening: Option<f64>,
    #[serde(default)]
    pub gate_adjustment_cost: f64,
    /// Additional signed-flow resistance as a function of gate position.
    #[serde(default)]
    pub gate_loss_factor_curve: Option<crate::TableCurve>,
    /// Mouth at the source end; without it the end is always submerged.
    #[serde(default)]
    pub source_mouth: Option<TunnelMouth>,
    /// Mouth at the target end; without it the end is always submerged.
    #[serde(default)]
    pub target_mouth: Option<TunnelMouth>,
    /// Physical description that replaces `loss_factor` (then zero), the
    /// gate-loss curve and the mouths. `opening` sets the height of its gate.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub passage: Option<crate::Passage>,
}

/// A tunnel mouth at `elevation` (m). Below its water level the mouth is
/// submerged; above, a receiving mouth discharges freely at `elevation` and a
/// supplying mouth draws through an inlet weir, `|Q| ≤ C [H − elevation]₊^{3/2}`
/// with `weir_coefficient` C in m^{3/2}/s (for a rectangular crest of width W,
/// C ≈ 1.7 W).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TunnelMouth {
    pub elevation: f64,
    pub weir_coefficient: f64,
}

impl Tunnel {
    pub fn new(
        name: impl Into<String>,
        source: impl Into<String>,
        target: impl Into<String>,
        capacity: f64,
        loss_factor: f64,
    ) -> Self {
        Self {
            name: name.into(),
            source: source.into(),
            target: target.into(),
            capacity,
            loss_factor,
            opening: 1.,
            gate_positions: vec![],
            continuous_opening: None,
            initial_opening: None,
            gate_adjustment_cost: 0.,
            gate_loss_factor_curve: None,
            discharge_river: None,
            source_mouth: None,
            target_mouth: None,
            passage: None,
        }
    }
    /// A tunnel described by the elements that water passes from source to
    /// target. Optimization does not support it yet.
    pub fn with_passage(
        name: impl Into<String>,
        source: impl Into<String>,
        target: impl Into<String>,
        capacity: f64,
        passage: crate::Passage,
    ) -> Self {
        Self {
            passage: Some(passage),
            ..Self::new(name, source, target, capacity, 0.)
        }
    }
}

/// Turbine hydraulic efficiency, before electrical conversion.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Efficiency {
    Quadratic {
        peak: f64,
        #[serde(default)]
        best_flow: f64,
        #[serde(default)]
        flow_curvature: f64,
        #[serde(default)]
        best_head: f64,
        #[serde(default)]
        head_curvature: f64,
    },
    Table(crate::TurbineTable),
}
impl Efficiency {
    pub fn constant(value: f64) -> Self {
        Self::Quadratic {
            peak: value,
            best_flow: 0.,
            flow_curvature: 0.,
            best_head: 0.,
            head_curvature: 0.,
        }
    }
    pub fn value(&self, flow: f64, head: f64) -> Result<f64, Error> {
        if !flow.is_finite() || !head.is_finite() {
            return Err(Error::Input("nonfinite efficiency coordinate".into()));
        }
        match self {
            Self::Quadratic { .. } => Ok(self.trial_value(flow, head)),
            Self::Table(c) => c.efficiency(flow, head),
        }
    }
    pub(crate) fn trial_value(&self, flow: f64, head: f64) -> f64 {
        match self {
            Self::Quadratic {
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
                flow,
                head,
            ),
            Self::Table(c) => c.trial_efficiency(flow, head),
        }
    }
    fn validate_domain(&self, flow: Bounds, head: Bounds) -> Result<(), Error> {
        match self {
            Self::Quadratic {
                peak,
                best_flow,
                flow_curvature,
                best_head,
                head_curvature,
            } => {
                if ![peak, best_flow, flow_curvature, best_head, head_curvature]
                    .iter()
                    .all(|v| v.is_finite())
                    || *peak <= 0.
                    || *peak > 1.
                    || *flow_curvature < 0.
                    || *head_curvature < 0.
                    || [flow.min, flow.max].iter().any(|&q| {
                        [head.min, head.max]
                            .iter()
                            .any(|&h| !self.trial_value(q, h).is_finite())
                    })
                {
                    return Err(Error::Input("invalid quadratic turbine efficiency".into()));
                }
                Ok(())
            }
            Self::Table(c) => c.validate_domain(flow, head),
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum UnitMode {
    #[default]
    Generate,
    Pump,
}
impl UnitMode {
    pub fn power_sign(self) -> f64 {
        match self {
            Self::Generate => 1.,
            Self::Pump => -1.,
        }
    }
}

/// Common intake, outlet and operating restrictions for units at one station.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Plant {
    pub name: String,
    pub source: String,
    pub target: String,
    #[serde(default)]
    pub discharge_river: Option<String>,
    #[serde(default)]
    pub flow_min: f64,
    #[serde(default)]
    pub flow_max: Option<f64>,
    #[serde(default)]
    pub power_min: f64,
    #[serde(default)]
    pub power_max: Option<f64>,
    #[serde(default)]
    pub tailwater_curve: Option<crate::TableCurve>,
    /// Tailrace loss by total discharge and receiving level; replaces
    /// `tailwater_curve` when the loss also depends on the downstream level.
    #[serde(default)]
    pub tailrace_loss: Option<TailraceLoss>,
    #[serde(default)]
    pub outlet_head_floor: Option<f64>,
    /// Reservoir/boundary references before hydraulic losses; defaults to plant endpoints.
    #[serde(default)]
    pub gross_head_source: Option<String>,
    #[serde(default)]
    pub gross_head_target: Option<String>,
    #[serde(default)]
    pub operation: crate::PlantOperation,
}
impl Plant {
    pub fn new(
        name: impl Into<String>,
        source: impl Into<String>,
        target: impl Into<String>,
    ) -> Self {
        Self {
            name: name.into(),
            source: source.into(),
            target: target.into(),
            discharge_river: None,
            flow_min: 0.,
            flow_max: None,
            power_min: 0.,
            power_max: None,
            tailwater_curve: None,
            tailrace_loss: None,
            outlet_head_floor: None,
            gross_head_source: None,
            gross_head_target: None,
            operation: Default::default(),
        }
    }
}
/// Common tailrace head loss `L(Q, z)` in m, from total plant discharge `Q`
/// (m³/s) and receiving water level `z` (m). `curves[i]` gives the loss at
/// `receiving_levels[i]`; the loss is linear in `z` between those levels and
/// holds the nearest curve outside them. The receiving level is the raw
/// downstream head, before any `outlet_head_floor`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "TailraceLossData", into = "TailraceLossData")]
pub struct TailraceLoss {
    data: TailraceLossData,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct TailraceLossData {
    receiving_levels: Vec<f64>,
    curves: Vec<crate::TableCurve>,
}
impl From<TailraceLoss> for TailraceLossData {
    fn from(t: TailraceLoss) -> Self {
        t.data
    }
}
impl TryFrom<TailraceLossData> for TailraceLoss {
    type Error = Error;
    fn try_from(d: TailraceLossData) -> Result<Self, Error> {
        Self::new(d.receiving_levels, d.curves)
    }
}
impl TailraceLoss {
    pub fn new(receiving_levels: Vec<f64>, curves: Vec<crate::TableCurve>) -> Result<Self, Error> {
        if receiving_levels.is_empty()
            || receiving_levels.len() != curves.len()
            || !receiving_levels.iter().all(|v| v.is_finite())
            || !receiving_levels.windows(2).all(|w| w[1] > w[0])
            || curves.iter().any(|c| {
                c.coordinates()[0] != 0.
                    || c.values().iter().any(|x| *x < 0.)
                    || c.values().windows(2).any(|w| w[1] < w[0])
            })
        {
            return Err(Error::Input(
                "tailrace loss needs ordered finite receiving levels and nonnegative, nondecreasing loss curves from zero discharge".into(),
            ));
        }
        Ok(Self {
            data: TailraceLossData {
                receiving_levels,
                curves,
            },
        })
    }
    pub fn receiving_levels(&self) -> &[f64] {
        &self.data.receiving_levels
    }
    pub fn curves(&self) -> &[crate::TableCurve] {
        &self.data.curves
    }
    /// Loss in m; discharge must lie in the domain of the curves interpolated
    /// at this receiving level.
    pub fn value(&self, discharge: f64, receiving_level: f64) -> Result<f64, Error> {
        self.family().value(discharge, receiving_level)
    }
    pub(crate) fn family(&self) -> crate::LevelFlowCurve {
        crate::LevelFlowCurve::family(self.data.receiving_levels.clone(), self.data.curves.clone())
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CommitmentExclusion {
    pub name: String,
    pub groups: Vec<Vec<String>>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Unit {
    pub name: String,
    pub plant: String,
    #[serde(default)]
    pub mode: UnitMode,
    /// On-state magnitudes; pumping consumption is positive here and in results.
    pub flow: Bounds,
    pub power: Bounds,
    pub head: Bounds,
    pub efficiency: Efficiency,
    #[serde(default)]
    pub minimum_efficiency: f64,
    #[serde(default)]
    pub gross_head_min: Option<f64>,
    #[serde(default)]
    pub gross_head_max: Option<f64>,
    #[serde(default)]
    pub startup_gross_head_min: Option<f64>,
    #[serde(default)]
    pub pump_characteristic: Option<crate::PumpCharacteristic>,
    #[serde(default = "one")]
    pub motor_efficiency: f64,
    #[serde(default)]
    pub generator_efficiency_curve: Option<crate::TableCurve>,
    #[serde(default)]
    pub loss_factor: f64,
    #[serde(default)]
    pub operation: crate::UnitOperation,
    #[serde(default)]
    pub reserve: crate::ReserveQualification,
}
impl Unit {
    pub fn new(
        name: impl Into<String>,
        plant: impl Into<String>,
        flow: Bounds,
        power: Bounds,
        head: Bounds,
        efficiency: Efficiency,
    ) -> Self {
        Self {
            name: name.into(),
            plant: plant.into(),
            mode: UnitMode::Generate,
            flow,
            power,
            head,
            efficiency,
            minimum_efficiency: 0.,
            gross_head_min: None,
            gross_head_max: None,
            startup_gross_head_min: None,
            pump_characteristic: None,
            motor_efficiency: 1.,
            generator_efficiency_curve: None,
            loss_factor: 0.,
            operation: Default::default(),
            reserve: Default::default(),
        }
    }
    /// Electrical output or consumption, MW, at discharge and net working head.
    pub fn power(&self, flow: f64, head: f64) -> Result<f64, Error> {
        if !flow.is_finite() || !head.is_finite() {
            return Err(Error::Input("nonfinite power coordinates".into()));
        }
        if flow < 0. || flow * head < 0. {
            return Err(Error::Input(
                "machine discharge and hydraulic work must be nonnegative".into(),
            ));
        }
        if flow == 0. {
            return Ok(0.);
        }
        let eta = if let Some(c) = &self.pump_characteristic {
            c.efficiency(head)?
        } else {
            self.efficiency.value(flow, head)?
        };
        if !eta.is_finite()
            || !(0. ..=1.).contains(&eta)
            || (self.mode == UnitMode::Pump && eta == 0.)
        {
            return Err(Error::Input("power requires physical hydraulic efficiency in [0,1], strictly positive for pumping".into()));
        }
        let hydraulic = 0.00981 * flow * head;
        match self.mode {
            UnitMode::Pump => crate::hydraulics::machine::motor_input(self, hydraulic / eta),
            UnitMode::Generate => match &self.generator_efficiency_curve {
                Some(c) => {
                    crate::hydraulics::machine::electrical_power(c, self.power, hydraulic * eta)
                }
                None => Ok(hydraulic * eta),
            },
        }
    }
    pub(crate) fn trial_power(&self, flow: f64, head: f64) -> f64 {
        if flow == 0. {
            return 0.;
        }
        let eta = if let Some(c) = &self.pump_characteristic {
            c.trial_efficiency(head)
        } else {
            self.efficiency.trial_value(flow, head)
        };
        let hydraulic = 0.00981 * flow * head;
        match self.mode {
            UnitMode::Pump => {
                crate::hydraulics::machine::motor_input(self, hydraulic / eta).unwrap_or(f64::NAN)
            }
            UnitMode::Generate => {
                self.generator_efficiency_curve
                    .as_ref()
                    .map_or(hydraulic * eta, |c| {
                        crate::hydraulics::machine::electrical_power(c, self.power, hydraulic * eta)
                            .unwrap_or(f64::NAN)
                    })
            }
        }
    }
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HydroSystem {
    #[serde(default)]
    pub plants: Vec<Plant>,
    #[serde(default)]
    pub commitment_exclusions: Vec<CommitmentExclusion>,
    pub reservoirs: Vec<Reservoir>,
    #[serde(default)]
    pub junctions: Vec<Junction>,
    #[serde(default)]
    pub boundaries: Vec<Boundary>,
    pub units: Vec<Unit>,
    #[serde(default)]
    pub tunnels: Vec<Tunnel>,
    #[serde(default)]
    pub tunnel_interlocks: Vec<crate::TunnelInterlock>,
    #[serde(default)]
    pub rivers: Vec<River>,
}

/// A river reach with a fixed travel time. Reservoir sources have optimized
/// releases. Other source/target names denote internal river junctions; all
/// arriving water is divided according to the outgoing allocation fractions.
/// Discharge is m³/s, delay and history times are hours, inventory is m³.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct River {
    #[serde(default)]
    pub operation: crate::RiverOperation,
    #[serde(default)]
    pub law: crate::RiverLaw,
    #[serde(default = "gate_range")]
    pub gate: Bounds,
    pub name: String,
    pub source: String,
    pub target: String,
    pub capacity: f64,
    #[serde(default)]
    pub transport: crate::RiverTransport,
    #[serde(default = "one")]
    pub allocation: f64,
    /// Natural inflow entering the top of this reach, after allocation.
    #[serde(default)]
    pub inflow: f64,
    /// Terminal inventory value, currency/m³.
    #[serde(default)]
    pub water_value: f64,
    /// Historical release intervals; omitted history means zero past release.
    #[serde(default)]
    pub history_grid: Vec<f64>,
    #[serde(default)]
    pub history_release: Vec<f64>,
    /// Optional polynomial rates on the historical intervals, in the
    /// Bernstein basis. When supplied, `history_release` contains their means.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub history_bernstein: Vec<Vec<f64>>,
}

fn gate_range() -> Bounds {
    Bounds::new(0., 1.)
}

fn one() -> f64 {
    1.
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ScheduleCase {
    /// Coupled terminal income. Replaces scalar water values for participating reservoirs.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub terminal_values: Vec<crate::TerminalValueGroup>,
    #[serde(default)]
    pub reserve_groups: Vec<crate::ReserveGroup>,
    #[serde(default)]
    pub soft_constraints: Vec<crate::SoftConstraint>,
    #[serde(default)]
    pub flow_requirements: Vec<crate::FlowRequirement>,
    /// Initial subdivisions per operating interval where a flow-dependent
    /// reach needs held release rates. The solver refines this projection
    /// independently of the hydraulic grid.
    #[serde(default = "default_transport_substeps")]
    pub transport_substeps: usize,
    #[serde(default)]
    pub operations: Vec<crate::OperationalSeries>,
    pub system: HydroSystem,
    /// Control-interval boundaries, hours. Durations may differ.
    pub grid: Vec<f64>,
    /// Currency/MWh, one value per control interval.
    pub prices: Vec<f64>,
    /// Reservoir inflows in m³/s; omitted reservoirs have zero inflow.
    #[serde(default)]
    pub inflows: BTreeMap<String, Vec<f64>>,
    /// Prescribed on/off states. Unspecified units are optimized.
    #[serde(default)]
    pub commitment: BTreeMap<String, Vec<bool>>,
}

fn default_transport_substeps() -> usize {
    1
}

impl ScheduleCase {
    /// Construct case data from a watercourse, control grid and electricity prices.
    /// Add inflows, prescribed commitments and operating restrictions through the
    /// public fields. `SchedulingProblem::new` validates the complete case.
    pub fn new(system: HydroSystem, grid: Vec<f64>, prices: Vec<f64>) -> Self {
        Self {
            system,
            grid,
            prices,
            terminal_values: vec![],
            inflows: BTreeMap::new(),
            commitment: BTreeMap::new(),
            operations: vec![],
            transport_substeps: 1,
            flow_requirements: vec![],
            soft_constraints: vec![],
            reserve_groups: vec![],
        }
    }
    /// Add operating boundaries within the same horizon. Prices, inflows and
    /// prescribed unit states retain their values on each original interval.
    /// Absolute operating times and existing river averaging windows are kept.
    /// The refined grid permits free controls to change at its new boundaries.
    pub fn with_grid(&self, grid: Vec<f64>) -> Result<Self, Error> {
        let mesh = crate::numerics::time_grid::TimeDiscretization::new(&self.grid, &grid)?;
        let mut case = self.clone();
        case.prices = mesh.hold_row(&self.prices)?;
        for rates in case.inflows.values_mut() {
            *rates = mesh.hold_row(rates)?;
        }
        for on in case.commitment.values_mut() {
            *on = mesh.hold_row(on)?;
        }
        for river in &mut case.system.rivers {
            let operation = &mut river.operation;
            if !river.law.is_delta()
                && matches!(
                    operation.arrival_policy,
                    crate::ArrivalPolicy::IntervalAverage
                )
                && operation.arrival_window_grid.is_empty()
            {
                operation.arrival_window_grid.clone_from(&self.grid);
            }
        }
        case.grid = grid;
        Ok(case)
    }

    pub(crate) fn inflow(&self, r: usize, t: usize) -> f64 {
        self.inflows
            .get(&self.system.reservoirs[r].name)
            .map_or(0., |v| v[t])
    }
}
