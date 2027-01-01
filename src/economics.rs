//! Monetary accounting in the case's currency and physical units.

use crate::Error;
use crate::hydraulics::physics::WATER_WEIGHT;
use serde::{Deserialize, Serialize};

/// Electrical energy in MWh per m³ at a supplied reference net head and
/// combined hydraulic and electrical efficiency.
pub fn energy_conversion_factor(head: f64, efficiency: f64) -> Result<f64, Error> {
    if !head.is_finite()
        || head < 0.
        || !efficiency.is_finite()
        || efficiency <= 0.
        || efficiency > 1.
    {
        return Err(Error::Input(
            "reference head must be finite and nonnegative and efficiency must be in (0, 1]".into(),
        ));
    }
    Ok((WATER_WEIGHT / 3600.) * head * efficiency)
}

/// Value per m³ at a supplied energy price and conversion factor. Add a
/// downstream value only for generation beyond that represented by the factor.
pub fn volume_water_value(
    energy_value: f64,
    conversion_factor: f64,
    downstream_value: f64,
) -> Result<f64, Error> {
    if !energy_value.is_finite()
        || !conversion_factor.is_finite()
        || conversion_factor < 0.
        || !downstream_value.is_finite()
    {
        return Err(Error::Input(
            "water values must be finite and the conversion factor nonnegative".into(),
        ));
    }
    let value = energy_value * conversion_factor + downstream_value;
    if !value.is_finite() {
        return Err(Error::Input("volumetric water value overflow".into()));
    }
    Ok(value)
}

/// Economic components in the case's currency. Costs are subtracted from
/// revenue. Inventory values measure changes over the scheduling horizon.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct ObjectiveComponents {
    /// The changes for these groups are included in reservoir_value, also those of
    /// river water that the groups value.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub terminal_income: Vec<crate::TerminalIncome>,
    /// Generation revenue less the cost of electricity used for pumping.
    pub energy_revenue: f64,
    pub reservoir_value: f64,
    pub transit_value: f64,
    /// Value of all water left at the end, and not its change. Cuts state it with
    /// their constants. Constant water values count from an empty reservoir or river.
    pub remaining_water_value: f64,
    pub reserve_revenue: f64,
    pub reserve_shortfall_cost: f64,
    /// Costs of starting and of stopping units, plants and rivers.
    pub startup_cost: f64,
    pub shutdown_cost: f64,
    pub gate_adjustment_cost: f64,
    /// Cost of what exceeds the limits, over all limits.
    pub limit_cost: f64,
}

impl ObjectiveComponents {
    pub fn total(&self) -> f64 {
        self.energy_revenue + self.reservoir_value + self.transit_value + self.reserve_revenue
            - self.startup_cost
            - self.shutdown_cost
            - self.gate_adjustment_cost
            - self.limit_cost
            - self.reserve_shortfall_cost
    }

    /// Income during the horizon plus the value of all water left at its end.
    ///
    /// `total` counts the change in the value of water. Its optima from different
    /// initial volumes or cut tables therefore have different zeros, while these
    /// incomes can be compared and averaged, as
    /// [`crate::StorageSamples::value`] needs.
    pub fn income_to_go(&self) -> f64 {
        self.total() - self.reservoir_value - self.transit_value + self.remaining_water_value
    }
}

/// Express the change in stored-water value through conserved water fluxes.
/// On the balance equations this equals terminal value minus initial value.
/// It removes the large, physically redundant storage-range gradient from the
/// numerical objective; internal transfers carry differences in water value.
pub(crate) fn water_value_change(
    topology: &crate::model::Topology,
    routing: &crate::river::Routing,
    operating: &crate::operation::data::OperatingData,
    layout: &crate::model::time_layout::HydraulicLayout,
    terminal: &crate::terminal::TerminalValues,
) -> crate::numerics::LinearForm {
    let mut value = crate::numerics::LinearForm::default();
    for (r, &price) in terminal.linear.iter().enumerate() {
        let mesh = layout.node(r);
        for t in 0..mesh.dt.len() {
            let mut net = routing.reservoir_net[r][t].clone();
            net.constant += operating.reservoirs[r].inflow[mesh.interval[t]];
            for &(g, sign) in &topology.unit_incidence[r] {
                *net.coefficients
                    .entry((routing.discharges).unit(g, layout.unit_flow(g).cell_at(mesh.grid[t])))
                    .or_default() += sign;
            }
            for &(e, sign) in &topology.tunnel_incidence[r] {
                *net.coefficients
                    .entry((routing.discharges).tunnel(e, layout.tunnel(e).cell_at(mesh.grid[t])))
                    .or_default() += sign;
            }
            value.add_scaled(&net, 3600. * mesh.dt[t] * price);
        }
    }
    for (r, &price) in terminal.transit.iter().enumerate() {
        value.add_scaled(routing.inventory[r].last().unwrap(), price);
        value.add_scaled(&routing.inventory[r][0], -price);
    }
    value
}

/// `Σ c |b_t − b_{t−1}|` over the gates that cost something to move. The first
/// movement is free if the opening before the start is unknown.
pub(crate) fn gate_adjustment_cost(tunnels: &[crate::Tunnel], openings: &[Vec<f64>]) -> f64 {
    tunnels
        .iter()
        .zip(openings)
        .filter_map(|(tunnel, row)| Some((tunnel.gate.as_ref()?, row)))
        .map(|(gate, row)| {
            let mut previous = gate.history.last().unwrap_or(row[0]);
            row.iter()
                .map(|&a| {
                    let cost = (a - previous).abs() * gate.adjustment_cost;
                    previous = a;
                    cost
                })
                .sum::<f64>()
        })
        .sum()
}
