//! Validate the physical data and resolve named endpoints into incidence arrays.

use super::{Bounds, ScheduleCase, UnitMode};
use crate::Error;
use crate::UnitHistory;
use crate::hydraulics::passage::PreparedPassage;
use crate::operation::commitment_inequalities;
use std::collections::HashMap;

pub(crate) struct HeadReference {
    pub source: usize,
    pub target: usize,
    pub range: Bounds,
}
pub(crate) struct Topology {
    pub gross_heads: Vec<Option<HeadReference>>,
    pub unit_nodes: Vec<(usize, usize)>,
    pub unit_plants: Vec<usize>,
    pub plant_units: Vec<Vec<usize>>,
    pub plant_commitment: Vec<Vec<crate::operation::CommitmentInequality>>,
    pub exclusions: Vec<Vec<Vec<usize>>>,
    pub incidence: Vec<Vec<(usize, f64)>>,
    pub tunnel_nodes: Vec<(usize, usize)>,
    pub tunnel_outfalls: Vec<Option<usize>>,
    pub passages: Vec<Option<std::sync::Arc<PreparedPassage>>>,
    pub tunnel_incidence: Vec<Vec<(usize, f64)>>,
    pub unit_outfalls: Vec<Option<usize>>,
    pub unit_commitment: Vec<Vec<crate::operation::CommitmentInequality>>,
    /// What the water passes from the machines of each plant to its target.
    pub outlets: Vec<Option<std::sync::Arc<PreparedPassage>>>,
    /// Free outfalls from reservoirs into rivers, by river.
    pub river_passages: Vec<Option<std::sync::Arc<PreparedPassage>>>,
}

impl ScheduleCase {
    pub(crate) fn topology(&self) -> Result<Topology, Error> {
        let s = &self.system;
        let periods = self.prices.len();
        if periods == 0
            || self.grid.len() != periods + 1
            || !self.grid.iter().all(|v| v.is_finite())
            || !self
                .grid
                .windows(2)
                .all(|w| w[1] > w[0] && (3600. * (w[1] - w[0])).is_finite())
            || !self.prices.iter().all(|v| v.is_finite())
        {
            return Err(Error::Input(
                "finite increasing grid and one price per interval required".into(),
            ));
        }
        if self
            .previous_interval_hours
            .is_some_and(|h| !h.is_finite() || h <= 0.)
        {
            return Err(Error::Input(
                "the operating interval before the start needs a positive finite length".into(),
            ));
        }
        if self.transport_substeps == 0 {
            return Err(Error::Input(
                "positive transport quadrature subdivisions required".into(),
            ));
        }
        if s.reservoirs.is_empty() {
            return Err(Error::Input("at least one reservoir required".into()));
        }
        let mut nodes = HashMap::new();
        for name in s
            .reservoirs
            .iter()
            .map(|r| &r.name)
            .chain(s.junctions.iter().map(|j| &j.name))
            .chain(s.boundaries.iter().map(|b| &b.name))
        {
            let i = nodes.len();
            if name.is_empty() || nodes.insert(name.as_str(), i).is_some() {
                return Err(Error::Input(
                    "node names must be nonempty and unique".into(),
                ));
            }
        }
        for r in &s.reservoirs {
            r.storage.validate(&r.name)?;
            r.level.validate(r.storage, &r.name)?;
            if r.storage.min < 0.
                || r.storage.max <= r.storage.min
                || !r.storage.contains(r.initial_storage)
                || !r.water_value.is_finite()
            {
                return Err(Error::Input(format!(
                    "{}: invalid storage or initial state",
                    r.name
                )));
            }
        }
        if s.boundaries.iter().any(|b| !b.head.is_finite()) {
            return Err(Error::Input("finite boundary heads required".into()));
        }
        for j in &s.junctions {
            j.head.validate(&j.name)?;
        }
        let gross_node = |name: &str| -> Result<usize, Error> {
            nodes
                .get(name)
                .copied()
                .filter(|&i| i < s.reservoirs.len() || i >= s.reservoirs.len() + s.junctions.len())
                .ok_or_else(|| {
                    Error::Input(format!(
                        "gross head reference {name} must name a reservoir or boundary"
                    ))
                })
        };
        let head_range = |i: usize| {
            if i < s.reservoirs.len() {
                let r = &s.reservoirs[i];
                Bounds::new(
                    r.level.trial_level(r.storage.min),
                    r.level.trial_level(r.storage.max),
                )
            } else {
                let h = s.boundaries[i - s.reservoirs.len() - s.junctions.len()].head;
                Bounds::new(h, h)
            }
        };
        let mut plant_names = HashMap::new();
        let mut plant_nodes = Vec::new();
        for (i, p) in s.plants.iter().enumerate() {
            if p.name.is_empty() || plant_names.insert(p.name.as_str(), i).is_some() {
                return Err(Error::Input(
                    "plant names must be nonempty and unique".into(),
                ));
            }
            let source = *nodes
                .get(p.source.as_str())
                .ok_or_else(|| Error::Input(format!("{}: unknown intake", p.name)))?;
            let target = *nodes
                .get(p.target.as_str())
                .ok_or_else(|| Error::Input(format!("{}: unknown outlet", p.name)))?;
            if source == target
                || !p.flow_min.is_finite()
                || p.flow_min < 0.
                || !p.power_min.is_finite()
                || p.power_min < 0.
                || p.flow_max.is_some_and(|x| !x.is_finite() || x < p.flow_min)
                || p.power_max
                    .is_some_and(|x| !x.is_finite() || x < p.power_min)
            {
                return Err(Error::Input(format!("{}: invalid plant limits", p.name)));
            }
            if p.gross_head_source.is_some() || p.gross_head_target.is_some() {
                gross_node(p.gross_head_source.as_deref().unwrap_or(&p.source))?;
                gross_node(p.gross_head_target.as_deref().unwrap_or(&p.target))?;
            }
            plant_nodes.push((source, target));
        }
        let mut gross_heads = Vec::new();
        let mut unit_plants = Vec::new();
        let mut plant_units = vec![Vec::new(); s.plants.len()];
        let mut incidence = vec![Vec::new(); s.reservoirs.len() + s.junctions.len()];
        let mut unit_nodes = Vec::new();
        let mut unit_names = HashMap::new();
        let mut unit_outfalls = Vec::new();
        for (i, u) in s.units.iter().enumerate() {
            if u.name.is_empty() || unit_names.insert(u.name.as_str(), i).is_some() {
                return Err(Error::Input(
                    "unit names must be nonempty and unique".into(),
                ));
            }
            for (name, bounds) in [("flow", u.flow), ("power", u.power), ("head", u.head)] {
                bounds.validate(&format!("{} {name}", u.name))?;
            }
            u.operation.validate(&u.name, self.grid[0])?;
            if !u.minimum_efficiency.is_finite()
                || !(0. ..=1.).contains(&u.minimum_efficiency)
                || [u.gross_head_min, u.gross_head_max, u.startup_gross_head_min]
                    .into_iter()
                    .flatten()
                    .any(|v| !v.is_finite() || v < 0.)
            {
                return Err(Error::Input(format!(
                    "{}: invalid efficiency or gross head limit",
                    u.name
                )));
            }
            if u.flow.min < 0.
                || u.flow.max <= 0.
                || u.power.min < 0.
                || !u.loss_factor.is_finite()
                || u.loss_factor < 0.
            {
                return Err(Error::Input(format!(
                    "{}: invalid unit characteristic",
                    u.name
                )));
            }
            if u.pump_characteristic.is_none() {
                u.efficiency
                    .validate_domain(u.flow, u.head)
                    .map_err(|e| Error::Input(format!("{}: {e}", u.name)))?;
            }
            crate::hydraulics::machine::validate_unit(u)?;
            let plant = *plant_names
                .get(u.plant.as_str())
                .ok_or_else(|| Error::Input(format!("{}: unknown plant {}", u.name, u.plant)))?;
            let enabled = u.gross_head_min.is_some()
                || u.gross_head_max.is_some()
                || u.startup_gross_head_min.is_some()
                || self.operations.iter().any(|o| {
                    o.object == crate::Object::Unit(u.name.clone())
                        && matches!(
                            o.attribute,
                            crate::Attribute::GrossHeadMin
                                | crate::Attribute::GrossHeadMax
                                | crate::Attribute::StartupGrossHeadMin
                        )
                });
            gross_heads.push(if enabled {
                let p = &s.plants[plant];
                let a = gross_node(p.gross_head_source.as_deref().unwrap_or(&p.source))?;
                let b = gross_node(p.gross_head_target.as_deref().unwrap_or(&p.target))?;
                let (lo, hi) = (head_range(a), head_range(b));
                let range = if u.mode == UnitMode::Generate {
                    Bounds::new(lo.min - hi.max, lo.max - hi.min)
                } else {
                    Bounds::new(hi.min - lo.max, hi.max - lo.min)
                };
                Some(HeadReference {
                    source: a,
                    target: b,
                    range,
                })
            } else {
                None
            });
            unit_plants.push(plant);
            plant_units[plant].push(i);
            let (source, target) = plant_nodes[plant];
            if source == target {
                return Err(Error::Input(format!(
                    "{}: identical source and target",
                    u.name
                )));
            }
            let outfall = s.plants[plant]
                .discharge_river
                .as_ref()
                .map(|name| {
                    s.rivers
                        .iter()
                        .position(|r| &r.name == name)
                        .ok_or_else(|| {
                            Error::Input(format!("{}: unknown discharge river {name}", u.name))
                        })
                })
                .transpose()?;
            for (node, sign) in [(source, -1.), (target, 1.)] {
                if sign > 0. && outfall.is_some() {
                    continue;
                }
                if node < incidence.len() {
                    incidence[node].push((i, sign));
                }
            }
            unit_nodes.push((source, target));
            unit_outfalls.push(outfall);
        }
        let mut plant_commitment = Vec::new();
        let mut outlets = Vec::new();
        for (i, p) in s.plants.iter().enumerate() {
            if plant_units[i].is_empty() {
                return Err(Error::Input(format!("{}: plant has no units", p.name)));
            }
            let members: Vec<_> = plant_units[i].iter().map(|&g| &s.units[g]).collect();
            if members.iter().any(|g| g.mode != members[0].mode) {
                return Err(Error::Input(format!(
                    "{}: generating and pumping units need separate, oppositely connected plants",
                    p.name
                )));
            }
            if let Some(passage) = &p.outlet {
                passage
                    .validate_outlet()
                    .map_err(|e| Error::Input(format!("{}: {e}", p.name)))?;
                let maximum: f64 = members.iter().map(|g| g.flow.max).sum();
                if passage.measured_flows().max < maximum {
                    return Err(Error::Input(format!(
                        "{}: measured losses must cover the flow of all units",
                        p.name
                    )));
                }
            }
            let prepare = |passage| std::sync::Arc::new(PreparedPassage::new(passage));
            outlets.push(p.outlet.as_ref().map(prepare));
            p.operation.validate(&p.name)?;
            let histories: Vec<_> = members.iter().map(|g| &g.operation.history).collect();
            plant_commitment.push(commitment_inequalities(
                UnitHistory::state(&histories),
                p.operation.minimum_up_time,
                p.operation.minimum_down_time,
                &self.grid,
            ));
        }
        let mut exclusions = Vec::new();
        let mut exclusion_names = std::collections::HashSet::new();
        for rule in &s.commitment_exclusions {
            if rule.name.is_empty()
                || !exclusion_names.insert(&rule.name)
                || rule.groups.len() < 2
                || rule.groups.iter().any(Vec::is_empty)
            {
                return Err(Error::Input(
                    "mode exclusion needs a unique name and at least two nonempty groups".into(),
                ));
            }
            let mut seen = std::collections::HashSet::new();
            let mut groups = Vec::new();
            for group in &rule.groups {
                let mut units = Vec::new();
                for name in group {
                    let &g = unit_names.get(name.as_str()).ok_or_else(|| {
                        Error::Input(format!("{}: unknown exclusion unit {name}", rule.name))
                    })?;
                    if !seen.insert(g) {
                        return Err(Error::Input(format!(
                            "{}: repeated exclusion unit",
                            rule.name
                        )));
                    }
                    units.push(g);
                }
                groups.push(units);
            }
            if groups
                .iter()
                .filter(|group| group.iter().any(|&g| s.units[g].operation.history.was_on()))
                .count()
                > 1
            {
                return Err(Error::Input(format!(
                    "{}: initial units violate mode exclusion",
                    rule.name
                )));
            }
            for t in 0..periods {
                if groups
                    .iter()
                    .filter(|group| {
                        group.iter().any(|&g| {
                            self.commitment
                                .get(&s.units[g].name)
                                .is_some_and(|on| on[t])
                        })
                    })
                    .count()
                    > 1
                {
                    return Err(Error::Input(format!(
                        "{}: prescribed units violate mode exclusion",
                        rule.name
                    )));
                }
            }
            exclusions.push(groups);
        }
        for (name, values) in &self.inflows {
            if !s.reservoirs.iter().any(|r| &r.name == name)
                || values.len() != periods
                || !values.iter().all(|v| v.is_finite() && *v >= 0.)
            {
                return Err(Error::Input(format!(
                    "{name}: reservoir inflow must contain one finite nonnegative rate per interval"
                )));
            }
        }
        for (name, values) in &self.commitment {
            if !unit_names.contains_key(name.as_str()) || values.len() != periods {
                return Err(Error::Input(format!(
                    "{name}: commitment must contain one state per interval"
                )));
            }
        }
        let mut tunnel_nodes = Vec::new();
        let mut tunnel_outfalls = Vec::new();
        let mut tunnel_incidence = vec![Vec::new(); incidence.len()];
        let mut tunnel_names = HashMap::new();
        for (i, tunnel) in s.tunnels.iter().enumerate() {
            if tunnel.name.is_empty()
                || tunnel_names.insert(tunnel.name.as_str(), i).is_some()
                || !tunnel.capacity.is_finite()
                || tunnel.capacity < 0.
                || !tunnel.loss_factor.is_finite()
                || tunnel.loss_factor < 0.
                || !tunnel.opening.is_finite()
                || !(0. ..=1.).contains(&tunnel.opening)
            {
                return Err(Error::Input(format!(
                    "{}: invalid tunnel capacity, resistance or opening",
                    tunnel.name
                )));
            }
            tunnel
                .opening_history
                .validate(&tunnel.name, self.grid[0])?;
            if !tunnel
                .gate_positions
                .iter()
                .all(|v| v.is_finite() && (0. ..=1.).contains(v))
                || !tunnel.gate_positions.windows(2).all(|w| w[1] > w[0])
                || !(0. ..=1.).contains(&tunnel.previous_opening())
                || !tunnel.gate_adjustment_cost.is_finite()
                || tunnel.gate_adjustment_cost < 0.
                || (!tunnel.gate_positions.is_empty()
                    && tunnel.continuous_opening.is_none()
                    && (!tunnel.gate_positions.contains(&tunnel.opening)
                        || !tunnel.gate_positions.contains(&tunnel.previous_opening())))
            {
                return Err(Error::Input(format!(
                    "{}: gate positions must be ordered in [0,1], contain initial/static positions, and have a finite nonnegative adjustment cost",
                    tunnel.name
                )));
            }
            if let Some(range) = tunnel.continuous_opening {
                let admits = |b: f64| {
                    (b == 0. && tunnel.gate_positions == [0.]) || (range.min <= b && b <= range.max)
                };
                if !(range.min.is_finite() && range.max.is_finite())
                    || range.min <= 0.
                    || range.max > 1.
                    || range.min >= range.max
                    || !(tunnel.gate_positions.is_empty() || tunnel.gate_positions == [0.])
                    || !admits(tunnel.opening)
                    || !admits(tunnel.previous_opening())
                {
                    return Err(Error::Input(format!(
                        "{}: a continuous gate needs 0 < min < max <= 1, at most the closed position 0 listed, and static/initial openings it admits",
                        tunnel.name
                    )));
                }
            }
            if let Some(passage) = &tunnel.passage {
                if tunnel.loss_factor != 0. {
                    return Err(Error::Input(format!(
                        "{}: a passage replaces the loss factor, which must be zero",
                        tunnel.name
                    )));
                }
                passage
                    .validate()
                    .map_err(|e| Error::Input(format!("{}: {e}", tunnel.name)))?;
                let measured = passage.measured_flows();
                if measured.min > -tunnel.capacity || measured.max < tunnel.capacity {
                    return Err(Error::Input(format!(
                        "{}: measured losses must cover the capacity in both directions",
                        tunnel.name
                    )));
                }
            }
            let source = *nodes
                .get(tunnel.source.as_str())
                .ok_or_else(|| Error::Input(format!("{}: unknown source", tunnel.name)))?;
            let target = *nodes
                .get(tunnel.target.as_str())
                .ok_or_else(|| Error::Input(format!("{}: unknown target", tunnel.name)))?;
            if source == target {
                return Err(Error::Input(format!(
                    "{}: identical tunnel endpoints",
                    tunnel.name
                )));
            }
            let outfall = tunnel
                .discharge_river
                .as_ref()
                .map(|name| {
                    s.rivers
                        .iter()
                        .position(|r| &r.name == name)
                        .ok_or_else(|| {
                            Error::Input(format!("{}: unknown discharge river {name}", tunnel.name))
                        })
                })
                .transpose()?;
            tunnel_outfalls.push(outfall);
            for (node, sign) in [(source, -1.), (target, 1.)] {
                if sign > 0. && outfall.is_some() {
                    continue;
                }
                if node < tunnel_incidence.len() {
                    tunnel_incidence[node].push((i, sign));
                }
            }
            tunnel_nodes.push((source, target));
        }
        // An ideal (zero-resistance) open link equates its end heads; conservation
        // then determines its flow. That holds only on a forest of ideal links
        // whose trees contain at most one fixed-head node (reservoir or boundary).
        // A loop or a path between fixed heads would leave the flow split
        // undetermined, so it is rejected rather than given artificial friction.
        let junctions = s.reservoirs.len()..s.reservoirs.len() + s.junctions.len();
        let mut root: Vec<usize> = (0..nodes.len()).collect();
        let mut fixed: Vec<bool> = (0..nodes.len()).map(|n| !junctions.contains(&n)).collect();
        fn find(root: &mut [usize], mut n: usize) -> usize {
            while root[n] != n {
                root[n] = root[root[n]];
                n = root[n];
            }
            n
        }
        for (tunnel, &(a, b)) in s.tunnels.iter().zip(&tunnel_nodes) {
            if tunnel.passage.is_some() || tunnel.loss_factor > 0. {
                continue;
            }
            // An outfall leaves the target balance, so conservation would not
            // determine an ideal link's flow.
            if tunnel.discharge_river.is_some() {
                return Err(Error::Input(format!(
                    "{}: a zero-resistance link cannot discharge into a river",
                    tunnel.name
                )));
            }
            let (ra, rb) = (find(&mut root, a), find(&mut root, b));
            if ra == rb || (fixed[ra] && fixed[rb]) {
                return Err(Error::Input(format!(
                    "{}: zero-resistance links must form trees through pressure junctions with at most one reservoir or boundary; contract the nodes instead",
                    tunnel.name
                )));
            }
            root[rb] = ra;
            fixed[ra] |= fixed[rb];
        }
        let unit_commitment: Vec<_> = s
            .units
            .iter()
            .map(|u| {
                commitment_inequalities(
                    UnitHistory::state(&[&u.operation.history]),
                    u.operation.minimum_up_time,
                    u.operation.minimum_down_time,
                    &self.grid,
                )
            })
            .collect();
        for (i, u) in s.units.iter().enumerate() {
            if let Some(on) = self.commitment.get(&u.name)
                && unit_commitment[i].iter().any(|row| row.residual(on) > 0.)
            {
                return Err(Error::Input(format!(
                    "{}: prescribed commitment violates minimum operating times",
                    u.name
                )));
            }
        }
        for (p, members) in plant_units.iter().enumerate() {
            if members
                .iter()
                .all(|&g| self.commitment.contains_key(&s.units[g].name))
            {
                let on: Vec<_> = (0..periods)
                    .map(|t| {
                        members
                            .iter()
                            .any(|&g| self.commitment[&s.units[g].name][t])
                    })
                    .collect();
                if plant_commitment[p].iter().any(|row| row.residual(&on) > 0.) {
                    return Err(Error::Input(format!(
                        "{}: prescribed commitment violates plant operating times",
                        s.plants[p].name
                    )));
                }
            }
        }
        Ok(Topology {
            gross_heads,
            unit_nodes,
            unit_plants,
            plant_units,
            plant_commitment,
            exclusions,
            incidence,
            tunnel_nodes,
            tunnel_outfalls,
            passages: s
                .tunnels
                .iter()
                .map(|t| {
                    let passage = t.passage.as_ref()?;
                    let prepared = PreparedPassage::new(passage);
                    Some(std::sync::Arc::new(prepared))
                })
                .collect(),
            river_passages: s
                .rivers
                .iter()
                .map(|r| r.outfall(s))
                .collect::<Result<_, _>>()?,
            tunnel_incidence,
            unit_outfalls,
            unit_commitment,
            outlets,
        })
    }
}

impl super::River {
    /// The passage through which the source reservoir releases into this reach.
    fn outfall(
        &self,
        system: &super::HydroSystem,
    ) -> Result<Option<std::sync::Arc<PreparedPassage>>, Error> {
        let bad = |message: &str| Error::Input(format!("{}: {message}", self.name));
        self.gate.validate(&self.name)?;
        if self.gate.min < 0. || self.gate.max > 1. {
            return Err(bad("river gate bounds must lie in [0,1]"));
        }
        let source = system.reservoirs.iter().find(|r| r.name == self.source);
        let Some(source) = source else {
            if self.passage.is_some() {
                return Err(bad("a passage into a river needs a reservoir as source"));
            }
            if self.gate != Bounds::new(0., 1.) {
                return Err(bad("river junctions have no independent gates"));
            }
            return Ok(None);
        };
        let Some(passage) = &self.passage else {
            return Ok(None);
        };
        passage
            .validate()
            .and_then(|()| passage.validate_outfall())
            .and_then(|()| {
                if passage.has_gate() {
                    passage.validate_openings(self.gate)
                } else {
                    passage.validate_openings(Bounds::new(1., 1.))
                }
            })
            .map_err(bad)?;
        if !passage.has_gate() && self.gate.max < 1. {
            return Err(bad("a passage without a gate cannot be closed"));
        }
        let level = |v: f64| source.level.trial_level(v);
        if let Some(range) = passage.rated_levels()
            && !(range.contains(level(source.storage.min))
                && range.contains(level(source.storage.max)))
        {
            return Err(bad("every rating must cover the reservoir levels"));
        }
        if passage.measured_flows().max < self.capacity {
            return Err(bad("measured losses must cover the capacity"));
        }
        Ok(Some(std::sync::Arc::new(PreparedPassage::outfall(passage))))
    }
}

impl Topology {
    /// Water level behind the machines of a plant, for its total discharge and
    /// the level of its target.
    pub fn outlet_level<D: crate::hydraulics::passage::Number>(
        &self,
        plant: usize,
        flow: D,
        receiving: D,
    ) -> D {
        match &self.outlets[plant] {
            Some(passage) => passage.outlet_level(flow, receiving),
            None => receiving,
        }
    }
    /// Range of `outlet_level`.
    pub fn outlet_levels(&self, plant: usize, flow: Bounds, receiving: Bounds) -> Bounds {
        match &self.outlets[plant] {
            Some(passage) => passage.outlet_levels(flow, receiving),
            None => receiving,
        }
    }
}
