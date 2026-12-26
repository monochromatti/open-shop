//! Validate the physical data and resolve named endpoints into incidence arrays.

use super::{Bounds, ScheduleCase};
use crate::Error;
use crate::hydraulics::passage::PreparedPassage;
use std::collections::HashMap;

pub(crate) struct Topology {
    pub unit_nodes: Vec<(usize, usize)>,
    pub unit_plants: Vec<usize>,
    pub plant_units: Vec<Vec<usize>>,
    pub exclusions: Vec<Vec<Vec<usize>>>,
    pub incidence: Vec<Vec<(usize, f64)>>,
    /// Source and target. A tunnel that ends in a river meets no level there:
    /// its target is then the source, and its law ignores it.
    pub tunnel_nodes: Vec<(usize, usize)>,
    pub tunnel_outfalls: Vec<Option<usize>>,
    pub passages: Vec<Option<std::sync::Arc<PreparedPassage>>>,
    pub tunnel_incidence: Vec<Vec<(usize, f64)>>,
    pub unit_outfalls: Vec<Option<usize>>,
    /// What the water passes from the machines of each plant to its target.
    pub outlets: Vec<Option<std::sync::Arc<PreparedPassage>>>,
    /// The reservoir from which a river starts. None after a river junction.
    pub river_sources: Vec<Option<usize>>,
}

impl ScheduleCase {
    pub(crate) fn topology(&self) -> Result<Topology, Error> {
        let s = &self.system;
        if self.grid.len() < 2
            || !self.grid.iter().all(|v| v.is_finite())
            || !self
                .grid
                .windows(2)
                .all(|w| w[1] > w[0] && (3600. * (w[1] - w[0])).is_finite())
        {
            return Err(Error::Input(
                "a finite increasing grid of at least one interval is required".into(),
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
        for j in &s.junctions {
            j.head.validate(&j.name)?;
        }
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
            if source == target {
                return Err(Error::Input(format!("{}: intake equals outlet", p.name)));
            }
            plant_nodes.push((source, target));
        }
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
            u.history.validate(&u.name, self.grid[0])?;
            if !u.minimum_efficiency.is_finite() || !(0. ..=1.).contains(&u.minimum_efficiency) {
                return Err(Error::Input(format!(
                    "{}: invalid least efficiency",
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
                .filter(|group| group.iter().any(|&g| s.units[g].history.was_on()))
                .count()
                > 1
            {
                return Err(Error::Input(format!(
                    "{}: initial units violate mode exclusion",
                    rule.name
                )));
            }
            exclusions.push(groups);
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
            {
                return Err(Error::Input(format!(
                    "{}: invalid tunnel capacity or resistance",
                    tunnel.name
                )));
            }
            let river = |name: &str| s.rivers.iter().position(|r| r.name == name);
            // Water falls into a target that is no node but a river.
            let node = nodes.get(tunnel.target.as_str()).copied();
            let fall = river(&tunnel.target).filter(|_| node.is_none());
            if let Some(gate) = &tunnel.gate {
                gate.validate(&tunnel.name, self.grid[0])?;
                // Shut is a state without a pressure law, not the end of a range.
                if fall.is_none()
                    && gate
                        .openings
                        .iter()
                        .map(|o| o.range())
                        .any(|r| r.min == 0. && r.max > 0.)
                {
                    return Err(Error::Input(format!(
                        "{}: list the shut gate, 0, apart from a range that starts above 0",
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
                let least = if fall.is_some() { 0. } else { -tunnel.capacity };
                if measured.min > least || measured.max < tunnel.capacity {
                    return Err(Error::Input(format!(
                        "{}: measured losses must cover the capacity in every direction of flow",
                        tunnel.name
                    )));
                }
            }
            let source = *nodes
                .get(tunnel.source.as_str())
                .ok_or_else(|| Error::Input(format!("{}: unknown source", tunnel.name)))?;
            let target = node
                .or(fall.map(|_| source))
                .ok_or_else(|| Error::Input(format!("{}: unknown target", tunnel.name)))?;
            if fall.is_some() {
                s.validate_fall(tunnel)
                    .map_err(|e| Error::Input(format!("{}: {e}", tunnel.name)))?;
            } else if source == target {
                return Err(Error::Input(format!(
                    "{}: identical tunnel endpoints",
                    tunnel.name
                )));
            }
            let outfall = tunnel
                .discharge_river
                .as_ref()
                .map(|name| {
                    river(name).ok_or_else(|| {
                        Error::Input(format!("{}: unknown discharge river {name}", tunnel.name))
                    })
                })
                .transpose()?
                .or(fall);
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
        Ok(Topology {
            unit_nodes,
            unit_plants,
            plant_units,
            exclusions,
            incidence,
            passages: (s.tunnels.iter().zip(&tunnel_nodes))
                .map(|(tunnel, (a, b))| {
                    let passage = tunnel.passage.as_ref()?;
                    let prepared = if a == b {
                        PreparedPassage::outfall(passage)
                    } else {
                        PreparedPassage::new(passage)
                    };
                    Some(std::sync::Arc::new(prepared))
                })
                .collect(),
            tunnel_nodes,
            tunnel_outfalls,
            river_sources: s
                .rivers
                .iter()
                .map(|river| s.reservoirs.iter().position(|r| r.name == river.source))
                .collect(),
            tunnel_incidence,
            unit_outfalls,
            outlets,
        })
    }
}

impl super::HydroSystem {
    /// Check a tunnel from which water falls freely into a river.
    fn validate_fall(&self, tunnel: &super::Tunnel) -> Result<(), &'static str> {
        let passage =
            (tunnel.passage.as_ref()).ok_or("a tunnel that ends in a river needs a passage")?;
        if tunnel.discharge_river.is_some() {
            return Err("a tunnel that ends in a river discharges there");
        }
        passage.validate_outfall()?;
        let source = self.reservoirs.iter().find(|r| r.name == tunnel.source);
        let levels = source.map(|r| {
            let level = |v| r.level.trial_level(v);
            Bounds::new(level(r.storage.min), level(r.storage.max))
        });
        let junction = self.junctions.iter().find(|j| j.name == tunnel.source);
        let levels = levels.or(junction.map(|j| j.head));
        if let (Some(range), Some(levels)) = (passage.rated_levels(), levels)
            && !(range.contains(levels.min) && range.contains(levels.max))
        {
            return Err("every rating must cover the levels of the source");
        }
        Ok(())
    }
}

impl Topology {
    /// Whether water falls freely from the end of tunnel `e` into a river.
    pub fn falls(&self, e: usize) -> bool {
        self.passages[e].as_ref().is_some_and(|p| p.falls())
    }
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
