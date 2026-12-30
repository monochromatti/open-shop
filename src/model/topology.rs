//! Validate the physical data and resolve named endpoints into incidence arrays.

use super::{Bounds, HydroSystem, ScheduleCase};
use crate::Error;
use crate::hydraulics::passage::{LossLaw, PreparedPassage, TunnelLaw};
use std::{collections::HashMap, ops::Range, sync::Arc};

pub(crate) struct Topology {
    /// Names of the points between tunnels and plants.
    pub junctions: Vec<String>,
    pub nodes: Nodes,
    pub unit_nodes: Vec<(usize, usize)>,
    pub unit_plants: Vec<usize>,
    pub plant_units: Vec<Vec<usize>>,
    pub exclusions: Vec<Vec<Vec<usize>>>,
    pub incidence: Vec<Vec<(usize, f64)>>,
    pub tunnels: Vec<PreparedTunnel>,
    pub tunnel_incidence: Vec<Vec<(usize, f64)>>,
    pub unit_outfalls: Vec<Option<usize>>,
    /// What the water passes from the machines of each plant to its target.
    pub outlets: Vec<Option<Arc<PreparedPassage>>>,
    /// The reservoir from which a river starts. None after a river junction.
    pub river_sources: Vec<Option<usize>>,
}

/// Numbering of the nodes: reservoirs, then junctions, then boundaries.
#[derive(Clone, Copy)]
pub(crate) struct Nodes {
    reservoirs: usize,
    junctions: usize,
    boundaries: usize,
}

/// A node, by its index among those of its kind.
pub(crate) enum Node {
    Reservoir(usize),
    Junction(usize),
    Boundary(usize),
}

impl HydroSystem {
    pub(crate) fn nodes(&self) -> Nodes {
        Nodes {
            reservoirs: self.reservoirs.len(),
            junctions: self.junctions().len(),
            boundaries: self.boundaries.len(),
        }
    }
}

impl Nodes {
    pub fn len(self) -> usize {
        self.boundaries().end
    }
    pub fn junction(self, j: usize) -> usize {
        self.reservoirs + j
    }
    pub fn boundary(self, b: usize) -> usize {
        self.reservoirs + self.junctions + b
    }
    pub fn junctions(self) -> Range<usize> {
        self.junction(0)..self.boundary(0)
    }
    pub fn boundaries(self) -> Range<usize> {
        self.boundary(0)..self.boundary(self.boundaries)
    }
    /// Reservoirs and junctions, which balance the water that enters and leaves.
    pub fn balanced(self) -> Range<usize> {
        0..self.boundary(0)
    }
    /// Reservoirs and boundaries, which have a free water surface.
    pub fn surfaces(self) -> impl Iterator<Item = usize> + Clone {
        (0..self.reservoirs).chain(self.boundaries())
    }
    pub fn node(self, n: usize) -> Node {
        match n {
            n if n < self.junction(0) => Node::Reservoir(n),
            n if n < self.boundary(0) => Node::Junction(n - self.junction(0)),
            n => Node::Boundary(n - self.boundary(0)),
        }
    }
}

/// The ends of a tunnel and the law of its losses.
pub(crate) struct PreparedTunnel {
    pub source: usize,
    /// The node whose level the water meets. None if it falls freely from the
    /// end of the tunnel into a river.
    pub target: Option<usize>,
    /// The river that takes the water, if the target does not.
    pub outfall: Option<usize>,
    pub loss: LossLaw,
}

impl PreparedTunnel {
    pub fn passage(&self) -> Option<&Arc<PreparedPassage>> {
        match &self.loss {
            LossLaw::Resistance(_) => None,
            LossLaw::Passage(passage) => Some(passage),
        }
    }
    /// The passage from which water falls freely into a river.
    pub fn fall(&self) -> Option<&Arc<PreparedPassage>> {
        self.passage().filter(|_| self.falls())
    }
    pub fn falls(&self) -> bool {
        self.target.is_none()
    }
    /// The law at an opening of the gate, or none if no water then passes.
    pub fn law(&self, opening: f64) -> Option<TunnelLaw<'_>> {
        match &self.loss {
            LossLaw::Resistance(r) => (opening > 0.).then(|| TunnelLaw::Resistance(r / opening)),
            LossLaw::Passage(passage) if !passage.conducts(opening) => None,
            LossLaw::Passage(passage) if self.falls() => Some(TunnelLaw::Fall(passage, opening)),
            LossLaw::Passage(passage) => Some(TunnelLaw::Passage(passage.law(opening))),
        }
    }
    /// The nodes whose levels the tunnel meets.
    pub fn nodes(&self) -> impl Iterator<Item = usize> + Clone {
        [self.source].into_iter().chain(self.target)
    }
    /// The node at the other end than `n`.
    pub fn across(&self, n: usize) -> Option<usize> {
        if n == self.source {
            self.target
        } else {
            Some(self.source)
        }
    }
    /// The node that takes the water, if no river does.
    pub fn receiver(&self) -> Option<usize> {
        self.target.filter(|_| self.outfall.is_none())
    }
    /// A quantity at both ends, for the law of the tunnel. A free fall has no
    /// level at its end, and its law ignores the second value.
    pub fn ends<T>(&self, at: impl Fn(usize) -> T) -> [T; 2] {
        [at(self.source), at(self.target.unwrap_or(self.source))]
    }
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
        let junctions = s.junctions();
        let mut nodes = HashMap::new();
        for name in s
            .reservoirs
            .iter()
            .map(|r| r.name.as_str())
            .chain(junctions.iter().copied())
            .chain(s.boundaries.iter().map(|b| b.name.as_str()))
        {
            let i = nodes.len();
            if name.is_empty() || nodes.insert(name, i).is_some() {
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
        for name in &junctions {
            if s.ends().filter(|end| end == name).count() < 2 {
                return Err(Error::Input(format!(
                    "{name}: neither a reservoir, a boundary nor a junction, because only one tunnel or plant ends here"
                )));
            }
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
        let mut incidence = vec![Vec::new(); s.nodes().balanced().len()];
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
            let prepare = |passage| Arc::new(PreparedPassage::new(passage));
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
        let mut tunnels = Vec::new();
        let mut tunnel_incidence = vec![Vec::new(); incidence.len()];
        let mut tunnel_names = HashMap::new();
        for (i, tunnel) in s.tunnels.iter().enumerate() {
            if tunnel.name.is_empty()
                || tunnel_names.insert(tunnel.name.as_str(), i).is_some()
                || !tunnel.capacity.is_finite()
                || tunnel.capacity < 0.
            {
                return Err(Error::Input(format!(
                    "{}: invalid tunnel name or capacity",
                    tunnel.name
                )));
            }
            let river = |name: &str| s.rivers.iter().position(|r| r.name == name);
            // Water falls into a target that is no node but a river.
            let target = nodes.get(tunnel.target.as_str()).copied();
            let fall = river(&tunnel.target).filter(|_| target.is_none());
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
            let passage = &tunnel.passage;
            if fall.is_some() || !passage.elements.is_empty() {
                passage
                    .validate(fall.is_some())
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
            if target.or(fall).is_none() {
                return Err(Error::Input(format!("{}: unknown target", tunnel.name)));
            }
            if fall.is_some() {
                if tunnel.discharge_river.is_some() {
                    return Err(Error::Input(format!(
                        "{}: a tunnel that ends in a river discharges there",
                        tunnel.name
                    )));
                }
            } else if target == Some(source) {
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
            let prepared = PreparedTunnel {
                source,
                target,
                outfall,
                loss: match passage.loss_factor() {
                    Some(factor) => LossLaw::Resistance(factor),
                    None if fall.is_some() => {
                        LossLaw::Passage(Arc::new(PreparedPassage::outfall(passage)))
                    }
                    None => LossLaw::Passage(Arc::new(PreparedPassage::new(passage))),
                },
            };
            let fall = prepared.passage().is_some_and(|p| p.falls());
            assert_eq!(prepared.falls(), fall);
            for (node, sign) in [(Some(source), -1.), (prepared.receiver(), 1.)] {
                if let Some(row) = node.and_then(|n| tunnel_incidence.get_mut(n)) {
                    row.push((i, sign));
                }
            }
            tunnels.push(prepared);
        }
        // An ideal (zero-resistance) open link equates its end heads; conservation
        // then determines its flow. That holds only on a forest of ideal links
        // whose trees contain at most one fixed-head node (reservoir or boundary).
        // A loop or a path between fixed heads would leave the flow split
        // undetermined, so it is rejected rather than given artificial friction.
        let fixed = |n| n < s.reservoirs.len() || n >= tunnel_incidence.len();
        let mut root: Vec<usize> = (0..nodes.len()).collect();
        let mut fixed: Vec<bool> = (0..nodes.len()).map(fixed).collect();
        fn find(root: &mut [usize], mut n: usize) -> usize {
            while root[n] != n {
                root[n] = root[root[n]];
                n = root[n];
            }
            n
        }
        for (tunnel, prepared) in s.tunnels.iter().zip(&tunnels) {
            if !tunnel.passage.elements.is_empty() {
                continue;
            }
            // An outfall leaves the target balance, so conservation would not
            // determine an ideal link's flow.
            if prepared.outfall.is_some() {
                return Err(Error::Input(format!(
                    "{}: a zero-resistance link cannot discharge into a river",
                    tunnel.name
                )));
            }
            let [a, b] = prepared.ends(|n| n);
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
            junctions: junctions.into_iter().map(String::from).collect(),
            nodes: s.nodes(),
            unit_nodes,
            unit_plants,
            plant_units,
            exclusions,
            incidence,
            tunnels,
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
