//! Validate the physical data and resolve named endpoints into incidence arrays.

use super::{Bounds, HydroSystem, ScheduleCase};
use crate::Error;
use crate::hydraulics::passage::{LossLaw, Number, PreparedPassage, TunnelLaw};
use std::{collections::HashMap, ops::Range, sync::Arc};

pub(crate) struct Topology {
    /// Names of the points between tunnels and plants.
    pub junctions: Vec<String>,
    pub nodes: Nodes,
    pub plants: Vec<PreparedPlant>,
    /// The plant of each unit.
    pub unit_plants: Vec<usize>,
    pub exclusions: Vec<Vec<Vec<usize>>>,
    pub incidence: Vec<Vec<(usize, f64)>>,
    pub tunnels: Vec<PreparedTunnel>,
    pub tunnel_incidence: Vec<Vec<(usize, f64)>>,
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
    /// Every node in order, from which lists by node are built.
    pub fn iter(self) -> impl ExactSizeIterator<Item = Node> {
        (0..self.len()).map(move |n| self.node(n))
    }
    pub fn node(self, n: usize) -> Node {
        match n {
            n if n < self.junction(0) => Node::Reservoir(n),
            n if n < self.boundary(0) => Node::Junction(n - self.junction(0)),
            n => Node::Boundary(n - self.boundary(0)),
        }
    }
}

/// A plant: its units work between the same two levels.
pub(crate) struct PreparedPlant {
    pub units: Vec<usize>,
    /// Source and target.
    pub ends: [usize; 2],
    /// The river that takes the water, if the target does not.
    pub river: Option<usize>,
    /// What the water passes from the machines to the target.
    pub outlet: Option<Arc<PreparedPassage>>,
}

impl PreparedPlant {
    /// Water level behind the machines, for the discharge of all units and the
    /// level of the target.
    pub fn outlet_level<D: Number>(&self, flow: D, receiving: D) -> D {
        match &self.outlet {
            Some(passage) => passage.outlet_level(flow, receiving),
            None => receiving,
        }
    }
    /// Range of `outlet_level`.
    pub fn outlet_levels(&self, flow: Bounds, receiving: Bounds) -> Bounds {
        match &self.outlet {
            Some(passage) => passage.outlet_levels(flow, receiving),
            None => receiving,
        }
    }
}

/// A tunnel, by the hydraulics at its lower end.
pub(crate) enum PreparedTunnel {
    Link(Link),
    Fall(Fall),
}

/// A tunnel that links the levels of two nodes by its loss.
pub(crate) struct Link {
    /// Source and target.
    pub ends: [usize; 2],
    /// The river that takes the water, if the target does not.
    pub river: Option<usize>,
    pub loss: LossLaw,
}

/// A tunnel from whose end the water falls freely into a river. Its flow depends
/// on the level at the source alone.
pub(crate) struct Fall {
    pub source: usize,
    pub river: usize,
    pub passage: Arc<PreparedPassage>,
}

impl PreparedTunnel {
    pub fn link(&self) -> Option<&Link> {
        match self {
            Self::Link(link) => Some(link),
            Self::Fall(_) => None,
        }
    }
    pub fn source(&self) -> usize {
        match self {
            Self::Link(link) => link.ends[0],
            Self::Fall(fall) => fall.source,
        }
    }
    /// The nodes whose levels the tunnel meets.
    pub fn nodes(&self) -> impl Iterator<Item = usize> + Clone {
        let target = self.link().map(|link| link.ends[1]);
        [self.source()].into_iter().chain(target)
    }
    /// The river that takes the water, if no node does.
    pub fn river(&self) -> Option<usize> {
        match self {
            Self::Link(link) => link.river,
            Self::Fall(fall) => Some(fall.river),
        }
    }
    /// The link, if its target takes the water.
    pub fn receiving_link(&self) -> Option<&Link> {
        self.link().filter(|link| link.river.is_none())
    }
    /// The passage, unless the tunnel is always full.
    pub fn passage(&self) -> Option<&Arc<PreparedPassage>> {
        match self {
            Self::Link(link) => link.loss.passage(),
            Self::Fall(fall) => Some(&fall.passage),
        }
    }
    /// The law at an opening of the gate, or none if no water then passes.
    pub fn law(&self, opening: f64) -> Option<TunnelLaw<'_>> {
        if self
            .passage()
            .map_or(opening <= 0., |p| !p.conducts(opening))
        {
            return None;
        }
        Some(match self {
            Self::Fall(fall) => TunnelLaw::Fall(fall.source, &fall.passage, opening),
            Self::Link(Link { ends, loss, .. }) => match loss {
                LossLaw::Pressurized(factor) => TunnelLaw::Pressurized(*ends, factor / opening),
                LossLaw::MixedRegime(passage) => {
                    TunnelLaw::MixedRegime(*ends, passage.law(opening))
                }
            },
        })
    }
}

impl Link {
    /// The node at the other end than `n`.
    pub fn across(&self, n: usize) -> usize {
        let [source, target] = self.ends;
        if n == source { target } else { source }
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
        for node in s.nodes().iter() {
            let name = match node {
                Node::Reservoir(r) => s.reservoirs[r].name.as_str(),
                Node::Junction(j) => junctions[j],
                Node::Boundary(b) => s.boundaries[b].name.as_str(),
            };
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
            plant_nodes.push([source, target]);
        }
        let mut unit_plants = Vec::new();
        let mut plant_units = vec![Vec::new(); s.plants.len()];
        let mut unit_names = HashMap::new();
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
        }
        let mut plants = Vec::new();
        for ((i, p), units) in s.plants.iter().enumerate().zip(plant_units) {
            if units.is_empty() {
                return Err(Error::Input(format!("{}: plant has no units", p.name)));
            }
            let members: Vec<_> = units.iter().map(|&g| &s.units[g]).collect();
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
            let river = |name: &String| {
                let found = s.rivers.iter().position(|r| &r.name == name);
                found.ok_or_else(|| {
                    Error::Input(format!("{}: unknown discharge river {name}", p.name))
                })
            };
            let river = p.discharge_river.as_ref().map(river).transpose()?;
            plants.push(PreparedPlant {
                units,
                ends: plant_nodes[i],
                river,
                outlet: p.outlet.as_ref().map(prepare),
            });
        }
        let mut incidence = vec![Vec::new(); s.nodes().balanced().len()];
        for (g, &p) in unit_plants.iter().enumerate() {
            let PreparedPlant { ends, river, .. } = &plants[p];
            let receiver = river.is_none().then_some(ends[1]);
            for (node, sign) in [(Some(ends[0]), -1.), (receiver, 1.)] {
                if let Some(row) = node.and_then(|n| incidence.get_mut(n)) {
                    row.push((g, sign));
                }
            }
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
            let invalid = |message: &str| Error::Input(format!("{}: {message}", tunnel.name));
            let prepared = match (fall, target) {
                (Some(_), _) if tunnel.discharge_river.is_some() => {
                    return Err(invalid("a tunnel that ends in a river discharges there"));
                }
                (Some(river), _) => PreparedTunnel::Fall(Fall {
                    source,
                    river,
                    passage: Arc::new(PreparedPassage::outfall(passage)),
                }),
                (None, None) => return Err(invalid("unknown target")),
                (None, Some(target)) if target == source => {
                    return Err(invalid("identical tunnel endpoints"));
                }
                (None, Some(target)) => {
                    let river = |name: &String| {
                        let unknown = || invalid(&format!("unknown discharge river {name}"));
                        river(name).ok_or_else(unknown)
                    };
                    PreparedTunnel::Link(Link {
                        ends: [source, target],
                        river: tunnel.discharge_river.as_ref().map(river).transpose()?,
                        loss: LossLaw::new(passage),
                    })
                }
            };
            let receiver = prepared.receiving_link().map(|link| link.ends[1]);
            for (node, sign) in [(Some(source), -1.), (receiver, 1.)] {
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
        let mut root: Vec<usize> = (0..nodes.len()).collect();
        let fixed = s.nodes().iter().map(|n| !matches!(n, Node::Junction(_)));
        let mut fixed: Vec<bool> = fixed.collect();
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
            let Some(link) = prepared.receiving_link() else {
                return Err(Error::Input(format!(
                    "{}: a zero-resistance link cannot discharge into a river",
                    tunnel.name
                )));
            };
            let [a, b] = link.ends;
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
            unit_plants,
            plants,
            exclusions,
            incidence,
            tunnels,
            river_sources: s
                .rivers
                .iter()
                .map(|river| s.reservoirs.iter().position(|r| r.name == river.source))
                .collect(),
            tunnel_incidence,
        })
    }
}

impl Topology {
    /// The plant of a unit.
    pub fn plant_of(&self, unit: usize) -> &PreparedPlant {
        &self.plants[self.unit_plants[unit]]
    }
}
