//! Validate the physical data and resolve named endpoints into incidence arrays.

use super::{
    Bounds, HydroSystem, ScheduleCase, Tunnel, Unit,
    rivers::{self, PreparedRiver},
};
use crate::Error;
use crate::hydraulics::passage::{LossLaw, Number, PreparedPassage, TunnelLaw};
use std::{
    collections::{HashMap, HashSet},
    ops::Range,
    sync::Arc,
};

pub(crate) struct Topology {
    /// Names of the points between tunnels and plants.
    pub junctions: Vec<String>,
    pub nodes: Nodes,
    pub plants: Vec<PreparedPlant>,
    /// The plant of each unit.
    pub unit_plants: Vec<usize>,
    /// Units by rule and group. Units of only one group may run at a time.
    pub exclusions: Vec<Vec<Vec<usize>>>,
    /// By reservoir and junction: a unit, and 1 if it delivers water there or
    /// −1 if it draws it.
    pub unit_incidence: Vec<Vec<(usize, f64)>>,
    /// The same for the tunnels, by the sign of a flow towards their target.
    pub tunnel_incidence: Vec<Vec<(usize, f64)>>,
    pub tunnels: Vec<PreparedTunnel>,
    pub rivers: Vec<PreparedRiver>,
    /// The rivers from upstream to downstream.
    pub river_order: Vec<usize>,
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
    pub fn reservoirs(self) -> Range<usize> {
        0..self.reservoirs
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
        self.reservoirs().chain(self.boundaries())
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
    /// Head across the machine of one unit, positive in its direction:
    ///
    /// ```text
    ///   h = ±(H_source − H_outlet(ΣQ, H_target) − r q²)
    /// ```
    ///
    /// `flow` is the discharge q of the unit, `total` that of the plant, and
    /// `heads` are those of the source and the target.
    pub fn net_head<D: Number>(&self, unit: &super::Unit, flow: D, total: D, heads: [D; 2]) -> D {
        let [source, target] = heads;
        let outlet = self.outlet_level(total, target);
        (source - outlet - flow * flow * unit.loss_factor) * unit.mode.power_sign()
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
        self.check_time()?;
        let (s, start) = (&self.system, self.grid[0]);
        let junctions = s.junctions();
        let node_names = s.nodes().iter().map(|node| match node {
            Node::Reservoir(r) => s.reservoirs[r].name.as_str(),
            Node::Junction(j) => junctions[j],
            Node::Boundary(b) => s.boundaries[b].name.as_str(),
        });
        let nodes = numbered("node", node_names)?;
        check_reservoirs(s)?;
        for name in &junctions {
            if s.ends().filter(|end| end == name).count() < 2 {
                return Err(invalid(
                    name,
                    "neither a reservoir, a boundary nor a junction, because only one tunnel or plant ends here",
                ));
            }
        }
        let units = numbered("unit", s.units.iter().map(|u| u.name.as_str()))?;
        let (plants, unit_plants) = prepare_plants(s, &nodes, start)?;
        let exclusions = prepare_exclusions(s, &units)?;
        numbered("tunnel", s.tunnels.iter().map(|t| t.name.as_str()))?;
        let tunnels = (s.tunnels.iter())
            .map(|tunnel| prepare_tunnel(s, tunnel, &nodes, start))
            .collect::<Result<Vec<_>, _>>()?;
        check_ideal_links(s, &tunnels)?;
        let mut rivers = rivers::prepare(self)?;
        for (g, &p) in unit_plants.iter().enumerate() {
            if let Some(river) = plants[p].river {
                rivers[river].units.push(g);
            }
        }
        for (e, tunnel) in tunnels.iter().enumerate() {
            if let Some(river) = tunnel.river() {
                rivers[river].tunnels.push(e);
            }
        }
        let river_order = rivers::downstream_order(&rivers)?;
        let unit_ends = unit_plants.iter().map(|&p| {
            let [source, target] = plants[p].ends;
            (source, plants[p].river.is_none().then_some(target))
        });
        let tunnel_ends = tunnels.iter().map(|tunnel| {
            let target = tunnel.receiving_link().map(|link| link.ends[1]);
            (tunnel.source(), target)
        });
        Ok(Topology {
            unit_incidence: incidence(s.nodes(), unit_ends),
            tunnel_incidence: incidence(s.nodes(), tunnel_ends),
            junctions: junctions.into_iter().map(String::from).collect(),
            nodes: s.nodes(),
            unit_plants,
            plants,
            exclusions,
            tunnels,
            rivers,
            river_order,
        })
    }

    fn check_time(&self) -> Result<(), Error> {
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
        Ok(())
    }
}

fn invalid(name: &str, message: impl std::fmt::Display) -> Error {
    Error::Input(format!("{name}: {message}"))
}

/// The index of each name.
fn numbered<'a>(
    kind: &str,
    names: impl Iterator<Item = &'a str>,
) -> Result<HashMap<&'a str, usize>, Error> {
    let mut found = HashMap::new();
    for (i, name) in names.enumerate() {
        if name.is_empty() || found.insert(name, i).is_some() {
            return Err(Error::Input(format!(
                "{kind} names must be nonempty and unique"
            )));
        }
    }
    Ok(found)
}

/// By reservoir and junction, what draws water from it (−1) and what delivers
/// water to it (+1), from the source of each object and the node that receives
/// its water, if any.
fn incidence(
    nodes: Nodes,
    ends: impl Iterator<Item = (usize, Option<usize>)>,
) -> Vec<Vec<(usize, f64)>> {
    let mut incidence = vec![Vec::new(); nodes.balanced().len()];
    for (i, (source, receiver)) in ends.enumerate() {
        for (node, sign) in [(Some(source), -1.), (receiver, 1.)] {
            if let Some(row) = node.and_then(|n| incidence.get_mut(n)) {
                row.push((i, sign));
            }
        }
    }
    incidence
}

/// The river into which `owner` discharges.
fn discharge_river(s: &HydroSystem, name: &str, owner: &str) -> Result<usize, Error> {
    (s.rivers.iter().position(|r| r.name == name))
        .ok_or_else(|| invalid(owner, format!("unknown discharge river {name}")))
}

fn check_reservoirs(s: &HydroSystem) -> Result<(), Error> {
    if s.reservoirs.is_empty() {
        return Err(Error::Input("at least one reservoir required".into()));
    }
    for r in &s.reservoirs {
        r.storage.validate(&r.name)?;
        r.level.validate(r.storage, &r.name)?;
        if r.storage.min < 0.
            || r.storage.max <= r.storage.min
            || !r.storage.contains(r.initial_storage)
            || !r.water_value.is_finite()
        {
            return Err(invalid(&r.name, "invalid storage or initial state"));
        }
    }
    Ok(())
}

fn check_unit(u: &Unit, start: f64) -> Result<(), Error> {
    for (name, bounds) in [("flow", u.flow), ("power", u.power), ("head", u.head)] {
        bounds.validate(&format!("{} {name}", u.name))?;
    }
    u.history.validate(&u.name, start)?;
    if !u.minimum_efficiency.is_finite() || !(0. ..=1.).contains(&u.minimum_efficiency) {
        return Err(invalid(&u.name, "invalid least efficiency"));
    }
    if u.flow.min < 0.
        || u.flow.max <= 0.
        || u.power.min < 0.
        || !u.loss_factor.is_finite()
        || u.loss_factor < 0.
    {
        return Err(invalid(&u.name, "invalid unit characteristic"));
    }
    if u.pump_characteristic.is_none() {
        u.efficiency
            .validate_domain(u.flow, u.head)
            .map_err(|e| invalid(&u.name, e))?;
    }
    crate::hydraulics::machine::validate_unit(u)
}

/// The plants, and the plant of each unit.
fn prepare_plants(
    s: &HydroSystem,
    nodes: &HashMap<&str, usize>,
    start: f64,
) -> Result<(Vec<PreparedPlant>, Vec<usize>), Error> {
    let names = numbered("plant", s.plants.iter().map(|p| p.name.as_str()))?;
    let mut unit_plants = Vec::new();
    for u in &s.units {
        check_unit(u, start)?;
        let plant = names.get(u.plant.as_str());
        let unknown = || invalid(&u.name, format!("unknown plant {}", u.plant));
        unit_plants.push(*plant.ok_or_else(unknown)?);
    }
    let mut plants = Vec::new();
    for (i, p) in s.plants.iter().enumerate() {
        let node = |name: &str, end: &str| {
            let unknown = || invalid(&p.name, format!("unknown {end}"));
            nodes.get(name).copied().ok_or_else(unknown)
        };
        let ends = [node(&p.source, "intake")?, node(&p.target, "outlet")?];
        if ends[0] == ends[1] {
            return Err(invalid(&p.name, "intake equals outlet"));
        }
        let units: Vec<_> = (0..s.units.len())
            .filter(|&g| unit_plants[g] == i)
            .collect();
        let Some(&first) = units.first() else {
            return Err(invalid(&p.name, "plant has no units"));
        };
        if units
            .iter()
            .any(|&g| s.units[g].mode != s.units[first].mode)
        {
            return Err(invalid(
                &p.name,
                "generating and pumping units need separate, oppositely connected plants",
            ));
        }
        if let Some(passage) = &p.outlet {
            passage.validate_outlet().map_err(|e| invalid(&p.name, e))?;
            let maximum: f64 = units.iter().map(|&g| s.units[g].flow.max).sum();
            if passage.measured_flows().max < maximum {
                return Err(invalid(
                    &p.name,
                    "measured losses must cover the flow of all units",
                ));
            }
        }
        let river = p.discharge_river.as_ref();
        plants.push(PreparedPlant {
            units,
            ends,
            river: river.map(|r| discharge_river(s, r, &p.name)).transpose()?,
            outlet: (p.outlet.as_ref()).map(|passage| Arc::new(PreparedPassage::new(passage))),
        });
    }
    Ok((plants, unit_plants))
}

/// Groups of units by rule. Units of only one group may run at a time.
fn prepare_exclusions(
    s: &HydroSystem,
    units: &HashMap<&str, usize>,
) -> Result<Vec<Vec<Vec<usize>>>, Error> {
    let mut exclusions = Vec::new();
    let mut names = HashSet::new();
    for rule in &s.commitment_exclusions {
        if rule.name.is_empty()
            || !names.insert(&rule.name)
            || rule.groups.len() < 2
            || rule.groups.iter().any(Vec::is_empty)
        {
            return Err(Error::Input(
                "mode exclusion needs a unique name and at least two nonempty groups".into(),
            ));
        }
        let mut seen = HashSet::new();
        let mut groups = Vec::new();
        for group in &rule.groups {
            let mut members = Vec::new();
            for name in group {
                let unknown = || invalid(&rule.name, format!("unknown exclusion unit {name}"));
                let &g = units.get(name.as_str()).ok_or_else(unknown)?;
                if !seen.insert(g) {
                    return Err(invalid(&rule.name, "repeated exclusion unit"));
                }
                members.push(g);
            }
            groups.push(members);
        }
        let was_on = |group: &&Vec<usize>| group.iter().any(|&g| s.units[g].history.was_on());
        if groups.iter().filter(was_on).count() > 1 {
            return Err(invalid(&rule.name, "initial units violate mode exclusion"));
        }
        exclusions.push(groups);
    }
    Ok(exclusions)
}

fn prepare_tunnel(
    s: &HydroSystem,
    tunnel: &Tunnel,
    nodes: &HashMap<&str, usize>,
    start: f64,
) -> Result<PreparedTunnel, Error> {
    let invalid = |message: &str| invalid(&tunnel.name, message);
    if !tunnel.capacity.is_finite() || tunnel.capacity < 0. {
        return Err(invalid("invalid tunnel capacity"));
    }
    // Water falls into a target that is no node but a river.
    let target = nodes.get(tunnel.target.as_str()).copied();
    let river = s.rivers.iter().position(|r| r.name == tunnel.target);
    let fall = river.filter(|_| target.is_none());
    if let Some(gate) = &tunnel.gate {
        gate.validate(&tunnel.name, start)?;
        // Shut is a state without a pressure law, not the end of a range.
        let mut ranges = gate.openings.iter().map(|o| o.range());
        if fall.is_none() && ranges.any(|r| r.min == 0. && r.max > 0.) {
            return Err(invalid(
                "list the shut gate, 0, apart from a range that starts above 0",
            ));
        }
    }
    let passage = &tunnel.passage;
    if fall.is_some() || !passage.elements.is_empty() {
        passage.validate(fall.is_some()).map_err(invalid)?;
        let measured = passage.measured_flows();
        let least = if fall.is_some() { 0. } else { -tunnel.capacity };
        if measured.min > least || measured.max < tunnel.capacity {
            return Err(invalid(
                "measured losses must cover the capacity in every direction of flow",
            ));
        }
    }
    let source = nodes.get(tunnel.source.as_str()).copied();
    let source = source.ok_or_else(|| invalid("unknown source"))?;
    if let Some(river) = fall {
        if tunnel.discharge_river.is_some() {
            return Err(invalid("a tunnel that ends in a river discharges there"));
        }
        return Ok(PreparedTunnel::Fall(Fall {
            source,
            river,
            passage: Arc::new(PreparedPassage::falling(passage)),
        }));
    }
    let target = target.ok_or_else(|| invalid("unknown target"))?;
    if target == source {
        return Err(invalid("identical tunnel endpoints"));
    }
    let river = tunnel.discharge_river.as_ref();
    Ok(PreparedTunnel::Link(Link {
        ends: [source, target],
        river: river
            .map(|r| discharge_river(s, r, &tunnel.name))
            .transpose()?,
        loss: LossLaw::new(passage),
    }))
}

/// An ideal (zero-resistance) open link equates its end heads; conservation
/// then determines its flow. That holds only on a forest of ideal links
/// whose trees contain at most one fixed-head node (reservoir or boundary).
/// A loop or a path between fixed heads would leave the flow split
/// undetermined, so it is rejected rather than given artificial friction.
fn check_ideal_links(s: &HydroSystem, tunnels: &[PreparedTunnel]) -> Result<(), Error> {
    fn find(root: &mut [usize], mut n: usize) -> usize {
        while root[n] != n {
            root[n] = root[root[n]];
            n = root[n];
        }
        n
    }
    let fixed = s.nodes().iter().map(|n| !matches!(n, Node::Junction(_)));
    let mut fixed: Vec<bool> = fixed.collect();
    let mut root: Vec<usize> = (0..fixed.len()).collect();
    for (tunnel, prepared) in s.tunnels.iter().zip(tunnels) {
        if !tunnel.passage.elements.is_empty() {
            continue;
        }
        // Water that enters a river leaves the target balance, so conservation
        // would not determine an ideal link's flow.
        let Some(link) = prepared.receiving_link() else {
            return Err(invalid(
                &tunnel.name,
                "a zero-resistance link cannot discharge into a river",
            ));
        };
        let [a, b] = link.ends.map(|n| find(&mut root, n));
        if a == b || (fixed[a] && fixed[b]) {
            return Err(invalid(
                &tunnel.name,
                "zero-resistance links must form trees through pressure junctions with at most one reservoir or boundary; contract the nodes instead",
            ));
        }
        root[b] = a;
        fixed[a] |= fixed[b];
    }
    Ok(())
}

impl Topology {
    /// The plant of a unit.
    pub fn plant_of(&self, unit: usize) -> &PreparedPlant {
        &self.plants[self.unit_plants[unit]]
    }
}
