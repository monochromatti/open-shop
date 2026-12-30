//! Validated watercourse data and mesh-dependent equations.

use crate::{
    Error, ScheduleCase, ScheduleTime,
    deadline::Deadline,
    economics::water_value_change,
    model::{
        Node, Topology,
        time_layout::{HydraulicLayout, TimeSteps},
    },
    numerics::{LinearForm, time_grid::TimeDiscretization},
    operation::{
        data::OperatingData, gate_interlocks::GateInterlocks, level_windows::LevelEquations,
        limit_equations::LimitEquations, points::OperatingPoints,
    },
    reserves::ReserveData,
    river::Routing,
};
use std::{borrow::Cow, sync::Arc};

/// Inputs resolved on the operating grid. All hydraulic meshes share these data.
#[derive(Clone)]
pub(crate) struct PreparedCase<'a> {
    case: Arc<Cow<'a, ScheduleCase>>,
    pub topology: Arc<Topology>,
    pub operating: OperatingData,
    pub interlocks: Arc<GateInterlocks>,
    pub reserves: Arc<ReserveData>,
    pub terminal: Arc<crate::terminal::TerminalValues>,
}

/// One finite-dimensional model. No saved-plan or solver state.
/// Only `discretize` builds one, so its parts share `layout`.
pub(crate) struct PreparedProblem<'a> {
    pub data: Arc<PreparedCase<'a>>,
    pub layout: HydraulicLayout,
    /// All steps of `layout` in one partition.
    pub mesh: TimeDiscretization,
    /// The time partitions of schedules on this model.
    pub time: ScheduleTime,
    pub routing: Routing,
    pub limits: LimitEquations,
    pub level_windows: LevelEquations,
    pub operating_points: OperatingPoints,
    pub water_value: LinearForm,
}

impl<'a> PreparedProblem<'a> {
    /// Starting node heads in metres: reservoir level at initial storage,
    /// mid-range junction head and fixed boundary head.
    pub fn initial_heads(&self) -> Vec<f64> {
        let s = &self.case().system;
        let operating = &self.data.operating;
        let head = |node| match node {
            Node::Reservoir(r) => {
                let reservoir = &s.reservoirs[r];
                reservoir.level.trial_level(reservoir.initial_storage)
            }
            Node::Junction(j) => {
                (operating.junctions[j][0].min + operating.junctions[j][0].max) / 2.
            }
            Node::Boundary(b) => operating.boundaries[b][0],
        };
        self.data.topology.nodes.iter().map(head).collect()
    }

    pub fn new(case: &'a ScheduleCase) -> Result<Self, Error> {
        Self::prepare(Cow::Borrowed(case))
    }

    pub fn prepare(case: Cow<'a, ScheduleCase>) -> Result<Self, Error> {
        let topology = case.topology()?;
        let mesh = TimeDiscretization::new(&case.grid, &case.grid)?;
        let operating = OperatingData::new(&case, &topology)?;
        let terminal = crate::terminal::TerminalValues::new(&case, &operating)?;
        let reserves = ReserveData::new(&case, &topology)?;
        let layout = HydraulicLayout::common(&case, &topology, &mesh)?;
        let substeps = case.transport_substeps;
        let interlocks = GateInterlocks::new(&case, &topology, &operating.limits)?;
        #[cfg(feature = "record")]
        crate::record::save_case(&case);
        Self::discretize(
            Arc::new(PreparedCase {
                case: Arc::new(case),
                topology: Arc::new(topology),
                operating,
                interlocks: Arc::new(interlocks),
                reserves: Arc::new(reserves),
                terminal: Arc::new(terminal),
            }),
            layout,
            substeps,
            Deadline::default(),
        )
    }

    pub fn case(&self) -> &ScheduleCase {
        &self.data.case
    }

    /// Whether no flow follows the water levels, so that every flow and volume is
    /// the same on finer time steps. Tunnels that are connected must then meet
    /// one level only: the held discharges of the units determine their flows.
    /// Only the interval means of the levels then change, by their integration error.
    pub fn flows_are_held(&self) -> bool {
        let topology = &self.data.topology;
        let groups = &self.layout.components;
        let mut levels = vec![0; groups.groups()];
        for reservoir in topology.nodes.reservoirs() {
            levels[groups.group([reservoir])] += 1;
        }
        for tunnel in &topology.tunnels {
            let Some(link) = tunnel.link() else {
                return false;
            };
            let boundaries = topology.nodes.boundaries();
            let met = link.ends.iter().filter(|&n| boundaries.contains(n));
            levels[groups.group(link.ends)] += met.count();
        }
        let mut units = self.case().system.units.iter();
        levels.iter().all(|&met| met <= 1)
            && units.all(|unit| unit.pump_characteristic.is_none())
            && !self.routing.has_projection
    }

    #[cfg(test)]
    pub fn on_mesh(&self, grid: &[f64], transport_substeps: usize) -> Result<Self, Error> {
        let case = self.case();
        let mesh = TimeDiscretization::new(&case.grid, grid)?;
        let layout = HydraulicLayout::common(case, &self.data.topology, &mesh)?;
        let data = Arc::clone(&self.data);
        Self::discretize(data, layout, transport_substeps, Deadline::default())
    }

    /// The same case on other steps.
    pub fn on_steps(&self, steps: &TimeSteps, deadline: Deadline) -> Result<Self, Error> {
        deadline.check()?;
        let layout = HydraulicLayout::local(self.case(), &self.data.topology, &steps.components)?;
        let data = Arc::clone(&self.data);
        Self::discretize(data, layout, steps.transport_substeps, deadline)
    }

    /// The same case on exactly the time partitions of a schedule.
    pub fn on_time(&self, time: &ScheduleTime, deadline: Deadline) -> Result<Self, Error> {
        deadline.check()?;
        let layout = HydraulicLayout::from_time(self.case(), &self.data.topology, time)?;
        let data = Arc::clone(&self.data);
        Self::discretize(data, layout, time.transport_substeps(), deadline)
    }

    /// The same time steps with other operating limits.
    pub fn with_limits(&self, operating: OperatingData, deadline: Deadline) -> Result<Self, Error> {
        let mut data = PreparedCase::clone(&self.data);
        data.operating = operating;
        Self::discretize(
            Arc::new(data),
            self.layout.clone(),
            self.time.transport_substeps(),
            deadline,
        )
    }

    fn discretize(
        data: Arc<PreparedCase<'a>>,
        layout: HydraulicLayout,
        transport_substeps: usize,
        deadline: Deadline,
    ) -> Result<Self, Error> {
        let PreparedCase {
            case,
            topology,
            operating,
            ..
        } = data.as_ref();
        let routing = Routing::on_layout(
            case,
            topology,
            operating,
            &layout,
            transport_substeps,
            deadline,
        )?;
        deadline.check()?;
        let mesh = layout.common_mesh()?;
        let time = layout.schedule_time(topology, routing.transport_substeps);
        let limits = LimitEquations::new(case, &routing, topology, operating, &layout)?;
        let level_windows = LevelEquations::new(case, &operating.limits, &routing, &layout)?;
        let operating_points = OperatingPoints::new(case, &routing, &mesh, &layout, topology);
        let water_value =
            water_value_change(topology, &routing, operating, &layout, &data.terminal);
        Ok(Self {
            data,
            layout,
            mesh,
            time,
            routing,
            limits,
            level_windows,
            operating_points,
            water_value,
        })
    }
}
