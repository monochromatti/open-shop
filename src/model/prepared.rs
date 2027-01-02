//! Validated watercourse data and mesh-dependent equations.

use crate::{
    Error, Schedule, ScheduleCase, ScheduleTime,
    deadline::Deadline,
    economics::water_value_change,
    model::{
        Node, Topology,
        time_layout::{HydraulicLayout, TimeSteps},
    },
    numerics::{
        LinearForm,
        accuracy::{PHYSICAL, ROUNDING},
        time_grid::TimeDiscretization,
    },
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
        Self::prepare_before(case, Deadline::default())
    }

    pub(crate) fn prepare_before(
        case: Cow<'a, ScheduleCase>,
        deadline: Deadline,
    ) -> Result<Self, Error> {
        deadline.check()?;
        let topology = case.topology()?;
        deadline.check()?;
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
            deadline,
        )
    }

    /// Water on its way to a reservoir with cuts that value it there, m³, at the start
    /// or the end. At the start it follows from past releases and is a constant.
    pub(crate) fn river_water(&self, reservoir: usize, at_end: bool) -> LinearForm {
        let mut water = LinearForm::default();
        for river in self.data.terminal.arriving(reservoir) {
            let inventory = &self.routing.inventory[river];
            let vertex = if at_end { inventory.len() - 1 } else { 0 };
            water.add_scaled(&inventory[vertex], 1.);
        }
        water
    }

    pub fn case(&self) -> &ScheduleCase {
        &self.data.case
    }

    /// The same case on the steps of a schedule, merged over all components.
    pub fn with_steps_of(&self, schedule: &Schedule) -> Result<Self, Error> {
        let operating = &self.case().grid;
        schedule.check_grid(self.case())?;
        // Components can reach the same time with different rounding.
        let end = operating[operating.len() - 1];
        let spacing = self.minimum_spacing().max(ROUNDING * end.abs().max(1.));
        let mut grid = vec![operating[0]];
        for edges in operating.windows(2) {
            for &time in &schedule.grid {
                if time - grid[grid.len() - 1] > spacing && edges[1] - time > spacing {
                    grid.push(time);
                }
            }
            grid.push(edges[1]);
        }
        self.on_mesh(&grid, schedule.time.transport_substeps())
    }

    /// Shortest step, in hours, in which rounding of the volumes cannot break the
    /// water balance. Two rounded endpoint volumes enter `ΔV/(3600·Δt)`. Allow
    /// for both and for a replay that divides the step.
    pub fn minimum_spacing(&self) -> f64 {
        let lakes = self.case().system.reservoirs.iter();
        let volume = lakes
            .map(|r| r.storage.max.abs().max(r.storage.min.abs()))
            .fold(0., f64::max);
        4. * f64::EPSILON * volume / (3600. * PHYSICAL)
    }

    /// The same case with one grid for all components.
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
        deadline.check()?;
        let level_windows = LevelEquations::new(case, &operating.limits, &routing, &layout)?;
        deadline.check()?;
        let operating_points = OperatingPoints::new(case, &routing, &mesh, &layout, topology);
        deadline.check()?;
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
