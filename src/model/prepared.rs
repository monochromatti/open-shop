//! Validated watercourse data and mesh-dependent equations.

use crate::{
    Error, ScheduleCase, ScheduleTime,
    deadline::Deadline,
    economics::water_value_change,
    model::{Topology, time_layout::HydraulicLayout},
    numerics::{LinearForm, time_grid::TimeDiscretization},
    operation::{
        data::OperatingData, flow_requirements::FlowEquations, gate_interlocks::GateInterlocks,
        level_windows::LevelEquations, points::OperatingPoints, soft_constraints::SoftLimits,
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
    pub soft_limits: Arc<SoftLimits>,
    pub reserves: Arc<ReserveData>,
    pub terminal: Arc<crate::terminal::TerminalValues>,
}

/// One finite-dimensional model. No saved-plan or solver state.
pub(crate) struct PreparedProblem<'a> {
    pub data: Arc<PreparedCase<'a>>,
    pub mesh: TimeDiscretization,
    pub layout: HydraulicLayout,
    pub routing: Routing,
    pub observations: FlowEquations,
    pub level_windows: LevelEquations,
    pub operating_points: OperatingPoints,
    pub water_value: LinearForm,
}

impl<'a> PreparedProblem<'a> {
    /// Starting node heads in metres: reservoir level at initial storage,
    /// mid-range junction head and fixed boundary head.
    pub fn initial_heads(&self) -> Vec<f64> {
        let s = &self.case().system;
        s.reservoirs
            .iter()
            .map(|r| r.level.trial_level(r.initial_storage))
            .chain(s.junctions.iter().map(|j| (j.head.min + j.head.max) / 2.))
            .chain(s.boundaries.iter().map(|b| b.head))
            .collect()
    }

    pub fn new(case: &'a ScheduleCase) -> Result<Self, Error> {
        Self::prepare(Cow::Borrowed(case))
    }

    pub fn prepare(case: Cow<'a, ScheduleCase>) -> Result<Self, Error> {
        let topology = case.topology()?;
        let mesh = TimeDiscretization::new(&case.grid, &case.grid)?;
        let soft_limits = SoftLimits::new(&case, &topology)?;
        let operating = OperatingData::new(&case, &topology)?;
        let terminal = crate::terminal::TerminalValues::new(&case, &operating)?;
        let reserves = ReserveData::new(&case, &topology)?;
        let layout = HydraulicLayout::common(&case, &topology, &mesh)?;
        let substeps = case.transport_substeps;
        let interlocks = GateInterlocks::new(&case, &topology)?;
        Self::discretize(
            Arc::new(PreparedCase {
                case: Arc::new(case),
                topology: Arc::new(topology),
                operating,
                interlocks: Arc::new(interlocks),
                soft_limits: Arc::new(soft_limits),
                reserves: Arc::new(reserves),
                terminal: Arc::new(terminal),
            }),
            mesh,
            layout,
            substeps,
            Deadline::default(),
        )
    }

    pub fn case(&self) -> &ScheduleCase {
        &self.data.case
    }

    #[cfg(test)]
    pub fn on_mesh(&self, grid: &[f64], transport_substeps: usize) -> Result<Self, Error> {
        self.on_mesh_before(grid, transport_substeps, Deadline::default())
    }

    pub fn on_mesh_before(
        &self,
        grid: &[f64],
        transport_substeps: usize,
        deadline: Deadline,
    ) -> Result<Self, Error> {
        deadline.check()?;
        let case = self.case();
        let mesh = TimeDiscretization::new(&case.grid, grid)?;
        let layout = HydraulicLayout::common(case, &self.data.topology, &mesh)?;
        self.on_layout_before(mesh, layout, transport_substeps, deadline)
    }

    /// Every time in the operating grid and in the given ones.
    pub fn common_grid(&self, grids: &[Vec<f64>]) -> Vec<f64> {
        let mut common = self.case().grid.clone();
        common.extend(grids.iter().flatten());
        common.sort_unstable_by(f64::total_cmp);
        common.dedup();
        common
    }

    pub fn on_components_before(
        &self,
        grids: &[Vec<f64>],
        transport_substeps: usize,
        deadline: Deadline,
    ) -> Result<Self, Error> {
        deadline.check()?;
        let layout = HydraulicLayout::local(self.case(), &self.data.topology, grids)?;
        let mesh = TimeDiscretization::new(&self.case().grid, &self.common_grid(grids))?;
        self.on_layout_before(mesh, layout, transport_substeps, deadline)
    }

    pub fn on_time_before(
        &self,
        time: &ScheduleTime,
        transport_substeps: usize,
        deadline: Deadline,
    ) -> Result<Self, Error> {
        deadline.check()?;
        let layout = HydraulicLayout::from_time(self.case(), &self.data.topology, time)?;
        let mesh = TimeDiscretization::new(&self.case().grid, &time.observation_grid())?;
        self.on_layout_before(mesh, layout, transport_substeps, deadline)
    }

    pub fn on_layout_before(
        &self,
        mesh: TimeDiscretization,
        layout: HydraulicLayout,
        transport_substeps: usize,
        deadline: Deadline,
    ) -> Result<Self, Error> {
        Self::discretize(
            Arc::clone(&self.data),
            mesh,
            layout,
            transport_substeps,
            deadline,
        )
    }

    /// The same time steps with other operating limits.
    pub fn with_limits(&self, operating: OperatingData, deadline: Deadline) -> Result<Self, Error> {
        let mut data = PreparedCase::clone(&self.data);
        data.operating = operating;
        Self::discretize(
            Arc::new(data),
            self.mesh.clone(),
            self.layout.clone(),
            self.routing.transport_substeps,
            deadline,
        )
    }

    fn discretize(
        data: Arc<PreparedCase<'a>>,
        mesh: TimeDiscretization,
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
        let observations = FlowEquations::new(case, &routing, operating, &layout)?;
        let level_windows = LevelEquations::new(case, &routing, &layout)?;
        let operating_points = OperatingPoints::new(case, &routing, &mesh, &layout, topology);
        let water_value =
            water_value_change(topology, &routing, operating, &layout, &data.terminal);
        Ok(Self {
            data,
            mesh,
            layout,
            routing,
            observations,
            level_windows,
            operating_points,
            water_value,
        })
    }
}
