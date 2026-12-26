//! Physical laws as constraints with exact sparse derivatives.
//!
//! Each [`Equation`] is a row
//!
//! ```text
//!   l ≤ aᵀx + Σₖ wₖ fₖ(Aₖ x + bₖ) ≤ u
//! ```
//!
//! where each local function `fₖ: ℝ³ → ℝ` (a [`PhysicalFunction`]) takes up to
//! three affine inputs `zₖ = Aₖ x + bₖ` (for example flow, head and power).
//! By the chain rule the row gradient is `a + Σ wₖ Aₖᵀ ∇f(zₖ)` and the
//! Hessian is `Σ wₖ Aₖᵀ ∇²f(zₖ) Aₖ`. [`Nlp::new`] prepares the sparse
//! positions and the constant products of `Aₖ` once; evaluation only
//! computes `∇f` and `∇²f` at the inputs and accumulates them into the
//! solver's buffers. The laws extend an algebraic model translated from
//! oximo, whose rows come first.
//!
//! The Lagrangian Hessian is thus a sum of small blocks `Aₖᵀ Bₖ Aₖ` with
//! `Bₖ = λ wₖ ∇²f(zₖ)`. Replacing every `Bₖ` by its positive semidefinite
//! part `Bₖ⁺` gives a convex model with the same sparsity. Since
//! `Bₖ⁺ − Bₖ ⪰ 0`, it never underestimates the Lagrangian curvature, and it
//! equals the exact Hessian wherever all blocks are convex. Passages, whose
//! curvature is unbounded, are left out of the model.

use crate::hydraulics::passage::PreparedPassage;
use crate::{
    Bounds, Error, TableCurve, TurbineTable, Unit, numerics::LinearForm,
    numerics::curve::Derivatives2,
};
use nalgebra::{DMatrix, SVector};
use num_dual::{DualNum, gradient, hessian};
use pounce_nl::nl_reader::{NlTnlp, eval_expr};
use pounce_nlp::tnlp::{
    BoundsInfo, IndexStyle, IpoptCq, IpoptData, NlpInfo, Solution, SparsityRequest, StartingPoint,
    TNLP,
};
use std::{collections::BTreeMap, sync::Arc};

/// The base problem writes ±1e19 for an absent bound.
const NO_BOUND: f64 = 1e19;

/// Mean reservoir level over a hydraulic step, in metres.
pub(crate) struct StorageHeadEquation {
    pub rule: crate::river::HeadRule,
    pub curve: Arc<crate::StorageCurve>,
    /// Fractional time and affine physical volume (m³), including both endpoints.
    pub vertices: Vec<(f64, LinearForm)>,
    pub head: usize,
}

/// Local functions `f(z₀, z₁, z₂)` of up to three affine inputs.
pub(crate) enum PhysicalFunction {
    /// Signed tunnel loss `q |q|` of flow `q`.
    TunnelLoss,
    /// Signed gate loss `R(b) q |q|` of flow `q` and open gate position `b`.
    GateDrive(Arc<crate::Tunnel>),
    /// Pressure residual `D(H_a, H_b) − R q|q|` of a tunnel with mouths.
    MouthLaw(Arc<crate::Tunnel>, f64),
    /// Level that the source of a passage supplies, of its head, the flow and
    /// the gate opening. Compared with `PassageDemand`, both in metres.
    PassageSupply(Arc<PreparedPassage>),
    /// Level that the target of a passage needs, of the same inputs.
    PassageDemand(Arc<PreparedPassage>),
    /// Machine loss `q²`.
    MachineLoss,
    /// Outlet level `max(h, floor)`.
    OutletFloor(f64),
    /// Mean level over a linear storage path between volumes `(v₀, v₁)`.
    StorageMean(Arc<crate::StorageCurve>),
    /// Electrical work balance of flow, net head and power.
    Production(Arc<Unit>),
    /// Shaft power of flow and net head.
    ShaftPower(Arc<Unit>),
    /// Hydraulic efficiency of flow and net head.
    Efficiency(Arc<Unit>),
    /// One limit of the admissible head span.
    HeadSpan(
        Arc<crate::hydraulics::head_limits::HeadEnvelope>,
        crate::hydraulics::head_limits::HeadLimit,
    ),
    /// Flow routed to one delay response, as a function of the release.
    Transfer(Arc<crate::river::transport::ReleaseFraction>),
    /// Piecewise-linear table of one input.
    Table(Arc<TableCurve>),
    /// Outlet flow of a level difference and reference level.
    LevelFlow(Arc<crate::LevelFlowCurve>),
    /// Full-opening outlet table of the level, times the gate opening.
    OutletTable(Arc<TableCurve>),
    /// Fixed-speed pump discharge as a function of head.
    Characteristic(Arc<crate::PumpCharacteristic>),
    /// Smallest tabulated turbine discharge at a head.
    MinimumFlow(Arc<TurbineTable>),
    /// Largest tabulated turbine discharge at a head.
    MaximumFlow(Arc<TurbineTable>),
}
struct Derivatives {
    gradient: [f64; 3],
    hessian: [[f64; 3]; 3],
}
impl From<Derivatives2> for Derivatives {
    fn from(d: Derivatives2) -> Self {
        Self {
            gradient: [d.gradient[0], d.gradient[1], 0.],
            hessian: [
                [d.hessian[0][0], d.hessian[0][1], 0.],
                [d.hessian[1][0], d.hessian[1][1], 0.],
                [0.; 3],
            ],
        }
    }
}
impl PhysicalFunction {
    fn ad_value<D: DualNum<Primitive = f64> + Copy>(&self, x: &SVector<D, 3>) -> D {
        match self {
            Self::Efficiency(u) => crate::hydraulics::machine::hydraulic_efficiency(u, x[0], x[1]),
            Self::Production(u) => crate::hydraulics::machine::power_balance(u, x[0], x[1], x[2]),
            Self::ShaftPower(u) => crate::hydraulics::machine::shaft_power(u, x[0], x[1]),
            Self::HeadSpan(e, c) => e.range(x[0], x[1], x[2]).component(*c),
            Self::OutletTable(c) => crate::hydraulics::machine::table_value(c, x[0]) * x[1],
            Self::MouthLaw(t, r) => {
                let q = x[2];
                let magnitude = if q.re() < 0. { -q } else { q };
                crate::hydraulics::physics::mouth_drive(t, *r, x[0], x[1]) - q * magnitude * *r
            }
            Self::PassageSupply(p) => p.law(x[2]).supplied(x[0], x[1]),
            Self::PassageDemand(p) => p.law(x[2]).received(x[0], x[1]),
            _ => unreachable!("this physical function uses analytic derivatives"),
        }
    }
    fn gradient(&self, x: [f64; 3]) -> [f64; 3] {
        match self {
            Self::Efficiency(_)
            | Self::Production(_)
            | Self::ShaftPower(_)
            | Self::HeadSpan(_, _)
            | Self::OutletTable(_)
            | Self::PassageSupply(_)
            | Self::PassageDemand(_)
            | Self::MouthLaw(_, _) => {
                let (_, g) = gradient(|x| self.ad_value(&x), &SVector::from(x));
                std::array::from_fn(|i| g[i])
            }
            _ => self.data(x).gradient,
        }
    }
    /// The gradient with which the solver takes its steps. It differs for the
    /// level that a passage needs, see `PreparedPassage::step_slopes`.
    fn step_gradient(&self, x: [f64; 3]) -> [f64; 3] {
        let gradient = self.gradient(x);
        match self {
            Self::PassageDemand(p) if x[1] >= 0. => p.step_slopes(gradient, x),
            Self::PassageSupply(p) if x[1] < 0. => p.step_slopes(gradient, x),
            _ => gradient,
        }
    }
    /// Coefficient of min(dq, 0) missing from the right Jacobian.
    fn discharge_kink(&self, [q, h, p]: [f64; 3]) -> f64 {
        use crate::hydraulics::machine::{generator_efficiency, motor_efficiency};
        let (Self::Production(u) | Self::ShaftPower(u) | Self::Efficiency(u)) = self else {
            return 0.;
        };
        let crate::Efficiency::Table(table) = &u.efficiency else {
            return 0.;
        };
        if u.pump_characteristic.is_some() {
            return 0.;
        }
        let jump = table.slope_drop(q, h);
        match self {
            Self::Efficiency(_) => jump,
            Self::Production(_) if u.mode == crate::UnitMode::Pump => {
                -p * motor_efficiency(u, p) * jump
            }
            Self::Production(_) => q * h * 0.00981 * generator_efficiency(u, p) * jump,
            _ => q * h * 0.00981 * jump,
        }
    }

    /// Nearby interior knots `(knot, jump_coeff)` within `radius_q` of the first
    /// input: concave discharge knots of a turbine table, where `jump_coeff` at
    /// `q == q_knot` equals `discharge_kink`, or level knots of an outlet rating.
    fn nearby_discharge_kinks(&self, [q, h, p]: [f64; 3], radius_q: f64) -> Vec<(f64, f64)> {
        use crate::hydraulics::machine::{generator_efficiency, motor_efficiency};
        if let Self::OutletTable(rating) = self {
            let opening = h;
            return rating
                .nearby_kinks(q, radius_q)
                .map(|(level, drop)| (level, opening * drop))
                .collect();
        }
        let (Self::Production(u) | Self::ShaftPower(u) | Self::Efficiency(u)) = self else {
            return Vec::new();
        };
        let crate::Efficiency::Table(table) = &u.efficiency else {
            return Vec::new();
        };
        if u.pump_characteristic.is_some() {
            return Vec::new();
        }
        table
            .nearby_concave_kinks(q, h, radius_q)
            .into_iter()
            .filter_map(|(q_knot, jump)| {
                let scaled = match self {
                    Self::Efficiency(_) => jump,
                    Self::Production(_) if u.mode == crate::UnitMode::Pump => {
                        -p * motor_efficiency(u, p) * jump
                    }
                    Self::Production(_) => q_knot * h * 0.00981 * generator_efficiency(u, p) * jump,
                    _ => q_knot * h * 0.00981 * jump,
                };
                (scaled != 0.0 && scaled.is_finite()).then_some((q_knot, scaled))
            })
            .collect()
    }

    fn is_passage(&self) -> bool {
        matches!(self, Self::PassageSupply(_) | Self::PassageDemand(_))
    }
    fn is_linear(&self) -> bool {
        matches!(self,Self::StorageMean(c) if matches!(&**c,crate::StorageCurve::Polynomial{curvature,..} if *curvature==0.))
    }
    fn value(&self, x: [f64; 3]) -> f64 {
        match self {
            Self::TunnelLoss => x[0] * x[0].abs(),
            Self::GateDrive(t) => x[0] / crate::operation::data::gate_resistance(t, x[1]),
            Self::MouthLaw(t, r) => {
                crate::hydraulics::physics::mouth_drive(t, *r, x[0], x[1]) - r * x[2] * x[2].abs()
            }
            Self::PassageSupply(p) => p.law(x[2]).supplied(x[0], x[1]),
            Self::PassageDemand(p) => p.law(x[2]).received(x[0], x[1]),
            Self::MachineLoss => x[0] * x[0],
            Self::OutletFloor(floor) => x[0].max(*floor),
            Self::Transfer(c) => c.data(x[0]).value,
            Self::HeadSpan(e, c) => e.range(x[0], x[1], x[2]).component(*c),
            Self::Efficiency(u) => crate::hydraulics::machine::hydraulic_efficiency(u, x[0], x[1]),
            Self::Production(u) => crate::hydraulics::machine::power_balance(u, x[0], x[1], x[2]),
            Self::ShaftPower(u) => crate::hydraulics::machine::shaft_power(u, x[0], x[1]),
            Self::StorageMean(c) => c.mean_data(x[0], x[1]).value,
            Self::Table(c) => c.extended_value(x[0]),
            Self::LevelFlow(c) => c.extended_value(x[0], x[1]),
            Self::OutletTable(c) => c.extended_value(x[0]) * x[1],
            Self::Characteristic(c) => c.trial_discharge(x[1]),
            Self::MinimumFlow(c) => c.envelope_data(x[1], false).value,
            Self::MaximumFlow(c) => c.envelope_data(x[1], true).value,
        }
    }
    fn data(&self, x: [f64; 3]) -> Derivatives {
        match self {
            Self::Efficiency(_)
            | Self::Production(_)
            | Self::ShaftPower(_)
            | Self::HeadSpan(_, _)
            | Self::OutletTable(_)
            | Self::PassageSupply(_)
            | Self::PassageDemand(_)
            | Self::MouthLaw(_, _) => {
                let (_, g, h) = hessian(|x| self.ad_value(&x), &SVector::from(x));
                Derivatives {
                    gradient: std::array::from_fn(|i| g[i]),
                    hessian: std::array::from_fn(|i| std::array::from_fn(|j| h[(i, j)])),
                }
            }
            Self::TunnelLoss | Self::MachineLoss | Self::OutletFloor(_) => {
                // Symmetric derivatives at the two kinks agree with the
                // absolute-value convention in the algebraic formulation.
                let sign = |q: f64| if q == 0. { 0. } else { q.signum() };
                let (first, second) = match self {
                    Self::TunnelLoss => (2. * x[0].abs(), 2. * sign(x[0])),
                    Self::MachineLoss => (2. * x[0], 2.),
                    Self::OutletFloor(floor) => (0.5 * (1. + sign(x[0] - floor)), 0.),
                    _ => unreachable!(),
                };
                Derivatives {
                    gradient: [first, 0., 0.],
                    hessian: [[second, 0., 0.], [0.; 3], [0.; 3]],
                }
            }
            Self::GateDrive(t) => {
                // k(b) = 1 / R(b) is b / L, or 1 / (L + G(b)) with
                // piecewise-linear G.
                let (drop, b) = (x[0], x[1]);
                let (k, dk, ddk) = match &t.gate_loss_factor_curve {
                    None => (b / t.loss_factor, 1. / t.loss_factor, 0.),
                    Some(c) => {
                        let knots = c.coordinates();
                        let i = knots
                            .partition_point(|v| *v <= b)
                            .saturating_sub(1)
                            .min(knots.len() - 2);
                        let slope = (c.values()[i + 1] - c.values()[i]) / (knots[i + 1] - knots[i]);
                        let k = 1. / crate::operation::data::gate_resistance(t, b);
                        (k, -slope * k * k, 2. * slope * slope * k * k * k)
                    }
                };
                Derivatives {
                    gradient: [k, dk * drop, 0.],
                    hessian: [[0., dk, 0.], [dk, ddk * drop, 0.], [0.; 3]],
                }
            }
            Self::Transfer(c) => c.data(x[0]).into(),
            Self::StorageMean(c) => c.mean_data(x[0], x[1]).into(),
            Self::Characteristic(c) => c.discharge_data(x[1]).into(),
            Self::MinimumFlow(c) => c.envelope_data(x[1], false).into(),
            Self::MaximumFlow(c) => c.envelope_data(x[1], true).into(),
            Self::LevelFlow(c) => c.data(x[0], x[1]).into(),
            Self::Table(c) => {
                let coordinates = c.coordinates();
                let i = coordinates
                    .partition_point(|v| *v <= x[0])
                    .saturating_sub(1)
                    .min(coordinates.len() - 2);
                let slope =
                    (c.values()[i + 1] - c.values()[i]) / (coordinates[i + 1] - coordinates[i]);
                Derivatives {
                    gradient: [slope, 0., 0.],
                    hessian: [[0.; 3]; 3],
                }
            }
        }
    }
}
pub(crate) struct Term {
    pub function: PhysicalFunction,
    pub inputs: [LinearForm; 3],
    pub weight: f64,
}
impl Term {
    fn unary(function: PhysicalFunction, input: LinearForm, weight: f64) -> Self {
        Self {
            function,
            inputs: [input, LinearForm::default(), LinearForm::default()],
            weight,
        }
    }
}
/// `bounds.min ≤ linear(x) + Σ weight · f(inputs(x)) ≤ bounds.max`.
pub(crate) struct Equation {
    pub linear: LinearForm,
    pub terms: Vec<Term>,
    pub bounds: Bounds,
}
impl Equation {
    /// Heads in metres, flow in m³/s.
    /// `(H_a − H_b) / R(b) = Q|Q|` with a continuous open gate position `b`.
    ///
    /// A gate without a loss curve has `R(b) = L / b`, so the left side is
    /// linear in `b`. The linearization of `R(b) Q|Q|` would instead give a
    /// negative resistance, and flow towards the higher head, once `b` doubles.
    pub fn gate_pressure(
        difference: LinearForm,
        flow: LinearForm,
        opening: LinearForm,
        tunnel: Arc<crate::Tunnel>,
    ) -> Self {
        Self {
            linear: LinearForm::default(),
            terms: vec![
                Term {
                    function: PhysicalFunction::GateDrive(tunnel),
                    inputs: [difference, opening, LinearForm::default()],
                    weight: 1.,
                },
                Term::unary(PhysicalFunction::TunnelLoss, flow, -1.),
            ],
            bounds: Bounds::new(0., 0.),
        }
    }

    /// `D(H_a, H_b) = R Q|Q|` for a tunnel with wet/dry mouths.
    pub fn mouth_pressure(
        source: LinearForm,
        target: LinearForm,
        flow: LinearForm,
        tunnel: Arc<crate::Tunnel>,
        resistance: f64,
    ) -> Self {
        Self {
            linear: LinearForm::default(),
            terms: vec![Term {
                function: PhysicalFunction::MouthLaw(tunnel, resistance),
                inputs: [source, target, flow],
                weight: 1.,
            }],
            bounds: Bounds::new(0., 0.),
        }
    }

    /// `S(H_a, Q, b) = D(H_b, Q, b)` for a passage, see `hydraulics::passage`.
    /// The opening `b` is constant at a fixed or listed position.
    pub fn passage_pressure(
        source: LinearForm,
        target: LinearForm,
        flow: LinearForm,
        opening: LinearForm,
        passage: Arc<PreparedPassage>,
    ) -> Self {
        Self {
            linear: LinearForm::default(),
            terms: vec![
                Term {
                    function: PhysicalFunction::PassageSupply(passage.clone()),
                    inputs: [source, flow.clone(), opening.clone()],
                    weight: 1.,
                },
                Term {
                    function: PhysicalFunction::PassageDemand(passage),
                    inputs: [target, flow, opening],
                    weight: -1.,
                },
            ],
            bounds: Bounds::new(0., 0.),
        }
    }

    pub fn tunnel_pressure(difference: LinearForm, flow: LinearForm, resistance: f64) -> Self {
        Self {
            linear: difference,
            terms: vec![Term::unary(PhysicalFunction::TunnelLoss, flow, -resistance)],
            bounds: Bounds::new(0., 0.),
        }
    }

    /// The same machine head equation applies to cell means and operating
    /// points. The outlet floor is applied before the tailwater correction.
    pub fn machine_head(
        unit: &Unit,
        floor: Option<f64>,
        head: LinearForm,
        upstream_less_tailwater: LinearForm,
        downstream: LinearForm,
        flow: &LinearForm,
    ) -> Self {
        let sign = unit.mode.power_sign();
        let mut linear = head;
        linear.add_scaled(&upstream_less_tailwater, -sign);
        let mut terms = Vec::new();
        if let Some(floor) = floor {
            terms.push(Term::unary(
                PhysicalFunction::OutletFloor(floor),
                downstream,
                sign,
            ));
        } else {
            linear.add_scaled(&downstream, sign);
        }
        if unit.loss_factor != 0. {
            terms.push(Term::unary(
                PhysicalFunction::MachineLoss,
                flow.clone(),
                unit.loss_factor * sign,
            ));
        }
        Self {
            linear,
            terms,
            bounds: Bounds::new(0., 0.),
        }
    }

    /// Electrical work balance and the machine's additional flow restrictions.
    pub fn production(
        unit: Arc<Unit>,
        flow: LinearForm,
        head: LinearForm,
        power: LinearForm,
        flow_scale: f64,
        power_scale: f64,
        domain: crate::hydraulics::head_limits::MachineDomain,
    ) -> Vec<Self> {
        let mut equations = vec![Self {
            linear: LinearForm::default(),
            terms: vec![Term {
                function: PhysicalFunction::Production(unit.clone()),
                inputs: [flow.clone(), head.clone(), power],
                weight: 1. / power_scale,
            }],
            bounds: Bounds::new(0., 0.),
        }];
        equations.extend(Self::machine_domain(unit, flow, head, flow_scale, domain));
        equations
    }

    /// The instantaneous power is not an independent quantity when only its
    /// bounds matter. For a generating unit the shaft power is bounded by
    /// P/eta_e(P), which is increasing on the validated electrical curve.
    /// For a pump, positive efficiency allows bounds on the work residual.
    pub fn power_limits(
        unit: Arc<Unit>,
        flow: LinearForm,
        head: LinearForm,
        limits: &crate::operation::data::MachineInterval,
        domain: crate::hydraulics::head_limits::MachineDomain,
    ) -> Vec<Self> {
        let (flow_scale, power_scale) = (unit.flow.max.max(1.), unit.power.max.max(1.));
        let bounds = limits.power;
        let flow_bounds = limits.flow;
        let mut equations =
            Self::machine_domain(unit.clone(), flow.clone(), head.clone(), flow_scale, domain);
        if unit.mode == crate::UnitMode::Generate {
            let shaft = |p: f64| {
                p / unit
                    .generator_efficiency_curve
                    .as_ref()
                    .map_or(1., |c| c.extended_value(p))
            };
            let limits = Bounds::new(shaft(bounds.min), shaft(bounds.max));
            let physical = domain.shaft_power_bounds(flow_bounds, unit.head);
            if limits.min <= physical.min && physical.max <= limits.max {
                return equations;
            }
            let bounds = Bounds::new(limits.min / power_scale, limits.max / power_scale);
            if bounds.min == bounds.max {
                for range in [
                    Bounds::new(bounds.min, f64::INFINITY),
                    Bounds::new(f64::NEG_INFINITY, bounds.max),
                ] {
                    equations.push(Self {
                        linear: LinearForm::default(),
                        terms: vec![Term {
                            function: PhysicalFunction::ShaftPower(unit.clone()),
                            inputs: [flow.clone(), head.clone(), Default::default()],
                            weight: 1. / power_scale,
                        }],
                        bounds: range,
                    });
                }
            } else {
                equations.push(Self {
                    linear: LinearForm::default(),
                    terms: vec![Term {
                        function: PhysicalFunction::ShaftPower(unit),
                        inputs: [flow, head, Default::default()],
                        weight: 1. / power_scale,
                    }],
                    bounds,
                });
            }
        } else {
            for (power, range) in [
                (bounds.min, Bounds::new(0., f64::INFINITY)),
                (bounds.max, Bounds::new(f64::NEG_INFINITY, 0.)),
            ] {
                equations.push(Self {
                    linear: LinearForm::default(),
                    terms: vec![Term {
                        function: PhysicalFunction::Production(unit.clone()),
                        inputs: [
                            flow.clone(),
                            head.clone(),
                            LinearForm {
                                constant: power,
                                ..Default::default()
                            },
                        ],
                        weight: 1. / power_scale,
                    }],
                    bounds: range,
                });
            }
        }
        equations
    }

    fn machine_domain(
        unit: Arc<Unit>,
        flow: LinearForm,
        head: LinearForm,
        flow_scale: f64,
        domain: crate::hydraulics::head_limits::MachineDomain,
    ) -> Vec<Self> {
        let mut equations = Vec::new();
        if domain.head_span_required[2] {
            equations.push(Self {
                linear: LinearForm::default(),
                terms: vec![Term {
                    function: PhysicalFunction::Efficiency(unit.clone()),
                    inputs: [flow.clone(), head.clone(), Default::default()],
                    weight: 1.,
                }],
                bounds: Bounds::new(unit.minimum_efficiency, 1.),
            });
        }
        let mut flow_equation = |function, bounds| {
            equations.push(Self {
                linear: flow.clone().scaled(-1. / flow_scale),
                terms: vec![Term {
                    function,
                    inputs: [flow.clone(), head.clone(), LinearForm::default()],
                    weight: 1. / flow_scale,
                }],
                bounds,
            })
        };
        if let Some(c) = &unit.pump_characteristic {
            flow_equation(
                PhysicalFunction::Characteristic(Arc::new(c.clone())),
                Bounds::new(0., 0.),
            );
        } else if let crate::Efficiency::Table(c) = &unit.efficiency {
            let c = Arc::new(c.clone());
            if domain.flow_envelope_required[0] {
                flow_equation(
                    PhysicalFunction::MinimumFlow(c.clone()),
                    Bounds::new(f64::NEG_INFINITY, 0.),
                );
            }
            if domain.flow_envelope_required[1] {
                flow_equation(
                    PhysicalFunction::MaximumFlow(c),
                    Bounds::new(0., f64::INFINITY),
                );
            }
        }
        equations
    }
}

impl From<StorageHeadEquation> for Equation {
    fn from(law: StorageHeadEquation) -> Self {
        Self {
            linear: LinearForm {
                constant: 0.,
                coefficients: BTreeMap::from([(law.head, -1.)]),
            },
            terms: law
                .rule
                .terms(&law.vertices)
                .map(|(a, b, weight)| Term {
                    function: PhysicalFunction::StorageMean(law.curve.clone()),
                    inputs: [
                        law.vertices[a].1.clone(),
                        law.vertices[b].1.clone(),
                        LinearForm::default(),
                    ],
                    weight,
                })
                .collect(),
            bounds: Bounds::new(0., 0.),
        }
    }
}
// Contiguous sparse coefficients for repeated local evaluations. LinearForm's
// ordered maps are used only while assembling/coalescing the equations.
struct LinearFunction {
    constant: f64,
    coefficients: Vec<(usize, f64)>,
}
impl From<LinearForm> for LinearFunction {
    fn from(form: LinearForm) -> Self {
        Self {
            constant: form.constant,
            coefficients: form.coefficients.into_iter().collect(),
        }
    }
}
impl LinearFunction {
    fn value(&self, x: &[f64]) -> f64 {
        self.constant
            + self
                .coefficients
                .iter()
                .map(|&(i, a)| a * x[i])
                .sum::<f64>()
    }
}
struct PreparedTerm {
    function: PhysicalFunction,
    inputs: [LinearFunction; 3],
    weight: f64,
    jacobian: [Vec<(usize, f64)>; 3],
    /// Sparse position and coefficients of H_aa, H_ab and H_bb.
    hessian: Vec<(usize, [f64; 6])>,
}
struct HessianBlock {
    variables: Vec<usize>,
    entries: Vec<(usize, usize, usize)>,
}
struct PreparedEquation {
    linear: LinearFunction,
    bounds: Bounds,
    jacobian_columns: Vec<usize>,
    linear_jacobian: Vec<(usize, f64)>,
    terms: Vec<PreparedTerm>,
}
impl PreparedEquation {
    fn value(&self, x: &[f64]) -> f64 {
        let term =
            |t: &PreparedTerm| t.weight * t.function.value(t.inputs.each_ref().map(|v| v.value(x)));
        self.linear.value(x) + self.terms.iter().map(term).sum::<f64>()
    }
}
pub(crate) struct Nlp {
    base: NlTnlp,
    base_info: NlpInfo,
    nonlinear_variables: Vec<i32>,
    equations: Vec<PreparedEquation>,
    jacobian_size: usize,
    hessian_coordinates: Vec<(i32, i32)>,
    base_hessian_positions: Vec<usize>,
    base_hessian_values: Vec<f64>,
    /// Independent diagonal blocks of the algebraic rows' Hessian: variables
    /// and the entries `(row, column, position)` in block coordinates.
    base_hessian_blocks: Vec<HessianBlock>,
    reduction_hints: Option<crate::optimization::nlp::reduce::ReductionHints>,
    income_unit: Option<f64>,
}
impl Nlp {
    pub fn new(mut base: NlTnlp, equations: Vec<Equation>) -> Result<Self, Error> {
        let info = base
            .get_nlp_info()
            .ok_or_else(|| Error::Model("invalid nonlinear dimensions".into()))?;
        if info.index_style != IndexStyle::C {
            return Err(Error::Model("zero-based sparse indices required".into()));
        }
        let count = base.get_number_of_nonlinear_variables();
        let mut nonlinear = vec![false; info.n as usize];
        if count < 0 {
            nonlinear.fill(true);
        } else {
            let mut indices = vec![0; count as usize];
            if !base.get_list_of_nonlinear_variables(&mut indices) {
                return Err(Error::Model("invalid nonlinear variable indices".into()));
            }
            for i in indices {
                nonlinear[i as usize] = true;
            }
        }
        let nh = info.nnz_h_lag as usize;
        let mut rows = vec![0; nh];
        let mut cols = vec![0; nh];
        if nh > 0
            && !base.eval_h(
                None,
                false,
                1.,
                None,
                false,
                SparsityRequest::Structure {
                    irow: &mut rows,
                    jcol: &mut cols,
                },
            )
        {
            return Err(Error::Model("invalid Hessian structure".into()));
        }
        let mut coordinates = BTreeMap::new();
        for (&r, &c) in rows.iter().zip(&cols) {
            coordinates.insert((r.max(c), r.min(c)), 0);
        }
        for equation in &equations {
            if equation.bounds.min.is_nan()
                || equation.bounds.max.is_nan()
                || equation.bounds.min > equation.bounds.max
            {
                return Err(Error::Model("invalid constitutive bounds".into()));
            }
            let forms = std::iter::once(&equation.linear)
                .chain(equation.terms.iter().flat_map(|t| t.inputs.iter()));
            for form in forms {
                if !form.constant.is_finite()
                    || form
                        .coefficients
                        .iter()
                        .any(|(&i, &a)| i >= info.n as usize || !a.is_finite())
                {
                    return Err(Error::Model("invalid constitutive affine input".into()));
                }
            }
            for term in &equation.terms {
                if !term.weight.is_finite() {
                    return Err(Error::Model("invalid constitutive weight".into()));
                }
                if term.function.is_linear() {
                    continue;
                }
                let support = term
                    .inputs
                    .iter()
                    .flat_map(|v| v.coefficients.keys().copied());
                for i in support.clone() {
                    nonlinear[i] = true;
                }
                let vars: Vec<_> = support
                    .collect::<std::collections::BTreeSet<_>>()
                    .into_iter()
                    .collect();
                for (j, &a) in vars.iter().enumerate() {
                    for &b in &vars[..=j] {
                        coordinates.insert((a as i32, b as i32), 0);
                    }
                }
            }
        }
        for (i, position) in coordinates.values_mut().enumerate() {
            *position = i;
        }
        let base_hessian_positions = rows
            .iter()
            .zip(&cols)
            .map(|(&r, &c)| coordinates[&(r.max(c), r.min(c))])
            .collect();
        let compiled: Vec<_> = equations
            .into_iter()
            .map(|equation| prepare_equation(equation, &coordinates))
            .collect();
        let jacobian_size = info.nnz_jac_g as usize
            + compiled
                .iter()
                .map(|e| e.jacobian_columns.len())
                .sum::<usize>();
        Ok(Self {
            base,
            base_info: info,
            nonlinear_variables: nonlinear
                .iter()
                .enumerate()
                .filter_map(|(i, &v)| v.then_some(i as i32))
                .collect(),
            equations: compiled,
            jacobian_size,
            hessian_coordinates: coordinates.keys().copied().collect(),
            base_hessian_positions,
            base_hessian_values: vec![0.; nh],
            base_hessian_blocks: hessian_blocks(&rows, &cols),
            reduction_hints: None,
            income_unit: None,
        })
    }
    /// Set each gate position `b` to the one that passes the flows of `x` under
    /// its heads. A position holds for several hydraulic steps `t`, so
    ///
    /// ```text
    /// R(b) Σ Qₜ² = Σ sign(Qₜ) (H_a − H_b)ₜ.
    /// ```
    ///
    /// The gate of a passage follows from `PreparedPassage::opening_for`.
    fn position_gates(&self, x: &mut [f64], lower: &[f64], upper: &[f64]) {
        let mut gates = BTreeMap::<usize, (&crate::Tunnel, f64, f64)>::new();
        let mut passages = BTreeMap::<usize, (&PreparedPassage, Vec<[f64; 3]>)>::new();
        for equation in &self.equations {
            if let [drive, loss] = equation.terms.as_slice()
                && let PhysicalFunction::GateDrive(tunnel) = &drive.function
                && let [(position, _)] = drive.inputs[1].coefficients[..]
            {
                let (difference, q) = (drive.inputs[0].value(x), loss.inputs[0].value(x));
                let (_, drop, square) = gates.entry(position).or_insert((tunnel, 0., 0.));
                *drop += q.signum() * difference;
                *square += q * q;
            }
            if let [supply, demand] = equation.terms.as_slice()
                && let PhysicalFunction::PassageSupply(passage) = &supply.function
                && let [(position, _)] = supply.inputs[2].coefficients[..]
            {
                let [source, flow, _] = &supply.inputs;
                let step = [source, &demand.inputs[0], flow].map(|v| v.value(x));
                let (_, steps) = passages.entry(position).or_insert((passage, vec![]));
                steps.push(step);
            }
        }
        for (j, (passage, steps)) in passages {
            x[j] = passage.opening_for(Bounds::new(lower[j], upper[j]), x[j], &steps);
        }
        for (j, (tunnel, drop, square)) in gates {
            if drop > 0. && square > 0. {
                let range = Bounds::new(lower[j], upper[j]);
                x[j] = crate::operation::data::opening_at(tunnel, range, drop / square);
            }
        }
    }

    /// Nonzero one-sided discharge corrections by constraint and flow variable.
    pub(crate) fn discharge_kinks(
        &self,
        x: &[f64],
    ) -> Result<BTreeMap<usize, BTreeMap<usize, f64>>, Error> {
        let mut rows = BTreeMap::<usize, BTreeMap<usize, f64>>::new();
        for (i, eq) in self.equations.iter().enumerate() {
            for term in &eq.terms {
                let jump = term
                    .function
                    .discharge_kink(term.inputs.each_ref().map(|v| v.value(x)));
                if jump != 0. {
                    // Machine discharges are positive multiples of individual
                    // flow variables. A held flow can occur in several cells.
                    let [(column, scale)] = term.inputs[0].coefficients.as_slice() else {
                        return Err(Error::Model(
                            "expected a single turbine flow coordinate".into(),
                        ));
                    };
                    if *scale <= 0. || !jump.is_finite() {
                        return Err(Error::Model("invalid turbine slope correction".into()));
                    }
                    *rows
                        .entry(self.base_info.m as usize + i)
                        .or_default()
                        .entry(*column)
                        .or_default() += term.weight * scale * jump;
                }
            }
        }
        Ok(rows)
    }

    pub(crate) fn nearby_discharge_kinks(
        &self,
        x: &[f64],
        radius: f64,
    ) -> Result<Vec<crate::optimization::nlp::sqp::DischargeKink>, Error> {
        let mut out = Vec::new();
        for (i, eq) in self.equations.iter().enumerate() {
            for term in &eq.terms {
                let [(column, scale)] = term.inputs[0].coefficients.as_slice() else {
                    continue;
                };
                if *scale <= 0.0 {
                    continue;
                }
                let inputs = term.inputs.each_ref().map(|v| v.value(x));
                let kinks = term
                    .function
                    .nearby_discharge_kinks(inputs, radius * *scale);
                for (q_knot, jump) in kinks {
                    let target = (q_knot - term.inputs[0].constant) / *scale;
                    let delta = target - x[*column];
                    let coeff = term.weight * *scale * jump;
                    if coeff != 0.0 && coeff.is_finite() && delta.is_finite() {
                        out.push(crate::optimization::nlp::sqp::DischargeKink {
                            row: self.base_info.m as usize + i,
                            flow: *column,
                            delta,
                            target,
                            coeff,
                            release: matches!(term.function, PhysicalFunction::OutletTable(_)),
                        });
                    }
                }
            }
        }
        Ok(out)
    }

    /// Income in which the solver counts the objective, when positive.
    pub(crate) fn set_income_unit(&mut self, unit: f64) {
        self.income_unit = Some(unit).filter(|&v| v > 0.);
    }
    pub(crate) fn income_unit(&self) -> Option<f64> {
        self.income_unit
    }
    pub(crate) fn set_reduction_hints(
        &mut self,
        hints: crate::optimization::nlp::reduce::ReductionHints,
    ) {
        self.reduction_hints = Some(hints);
    }
    pub(crate) fn take_reduction_hints(
        &mut self,
    ) -> Option<crate::optimization::nlp::reduce::ReductionHints> {
        self.reduction_hints.take()
    }
}
/// Prepare one equation: its Jacobian columns, the scaled input gradients
/// `w Aₖᵀ` and, for each Hessian position `(a, b)`, the six weights that
/// multiply the lower triangle of `∇²f` in `w (Aₖᵀ ∇²f Aₖ)_ab`.
fn prepare_equation(
    equation: Equation,
    coordinates: &BTreeMap<(i32, i32), usize>,
) -> PreparedEquation {
    let mut columns: BTreeMap<_, usize> = std::iter::once(&equation.linear)
        .chain(equation.terms.iter().flat_map(|t| t.inputs.iter()))
        .flat_map(|v| v.coefficients.keys())
        .map(|&i| (i, 0))
        .collect();
    for (k, pos) in columns.values_mut().enumerate() {
        *pos = k;
    }
    let mut terms = Vec::new();
    for term in equation.terms {
        let mut hessian = Vec::new();
        if !term.function.is_linear() {
            let vars: Vec<_> = term
                .inputs
                .iter()
                .flat_map(|v| v.coefficients.keys().copied())
                .collect::<std::collections::BTreeSet<_>>()
                .into_iter()
                .collect();
            for (j, &a) in vars.iter().enumerate() {
                for &b in &vars[..=j] {
                    let ja = term
                        .inputs
                        .each_ref()
                        .map(|v| v.coefficients.get(&a).copied().unwrap_or(0.));
                    let jb = term
                        .inputs
                        .each_ref()
                        .map(|v| v.coefficients.get(&b).copied().unwrap_or(0.));
                    let mut weights = [0.; 6];
                    let mut k = 0;
                    for u in 0..3 {
                        for v in 0..=u {
                            weights[k] = term.weight
                                * if u == v {
                                    ja[u] * jb[u]
                                } else {
                                    ja[u] * jb[v] + ja[v] * jb[u]
                                };
                            k += 1;
                        }
                    }
                    hessian.push((coordinates[&(a as i32, b as i32)], weights));
                }
            }
        }
        terms.push(PreparedTerm {
            jacobian: term.inputs.each_ref().map(|v| {
                v.coefficients
                    .iter()
                    .map(|(&i, &a)| (columns[&i], term.weight * a))
                    .collect()
            }),
            function: term.function,
            inputs: term.inputs.map(LinearFunction::from),
            weight: term.weight,
            hessian,
        });
    }
    PreparedEquation {
        linear_jacobian: equation
            .linear
            .coefficients
            .iter()
            .map(|(&i, &a)| (columns[&i], a))
            .collect(),
        linear: equation.linear.into(),
        bounds: equation.bounds,
        jacobian_columns: columns.keys().copied().collect(),
        terms,
    }
}

/// Split a symmetric sparsity pattern into its connected components.
fn hessian_blocks(rows: &[i32], cols: &[i32]) -> Vec<HessianBlock> {
    // Union-find over the variables that occur in the pattern.
    let mut parent: BTreeMap<usize, usize> = rows
        .iter()
        .chain(cols)
        .map(|&i| (i as usize, i as usize))
        .collect();
    fn root(parent: &BTreeMap<usize, usize>, mut i: usize) -> usize {
        while parent[&i] != i {
            i = parent[&i];
        }
        i
    }
    for (&r, &c) in rows.iter().zip(cols) {
        let (a, b) = (root(&parent, r as usize), root(&parent, c as usize));
        parent.insert(a.max(b), a.min(b));
    }
    let mut blocks = BTreeMap::<usize, HessianBlock>::new();
    let mut local = BTreeMap::new();
    for &i in parent.keys() {
        let block = blocks.entry(root(&parent, i)).or_insert(HessianBlock {
            variables: Vec::new(),
            entries: Vec::new(),
        });
        local.insert(i, block.variables.len());
        block.variables.push(i);
    }
    for (k, (&r, &c)) in rows.iter().zip(cols).enumerate() {
        let (r, c) = (r as usize, c as usize);
        let block = blocks.get_mut(&root(&parent, r)).expect("known variable");
        block.entries.push((local[&r], local[&c], k));
    }
    blocks.into_values().collect()
}

/// Positive semidefinite part `Σ max(μᵢ, 0) vᵢ vᵢᵀ` of a symmetric matrix
/// with eigenpairs `(μᵢ, vᵢ)`: its closest positive semidefinite matrix in
/// the Frobenius norm.
fn positive_part(matrix: DMatrix<f64>) -> DMatrix<f64> {
    let mut eigen = matrix.symmetric_eigen();
    eigen.eigenvalues.apply(|v| *v = v.max(0.));
    eigen.recompose()
}

impl crate::optimization::nlp::sqp::SqpProblem for Nlp {
    fn convex_hessian(&mut self, x: &[f64], lambda: &[f64]) -> Vec<(usize, usize, f64)> {
        let mut entries = Vec::with_capacity(self.hessian_coordinates.len());
        let (algebraic, constitutive) = lambda.split_at(self.base_info.m as usize);
        let values = &mut self.base_hessian_values;
        if !values.is_empty()
            && self.base.eval_h(
                Some(x),
                true,
                1.,
                Some(algebraic),
                true,
                SparsityRequest::Values { values },
            )
        {
            for block in &self.base_hessian_blocks {
                let n = block.variables.len();
                let mut local = DMatrix::<f64>::zeros(n, n);
                for &(r, c, k) in &block.entries {
                    local[(r, c)] += values[k];
                    if r != c {
                        local[(c, r)] += values[k];
                    }
                }
                if local.iter().all(|&v| v == 0.) || local.iter().any(|v| !v.is_finite()) {
                    continue;
                }
                let convex = positive_part(local);
                for r in 0..n {
                    for c in 0..=r {
                        entries.push((block.variables[r], block.variables[c], convex[(r, c)]));
                    }
                }
            }
        }
        for (e, &multiplier) in self.equations.iter().zip(constitutive) {
            // Just above a floor the level that a passage needs bends without
            // bound. That curvature would only shorten the steps.
            let bent = |t: &&PreparedTerm| !t.hessian.is_empty() && !t.function.is_passage();
            for t in e.terms.iter().filter(bent) {
                let sign = multiplier * t.weight;
                if sign == 0. {
                    continue;
                }
                // Project `D B D` with `Dᵢ = ‖row i of A‖`, so that all three
                // inputs are measured in units of the solver's variables.
                let h = t
                    .function
                    .data(t.inputs.each_ref().map(|v| v.value(x)))
                    .hessian;
                let scale = t.inputs.each_ref().map(|v| {
                    let norm = v.coefficients.iter().map(|(_, a)| a * a).sum::<f64>();
                    if norm > 0. { norm.sqrt() } else { 1. }
                });
                let local = DMatrix::from_fn(3, 3, |i, j| sign * h[i][j] * scale[i] * scale[j]);
                if local.iter().any(|v| !v.is_finite()) {
                    continue;
                }
                let convex = positive_part(local);
                let b = |i: usize, j: usize| convex[(i, j)] / (scale[i] * scale[j] * t.weight);
                let b = [b(0, 0), b(1, 0), b(1, 1), b(2, 0), b(2, 1), b(2, 2)];
                for (position, a) in &t.hessian {
                    let (r, c) = self.hessian_coordinates[*position];
                    let value = a.iter().zip(b).map(|(a, b)| a * b).sum();
                    entries.push((r as usize, c as usize, value));
                }
            }
        }
        entries
    }

    fn eval_rows(&mut self, x: &[f64], rows: &[usize], g: &mut [f64]) -> bool {
        let algebraic = self.base.problem();
        for &i in rows {
            g[i] = if let Some(k) = i.checked_sub(algebraic.m) {
                self.equations[k].value(x)
            } else {
                let linear = algebraic.con_linear[i].iter().map(|&(j, a)| a * x[j]);
                linear.sum::<f64>() + eval_expr(&algebraic.con_expr(i), x)
            };
        }
        rows.iter().all(|&i| g[i].is_finite())
    }

    fn metre_rows(&self) -> Vec<usize> {
        let first = self.base.problem().m;
        let passage = |e: &PreparedEquation| e.terms.iter().any(|t| t.function.is_passage());
        let rows = self.equations.iter().enumerate();
        rows.filter(|(_, e)| passage(e))
            .map(|(k, _)| first + k)
            .collect()
    }

    fn position_gates(&self, x: &mut [f64], lower: &[f64], upper: &[f64]) {
        Nlp::position_gates(self, x, lower, upper);
    }

    fn nearby_discharge_kinks(
        &self,
        x: &[f64],
        radius: f64,
    ) -> Result<Vec<crate::optimization::nlp::sqp::DischargeKink>, Error> {
        Nlp::nearby_discharge_kinks(self, x, radius)
    }
}

impl TNLP for Nlp {
    fn get_number_of_nonlinear_variables(&mut self) -> i32 {
        self.nonlinear_variables.len() as i32
    }
    fn get_list_of_nonlinear_variables(&mut self, indices: &mut [i32]) -> bool {
        if indices.len() != self.nonlinear_variables.len() {
            return false;
        }
        indices.copy_from_slice(&self.nonlinear_variables);
        true
    }
    fn get_nlp_info(&mut self) -> Option<NlpInfo> {
        Some(NlpInfo {
            m: self.base_info.m + self.equations.len() as i32,
            nnz_jac_g: self.jacobian_size as i32,
            nnz_h_lag: self.hessian_coordinates.len() as i32,
            ..self.base_info
        })
    }
    fn get_bounds_info(&mut self, b: BoundsInfo<'_>) -> bool {
        let m = self.base_info.m as usize;
        for (k, e) in self.equations.iter().enumerate() {
            b.g_l[m + k] = e.bounds.min;
            b.g_u[m + k] = e.bounds.max;
        }
        let ok = self.base.get_bounds_info(BoundsInfo {
            x_l: &mut *b.x_l,
            x_u: &mut *b.x_u,
            g_l: &mut b.g_l[..m],
            g_u: &mut b.g_u[..m],
        });
        // Scaling a row would turn the large number into an ordinary bound.
        for v in b.x_l.iter_mut().chain(&mut *b.g_l) {
            if *v <= -NO_BOUND {
                *v = f64::NEG_INFINITY;
            }
        }
        for v in b.x_u.iter_mut().chain(&mut *b.g_u) {
            if *v >= NO_BOUND {
                *v = f64::INFINITY;
            }
        }
        ok
    }
    fn get_starting_point(&mut self, s: StartingPoint<'_>) -> bool {
        let m = self.base_info.m as usize;
        if s.init_lambda {
            s.lambda[m..].fill(0.);
        }
        self.base.get_starting_point(StartingPoint {
            lambda: &mut s.lambda[..m],
            ..s
        })
    }
    fn eval_f(&mut self, x: &[f64], new_x: bool) -> Option<f64> {
        self.base.eval_f(x, new_x)
    }
    fn eval_grad_f(&mut self, x: &[f64], new_x: bool, gradient: &mut [f64]) -> bool {
        self.base.eval_grad_f(x, new_x, gradient)
    }
    fn eval_g(&mut self, x: &[f64], new_x: bool, g: &mut [f64]) -> bool {
        let m = self.base_info.m as usize;
        if !self.base.eval_g(x, new_x, &mut g[..m]) {
            return false;
        }
        for (g, e) in g[m..].iter_mut().zip(&self.equations) {
            *g = e.value(x);
        }
        g.iter().all(|v| v.is_finite())
    }
    fn eval_jac_g(&mut self, x: Option<&[f64]>, new_x: bool, mode: SparsityRequest<'_>) -> bool {
        let mut nz = self.base_info.nnz_jac_g as usize;
        match mode {
            SparsityRequest::Structure { irow, jcol } => {
                if !self.base.eval_jac_g(
                    None,
                    new_x,
                    SparsityRequest::Structure {
                        irow: &mut irow[..nz],
                        jcol: &mut jcol[..nz],
                    },
                ) {
                    return false;
                }
                for (k, e) in self.equations.iter().enumerate() {
                    for &col in &e.jacobian_columns {
                        irow[nz] = self.base_info.m + k as i32;
                        jcol[nz] = col as i32;
                        nz += 1;
                    }
                }
            }
            SparsityRequest::Values { values } => {
                if !self.base.eval_jac_g(
                    x,
                    new_x,
                    SparsityRequest::Values {
                        values: &mut values[..nz],
                    },
                ) {
                    return false;
                }
                let Some(x) = x else {
                    return false;
                };
                for e in &self.equations {
                    let out = &mut values[nz..nz + e.jacobian_columns.len()];
                    out.fill(0.);
                    for &(i, a) in &e.linear_jacobian {
                        out[i] += a;
                    }
                    for t in &e.terms {
                        let z = t.inputs.each_ref().map(|v| v.value(x));
                        let g = t.function.step_gradient(z);
                        for (input, &derivative) in t.jacobian.iter().zip(&g) {
                            for &(i, a) in input {
                                out[i] += a * derivative;
                            }
                        }
                    }
                    nz += out.len();
                }
                return values.iter().all(|v| v.is_finite());
            }
        }
        true
    }
    fn eval_h(
        &mut self,
        x: Option<&[f64]>,
        new_x: bool,
        factor: f64,
        lambda: Option<&[f64]>,
        new_lambda: bool,
        mode: SparsityRequest<'_>,
    ) -> bool {
        match mode {
            SparsityRequest::Structure { irow, jcol } => {
                for (k, &(r, c)) in self.hessian_coordinates.iter().enumerate() {
                    irow[k] = r;
                    jcol[k] = c;
                }
            }
            SparsityRequest::Values { values } => {
                let (Some(x), Some(lambda)) = (x, lambda) else {
                    return false;
                };
                if !self.base_hessian_values.is_empty()
                    && !self.base.eval_h(
                        Some(x),
                        new_x,
                        factor,
                        Some(&lambda[..self.base_info.m as usize]),
                        new_lambda,
                        SparsityRequest::Values {
                            values: &mut self.base_hessian_values,
                        },
                    )
                {
                    return false;
                }
                values.fill(0.);
                for (&k, &v) in self
                    .base_hessian_positions
                    .iter()
                    .zip(&self.base_hessian_values)
                {
                    values[k] += v;
                }
                for (k, e) in self.equations.iter().enumerate() {
                    for t in &e.terms {
                        if t.hessian.is_empty() {
                            continue;
                        }
                        let h = t
                            .function
                            .data(t.inputs.each_ref().map(|v| v.value(x)))
                            .hessian;
                        let multiplier = lambda[self.base_info.m as usize + k];
                        for &(position, a) in &t.hessian {
                            values[position] += multiplier
                                * (a[0] * h[0][0]
                                    + a[1] * h[1][0]
                                    + a[2] * h[1][1]
                                    + a[3] * h[2][0]
                                    + a[4] * h[2][1]
                                    + a[5] * h[2][2]);
                        }
                    }
                }
                return values.iter().all(|v| v.is_finite());
            }
        }
        true
    }
    fn get_constraints_linearity(&mut self, types: &mut [pounce_nlp::tnlp::Linearity]) -> bool {
        let m = self.base_info.m as usize;
        if !self.base.get_constraints_linearity(&mut types[..m]) {
            return false;
        }
        for (kind, equation) in types[m..].iter_mut().zip(&self.equations) {
            *kind = if equation.terms.iter().all(|t| t.function.is_linear()) {
                pounce_nlp::tnlp::Linearity::Linear
            } else {
                pounce_nlp::tnlp::Linearity::NonLinear
            };
        }
        true
    }
    fn get_objective_variables_linearity(
        &mut self,
        types: &mut [pounce_nlp::tnlp::Linearity],
    ) -> bool {
        self.base.get_objective_variables_linearity(types)
    }
    fn derivative_proofs(&mut self) -> pounce_nlp::constant_derivatives::DerivativeProofs {
        if self.equations.is_empty() {
            self.base.derivative_proofs()
        } else {
            Default::default()
        }
    }
    fn finalize_solution(&mut self, s: Solution<'_>, data: &IpoptData, cq: &IpoptCq) {
        let m = self.base_info.m as usize;
        self.base.finalize_solution(
            Solution {
                g: &s.g[..m],
                lambda: &s.lambda[..m],
                ..s
            },
            data,
            cq,
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::optimization::nlp::sqp::SqpProblem;
    use oximo::prelude::*;

    #[test]
    fn pressure_laws_handle_reverse_flow_and_outlet_contact() {
        for (q, value, slope, curvature) in
            [(-2., -4., 4., -2.), (0., 0., 0., 0.), (2., 4., 4., 2.)]
        {
            let x = [q, 0., 0.];
            let loss = PhysicalFunction::TunnelLoss;
            assert_eq!(loss.value(x), value);
            assert_eq!(loss.gradient(x)[0], slope);
            assert_eq!(loss.data(x).hessian[0][0], curvature);
            let machine = PhysicalFunction::MachineLoss;
            assert_eq!(machine.value(x), q * q);
            assert_eq!(machine.gradient(x)[0], 2. * q);
            assert_eq!(machine.data(x).hessian[0][0], 2.);
        }
        let outlet = PhysicalFunction::OutletFloor(12.);
        for (level, slope) in [(11., 0.), (12., 0.5), (13., 1.)] {
            let x = [level, 0., 0.];
            assert_eq!(outlet.value(x), level.max(12.));
            assert_eq!(outlet.gradient(x)[0], slope);
            assert_eq!(outlet.data(x).hessian[0][0], 0.);
        }
    }

    /// Dense symmetric matrix from possibly repeated triangular triplets.
    fn dense(n: usize, entries: &[(usize, usize, f64)]) -> DMatrix<f64> {
        let mut h = DMatrix::zeros(n, n);
        for &(r, c, v) in entries {
            h[(r, c)] += v;
            if r != c {
                h[(c, r)] += v;
            }
        }
        h
    }

    /// The model `H⁺` and exact Hessian `H` at `(x, λ)`.
    fn hessians(nlp: &mut Nlp, x: &[f64], lambda: &[f64]) -> (DMatrix<f64>, DMatrix<f64>) {
        let mut values = vec![0.; nlp.hessian_coordinates.len()];
        assert!(nlp.eval_h(
            Some(x),
            true,
            1.,
            Some(lambda),
            true,
            SparsityRequest::Values {
                values: &mut values
            },
        ));
        let exact: Vec<_> = nlp
            .hessian_coordinates
            .iter()
            .zip(values)
            .map(|(&(r, c), v)| (r as usize, c as usize, v))
            .collect();
        let convex = nlp.convex_hessian(x, lambda);
        (dense(x.len(), &convex), dense(x.len(), &exact))
    }

    fn smallest_eigenvalue(h: DMatrix<f64>) -> f64 {
        h.symmetric_eigenvalues().min()
    }

    #[test]
    fn convex_hessian_is_positive_semidefinite_and_bounds_the_lagrangian_curvature() {
        let m = Model::new("mixed curvature");
        variable!(m, -10.0 <= a <= 10.0, initial = 1.0);
        variable!(m, -10.0 <= b <= 10.0, initial = 1.0);
        variable!(m, -10.0 <= c <= 10.0, initial = 1.0);
        variable!(m, 0.0 <= gate <= 1.0, initial = 0.5);
        // Indefinite algebraic row coupled to a separate convex objective block.
        constraint!(m, a * b == 1.0);
        objective!(m, Min, c.square());
        let i = |v: Option<oximo::prelude::VarId>| v.unwrap().index();
        let index = [
            i(a.var_id()),
            i(b.var_id()),
            i(c.var_id()),
            i(gate.var_id()),
        ];
        let input = |terms: &[(usize, f64)]| {
            let mut form = LinearForm::default();
            for &(k, v) in terms {
                form.coefficients.insert(index[k], v);
            }
            form
        };
        let mut tunnel = crate::Tunnel::new("Gate", "A", "B", 10., 5.);
        tunnel.continuous_opening = Some(Bounds::new(0.2, 1.));
        let term = |function, inputs, weight| Term {
            function,
            inputs,
            weight,
        };
        let zero = LinearForm::default;
        let equations = vec![Equation {
            linear: zero(),
            bounds: Bounds::new(0., 0.),
            terms: vec![
                term(
                    PhysicalFunction::GateDrive(Arc::new(tunnel)),
                    [input(&[(0, 1.), (1, -2.)]), input(&[(3, 1.)]), zero()],
                    0.3,
                ),
                term(
                    PhysicalFunction::MachineLoss,
                    [input(&[(1, 1.), (2, 3.)]), zero(), zero()],
                    -0.7,
                ),
            ],
        }];
        let mut nlp = crate::optimization::nlp::prepare(&m, equations).unwrap();
        let mut indefinite = 0;
        for x in [[1., 2., -1., 0.4], [3., -1., 2., 0.9], [-2., 0.5, 1., 0.3]] {
            let mut point = [0.; 4];
            for (k, &j) in index.iter().enumerate() {
                point[j] = x[k];
            }
            for lambda in [[1., 1.], [1., -1.], [-2., 3.], [0., 0.]] {
                let (convex, exact) = hessians(&mut nlp, &point, &lambda);
                let tolerance = 1e-10 * (1. + exact.amax());
                indefinite += usize::from(smallest_eigenvalue(exact.clone()) < -tolerance);
                assert!(smallest_eigenvalue(convex.clone()) >= -tolerance);
                assert!(smallest_eigenvalue(&convex - &exact) >= -tolerance);
                if lambda == [0., 0.] {
                    // Only the convex objective is left: nothing is modified.
                    assert!((convex - exact).amax() <= tolerance);
                }
            }
        }
        assert!(indefinite >= 6, "{indefinite}");
    }

    #[test]
    fn gate_drive_derivatives_match_differences_in_head_and_position() {
        let mut plain = crate::Tunnel::new("Gate", "A", "B", 10., 5.);
        let mut curved = plain.clone();
        curved.loss_factor = 1.;
        curved.gate_loss_factor_curve =
            Some(TableCurve::new(vec![0., 0.5, 1.], vec![100., 10., 0.]).unwrap());
        plain.continuous_opening = Some(Bounds::new(0.2, 1.));
        for tunnel in [plain, curved] {
            let f = PhysicalFunction::GateDrive(Arc::new(tunnel));
            for x in [[3., 0.6, 0.], [-2., 0.3, 0.], [1.5, 0.8, 0.]] {
                let d = f.data(x);
                for j in 0..2 {
                    let h = 1e-6;
                    let (mut l, mut r) = (x, x);
                    l[j] -= h;
                    r[j] += h;
                    let fd = (f.value(r) - f.value(l)) / (2. * h);
                    assert!(
                        (fd - d.gradient[j]).abs() < 1e-5 * fd.abs().max(1.),
                        "{x:?} {j}"
                    );
                    for i in 0..2 {
                        let fd = (f.data(r).gradient[i] - f.data(l).gradient[i]) / (2. * h);
                        assert!((fd - d.hessian[i][j]).abs() < 1e-4 * fd.abs().max(1.));
                    }
                }
            }
        }
    }

    fn passage() -> Arc<PreparedPassage> {
        use crate::{Element, Passage, Section};
        let section = Section::circle(5.).unwrap();
        Arc::new(PreparedPassage::new(&Passage::new(vec![
            Element::reach(100., section.clone(), 800., 35.),
            Element::gate(100.5, section.clone()),
            Element::reach(99., section, 1200., 35.),
        ])))
    }

    #[test]
    fn passage_levels_match_differences_and_agree_where_the_flow_reverses() {
        let p = passage();
        for f in [
            PhysicalFunction::PassageSupply(p.clone()),
            PhysicalFunction::PassageDemand(p),
        ] {
            // Partly full with a clear and an immersed gate, full, and dry.
            for level in [98., 101.7, 103.2, 108.] {
                for q in [-20., -2., 2., 20.] {
                    for b in [0.13, 0.37, 0.93] {
                        let x = [level, q, b];
                        let gradient = f.gradient(x);
                        for (j, derivative) in gradient.into_iter().enumerate() {
                            let h = 1e-6;
                            let (mut l, mut r) = (x, x);
                            l[j] -= h;
                            r[j] += h;
                            let fd = (f.value(r) - f.value(l)) / (2. * h);
                            assert!(
                                (fd - derivative).abs() < 1e-3 * fd.abs().max(1e-3),
                                "{x:?} {j}: {fd} {derivative}"
                            );
                        }
                    }
                }
                let across = f.value([level, 1e-9, 0.4]) - f.value([level, -1e-9, 0.4]);
                assert!(across.abs() < 1e-12);
            }
        }
    }

    #[test]
    fn steps_see_a_clear_gate_and_a_dry_passage() {
        let need = PhysicalFunction::PassageDemand(passage());
        // The edge at 5 m is far above the water: no exact influence, but
        // steps take the flow to be proportional to the opening.
        let clear = [101., 1., 1.];
        assert_eq!(need.gradient(clear)[2], 0.);
        let [head, flow, opening] = need.step_gradient(clear);
        assert_eq!([head, flow], need.gradient(clear)[..2]);
        assert!(flow > 0. && (opening + flow).abs() < 1e-12);
        // At rest the exact equation leaves the flow open; steps do not.
        let dry = [95., 0., 0.4];
        assert_eq!(need.gradient(dry), [0.; 3]);
        assert!(need.step_gradient(dry)[1] > 0.);
        // A gate with more than a proportional influence keeps its slope, and
        // so does the level supplied, which does not depend on the flow.
        let supply = PhysicalFunction::PassageSupply(passage());
        assert_eq!(supply.step_gradient(clear), supply.gradient(clear));
    }

    #[test]
    fn a_passage_gate_takes_the_opening_that_passes_the_planned_flows() {
        let p = passage();
        let range = Bounds::new(0.05, 1.);
        for sign in [1., -1.] {
            let ends = |a: f64, b: f64| if sign > 0. { [a, b] } else { [b, a] };
            let step = |b: f64, high: f64, low: f64| {
                let [s, t] = ends(high, low);
                [s, t, p.law(b).discharge(s, t)]
            };
            let steps = [step(0.3, 104., 101.), step(0.3, 103.5, 101.2)];
            assert!((p.opening_for(range, 1., &steps) - 0.3).abs() < 1e-6);
            // Out of reach, or unaffected by the gate, which then stays.
            let [s, t, q] = steps[0];
            assert_eq!(p.opening_for(range, 0.2, &[[s, t, 9. * q]]), 1.);
            assert_eq!(p.opening_for(range, 0.2, &[[s, t, 1e-3 * q]]), 0.05);
            assert_eq!(p.opening_for(range, 0.7, &[step(1., 101., 95.)]), 0.7);
            assert_eq!(p.opening_for(range, 0.7, &[[95., 96., 0.]]), 0.7);
        }
    }

    #[test]
    fn a_held_gate_position_passes_the_mean_planned_flow_in_either_direction() {
        let (loss, planned) = (2., 0.5);
        let mut tunnel = crate::Tunnel::new("Gate", "A", "B", 10., loss);
        tunnel.continuous_opening = Some(Bounds::new(0.1, 1.));
        let tunnel = Arc::new(tunnel);
        // One position holds for two hydraulic steps with their own heads.
        for flows in [[1., 1.5], [-1., -1.5]] {
            let m = Model::new("held gate");
            // Two head differences, two flows and the position.
            variable!(m, -9.0 <= v[i in 0..5] <= 9.0);
            objective!(m, Max, v[4] + 0.0);
            let form = |i: usize| LinearForm::variable(v[i].var_id().unwrap().index(), 1.);
            let laws = (0..2)
                .map(|t| Equation::gate_pressure(form(t), form(2 + t), form(4), tunnel.clone()))
                .collect();
            let nlp = crate::optimization::nlp::prepare(&m, laws).unwrap();
            let mut x = vec![0.; 5];
            for t in 0..2 {
                x[t] = loss / planned * flows[t] * f64::abs(flows[t]);
                x[2 + t] = flows[t];
            }
            SqpProblem::position_gates(&nlp, &mut x, &[0.1; 5], &[1.; 5]);
            assert!((x[4] - planned).abs() < 1e-12);
            SqpProblem::position_gates(&nlp, &mut x, &[0.1; 5], &[0.4; 5]);
            assert_eq!(x[4], 0.4);
        }
    }

    fn lagrangian_gradient(
        problem: &mut dyn TNLP,
        x: &[f64],
        factor: f64,
        lambda: &[f64],
    ) -> Vec<f64> {
        let info = problem.get_nlp_info().unwrap();
        let mut gradient = vec![0.; x.len()];
        assert!(problem.eval_grad_f(x, true, &mut gradient));
        for g in &mut gradient {
            *g *= factor;
        }
        let mut rows = vec![0; info.nnz_jac_g as usize];
        let mut cols = rows.clone();
        let mut values = vec![0.; rows.len()];
        assert!(problem.eval_jac_g(
            None,
            false,
            SparsityRequest::Structure {
                irow: &mut rows,
                jcol: &mut cols
            }
        ));
        assert!(problem.eval_jac_g(
            Some(x),
            true,
            SparsityRequest::Values {
                values: &mut values
            }
        ));
        for k in 0..values.len() {
            gradient[cols[k] as usize] += lambda[rows[k] as usize] * values[k];
        }
        gradient
    }

    #[test]
    fn complete_watercourse_lagrangian_matches_directional_second_differences() {
        let case: crate::ScheduleCase =
            serde_json::from_str(include_str!("../../examples/data/tabulated_cascade.json"))
                .unwrap();
        let prepared = crate::PreparedProblem::new(&case).unwrap();
        let controls = crate::optimization::start::DiscreteControls {
            unit_on: vec![vec![true; case.prices.len()]; case.system.units.len()],
            gate_position: vec![vec![0; case.prices.len()]; case.system.tunnels.len()],
            river_on: vec![],
        };
        let mut problem = crate::optimization::dispatch::build_dispatch(
            &prepared,
            &controls,
            None,
            &prepared.operating_points,
            crate::deadline::Deadline::default(),
        )
        .unwrap()
        .problem;
        let info = problem.get_nlp_info().unwrap();
        let (n, m) = (info.n as usize, info.m as usize);
        let (mut lo, mut hi, mut gl, mut gu) = (vec![0.; n], vec![0.; n], vec![0.; m], vec![0.; m]);
        assert!(problem.get_bounds_info(BoundsInfo {
            x_l: &mut lo,
            x_u: &mut hi,
            g_l: &mut gl,
            g_u: &mut gu
        }));
        let mut x = vec![0.; n];
        let mut zl = vec![0.; n];
        let mut zu = vec![0.; n];
        let mut multipliers = vec![0.; m];
        assert!(problem.get_starting_point(StartingPoint {
            init_x: true,
            x: &mut x,
            init_z: false,
            z_l: &mut zl,
            z_u: &mut zu,
            init_lambda: false,
            lambda: &mut multipliers
        }));
        for i in 0..n {
            if lo[i] < hi[i] {
                let perturb = 0.001 * ((i as f64 + 1.) * 1.37).cos() * x[i].abs().max(1.);
                x[i] = (x[i] + perturb).clamp(
                    lo[i] + (hi[i] - lo[i]) * 0.0001,
                    hi[i] - (hi[i] - lo[i]) * 0.0001,
                );
            }
        }
        let lambda: Vec<_> = (0..m)
            .map(|i| ((i as f64 + 1.) * 0.71).sin() * 0.3)
            .collect();
        let mut hr = vec![0; info.nnz_h_lag as usize];
        let mut hc = hr.clone();
        let mut h = vec![0.; hr.len()];
        assert!(problem.eval_h(
            None,
            false,
            0.7,
            None,
            false,
            SparsityRequest::Structure {
                irow: &mut hr,
                jcol: &mut hc
            }
        ));
        assert!(problem.eval_h(
            Some(&x),
            true,
            0.7,
            Some(&lambda),
            true,
            SparsityRequest::Values { values: &mut h }
        ));
        for phase in [0.3, 1.4, 2.7] {
            let direction: Vec<_> = (0..n)
                .map(|i| {
                    if lo[i] == hi[i] {
                        0.
                    } else {
                        ((i as f64 + 1.) * phase).cos() / (n as f64).sqrt()
                    }
                })
                .collect();
            let mut product = vec![0.; n];
            for ((&r, &c), &v) in hr.iter().zip(&hc).zip(&h) {
                let (r, c) = (r as usize, c as usize);
                product[r] += v * direction[c];
                if r != c {
                    product[c] += v * direction[r];
                }
            }
            let step = 1e-5;
            let plus: Vec<_> = x
                .iter()
                .zip(&direction)
                .map(|(&v, &d)| v + step * d)
                .collect();
            let minus: Vec<_> = x
                .iter()
                .zip(&direction)
                .map(|(&v, &d)| v - step * d)
                .collect();
            let a = lagrangian_gradient(&mut problem, &plus, 0.7, &lambda);
            let b = lagrangian_gradient(&mut problem, &minus, 0.7, &lambda);
            let numerical: Vec<_> = a
                .iter()
                .zip(&b)
                .map(|(&a, &b)| (a - b) / (2. * step))
                .collect();
            let norm = product
                .iter()
                .chain(&numerical)
                .map(|v| v.abs())
                .fold(1., f64::max);
            let error = product
                .iter()
                .zip(&numerical)
                .map(|(a, b)| (a - b).abs())
                .fold(0., f64::max);
            assert!(
                error < 1e-5 * norm,
                "directional Hessian error {error}, scale {norm}"
            );
        }
    }
    #[test]
    fn affine_paths_and_algebraic_terms_share_correct_sparse_second_derivatives() {
        let m = Model::new("constitutive chain rule");
        variable!(m,0.0<=a<=4.0,initial=0.2);
        variable!(m,0.0<=b<=4.0,initial=2.4);
        variable!(m,0.0<=head<=30.0,initial=14.0);
        constraint!(m, a.square() + a * b <= 5.0);
        objective!(m, Min, a.square() + b * head + head.square());
        let ai = a.var_id().unwrap().index();
        let bi = b.var_id().unwrap().index();
        let law = StorageHeadEquation {
            rule: crate::river::HeadRule::Chords,
            curve: Arc::new(crate::StorageCurve::Table(
                TableCurve::new(vec![0., 1., 3., 4.], vec![10., 12., 20., 21.]).unwrap(),
            )),
            vertices: vec![
                (
                    0.,
                    LinearForm {
                        constant: 0.,
                        coefficients: BTreeMap::from([(ai, 1.)]),
                    },
                ),
                (
                    0.4,
                    LinearForm {
                        constant: 0.2,
                        coefficients: BTreeMap::from([(ai, 0.3), (bi, 0.7)]),
                    },
                ),
                (
                    1.,
                    LinearForm {
                        constant: 0.,
                        coefficients: BTreeMap::from([(bi, 1.)]),
                    },
                ),
            ],
            head: head.var_id().unwrap().index(),
        };
        // A point evaluation sends the same affine form to both inputs.
        // Check the mixed second derivatives along that diagonal as well.
        let polynomial = StorageHeadEquation {
            curve: Arc::new(crate::StorageCurve::Polynomial {
                reference_volume: 1.,
                elevation: 10.,
                slope: 2.,
                curvature: 0.3,
            }),
            rule: crate::river::HeadRule::Points(vec![1. / 6., 2. / 3., 1. / 6.]),
            vertices: law.vertices.clone(),
            head: law.head,
        };
        let mut problem =
            crate::optimization::nlp::prepare(&m, vec![law.into(), polynomial.into()]).unwrap();
        check_derivatives(
            &mut problem,
            &[[0.2, 2.4, 14.], [2.6, 0.4, 14.], [1.2, 2.5, 14.]],
            &[0.6, 1.3, -0.9],
        );
    }
    #[test]
    fn turbine_rows_preserve_sparse_second_derivatives_with_coupled_inputs() {
        let m = Model::new("turbine chain rule");
        variable!(m,0.0<=a<=4.0,initial=0.2);
        variable!(m,0.0<=b<=4.0,initial=2.4);
        variable!(m,0.0<=power<=30.0,initial=14.0);
        constraint!(m, a.square() + a * b <= 5.0);
        objective!(m, Min, a.square() + b * power + power.square());
        let curve = Arc::new(
            TurbineTable::new(
                vec![80., 120., 160.],
                vec![
                    TableCurve::new(vec![0., 6., 11., 20.], vec![0.6, 0.85, 0.9, 0.82]).unwrap(),
                    TableCurve::new(vec![0., 7., 13., 20.], vec![0.65, 0.88, 0.92, 0.85]).unwrap(),
                    TableCurve::new(vec![0., 4., 10., 20.], vec![0.6, 0.86, 0.94, 0.87]).unwrap(),
                ],
                vec![
                    Bounds::new(2., 12.),
                    Bounds::new(3., 15.),
                    Bounds::new(4., 20.),
                ],
                crate::TurbineOptions {
                    interpolation: crate::DischargeInterpolation::Pchip,
                    ..Default::default()
                },
            )
            .unwrap(),
        );
        let flow = LinearForm {
            constant: 2.,
            coefficients: BTreeMap::from([
                (a.var_id().unwrap().index(), 3.),
                (b.var_id().unwrap().index(), 1.),
            ]),
        };
        let head = LinearForm {
            constant: 80.,
            coefficients: BTreeMap::from([
                (a.var_id().unwrap().index(), 10.),
                (b.var_id().unwrap().index(), 3.),
            ]),
        };
        let mut unit = crate::Unit::new(
            "Turbine",
            "Station",
            Bounds::new(0., 20.),
            Bounds::new(0., 30.),
            Bounds::new(80., 160.),
            crate::Efficiency::Table((*curve).clone()),
        );
        unit.minimum_efficiency = 0.6;
        unit.generator_efficiency_curve =
            Some(TableCurve::new(vec![0., 15., 30.], vec![0.88, 0.95, 0.97]).unwrap());
        let equations = Equation::production(
            Arc::new(unit),
            flow,
            head,
            LinearForm::variable(power.var_id().unwrap().index(), 10.),
            20.,
            10.,
            crate::hydraulics::head_limits::MachineDomain {
                head_span_required: [true; 4],
                flow_envelope_required: [true; 2],
                efficiency_bounds: Bounds::new(0., 1.),
            },
        );
        let mut problem = crate::optimization::nlp::prepare(&m, equations).unwrap();
        check_derivatives(
            &mut problem,
            &[[0.2, 2.4, 14.], [2.6, 0.4, 14.], [1.2, 2.5, 14.]],
            &[0.6, 1.3, -0.2, 0.4, -0.7],
        );
    }
    #[test]
    fn river_law_jacobians_and_lagrangian_hessians_include_shared_inputs() {
        let m = Model::new("river chain rule");
        variable!(m,0.<=a<=4.,initial=0.2);
        variable!(m,0.<=b<=4.,initial=2.4);
        variable!(m,0.<=z<=30.,initial=14.);
        constraint!(m, a.square() + a * b <= 5.);
        objective!(m, Min, a.square() + b * z + z.square());
        let flow = crate::optimization::nlp::linear_form(&m, (a * 3. + b + 2.).into()).unwrap();
        let reference =
            crate::optimization::nlp::linear_form(&m, (a * 10. + b * 3. + 80.).into()).unwrap();
        let curves = vec![
            TableCurve::new(vec![-20., 0., 20.], vec![-4., 0., 8.]).unwrap(),
            TableCurve::new(vec![-20., 0., 20.], vec![-8., 0., 16.]).unwrap(),
        ];
        let functions = [
            PhysicalFunction::Transfer(Arc::new(crate::river::transport::ReleaseFraction {
                references: vec![0., 10., 40.],
                coefficients: vec![0.8, 0.6, 0.2],
            })),
            PhysicalFunction::OutletTable(Arc::new(
                TableCurve::new(vec![0., 10., 30.], vec![1., 4., 8.]).unwrap(),
            )),
            PhysicalFunction::LevelFlow(Arc::new(
                crate::LevelFlowCurve::new(vec![80., 160.], curves).unwrap(),
            )),
        ];
        let equations = functions
            .into_iter()
            .map(|function| Equation {
                linear: LinearForm::variable(z.var_id().unwrap().index(), -2.),
                terms: vec![Term {
                    function,
                    inputs: [flow.clone(), reference.clone(), Default::default()],
                    weight: 0.3,
                }],
                bounds: Bounds::new(0., 0.),
            })
            .collect();
        let mut problem = crate::optimization::nlp::prepare(&m, equations).unwrap();
        check_derivatives(
            &mut problem,
            &[[0.2, 2.4, 14.], [2.6, 0.4, 14.], [1.2, 2.5, 14.]],
            &[0.6, 1.3, -0.2, 0.4],
        );
    }
    fn check_derivatives(problem: &mut dyn TNLP, points: &[[f64; 3]], lambda: &[f64]) {
        let info = problem.get_nlp_info().unwrap();
        let mut hr = vec![0; info.nnz_h_lag as usize];
        let mut hc = hr.clone();
        assert!(problem.eval_h(
            None,
            false,
            0.7,
            None,
            false,
            SparsityRequest::Structure {
                irow: &mut hr,
                jcol: &mut hc
            }
        ));
        for &point in points {
            let mut values = vec![0.; hr.len()];
            assert!(problem.eval_h(
                Some(&point),
                true,
                0.7,
                Some(lambda),
                true,
                SparsityRequest::Values {
                    values: &mut values
                }
            ));
            let mut dense = [[0.; 3]; 3];
            for (k, &v) in values.iter().enumerate() {
                dense[hr[k] as usize][hc[k] as usize] = v;
                dense[hc[k] as usize][hr[k] as usize] = v;
            }
            for column in 0..3 {
                let mut plus = point;
                plus[column] += 1e-5;
                let mut minus = point;
                minus[column] -= 1e-5;
                let mut gp = vec![0.; info.m as usize];
                let mut gn = gp.clone();
                assert!(problem.eval_g(&plus, true, &mut gp));
                assert!(problem.eval_g(&minus, true, &mut gn));
                let mut jr = vec![0; info.nnz_jac_g as usize];
                let mut jc = jr.clone();
                let mut jv = vec![0.; jr.len()];
                assert!(problem.eval_jac_g(
                    None,
                    false,
                    SparsityRequest::Structure {
                        irow: &mut jr,
                        jcol: &mut jc
                    }
                ));
                assert!(problem.eval_jac_g(
                    Some(&point),
                    true,
                    SparsityRequest::Values { values: &mut jv }
                ));
                for row in 0..info.m as usize {
                    let expected: f64 = (0..jv.len())
                        .filter(|&k| jr[k] as usize == row && jc[k] as usize == column)
                        .map(|k| jv[k])
                        .sum();
                    assert!(((gp[row] - gn[row]) / 2e-5 - expected).abs() < 1e-7);
                }
                let p = lagrangian_gradient(problem, &plus, 0.7, lambda);
                let n = lagrangian_gradient(problem, &minus, 0.7, lambda);
                for row in 0..3 {
                    assert!(
                        ((p[row] - n[row]) / 2e-5 - dense[row][column]).abs() < 1e-7,
                        "{point:?}, ({row},{column})"
                    );
                }
            }
        }
    }
}
