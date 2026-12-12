//! Direct analytical sparse NLP builder and constitutive equation evaluator.
//!
//! Prepares linear conservation rows in contiguous CSR storage and compiles
//! local physical laws (machine curves, storage integrals, river transfers,
//! pressure losses, and outlet ratings) into contiguous sparse first- and
//! second-derivative maps reused across SQP iterations without expression-tree
//! or symbolic-AD overhead.

use crate::{
    Bounds, Error, TableCurve, TurbineTable, Unit,
    deadline::Deadline,
    numerics::{Affine, LinearForm, curve::Derivatives2},
    optimization::nlp::{NlpDimensions, NlpEvaluator, reduce::ReductionHints},
};
use nalgebra::SVector;
use num_dual::{DualNum, gradient, hessian};
use std::{
    collections::{BTreeMap, HashMap},
    sync::Arc,
};

pub(crate) struct StorageHeadEquation {
    pub curve: Arc<crate::StorageCurve>,
    /// Fractional time and affine physical volume (m³), including both endpoints.
    pub vertices: Vec<(f64, LinearForm)>,
    pub head: usize,
    pub head_scale: f64,
}

pub(crate) enum PhysicalFunction {
    StorageMean(Arc<crate::StorageCurve>),
    Production(Arc<Unit>),
    ShaftPower(Arc<Unit>),
    Efficiency(Arc<Unit>),
    HeadSpan(
        Arc<crate::hydraulics::head_limits::HeadEnvelope>,
        crate::hydraulics::head_limits::HeadLimit,
    ),
    Transfer(Arc<crate::river::transport::ReleaseFraction>),
    Table(Arc<TableCurve>),
    LevelFlow(Arc<crate::LevelFlowCurve>),
    OutletTable(Arc<TableCurve>),
    Characteristic(Arc<crate::PumpCharacteristic>),
    MinimumFlow(Arc<TurbineTable>),
    MaximumFlow(Arc<TurbineTable>),
    /// `f(a) = a^2` (unit head loss, weir/orifice square-root lift, polynomial curvature).
    Square,
    /// `f(a) = a * |a|` (signed tunnel pressure head loss).
    SignedSquare,
    /// `f(a) = a^3` (weir discharge from square-root depth).
    Cube,
    /// `f(a, b) = a * b` (orifice discharge `root * gate`, signed head guard `q * h`).
    Product,
    /// `f(a) = max(a, 0) = (a + |a|) / 2` (dry crest depth and outlet head floor).
    PositivePart,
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
            _ => unreachable!("this physical function uses analytic derivatives"),
        }
    }

    fn has_hessian(&self) -> bool {
        !matches!(self, Self::Table(_) | Self::PositivePart)
            && !matches!(
                self,
                Self::StorageMean(c)
                    if matches!(&**c, crate::StorageCurve::Polynomial { curvature, .. } if *curvature == 0.)
            )
    }

    /// Mask of the 6 lower-triangular Hessian slots `[h00, h10, h11, h20, h21, h22]`
    /// that can be nonzero for this function, preventing unnecessary zero entries.
    fn hessian_mask(&self) -> [bool; 6] {
        match self {
            Self::Square | Self::SignedSquare | Self::Cube | Self::Transfer(_) => {
                [true, false, false, false, false, false]
            }
            Self::Characteristic(_) | Self::MinimumFlow(_) | Self::MaximumFlow(_) => {
                [false, false, true, false, false, false]
            }
            Self::Product => [false, true, false, false, false, false],
            Self::StorageMean(_)
            | Self::ShaftPower(_)
            | Self::Efficiency(_)
            | Self::LevelFlow(_)
            | Self::OutletTable(_) => [true, true, true, false, false, false],
            Self::Production(_) | Self::HeadSpan(_, _) => [true; 6],
            Self::Table(_) | Self::PositivePart => [false; 6],
        }
    }

    fn gradient(&self, x: [f64; 3]) -> [f64; 3] {
        match self {
            Self::Efficiency(_)
            | Self::Production(_)
            | Self::ShaftPower(_)
            | Self::HeadSpan(_, _)
            | Self::OutletTable(_) => {
                let (_, g) = gradient(|x| self.ad_value(&x), &SVector::from(x));
                std::array::from_fn(|i| g[i])
            }
            Self::Square => [2. * x[0], 0., 0.],
            Self::SignedSquare => [2. * x[0].abs(), 0., 0.],
            Self::Cube => [3. * x[0] * x[0], 0., 0.],
            Self::Product => [x[1], x[0], 0.],
            Self::PositivePart => [
                if x[0] > 0. {
                    1.
                } else if x[0] < 0. {
                    0.
                } else {
                    0.5
                },
                0.,
                0.,
            ],
            _ => self.data(x).gradient,
        }
    }

    fn value(&self, x: [f64; 3]) -> f64 {
        match self {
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
            Self::Square => x[0] * x[0],
            Self::SignedSquare => x[0] * x[0].abs(),
            Self::Cube => x[0] * x[0] * x[0],
            Self::Product => x[0] * x[1],
            Self::PositivePart => 0.5 * (x[0] + x[0].abs()),
        }
    }

    fn data(&self, x: [f64; 3]) -> Derivatives {
        match self {
            Self::Efficiency(_)
            | Self::Production(_)
            | Self::ShaftPower(_)
            | Self::HeadSpan(_, _)
            | Self::OutletTable(_) => {
                let (_, g, h) = hessian(|x| self.ad_value(&x), &SVector::from(x));
                Derivatives {
                    gradient: std::array::from_fn(|i| g[i]),
                    hessian: std::array::from_fn(|i| std::array::from_fn(|j| h[(i, j)])),
                }
            }
            Self::Transfer(c) => c.data(x[0]).into(),
            Self::StorageMean(c) => c.mean_data(x[0], x[1]).into(),
            Self::Characteristic(c) => c.discharge_data(x[1]).into(),
            Self::MinimumFlow(c) => c.envelope_data(x[1], false).into(),
            Self::MaximumFlow(c) => c.envelope_data(x[1], true).into(),
            Self::LevelFlow(c) => c.data(x[0], x[1]).into(),
            Self::Square => Derivatives {
                gradient: [2. * x[0], 0., 0.],
                hessian: [[2., 0., 0.], [0.; 3], [0.; 3]],
            },
            Self::SignedSquare => {
                let h00 = if x[0] > 0. {
                    2.
                } else if x[0] < 0. {
                    -2.
                } else {
                    0.
                };
                Derivatives {
                    gradient: [2. * x[0].abs(), 0., 0.],
                    hessian: [[h00, 0., 0.], [0.; 3], [0.; 3]],
                }
            }
            Self::Cube => Derivatives {
                gradient: [3. * x[0] * x[0], 0., 0.],
                hessian: [[6. * x[0], 0., 0.], [0.; 3], [0.; 3]],
            },
            Self::Product => Derivatives {
                gradient: [x[1], x[0], 0.],
                hessian: [[0., 1., 0.], [1., 0., 0.], [0.; 3]],
            },
            Self::PositivePart => Derivatives {
                gradient: self.gradient(x),
                hessian: [[0.; 3]; 3],
            },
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

/// `lower <= linear(x) + Σ weight * f(a(x), b(x), c(x)) <= upper`.
pub(crate) struct Equation {
    pub linear: LinearForm,
    pub terms: Vec<Term>,
    pub bounds: Bounds,
}

impl Equation {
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
                .vertices
                .windows(2)
                .map(|w| Term {
                    function: PhysicalFunction::StorageMean(law.curve.clone()),
                    inputs: [w[0].1.clone(), w[1].1.clone(), LinearForm::default()],
                    weight: (w[1].0 - w[0].0) / law.head_scale,
                })
                .collect(),
            bounds: Bounds::new(0., 0.),
        }
    }
}

// Contiguous sparse coefficients for repeated local evaluations.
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

impl From<Affine> for LinearFunction {
    fn from(mut aff: Affine) -> Self {
        aff.compress();
        Self {
            constant: aff.constant,
            coefficients: aff.terms,
        }
    }
}

impl LinearFunction {
    #[inline]
    fn value(&self, x: &[f64]) -> f64 {
        let mut s = self.constant;
        for &(i, a) in &self.coefficients {
            s += a * x[i];
        }
        s
    }
}

struct PreparedTerm {
    function: PhysicalFunction,
    inputs: [LinearFunction; 3],
    weight: f64,
    jacobian: [Vec<(usize, f64)>; 3],
    /// Sparse position in `hessian_coordinates` and chain-rule weights for
    /// `[H_00, H_10, H_11, H_20, H_21, H_22]`.
    hessian: Vec<(usize, [f64; 6])>,
}

struct PreparedEquation {
    linear: LinearFunction,
    bounds: Bounds,
    jacobian_columns: Vec<usize>,
    linear_jacobian: Vec<(usize, f64)>,
    terms: Vec<PreparedTerm>,
}

/// Direct builder for a continuous nonlinear dispatch problem.
#[derive(Default)]
pub(crate) struct NlpBuilder {
    x_l: Vec<f64>,
    x_u: Vec<f64>,
    x0: Vec<Option<f64>>,
    /// Linear constraints `(terms, lo, hi)` after subtracting `constant` from bounds.
    linear_rows: Vec<(Vec<(usize, f64)>, f64, f64)>,
    equations: Vec<Equation>,
    obj_const: f64,
    obj_linear: Affine,
    /// Quadratic objective terms `sum_k weight_k * a_k(x) * b_k(x)` (always minimized).
    obj_quad: Vec<(f64, Affine, Affine)>,
}

impl NlpBuilder {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_var(&mut self, lb: f64, ub: f64) -> usize {
        let id = self.x_l.len();
        self.x_l.push(lb);
        self.x_u.push(ub);
        self.x0.push(None);
        id
    }

    pub fn add_vars(&mut self, count: usize, lb: f64, ub: f64) -> std::ops::Range<usize> {
        let start = self.x_l.len();
        self.x_l.resize(start + count, lb);
        self.x_u.resize(start + count, ub);
        self.x0.resize(start + count, None);
        start..start + count
    }

    pub fn set_bounds(&mut self, var: usize, lb: f64, ub: f64) -> Result<(), Error> {
        if lb.is_nan() || ub.is_nan() || lb > ub {
            return Err(Error::Model(format!(
                "invalid variable bounds [{lb}, {ub}]"
            )));
        }
        self.x_l[var] = lb;
        self.x_u[var] = ub;
        Ok(())
    }

    pub fn fix(&mut self, var: usize, value: f64) -> Result<(), Error> {
        if !value.is_finite() {
            return Err(Error::Model("non-finite fixed variable value".into()));
        }
        self.x_l[var] = value;
        self.x_u[var] = value;
        Ok(())
    }

    pub fn set_initial(&mut self, var: usize, value: f64) -> Result<(), Error> {
        if !value.is_finite() {
            return Err(Error::Model("non-finite initial variable value".into()));
        }
        self.x0[var] = Some(value);
        Ok(())
    }

    pub fn add_linear(&mut self, mut expr: Affine, lo: f64, hi: f64) {
        expr.compress();
        self.linear_rows
            .push((expr.terms, lo - expr.constant, hi - expr.constant));
    }

    pub fn add_eq(&mut self, expr: Affine, rhs: f64) {
        self.add_linear(expr, rhs, rhs);
    }

    pub fn add_le(&mut self, expr: Affine, rhs: f64) {
        self.add_linear(expr, f64::NEG_INFINITY, rhs);
    }

    pub fn add_ge(&mut self, expr: Affine, rhs: f64) {
        self.add_linear(expr, rhs, f64::INFINITY);
    }

    pub fn add_equation(&mut self, equation: Equation) {
        self.equations.push(equation);
    }

    pub fn extend_equations(&mut self, equations: impl IntoIterator<Item = Equation>) {
        self.equations.extend(equations);
    }

    pub fn set_linear_objective(&mut self, minimize: bool, expr: Affine) {
        let mut expr = if minimize { expr } else { expr.scaled(-1.) };
        expr.compress();
        self.obj_const = expr.constant;
        expr.constant = 0.;
        self.obj_linear = expr;
        self.obj_quad.clear();
    }

    /// Add a quadratic objective term `weight * a(x) * b(x)` (always minimized).
    pub fn add_quadratic_objective_term(&mut self, weight: f64, a: Affine, b: Affine) {
        if weight != 0. {
            self.obj_quad.push((weight, a, b));
        }
    }

    pub fn build(self, deadline: Deadline) -> Result<Nlp, Error> {
        deadline.check()?;
        let n = self.x_l.len();
        let x0: Vec<f64> = (0..n)
            .map(|j| {
                self.x0[j].unwrap_or_else(|| {
                    let (lb, ub) = (self.x_l[j], self.x_u[j]);
                    if lb.is_finite() && ub.is_finite() {
                        0.5 * lb + 0.5 * ub
                    } else {
                        0.0_f64.max(lb).min(ub)
                    }
                })
            })
            .collect();

        // Filter satisfied all-fixed linear rows and intersect duplicate affine directions.
        let mut kept_rows: Vec<Vec<(usize, f64)>> = Vec::with_capacity(self.linear_rows.len());
        let mut lin_g_l: Vec<f64> = Vec::with_capacity(self.linear_rows.len());
        let mut lin_g_u: Vec<f64> = Vec::with_capacity(self.linear_rows.len());
        let mut affine_rows: HashMap<Vec<(usize, u64)>, usize> =
            HashMap::with_capacity(self.linear_rows.len());

        for (terms, lo, hi) in self.linear_rows {
            // A redundant fixed row may otherwise introduce an inequality slack
            // with no strict interior. Contradictory fixed rows still reach SQP.
            let fixed_val = terms.iter().try_fold(0.0_f64, |sum, &(col, c)| {
                if c == 0. {
                    Some(sum)
                } else if self.x_l[col] == self.x_u[col] {
                    Some(sum + c * self.x_l[col])
                } else {
                    None
                }
            });
            if fixed_val.is_some_and(|v| v.is_finite() && lo <= v && v <= hi) {
                continue;
            }
            let key: Vec<(usize, u64)> = terms.iter().map(|&(col, c)| (col, c.to_bits())).collect();
            if let Some(&prev) = affine_rows.get(&key) {
                let intersection = (lo.max(lin_g_l[prev]), hi.min(lin_g_u[prev]));
                if intersection.0 <= intersection.1 {
                    lin_g_l[prev] = intersection.0;
                    lin_g_u[prev] = intersection.1;
                    continue;
                }
            } else {
                affine_rows.insert(key, kept_rows.len());
            }
            kept_rows.push(terms);
            lin_g_l.push(lo);
            lin_g_u.push(hi);
        }
        deadline.check()?;

        // Pack surviving linear rows into contiguous CSR.
        let m_lin = kept_rows.len();
        let lin_nnz: usize = kept_rows.iter().map(Vec::len).sum();
        let mut lin_row_ptr = Vec::with_capacity(m_lin + 1);
        let mut lin_col_idx = Vec::with_capacity(lin_nnz);
        let mut lin_vals = Vec::with_capacity(lin_nnz);
        lin_row_ptr.push(0);
        for row in kept_rows {
            for (col, val) in row {
                lin_col_idx.push(col);
                lin_vals.push(val);
            }
            lin_row_ptr.push(lin_col_idx.len());
        }

        // Compile objective linear & quadratic parts.
        let mut obj_linear = self.obj_linear;
        obj_linear.compress();
        let obj_quad: Vec<(f64, LinearFunction, LinearFunction)> = self
            .obj_quad
            .into_iter()
            .map(|(w, a, b)| (w, LinearFunction::from(a), LinearFunction::from(b)))
            .collect();

        // Collect all Hessian sparsity coordinates (lower triangle: row >= col).
        let mut coord_map: HashMap<(i32, i32), usize> = HashMap::new();
        let mut obj_hess_raw: HashMap<(i32, i32), f64> = HashMap::new();
        for &(w, ref a, ref b) in &obj_quad {
            for &(ca, va) in &a.coefficients {
                for &(cb, vb) in &b.coefficients {
                    let key = (ca.max(cb) as i32, ca.min(cb) as i32);
                    // d^2/dx_i dx_j (w * (a^T x)(b^T x)):
                    // if ca == cb: contributes 2 * w * va * vb (here visited once per pair)
                    // if ca != cb: contributes w * (va_i * vb_j + vb_i * va_j)
                    let contrib = if ca == cb { 2. * w * va * vb } else { w * va * vb };
                    *obj_hess_raw.entry(key).or_insert(0.) += contrib;
                    coord_map.entry(key).or_insert(0);
                }
            }
        }

        for equation in &self.equations {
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
                        .any(|(&i, &a)| i >= n || !a.is_finite())
                {
                    return Err(Error::Model("invalid constitutive affine input".into()));
                }
            }
            for term in &equation.terms {
                if !term.weight.is_finite() {
                    return Err(Error::Model("invalid constitutive weight".into()));
                }
                if !term.function.has_hessian() {
                    continue;
                }
                let mask = term.function.hessian_mask();
                let mut vars: Vec<usize> = term
                    .inputs
                    .iter()
                    .flat_map(|v| v.coefficients.keys().copied())
                    .collect();
                vars.sort_unstable();
                vars.dedup();
                for (j, &a) in vars.iter().enumerate() {
                    let ja = term
                        .inputs
                        .each_ref()
                        .map(|v| v.coefficients.get(&a).copied().unwrap_or(0.));
                    for &b in &vars[..=j] {
                        let jb = term
                            .inputs
                            .each_ref()
                            .map(|v| v.coefficients.get(&b).copied().unwrap_or(0.));
                        if hessian_weights_nonzero(&mask, &ja, &jb) {
                            coord_map.entry((a as i32, b as i32)).or_insert(0);
                        }
                    }
                }
            }
        }
        deadline.check()?;

        let mut hessian_coordinates: Vec<(i32, i32)> = coord_map.keys().copied().collect();
        hessian_coordinates.sort_unstable();
        for (idx, &coord) in hessian_coordinates.iter().enumerate() {
            coord_map.insert(coord, idx);
        }

        let mut obj_hessian: Vec<(usize, f64)> = obj_hess_raw
            .into_iter()
            .filter(|&(_, v)| v != 0.)
            .map(|(coord, v)| (coord_map[&coord], v))
            .collect();
        obj_hessian.sort_unstable_by_key(|&(pos, _)| pos);

        // Compile nonlinear equations into contiguous scatter tables.
        let mut compiled = Vec::with_capacity(self.equations.len());
        let mut jacobian_size = lin_nnz;
        for equation in self.equations {
            let mut cols: Vec<usize> = std::iter::once(&equation.linear)
                .chain(equation.terms.iter().flat_map(|t| t.inputs.iter()))
                .flat_map(|v| v.coefficients.keys().copied())
                .collect();
            cols.sort_unstable();
            cols.dedup();
            let col_pos = |col: usize| cols.binary_search(&col).unwrap();

            let mut terms = Vec::with_capacity(equation.terms.len());
            for term in equation.terms {
                let mut hessian = Vec::new();
                if term.function.has_hessian() {
                    let mask = term.function.hessian_mask();
                    let mut vars: Vec<usize> = term
                        .inputs
                        .iter()
                        .flat_map(|v| v.coefficients.keys().copied())
                        .collect();
                    vars.sort_unstable();
                    vars.dedup();
                    for (j, &a) in vars.iter().enumerate() {
                        let ja = term
                            .inputs
                            .each_ref()
                            .map(|v| v.coefficients.get(&a).copied().unwrap_or(0.));
                        for &b in &vars[..=j] {
                            let jb = term
                                .inputs
                                .each_ref()
                                .map(|v| v.coefficients.get(&b).copied().unwrap_or(0.));
                            let mut weights = [0.; 6];
                            let mut k = 0;
                            let mut any = false;
                            for u in 0..3 {
                                for v in 0..=u {
                                    if mask[k] {
                                        let w = term.weight
                                            * if u == v {
                                                ja[u] * jb[u]
                                            } else {
                                                ja[u] * jb[v] + ja[v] * jb[u]
                                            };
                                        if w != 0. {
                                            weights[k] = w;
                                            any = true;
                                        }
                                    }
                                    k += 1;
                                }
                            }
                            if any {
                                hessian.push((coord_map[&(a as i32, b as i32)], weights));
                            }
                        }
                    }
                }
                let jacobian = term.inputs.each_ref().map(|v| {
                    v.coefficients
                        .iter()
                        .map(|(&i, &a)| (col_pos(i), term.weight * a))
                        .collect()
                });
                terms.push(PreparedTerm {
                    function: term.function,
                    inputs: term.inputs.map(LinearFunction::from),
                    weight: term.weight,
                    jacobian,
                    hessian,
                });
            }
            jacobian_size += cols.len();
            compiled.push(PreparedEquation {
                linear_jacobian: equation
                    .linear
                    .coefficients
                    .iter()
                    .map(|(&i, &a)| (col_pos(i), a))
                    .collect(),
                linear: equation.linear.into(),
                bounds: equation.bounds,
                jacobian_columns: cols,
                terms,
            });
        }

        Ok(Nlp {
            n,
            x_l: self.x_l,
            x_u: self.x_u,
            x0,
            m_lin,
            lin_row_ptr,
            lin_col_idx,
            lin_vals,
            lin_g_l,
            lin_g_u,
            obj_const: self.obj_const,
            obj_linear: obj_linear.terms,
            obj_quad,
            obj_hessian,
            equations: compiled,
            jacobian_size,
            hessian_coordinates,
            reduction_hints: None,
        })
    }
}

#[inline]
fn hessian_weights_nonzero(mask: &[bool; 6], ja: &[f64; 3], jb: &[f64; 3]) -> bool {
    let mut k = 0;
    for u in 0..3 {
        for v in 0..=u {
            if mask[k] {
                let w = if u == v {
                    ja[u] * jb[u]
                } else {
                    ja[u] * jb[v] + ja[v] * jb[u]
                };
                if w != 0. {
                    return true;
                }
            }
            k += 1;
        }
    }
    false
}

pub(crate) struct Nlp {
    n: usize,
    x_l: Vec<f64>,
    x_u: Vec<f64>,
    x0: Vec<f64>,
    m_lin: usize,
    lin_row_ptr: Vec<usize>,
    lin_col_idx: Vec<usize>,
    lin_vals: Vec<f64>,
    lin_g_l: Vec<f64>,
    lin_g_u: Vec<f64>,
    obj_const: f64,
    obj_linear: Vec<(usize, f64)>,
    obj_quad: Vec<(f64, LinearFunction, LinearFunction)>,
    obj_hessian: Vec<(usize, f64)>,
    equations: Vec<PreparedEquation>,
    jacobian_size: usize,
    hessian_coordinates: Vec<(i32, i32)>,
    reduction_hints: Option<ReductionHints>,
}

impl Nlp {
    pub(crate) fn set_reduction_hints(&mut self, hints: ReductionHints) {
        self.reduction_hints = Some(hints);
    }

    pub(crate) fn take_reduction_hints(&mut self) -> Option<ReductionHints> {
        self.reduction_hints.take()
    }
}

impl NlpEvaluator for Nlp {
    fn dimensions(&self) -> NlpDimensions {
        NlpDimensions {
            n: self.n,
            m: self.m_lin + self.equations.len(),
            nnz_jac: self.jacobian_size,
            nnz_hess: self.hessian_coordinates.len(),
        }
    }

    fn bounds(&self, x_l: &mut [f64], x_u: &mut [f64], g_l: &mut [f64], g_u: &mut [f64]) {
        x_l.copy_from_slice(&self.x_l);
        x_u.copy_from_slice(&self.x_u);
        g_l[..self.m_lin].copy_from_slice(&self.lin_g_l);
        g_u[..self.m_lin].copy_from_slice(&self.lin_g_u);
        for (k, e) in self.equations.iter().enumerate() {
            g_l[self.m_lin + k] = e.bounds.min;
            g_u[self.m_lin + k] = e.bounds.max;
        }
    }

    fn starting_point(&self, x0: &mut [f64]) {
        x0.copy_from_slice(&self.x0);
    }

    fn jac_structure(&self, rows: &mut [i32], cols: &mut [i32]) {
        let mut nz = 0;
        for r in 0..self.m_lin {
            let row_i32 = r as i32;
            for idx in self.lin_row_ptr[r]..self.lin_row_ptr[r + 1] {
                rows[nz] = row_i32;
                cols[nz] = self.lin_col_idx[idx] as i32;
                nz += 1;
            }
        }
        for (k, e) in self.equations.iter().enumerate() {
            let row_i32 = (self.m_lin + k) as i32;
            for &col in &e.jacobian_columns {
                rows[nz] = row_i32;
                cols[nz] = col as i32;
                nz += 1;
            }
        }
    }

    fn hess_structure(&self, rows: &mut [i32], cols: &mut [i32]) {
        for (k, &(r, c)) in self.hessian_coordinates.iter().enumerate() {
            rows[k] = r;
            cols[k] = c;
        }
    }

    fn eval_f(&mut self, x: &[f64]) -> Option<f64> {
        let mut value = self.obj_const;
        for &(i, a) in &self.obj_linear {
            value += a * x[i];
        }
        for &(w, ref a, ref b) in &self.obj_quad {
            value += w * a.value(x) * b.value(x);
        }
        value.is_finite().then_some(value)
    }

    fn eval_grad_f(&mut self, x: &[f64], grad: &mut [f64]) -> bool {
        grad.fill(0.);
        for &(i, a) in &self.obj_linear {
            grad[i] += a;
        }
        for &(w, ref a, ref b) in &self.obj_quad {
            let va = a.value(x);
            let vb = b.value(x);
            let wa = w * vb;
            let wb = w * va;
            for &(i, c) in &a.coefficients {
                grad[i] += wa * c;
            }
            for &(i, c) in &b.coefficients {
                grad[i] += wb * c;
            }
        }
        grad.iter().all(|v| v.is_finite())
    }

    fn eval_g(&mut self, x: &[f64], g: &mut [f64]) -> bool {
        for r in 0..self.m_lin {
            let mut sum = 0.;
            for idx in self.lin_row_ptr[r]..self.lin_row_ptr[r + 1] {
                sum += self.lin_vals[idx] * x[self.lin_col_idx[idx]];
            }
            g[r] = sum;
        }
        for (k, e) in self.equations.iter().enumerate() {
            let mut sum = e.linear.value(x);
            for t in &e.terms {
                sum += t.weight * t.function.value(t.inputs.each_ref().map(|v| v.value(x)));
            }
            g[self.m_lin + k] = sum;
        }
        g.iter().all(|v| v.is_finite())
    }

    fn eval_jac_g(&mut self, x: &[f64], values: &mut [f64]) -> bool {
        let mut nz = self.lin_vals.len();
        values[..nz].copy_from_slice(&self.lin_vals);
        for e in &self.equations {
            let out = &mut values[nz..nz + e.jacobian_columns.len()];
            out.fill(0.);
            for &(i, a) in &e.linear_jacobian {
                out[i] += a;
            }
            for t in &e.terms {
                let g = t.function.gradient(t.inputs.each_ref().map(|v| v.value(x)));
                for (input, &derivative) in t.jacobian.iter().zip(&g) {
                    if derivative == 0. {
                        continue;
                    }
                    for &(i, a) in input {
                        out[i] += a * derivative;
                    }
                }
            }
            nz += out.len();
        }
        values.iter().all(|v| v.is_finite())
    }

    fn eval_h(&mut self, x: &[f64], obj_factor: f64, lambda: &[f64], values: &mut [f64]) -> bool {
        values.fill(0.);
        if obj_factor != 0. {
            for &(pos, v) in &self.obj_hessian {
                values[pos] += obj_factor * v;
            }
        }
        for (k, e) in self.equations.iter().enumerate() {
            let multiplier = lambda[self.m_lin + k];
            if multiplier == 0. {
                continue;
            }
            for t in &e.terms {
                if t.hessian.is_empty() {
                    continue;
                }
                let h = t
                    .function
                    .data(t.inputs.each_ref().map(|v| v.value(x)))
                    .hessian;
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
        values.iter().all(|v| v.is_finite())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lagrangian_gradient(
        problem: &mut dyn NlpEvaluator,
        x: &[f64],
        factor: f64,
        lambda: &[f64],
    ) -> Vec<f64> {
        let dim = problem.dimensions();
        let mut gradient = vec![0.; x.len()];
        assert!(problem.eval_grad_f(x, &mut gradient));
        for g in &mut gradient {
            *g *= factor;
        }
        let mut rows = vec![0; dim.nnz_jac];
        let mut cols = vec![0; dim.nnz_jac];
        let mut values = vec![0.; dim.nnz_jac];
        problem.jac_structure(&mut rows, &mut cols);
        assert!(problem.eval_jac_g(x, &mut values));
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
        let controls = crate::optimization::commitment::DiscreteControls {
            unit_on: vec![vec![true; case.prices.len()]; case.system.units.len()],
            gate_position: vec![vec![0; case.prices.len()]; case.system.tunnels.len()],
            river_on: vec![],
        };
        let mut problem = crate::optimization::dispatch::build_dispatch(
            &prepared,
            &controls,
            None,
            &prepared.operating_points,
            crate::optimization::dispatch::DispatchObjective::Revenue,
            crate::deadline::Deadline::default(),
        )
        .unwrap()
        .problem;
        let dim = problem.dimensions();
        let (n, m) = (dim.n, dim.m);
        let (mut lo, mut hi, mut gl, mut gu) = (vec![0.; n], vec![0.; n], vec![0.; m], vec![0.; m]);
        problem.bounds(&mut lo, &mut hi, &mut gl, &mut gu);
        let mut x = vec![0.; n];
        problem.starting_point(&mut x);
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
        let mut hr = vec![0; dim.nnz_hess];
        let mut hc = vec![0; dim.nnz_hess];
        let mut h = vec![0.; dim.nnz_hess];
        problem.hess_structure(&mut hr, &mut hc);
        assert!(problem.eval_h(&x, 0.7, &lambda, &mut h));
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

    fn base_three_var_builder() -> (NlpBuilder, usize, usize, usize) {
        let mut b = NlpBuilder::new();
        let a = b.add_var(0., 4.);
        let bv = b.add_var(0., 4.);
        let c = b.add_var(0., 30.);
        b.set_initial(a, 0.2).unwrap();
        b.set_initial(bv, 2.4).unwrap();
        b.set_initial(c, 14.0).unwrap();
        // a^2 + a*b <= 5
        b.add_equation(Equation {
            linear: LinearForm::default(),
            terms: vec![
                Term {
                    function: PhysicalFunction::Square,
                    inputs: [
                        LinearForm::variable(a, 1.),
                        Default::default(),
                        Default::default(),
                    ],
                    weight: 1.,
                },
                Term {
                    function: PhysicalFunction::Product,
                    inputs: [
                        LinearForm::variable(a, 1.),
                        LinearForm::variable(bv, 1.),
                        Default::default(),
                    ],
                    weight: 1.,
                },
            ],
            bounds: Bounds::new(f64::NEG_INFINITY, 5.),
        });
        // Min a^2 + b*c + c^2
        b.add_quadratic_objective_term(1., Affine::var(a, 1.), Affine::var(a, 1.));
        b.add_quadratic_objective_term(1., Affine::var(bv, 1.), Affine::var(c, 1.));
        b.add_quadratic_objective_term(1., Affine::var(c, 1.), Affine::var(c, 1.));
        (b, a, bv, c)
    }

    #[test]
    fn affine_paths_and_algebraic_terms_share_correct_sparse_second_derivatives() {
        let (mut builder, ai, bi, head) = base_three_var_builder();
        let law = StorageHeadEquation {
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
            head,
            head_scale: 1.,
        };
        builder.add_equation(law.into());
        let mut problem = builder.build(Deadline::default()).unwrap();
        check_derivatives(
            &mut problem,
            &[[0.2, 2.4, 14.], [2.6, 0.4, 14.], [1.2, 2.5, 14.]],
            &[0.6, 1.3],
        );
    }

    #[test]
    fn turbine_rows_preserve_sparse_second_derivatives_with_coupled_inputs() {
        let (mut builder, ai, bi, power) = base_three_var_builder();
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
            coefficients: BTreeMap::from([(ai, 3.), (bi, 1.)]),
        };
        let head = LinearForm {
            constant: 80.,
            coefficients: BTreeMap::from([(ai, 10.), (bi, 3.)]),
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
        builder.extend_equations(Equation::production(
            Arc::new(unit),
            flow,
            head,
            LinearForm::variable(power, 10.),
            20.,
            10.,
            crate::hydraulics::head_limits::MachineDomain {
                head_span_required: [true; 4],
                flow_envelope_required: [true; 2],
                efficiency_bounds: Bounds::new(0., 1.),
            },
        ));
        let mut problem = builder.build(Deadline::default()).unwrap();
        check_derivatives(
            &mut problem,
            &[[0.2, 2.4, 14.], [2.6, 0.4, 14.], [1.2, 2.5, 14.]],
            &[0.6, 1.3, -0.2, 0.4, -0.7],
        );
    }

    #[test]
    fn river_law_jacobians_and_lagrangian_hessians_include_shared_inputs() {
        let (mut builder, ai, bi, z) = base_three_var_builder();
        let flow = LinearForm {
            constant: 2.,
            coefficients: BTreeMap::from([(ai, 3.), (bi, 1.)]),
        };
        let reference = LinearForm {
            constant: 80.,
            coefficients: BTreeMap::from([(ai, 10.), (bi, 3.)]),
        };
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
        for function in functions {
            builder.add_equation(Equation {
                linear: LinearForm::variable(z, -2.),
                terms: vec![Term {
                    function,
                    inputs: [flow.clone(), reference.clone(), Default::default()],
                    weight: 0.3,
                }],
                bounds: Bounds::new(0., 0.),
            });
        }
        let mut problem = builder.build(Deadline::default()).unwrap();
        check_derivatives(
            &mut problem,
            &[[0.2, 2.4, 14.], [2.6, 0.4, 14.], [1.2, 2.5, 14.]],
            &[0.6, 1.3, -0.2, 0.4],
        );
    }

    fn check_derivatives(problem: &mut dyn NlpEvaluator, points: &[[f64; 3]], lambda: &[f64]) {
        let dim = problem.dimensions();
        let mut hr = vec![0; dim.nnz_hess];
        let mut hc = vec![0; dim.nnz_hess];
        problem.hess_structure(&mut hr, &mut hc);
        for &point in points {
            let mut values = vec![0.; dim.nnz_hess];
            assert!(problem.eval_h(&point, 0.7, lambda, &mut values));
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
                let mut gp = vec![0.; dim.m];
                let mut gn = vec![0.; dim.m];
                assert!(problem.eval_g(&plus, &mut gp));
                assert!(problem.eval_g(&minus, &mut gn));
                let mut jr = vec![0; dim.nnz_jac];
                let mut jc = vec![0; dim.nnz_jac];
                let mut jv = vec![0.; dim.nnz_jac];
                problem.jac_structure(&mut jr, &mut jc);
                assert!(problem.eval_jac_g(&point, &mut jv));
                for row in 0..dim.m {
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
