//! Validated solver-independent engineering algebra and evaluation identity.
use std::collections::{BTreeMap, BTreeSet};
use std::sync::{
    Arc,
    atomic::{AtomicU64, Ordering},
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FailureKind {
    InvalidInput,
    Numerical,
    Unsupported,
    MissingQuantity,
    MissingMode,
    IncompatibleEvidence,
    NonFinite,
    DerivativeUnavailable,
}
#[derive(Clone, Debug, PartialEq)]
pub struct Failure {
    pub(crate) kind: FailureKind,
    pub(crate) source: String,
    pub(crate) message: String,
    pub(crate) evidence: Vec<String>,
}
impl Failure {
    pub fn kind(&self) -> FailureKind {
        self.kind
    }
    pub fn source(&self) -> &str {
        &self.source
    }
    pub fn message(&self) -> &str {
        &self.message
    }
    pub fn evidence(&self) -> &[String] {
        &self.evidence
    }
    pub fn with_evidence(mut self, detail: impl Into<String>) -> Self {
        self.evidence.push(detail.into());
        self
    }

    pub fn new(kind: FailureKind, source: &str, message: impl Into<String>) -> Self {
        Self {
            kind,
            source: source.into(),
            message: message.into(),
            evidence: vec![],
        }
    }
}
impl std::fmt::Display for Failure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:?} in {}: {}", self.kind, self.source, self.message)
    }
}
impl std::error::Error for Failure {}
fn invalid(message: &str) -> Failure {
    Failure::new(FailureKind::InvalidInput, "design", message)
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Issue {
    NotRequested,
    Unavailable { source: String, reason: String },
}
#[derive(Clone, Debug, PartialEq)]
pub enum Partial {
    NotRequested,
    Zero,
    Known(f64),
    Unavailable(Vec<Issue>),
}
impl Partial {
    /// Check a supplied component without substituting values for missing rates.
    pub fn validate(&self) -> Result<(), Failure> {
        if !self.finite() {
            return Err(Failure::new(
                FailureKind::NonFinite,
                "derivative",
                "nonfinite component",
            ));
        }
        if let Self::Unavailable(causes) = self {
            if causes.is_empty() || causes.iter().any(|c| matches!(c, Issue::Unavailable {source,reason} if source.trim().is_empty() || reason.trim().is_empty())) {
                return Err(invalid("unavailable derivative needs a source and cause"));
            }
        }
        Ok(())
    }

    pub fn unavailable(source: &str, reason: &str) -> Self {
        Self::Unavailable(vec![Issue::Unavailable {
            source: source.into(),
            reason: reason.into(),
        }])
    }
    fn not_requested() -> Self {
        Self::NotRequested
    }
    pub fn number(&self) -> Option<f64> {
        match self {
            Self::Zero => Some(0.),
            Self::Known(x) => Some(*x),
            Self::Unavailable(_) | Self::NotRequested => None,
        }
    }
    pub(crate) fn add(&self, other: &Self) -> Self {
        match (self, other) {
            (Self::Zero, x) | (x, Self::Zero) => x.clone(),
            (Self::Known(a), Self::Known(b)) => Self::Known(a + b),
            (Self::NotRequested, Self::Unavailable(a))
            | (Self::Unavailable(a), Self::NotRequested) => {
                let mut causes = a.clone();
                if !causes.contains(&Issue::NotRequested) {
                    causes.push(Issue::NotRequested);
                }
                causes.sort();
                Self::Unavailable(causes)
            }
            (Self::NotRequested, _) | (_, Self::NotRequested) => Self::NotRequested,
            (Self::Unavailable(a), Self::Unavailable(b)) => {
                let mut causes = a.clone();
                for cause in b {
                    if !causes.contains(cause) {
                        causes.push(cause.clone());
                    }
                }
                causes.sort();
                Self::Unavailable(causes)
            }
            (Self::Unavailable(a), _) | (_, Self::Unavailable(a)) => Self::Unavailable(a.clone()),
        }
    }
    pub(crate) fn mul(&self, other: &Self) -> Self {
        match (self, other) {
            (Self::Zero, _) | (_, Self::Zero) => Self::Zero,
            (Self::Known(a), Self::Known(b)) => Self::Known(a * b),
            (Self::NotRequested, Self::Unavailable(_))
            | (Self::Unavailable(_), Self::NotRequested) => self.add(other),
            (Self::NotRequested, _) | (_, Self::NotRequested) => Self::NotRequested,
            (Self::Unavailable(_), Self::Unavailable(_)) => self.add(other),
            (Self::Unavailable(a), _) | (_, Self::Unavailable(a)) => Self::Unavailable(a.clone()),
        }
    }
    fn scale(&self, scale: f64) -> Self {
        self.mul(&Self::Known(scale))
    }
    fn finite(&self) -> bool {
        match self {
            Self::Known(x) => x.is_finite(),
            _ => true,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Order {
    Value,
    First,
    Second,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Space {
    Physical,
    Independent,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
/// Exponents of length, time and mass, in that order. Canonical units: m, s, kg.
pub struct Dimension([i8; 3]);
impl Dimension {
    pub const fn new(exponents: [i8; 3]) -> Self {
        Self(exponents)
    }
    pub fn exponents(self) -> [i8; 3] {
        self.0
    }
    pub const ONE: Self = Self([0, 0, 0]);
    pub const LENGTH: Self = Self([1, 0, 0]);
    fn product(self, other: Self) -> Result<Self, Failure> {
        let mut out = [0; 3];
        for (i, item) in out.iter_mut().enumerate() {
            *item = self.0[i]
                .checked_add(other.0[i])
                .ok_or_else(|| invalid("dimension exponent overflow"))?;
        }
        Ok(Self(out))
    }
}
/// Design metadata selects shared physical units; conversion authority is lamina-units.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VariableUnit {
    Dimensionless,
    Length(lamina_units::LengthUnit),
}
impl VariableUnit {
    pub fn dimension(self) -> Dimension {
        match self {
            Self::Dimensionless => Dimension::ONE,
            Self::Length(_) => Dimension::LENGTH,
        }
    }
    pub fn to_canonical(self) -> f64 {
        match self {
            Self::Dimensionless => 1.,
            Self::Length(unit) => {
                unit.scale_to_centimetres::<f64>()
                    / lamina_units::LengthUnit::Metre.scale_to_centimetres::<f64>()
            }
        }
    }
    pub fn symbol(self) -> &'static str {
        use lamina_units::UnitLabel;
        match self {
            Self::Dimensionless => "1",
            Self::Length(unit) => unit.symbol(),
        }
    }
}
/// Providers define their own semantic quantity keys; labels are independent.
pub trait QuantityKey: Ord + Clone + std::fmt::Debug {}
impl<K: Ord + Clone + std::fmt::Debug> QuantityKey for K {}
/// Opaque process-local evaluation identity; not a serialisation/content hash.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EvaluationId(u64);
/// Identity of one immutable evaluated input snapshot.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BasePointId(u64);
/// Bound normalised inputs and copied variable metadata. Solver evidence remains adapter-owned.
#[derive(Clone, Debug, PartialEq)]
pub struct EvaluationContext {
    data: Arc<EvaluationData>,
}
#[derive(Clone, Debug, PartialEq)]
struct EvaluationData {
    id: EvaluationId,
    base: BasePointId,
    variables: Variables,
    inputs: Vec<f64>,
    provenance: Vec<String>,
}
impl EvaluationContext {
    pub fn new(
        variables: &Variables,
        inputs: &[f64],
        provenance: Vec<String>,
    ) -> Result<Self, Failure> {
        if inputs.len() != variables.ordered.len() || inputs.iter().any(|v| !v.is_finite()) {
            return Err(invalid("invalid context input vector"));
        }
        static NEXT: AtomicU64 = AtomicU64::new(1);
        let id = NEXT
            .fetch_update(Ordering::Relaxed, Ordering::Relaxed, |n| n.checked_add(1))
            .map_err(|_| invalid("evaluation identity exhausted"))?;
        Ok(Self {
            data: Arc::new(EvaluationData {
                id: EvaluationId(id),
                base: BasePointId(id),
                variables: variables.clone(),
                inputs: inputs.to_vec(),
                provenance,
            }),
        })
    }
    pub fn id(&self) -> EvaluationId {
        self.data.id
    }
    pub fn base_point(&self) -> BasePointId {
        self.data.base
    }
    pub fn variables(&self) -> &Variables {
        &self.data.variables
    }
    pub fn inputs(&self) -> &[f64] {
        &self.data.inputs
    }
    pub fn provenance(&self) -> &[String] {
        &self.data.provenance
    }
    pub fn require_same(&self, other: &Self) -> Result<(), Failure> {
        if self.data.id != other.data.id || self.data.base != other.data.base {
            return Err(Failure::new(
                FailureKind::IncompatibleEvidence,
                "context",
                "different evaluation/base point",
            ));
        }
        Ok(())
    }
    pub fn require_inputs(&self, variables: &Variables, inputs: &[f64]) -> Result<(), Failure> {
        if variables != &self.data.variables
            || inputs.len() != self.data.inputs.len()
            || inputs
                .iter()
                .zip(&self.data.inputs)
                .any(|(a, b)| a.to_bits() != b.to_bits())
        {
            return Err(Failure::new(
                FailureKind::IncompatibleEvidence,
                "context",
                "input snapshot or variable metadata changed",
            ));
        }
        Ok(())
    }
    pub fn evidence(&self, source: &str) -> Evidence {
        Evidence {
            context: Arc::new(self.clone()),
            sources: vec![source.into()],
            details: vec![],
        }
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct Evidence {
    context: Arc<EvaluationContext>,
    pub(crate) sources: Vec<String>,
    pub(crate) details: Vec<String>,
}
impl Evidence {
    pub fn context(&self) -> &EvaluationContext {
        &self.context
    }
    pub fn sources(&self) -> &[String] {
        &self.sources
    }
    pub fn details(&self) -> &[String] {
        &self.details
    }
    pub fn with_detail(mut self, detail: impl Into<String>) -> Self {
        self.details.push(detail.into());
        self
    }
    fn merge(&self, other: &Self) -> Result<Self, Failure> {
        self.context.require_same(&other.context)?;
        let mut out = self.clone();
        for source in &other.sources {
            if !out.sources.contains(source) {
                out.sources.push(source.clone());
            }
        }
        for detail in &other.details {
            if !out.details.contains(detail) {
                out.details.push(detail.clone());
            }
        }
        Ok(out)
    }
}
/// Reusable output/order descriptor. Identity is assigned only when bound to inputs.
#[derive(Clone, Debug)]
pub struct Request<K: QuantityKey = ()> {
    pub(crate) quantities: BTreeSet<K>,
    pub(crate) order: Order,
}
impl<K: QuantityKey> Request<K> {
    pub fn new(names: &[K], order: Order) -> Self {
        Self {
            quantities: names.iter().cloned().collect(),
            order,
        }
    }
    pub fn quantities(&self) -> &BTreeSet<K> {
        &self.quantities
    }
    pub fn order(&self) -> Order {
        self.order
    }
    pub fn bind(&self, context: &EvaluationContext) -> BoundRequest<K> {
        BoundRequest {
            request: self.clone(),
            context: context.clone(),
        }
    }
}
/// Provider/map request stamped from the fresh input context, never a request counter.
#[derive(Clone, Debug)]
pub struct BoundRequest<K: QuantityKey = ()> {
    request: Request<K>,
    context: EvaluationContext,
}
impl<K: QuantityKey> BoundRequest<K> {
    pub fn quantities(&self) -> &BTreeSet<K> {
        self.request.quantities()
    }
    pub fn order(&self) -> Order {
        self.request.order()
    }
    pub fn context(&self) -> &EvaluationContext {
        &self.context
    }
    pub fn evidence(&self, source: &str) -> Evidence {
        self.context.evidence(source)
    }
}
#[derive(Clone, Debug)]
pub struct Quantity {
    pub(crate) value: f64,
    pub(crate) dimension: Dimension,
    pub(crate) space: Space,
    pub(crate) gradient: Vec<Partial>,
    pub(crate) hessian: Vec<Vec<Partial>>,
    pub(crate) evidence: Evidence,
}
impl Quantity {
    pub fn value(&self) -> f64 {
        self.value
    }
    pub fn dimension(&self) -> Dimension {
        self.dimension
    }
    pub fn space(&self) -> Space {
        self.space
    }
    pub fn gradient(&self) -> &[Partial] {
        &self.gradient
    }
    /// Empty when second order was not requested; no square lower-order allocation.
    pub fn hessian(&self) -> &[Vec<Partial>] {
        &self.hessian
    }
    pub fn evidence(&self) -> &Evidence {
        &self.evidence
    }
    pub fn with_gradient(mut self, gradient: Vec<Partial>) -> Result<Self, Failure> {
        if gradient.len() != self.gradient.len() {
            return Err(invalid("gradient dimension"));
        }
        self.gradient = gradient;
        self.validate()?;
        Ok(self)
    }
    pub fn with_hessian(mut self, hessian: Vec<Vec<Partial>>) -> Result<Self, Failure> {
        self.hessian = hessian;
        self.validate()?;
        Ok(self)
    }
    pub fn hessian_entry(&self, i: usize, j: usize) -> Result<Partial, Failure> {
        if i >= self.gradient.len() || j >= self.gradient.len() {
            return Err(invalid("Hessian index"));
        }
        Ok(self.second(i, j))
    }
    fn second(&self, i: usize, j: usize) -> Partial {
        self.hessian
            .get(i)
            .and_then(|r| r.get(j))
            .cloned()
            .unwrap_or(Partial::NotRequested)
    }

    pub fn new(
        value: f64,
        dimension: Dimension,
        space: Space,
        gradient: Vec<Partial>,
        hessian: Vec<Vec<Partial>>,
        evidence: Evidence,
    ) -> Result<Self, Failure> {
        let out = Self {
            value,
            dimension,
            space,
            gradient,
            hessian,
            evidence,
        };
        out.validate()?;
        Ok(out)
    }
    pub fn validate(&self) -> Result<(), Failure> {
        let n = self.gradient.len();
        if !self.hessian.is_empty()
            && (self.hessian.len() != n || self.hessian.iter().any(|r| r.len() != n))
        {
            return Err(invalid("derivative dimensions differ"));
        }
        if !self.value.is_finite()
            || self
                .gradient
                .iter()
                .chain(self.hessian.iter().flatten())
                .any(|p| !p.finite())
        {
            return Err(Failure::new(
                FailureKind::NonFinite,
                "quantity",
                "nonfinite value or derivative",
            ));
        }
        for partial in self.gradient.iter().chain(self.hessian.iter().flatten()) {
            partial.validate()?;
        }
        for i in 0..self.hessian.len() {
            for j in 0..n {
                let a = &self.hessian[i][j];
                let b = &self.hessian[j][i];
                match (a.number(), b.number()) {
                    (Some(x), Some(y)) if (x - y).abs() > 1e-12 * (1. + x.abs() + y.abs()) => {
                        return Err(invalid("asymmetric Hessian"));
                    }
                    (None, None) if a != b => {
                        return Err(invalid("asymmetric Hessian availability"));
                    }
                    (Some(_), None) | (None, Some(_)) => {
                        return Err(invalid("asymmetric Hessian availability"));
                    }
                    _ => {}
                }
            }
        }
        Ok(())
    }
    pub fn constant(
        value: f64,
        dimension: Dimension,
        space: Space,
        n: usize,
        order: Order,
        evidence: Evidence,
    ) -> Result<Self, Failure> {
        let g = if order >= Order::First {
            Partial::Zero
        } else {
            Partial::not_requested()
        };
        let h = if order == Order::Second {
            Partial::Zero
        } else {
            Partial::not_requested()
        };
        Self::new(
            value,
            dimension,
            space,
            vec![g; n],
            if order == Order::Second {
                vec![vec![h; n]; n]
            } else {
                vec![]
            },
            evidence,
        )
    }
    fn compatible(&self, other: &Self) -> Result<Evidence, Failure> {
        self.validate()?;
        other.validate()?;
        if self.space != other.space || self.gradient.len() != other.gradient.len() {
            return Err(invalid("derivative coordinate spaces differ"));
        }
        self.evidence.merge(&other.evidence)
    }
    pub fn add(&self, other: &Self) -> Result<Self, Failure> {
        let e = self.compatible(other)?;
        if self.dimension != other.dimension {
            return Err(invalid("cannot add different dimensions"));
        }
        let g = self
            .gradient
            .iter()
            .zip(&other.gradient)
            .map(|(a, b)| a.add(b))
            .collect();
        let rows = if self.hessian.is_empty() && other.hessian.is_empty() {
            0
        } else {
            self.gradient.len()
        };
        let h = (0..rows)
            .map(|i| {
                (0..self.gradient.len())
                    .map(|j| self.second(i, j).add(&other.second(i, j)))
                    .collect()
            })
            .collect();
        Self::new(
            self.value + other.value,
            self.dimension,
            self.space,
            g,
            h,
            e,
        )
    }
    pub fn mul(&self, other: &Self) -> Result<Self, Failure> {
        let e = self.compatible(other)?;
        let n = self.gradient.len();
        let g = (0..n)
            .map(|i| {
                self.gradient[i]
                    .scale(other.value)
                    .add(&other.gradient[i].scale(self.value))
            })
            .collect();
        let rows = if self.hessian.is_empty() && other.hessian.is_empty() {
            0
        } else {
            n
        };
        let h = (0..rows)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        self.second(i, j)
                            .scale(other.value)
                            .add(&other.second(i, j).scale(self.value))
                            .add(&self.gradient[i].mul(&other.gradient[j]))
                            .add(&other.gradient[i].mul(&self.gradient[j]))
                    })
                    .collect()
            })
            .collect();
        Self::new(
            self.value * other.value,
            self.dimension.product(other.dimension)?,
            self.space,
            g,
            h,
            e,
        )
    }
    pub fn scale(&self, scale: f64) -> Result<Self, Failure> {
        Self::new(
            self.value * scale,
            self.dimension,
            self.space,
            self.gradient.iter().map(|p| p.scale(scale)).collect(),
            self.hessian
                .iter()
                .map(|r| r.iter().map(|p| p.scale(scale)).collect())
                .collect(),
            self.evidence.clone(),
        )
    }
    pub fn square(&self) -> Result<Self, Failure> {
        self.mul(self)
    }
    pub fn shift(&self, offset: f64, order: Order) -> Result<Self, Failure> {
        self.add(&Self::constant(
            offset,
            self.dimension,
            self.space,
            self.gradient.len(),
            order,
            self.evidence.clone(),
        )?)
    }
    /// An extensible nonlinear scalar map, supplied with its declared derivatives.
    pub fn unary(
        &self,
        value: f64,
        first: Partial,
        second: Partial,
        dimension: Dimension,
    ) -> Result<Self, Failure> {
        let n = self.gradient.len();
        let g = self.gradient.iter().map(|x| first.mul(x)).collect();
        let rows = if self.hessian.is_empty() { 0 } else { n };
        let h = (0..rows)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        first
                            .mul(&self.second(i, j))
                            .add(&second.mul(&self.gradient[i]).mul(&self.gradient[j]))
                    })
                    .collect()
            })
            .collect();
        Self::new(value, dimension, self.space, g, h, self.evidence.clone())
    }
    pub fn gradient_values(&self) -> Result<Vec<f64>, Failure> {
        self.gradient
            .iter()
            .map(|p| {
                p.number().ok_or_else(|| {
                    Failure::new(
                        FailureKind::DerivativeUnavailable,
                        "optimizer export",
                        format!("{p:?}"),
                    )
                })
            })
            .collect()
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct Variable {
    pub name: String,
    pub unit: VariableUnit,
    pub offset: f64,
    pub scale: f64,
    pub bounds: [Option<f64>; 2],
}
#[derive(Clone, Debug, PartialEq)]
pub struct Variables {
    ordered: Vec<Variable>,
}
#[derive(Clone, Debug)]
pub struct VariableValue {
    pub(crate) name: String,
    pub(crate) declared: f64,
    pub(crate) canonical: f64,
    pub(crate) in_bounds: bool,
}
impl VariableValue {
    pub fn name(&self) -> &str {
        &self.name
    }
    pub fn declared(&self) -> f64 {
        self.declared
    }
    pub fn canonical(&self) -> f64 {
        self.canonical
    }
    pub fn in_bounds(&self) -> bool {
        self.in_bounds
    }
}
impl Variables {
    pub fn new(ordered: Vec<Variable>) -> Result<Self, Failure> {
        if ordered.is_empty() {
            return Err(invalid("at least one variable is required"));
        }
        let mut names = BTreeSet::new();
        for v in &ordered {
            if v.name.trim().is_empty()
                || !names.insert(v.name.clone())
                || !v.offset.is_finite()
                || !v.scale.is_finite()
                || v.scale <= 0.
                || v.bounds.iter().flatten().any(|b| !b.is_finite())
                || matches!(v.bounds,[Some(a),Some(b)] if a>b)
                || !v.unit.to_canonical().is_finite()
                || v.unit.to_canonical() <= 0.
            {
                return Err(invalid("invalid or duplicate variable"));
            }
        }
        Ok(Self { ordered })
    }
    pub fn normalized_bounds(&self) -> Result<Vec<[Option<f64>; 2]>, Failure> {
        self.ordered
            .iter()
            .map(|variable| {
                let convert = |bound: Option<f64>| -> Result<Option<f64>, Failure> {
                    bound
                        .map(|b| {
                            let u = (b - variable.offset) / variable.scale;
                            if u.is_finite() {
                                Ok(u)
                            } else {
                                Err(invalid("normalized bound overflows"))
                            }
                        })
                        .transpose()
                };
                Ok([convert(variable.bounds[0])?, convert(variable.bounds[1])?])
            })
            .collect()
    }
    pub fn ordered(&self) -> &[Variable] {
        &self.ordered
    }
    pub fn seed<K: QuantityKey>(
        &self,
        u: &[f64],
        request: &Request<K>,
    ) -> Result<(Vec<VariableValue>, Vec<Quantity>), Failure> {
        if u.len() != self.ordered.len() || u.iter().any(|x| !x.is_finite()) {
            return Err(invalid("invalid independent coordinate vector"));
        }
        let context = EvaluationContext::new(self, u, vec![])?;
        let n = u.len();
        let mut values = vec![];
        let mut jets = vec![];
        for (i, (v, u)) in self.ordered.iter().zip(u).enumerate() {
            let effective_scale = v.scale * v.unit.to_canonical();
            if !effective_scale.is_finite() || effective_scale <= 0. {
                return Err(invalid("scaled unit derivative overflows or underflows"));
            }
            let declared = v.offset + v.scale * u;
            let canonical = declared * v.unit.to_canonical();
            let mut jet = Quantity::constant(
                canonical,
                v.unit.dimension(),
                Space::Independent,
                n,
                request.order,
                context.evidence("variables"),
            )?;
            if request.order >= Order::First {
                jet.gradient[i] = Partial::Known(effective_scale);
            }
            values.push(VariableValue {
                name: v.name.clone(),
                declared,
                canonical,
                in_bounds: v.bounds[0].is_none_or(|b| declared >= b)
                    && v.bounds[1].is_none_or(|b| declared <= b),
            });
            jets.push(jet);
        }
        Ok((values, jets))
    }
}
/// Offsets and slot dimensions are canonical; coefficients are dimensionless.
pub fn affine(
    x: &[Quantity],
    offsets: &[(f64, Dimension)],
    weights: &[Vec<f64>],
    order: Order,
) -> Result<Vec<Quantity>, Failure> {
    if x.is_empty() || offsets.len() != weights.len() {
        return Err(invalid("affine map shape"));
    }
    offsets
        .iter()
        .zip(weights)
        .map(|(&(offset, dimension), row)| {
            if row.len() != x.len() {
                return Err(invalid("affine row width"));
            }
            let mut out = Quantity::constant(
                offset,
                dimension,
                Space::Independent,
                x.len(),
                order,
                x[0].evidence.clone(),
            )?;
            for (weight, var) in row.iter().zip(x) {
                if !weight.is_finite() {
                    return Err(invalid("nonfinite affine weight"));
                }
                if *weight != 0. {
                    out = out.add(&var.scale(*weight)?)?;
                }
            }
            Ok(out)
        })
        .collect()
}
/// q_p is a physical-slot jet; map jets already include units and variable scales.
pub fn pullback(q: &Quantity, map: &[Quantity], order: Order) -> Result<Quantity, Failure> {
    q.validate()?;
    if map.is_empty() || q.space != Space::Physical || q.gradient.len() != map.len() {
        return Err(invalid("physical derivative/map dimensions differ"));
    }
    let n = map[0].gradient.len();
    let mut evidence = q.evidence.clone();
    for p in map {
        p.validate()?;
        if p.space != Space::Independent || p.gradient.len() != n {
            return Err(invalid("map coordinate space"));
        }
        evidence = evidence.merge(&p.evidence)?;
    }
    let mut out = Quantity::constant(q.value, q.dimension, Space::Independent, n, order, evidence)?;
    if order >= Order::First {
        for i in 0..n {
            out.gradient[i] = (0..map.len()).fold(Partial::Zero, |sum, a| {
                sum.add(&q.gradient[a].mul(&map[a].gradient[i]))
            });
        }
    }
    if order == Order::Second {
        for i in 0..n {
            for j in 0..n {
                let mut sum = Partial::Zero;
                for a in 0..map.len() {
                    sum = sum.add(&q.gradient[a].mul(&map[a].second(i, j)));
                    for b in 0..map.len() {
                        sum = sum.add(
                            &map[a].gradient[i]
                                .mul(&q.second(a, b))
                                .mul(&map[b].gradient[j]),
                        );
                    }
                }
                out.hessian[i][j] = sum;
            }
        }
    }
    out.validate()?;
    Ok(out)
}
pub trait Provider {
    type Key: QuantityKey;
    fn evaluate(
        &mut self,
        physical: &[f64],
        request: &BoundRequest<Self::Key>,
    ) -> BTreeMap<Self::Key, Result<Quantity, Failure>>;
}
#[derive(Clone, Debug)]
pub struct Report<K: QuantityKey = ()> {
    pub(crate) variables: Vec<VariableValue>,
    pub(crate) physical: Vec<Quantity>,
    pub(crate) quantities: BTreeMap<K, Result<Quantity, Failure>>,
}
impl<K: QuantityKey> Report<K> {
    pub fn variables(&self) -> &[VariableValue] {
        &self.variables
    }
    pub fn physical(&self) -> &[Quantity] {
        &self.physical
    }
    pub fn quantities(&self) -> &BTreeMap<K, Result<Quantity, Failure>> {
        &self.quantities
    }
    pub fn context(&self) -> &EvaluationContext {
        self.physical[0].evidence.context()
    }

    pub fn quantity(&self, name: &K) -> Result<&Quantity, Failure> {
        self.quantities
            .get(name)
            .ok_or_else(|| {
                Failure::new(FailureKind::MissingQuantity, "report", format!("{name:?}"))
            })?
            .as_ref()
            .map_err(Clone::clone)
    }
}
pub fn evaluate<P: Provider>(
    variables: &Variables,
    u: &[f64],
    request: &Request<P::Key>,
    map: impl FnOnce(&[Quantity], &BoundRequest<P::Key>) -> Result<Vec<Quantity>, Failure>,
    provider: &mut P,
) -> Result<Report<P::Key>, Failure> {
    let (values, x) = variables.seed(u, request)?;
    let bound = request.bind(x[0].evidence.context());
    let physical = map(&x, &bound)?;
    if physical.is_empty() {
        return Err(invalid("empty physical map"));
    }
    for p in &physical {
        p.validate()?;
        if p.space != Space::Independent || p.gradient.len() != x.len() {
            return Err(invalid("map derivative shape"));
        }
        p.evidence.merge(&x[0].evidence)?;
    }
    let coordinates: Vec<_> = physical.iter().map(|p| p.value).collect();
    let mut supplied = provider.evaluate(&coordinates, &bound);
    let quantities = request
        .quantities
        .iter()
        .map(|name| {
            let result = supplied
                .remove(name)
                .unwrap_or_else(|| {
                    Err(Failure::new(
                        FailureKind::MissingQuantity,
                        "provider",
                        format!("missing requested quantity {name:?}"),
                    ))
                })
                .and_then(|q| pullback(&q, &physical, request.order));
            (name.clone(), result)
        })
        .collect();
    Ok(Report {
        variables: values,
        physical,
        quantities,
    })
}
#[derive(Clone, Debug)]
pub struct Constraint {
    pub(crate) residual: Quantity,
    pub(crate) feasible: bool,
}
impl Constraint {
    pub fn residual(&self) -> &Quantity {
        &self.residual
    }
    pub fn feasible(&self) -> bool {
        self.feasible
    }
}
pub fn upper_bound(q: &Quantity, limit: f64, order: Order) -> Result<Constraint, Failure> {
    let residual = q.shift(-limit, order)?;
    Ok(Constraint {
        feasible: residual.value <= 0.,
        residual,
    })
}
