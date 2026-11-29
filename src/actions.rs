//! Optional real derivative actions. These contracts do not implement electromagnetic adjoints.
use crate::dense::Quantity;
use crate::{
    Dimension, EvaluationContext, Evidence, Failure, FailureKind, Partial, QuantityKey, Request,
    Space,
};
use std::collections::BTreeMap;

/// A real engineering value, without mandatory derivative storage.
#[derive(Clone, Debug)]
pub struct Value {
    value: f64,
    dimension: Dimension,
    evidence: Evidence,
}
impl Value {
    pub fn new(value: f64, dimension: Dimension, evidence: Evidence) -> Result<Self, Failure> {
        if !value.is_finite() {
            return Err(Failure::new(
                FailureKind::NonFinite,
                "value",
                "nonfinite value",
            ));
        }
        Ok(Self {
            value,
            dimension,
            evidence,
        })
    }
    pub fn value(&self) -> f64 {
        self.value
    }
    pub fn dimension(&self) -> Dimension {
        self.dimension
    }
    pub fn evidence(&self) -> &Evidence {
        &self.evidence
    }
}
/// Per-key successful values or failures, all bound to one evaluation snapshot.
#[derive(Clone, Debug)]
pub struct ValueReport<K: QuantityKey> {
    context: EvaluationContext,
    values: BTreeMap<K, Result<Value, Failure>>,
}
impl<K: QuantityKey> ValueReport<K> {
    pub fn new(
        context: EvaluationContext,
        request: &Request<K>,
        mut values: BTreeMap<K, Result<Value, Failure>>,
    ) -> Self {
        let values = request
            .quantities()
            .iter()
            .map(|key| {
                let result = values
                    .remove(key)
                    .unwrap_or_else(|| {
                        Err(Failure::new(
                            FailureKind::MissingQuantity,
                            "value report",
                            format!("{key:?}"),
                        ))
                    })
                    .and_then(|v| {
                        context.require_same(v.evidence.context())?;
                        Ok(v)
                    });
                (key.clone(), result)
            })
            .collect();
        Self { context, values }
    }
    pub fn context(&self) -> &EvaluationContext {
        &self.context
    }
    pub fn values(&self) -> &BTreeMap<K, Result<Value, Failure>> {
        &self.values
    }
    pub fn value(&self, key: &K) -> Result<&Value, Failure> {
        self.values
            .get(key)
            .ok_or_else(|| {
                Failure::new(
                    FailureKind::MissingQuantity,
                    "value report",
                    format!("{key:?}"),
                )
            })?
            .as_ref()
            .map_err(Clone::clone)
    }
}
/// Exact contraction algebra, not a guarantee that every entry is available.
/// Entries may remain `NotRequested`/`Unavailable`; no surrogate is implied.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ActionSupport {
    Unsupported,
    Exact,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DerivativeCapabilities {
    pub jvp: ActionSupport,
    pub vjp: ActionSupport,
    pub weighted_hvp: ActionSupport,
}
impl DerivativeCapabilities {
    pub const NONE: Self = Self {
        jvp: ActionSupport::Unsupported,
        vjp: ActionSupport::Unsupported,
        weighted_hvp: ActionSupport::Unsupported,
    };
}
fn unsupported(action: &str) -> Failure {
    Failure::new(
        FailureKind::Unsupported,
        "linearisation",
        format!("{action} unsupported"),
    )
}
fn checked(result: Vec<Partial>) -> Result<Vec<Partial>, Failure> {
    for partial in &result {
        partial.validate()?;
    }
    Ok(result)
}
fn invalid(message: &str) -> Failure {
    Failure::new(FailureKind::InvalidInput, "linearisation", message)
}
/// Provider-owned real action handle; no dense matrix or Send/Sync requirement.
///
/// Input coordinates/units and output ordering are immutable handle metadata.
/// A solver uses its own retained state and complex cotangent rules internally.
/// `weighted_hvp` differentiates a fixed real weighted output sum; nonlinear
/// outer-objective and parameter-map curvature are composed separately.
/// Missing actions return errors, never an implicit dense/zero approximation.
pub trait RealLinearisation {
    type Key: QuantityKey;
    fn context(&self) -> &EvaluationContext;
    fn input_space(&self) -> Space;
    /// Dimensions of derivative coordinates: dimensionless for normalised
    /// independent inputs, canonical physical dimensions for physical slots.
    fn input_dimensions(&self) -> &[Dimension];
    fn input_len(&self) -> usize {
        self.input_dimensions().len()
    }
    fn output_keys(&self) -> &[Self::Key];
    fn capabilities(&self) -> DerivativeCapabilities;
    fn require_context(&self, context: &EvaluationContext) -> Result<(), Failure> {
        self.context().require_same(context)
    }
    fn jvp(&self, _direction: &[f64]) -> Result<Vec<Partial>, Failure> {
        Err(unsupported("JVP"))
    }
    fn vjp(&self, _weights: &[(Self::Key, f64)]) -> Result<Vec<Partial>, Failure> {
        Err(unsupported("VJP"))
    }
    fn weighted_hvp(
        &self,
        _fixed_weights: &[(Self::Key, f64)],
        _direction: &[f64],
    ) -> Result<Vec<Partial>, Failure> {
        Err(unsupported("weighted HVP"))
    }
}
/// Explicit convenience over already-materialised dense quantities. Never used
/// as a hidden fallback by an action consumer. No new Hessian is constructed.
#[derive(Clone, Debug)]
pub struct DenseLinearisation<K: QuantityKey> {
    context: EvaluationContext,
    space: Space,
    dimensions: Vec<Dimension>,
    keys: Vec<K>,
    quantities: Vec<Quantity>,
}
impl<K: QuantityKey> DenseLinearisation<K> {
    pub fn new(
        context: EvaluationContext,
        space: Space,
        dimensions: Vec<Dimension>,
        quantities: BTreeMap<K, Quantity>,
    ) -> Result<Self, Failure> {
        if space == Space::Independent
            && (dimensions.len() != context.inputs().len()
                || dimensions.iter().any(|d| *d != Dimension::ONE))
        {
            return Err(invalid(
                "independent actions use the bound normalised coordinate order",
            ));
        }
        if quantities.is_empty() {
            return Err(invalid("no outputs"));
        }
        for q in quantities.values() {
            q.validate()?;
            context.require_same(q.evidence().context())?;
            if q.space() != space || q.gradient().len() != dimensions.len() {
                return Err(invalid("input metadata differs from dense derivatives"));
            }
        }
        let (keys, quantities) = quantities.into_iter().unzip();
        Ok(Self {
            context,
            space,
            dimensions,
            keys,
            quantities,
        })
    }
    fn check_direction(&self, v: &[f64]) -> Result<(), Failure> {
        if v.len() != self.dimensions.len() || v.iter().any(|x| !x.is_finite()) {
            return Err(invalid("invalid direction"));
        }
        Ok(())
    }
    fn selected(&self, weights: &[(K, f64)]) -> Result<Vec<(usize, f64)>, Failure> {
        weights
            .iter()
            .map(|(key, w)| {
                if !w.is_finite() {
                    return Err(invalid("nonfinite cotangent"));
                }
                self.keys.binary_search(key).map(|i| (i, *w)).map_err(|_| {
                    Failure::new(
                        FailureKind::MissingQuantity,
                        "linearisation",
                        format!("{key:?}"),
                    )
                })
            })
            .collect()
    }
}
impl<K: QuantityKey> RealLinearisation for DenseLinearisation<K> {
    type Key = K;
    fn context(&self) -> &EvaluationContext {
        &self.context
    }
    fn input_space(&self) -> Space {
        self.space
    }
    fn input_dimensions(&self) -> &[Dimension] {
        &self.dimensions
    }
    fn output_keys(&self) -> &[K] {
        &self.keys
    }
    fn capabilities(&self) -> DerivativeCapabilities {
        DerivativeCapabilities {
            jvp: ActionSupport::Exact,
            vjp: ActionSupport::Exact,
            weighted_hvp: if self.quantities.iter().all(|q| !q.hessian().is_empty()) {
                ActionSupport::Exact
            } else {
                ActionSupport::Unsupported
            },
        }
    }
    fn jvp(&self, v: &[f64]) -> Result<Vec<Partial>, Failure> {
        self.check_direction(v)?;
        checked(
            self.quantities
                .iter()
                .map(|q| {
                    q.gradient()
                        .iter()
                        .zip(v)
                        .fold(Partial::Zero, |sum, (g, x)| {
                            sum.add(&g.mul(&Partial::Known(*x)))
                        })
                })
                .collect(),
        )
    }
    fn vjp(&self, weights: &[(K, f64)]) -> Result<Vec<Partial>, Failure> {
        let selected = self.selected(weights)?;
        checked(
            (0..self.input_len())
                .map(|i| {
                    selected.iter().fold(Partial::Zero, |sum, (k, w)| {
                        sum.add(&self.quantities[*k].gradient()[i].mul(&Partial::Known(*w)))
                    })
                })
                .collect(),
        )
    }
    fn weighted_hvp(&self, weights: &[(K, f64)], v: &[f64]) -> Result<Vec<Partial>, Failure> {
        self.check_direction(v)?;
        let selected = self.selected(weights)?;
        if selected
            .iter()
            .any(|(k, _)| self.quantities[*k].hessian().is_empty())
        {
            return Err(unsupported("selected weighted HVP"));
        }
        checked(
            (0..self.input_len())
                .map(|i| {
                    selected.iter().fold(Partial::Zero, |sum, (k, w)| {
                        let term = self.quantities[*k].hessian()[i]
                            .iter()
                            .zip(v)
                            .fold(Partial::Zero, |a, (h, x)| {
                                a.add(&h.mul(&Partial::Known(*x)))
                            });
                        sum.add(&term.mul(&Partial::Known(*w)))
                    })
                })
                .collect(),
        )
    }
}
