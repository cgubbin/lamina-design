//! Solver-independent differentiable engineering design.
//!
//! Independent variables and requests are separate from immutable evaluation
//! snapshots. Physical perturbations and solver state remain in core/mode.
//! Use [`dense`] for small problems or implement [`RealLinearisation`] actions
//! without materialising a Jacobian or Hessian. No optimiser or penalty policy
//! and no electromagnetic adjoint implementation is supplied by these contracts.
//!
//! ```
//! use lamina_design::{dense::Quantity, *};
//! let variables = Variables::new(vec![Variable {
//!     name: "x".into(), unit: VariableUnit::Dimensionless,
//!     offset: 1.0, scale: 2.0, bounds: [None, None],
//! }])?;
//! let request = Request::<()>::new(&[], Order::First);
//! let (_, x) = variables.seed(&[0.5], &request)?;
//! let cost = x[0].square()?;
//! assert_eq!(cost.value(), 4.0);
//! assert_eq!(cost.gradient_values()?, vec![8.0]);
//! assert!(cost.hessian().is_empty());
//! # Ok::<(), Failure>(())
//! ```
//!
//! Numerical payloads cannot be mutated behind the validation boundary:
//! ```compile_fail
//! use lamina_design::dense::Quantity;
//! fn change(q: &mut Quantity) { q.value = f64::NAN; }
//! ```
mod actions;
mod foundation;
pub use actions::{
    ActionSupport, DenseLinearisation, DerivativeCapabilities, RealLinearisation, Value,
    ValueReport,
};
pub use foundation::{
    BasePointId, BoundRequest, Dimension, EvaluationContext, EvaluationId, Evidence, Failure,
    FailureKind, Issue, Order, Partial, QuantityKey, Request, Space, Variable, VariableUnit,
    VariableValue, Variables,
};
/// Optional dense scalar algebra for small engineering problems.
pub mod dense {
    pub use crate::foundation::{
        Constraint, Provider, Quantity, Report, affine, evaluate, pullback, upper_bound,
    };
}
#[cfg(test)]
mod foundation_tests;
