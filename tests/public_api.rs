use lamina_design::{dense::*, *};
use std::collections::BTreeMap;
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Key {
    Cost,
    Constraint,
    Missing,
}
fn variables() -> Variables {
    Variables::new(vec![
        Variable {
            name: "x".into(),
            unit: VariableUnit::Dimensionless,
            offset: 1.2,
            scale: 0.4,
            bounds: [None, None],
        },
        Variable {
            name: "y".into(),
            unit: VariableUnit::Dimensionless,
            offset: -0.7,
            scale: 1.3,
            bounds: [None, None],
        },
    ])
    .unwrap()
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 2e-11 * (1. + b.abs()), "{a} != {b}");
}
fn jets(order: Order) -> (EvaluationContext, Quantity, Quantity) {
    let (_, x) = variables()
        .seed(&[0.5, -0.2], &Request::<Key>::new(&[], order))
        .unwrap();
    let q = x[0]
        .square()
        .unwrap()
        .scale(5.)
        .unwrap()
        .add(&x[0].mul(&x[1].square().unwrap()).unwrap())
        .unwrap();
    let c = x[1].square().unwrap().shift(-0.5, order).unwrap();
    (q.evidence().context().clone(), q, c)
}
struct ProviderFixture {
    cached: Option<Quantity>,
}
impl Provider for ProviderFixture {
    type Key = Key;
    fn evaluate(
        &mut self,
        p: &[f64],
        r: &BoundRequest<Key>,
    ) -> BTreeMap<Key, Result<Quantity, Failure>> {
        let q = self.cached.clone().unwrap_or_else(|| {
            Quantity::constant(
                p[0],
                Dimension::ONE,
                Space::Physical,
                2,
                r.order(),
                r.evidence("fixture"),
            )
            .unwrap()
        });
        self.cached = Some(q.clone());
        BTreeMap::from([(Key::Cost, Ok(q))])
    }
}
#[test]
fn reusable_descriptor_does_not_reuse_basepoint_or_accept_cached_solver_output() {
    let r = Request::new(&[Key::Cost], Order::First);
    let mut provider = ProviderFixture { cached: None };
    let a = evaluate(
        &variables(),
        &[0., 0.],
        &r,
        |x, _| Ok(x.to_vec()),
        &mut provider,
    )
    .unwrap();
    let b = evaluate(
        &variables(),
        &[1., 0.],
        &r,
        |x, _| Ok(x.to_vec()),
        &mut provider,
    )
    .unwrap();
    assert_ne!(a.context().id(), b.context().id());
    assert_ne!(a.context().base_point(), b.context().base_point());
    assert_eq!(
        b.quantity(&Key::Cost).unwrap_err().kind(),
        FailureKind::IncompatibleEvidence
    );
    assert!(a.context().require_inputs(&variables(), &[1., 0.]).is_err());
    let (_, x) = variables().seed(&[0., 0.], &r).unwrap();
    let (_, y) = variables().seed(&[0., 0.], &r.clone()).unwrap();
    assert_eq!(
        x[0].add(&y[0]).unwrap_err().kind(),
        FailureKind::IncompatibleEvidence
    );
    let mut changed = variables().ordered().to_vec();
    changed[0].scale = 1.;
    assert!(
        a.context()
            .require_inputs(&Variables::new(changed).unwrap(), &[0., 0.])
            .is_err()
    );
}
#[test]
fn lower_order_dense_composition_has_no_square_hessian_storage() {
    for order in [Order::Value, Order::First] {
        let (_, q, c) = jets(order);
        for a in [&q, &c] {
            assert!(a.hessian().is_empty());
            assert_eq!(a.hessian_entry(0, 0).unwrap(), Partial::NotRequested);
        }
        assert!(q.mul(&c).unwrap().hessian().is_empty());
        assert!(
            q.unary(
                q.value().exp(),
                Partial::Known(q.value().exp()),
                Partial::Known(q.value().exp()),
                Dimension::ONE
            )
            .unwrap()
            .hessian()
            .is_empty()
        );
    }
    let (_, q, _) = jets(Order::Second);
    assert_eq!(q.hessian().len(), 2);
    close(q.hessian_entry(0, 1).unwrap().number().unwrap(), -0.9984);
}
#[test]
fn public_actions_match_analytic_nonlinear_chain_rules_and_duality() {
    let (context, q, c) = jets(Order::Second);
    let linear = DenseLinearisation::new(
        context.clone(),
        Space::Independent,
        vec![Dimension::ONE; 2],
        BTreeMap::from([(Key::Cost, q.clone()), (Key::Constraint, c)]),
    )
    .unwrap();
    let v = [0.7, -0.2];
    let weights = [(Key::Cost, 0.3), (Key::Constraint, -0.8)];
    let jv = linear.jvp(&v).unwrap();
    close(jv[0].number().unwrap(), 5.96864 * v[0] - 3.4944 * v[1]);
    close(jv[1].number().unwrap(), -2.496 * v[1]);
    let jt = linear.vjp(&weights).unwrap();
    close(jt[0].number().unwrap(), 0.3 * 5.96864);
    close(jt[1].number().unwrap(), 0.3 * (-3.4944) - 0.8 * (-2.496));
    close(
        0.3 * jv[0].number().unwrap() - 0.8 * jv[1].number().unwrap(),
        jt[0].number().unwrap() * v[0] + jt[1].number().unwrap() * v[1],
    );
    let hv = linear.weighted_hvp(&weights, &v).unwrap();
    close(hv[0].number().unwrap(), 0.3 * (1.6 * v[0] - 0.9984 * v[1]));
    close(
        hv[1].number().unwrap(),
        0.3 * (-0.9984 * v[0] + 4.732 * v[1]) - 0.8 * 3.38 * v[1],
    );
    // Nonlinear outer objective F=q^2: fixed-weight HVP alone misses J^T H_outer J v.
    let fixed = linear
        .weighted_hvp(&[(Key::Cost, 2. * q.value())], &v)
        .unwrap();
    let outer = q.square().unwrap();
    for (i, fixed_i) in fixed.iter().enumerate() {
        let exact: f64 = (0..2)
            .map(|j| outer.hessian()[i][j].number().unwrap() * v[j])
            .sum();
        close(
            exact,
            fixed_i.number().unwrap()
                + 2. * q.gradient()[i].number().unwrap() * jv[0].number().unwrap(),
        );
        assert!((exact - fixed_i.number().unwrap()).abs() > 1.);
    }
    assert!(linear.require_context(&context).is_ok());
    assert!(
        linear
            .require_context(&EvaluationContext::new(&variables(), &[0., 0.], vec![]).unwrap())
            .is_err()
    );
    assert!(linear.jvp(&[f64::NAN, 0.]).is_err());
    assert!(linear.vjp(&[(Key::Missing, 1.)]).is_err());
}
#[test]
fn action_partial_availability_and_overflow_remain_explicit() {
    let (ctx, q, _) = jets(Order::First);
    let unknown = q
        .clone()
        .with_gradient(vec![
            Partial::unavailable("fixture", "missing rate"),
            Partial::Zero,
        ])
        .unwrap();
    let linear = DenseLinearisation::new(
        ctx.clone(),
        Space::Independent,
        vec![Dimension::ONE; 2],
        BTreeMap::from([(Key::Cost, unknown)]),
    )
    .unwrap();
    assert!(linear.jvp(&[0., 1.]).unwrap()[0].number().is_none()); // numerical zero is not structural evidence
    assert_eq!(linear.vjp(&[]).unwrap(), vec![Partial::Zero; 2]); // no dependency on absent output
    assert_eq!(
        linear
            .weighted_hvp(&[(Key::Cost, 1.)], &[1., 1.])
            .unwrap_err()
            .kind(),
        FailureKind::Unsupported
    );
    let huge = q
        .with_gradient(vec![Partial::Known(1e308), Partial::Zero])
        .unwrap();
    let linear = DenseLinearisation::new(
        ctx,
        Space::Independent,
        vec![Dimension::ONE; 2],
        BTreeMap::from([(Key::Cost, huge)]),
    )
    .unwrap();
    assert_eq!(
        linear.jvp(&[2., 0.]).unwrap_err().kind(),
        FailureKind::NonFinite
    );
    assert_eq!(
        linear.vjp(&[(Key::Cost, 2.)]).unwrap_err().kind(),
        FailureKind::NonFinite
    );
    let (ctx, q, _) = jets(Order::Second);
    let huge = q
        .with_hessian(vec![
            vec![Partial::Known(1e308), Partial::Zero],
            vec![Partial::Zero, Partial::Zero],
        ])
        .unwrap();
    let linear = DenseLinearisation::new(
        ctx,
        Space::Independent,
        vec![Dimension::ONE; 2],
        BTreeMap::from([(Key::Cost, huge)]),
    )
    .unwrap();
    assert_eq!(
        linear
            .weighted_hvp(&[(Key::Cost, 1.)], &[2., 0.])
            .unwrap_err()
            .kind(),
        FailureKind::NonFinite
    );
}
#[test]
fn value_reports_are_separate_and_preserve_independent_results() {
    let ctx = EvaluationContext::new(
        &variables(),
        &[0., 0.],
        vec!["source/chart fingerprint".into()],
    )
    .unwrap();
    let other = EvaluationContext::new(&variables(), &[1., 0.], vec![]).unwrap();
    let r = Request::new(&[Key::Cost, Key::Constraint, Key::Missing], Order::Value);
    let values = BTreeMap::from([
        (
            Key::Cost,
            Ok(Value::new(3., Dimension::ONE, ctx.evidence("value-only provider")).unwrap()),
        ),
        (
            Key::Constraint,
            Ok(Value::new(4., Dimension::ONE, other.evidence("stale provider")).unwrap()),
        ),
    ]);
    let report = ValueReport::new(ctx, &r, values);
    assert_eq!(report.value(&Key::Cost).unwrap().value(), 3.);
    assert_eq!(
        report.value(&Key::Constraint).unwrap_err().kind(),
        FailureKind::IncompatibleEvidence
    );
    assert_eq!(
        report.value(&Key::Missing).unwrap_err().kind(),
        FailureKind::MissingQuantity
    );
    assert!(Value::new(f64::NAN, Dimension::ONE, report.context().evidence("bad")).is_err());
}
#[test]
fn provider_owned_matrix_free_handle_does_not_need_dense_arrays() {
    struct MatrixFree {
        context: EvaluationContext,
        dimensions: Vec<Dimension>,
        keys: Vec<Key>,
    }
    impl RealLinearisation for MatrixFree {
        type Key = Key;
        fn context(&self) -> &EvaluationContext {
            &self.context
        }
        fn input_space(&self) -> Space {
            Space::Independent
        }
        fn input_dimensions(&self) -> &[Dimension] {
            &self.dimensions
        }
        fn output_keys(&self) -> &[Key] {
            &self.keys
        }
        fn capabilities(&self) -> DerivativeCapabilities {
            DerivativeCapabilities {
                jvp: ActionSupport::Exact,
                ..DerivativeCapabilities::NONE
            }
        }
        fn jvp(&self, v: &[f64]) -> Result<Vec<Partial>, Failure> {
            assert_eq!(v.len(), self.input_len());
            Ok(vec![Partial::Known(v.iter().sum())])
        }
    }
    let vars = Variables::new(
        (0..4096)
            .map(|i| Variable {
                name: format!("p{i}"),
                unit: VariableUnit::Dimensionless,
                offset: 0.,
                scale: 1.,
                bounds: [None, None],
            })
            .collect(),
    )
    .unwrap();
    let context = EvaluationContext::new(&vars, &vec![0.; 4096], vec![]).unwrap();
    let linear = MatrixFree {
        context,
        dimensions: vec![Dimension::ONE; 4096],
        keys: vec![Key::Cost],
    };
    assert_eq!(
        linear.jvp(&vec![1.; 4096]).unwrap()[0].number(),
        Some(4096.)
    );
    assert_eq!(
        linear.vjp(&[(Key::Cost, 1.)]).unwrap_err().kind(),
        FailureKind::Unsupported
    );
}

#[test]
fn unavailable_derivatives_require_diagnostic_causes() {
    assert!(Partial::Unavailable(vec![]).validate().is_err());
    assert!(Partial::unavailable("", "cause").validate().is_err());
    assert!(Partial::unavailable("provider", "cause").validate().is_ok());
    let (_, q, _) = jets(Order::First);
    assert!(
        q.with_gradient(vec![Partial::Unavailable(vec![]), Partial::Zero])
            .is_err()
    );
}
