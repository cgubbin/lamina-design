use crate::foundation::*;
use std::collections::BTreeMap;
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Key {
    Q,
    Constraint,
    Failed,
    Valid,
    Malformed,
    Missing,
}
type Request = crate::foundation::Request<Key>;
fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 2e-11 * (1. + b.abs()), "{a} != {b}");
}
fn vars() -> Variables {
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
fn nonlinear(x: &[Quantity]) -> Result<Vec<Quantity>, Failure> {
    Ok(vec![
        x[0].clone(),
        x[0].add(&x[1].square()?)?,
        x[0].scale(2.)?,
    ])
}
fn physical_input(value: f64, n: usize, index: usize, request: &BoundRequest<Key>) -> Quantity {
    let mut q = Quantity::constant(
        value,
        Dimension::ONE,
        Space::Physical,
        n,
        request.order(),
        request.evidence("synthetic exact provider"),
    )
    .unwrap();
    if request.order() >= Order::First {
        q.gradient[index] = Partial::Known(1.);
    }
    q
}
struct Synthetic {
    calls: usize,
    unavailable: bool,
    extra: bool,
}
impl Provider for Synthetic {
    type Key = Key;
    fn evaluate(
        &mut self,
        p: &[f64],
        request: &BoundRequest<Key>,
    ) -> BTreeMap<Key, Result<Quantity, Failure>> {
        self.calls += 1;
        let n = p.len();
        let a = physical_input(p[0], n, 0, request);
        let b = physical_input(p[1], n, 1, request);
        let c = physical_input(p[2], n, 2, request);
        let mut q = a.mul(&b).unwrap().add(&c.square().unwrap()).unwrap();
        if self.unavailable {
            q.gradient[2] = Partial::unavailable("synthetic", "slot 2 derivative unavailable");
        }
        if self.extra {
            q.gradient[3] = Partial::unavailable("synthetic", "slot 3 unsupported");
        }
        let constraint = b
            .add(&a.scale(-1.).unwrap())
            .unwrap()
            .shift(-0.5, request.order())
            .unwrap();
        request
            .quantities()
            .iter()
            .map(|name| {
                (
                    *name,
                    match name {
                        Key::Q => Ok(q.clone()),
                        Key::Constraint => Ok(constraint.clone()),
                        _ => Err(Failure::new(
                            FailureKind::Numerical,
                            "disjoint solver",
                            "linear solve failed",
                        )),
                    },
                )
            })
            .collect()
    }
}
#[test]
fn shared_nonlinear_jacobian_hessian_and_infeasible_constraint_have_exact_references() {
    let request = Request::new(
        &[Key::Q, Key::Q, Key::Constraint, Key::Failed],
        Order::Second,
    );
    let mut provider = Synthetic {
        calls: 0,
        unavailable: false,
        extra: false,
    };
    let report = evaluate(
        &vars(),
        &[0.5, -0.2],
        &request,
        |x, _| nonlinear(x),
        &mut provider,
    )
    .unwrap();
    assert_eq!(provider.calls, 1);
    assert_eq!(request.quantities().len(), 3);
    let q = report.quantity(&Key::Q).unwrap();
    close(q.value, 11.09024);
    for (a, b) in q.gradient.iter().zip([5.96864, -3.4944]) {
        close(a.number().unwrap(), b);
    }
    for (r, expected) in q.hessian.iter().zip([[1.6, -0.9984], [-0.9984, 4.732]]) {
        for (a, b) in r.iter().zip(expected) {
            close(a.number().unwrap(), b);
        }
    }
    let constraint = upper_bound(
        report.quantity(&Key::Constraint).unwrap(),
        0.,
        request.order(),
    )
    .unwrap();
    assert!(!constraint.feasible);
    close(constraint.residual.value, 0.4216);
    close(constraint.residual.gradient[1].number().unwrap(), -2.496);
    close(constraint.residual.hessian[1][1].number().unwrap(), 3.38);
    let failed = report.quantity(&Key::Failed).unwrap_err();
    assert_eq!(failed.kind, FailureKind::Numerical);
    assert_eq!(failed.source, "disjoint solver");
    // A deliberately incomplete Gauss-Newton-style map chain misses H_11.
    assert!((q.hessian[1][1].number().unwrap() - 0.).abs() > 4.);
}
#[test]
fn partial_availability_propagates_only_over_contributing_paths() {
    let request = Request::new(&[Key::Q], Order::First);
    let mut provider = Synthetic {
        calls: 0,
        unavailable: true,
        extra: false,
    };
    let report = evaluate(
        &vars(),
        &[0.5, -0.2],
        &request,
        |x, _| nonlinear(x),
        &mut provider,
    )
    .unwrap();
    let q = report.quantity(&Key::Q).unwrap();
    assert!(q.gradient[0].number().is_none());
    close(q.gradient[1].number().unwrap(), -3.4944);
    assert!(q.gradient_values().is_err());
    close(q.value, 11.09024);
    let mut provider = Synthetic {
        calls: 0,
        unavailable: false,
        extra: true,
    };
    let report = evaluate(
        &vars(),
        &[0.5, -0.2],
        &request,
        |x, _| {
            let mut p = nonlinear(x)?;
            p.push(Quantity::constant(
                0.,
                Dimension::ONE,
                Space::Independent,
                2,
                request.order(),
                x[0].evidence.clone(),
            )?);
            Ok(p)
        },
        &mut provider,
    )
    .unwrap();
    let q = report.quantity(&Key::Q).unwrap();
    close(q.gradient[0].number().unwrap(), 5.96864);
    close(q.gradient[1].number().unwrap(), -3.4944);
    assert!(
        Partial::Known(0.)
            .mul(&Partial::unavailable("provider", "unknown"))
            .number()
            .is_none()
    );
    assert_eq!(
        Partial::Zero.mul(&Partial::unavailable("provider", "unknown")),
        Partial::Zero
    );
}
#[test]
fn unit_transformations_shared_affine_maps_and_bounds_are_explicit() {
    let request = Request::new(&[], Order::Second);
    let make = |unit, offset, scale| {
        Variables::new(vec![Variable {
            name: "width".into(),
            unit,
            offset,
            scale,
            bounds: [Some(offset - 0.5 * scale), Some(offset + 0.5 * scale)],
        }])
        .unwrap()
    };
    let nm = make(
        VariableUnit::Length(lamina_units::LengthUnit::Nanometre),
        100.,
        10.,
    );
    let metres = make(
        VariableUnit::Length(lamina_units::LengthUnit::Metre),
        1e-7,
        1e-8,
    );
    let (values, a) = nm.seed(&[2.], &request).unwrap();
    let (_, b) = metres.seed(&[2.], &request).unwrap();
    assert!(!values[0].in_bounds);
    close(values[0].declared, 120.);
    assert!((a[0].value - b[0].value).abs() < 1e-22);
    assert!((a[0].gradient[0].number().unwrap() - 1e-8).abs() < 1e-22);
    let p = affine(
        &a,
        &[(0., Dimension::LENGTH); 2],
        &[vec![1.], vec![1.]],
        request.order(),
    )
    .unwrap();
    let total = p[0].add(&p[1]).unwrap();
    assert!((total.gradient[0].number().unwrap() - 2e-8).abs() < 1e-22);
    assert!(
        upper_bound(&total, 2.5e-7, request.order())
            .unwrap()
            .feasible
    );
    assert_eq!(nm.ordered()[0].name, "width");
    assert_eq!(
        nm.normalized_bounds().unwrap(),
        vec![[Some(-0.5), Some(0.5)]]
    );
    assert!(
        a[0].add(
            &Quantity::constant(
                1.,
                Dimension::ONE,
                Space::Independent,
                1,
                request.order(),
                a[0].evidence.clone()
            )
            .unwrap()
        )
        .is_err()
    );
}
#[test]
fn nonlinear_extension_and_complex_power_use_exact_real_chain_rules() {
    let request = Request::new(&[], Order::Second);
    let (_, x) = vars().seed(&[0.5, -0.2], &request).unwrap();
    let exp = x[0].value.exp();
    let y = x[0]
        .unary(
            exp,
            Partial::Known(exp),
            Partial::Known(exp),
            Dimension::ONE,
        )
        .unwrap();
    close(y.gradient[0].number().unwrap(), 0.4 * exp);
    close(y.hessian[0][0].number().unwrap(), 0.16 * exp);
    let unavailable = x[0]
        .unary(
            exp,
            Partial::Known(exp),
            Partial::unavailable("nonlinear map", "no curvature"),
            Dimension::ONE,
        )
        .unwrap();
    assert!(unavailable.hessian[0][0].number().is_none());
    let power = x[0].square().unwrap().add(&x[1].square().unwrap()).unwrap();
    close(power.value, 1.4 * 1.4 + 0.96 * 0.96);
    close(power.gradient[0].number().unwrap(), 1.12);
    close(power.gradient[1].number().unwrap(), -2.496);
}
#[test]
fn requests_failures_shapes_and_incompatible_evidence_are_not_silent() {
    for order in [Order::Value, Order::First, Order::Second] {
        let request = Request::new(&[Key::Q], order);
        let mut p = Synthetic {
            calls: 0,
            unavailable: false,
            extra: false,
        };
        let report =
            evaluate(&vars(), &[0.5, -0.2], &request, |x, _| nonlinear(x), &mut p).unwrap();
        let q = report.quantity(&Key::Q).unwrap();
        assert_eq!(q.gradient[0].number().is_some(), order >= Order::First);
        assert_eq!(
            q.hessian_entry(0, 0).unwrap().number().is_some(),
            order == Order::Second
        );
    }
    let request = Request::new(&[], Order::Second);
    let (_, x) = vars().seed(&[0., 0.], &request).unwrap();
    let other = Request::new(&[], Order::Second);
    let (_, y) = vars().seed(&[0., 0.], &other).unwrap();
    assert_eq!(
        x[0].add(&y[0]).unwrap_err().kind,
        FailureKind::IncompatibleEvidence
    );
    assert!(vars().seed(&[f64::NAN, 0.], &request).is_err());
    let mut bad = x[0].clone();
    bad.hessian[0][1] = Partial::Known(1.);
    assert!(bad.validate().is_err());
    let mut bad = x[0].clone();
    bad.gradient.pop();
    assert!(bad.validate().is_err());
    let mut bad = x[0].clone();
    bad.value = f64::NAN;
    assert_eq!(bad.validate().unwrap_err().kind, FailureKind::NonFinite);
    let mut duplicate = vars().ordered().to_vec();
    duplicate[1].name = "x".into();
    assert!(Variables::new(duplicate).is_err());
}

#[test]
fn malformed_provider_outputs_and_missing_quantities_are_isolated() {
    struct Bad;
    impl Provider for Bad {
        type Key = Key;
        fn evaluate(
            &mut self,
            _: &[f64],
            r: &BoundRequest<Key>,
        ) -> BTreeMap<Key, Result<Quantity, Failure>> {
            let q = Quantity::constant(
                2.,
                Dimension::ONE,
                Space::Physical,
                3,
                r.order(),
                r.evidence("bad provider"),
            )
            .unwrap();
            let mut malformed = q.clone();
            malformed.gradient.pop();
            BTreeMap::from([(Key::Valid, Ok(q)), (Key::Malformed, Ok(malformed))])
        }
    }
    let r = Request::new(&[Key::Valid, Key::Malformed, Key::Missing], Order::First);
    let result = evaluate(&vars(), &[0., 0.], &r, |x, _| nonlinear(x), &mut Bad).unwrap();
    assert_eq!(result.quantity(&Key::Valid).unwrap().value, 2.);
    assert_eq!(
        result.quantity(&Key::Malformed).unwrap_err().kind,
        FailureKind::InvalidInput
    );
    assert_eq!(
        result.quantity(&Key::Missing).unwrap_err().kind,
        FailureKind::MissingQuantity
    );
    assert!(
        result
            .quantity(&Key::Malformed)
            .and_then(|q| upper_bound(q, 0., r.order()))
            .is_err()
    );
}
#[test]
#[ignore = "manual design-algebra cost sample"]
fn composition_cost_and_provider_call_sample() {
    let mut provider = Synthetic {
        calls: 0,
        unavailable: false,
        extra: false,
    };
    let variables = vars();
    let repeats = 5000;
    let start = std::time::Instant::now();
    for _ in 0..repeats {
        let request = Request::new(&[Key::Q, Key::Constraint], Order::Second);
        std::hint::black_box(
            evaluate(
                &variables,
                &[0.5, -0.2],
                &request,
                |x, _| nonlinear(x),
                &mut provider,
            )
            .unwrap(),
        );
    }
    assert_eq!(provider.calls, repeats);
    eprintln!(
        "synthetic second-order design composition ns/call={} provider calls={}",
        start.elapsed().as_nanos() / repeats as u128,
        provider.calls
    );
}

#[test]
fn unrepresentable_unit_scaling_is_not_reported_as_a_zero_derivative() {
    let variables = Variables::new(vec![Variable {
        name: "tiny".into(),
        unit: VariableUnit::Length(lamina_units::LengthUnit::Nanometre),
        offset: 0.,
        scale: 1e-320,
        bounds: [None, None],
    }])
    .unwrap();
    assert!(
        variables
            .seed(&[0.], &Request::new(&[], Order::First))
            .is_err()
    );
}

#[test]
fn every_shared_length_unit_agrees_in_values_and_scaled_derivatives() {
    use lamina_units::{LengthUnit, UnitLabel};
    for unit in [
        LengthUnit::Metre,
        LengthUnit::Centimetre,
        LengthUnit::Millimetre,
        LengthUnit::Micrometre,
        LengthUnit::Nanometre,
    ] {
        let scale = unit.scale_to_centimetres::<f64>();
        let variables = Variables::new(vec![Variable {
            name: "length".into(),
            unit: VariableUnit::Length(unit),
            offset: 1e-5 / scale,
            scale: 1e-6 / scale,
            bounds: [None, None],
        }])
        .unwrap();
        let (_, q) = variables
            .seed(&[2.], &Request::new(&[], Order::Second))
            .unwrap();
        assert!((q[0].value - 1.2e-7).abs() < 2e-22);
        assert!((q[0].gradient[0].number().unwrap() - 1e-8).abs() < 2e-23);
        assert_eq!(variables.ordered()[0].unit.symbol(), unit.symbol());
    }
}
