#[path = "../examples/support/bragg.rs"]
mod bragg;
use bragg::{BraggQuantity, WavelengthId};
use lamina_design::{dense::*, *};
type Request = lamina_design::Request<BraggQuantity>;
type Report = lamina_design::dense::Report<BraggQuantity>;
fn request(order: Order) -> Request {
    Request::new(&bragg::BraggConfig::default().keys(), order)
}
fn run(u: &[f64], request: &Request, provider: &mut bragg::Bragg) -> Report {
    evaluate(
        &bragg::variables(),
        u,
        request,
        |x, _bound| bragg::map(x, request.order()),
        provider,
    )
    .unwrap()
}
#[test]
fn repeated_bragg_values_shared_gradients_objectives_and_fabrication_are_independent() {
    let request = request(Order::First);
    let mut provider = bragg::Bragg::default();
    let u = [0.3, -0.2];
    let report = run(&u, &request, &mut provider);
    assert_eq!(provider.batches, 1);
    assert_eq!(provider.solver_calls, 9);
    let reference = bragg::reference(&u);
    for (i, powers) in reference.iter().enumerate() {
        assert!(
            (report
                .quantity(&BraggQuantity::Reflectance(WavelengthId(i)))
                .unwrap()
                .value()
                - powers[0])
                .abs()
                < 2e-12
        );
        assert!(
            (report
                .quantity(&BraggQuantity::Transmittance(WavelengthId(i)))
                .unwrap()
                .value()
                - powers[1])
                .abs()
                < 2e-12
        );
        assert!((powers[0] + powers[1] - 1.).abs() < 2e-12);
    }
    let objective = bragg::objective(&report, request.order()).unwrap();
    assert!((objective.value() - bragg::reference_objective(&u)).abs() < 2e-12);
    assert_eq!(provider.batches, 1); // Reusing q in objectives/constraints never re-evaluates the solver.
    for direction in 0..2 {
        let mut errors = vec![];
        for step in [1e-2, 3e-3, 1e-3, 3e-4] {
            let mut plus = u;
            let mut minus = u;
            plus[direction] += step;
            minus[direction] -= step;
            let a = bragg::reference(&plus);
            let b = bragg::reference(&minus);
            let mut max_error = 0_f64;
            for i in 0..5 {
                for (pol, prefix) in [
                    (0, BraggQuantity::Reflectance(WavelengthId(i))),
                    (1, BraggQuantity::Transmittance(WavelengthId(i))),
                ] {
                    let rate = (a[i][pol] - b[i][pol]) / (2. * step);
                    let actual = report.quantity(&prefix).unwrap().gradient()[direction]
                        .number()
                        .unwrap();
                    max_error = max_error.max((rate - actual).abs());
                }
            }
            let reference_rate = (bragg::reference_objective(&plus)
                - bragg::reference_objective(&minus))
                / (2. * step);
            max_error = max_error
                .max((reference_rate - objective.gradient()[direction].number().unwrap()).abs());
            errors.push(max_error);
        }
        assert!(errors[3] < 3e-9, "{direction}: {errors:?}");
        assert!(errors[3] < errors[0] / 20. || errors[0] < 1e-10);
        eprintln!("Bragg shared direction {direction}: {errors:?}");
    }
    let constraints = bragg::fabrication(&report, request.order()).unwrap();
    assert!(constraints.iter().all(|c| c.feasible()));
    let total = constraints.last().unwrap();
    for g in total.residual().gradient() {
        assert!((g.number().unwrap() - 4e-8).abs() < 1e-21);
    }
    let valid_but_infeasible = run(&[2., 2.], &request, &mut provider);
    assert!(
        !bragg::fabrication(&valid_but_infeasible, request.order())
            .unwrap()
            .last()
            .unwrap()
            .feasible()
    );
    assert!(
        bragg::objective(&valid_but_infeasible, request.order())
            .unwrap()
            .value()
            .is_finite()
    );
}
#[test]
fn value_request_skips_rates_and_requested_hessians_remain_unavailable() {
    let mut provider = bragg::Bragg::default();
    let value_request = request(Order::Value);
    let value = run(&[0., 0.], &value_request, &mut provider);
    assert_eq!(provider.solver_calls, 1);
    assert!(
        value
            .quantity(&BraggQuantity::Reflectance(WavelengthId(0)))
            .unwrap()
            .gradient()[0]
            .number()
            .is_none()
    );
    let second = request(Order::Second);
    let report = run(&[0., 0.], &second, &mut provider);
    let objective = bragg::objective(&report, second.order()).unwrap();
    assert!(objective.gradient_values().is_ok());
    assert!(
        objective
            .hessian()
            .iter()
            .flatten()
            .all(|p| p.number().is_none())
    );
}
#[test]
fn invalid_geometry_is_a_failed_evaluation_not_an_infeasible_numeric_penalty() {
    let request = request(Order::First);
    let mut provider = bragg::Bragg::default();
    let report = run(&[-30., 0.], &request, &mut provider);
    assert_eq!(
        bragg::objective(&report, request.order())
            .unwrap_err()
            .kind(),
        FailureKind::InvalidInput
    );
    assert!(!report.variables()[0].in_bounds());
    assert!(
        report
            .quantity(&BraggQuantity::Reflectance(WavelengthId(0)))
            .is_err()
    );
}

#[test]
fn independent_layers_bilayers_and_supercells_have_independent_gradients() {
    use bragg::{BraggConfig, LayerLayout};
    for (layers, motif) in [(8, 1), (8, 2), (8, 4), (8, 8), (12, 6)] {
        let config = BraggConfig::alternating(
            layers / 2,
            [2., 1.45],
            bragg::WAVELENGTHS
                .map(lamina_units::Length::nanometres)
                .to_vec(),
        )
        .unwrap();
        let layout = LayerLayout::repeated(layers, motif).unwrap();
        let u = (0..motif)
            .map(|i| 0.15 * (i as f64 - 1.))
            .collect::<Vec<_>>();
        let request = Request::new(&config.keys(), Order::First);
        let mut provider = bragg::Bragg::new(config.clone()).unwrap();
        let report = evaluate(
            &layout.variables,
            &u,
            &request,
            |x, _bound| layout.map(x, request.order()),
            &mut provider,
        )
        .unwrap();
        assert_eq!(provider.solver_calls, layers + 1);
        let widths = (0..layers)
            .map(|i| {
                let j = i % motif;
                let v = &layout.variables.ordered()[j];
                (v.offset + v.scale * u[j]) * v.unit.to_canonical()
            })
            .collect::<Vec<_>>();
        let expected = bragg::reference_stack(&config, &widths);
        let independent = LayerLayout::repeated(layers, layers).unwrap();
        let full_u = (0..layers)
            .map(|i| {
                let v = &independent.variables.ordered()[i];
                (widths[i] / v.unit.to_canonical() - v.offset) / v.scale
            })
            .collect::<Vec<_>>();
        let full = evaluate(
            &independent.variables,
            &full_u,
            &request,
            |x, _bound| independent.map(x, request.order()),
            &mut provider,
        )
        .unwrap();
        for (wave, power) in expected.iter().enumerate() {
            let key = BraggQuantity::Transmittance(WavelengthId(wave));
            let q = report.quantity(&key).unwrap();
            assert!((q.value() - power[1]).abs() < 2e-12);
            for group in 0..motif {
                let sum = (group..layers)
                    .step_by(motif)
                    .map(|i| full.quantity(&key).unwrap().gradient()[i].number().unwrap())
                    .sum::<f64>();
                assert!((q.gradient()[group].number().unwrap() - sum).abs() < 2e-12);
                let mut errors = vec![];
                for step in [1e-3, 3e-4, 1e-4, 3e-5] {
                    let mut plus = widths.clone();
                    let mut minus = widths.clone();
                    for i in (group..layers).step_by(motif) {
                        plus[i] += step * 1e-8;
                        minus[i] -= step * 1e-8;
                    }
                    let rate = (bragg::reference_stack(&config, &plus)[wave][1]
                        - bragg::reference_stack(&config, &minus)[wave][1])
                        / (2. * step);
                    errors.push((q.gradient()[group].number().unwrap() - rate).abs());
                }
                assert!(
                    errors[3] < 5e-9,
                    "layers={layers} motif={motif} group={group}, errors={errors:?}"
                );
                assert!(errors[3] < errors[0] / 20. || errors[0] < 1e-10);
            }
        }
    }
}
#[test]
fn fixed_layers_and_invalid_typed_wavelengths_preserve_valid_quantities() {
    use bragg::{LayerLayout, ThicknessBinding};
    let variables = Variables::new(vec![Variable {
        name: "free layer".into(),
        unit: VariableUnit::Length(lamina_units::LengthUnit::Nanometre),
        offset: 193.75,
        scale: 10.,
        bounds: [Some(100.), Some(400.)],
    }])
    .unwrap();
    let bindings = (0..8)
        .map(|i| {
            if i == 0 {
                ThicknessBinding::Variable(0)
            } else {
                ThicknessBinding::Fixed(lamina_units::Length::nanometres(if i % 2 == 0 {
                    193.75
                } else {
                    1550. / 5.8
                }))
            }
        })
        .collect();
    let layout = LayerLayout::new(variables.clone(), bindings).unwrap();
    let r = Request::new(
        &[
            BraggQuantity::Transmittance(WavelengthId(0)),
            BraggQuantity::Reflectance(WavelengthId(999)),
        ],
        Order::First,
    );
    let mut provider = bragg::Bragg::default();
    let report = evaluate(
        &layout.variables,
        &[0.],
        &r,
        |x, _bound| layout.map(x, r.order()),
        &mut provider,
    )
    .unwrap();
    assert!(
        report
            .quantity(&BraggQuantity::Transmittance(WavelengthId(0)))
            .unwrap()
            .gradient_values()
            .is_ok()
    );
    assert_eq!(
        report
            .quantity(&BraggQuantity::Reflectance(WavelengthId(999)))
            .unwrap_err()
            .kind(),
        FailureKind::MissingQuantity
    );
    assert!(LayerLayout::new(variables, vec![ThicknessBinding::Variable(9)]).is_err());
    assert!(LayerLayout::repeated(8, 3).is_err());
}
