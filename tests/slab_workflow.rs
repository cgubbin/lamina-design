#[path = "../examples/support/slab.rs"]
mod slab;
use lamina_design::{dense::*, *};
use slab::SlabQuantity;
type Request = lamina_design::Request<SlabQuantity>;
type Report = lamina_design::dense::Report<SlabQuantity>;
fn run(u: f64, points: usize, order: Order) -> (Report, slab::Slab) {
    let request = Request::new(
        &[SlabQuantity::EffectiveIndex, SlabQuantity::Confinement],
        order,
    );
    let mut provider = slab::Slab {
        sampling_points: points,
        ..Default::default()
    };
    let report = evaluate(
        &slab::variables(),
        &[u],
        &request,
        |x, _bound| slab::map(x, request.order()),
        &mut provider,
    )
    .unwrap();
    (report, provider)
}
#[test]
fn isolated_slab_values_and_physical_rates_agree_with_independently_resolved_modes() {
    let (report, provider) = run(0., 33, Order::First);
    let reference = slab::reference(300e-9, 1024);
    let coarse = slab::reference(300e-9, 512);
    assert!((reference[1] - coarse[1]).abs() < 2e-10);
    for (name, expected) in [
        (SlabQuantity::EffectiveIndex, reference[0]),
        (SlabQuantity::Confinement, reference[1]),
    ] {
        assert!(
            (report.quantity(&name).unwrap().value() - expected).abs() < 2e-8,
            "{name:?}"
        );
    }
    assert!(provider.last_basis.as_ref().unwrap().is_complete());
    assert_eq!(provider.last_basis.as_ref().unwrap().modes.len(), 1);
    let objective = slab::objective(&report, Order::First).unwrap();
    let constraints = slab::constraints(&report, Order::First).unwrap();
    assert!(constraints.iter().all(|c| c.feasible()));
    let mut errors = vec![];
    for step in [1e-2, 3e-3, 1e-3, 3e-4] {
        let plus = 300e-9 + 20e-9 * step;
        let minus = 300e-9 - 20e-9 * step;
        let a = slab::reference(plus, 1024);
        let b = slab::reference(minus, 1024);
        let mut max_error = 0_f64;
        for (i, name) in [SlabQuantity::EffectiveIndex, SlabQuantity::Confinement]
            .into_iter()
            .enumerate()
        {
            let rate = (a[i] - b[i]) / (2. * step);
            max_error = max_error.max(
                (rate
                    - report.quantity(&name).unwrap().gradient()[0]
                        .number()
                        .unwrap())
                .abs(),
            );
        }
        let objective_rate =
            (slab::reference_objective(plus) - slab::reference_objective(minus)) / (2. * step);
        max_error =
            max_error.max((objective_rate - objective.gradient()[0].number().unwrap()).abs());
        let constraint_rate = -(a[1] - b[1]) / (2. * step);
        max_error = max_error.max(
            (constraint_rate - constraints[0].residual().gradient()[0].number().unwrap()).abs(),
        );
        errors.push(max_error);
    }
    assert!(errors[3] < 2e-8, "slab step errors {errors:?}");
    assert!(errors[3] < errors[0] / 20. || errors[0] < 1e-10);
    eprintln!("Slab value reference {reference:?}, step errors {errors:?}");
    let sensitivity = provider.last_sensitivity.as_ref().unwrap();
    let total_rate = sensitivity
        .regional_power
        .iter()
        .map(|p| p.power_rate_w_per_m)
        .sum::<f64>();
    assert!(total_rate.abs() < 1e-5);
}
#[test]
fn resampled_fields_keep_the_same_mode_and_confinement() {
    let (coarse, a) = run(0., 17, Order::First);
    let (fine, b) = run(0., 65, Order::First);
    assert!(
        (coarse.quantity(&SlabQuantity::Confinement).unwrap().value()
            - fine.quantity(&SlabQuantity::Confinement).unwrap().value())
        .abs()
            < 1e-12
    );
    let p = a.last_profile.as_ref().unwrap();
    let q = b.last_profile.as_ref().unwrap();
    let ey = p.fields.quantity().electric().y();
    let fine_ey = q.fields.quantity().electric().y();
    for (i, value) in ey.iter().enumerate() {
        assert!((*value - fine_ey[4 * i]).norm() < 1e-8 * value.norm().max(1.));
    }
    // Compare the gauge-aligned shape with independently solved analytic fields.
    let n = slab::reference(300e-9, 1024)[0];
    let k = std::f64::consts::TAU / 1550e-9;
    let h = k * (4. - n * n).sqrt();
    let centre = ey[ey.len() / 2];
    for (i, value) in ey.iter().enumerate() {
        let z = 300e-9 * i as f64 / (ey.len() - 1) as f64;
        assert!(
            (*value / centre - num_complex::Complex64::from((h * (z - 150e-9)).cos())).norm()
                < 2e-9
        );
    }
    let (bad, _) = run(-6., 17, Order::First);
    assert!(slab::objective(&bad, Order::First).is_ok());
    assert!(
        !slab::constraints(&bad, Order::First)
            .unwrap()
            .iter()
            .all(|c| c.feasible())
    );
}
#[test]
fn coverage_cutoff_and_missing_modes_are_distinct_from_constraint_feasibility() {
    assert_eq!(
        slab::coverage(None, 0, true).unwrap_err().kind(),
        FailureKind::Numerical
    );
    assert_eq!(
        slab::coverage(Some(0), 0, false).unwrap_err().kind(),
        FailureKind::MissingMode
    );
    assert_eq!(
        slab::coverage(Some(2), 2, false).unwrap_err().kind(),
        FailureKind::Unsupported
    );
    let (report, _) = run(0., 17, Order::Second);
    let q = report.quantity(&SlabQuantity::EffectiveIndex).unwrap();
    assert!(q.gradient()[0].number().is_some());
    assert!(q.hessian()[0][0].number().is_none());
}

#[test]
fn modal_cutoff_refusal_preserves_value_and_explicit_unavailable_rates() {
    let request = Request::new(
        &[SlabQuantity::EffectiveIndex, SlabQuantity::Confinement],
        Order::First,
    );
    let mut provider = slab::Slab {
        exterior_settings: lamina_mode::LocalDerivativeSettings {
            exterior_kappa_cutoff: 1e9,
            ..Default::default()
        },
        ..Default::default()
    };
    let report = evaluate(
        &slab::variables(),
        &[0.],
        &request,
        |x, _bound| slab::map(x, request.order()),
        &mut provider,
    )
    .unwrap();
    assert!(
        report
            .quantity(&SlabQuantity::EffectiveIndex)
            .unwrap()
            .value()
            .is_finite()
    );
    assert!(
        report
            .quantity(&SlabQuantity::EffectiveIndex)
            .unwrap()
            .gradient()[0]
            .number()
            .is_none()
    );
    assert!(matches!(
        provider.last_rate_failure,
        Some(slab::RateFailure::Beta(
            lamina_mode::GuidedBetaError::ExteriorCutoff { .. }
        ))
    ));
    let value_request = Request::new(
        &[SlabQuantity::EffectiveIndex, SlabQuantity::Confinement],
        Order::Value,
    );
    let report = evaluate(
        &slab::variables(),
        &[0.],
        &value_request,
        |x, _bound| slab::map(x, value_request.order()),
        &mut provider,
    )
    .unwrap();
    assert!(
        report
            .quantity(&SlabQuantity::Confinement)
            .unwrap()
            .value()
            .is_finite()
    );
    assert!(provider.last_rate_failure.is_none());
}

#[test]
fn field_failure_does_not_discard_effective_index_or_its_rate() {
    let request = Request::new(
        &[SlabQuantity::EffectiveIndex, SlabQuantity::Confinement],
        Order::First,
    );
    let mut provider = slab::Slab {
        profile_settings: lamina_mode::FieldRecoverySettings {
            amplitude: lamina_mode::Complex::new(0., 0.),
            ..Default::default()
        },
        ..Default::default()
    };
    let report = evaluate(
        &slab::variables(),
        &[0.],
        &request,
        |x, _bound| slab::map(x, request.order()),
        &mut provider,
    )
    .unwrap();
    assert!(
        report
            .quantity(&SlabQuantity::EffectiveIndex)
            .unwrap()
            .gradient_values()
            .is_ok()
    );
    assert_eq!(
        report
            .quantity(&SlabQuantity::Confinement)
            .unwrap_err()
            .source(),
        "guided power"
    );
    assert!(provider.last_power_failure.is_some());
    let neff_only = Request::new(&[SlabQuantity::EffectiveIndex], Order::First);
    let report = evaluate(
        &slab::variables(),
        &[0.],
        &neff_only,
        |x, _bound| slab::map(x, neff_only.order()),
        &mut provider,
    )
    .unwrap();
    assert!(
        report
            .quantity(&SlabQuantity::EffectiveIndex)
            .unwrap()
            .gradient_values()
            .is_ok()
    );
    assert!(provider.last_profile.is_none());
    assert!(provider.last_sensitivity.is_none());
    assert!(provider.last_power_failure.is_none());
}
