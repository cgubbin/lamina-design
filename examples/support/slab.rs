#![allow(dead_code)] // Shared support APIs are exercised across different examples and integration tests.
use lamina_core::{Constant, FieldSampling, LayerSampling, Polarisation, Scatter2, Stack};
use lamina_design::{dense::*, *};
use lamina_mode::{
    AnalyticAssumption, ConstitutiveRate, FieldRecoverySettings, GuidedBasis, GuidedBetaError,
    GuidedDirection, GuidedObservationFrame, GuidedPerturbation, GuidedPowerError,
    GuidedPowerSensitivity, GuidedPowerSensitivityError, GuidedWindow, LocalDerivativeSettings,
    ModalProfile, ProfileNormalization, enumerate_guided_modes,
};
use lamina_units::{Length, LengthUnit};
use std::collections::BTreeMap;
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum SlabQuantity {
    EffectiveIndex,
    Confinement,
}
const WAVELENGTH_M: f64 = 1550e-9;
pub fn variables() -> Variables {
    Variables::new(vec![Variable {
        name: "slab width".into(),
        unit: VariableUnit::Length(lamina_units::LengthUnit::Nanometre),
        offset: 300.,
        scale: 20.,
        bounds: [Some(150.), Some(350.)],
    }])
    .unwrap()
}
pub fn map(x: &[Quantity], order: Order) -> Result<Vec<Quantity>, Failure> {
    affine(x, &[(0., Dimension::LENGTH)], &[vec![1.]], order)
}
pub fn coverage(expected: Option<usize>, found: usize, unresolved: bool) -> Result<(), Failure> {
    if unresolved || expected != Some(found) {
        return Err(Failure::new(
            FailureKind::Numerical,
            "guided discovery",
            "unresolved finite-window coverage",
        ));
    }
    if found == 0 {
        return Err(Failure::new(
            FailureKind::MissingMode,
            "guided discovery",
            "no mode in the requested eligible window",
        ));
    }
    if found != 1 {
        return Err(Failure::new(
            FailureKind::Unsupported,
            "guided identity",
            "this adapter requires one isolated TE mode",
        ));
    }
    Ok(())
}
#[derive(Debug)]
#[allow(dead_code)] // Retain both typed upstream failure payloads for callers.
pub enum RateFailure {
    Beta(GuidedBetaError),
    Power(GuidedPowerSensitivityError),
}
pub struct Slab {
    pub batches: usize,
    pub sampling_points: usize,
    pub exterior_settings: LocalDerivativeSettings,
    pub profile_settings: FieldRecoverySettings,
    pub last_power_failure: Option<GuidedPowerError>,
    pub last_basis: Option<GuidedBasis>,
    pub last_profile: Option<ModalProfile>,
    pub last_sensitivity: Option<GuidedPowerSensitivity>,
    pub last_rate_failure: Option<RateFailure>,
}
impl Default for Slab {
    fn default() -> Self {
        Self {
            batches: 0,
            sampling_points: 33,
            exterior_settings: Default::default(),
            profile_settings: Default::default(),
            last_power_failure: None,
            last_basis: None,
            last_profile: None,
            last_sensitivity: None,
            last_rate_failure: None,
        }
    }
}
impl Slab {
    fn solve(
        &mut self,
        width: f64,
        request: &BoundRequest<SlabQuantity>,
    ) -> Result<[Result<Quantity, Failure>; 2], Failure> {
        if !width.is_finite() || width <= 0. || self.sampling_points < 3 {
            return Err(Failure::new(
                FailureKind::InvalidInput,
                "slab geometry",
                "positive width and at least three samples required",
            ));
        }
        let k0 = std::f64::consts::TAU / (WAVELENGTH_M * 100.);
        let stack = Stack::from_analytical_materials(Constant::vacuum(), Constant::vacuum())
            .analytical_layer(
                Constant::dielectric(4.),
                Length::new(width, LengthUnit::Metre),
            )
            .finalise();
        let window = GuidedWindow {
            wavelength: Length::new(WAVELENGTH_M, LengthUnit::Metre),
            family: Polarisation::TransverseElectric.into(),
            direction: GuidedDirection::Forward,
            abs_beta: [0., 2.1 * k0],
            cutoff_margin: 1e-7,
            phase_tolerance: 1e-10,
            max_subdivisions: 1000,
            refinement: Default::default(),
            assumption: AnalyticAssumption::CallerAssumedHolomorphicPoleFree,
        };
        let basis = enumerate_guided_modes(stack, window).map_err(|e| {
            Failure::new(FailureKind::Numerical, "guided discovery", format!("{e:?}"))
        })?;
        let accepted = coverage(
            basis.expected,
            basis.modes.len(),
            !basis.unresolved.is_empty(),
        );
        self.last_basis = Some(basis);
        accepted?;
        let point = self.last_basis.as_ref().unwrap().modes[0].clone();
        let sampling = FieldSampling::new().layer(
            0,
            LayerSampling::uniform_with_boundaries(self.sampling_points, true, true),
        );
        let want_confinement = request.quantities().contains(&SlabQuantity::Confinement);
        let confinement = if want_confinement {
            match point.guided_power_profile_with(Scatter2::new(), &sampling, self.profile_settings)
            {
                Err(error) => {
                    let failure =
                        Failure::new(FailureKind::Numerical, "guided power", format!("{error:?}"));
                    self.last_power_failure = Some(error);
                    Err(failure)
                }
                Ok(profile) => {
                    let value = match &profile.normalization {
                        ProfileNormalization::GuidedPower(power) => Ok((power.seed_power_w_per_m
                            - power.seed_exterior_power_w_per_m.iter().sum::<f64>())
                            / power.seed_power_w_per_m),
                        _ => Err(Failure::new(
                            FailureKind::Unsupported,
                            "guided power",
                            "unexpected normalisation",
                        )),
                    };
                    self.last_profile = Some(profile);
                    value
                }
            }
        } else {
            Err(Failure::new(
                FailureKind::MissingQuantity,
                "guided power",
                "not requested",
            ))
        };
        let neff = point.physical_coordinate().re / k0;
        let mut rates = [
            Partial::unavailable("guided adapter", "not requested"),
            Partial::unavailable("guided adapter", "not requested"),
        ];
        if request.order() >= Order::First {
            // One metre of design parameter moves the right interface by 100 cm.
            let direction = GuidedPerturbation::new(
                "slab width",
                "m",
                vec![0., 100.],
                0.,
                vec![ConstitutiveRate::default(); 3],
            )
            .map_err(|e| {
                Failure::new(
                    FailureKind::InvalidInput,
                    "guided direction",
                    format!("{e:?}"),
                )
            })?;
            match point.guided_beta_sensitivity_with(
                &Scatter2::new(),
                &direction,
                self.exterior_settings,
                Default::default(),
            ) {
                Err(error) => {
                    let message = format!("{error:?}");
                    rates = [
                        Partial::unavailable("guided beta", &message),
                        Partial::unavailable("guided beta", &message),
                    ];
                    self.last_rate_failure = Some(RateFailure::Beta(error));
                }
                Ok(eigenvalue) => {
                    rates[0] = Partial::Known(eigenvalue.beta_rate.re / k0);
                    if want_confinement {
                        match eigenvalue.power_field_tangent_with(
                            &Scatter2::new(),
                            &sampling,
                            GuidedObservationFrame::MaterialAttached,
                            lamina_mode::Complex::new(1., 0.),
                        ) {
                            Err(error) => {
                                rates[1] = Partial::unavailable(
                                    "guided power tangent",
                                    &format!("{error:?}"),
                                );
                                self.last_rate_failure = Some(RateFailure::Power(error));
                            }
                            Ok(sensitivity) => {
                                let total = sensitivity
                                    .regional_power
                                    .iter()
                                    .map(|p| p.power_w_per_m)
                                    .sum::<f64>();
                                let total_rate = sensitivity
                                    .regional_power
                                    .iter()
                                    .map(|p| p.power_rate_w_per_m)
                                    .sum::<f64>();
                                let core = sensitivity.regional_power[1];
                                rates[1] = Partial::Known(
                                    (core.power_rate_w_per_m * total
                                        - core.power_w_per_m * total_rate)
                                        / (total * total),
                                );
                                self.last_sensitivity = Some(sensitivity);
                            }
                        }
                    }
                }
            }
        }
        let make = |value, rate| -> Result<Quantity, Failure> {
            let mut evidence = request.evidence("lamina-mode isolated TE0 adapter");
            evidence = evidence.with_detail(format!("finite-window count=1; lambda=1550 nm; width={width} m; neff=Re(beta)/k0, signed unit power, tails included; interface velocity 100 cm/m"));
            let mut q = Quantity::constant(
                value,
                Dimension::ONE,
                Space::Physical,
                1,
                request.order(),
                evidence,
            )?;
            if request.order() >= Order::First {
                q = q.with_gradient(vec![rate])?;
            }
            if request.order() == Order::Second {
                q = q.with_hessian(vec![vec![Partial::unavailable(
                    "guided adapter",
                    "modal Hessian not supplied",
                )]])?;
            }
            q.validate()?;
            Ok(q)
        };
        Ok([
            make(neff, rates[0].clone()),
            confinement.and_then(|value| make(value, rates[1].clone())),
        ])
    }
}
impl Provider for Slab {
    type Key = SlabQuantity;
    fn evaluate(
        &mut self,
        p: &[f64],
        request: &BoundRequest<SlabQuantity>,
    ) -> BTreeMap<SlabQuantity, Result<Quantity, Failure>> {
        self.batches += 1;
        self.last_power_failure = None;
        self.last_basis = None;
        self.last_profile = None;
        self.last_sensitivity = None;
        self.last_rate_failure = None;
        let result = if p.len() == 1 {
            self.solve(p[0], request)
        } else {
            Err(Failure::new(
                FailureKind::InvalidInput,
                "slab adapter",
                "one physical width required",
            ))
        };
        request
            .quantities()
            .iter()
            .map(|name| {
                let value = result
                    .as_ref()
                    .map_err(Clone::clone)
                    .and_then(|q| q[usize::from(*name == SlabQuantity::Confinement)].clone());
                (*name, value)
            })
            .collect()
    }
}
pub fn objective(report: &Report<SlabQuantity>, order: Order) -> Result<Quantity, Failure> {
    report
        .quantity(&SlabQuantity::EffectiveIndex)?
        .shift(-1.65, order)?
        .square()?
        .add(
            &report
                .quantity(&SlabQuantity::Confinement)?
                .shift(-0.8, order)?
                .square()?
                .scale(0.25)?,
        )
}
pub fn constraints(
    report: &Report<SlabQuantity>,
    order: Order,
) -> Result<Vec<Constraint>, Failure> {
    Ok(vec![
        upper_bound(
            &report.quantity(&SlabQuantity::Confinement)?.scale(-1.)?,
            -0.65,
            order,
        )?,
        upper_bound(&report.physical()[0].scale(-1.)?, -200e-9, order)?,
    ])
}
/// Independent symmetric even-TE dispersion, with analytic fields and numerical
/// Simpson quadrature in the core and both exponentially decaying exteriors.
#[allow(dead_code)] // Standalone reference exercised by the integration suite.
pub fn reference(width: f64, panels: usize) -> [f64; 2] {
    let k = std::f64::consts::TAU / WAVELENGTH_M;
    let v = k * width / 2. * 3_f64.sqrt();
    let mut lo = 0.;
    let mut hi = v.min(std::f64::consts::FRAC_PI_2 - 1e-12);
    for _ in 0..100 {
        let u = (lo + hi) / 2.;
        if u * u.tan() > (v * v - u * u).max(0.).sqrt() {
            hi = u;
        } else {
            lo = u;
        }
    }
    let u = (lo + hi) / 2.;
    let h = 2. * u / width;
    let beta = (4. * k * k - h * h).sqrt();
    let alpha = (beta * beta - k * k).sqrt();
    let simpson = |length: f64, panels: usize, f: &dyn Fn(f64) -> f64| {
        let step = length / panels as f64;
        (0..=panels)
            .map(|i| {
                f(i as f64 * step)
                    * if i == 0 || i == panels {
                        1.
                    } else if i % 2 == 0 {
                        2.
                    } else {
                        4.
                    }
            })
            .sum::<f64>()
            * step
            / 3.
    };
    let core = simpson(width, panels, &|z| (h * (z - width / 2.)).cos().powi(2));
    let tail = simpson(20. / alpha, panels * 8, &|z| {
        u.cos().powi(2) * (-2. * alpha * z).exp()
    });
    [beta / k, core / (core + 2. * tail)]
}
#[allow(dead_code)]
pub fn reference_objective(width: f64) -> f64 {
    let [n, c] = reference(width, 1024);
    (n - 1.65).powi(2) + 0.25 * (c - 0.8).powi(2)
}
