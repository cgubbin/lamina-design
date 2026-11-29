#![allow(dead_code)] // Shared support APIs are exercised across different examples and integration tests.
use lamina_core::{
    Constant, CoordinateInput, Coordinates, DifferentiableMaterialStack, FiniteLayerIndex,
    InPlaneCoordinate, IncidentSide, Parameter, Polarisation, RealAxisEvaluator, Scatter2,
    SpectralCoordinate, Stack,
};
use lamina_design::{dense::*, *};
use lamina_units::{InverseLengthUnit, Length, LengthUnit};
use ndarray::arr0;
use num_complex::Complex64 as C;
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct WavelengthId(pub usize);
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum BraggQuantity {
    Reflectance(WavelengthId),
    Transmittance(WavelengthId),
}
pub const WAVELENGTHS: [f64; 5] = [1350., 1450., 1550., 1650., 1750.];
#[derive(Clone, Debug)]
pub struct BraggConfig {
    pub indices: Vec<f64>,
    pub wavelengths: Vec<Length<f64>>,
}
impl BraggConfig {
    pub fn alternating(
        periods: usize,
        indices: [f64; 2],
        wavelengths: Vec<Length<f64>>,
    ) -> Result<Self, Failure> {
        let count = periods.checked_mul(2).ok_or_else(|| {
            Failure::new(
                FailureKind::InvalidInput,
                "Bragg configuration",
                "layer count overflow",
            )
        })?;
        let config = Self {
            indices: (0..count).map(|i| indices[i % 2]).collect(),
            wavelengths,
        };
        config.validate()?;
        Ok(config)
    }
    pub fn validate(&self) -> Result<(), Failure> {
        if self.indices.is_empty()
            || self.wavelengths.is_empty()
            || self.indices.iter().any(|n| !n.is_finite() || *n <= 0.)
            || self
                .wavelengths
                .iter()
                .any(|l| !l.as_centimetres().is_finite() || l.as_centimetres() <= 0.)
        {
            return Err(Failure::new(
                FailureKind::InvalidInput,
                "Bragg configuration",
                "positive indices, wavelengths and nonempty stack required",
            ));
        }
        Ok(())
    }
    pub fn keys(&self) -> Vec<BraggQuantity> {
        (0..self.wavelengths.len())
            .flat_map(|i| {
                [
                    BraggQuantity::Reflectance(WavelengthId(i)),
                    BraggQuantity::Transmittance(WavelengthId(i)),
                ]
            })
            .collect()
    }
}
impl Default for BraggConfig {
    fn default() -> Self {
        Self::alternating(4, [2., 1.45], WAVELENGTHS.map(Length::nanometres).to_vec()).unwrap()
    }
}
#[derive(Clone, Debug)]
pub enum ThicknessBinding {
    Fixed(Length<f64>),
    Variable(usize),
}
#[derive(Clone, Debug)]
pub struct LayerLayout {
    pub variables: Variables,
    pub bindings: Vec<ThicknessBinding>,
}
impl LayerLayout {
    pub fn new(variables: Variables, bindings: Vec<ThicknessBinding>) -> Result<Self, Failure> {
        if bindings.is_empty() {
            return Err(Failure::new(
                FailureKind::InvalidInput,
                "layer map",
                "empty layer map",
            ));
        }
        let mut used = vec![false; variables.ordered().len()];
        for binding in &bindings {
            match binding {
                ThicknessBinding::Variable(i) => {
                    if *i >= used.len()
                        || variables.ordered()[*i].unit.dimension() != Dimension::LENGTH
                    {
                        return Err(Failure::new(
                            FailureKind::InvalidInput,
                            "layer map",
                            "invalid length variable index",
                        ));
                    }
                    used[*i] = true;
                }
                ThicknessBinding::Fixed(length) => {
                    if !length.as_centimetres().is_finite() || length.as_centimetres() <= 0. {
                        return Err(Failure::new(
                            FailureKind::InvalidInput,
                            "layer map",
                            "fixed thickness must be positive",
                        ));
                    }
                }
            }
        }
        if used.iter().any(|u| !*u) {
            return Err(Failure::new(
                FailureKind::InvalidInput,
                "layer map",
                "unused design variable",
            ));
        }
        Ok(Self {
            variables,
            bindings,
        })
    }
    /// Repeat a variable motif. motif=2 shares a bilayer; motif=layers frees every layer.
    pub fn repeated(layers: usize, motif: usize) -> Result<Self, Failure> {
        if motif == 0 || layers == 0 || layers % motif != 0 {
            return Err(Failure::new(
                FailureKind::InvalidInput,
                "layer map",
                "motif must divide the layer count",
            ));
        }
        let variables = Variables::new(
            (0..motif)
                .map(|i| Variable {
                    name: format!("motif layer {i}"),
                    unit: VariableUnit::Length(LengthUnit::Nanometre),
                    offset: if i % 2 == 0 {
                        1550. / 8.
                    } else {
                        1550. / (4. * 1.45)
                    },
                    scale: 10.,
                    bounds: [Some(100.), Some(400.)],
                })
                .collect(),
        )?;
        Self::new(
            variables,
            (0..layers)
                .map(|i| ThicknessBinding::Variable(i % motif))
                .collect(),
        )
    }
    pub fn map(&self, x: &[Quantity], order: Order) -> Result<Vec<Quantity>, Failure> {
        if x.len() != self.variables.ordered().len() {
            return Err(Failure::new(
                FailureKind::InvalidInput,
                "layer map",
                "variable count mismatch",
            ));
        }
        let mut offsets = vec![];
        let mut weights = vec![];
        for binding in &self.bindings {
            let mut row = vec![0.; x.len()];
            let offset = match binding {
                ThicknessBinding::Fixed(length) => {
                    length.as_centimetres() / LengthUnit::Metre.scale_to_centimetres::<f64>()
                }
                ThicknessBinding::Variable(i) => {
                    if *i >= x.len() {
                        return Err(Failure::new(
                            FailureKind::InvalidInput,
                            "layer map",
                            "variable index changed",
                        ));
                    }
                    row[*i] = 1.;
                    0.
                }
            };
            offsets.push((offset, Dimension::LENGTH));
            weights.push(row);
        }
        affine(x, &offsets, &weights, order)
    }
}
pub fn variables() -> Variables {
    LayerLayout::repeated(8, 2).unwrap().variables
}
pub fn map(x: &[Quantity], order: Order) -> Result<Vec<Quantity>, Failure> {
    LayerLayout::repeated(8, 2)?.map(x, order)
}
fn input(wavelength: Length<f64>) -> Result<CoordinateInput<f64, ndarray::Ix0>, Failure> {
    CoordinateInput::intrinsic(
        Coordinates::new(
            SpectralCoordinate::VacuumWavelength(LengthUnit::Centimetre),
            InPlaneCoordinate::ParallelAngularWavenumber(InverseLengthUnit::PerCentimetre),
        ),
        arr0(wavelength.as_centimetres()),
        arr0(0.),
    )
    .map_err(|e| {
        Failure::new(
            FailureKind::InvalidInput,
            "core coordinates",
            format!("{e:?}"),
        )
    })
}
fn stack(p: &[f64], config: &BraggConfig) -> DifferentiableMaterialStack<C> {
    p.iter()
        .zip(&config.indices)
        .fold(
            Stack::from_differentiable_materials(Constant::vacuum(), Constant::vacuum()),
            |builder, (width, index)| {
                builder.differentiable_layer(
                    Constant::dielectric(index * index),
                    Length::new(*width, LengthUnit::Metre),
                )
            },
        )
        .finalise()
}
pub struct Bragg {
    pub batches: usize,
    pub solver_calls: usize,
    config: BraggConfig,
}
impl Bragg {
    pub fn new(config: BraggConfig) -> Result<Self, Failure> {
        config.validate()?;
        Ok(Self {
            batches: 0,
            solver_calls: 0,
            config,
        })
    }
    pub fn config(&self) -> &BraggConfig {
        &self.config
    }
}
impl Default for Bragg {
    fn default() -> Self {
        Self::new(BraggConfig::default()).unwrap()
    }
}
impl Bragg {
    fn scalar(
        &mut self,
        p: &[f64],
        request: &BoundRequest<BraggQuantity>,
    ) -> BTreeMap<BraggQuantity, Result<Quantity, Failure>> {
        let mut output = BTreeMap::new();
        if p.len() != self.config.indices.len() || p.iter().any(|x| !x.is_finite() || *x <= 0.) {
            for name in request.quantities() {
                output.insert(
                    *name,
                    Err(Failure::new(
                        FailureKind::InvalidInput,
                        "Bragg geometry",
                        "positive layer widths required",
                    )),
                );
            }
            return output;
        }
        let stack = stack(p, &self.config);
        let solver = RealAxisEvaluator::new(Scatter2::new());
        for (wave, wavelength) in self.config.wavelengths.iter().enumerate() {
            let names = [
                BraggQuantity::Reflectance(WavelengthId(wave)),
                BraggQuantity::Transmittance(WavelengthId(wave)),
            ];
            if !names.iter().any(|n| request.quantities().contains(n)) {
                continue;
            }
            self.solver_calls += 1;
            let base = input(*wavelength)
                .and_then(|input| {
                    solver
                        .evaluate(input, &stack, Polarisation::TransverseElectric)
                        .map_err(|e| {
                            Failure::new(FailureKind::Numerical, "Scatter2", format!("{e:?}"))
                        })
                })
                .and_then(|result| {
                    result
                        .power(IncidentSide::Left)
                        .map(|power| [power.reflectance()[()], power.transmittance()[()]])
                        .map_err(|e| {
                            Failure::new(FailureKind::Numerical, "Scatter2 power", format!("{e:?}"))
                        })
                });
            let values = match base {
                Ok(values) => values,
                Err(error) => {
                    for name in names {
                        if request.quantities().contains(&name) {
                            output.insert(name, Err(error.clone()));
                        }
                    }
                    continue;
                }
            };
            let mut gradients = [vec![], vec![]];
            if request.order() >= Order::First {
                for layer in 0..p.len() {
                    self.solver_calls += 1;
                    let rate = input(*wavelength)
                        .and_then(|input| {
                            solver
                                .evaluate_first(
                                    input,
                                    &stack,
                                    Polarisation::TransverseElectric,
                                    Parameter::LayerThickness(FiniteLayerIndex::new(layer)),
                                )
                                .map_err(|e| {
                                    Failure::new(
                                        FailureKind::Numerical,
                                        "core layer derivative",
                                        format!("{e:?}"),
                                    )
                                })
                        })
                        .and_then(|result| {
                            result
                                .power(IncidentSide::Left)
                                .map(|power| {
                                    [
                                        power.first().reflectance()[()],
                                        power.first().transmittance()[()],
                                    ]
                                })
                                .map_err(|e| {
                                    Failure::new(
                                        FailureKind::Numerical,
                                        "core power derivative",
                                        format!("{e:?}"),
                                    )
                                })
                        });
                    for (i, gradient) in gradients.iter_mut().enumerate() {
                        gradient.push(match &rate {
                            Ok(values) => Partial::Known(values[i]),
                            Err(e) => Partial::unavailable("core", &e.to_string()),
                        });
                    }
                }
            }
            for i in 0..2 {
                if request.quantities().contains(&names[i]) {
                    let mut evidence = request.evidence("Scatter2 repeated-layer adapter");
                    evidence = evidence.with_detail(format!(
                        "wavelength={wavelength:?}, layers={}, thickness derivatives per metre",
                        self.config.indices.len()
                    ));
                    let q = Quantity::constant(
                        values[i],
                        Dimension::ONE,
                        Space::Physical,
                        p.len(),
                        request.order(),
                        evidence,
                    )
                    .and_then(|mut q| {
                        if request.order() >= Order::First {
                            q = q.with_gradient(gradients[i].clone())?;
                        }
                        if request.order() == Order::Second {
                            q = q.with_hessian(vec![
                                vec![
                                    Partial::unavailable(
                                        "Bragg adapter",
                                        "electromagnetic Hessian not supplied"
                                    );
                                    p.len()
                                ];
                                p.len()
                            ])?;
                        }
                        q.validate()?;
                        Ok(q)
                    });
                    output.insert(names[i], q);
                }
            }
        }
        for key in request.quantities() {
            output.entry(*key).or_insert_with(|| {
                Err(Failure::new(
                    FailureKind::MissingQuantity,
                    "Bragg wavelength",
                    format!("{key:?} outside configured grid"),
                ))
            });
        }
        output
    }
}
impl Provider for Bragg {
    type Key = BraggQuantity;
    fn evaluate(
        &mut self,
        p: &[f64],
        request: &BoundRequest<BraggQuantity>,
    ) -> BTreeMap<BraggQuantity, Result<Quantity, Failure>> {
        self.batches += 1;
        self.batch(p, request)
            .unwrap_or_else(|_| self.scalar(p, request))
    }
}
impl Bragg {
    fn batch(
        &mut self,
        p: &[f64],
        request: &BoundRequest<BraggQuantity>,
    ) -> Result<BTreeMap<BraggQuantity, Result<Quantity, Failure>>, Failure> {
        if p.len() != self.config.indices.len() || p.iter().any(|x| !x.is_finite() || *x <= 0.) {
            return Err(Failure::new(
                FailureKind::InvalidInput,
                "Bragg geometry",
                "invalid widths",
            ));
        }
        let active = request
            .quantities()
            .iter()
            .map(|key| match key {
                BraggQuantity::Reflectance(i) | BraggQuantity::Transmittance(i) => i.0,
            })
            .filter(|i| *i < self.config.wavelengths.len())
            .collect::<std::collections::BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        let mut output = BTreeMap::new();
        if !active.is_empty() {
            let input = || {
                CoordinateInput::intrinsic(
                    Coordinates::new(
                        SpectralCoordinate::VacuumWavelength(LengthUnit::Centimetre),
                        InPlaneCoordinate::ParallelAngularWavenumber(
                            InverseLengthUnit::PerCentimetre,
                        ),
                    ),
                    ndarray::Array1::from_iter(
                        active
                            .iter()
                            .map(|i| self.config.wavelengths[*i].as_centimetres()),
                    ),
                    ndarray::Array1::zeros(active.len()),
                )
                .map_err(|e| {
                    Failure::new(
                        FailureKind::InvalidInput,
                        "Bragg batched coordinates",
                        format!("{e:?}"),
                    )
                })
            };
            let stack = stack(p, &self.config);
            let solver = RealAxisEvaluator::new(Scatter2::new());
            self.solver_calls += 1;
            let base = solver
                .evaluate(input()?, &stack, Polarisation::TransverseElectric)
                .map_err(|e| {
                    Failure::new(FailureKind::Numerical, "Scatter2 batch", format!("{e:?}"))
                })?;
            let power = base.power(IncidentSide::Left).map_err(|e| {
                Failure::new(
                    FailureKind::Numerical,
                    "Scatter2 batch power",
                    format!("{e:?}"),
                )
            })?;
            let values = [power.reflectance().to_vec(), power.transmittance().to_vec()];
            let mut gradients = vec![vec![vec![]; active.len()]; 2];
            if request.order() >= Order::First {
                for layer in 0..p.len() {
                    self.solver_calls += 1;
                    let result = solver
                        .evaluate_first(
                            input()?,
                            &stack,
                            Polarisation::TransverseElectric,
                            Parameter::LayerThickness(FiniteLayerIndex::new(layer)),
                        )
                        .map_err(|e| {
                            Failure::new(
                                FailureKind::Numerical,
                                "Scatter2 batch derivative",
                                format!("{e:?}"),
                            )
                        })?;
                    let power = result.power(IncidentSide::Left).map_err(|e| {
                        Failure::new(
                            FailureKind::Numerical,
                            "Scatter2 batch derivative power",
                            format!("{e:?}"),
                        )
                    })?;
                    let rate = [power.first().reflectance(), power.first().transmittance()];
                    for component in 0..2 {
                        for sample in 0..active.len() {
                            let value = rate[component][sample];
                            gradients[component][sample].push(if value.is_finite() {
                                Partial::Known(value)
                            } else {
                                Partial::unavailable("core batch derivative", "nonfinite partial")
                            });
                        }
                    }
                }
            }
            for (sample, index) in active.iter().enumerate() {
                for component in 0..2 {
                    let key = if component == 0 {
                        BraggQuantity::Reflectance(WavelengthId(*index))
                    } else {
                        BraggQuantity::Transmittance(WavelengthId(*index))
                    };
                    if !request.quantities().contains(&key) {
                        continue;
                    }
                    let mut evidence = request.evidence("Scatter2 wavelength batch");
                    evidence = evidence.with_detail(format!(
                        "wavelength={:?}, layers={}, thickness partials per metre",
                        self.config.wavelengths[*index],
                        p.len()
                    ));
                    let q = Quantity::constant(
                        values[component][sample],
                        Dimension::ONE,
                        Space::Physical,
                        p.len(),
                        request.order(),
                        evidence,
                    )
                    .and_then(|mut q| {
                        if request.order() >= Order::First {
                            q = q.with_gradient(gradients[component][sample].clone())?;
                        }
                        if request.order() == Order::Second {
                            q = q.with_hessian(vec![
                                vec![
                                    Partial::unavailable(
                                        "Bragg adapter",
                                        "electromagnetic Hessian not supplied"
                                    );
                                    p.len()
                                ];
                                p.len()
                            ])?;
                        }
                        q.validate()?;
                        Ok(q)
                    });
                    output.insert(key, q);
                }
            }
        }
        for key in request.quantities() {
            output.entry(*key).or_insert_with(|| {
                Err(Failure::new(
                    FailureKind::MissingQuantity,
                    "Bragg wavelength",
                    format!("{key:?} outside configured grid"),
                ))
            });
        }
        Ok(output)
    }
}
/// Generic caller-owned spectral least squares over typed quantities.
pub fn spectral_error(
    report: &Report<BraggQuantity>,
    targets: &[(BraggQuantity, f64, f64)],
    order: Order,
) -> Result<Quantity, Failure> {
    if targets.is_empty()
        || targets
            .iter()
            .any(|(_, target, weight)| !target.is_finite() || !weight.is_finite() || *weight < 0.)
    {
        return Err(Failure::new(
            FailureKind::InvalidInput,
            "spectral objective",
            "invalid target or weight",
        ));
    }
    let weight_sum = targets.iter().map(|(_, _, w)| w).sum::<f64>();
    if !weight_sum.is_finite() || weight_sum <= 0. {
        return Err(Failure::new(
            FailureKind::InvalidInput,
            "spectral objective",
            "positive finite total weight required",
        ));
    }
    let mut out: Option<Quantity> = None;
    for (key, target, weight) in targets {
        if *weight == 0. {
            continue;
        }
        let term = report
            .quantity(key)?
            .shift(-target, order)?
            .square()?
            .scale(weight / weight_sum)?;
        out = Some(match out {
            None => term,
            Some(q) => q.add(&term)?,
        });
    }
    Ok(out.unwrap())
}
pub fn objective(report: &Report<BraggQuantity>, order: Order) -> Result<Quantity, Failure> {
    spectral_error(
        report,
        &(0..WAVELENGTHS.len())
            .map(|i| (BraggQuantity::Reflectance(WavelengthId(i)), 0.95, 1.))
            .collect::<Vec<_>>(),
        order,
    )
}

pub fn fabrication(
    report: &Report<BraggQuantity>,
    order: Order,
) -> Result<Vec<Constraint>, Failure> {
    let mut constraints = vec![];
    for p in report.physical() {
        constraints.push(upper_bound(&p.scale(-1.)?, -180e-9, order)?);
    }
    let mut total = report.physical()[0].clone();
    for p in &report.physical()[1..] {
        total = total.add(p)?;
    }
    constraints.push(upper_bound(&total, 2e-6, order)?);
    Ok(constraints)
}
/// Independent characteristic-matrix reference for arbitrary layer thicknesses and indices.
#[allow(dead_code)]
pub fn reference_stack(config: &BraggConfig, widths_m: &[f64]) -> Vec<[f64; 2]> {
    config
        .wavelengths
        .iter()
        .map(|wavelength| {
            let mut matrix = [[C::from(1.), C::from(0.)], [C::from(0.), C::from(1.)]];
            let wavelength_m =
                wavelength.as_centimetres() / LengthUnit::Metre.scale_to_centimetres::<f64>();
            for (width, n) in widths_m.iter().zip(&config.indices) {
                let phase = std::f64::consts::TAU * n * width / wavelength_m;
                let local = [
                    [C::from(phase.cos()), -C::i() * phase.sin() / n],
                    [-C::i() * n * phase.sin(), C::from(phase.cos())],
                ];
                matrix = std::array::from_fn(|r| {
                    std::array::from_fn(|c| matrix[r][0] * local[0][c] + matrix[r][1] * local[1][c])
                });
            }
            let a = matrix[0][0] + matrix[0][1];
            let b = matrix[1][0] + matrix[1][1];
            let r = (a - b) / (a + b);
            let t = C::from(2.) / (a + b);
            [r.norm_sqr(), t.norm_sqr()]
        })
        .collect()
}
#[allow(dead_code)]
pub fn reference(u: &[f64]) -> Vec<[f64; 2]> {
    let d = [
        (1550. / 8. + 10. * u[0]) * 1e-9,
        (1550. / (4. * 1.45) + 10. * u[1]) * 1e-9,
    ];
    reference_stack(
        &BraggConfig::default(),
        &(0..8).map(|i| d[i % 2]).collect::<Vec<_>>(),
    )
}
#[allow(dead_code)]
pub fn reference_objective(u: &[f64]) -> f64 {
    reference(u)
        .iter()
        .map(|q| (q[0] - 0.95).powi(2))
        .sum::<f64>()
        / WAVELENGTHS.len() as f64
}
