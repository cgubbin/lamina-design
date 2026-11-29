//! Downstream two-mode planar coupler benchmark using lamina-mode.
use lamina_core::{AnalyticalMaterialStack, Constant, Polarisation, Scatter2, Stack};
use lamina_mode::*;
use lamina_units::Length;
use std::f64::consts::{PI, TAU};

const WIDTH: f64 = 0.2;
const GAP: f64 = 0.55;
const EXIT_GAP: f64 = 0.4;
const LENGTH: f64 = 14.0;

fn stack(gap: f64) -> AnalyticalMaterialStack<Complex> {
    Stack::from_analytical_materials(Constant::vacuum(), Constant::vacuum())
        .analytical_layer(Constant::dielectric(4.0), Length::centimetres(WIDTH))
        .analytical_layer(Constant::dielectric(1.21), Length::centimetres(gap))
        .analytical_layer(Constant::dielectric(4.0), Length::centimetres(WIDTH))
        .finalise()
}

fn window() -> GuidedWindow {
    GuidedWindow {
        wavelength: Length::centimetres(1.0),
        family: ModeFamily::Polarised(Polarisation::TransverseElectric),
        direction: GuidedDirection::Forward,
        abs_beta: [0.0, 15.0],
        cutoff_margin: 1e-8,
        phase_tolerance: 1e-11,
        max_subdivisions: 1000,
        refinement: Default::default(),
        assumption: AnalyticAssumption::CallerAssumedHolomorphicPoleFree,
    }
}

fn initial_basis() -> Result<GuidedBasis, String> {
    let basis = enumerate_guided_modes(stack(GAP), window()).map_err(|e| e.to_string())?;
    if basis.is_complete() && basis.modes.len() == 2 {
        Ok(basis)
    } else {
        Err(format!(
            "expected a counted two-mode basis: {:?}",
            basis.expected
        ))
    }
}

fn launch(basis: &GuidedBasis) -> Result<[Complex; 2], String> {
    let sample = |z: f64, _| {
        let u = (z - WIDTH / 2.0) / 0.18;
        let ey = Complex::from((-0.5 * u * u).exp());
        let hx = -Complex::I * u * ey / (TAU * 0.18);
        let hz = 1.55 * ey;
        [Complex::ZERO, ey, Complex::ZERO, hx, Complex::ZERO, hz]
    };
    let result = project_guided_field(
        basis,
        0.0,
        GuidedProjectionInput {
            wavelength_cm: 1.0,
            support_cm: [-1.5, 1.5],
            interfaces_cm: &[],
            sample: &sample,
        },
        1e-8,
        Default::default(),
    )
    .map_err(|e| e.to_string())?;
    let solution = result
        .solution
        .ok_or("launch projection is rank-deficient")?;
    Ok([solution.coefficients[0], solution.coefficients[1]])
}

fn betas(basis: &GuidedBasis) -> [f64; 2] {
    std::array::from_fn(|i| basis.modes[i].physical_coordinate().re)
}

fn channel_powers([a, b]: [Complex; 2]) -> [f64; 2] {
    [(a + b).norm_sqr() / 2.0, (a - b).norm_sqr() / 2.0]
}

fn uniform(input: [Complex; 2], beta: [f64; 2], distance: f64) -> [Complex; 2] {
    std::array::from_fn(|i| input[i] * (Complex::I * beta[i] * distance).exp())
}

struct Sweep {
    output: [Complex; 2],
    uncoupled: [Complex; 2],
    local_steps: usize,
}

fn varying_gap(input: [Complex; 2], sections: usize) -> Result<Sweep, String> {
    let backend = Scatter2::new();
    let direction = GuidedPerturbation::thickness(3, 1).map_err(|e| format!("{e:?}"))?;
    let dx = LENGTH / sections as f64;
    let speed = (EXIT_GAP - GAP) / LENGTH;
    let mut previous_gap = GAP;
    let mut basis = initial_basis()?;
    let mut output = input;
    let mut uncoupled = input;
    let mut local_steps = 0;
    for section in 0..sections {
        let gap = GAP + speed * (section as f64 + 0.5) * dx;
        let result = track_guided_basis(
            &basis,
            GuidedTrackingStep {
                stack: stack(gap).into(),
                window: window(),
                perturbation: direction.clone(),
                increment: gap - previous_gap,
                registration: GuidedOverlapRegistration {
                    origins_cm: [0.0; 2],
                },
                minimum_overlap: 0.2,
                ambiguity_margin: 0.01,
            },
        )
        .map_err(|e| e.to_string())?;
        if !result.basis.is_complete()
            || result.basis.modes.len() != 2
            || result.matches.len() != 2
            || result.matches.iter().any(|m| m.source != m.destination)
        {
            return Err(format!(
                "the fixture lost its two resolved mode identities at gap {gap}"
            ));
        }
        local_steps += usize::from(result.used_local_correction);
        basis = result.basis;
        previous_gap = gap;

        let [a, b] = betas(&basis);
        let offset = 0.5 * (a - b);
        let result =
            guided_local_coupling_with(&backend, &basis, &direction, 1e-7, Default::default())
                .map_err(|e| e.to_string())?;
        let offdiag =
            -speed * result.coefficients[(0, 1)].ok_or("coupled subspace is unresolved")?;
        uncoupled = uniform(uncoupled, [a, b], dx);
        // Exponentiate the frozen midpoint generator iβ − gap_rate C.
        let frequency = offset.hypot(offdiag.norm());
        let phase = (Complex::I * (0.5 * (a + b) * dx)).exp();
        let (sine, cosine) = (frequency * dx).sin_cos();
        let scale = sine / frequency;
        let diagonal = Complex::I * offset;
        let [u, v] = output;
        output = [
            phase * (cosine * u + scale * (diagonal * u + offdiag * v)),
            phase * (cosine * v + scale * (-offdiag.conj() * u - diagonal * v)),
        ];
    }
    Ok(Sweep {
        output,
        uncoupled,
        local_steps,
    })
}

fn power(amplitudes: [Complex; 2]) -> f64 {
    amplitudes.iter().map(|a| a.norm_sqr()).sum()
}

fn distance(a: [Complex; 2], b: [Complex; 2]) -> f64 {
    (a[0] - b[0]).norm().hypot((a[1] - b[1]).norm())
}

fn main() -> Result<(), String> {
    let basis = initial_basis()?;
    let beta = betas(&basis);
    let input = launch(&basis)?;
    let transfer_length = PI / (beta[0] - beta[1]);
    let retained = power(input);
    let powers = |a| channel_powers(a).map(|p| p / retained);
    println!("β = {beta:?} cm⁻¹, nominal transfer length = {transfer_length:.9} cm");
    println!("Launch amplitudes: {input:?}, retained power = {retained:.9e} W/m");
    println!(
        "Uniform launch and transfer channel fractions: {:?} → {:?}",
        powers(input),
        powers(uniform(input, beta, transfer_length))
    );
    let mut previous = None;
    for sections in [4, 8, 16] {
        let sweep = varying_gap(input, sections)?;
        let difference = previous.map(|p| distance(p, sweep.output) / retained.sqrt());
        println!(
            "{sections} sections, {} local corrections, right fraction {:.9}, step difference {difference:?}, relative retained-power drift {:.3e}",
            sweep.local_steps,
            powers(sweep.output)[1],
            (power(sweep.output) / retained - 1.0).abs()
        );
        if sections == 16 {
            println!(
                "16 sections without local coupling, right fraction {:.9}",
                powers(sweep.uncoupled)[1]
            );
        }
        previous = Some(sweep.output);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn uniform_exchange_and_varying_gap_convergence() -> Result<(), String> {
        let basis = initial_basis()?;
        let beta = betas(&basis);
        let transfer = PI / (beta[0] - beta[1]);
        let ideal = [Complex::from(1.0 / std::f64::consts::SQRT_2); 2];
        for (fraction, expected) in [(0.0, 0.0), (0.5, 0.5), (1.0, 1.0), (2.0, 0.0)] {
            assert!(
                (channel_powers(uniform(ideal, beta, fraction * transfer))[1] - expected).abs()
                    < 1e-12
            );
        }
        let input = launch(&basis)?;
        let power_in = power(input);
        assert!(power_in > 0.0 && channel_powers(input)[0] / power_in > 0.9);
        let at_transfer = channel_powers(uniform(input, beta, transfer));
        assert!((at_transfer[1] - channel_powers(input)[0]).abs() < 1e-12 * power_in);
        let coarse = varying_gap(input, 4)?;
        let middle = varying_gap(input, 8)?;
        let fine = varying_gap(input, 16)?;
        for result in [&coarse, &middle, &fine] {
            assert!((power(result.output) / power_in - 1.0).abs() < 1e-12);
        }
        assert!((power(fine.uncoupled) / power_in - 1.0).abs() < 1e-12);
        assert!(fine.local_steps >= 8);
        let first = distance(coarse.output, middle.output);
        let second = distance(middle.output, fine.output);
        assert!(
            second < 0.35 * first,
            "step differences {first:e}, {second:e}"
        );
        assert!(distance(fine.output, fine.uncoupled) / power_in.sqrt() > 1e-3);
        Ok(())
    }
}
