//! Internal scientific experiment worker used by co2_filter.py; no stable record protocol.
#[path = "support/bragg.rs"]
mod bragg;
use bragg::{BraggConfig, BraggQuantity, LayerLayout, ThicknessBinding, WavelengthId};
use lamina_design::{dense::*, *};
use lamina_units::{Length, LengthUnit};
use serde_json::{Value, json};
use std::io::{self, BufRead, Write};
fn bad(message: &str) -> Failure {
    Failure::new(FailureKind::InvalidInput, "CO2 example", message)
}
fn numbers(message: &Value, key: &str) -> Result<Vec<f64>, Failure> {
    message[key]
        .as_array()
        .ok_or_else(|| bad("missing numeric vector"))?
        .iter()
        .map(|value| {
            value
                .as_f64()
                .filter(|x| x.is_finite())
                .ok_or_else(|| bad("nonfinite number"))
        })
        .collect()
}
fn evaluate_message(message: &Value) -> Result<Value, Failure> {
    let wavelengths = numbers(message, "wavelength_um")?
        .into_iter()
        .map(Length::micrometres)
        .collect::<Vec<_>>();
    let indices = numbers(message, "indices")?;
    let fixed = numbers(message, "fixed_width_um")?;
    let free = message["free_layers"]
        .as_array()
        .ok_or_else(|| bad("missing free layers"))?
        .iter()
        .map(|i| {
            i.as_u64()
                .map(|i| i as usize)
                .ok_or_else(|| bad("invalid layer index"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let u = numbers(message, "u")?;
    let targets = numbers(message, "target")?;
    let weights = numbers(message, "weights")?;
    if fixed.len() != indices.len()
        || free.len() != u.len()
        || targets.len() != wavelengths.len()
        || weights.len() != wavelengths.len()
        || free.iter().any(|i| *i >= fixed.len())
        || free
            .iter()
            .copied()
            .collect::<std::collections::BTreeSet<_>>()
            .len()
            != free.len()
    {
        return Err(bad("inconsistent configuration dimensions"));
    }
    let variables = Variables::new(
        free.iter()
            .map(|i| Variable {
                name: format!("layer {i} thickness"),
                unit: VariableUnit::Length(LengthUnit::Micrometre),
                offset: 0.,
                scale: 1.,
                bounds: [Some(0.05), Some(3.)],
            })
            .collect(),
    )?;
    let bindings = (0..fixed.len())
        .map(|i| {
            free.iter().position(|j| *j == i).map_or(
                ThicknessBinding::Fixed(Length::micrometres(fixed[i])),
                ThicknessBinding::Variable,
            )
        })
        .collect();
    let layout = LayerLayout::new(variables, bindings)?;
    let mut provider = bragg::Bragg::new(BraggConfig {
        indices,
        wavelengths,
    })?;
    let keys = (0..targets.len())
        .map(|i| BraggQuantity::Transmittance(WavelengthId(i)))
        .collect::<Vec<_>>();
    let order = if message["derivatives"].as_bool().unwrap_or(true) {
        Order::First
    } else {
        Order::Value
    };
    let request = Request::new(&keys, order);
    let report = evaluate(
        &layout.variables,
        &u,
        &request,
        |x, _bound| layout.map(x, order),
        &mut provider,
    )?;
    let terms = keys
        .iter()
        .zip(&targets)
        .zip(&weights)
        .map(|((key, target), weight)| (*key, *target, *weight))
        .collect::<Vec<_>>();
    let objective = bragg::spectral_error(&report, &terms, order)?;
    let transmission = keys
        .iter()
        .map(|key| report.quantity(key).map(|q| q.value()))
        .collect::<Result<Vec<_>, _>>()?;
    let gradient = if order == Order::First {
        Some(objective.gradient_values()?)
    } else {
        None
    };
    Ok(
        json!({"objective":objective.value(),"gradient":gradient,"transmission":transmission,"in_bounds":report.variables().iter().all(|v|v.in_bounds()),"core_calls":provider.solver_calls}),
    )
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let stdin = io::stdin();
    let mut stdout = io::stdout().lock();
    for line in stdin.lock().lines() {
        let line = line?;
        let response = match serde_json::from_str::<Value>(&line) {
            Ok(value) => match evaluate_message(&value) {
                Ok(out) => out,
                Err(error) => json!({"error":error.to_string()}),
            },
            Err(error) => json!({"error":error.to_string()}),
        };
        writeln!(stdout, "{response}")?;
        stdout.flush()?;
    }
    Ok(())
}
