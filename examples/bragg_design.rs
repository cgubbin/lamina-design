#[path = "support/bragg.rs"]
mod bragg;
use lamina_design::{dense::*, *};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let config = bragg::BraggConfig::default();
    let request = Request::new(&config.keys(), Order::First);
    let mut provider = bragg::Bragg::default();
    let report = evaluate(
        &bragg::variables(),
        &[0., 0.],
        &request,
        |x, _bound| bragg::map(x, request.order()),
        &mut provider,
    )?;
    let objective = bragg::objective(&report, request.order())?;
    println!(
        "Bragg mean-square reflectance error={}, gradient={:?}",
        objective.value(),
        objective.gradient_values()?
    );
    println!(
        "fabrication feasible={}, solver calls={}",
        bragg::fabrication(&report, request.order())?
            .iter()
            .all(|c| c.feasible()),
        provider.solver_calls
    );
    Ok(())
}
