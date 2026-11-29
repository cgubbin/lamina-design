#[path = "support/slab.rs"]
mod slab;
use lamina_design::{dense::*, *};
use slab::SlabQuantity;
type Request = lamina_design::Request<SlabQuantity>;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let request = Request::new(
        &[SlabQuantity::EffectiveIndex, SlabQuantity::Confinement],
        Order::First,
    );
    let mut provider = slab::Slab::default();
    let report = evaluate(
        &slab::variables(),
        &[0.],
        &request,
        |x, _bound| slab::map(x, request.order()),
        &mut provider,
    )?;
    let objective = slab::objective(&report, request.order())?;
    println!(
        "neff={}, confinement={}",
        report.quantity(&SlabQuantity::EffectiveIndex)?.value(),
        report.quantity(&SlabQuantity::Confinement)?.value()
    );
    println!(
        "objective={}, gradient={:?}, feasible={}",
        objective.value(),
        objective.gradient_values()?,
        slab::constraints(&report, request.order())?
            .iter()
            .all(|c| c.feasible())
    );
    Ok(())
}
