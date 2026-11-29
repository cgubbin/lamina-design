# lamina-design

Solver-independent engineering design foundations for the Lamina ecosystem.
Ordered independent variables map to physical solver inputs, evaluated quantities,
objectives and constraint residuals. External optimisers consume the resulting
values and available derivatives.

The D04 public boundary is approved. This integration candidate exports variables,
requests, immutable evaluation contexts, value reports and optional action contracts.
`dense` provides small-problem scalar algebra/providers; examples and integration
tests import the public library. Final group acceptance, integration and release
remain separate gates. No electromagnetic adjoint solver is implemented here.

## Evaluation and derivatives

Each variable has a unique name, declared unit, offset, positive scale and optional
bounds. For normalised coordinates u, declared values are offset + scale*u.
Length conversion uses lamina-units LengthUnit and produces canonical design coordinates in metres. VariableUnit selects a dimensionless variable or an existing typed length unit; it has no independent conversion registry. Ordering is fixed at
construction, and normalised bounds are available in the same order. Out-of-bound
values are reported separately from numerical failure.

Affine maps support shared physical slots. Nonlinear maps supply their first and
second derivatives through differential quantities. For physical q and map p(u),

```text
grad_u q = J_p^T grad_p q
H_u q = J_p^T H_p q J_p + sum_a (grad_p q)_a H_u p_a
```

The map includes variable scaling and units once. Provider derivatives use
canonical physical-slot coordinates; returned objective and constraint derivatives
use the normalised independent vector. `Order::Value`, `First` and `Second` are
explicit requests. Components distinguish NotRequested, known values, declared structural
zeros and unavailable derivatives with causes. A numerical zero is not evidence
that an unavailable derivative can be discarded. No Hessian approximation is
silently substituted when full curvature is unavailable.

Provider quantity identities are associated Rust key types. BraggQuantity::Reflectance/Transmittance(WavelengthId) and SlabQuantity::EffectiveIndex/Confinement replace string lookup. Display labels remain separate. Requested typed keys are deduplicated and providers return one batch of individual
successes or failures. Objectives and constraints reuse those results. Failure of
a field quantity can leave an independently supported eigenvalue available.
Compatible evaluation IDs are required for composition. Evidence includes source
and numerical context; solver adapters retain richer solver-specific reports.
An evaluation ID is an association check, not a scientific certificate.

Constraint residuals are feasible when g<=0 for a successfully evaluated
constraint. Numerical failure remains an error. Available values may have
unavailable gradient entries. Optimiser export of such a gradient fails explicitly
while the value and individual availability remain inspectable.

## Repeated-layer Bragg reflector

Run `cargo run --example bragg_design` or `just run`.

The default demonstration uses four periods alternating n_H=2 and n_L=1.45 between vacuum ports. Two shared
thickness variables control all eight layers. BraggConfig accepts arbitrary positive lossless indices and typed wavelength grids. LayerLayout explicitly maps fixed thicknesses or variable indices to layers: repeated(16,2) shares one bilayer, repeated(16,4) repeats a two-bilayer supercell, and repeated(16,16) frees every layer. Larger stacks and arbitrary fixed/free subsets are supported. All these maps are checked against independent values, simultaneous perturbations and summed independent-layer gradients. Their quarter-wave offsets are
193.75 nm and 267.24137931 nm, with scale 10 nm per normalised variable.
The wavelength grid is 1350,1450,1550,1650,1750 nm. The objective is the mean
squared deviation of reflectance from 0.95. This is an evaluation example, not a
claim that the target or an optimum has been reached. Fabrication residuals impose
180 nm minimum layers and a 2 micrometre total-thickness cap.

The adapter uses core `Parameter::LayerThickness` on typed metre lengths. Core
therefore reports derivatives per metre; no additional cm-to-m derivative factor
is applied. The wavelength batch needs nine solver calls for ten quantities and all eight layer partials, compared with one call for values only. A failed batch falls back to isolated wavelength evaluation so independent successful quantities are preserved. Requested electromagnetic Hessians remain
explicitly unavailable in this initial slice.

`tests/bragg_workflow.rs` compares the response with independently multiplied
optical characteristic matrices. Shared-variable step sweeps change every
occurrence together and validate objective and fabrication derivatives.

## Isolated guided slab

Run `cargo run --example slab_design` or `just slab`.

A symmetric lossless TE0 slab has n_core=2, n_clad=1, wavelength 1550 nm and
width 300 nm, with scale 20 nm per normalised variable. Quantities are
Re(beta)/k0 and the core fraction of signed longitudinal power. The objective
combines squared effective-index and confinement targets. Constraints require
confinement at least 0.65 and width at least 200 nm.

Mode owns finite-window discovery, branch evidence, signed-power normalisation
and physical sensitivities. The adapter requires one isolated counted mode.
Its existing `GuidedPerturbation` uses interface velocities [0,100] cm per metre
of design-width change. No competing electromagnetic parameter representation is
introduced. Value-only requests avoid sensitivity operations. Derivative cutoff
refusals preserve the base values and typed source evidence.

The independent reference solves the even-slab dispersion equation and integrates
analytic fields over the core and both exterior tails. Step sweeps re-solve the
mode at each width. Sample refinements and gauge-aligned analytic fields provide
separate field checks. This fixture does not establish general multimode tracking,
lossy modal design, cutoff continuation or field-space completeness. Modal
Hessians are unavailable in this initial adapter.

## Verification

```sh
cargo test --all-targets --locked --offline
cargo clippy --all-targets --all-features --locked --offline -- -D warnings
cargo test --doc --locked --offline
```

The synthetic suite checks exact shared/nonlinear Jacobians and Hessians, unit
transformations, structural-zero versus unavailable paths, failures, request
ordering and evidence compatibility. Both physical references are independently
implemented in the example support modules and exercised by integration tests.
The manual ignored `composition_cost_and_provider_call_sample` test measures
algebra overhead and verifies one provider batch per evaluation. Timings depend
on the compilation profile and host.

lamina-units is the sole runtime dependency and the shared authority for physical
length conversions; its source is unchanged. Core/materials/mode are versioned
sibling development dependencies. The unused thiserror runtime dependency is
removed. Numerical array/complex adapters
are development dependencies. No optimisation algorithm or solver refactoring is
introduced by these foundations.

Licensed under MIT OR Apache-2.0.

## Dual-band CO2 optimisation demonstration

Build `cargo build --example co2_filter --profile release-test --locked`. The Python driver `examples/co2_filter.py` uses SciPy L-BFGS-B and the Rust design evaluator. Supply `--binary <built worker> --output <directory>`; an optional `--reference` selects the cached NIST JCAMP spectrum. NumPy and SciPy are required, with Matplotlib optional for `--plot-only`. The line-oriented worker is an internal experiment protocol, not a public serialised record schema.

The example fixes a 16-layer ideal lossless n=4/1.5 stack and compares 4,8,12,16 free thicknesses. Unfreed layers remain at the same chirped starting design. Bounds are 0.05–3 micrometres per layer. The target is the separately normalised, baseline-corrected NIST CO2 absorbance envelope in both main bands, smoothed with Gaussian sigma 12 cm^-1 and tapered at the selected band edges. The objective is mean-square target error with equal total weight per band and twice that weight outside the bands. Frequency/wavenumber weighting is explicit.

Each case uses three starts, common iteration/evaluation settings and a nested warm start from the previous result. Gradients are checked against independent characteristic matrices. Validation uses a separate 0.5 cm^-1 grid and offset core/reference samples. This is a local, budgeted optimisation demonstration with ideal constitutive models. It does not establish a global optimum, physical coating performance or continuous-frequency rejection. Narrow out-of-band leakage peaks remain, and iteration-limited outcomes are retained in the reports.

## Public API and derivative actions

```rust
use lamina_design::{BoundRequest, Request, Order, Variables, Variable, VariableUnit};
use lamina_design::dense::{evaluate, Provider, Quantity};
```

`Provider::evaluate` receives canonical physical slots and a `BoundRequest<Key>`.
`evaluate` accepts a map callback `|seeded_variables, bound_request| ...` so new
constants can use the same bound evidence. A reusable `Request` contains only
keys/order; every evaluation/seed creates a fresh opaque context containing the
actual normalised input vector and a copied variable configuration. Even two runs
at equal points have distinct evaluation identities. Cross-run/cached quantity
composition is rejected. Process-local IDs are not content hashes or release
provenance; solver/chart evidence remains adapter-owned. `EvaluationContext::new`
accepts immutable provenance associations for provider-owned action handles.

Numerical values, evidence identity, derivative arrays and report collections have
validated constructors and read-only accessors. `with_gradient`/`with_hessian`
consume a quantity and validate the replacement. Configuration `Variable` values
are copied into immutable `Variables`. Dimension exponents are length/time/mass;
canonical dimensions are metre/second/kilogram. Initial independent variable kinds
are dimensionless or shared typed lengths.

`Value`/`ValueReport<Key>` have no derivative arrays. `RealLinearisation` lets a
provider expose optional JVP/VJP/fixed-weight HVP operations on retained state
without materialising matrices. Input space/dimensions and output order are
explicit; independent action coordinates are normalised and dimensionless.
Default unsupported operations return typed failures. Complex solver cotangents
use `df = Re(g^H dx)` inside the owning adapter, not in real design coordinates.

`DenseLinearisation` explicitly adapts already-materialised dense quantities; it
is never an implicit fallback. `weighted_hvp(w,v)` computes the Hessian action of
`sum w_k q_k` with weights fixed. Nonlinear objectives additionally require
`J^T H_outer J v`, and nonlinear parameter maps require map-curvature terms.
No Gauss-Newton substitution is implied. Full electromagnetic Hessians remain
unavailable in the Bragg/slab examples; no reverse electromagnetic solver ships.
Dense lower-order quantities have an empty Hessian slice; `hessian_entry(i,j)`
returns `NotRequested` for unrequested second order. Requested unavailable
components retain diagnostic causes; contraction overflow is a typed failure.

Action implementations own capability/availability/finite-result checks and
basepoint invalidation. The dense adapter validates these checks for its inputs
and contractions. No automatic action-to-dense materialisation helper is supplied;
callers choose explicit small-problem dense construction and its memory cost.

`tests/public_api.rs` exercises same-request/different-input cached results,
immutable contexts, exact nonlinear JVP/VJP/HVP and outer curvature, unavailable
components/overflow, lower-order storage and a 4096-input matrix-free provider.

## Preserved directional-coupler benchmark

The original downstream [two-mode coupler](docs/directional-coupler-benchmark.md)
is maintained alongside the public foundation examples. Run
`cargo test --locked --offline --profile release-test --example directional_coupler`
and `cargo run --locked --offline --profile release-test --example directional_coupler`.
Its two-mode propagation, projection and convergence contract is unchanged; the
example uses current mode-family selection, explicit field-recovery settings and
conversion into the mode-owned physical stack. It does not demonstrate radiation
completeness or a reduced full-vector cross-section solver.
