# lamina-design

Differentiable engineering design for computational photonics.

[User guide](https://cgubbin.github.io/lamina-mode/packages/design/) · [Examples](https://cgubbin.github.io/lamina-mode/showcase/) · [Rust API](https://docs.rs/lamina-design/0.1.0/lamina_design/)

Compose named independent variables, units/scaling, physical parameterisations, typed quantities, objectives and constraints. Physical perturbation rates remain in core/mode; optimiser policy remains with the caller. Missing derivative components remain explicit.

```toml
[dependencies]
lamina-design = "=0.1.0"
```

Start with the [complete Bragg and guided-slab consumer examples](https://cgubbin.github.io/lamina-mode/tutorials/design/). They include shared/fixed/independent layer maps, wavelength-dependent objectives, fabrication constraints and first-order gradients. The examples evaluate designs; supply an external optimiser for updates.

## License

MIT OR Apache-2.0; see the repository license files.
