# Planar directional-coupler benchmark

The benchmark uses two 0.2 cm dielectric guiding layers with relative permittivity 4, a gap medium with relative permittivity 1.21, and vacuum exteriors. The vacuum wavelength is 1 cm. The launch is a registered TE Gaussian centred in the left core. The guided projector returns complex amplitudes for the two forward supermodes.

## Uniform section

At a gap of 0.55 cm the propagation constants are 9.975654902 and 9.911267579 cm⁻¹. Their split gives a full-transfer length of 48.792098814 cm and an exchange period of twice that length. The projected launch captures 6.394185442e−6 W/m in the two-mode basis. The left channel contains 99.99419% of that retained power at launch. At the transfer length the same fraction is in the right channel.

The channel readout uses the symmetric and antisymmetric combinations of the two supermode amplitudes in the left-interface phase gauge. These fractions describe the retained two-mode model. Radiation into modes outside the retained basis remains outside this benchmark.

## Varying gap

The gap decreases linearly from 0.55 to 0.40 cm over a 14 cm propagation length. The code tracks the ordered basis at each midpoint, obtains the local coupling per gap increment, and exponentiates the two-mode propagation generator over the section. The regression checks a reduction consistent with second-order midpoint refinement and retained-power conservation to 1e−12.

| Midpoint sections | Local root corrections | Right-channel power fraction | Relative amplitude change from previous grid |
| ---: | ---: | ---: | ---: |
| 4 | 4 | 0.522702782 | — |
| 8 | 8 | 0.524546091 | 1.854e−3 |
| 16 | 16 | 0.525007857 | 4.645e−4 |

The amplitude change dropped by a factor of 3.99 on refinement. In the 29 November 2026 integration replay, the maximum relative drift in retained power was 4.44e−16.
At 16 sections the right-channel fraction was 52.50079% with local coupling and 52.42626% with only the local propagation phases.

```sh
cargo run --locked --offline --example directional_coupler
cargo test --locked --offline --example directional_coupler
```
