# Does an illuminated sphere store newly emitted radiation?

Consider a unit sphere with c = 1, absorption depth τ through one
radius, no motion or scattering, and incoming intensity 1. Start
with intensity 1 throughout. Fix the gas so the source intensity
is 2 for t ≥ 0. Before a characteristic reaches the boundary, its
intensity is 2 − exp(−τt). All directions have the same intensity.

The first shell on any of these grids has outer radius ≤ 1/8. At
t = 1/2 no point in it has received a signal from the boundary.
Its exact excess above the bath is 1 − exp(−τ/2). Its initial
rate of increase is τ, with zero net flux. These two tests apply at
different times.

## Stationary angular flux

The [thin constraint](../../red/density/settling/pulse.md) uses the
stationary H/J to determine F/c from the evolving energy density.
At small r, the path to the boundary is 1 + rμ + O(r²). To first
order in r the stationary intensity is

    I(r,μ) = 2 − exp(−τ) + rμ τ exp(−τ).

Thus H/r tends to τ exp(−τ)/3, and J to 2 − exp(−τ). In units where
the initial energy density is one, the first shell's flux divergence
is 3(H/J)/r. Inserting this value into the energy row leaves the
following fraction of the correct initial storage rate as r tends to zero.

    1 − exp(−τ)/(2 − exp(−τ)) = 2τ + O(τ²)

For τ = 10⁻⁷, representative of the early cloud's radial IR optical
depth, only about two ten-millionths of the expected rate remain.
The [computed values](turnon.csv) converge to that limit. This is
a failure of the instantaneous flux assumption even when the angular
integrals are accurate. It can occur with constant opacity in a
uniform gas, without either convection or a hydrodynamic transient.

## Time-dependent comparison

The offline calculation carries forward the two half-chord means
in each shell and impact annulus. It subtracts the incident bath
analytically. At t = 1/2 the exact excess is 4.999999875 × 10⁻⁸.

| Shells | Steps per radius crossing | Fractional error in transient excess |
|---:|---:|---:|
| 8 | 32 | −3.44 × 10⁻³ |
| 16 | 64 | −1.71 × 10⁻⁴ |
| 32 | 128 | −9.63 × 10⁻⁷ |
| 64 | 256 | −2.70 × 10⁻¹⁰ |
| 128 | 512 | −9.77 × 10⁻¹¹ |

This comparison combines temporal and spatial refinement. The last
error is about the backward Euler error on a uniform source with no
boundary. The replay has prescribed matter and no velocity terms.
A coupled implementation would need to advance the angular history
consistently through the solver stages and roll it back on rejection.
A successful stationary test cannot establish this.

## Reproduce

Use the environment and one-thread settings in [the angular
comparison](README.md). The standalone test lists the failure of
the stationary rate explicitly as broken. The other checks cover the
derived stationary limit and the time-dependent response.

```sh
b=docs/verification/continuum/angular
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. \
  scripts/cloud_ir_turnon.jl | cmp - "$b/turnon.csv"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. \
  test/test_cloud_ir_turnon.jl
```
