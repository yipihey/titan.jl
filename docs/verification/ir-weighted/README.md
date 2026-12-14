# Sharing infrared streaming in proportion to intensity

This branch tests an alternative to the [additive correction](../ir-projection/README.md)
on the same fixed spherical mesh. Keep it experimental. There is no
change to initial conditions, materials, radiation groups, line treatments,
optical depth weights or convergence tolerances.

## What the solver advances

Write I for an angular half-chord mean in 4πI/c units, including
the incident bath. Its shell average is J. The ray solution transports
power Lᵣ. The implicit energy equation uses the lab-frame power L
including advection, pressure work and the bath frequency correction.
With h = c θ Δt and extinction χ per length, each shell needs the
following correction to the storage predicted by the ray sweep

```
δ = [(Lᵣ − L)outer − (Lᵣ − L)inner] / [c V (χ + 1/h)].
```

Use δ I/J as the increment for each direction. Its average is δ.
This replaces the angular mean of the streaming term with the
conserved flux divergence while preserving the normalized angular
distribution. It is a numerical closure assumption. In particular
it does not tell us which directions would carry the difference
in power in an angularly resolved calculation.

* The Eddington factor K/J is invariant under this common scaling.
  Compute it from the formal sweep during the nonlinear solve,
  differentiating the same sweep for Newton products. Reuse the
  snapshot formula. No iteration on the scaling factor is needed.
* Update only trial history. Apply increments to departures from the
  bath with their existing rounding tails. Total intensities weight
  the update, including when the departure is negative.
* If J or J + δ is nonpositive or nonfinite, the required distribution
  is undefined or inadmissible. Return a failed trial through the stage
  rejection path. A prescribed positive bath is already required.
  No intensity floor is used. The usual test of individual intensities
  after extrapolation still applies. Fictitious BDF history is not
  a physical endpoint.
* The weighting preserves nonnegativity for an admissible ray sweep
  and positive corrected mean in exact arithmetic. It does not make
  negative incoming data physical, prevent all midpoint extrapolation
  failures or prove flux accuracy. Here the independently evolved
  scalar energy is never substituted for the integrated angular mean.

## Prescribed source checks

The [compact source experiment](core.csv) uses 60 cases spanning
three total absorption depths, two contrasts, five meshes and
two flux settings. All saved means are positive. The smallest
intensity is 0.455 in bath units. The additive trial on the same
grid produced negative intensities in ten cases. This comparison
isolates a failure mode that neither a small energy residual nor
agreement of one flux at half radius could exclude.

The [backward Euler test](front.csv) carries history across 280
outputs for abrupt illumination by the bright core. The least
intensity is 0.511 bath units. The largest storage discrepancy is
3.78e−13 bath units. The [reference experiment](../ir-projection/README.md#repeated-angular-history-and-arrival-time)
describes the independent path integral and physical arrival time.
The incident energy, thermal emission, absorption, radial grid and
elapsed time are fixed. This is a frozen gas test.

## Reproduce

Use the Run 56 Julia 1.12.6 environment. Limit BLAS, Accelerate and
Julia to one thread. From this checkout use fresh output paths.

```sh
set -eu
out=$(mktemp -d)
b=docs/verification/ir-weighted
probe() {
  julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. "$@"
}
probe scripts/ir_sphere.jl core > "$out/core.csv"
probe scripts/ir_front.jl > "$out/front.csv"
cmp "$out/core.csv" "$b/core.csv"
cmp "$out/front.csv" "$b/front.csv"
probe test/test_ir_projection.jl
probe test/test_transient_ir.jl
probe test/test_opaque_ir.jl
probe test/test_boundary_pressure.jl
```
