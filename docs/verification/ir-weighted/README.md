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

## Propagation with TR-BDF2

The [two-stage calculation](tr.csv) repeats this test with the
implicit midpoint and BDF2 endpoint. Use units R = c = 1. For the
linear transport operator L, constant source S, h = γ Δt/2 = c₂ Δt,
Z = (1+hL)⁻¹ and a = 2(1+B), eliminating the intermediate states gives

```
I_next = [a Z² − (a−1) Z] I_old + h [Z + a Z²] S.
```

Starting from zero excess, iterate this polynomial in Z. For each
power Zʲ multiplying h S, integrate exp(−x) xʲ⁻¹/(j−1)! along the
illuminated paths, with x = distance/h and the material attenuation
applied separately. This reference retains time discretization and
eliminates the mesh. The physical reference instead integrates to
the causal distance. The largest change between 16 and 32 quadrature
nodes was 2.81e−11 in flux units of c times the bath energy density.

At total depth 16, the first light from R/4 just reaches R/2 at
t = 1/4. The physical excess flux is still zero. These values compare
time integrators in the spatially continuous reference.

| Steps per crossing | Backward Euler | TR-BDF2 |
|---:|---:|---:|
| 4 | 0.01571 | 0.008261 |
| 8 | 0.01532 | 0.006111 |
| 16 | 0.01372 | 0.003953 |

Even the last TR-BDF2 result is 6.6% of the steady flux. The 256-shell
solver gives 0.004044 at that instant. At t = 1 and the same timestep,
the errors relative to the time-discrete reference are +10.10%, +2.50%
and +0.60% for 64, 128 and 256 shells. Coarser meshes are nonmonotonic.
All 280 outputs had positive intensities at the midpoint, extrapolated
physical TR stage and endpoint. The minimum was 0.0856 bath units.
The maximum midpoint or endpoint storage gap was 4.0e−13 bath units.
Positivity and small storage gaps still allow an early radiation signal.

## Coupled inflow and restart

The [moving gas test](transition.csv) uses homologous inflow and an
initial central excess in T⁴ on a fixed mesh. At each of five total
depths (0.08, 4, 8, 64 and 512) and three resolutions (8, 16 and 32),
advance three coupled steps. Restore the first checkpoint and repeat
the second step with a fresh solver workspace. All 15 restarted
states agreed exactly. Over the 45 endpoints the maximum scalar
versus angular storage gap was 1.69e−15 bath units. This test
does not establish flux accuracy in a collapsing cloud.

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
probe scripts/ir_tr_front.jl > "$out/tr.csv"
probe scripts/ir_transition.jl > "$out/transition.csv"
cmp "$out/core.csv" "$b/core.csv"
cmp "$out/front.csv" "$b/front.csv"
cmp "$out/tr.csv" "$b/tr.csv"
cmp "$out/transition.csv" "$b/transition.csv"
probe test/test_ir_projection.jl
probe test/test_transient_ir.jl
probe test/test_opaque_ir.jl
probe test/test_boundary_pressure.jl
```
