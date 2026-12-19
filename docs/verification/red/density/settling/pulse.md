# Transparent pulse in an isotropic bath

This test isolates the radiation equations in a fixed, spherical
reservoir. It follows the [cloud infrared discrepancy](infrared.md).
Neither the test nor the cloud analysis changes the production equations.

## A characteristic with a known solution

Take uniform grey absorption, no scattering, gas at the external bath
temperature and zero fluid velocity. Initialize isotropic radiation
with excess over the bath, in units of the bath energy, given by

    b(r) = max(1 − 4 r²/R², 0)²

The excess along a ray is the initial excess at distance ct upstream
times exp(−τct/R), or zero when the ray comes from the boundary.
Here τ is the extinction depth through one radius R. Thus the central
excess vanishes for ct ≥ R/2. The entire first shell is free of excess
by ct = R on all tested grids. The initial flux is zero. Its initial
time derivative at R/4 follows from isotropic pressure P = E/3,

    ∂F/∂t = −c² ∂P/∂r = c² E_bath/R.

The exact result holds for a prescribed source at the bath temperature.
The thermal reservoir is fixed. Radiation reaching the exterior sees
no incoming perturbation.

## Assembled rows

[At initialization](pulse.csv), the default thin constraint requests
zero flux to numerical precision. The time-dependent momentum row,
selected by the existing flux_tie_hi = 0 option, gives 0.903846 times
the exact derivative on 8 shells and 0.999593 on 128. The two output
columns have different meanings. The first is F/c in units E_bath/n.
The second is the normalized flux derivative. No derivative is present
in the default fully thin flux equation.

[After a radius crossing](decay.csv), the default equations admit
an essentially stationary excess. With fixed thermal emission and pure
absorption, the angular sweep sees an isotropic source in equilibrium
with the external bath. Its H/J is zero, regardless of the excess
in the evolved energy. Zero flux then leaves only local absorption.
The backward-Euler candidate after N equal steps has retained fraction

    (1 + τ/N)^(−N).

At τ = 10⁻⁷ this is 0.9999999, compared with the exact value zero.
Even infinitely fine timesteps would leave exp(−τ). This is a closure
error in this limit. The test substitutes the candidate into every
assembled radiation row at every step. It does not use a nonlinear
solver to discover the candidate. On 8, 32 and 128 shells with 1, 8
or 64 steps and τ of 10⁻⁴, 10⁻⁷ and 10⁻¹⁰, the largest dimensionless
energy residual is 7.04 × 10⁻¹⁶ or smaller. Normalize the energy rows
by bath energy in each cell divided by dt, the interior flux rows by
face area times bath energy density, and the boundary flux rows by
c times bath energy density. Both residual columns report maxima.

## Restoring the time-dependent momentum equation

[The independent tridiagonal solution](momentum.csv) uses the same
frozen sphere and τ = 10⁻⁷. Eliminate face fluxes from the existing
backward-Euler radiation momentum and energy equations, then substitute
the resulting energy and flux into the original Titan residuals. Every
normalized radiation residual is below 10⁻¹⁵. This comparison exercises
the equations without Newton iterations. It uses first-order backward
Euler for a transparent linear problem, separate from the coupled
TR-BDF2 run. The error is in transport even with the discrete equations
satisfied.

| Shells | Steps per R/c | Excess at ct/R = 0.5 | Excess at ct/R = 1 |
|---:|---:|---:|---:|
| 16 | 64 | −0.3682 | −0.04812 |
| 32 | 128 | −0.4165 | +0.02628 |
| 64 | 256 | −0.4328 | +0.00959 |
| 128 | 512 | −0.4391 | +0.00026 |

The first-shell energy falls **below** the bath. This cannot occur for
the exact nonnegative excess on every characteristic. The small final
error at the finest resolution would conceal this earlier failure.

For a uniform isotropic source and matching bath the stationary angular
closure remains f = 1/3. The moment system then propagates a damped
spherical wave at c/√3. For a radial initial perturbation b and zero
initial flux, multiply the excess by r and remove uniform absorption.
The resulting one-dimensional wave has odd initial displacement r b(r).
At the centre its limiting excess is

    exp(−τct/R) [b(s) + s b′(s)],   s = ct/√3.

At ct/R = 1/2 this is −(4/9) exp(−τ/2), consistent with the trend.
The angular distribution of the actual propagating pulse cannot be
recovered from the stationary source alone. Switching off the flux
constraint would not resolve this error. The production configurations
remain unchanged.

## Reproduction

Use the [same Julia environment](README.md). The test records the
known failures separately from the analytic targets. Revision of either
closure should revisit the corresponding characterization.

```sh
set -eu
p=docs/verification/red/density/settling
run_julia() {
  julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" "$@"
}
run_julia test/test_cloud_ir_pulse.jl
run_julia test/test_thin_flux.jl
run_julia scripts/cloud_ir_pulse.jl | cmp - "$p/pulse.csv"
run_julia -e 'include("scripts/cloud_ir_pulse.jl");decay_report()' | cmp - "$p/decay.csv"
run_julia scripts/cloud_ir_momentum.jl | cmp - "$p/momentum.csv"
```

See the [time-dependent angular comparison](rays/README.md) for pulse
refinement and offline sweeps through the two saved cloud histories.
