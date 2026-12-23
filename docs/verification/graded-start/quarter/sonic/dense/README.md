# Pressure support and the sonic crossing in the dense core

The [moving-frame comparison](jump/README.md) tests whether the
sonic marker tracks a thin gas discontinuity.

The [history](history.csv) checks the archived protostar and shock
criteria on 123 accepted states. All have a dense, slow central region
and satisfy the protostar flag. The shock radius is reported in 37/38
coarse states, 29/29 intermediate states and 0/56 fine states. These
counts describe distinct intervals of adaptive steps. They are not
time fractions.

## What the shock search sees

Compare the first recorded crossing of log₁₀(ρ_c/m_H) = 22.6 in each
window (number density in cm⁻³). These are nearby central densities,
not equal times. All radii are in solar units. The slow edge uses the
legacy Mach 0.25 and density test. The search stops six faces beyond it.

| Run / step | ρ_c (g/cm³) | Slow edge | Search limit | First inward sonic face | Velocity change / sound speed | Shock reported |
|---|---:|---:|---:|---:|---:|---|
| 106 / 673 | 0.06816 | 0.515 | 2.425 | 0.666 | 0.481 | No |
| 107 / 662 | 0.06793 | 0.452 | 0.982 | 0.758 | 1.112 | Yes |
| 108 / 689 | 0.06688 | 0.482 | 0.711 | 0.758 | 0.993 | No |

Run 106 falls below the 0.5 velocity threshold. Runs 107 and 108
locate the crossing at the same physical face, but only Run 107
includes it in the search. In Run 108 the crossing stays 7–12 faces
outside the slow edge. At step 696 the full change is 1.295 sound
speeds, with 0.473 across the last face interval. The adjacent density
ratio is 1.742 and the temperature ratio is 1.576. The gas accelerates
across several zones. A broader search alone cannot establish a shock.
That requires checking the mass, momentum and energy fluxes in the
moving front frame and their behavior under refinement.

## What supports the core

The Mach 0.1 core is a separate velocity criterion. Sum acceleration
times dual mass times face radius over faces with both adjacent shells
inside this core. Normalize by the magnitude of the inward gravity
moment. Pressure exceeds gravity by 2.8–3.7% on the fine grid.
At step 696 the terms are gravity −1, pressure +1.02982, advection
−0.01676, viscosity −0.00060 and radiation +4.80e−8. Net momentum
change is +0.01246 in these units. The absolute moment sums the
magnitudes before any cancellation across faces.

In a fixed grid, acceleration of the gas and change of momentum
per unit dual mass differ. Over the preceding step the velocity
contribution was +0.02285 and mass loading contributed −0.01096
using the same endpoint normalization. Their sum approximates the
endpoint net because these are interval differences. The central
density still grows at 0.182 log units per local free-fall time.
Near pressure support is compatible with ongoing accretion. The slow
core mass alone is insufficient evidence for hydrostatic equilibrium.

## Records and reproduction

See the [parent definitions](../README.md). The reported field records
a finite solver shock radius. The sonic scan uses the same sound speeds
and extends to the last interior face. The force audit reads Float32
explorer accelerations, checks the stored sum against the rounding
bound and compares the criteria and clocks against the worker history.
The density and mass rates are logarithmic changes per endpoint
free-fall time. Mass uses the same current core radius at both times.

Use original solvers 471c4992, c345dfc6 and 682e39d6, one Julia and
BLAS thread, and the archived tables. The first profile of each
window supplies the previous state for the rates. Omit Run 107
steps 1063–1064 from performance comparisons because the worker
yielded its CPU slot during profile extraction.

```sh
julia --project="$srcF" -t1 --startup-file=no --compiled-modules=existing scripts/graded_surface.jl "$LIT" "$F" "$f" 635 673
julia --project="$srcJ" -t1 --startup-file=no --compiled-modules=existing scripts/graded_surface.jl "$LIT" "$J" "$j" 633 662
julia --project="$srcQ" -t1 --startup-file=no --compiled-modules=existing scripts/graded_surface.jl "$LIT" "$Q" "$q" 640 696
python3 -B scripts/graded_surface_events.py --history "$F" "$f" "$J" "$j" "$Q" "$q" > history.csv
python3 -B -m unittest test.test_graded_surface
```
