# How does the branch at 54c5d2d change heat flow in the cold shell?

**The sign depends on the pressure used for buoyancy. The size
depends strongly on the thermodynamic response.** The change of
flux formula alone leaves the two large exchanges nearly intact.
The full comparison gives much smaller fluxes and reverses both.
At the same time its heat capacity floor affects nearly every
face in the dilute histories. Do not import this package
of changes as a fix for the instability.

All comparisons are offline at recorded states. There is no feedback
to turbulent speeds, pressure, chemistry or radiation. The other
branch's actual simulation used a different grid and analytic H₂
cooling. Its precise launch revision is uncertain. See the [startup
comparison](../../red/startup/README.md). Here we isolate code from
commit `54c5d2dade4db21df02f5634d135235cf67123a9` using the
microphysics of each resolved-line calculation.

## Exchange at the actual speed

Flux in erg cm⁻² s⁻¹ is positive outward. Positive inner minus
outer temperature means the inner shell is hotter. The two cold
shell examples have opposite signs of temperature jump.

| Step and face | ΔT (K) | Original | Balance only | Full comparison | Restore evolved background |
|---|---:|---:|---:|---:|---:|
| [Red 37, 119](red/fluxes.csv) | +0.798 | −4.83e−8 | −3.98e−8 | +6.65e−16 | +1.81e−16 |
| [Run 58 at 93, 138](fine/fluxes.csv) | −212 | +7.27e−5 | +7.27e−5 | −1.03e−14 | +2.56e−16 |
| [Short trial 115, 113](short/fluxes.csv) | +603 | −1.34e−4 | −1.34e−4 | +1.05e−18 | −8.69e−20 |
| [Run 57 at 240, 16](dense/fluxes.csv) | +874 | +1.18e9 | +1.18e9 | +1.06e9 | +1.06e9 |

The heat-flux law and optical-depth weighting already appear in
parent `2cc0e3ef`. The relevant addition in `54c5d2d` is the Γ₁
floor. At Run 58 step 93 the flux with that floor removed is
−1.02940984e−14 and with it included is −1.02940983e−14.
The floor cannot account for the large difference here.

The sign can be traced directly to the buoyancy numerator
Δln ρ − Δln P / Γ₁. Here Δ is outer minus inner and Γ₁ is
the arithmetic mean of the two mapped indices. Keep this Γ₁
fixed while changing the pressure. The scale height is positive.

| Face | Δln ρ | Δln P / Γ₁ with branch pressure | Δln P / Γ₁ with evolved pressure | Numerator, branch → evolved |
|---|---:|---:|---:|---:|
| [Red 37, 119](red/selected.csv) | −0.004567 | −0.009505 | −0.005908 | +0.00494 → +0.00134 |
| [Run 58 at 93, 138](fine/selected.csv) | +0.0930 | +3.737 | +0.002292 | −3.644 → +0.0907 |
| [Short trial 115, 113](short/selected.csv) | −0.3733 | −4.748 | −0.01104 | +4.375 → −0.3623 |
| [Short trial 115, 114](short/selected.csv) | +0.02388 | +2.309 | +0.001186 | −2.285 → +0.0227 |
| [Run 57 at 240, 16](dense/selected.csv) | −0.56594 | −0.57399 | −0.57399 | +0.00805 → +0.00805 |

In the cold examples the evolved radiation stress dominates
the ambient pressure and varies little across the shell. Its
inclusion reduces the logarithmic pressure jump enough to reverse
the numerator on both sides of shell 114 and at face 138. This
does not establish which stress a displaced parcel experiences.
In particular the radiative force in the momentum equation and
the radiation response to displacement are separate questions.
The [uniform stress and momentum checks](stress/README.md) quantify
both effects in the same four histories. A spatially constant
pressure offset alone can reverse the sign in a transparent gas.
The independent check recovers the flux signs from the two
pressures and densities for all 19,020 positive-speed samples.

The [pressure impulse](../ir-response/red/README.md)
explains the local red reversal. The cold-shell failure happens in
the much earlier z = 19 initialization on a different history.
In particular no red history supplies the initial state at z = 19.

The [face evaluation](../../../../scripts/cloud_branch_faces.jl)
uses the same fixed grid, halo, gravity, opacity, chemistry Jacobian,
material state, group energies and turbulent speeds for each comparison.
The [pinned modules](../../../../scripts/compare54.jl) supply the
alternative linear response, eddy loss and flux functions. The
corresponding scalar face assembly is transcribed from that commit's
`src/hydro/Residuals.jl` lines 1554–1583 and 2129–2237.

* `native` reproduces the current flux and superadiabaticity exactly.
  `balance` changes only the contrast in the heat flux from
  S − 2Uw/a to Sw/(w + 2Ua) for positive speeds and the unit
  coefficients in these runs. `harmonic` replaces just the arithmetic
  mean density times mean temperature with the harmonic mean of ρT.
* `branch` uses the alternative response with radiation weight
  τ²/(1+τ²). Here τ uses radiative Rosseland extinction across the
  gas pressure scale height limited by radius. This changes the
  turnover frequency, explicit radiation derivatives, and **the
  pressure on each side of the buoyancy gradient**. It also changes
  the face velocity scale, enthalpy coefficient, temperature
  interpolation and flux law. Only the heat flux is compared. The
  alternative evolution of turbulent speed is outside this test.
* `raw` removes just the smooth Γ₁ floor at 0.8 from `branch`.
  `law` instead uses the unbounded first-law Γ₁ with the same
  photon weight. `evolved` keeps the alternative thermodynamics
  and floors and restores the original ambient pressure, gas plus
  evolved radial radiation stress, for the gradient and scale height.
* At each face the alternative smooths c_P and the mean of
  c_P δ/(δ²+10⁻¹²) above 1.5 P_gas/(ρT) with width 5% of that
  value. Both are tested **before** the smoothing. These particular
  constants and the Γ₁ smoothing come directly from the comparison
  branch. No evidence from this experiment establishes them as
  physical bounds.

| History | All interior face samples | Mean c_P below floor | Changes of buoyancy sign classification from Γ₁ floor |
|---|---:|---:|---:|
| [Red](red/summary.csv) | 2,985 | 2,985 | 5 |
| [Run 58](fine/summary.csv) | 12,276 | 12,239 | 201 |
| [Shorter replay](short/summary.csv) | 16,038 | 16,038 | 178 |
| [Run 57](dense/summary.csv) | 4,653 | 2,145 | 55 |

Here the classification is positive versus nonpositive drive,
including resting faces. The [previous floor test](../nested199/pulse/matched/longer/cold/README.md)
saw no sign changes on the shorter replay. That test used the
original parcel thermodynamics. Applying the same floor after
changing the radiation derivatives and pressure gives a different
answer. A small count of sign changes cannot establish the accuracy
of a heat flux. Very small signed speeds and gradients can also
affect counts.

## Time available for chemistry

There are two separate local linear calculations. For the first,
impose a small logarithmic temperature perturbation at fixed
pressure. For the second, prescribe a logarithmic density change
and impose de = P dρ/ρ². Eliminate density or temperature,
respectively, from the local reaction Jacobian. In either case the
species perturbation x obeys

    dx/dt = J x + b f(t)

The [tangent calculation](../../../../scripts/chemical_tangent.jl)
includes the same weighted radiation derivatives as the other
branch. The weight changes with background state and is held fixed
in each local derivative. This phenomenological optical-depth
weight has no calibration from the [formal transfer probe](../ir-response/README.md).
We integrate at fixed shell indices with zero initial composition
perturbation. The forcing is a unit offset or a ramp starting at
zero and normalized to unity at the measurement time. Interpolate
J and b linearly in time, exponentiate the augmented matrix at
subinterval midpoints, and retain chemical memory. The calculation
omits the advection of perturbations and any thermal or dynamical
feedback. These derivatives are local sensitivities to a prescribed
history. They cannot define a moving fluid element.

The [independent checks](../../../../scripts/branch_capacity.jl)
use 256-bit arithmetic. For periodic forcing solve
(iωI − J)x = b at the saved state using the weighted turnover
frequency. At zero speed this becomes the static response. The
adiabatic calculation also solves directly for temperature and species
at unit logarithmic compression. Outside equilibrium the identity
P/ρ² − e_ρ = T P_T/ρ² need not hold. The `gamma` column therefore
uses the first law through the complex derivative, prior to taking
the real part. Compare `gamma_check` and `eliminated` for the direct
and reduced high-precision systems.

The sampled windows give the following **shell and time pairs**.
The first state of each window starts the clock and is excluded
from the counts. Each finite column tests both forcings separately.

| History | Steps | Shells | Negative periodic c_P | Negative finite c_P (offset / ramp) | Largest 8 to 16 change in c_P |
|---|---|---|---:|---:|---:|
| [Red](red/periodic.csv) | 27–41 | 119–120 | 28/28 | 0 / 0 | [6.44e−10](red/accuracy.csv) |
| [Run 58](fine/periodic.csv) | 49–106 | 137–139 | 91/171 | 0 / 0 | [4.98e−5](fine/accuracy.csv) |
| [Shorter replay](short/periodic.csv) | 35–115 | 113–115 | 237/240 | 0 / 0 | [6.27e−7](short/accuracy.csv) |
| [Run 57](dense/periodic.csv) | 210–240 | 1, 2, 16, 17 | 0/120 | 0 / 0 | [2.24e−3](dense/accuracy.csv) |

In red shell 119 at step 37 the inverse angular frequency is
2.49 billion yr. Only 7,052 yr have elapsed in this window. The
periodic c_P is −5.35e9 erg g⁻¹ K⁻¹ while the frozen and
[finite responses](red/comparison.csv) are both +1.68e8 to three
significant figures. First-law Γ₁ changes from 0.611 (periodic)
to 1.667 (ramp). This large difference follows from the available
reaction time even with the radiation weight held to the same
prescription. At zero speed the static limit gives chemistry
unlimited time. There is no evidence that the background persists
that long.

In Run 58 at step 93 [both shells](fine/selected.csv) at face 138
have positive periodic c_P. Their mean 1.386e8 exceeds the nominal
floor of 1.050e8 erg g⁻¹ K⁻¹. Smoothing still changes the result
slightly. The harmonic average by itself reduces the native flux
to +6.28e−6 erg cm⁻² s⁻¹. Neither negative c_P nor harmonic
averaging alone explains this face.

### Does removing the floors suffice?

For adjacent sampled shells, insert the simultaneous c_P, δ and
Γ₁ from the frozen, offset or ramp calculation into the alternative
flux expression. Keep the same weighted pressure, harmonic ρT and
radiative loss formula. Use the mean of c_P/δ directly. No smoothing
or Γ₁ floor is applied here. A nonpositive input leaves a gap.
All inputs in these finite tests were positive.

| Face | Ramp flux (erg cm⁻² s⁻¹) | Faces carrying heat toward hotter gas / nonzero ramp fluxes over the window |
|---|---:|---:|
| [Red 37, 119](red/fluxes.csv) | −2.13e−18 | 8/12 |
| [Run 58 at 93, 138](fine/fluxes.csv) | −9.38e−15 | 4/87 |
| [Short trial 115, 113](short/fluxes.csv) | +1.08e−18 | 16/130 |
| [Run 57 at 240, 16](dense/fluxes.csv) | +1.05e9 | 1/3 |

The two large cold-shell exchanges reverse even without floors.
Dense face 16 retains 89% of its original flux in this test.
The red face still transports a minute amount toward hotter gas.
The sign of a convective flux relative to temperature alone cannot
diagnose instability in a stratified medium. These counts include
arbitrarily small nonzero values and sample only the faces with
two adjacent responses. A prediction for the coupled calculation
would also need the evolution of turbulent speed, radiative losses,
the actual parcel history and an energy budget.

### Numerical checks

* The periodic response in double precision and the independent
  high-precision calculation agree within 7.55e−12 in relative
  c_P and 1.90e−12 in absolute first-law Γ₁. The two high-precision
  compression solves round to identical Float64 Γ₁ in these data.
  A negative periodic c_P survives the independent solve.
* In [the convergence tables](dense/comparison.csv), `_toN` is
  the absolute difference from N/2 to N midpoint subintervals per
  accepted step, divided by the larger absolute value of the
  16-subinterval and frozen responses. The largest changes from
  8 to 16 over both forcings for Γ₁ and δ are 0.0161% and 0.129%.
  Refining this interpolation cannot resolve unsaved dynamics or
  uncertainty in the initial perturbation. The largest c_P change
  is 0.224% in the dense window.
* The [face check](../../../../test/check_branch_faces.py) reads
  the checkpoints, verifies shell temperatures, densities, radii
  and speeds and recovers the saved Float32 flux at every managed
  interior face. For the shorter trial it checks faces 113 and 114
  against the [independent reconstruction](../nested199/pulse/matched/longer/cold/faces.csv)
  at all 81 steps. It recomputes the weights, smooth floors and
  flux algebra. The [response check](../../../../test/check_branch_capacity.py)
  reconstructs gravity with the halo and checks the velocity scale
  and buoyancy. The 8 and 16 unit roundoff allowances account for
  operation order and use the absolute terms where cancellation
  occurs. Relative 1e−12 for the independently assembled geometry
  and absolute 1e−14 near zero drive allow for recomputing the halo
  and logarithms. These are checks on arithmetic only. The final
  reproduction also compares the saved tables byte for byte.

## How far could turbulence have travelled?

In the explorer select **Convection → Turbulent travel**. At a
fixed interior face integrate the magnitude of the stored 2w/ℓ
by trapezoids using the accepted timestep. A value of one is one
half mixing length. Tiny negative speed residuals contribute their
magnitude. The integral resets at the first frame of each run,
including a restarted child. Missing steps, invalid time increments
or a changed stored grid end the estimate. Float32 radii can hide
small grid changes.

At [Run 58 face 138](fine/travel.csv) the value from step 0 through
93 is 3.65669e−5 and through 106 is 3.66063e−5. At [Run 55 face
119](red/travel.csv) from 27 through 39 it is 4.86006e−6.
These estimates use the saved solver rates, which differ from
the alternative turnover frequency above. They measure neither
bulk gas motion nor travel along a single parcel. They also cannot
exclude faster motions between saved endpoints. The [reference
integration](../../../../test/check_parcel_travel.py) uses both
parts of each checkpoint clock as exact rational numbers and an
accurate floating-point sum of increments.

## Reproduce

Use Julia 1.12.6, Python 3.11 or later and the HDF5 tools.
See the [input locations and dependencies](../ir-response/README.md).
From the verification checkout export the following paths.

* `OUT` is a new directory. `TABLES` is the verified line and
  collision-induced absorption table root.
* `RED` is Run 55. `RED_SOLVER` is the unchanged
  `0757d84eff4e53f2986aaeebe3f0e2b902129bc6` project.
* `RUN` is Run 57, `FINE` is Run 58 and `TRIAL` contains the
  matched `trial-*.h5` files. The simulation project for these
  was `900a318fd088f438446b75e24b9234201407e903`.
* `FIX` is the `2ac3f0ee657227d3ec0dd5ed79012cb0ff04bd5f`
  project used to **evaluate** the z = 19 states. The original
  evaluator stopped on a zero-increment state mismatch after
  step 64 in Run 58 and after 240 in the Run 57 survey. The
  [numerical correction](../rounding/README.md) preserves the
  input fractions. The overlapping original face and zone tables
  agree exactly, including the complete shorter replay. Four
  production derivative tests remain unresolved for this solver.

The Git object for `54c5d2d` must be available locally. The
[reproduction script](reproduce.sh) runs the analytic tests, then
[collects](collect.jl) all four histories in two sequential
processes, one per solver project. It requires the original pinned
data and compares the resulting numerical tables to this directory.

```bash
ref=docs/verification/z19-density/branch-response
bash "$ref/reproduce.sh"
```

On this machine the sequential script took 268.36 s of wall time
and 255.73 s of user CPU time, with a maximum resident set of
2,636,382,208 bytes and 31 MiB of output. The measurements include
compilation, input checks and 256-bit reference calculations.
The two grouped evaluations reproduced all 28 numerical tables
and both travel histories byte for byte against independent runs.
The largest cumulative allocation was 42.49 GiB for the shorter
trial's matrix exponentials and response diagnostics. Most of that
memory was released and reused. These costs apply to offline
verification with no physical time advanced.

For each history `summary.csv` lists all interior face counts by
step and prescription. `below_gamma` and `below_law` count zones,
while `below_cp`, `below_q` and `changed_drive` count faces.
`selected.csv` contains the individual probes. `shells.csv` records
specific heating from the spherical flux divergence in erg g⁻¹ s⁻¹,
including the largest absolute value per prescription. The boundary
convective flux is zero. `periodic.csv` includes the initial sample.
`comparison.csv`, `accuracy.csv` and `fluxes.csv` use only nonzero
durations. The raw all-face and per-species tables are regenerated
under `OUT`.

For the optional mobile test use Chrome with Playwright, `BASE`
equal to the explorer root ending in a slash, and `PARENT` equal
to Run 54. The child needs its parent for the initial grid check.

```bash
PYTHONPATH=scripts python3 -B - "$RED" "$PARENT" <<'PY' | cmp - "$ref/red/face119.csv"
import csv, sys
from pathlib import Path
from cloud_enthalpy import snapshot, measure
child, parent = map(Path, sys.argv[1:])
rows = [dict(step=k, **measure(snapshot(child, k, initial_root=parent), 119))
        for k in range(37, 42)]
writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
writer.writeheader()
writer.writerows(rows)
PY
node test/explorer_enthalpy.cjs "${BASE}?run=run55&field=parcel_crossings" \
  "$ref/red/face119.csv" "" "$ref/red/travel.csv"
node test/explorer_enthalpy.cjs "${BASE}?run=run58&field=parcel_crossings" \
  "$ref/../ir-response/fine/face138.csv" "" "$ref/fine/travel.csv"
node test/explorer_hover.cjs "${BASE}?run=run58"
```
