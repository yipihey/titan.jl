# How much of a continuum residual survives the next stage?

The [timestep audit](accuracy/README.md) compares the solver's
curvature estimates with actual changes on halving the step. It
also distinguishes the H₂ reaction balance at the first stage's
material average from the abundance at its internal endpoint.

Step 1459 of the [combined trial](../README.md) has the largest
continuum residual relative to stored radiation in that trial. It
spans 13,076.75819581 s. These are steps in the experimental branch
from Run 100 step 1454. The original Run 100 uses a different clock
at step 1459.

[Step diagnostics](steps.csv) · [Affected shells](coupled.csv) ·
[Profile differences](profiles.csv) · [Mean and final IR flux](flux.csv) ·
[Flux differences](peak.csv) · [Gas and radiation extrema](limits.csv) ·
[Local response](response.csv) · [Weak bands](positivity.csv) ·
[Work and energy](work.csv) · [Timing](timing.csv)

## Results at the same physical time

The one-step replay reproduces all datasets and attributes in the
original checkpoint. Restarting from the first half-step reproduces
the uninterrupted two-step endpoint by the same HDF5 comparison.

| Equal steps | Peak gross ratio across steps | Maximum absolute frozen shift / stored energy | Shell 16 group 2 energy relative to four-step endpoint | Shell 16 temperature difference (K) |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0.6422 | 1.27 × 10⁻¹⁴ | −5.36 × 10⁻⁸ | −0.001278 |
| 2 | 0.2614 | 8.88 × 10⁻¹⁵ | −1.00 × 10⁻⁸ | −0.000239 |
| 4 | 0.1654 | 5.97 × 10⁻¹⁵ | reference | reference |

In shell 16, the full step has a group 2 absorption coefficient
relative to storage of 1.15 × 10¹⁷. The fractional frozen response
is +1.23 × 10⁻¹⁷ at the trapezoidal stage and +3.99 × 10⁻¹⁸ at the
endpoint. The gas residual there drops from 0.678 to 1.63 × 10⁻¹¹
of tolerance at the first stage in this diagnostic. All perturbed
energies stay positive. A masked group 6 value in shell 35 changes
by −12.3% from just 4.32 × 10⁻⁶⁹ erg cm⁻³. The small total response
does not guarantee relative accuracy in weak bands.

The coupled calculations show larger changes than the frozen
estimate. Maximum temperature differences decrease from 0.00353 K
to 0.00106 K on successive halvings. **IR flux remains unresolved.**
At face 33 the difference in time-averaged flux grows from
1.68 × 10⁴ to 3.08 × 10⁴ erg cm⁻² s⁻¹. The second difference is
4.96 × 10⁻⁵ of the finer profile’s maximum absolute flux and 15.4 times the bath scale.
The single interval gives no convergence order for this flux and
does not justify relaxing the production tolerances.

The [pulse analysis at face 33](pulse/README.md) separates the
adjustments at successive radiation stages and compares their
effects with direct transport at fixed sources.
The [two-sided replay](two-sided/README.md) tests whether matching
both hemispheres improves time convergence and measures when the
transmitted light reaches each exterior shell.

## Two ways to assess the error

**Fully coupled refinement.** Start each calculation at the verified
trial checkpoint 1458. Hold the physical inputs and solver settings
fixed. Restrict the timesteps to reach the same two-word final clock
in one, two and four equal intervals. The profiles include chemistry,
densities, velocities, all radiation groups and the angular IR history.
The flux averages weight the trapezoidal mean by 1 − C₂ and the final
flux by C₂. Here γ = 2 − √2 and C₂ = (1 − γ)/(2 − γ).
The face terms in `coupled.csv` integrate 4πr²F in erg over the
interval, positive outward. They cover comoving flux only. They omit
advection and pressure work. The local temperature and energy
differences compare each endpoint with the four-step result.

**Offline response.** Use the actual stage residuals and absorption
coefficients. Freeze the grid, material, emissivities, line sources,
pressure work and transport terms at each stage. Follow only storage
and absorption of the energy perturbation. Each shell and band has
an independent scalar equation. This calculation omits feedback
through the radiation-dependent atomic populations and the flux.
It gives a sensitivity under these assumptions. It does not estimate
the full coupled error or change any checkpoint.

Let h be the stage length, R the recorded signed radiation equation
residual in erg/s, κ the energy absorption opacity, V the shell volume
and Δm the mass at the time-centered stage. Define D = hR and
z = hcκΔm/V. If p is the change in the history term and x the change
in the unknown group energy, both in erg, solve

```
x − p + Q = −D
Q = z [(1 − θ)p + θx]
x = ([1 − (1 − θ)z]p − D) / (1 + θz)
Q = z (p − θD) / (1 + θz)
```

Q is the additional gas heating in erg. The last expression avoids
cancellation of nearly opposite endpoint changes in a very opaque
trapezoidal step. Begin with zero perturbation. Use θ = ½ and
h = γΔt for the first stage. The second stage has θ = 1, h = C₂Δt
and p = x₁ + B(x₁ − p₁), with B = (1 − γ)²/[γ(2 − γ)].
Carry its solution into the next step.

The explorer's local ratio sums absolute stage and band residual
energies with the integration weights and divides by final stored
radiation energy in that shell. The `energy_fraction` column instead
sums |x| across all groups in each shell and divides by the radiation
energy at that stage. `group_shift` is signed and relative to the
individual group. The response table samples the peak shell of each
step and identifies the dominant band in the original residual.

For the gas check, undo any sum of the gas and radiation rows before
subtracting Q/h from the gas power residual. Both gas ratios use the
same tolerance as the solver, 10⁻⁶ Δm cₛ² over the stage.
`heat_over_tol` sums signed Q across groups on that scale. The
positivity table reports the smallest ratio of perturbed to recorded
group energy over both stages. Masked rows are included and flagged.
The offline calculation imposes no floor.

## Reproduction

Use the [trial environment](../README.md#reproduction) and a fresh
scratch directory. The [replays](replays.tar.xz) contain the accepted
stage measurements, intermediate and endpoint states, and the
halfway restart. Intermediate checkpoints provide field values only.
Their metadata does not represent accepted times.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction/managed/refinement
w=$(mktemp -d)
for dir in "$d" "$d/.."; do (cd "$dir" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$d/../measurements.tar.xz" -C "$w"
tar -xJf "$d/replays.tar.xz" -C "$w"
python3 -B test/test_continuum_refinement.py
python3 -B test/check_continuum_refinement.py "$w/compare/trial" "$w/resolve" "$w/report" 1459
for f in "$w/report"/*.csv; do cmp "$f" "$d/${f##*/}"; done
```

To regenerate the trajectories, use solver B at `b5830409` with its
original Manifest.toml and the v1 molecular inputs in LIT. The
observer runs in a separate Julia process and keeps the production
equations intact. The replay includes cold Julia compilation and
brief pauses for validation. Compare work counts independently of
wall time.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
julia --project="$B" --startup-file=no --compiled-modules=existing -t1 \
    test/precision_defect.jl --save-tr --exchange --native --single \
    "$LIT" "$w/compare/trial" "$w/repeat" 1459 1 2 4
python3 -B test/check_continuum_refinement.py "$w/compare/trial" "$w/repeat" "$w/again" 1459
for f in coupled flux limits peak positivity profiles response steps; do
    cmp "$d/$f.csv" "$w/again/$f.csv"
done
```
