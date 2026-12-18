# When turbulent motion stops in Run 99

In [the second retry](../README.md#what-caused-the-retries), the outer
face of shell 12 reaches zero speed. All seven replays agree on that
endpoint. Their integrated heat transport differs substantially. The
16-step calculation places the last positive stage at 2,895.99 s and
the first zero at 2,999.52 s after step 1103. These samples bracket
the transition in that discrete calculation.

[Heat and exchange](energy.csv) · [Solver work](work.csv) ·
[Endpoint differences](profiles.csv) · [Prediction history](events.csv) ·
[Explorer samples](frames.csv) · [States and logs](series.tar.xz)

## How much does time resolution matter?

The 101-shell calculation advances 3,999.366070 s in every comparison.
Each replay starts from the same pinned checkpoint and ends at the
same two-part time. The first row reproduces the original accepted state
including its retry. All rows use the same physical model and tolerances.
Heat is the time integral of the **inward** convective luminosity through
face 13, counting the origin as face 1. The CSV uses outward-positive
signs. Mixing is the time integral of the species diffusivity at that face.

| Schedule and stage samples | Inward heat (10³⁸ erg) | Mixing (10¹⁶ cm²) | GMRES iterations | Rejected proposals |
| --- | ---: | ---: | ---: | ---: |
| [Original](stages/1.csv) | 4.22315 | 2.59268 | 117 | 1 |
| [2 equal steps](stages/2.csv) | 3.84200 | 2.36802 | 79 | 0 |
| [4 equal steps](stages/4.csv) | 3.65952 | 2.26164 | 151 | 0 |
| [8 equal steps](stages/8.csv) | 3.65301 | 2.25715 | 287 | 0 |
| [16 equal steps](stages/16.csv) | 3.64897 | 2.25459 | 589 | 0 |
| [Linear split](stages/linear.csv) | 3.84186 | 2.37598 | 79 | 0 |
| [Quadratic split](stages/quadratic.csv) | 3.63276 | 2.25334 | 76 | 0 |

Compared with 16 steps, one step overestimates inward heat by 15.74%
and integrated diffusivity by 15.00%. With eight steps the differences
are 0.11% each. The maximum temperature differences over the whole mesh
are 2.42 K and 0.040 K respectively. The fine calculation is a time
resolution reference on this grid. Spatial convergence remains open.

## Why motion stops

The stratification is stable on this face. Across the 32 stages of
the finest replay the buoyancy driving term ranges from −1.95 to
−1.72 cm s⁻². Diffusion from neighbors contributes +0.334 to +0.373
cm s⁻². The magnitude of the radiative eddy loss term is below
3 × 10⁻¹⁶ cm s⁻². This is a local term in the convection model.
Radiation can still influence the underlying stratification.

The speed equation requires nonnegative w and nonnegative residual F
with wF = 0. At zero speed a positive F holds the face stationary.
The original final stage has F = 1,668 cm s⁻¹ and zero complementarity
residual. The nonnegative constraint acts on stage endpoints. In the
two equal steps, the second BDF2 history reaches −287 cm s⁻¹. That
extrapolation of mass times speed is allowed to be negative.

The [stage reconstruction](../../../../../../../../../../test/precision_convection.jl)
separates the time derivative, advection, diffusion, buoyancy, radiative
loss and drag. Those columns are in cm s⁻². F and the complementarity
row are in cm s⁻¹. For the first stage the flux uses the average of
the initial and intermediate speeds. For the second it uses the endpoint.
Both are integrated with weight times stage duration. Multiplying the
original final luminosity by the whole timestep would give **zero** heat.

For dual mass M, kinetic energy is M w². BDF2 extrapolates M w separately.
Writing B for its positive history coefficient, the required correction
is B(1+B) M₀ Mγ (wγ − w₀)² / M* where M* is the extrapolated mass.
The reconstruction checks the sum of gravitational, bulk and turbulent
corrections against the gas equation in every shell. The [independent
check](../../../../../../../../../../test/check_precision_convection.py)
uses the variance formula above for face 13. In the one-step replay the
correction contributes +4.36 × 10³⁶ erg to the turbulent exchange.
Including that term, the face returns 4.20 × 10³⁷ erg to the gas.
Energy flux divergence and pressure work account for the difference
from the stored change of −2.77 × 10³⁷ erg. Globally, gas exchange plus
turbulent storage change plus turbulent pressure work closes within
1.3 × 10²⁵ erg in every replay on terms of order 10³⁹ erg. This identity
does not validate the physical closure or the full energy budget.

## Can the stop be predicted?

The [offline experiment](../../../../../../../../../../test/precision_crossing.jl)
takes the earliest future zero among all positive, declining face speeds.
The linear fit extends the last slope. The quadratic fit uses the last
three samples with their actual unequal time spacing. The predictor uses
only past states. The original endpoint supplies a common final clock
for comparing the replays. Both proposals go through the usual coupled
solve and acceptance tests. No speed is set by the prediction.

The linear prediction at 3,257.00 s misses the fine bracket. The quadratic
prediction at 2,956.63 s lies inside it. Splitting there underestimates
inward heat by 0.44% and integrated diffusivity by 0.056% relative to
16 steps. Its largest temperature difference is 1.17 K and its largest
absolute difference in the fraction of H nuclei in H₂ is 2.24 × 10⁻⁶.
Two equal steps give a smaller temperature difference, with a larger
heat error. There is no single best schedule for every observable.

Both predictors would have shortened two of 70 initial proposals
through step 1131. Both faces reached zero in the next accepted state,
at steps 1082 and 1104. Only 1104 required a retry. The screen counts
positive to zero endpoint transitions and cannot detect stops between
samples. It uses the original trajectory, so the count excludes changes
in later proposals following a split.

The original and quadratic replays took 138 and 131 s of measured step
time, including 78 and 81 s of compilation on a shared machine.
Peak process memory across the seven runs was 3.38 GB. A smaller
iteration count in one interval cannot establish sustained speedup.
Keep prediction offline until tested on longer free trajectories,
restarts and repeated stops, especially in low-density and burning gas.

## Explorer

Use the current explorer address with
`?run=run99&view=convection&step=1104&zone=12&field=parcel_speed`.
Select **Track zone** to inspect the fixed outer face. Its speed falls
from 4,279 cm s⁻¹ to zero while the two-face mean remains 0.194 km s⁻¹.
The signed buoyancy profile is available as `parcel_buoyancy`. The
profile and history exports contain endpoint values. The time integrals
above require both solver stages.

## Reproduction

From the verification checkout use Bash, Python 3.12 and HDF5 tools.
The [parent archive](../README.md#reproduce) supplies the initial
state, original endpoints and explorer frames. Intermediate files
named `tr-only-*` are diagnostic samples without restart clocks.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/transfer/precision/ledger
a="$d/storage/run99"
b="$d/retry/span/branch"
r="$a/convection"
w=$(mktemp -d)
for dir in "$a" "$b" "$r"; do (cd "$dir" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$b/branch.tar.xz" -C "$w" branch
mv "$w/branch" "$w/live"
tar -xJf "$a/extension.tar.xz" -C "$w"
mkdir "$w/series"
tar -xJf "$r/series.tar.xz" -C "$w/series"
python3 -B test/check_precision_convection.py "$w/live" "$w/series" "$r/stages" "$w/report"
for file in "$w/report/"*; do cmp "$file" "$r/${file##*/}"; done
```

For new simulations set T to the precompiled solver at
`d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb`, LIT to the same verified
v1 tables and use Julia 1.12.6. Retain the variables above. The first
loop includes a fresh reproduction of step 1104 with the original
controller. Its initial H₂ transfer is recomputed on restart. Wall time
and memory use vary. Each replay runs in a separate process.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
jl=(julia --project="$T" --startup-file=no --compiled-modules=existing -t1)
mkdir "$w/new"
for k in 1 2 4 8 16; do
    "${jl[@]}" test/precision_branch_grid.jl "$LIT" "$w/live" "$w/new/$k" "$k" 1103 1104
done
for k in linear quadratic; do
    "${jl[@]}" test/precision_crossing.jl "$LIT" "$w/live" "$w/new/$k" "$k"
done
"${jl[@]}" test/precision_convection.jl "$LIT" "$w/live" "$w/new" "$w/stages" 1 2 4 8 16 linear quadratic
for file in "$w/stages/"*; do cmp "$file" "$r/stages/${file##*/}"; done
python3 -B test/check_precision_convection.py "$w/live" "$w/new" "$w/stages" "$w/recomputed"
for name in energy events frames profiles; do cmp "$w/recomputed/$name.csv" "$r/$name.csv"; done
```

For the mobile test use the base URL serving Run 99 and Playwright
with Chromium. The browser opens both fields at zone 12, tracks each
through the transition and compares the exports to [saved frames](frames.csv).

```bash
node --single-threaded test/explorer_turbulence.cjs "$URL" "$r/frames.csv"
```
