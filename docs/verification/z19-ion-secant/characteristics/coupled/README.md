# Coupling the infrared history to the Run 63 cloud

The [40-step continuation and restart test](restart/README.md)
adds an adaptive interval and a packed explorer replay as Run 66.
The [transport cost study](fluence/README.md) measures two ways
to avoid repeating work, including a coupled test across four
consecutive time-error retries.

This experiment starts from the original Run 63 initial condition on
100 Eulerian shells. Both schedules solve the full gas, chemistry,
convection, nuclear and radiation residual with the H₂ line solver.
The [previous experiment](../bounded/README.md) supplied a prescribed
medium. Here each Newton trial produces its own radiation response,
including the derivative of the sweep in the Krylov operator. The
band preconditioner freezes the nonlocal response. The trial runs
in a separate Julia process with narrow method overrides, so it has
no effect on a managed run.

The new transport gives **0.35367% escape** near the first light
crossing on both schedules. The old solver gives 7.32% and 11.37%.
Use the direct integral for further streaming tests. It improves the
consistency of stored energy and angular history without changing
the transfer tolerances. No production solver file changed.

## Mapping between stages

Let γ = 2 − √2, B = (1 − γ)² / [γ (2 − γ)] and C₂ = (1 − γ)/(2 − γ).
For a step Δt, the trapezoidal stage at γ Δt solves a storage change
from the initial energy U₀ to Uγ. The BDF stage starts from
U* = Uγ + B (Uγ − U₀) and integrates over C₂ Δt. The combined
energy change weights the two signed rates with the positive durations

    Δt₁ = (1 + B) γ Δt
    Δt₂ = C₂ Δt.

Their sum is Δt. Sweep the angular field over precisely those two
durations in order, using the first stage gas at the usual midpoint
and the second at the endpoint. The first angular terminal energy
corresponds to U*, the second to the accepted U. Uγ is still the
ordinary gas integrator stage. In particular the angular profile
does not undergo linear extrapolation near a moving front.

Each candidate uses the previous accepted profile or the completed
first profile for a BDF trial. Compute the interval means of radiation
energy and radial pressure, and the mean net power through each face.
Use these means in continuum absorption, the molecular term j − α c E,
pressure work, advection and the lab power constraint. The molecular
adjustment subtracts α c times the change in mean energy from the
existing signed line source. It acts identically in the gas and
radiation rows. The separate explicit H₂ line transfer and its two
closure checks are unchanged. The gas state used to compute opacities,
reaction rates and the remaining source terms stays at its original
stage value. This is a time quadrature approximation. A fully
time-resolved opacity and chemistry calculation could differ.

Extinction includes scattering. The first pass uses the solver's
stage energy for isotropic scattering. The second uses the interval
mean from the first. For fixed material the residual scattering
source in the angular equation is ρ σ (J₁ − J₂) per cm. It cancels
analytically from gas exchange. Measure the remaining inconsistency
as an absolute energy sum over shells. Two passes are a test of the
weak scattering limit. They do not establish convergence at larger
scattering depths.

Use the [bounded moment projection](../bounded/README.md) with up to
128 pieces per directed segment. Residual calls compact the parts of
the old field that cannot reach a face. Recompute the complete
candidate on the final line closure. Only a converged stage can
populate temporary profiles and only the accepted step advances
the persistent field. Check nonnegative total intensity, line
balance, the original time error test and both clock words.
The solver still has its ordinary hemisphere means for bookkeeping.
They cannot encode a restart of the characteristic method.

All accepted interior faces must have unit streaming weight.
The run checks the solver's pair depth against its configured lower
transition value (0.1). The diffusion momentum equation in the
opaque regime can give a different power. That regime needs its own
conservative matching test before extending the method to collapse.

## Independent exchange check

Take a single annulus with full chord length 2. Time here is c t.
The initial excess is zero and the uniform material energy U starts
at 1. The test medium emits λU and absorbs with coefficient κ.
Until the first full chord crossing, the outgoing excess H, volume
mean excess E and material obey

    U′ = −λU + κE
    E′ = λU − κE − H/2
    H′ = λU − κH.

These follow from integrating the constant-in-space source along
the outgoing characteristic and using the area to volume ratio 1/2.
Compare a matrix exponential to the implicit adapter at time 1.5
with λ = 1.5 and κ = 0.04. Each material stage is affine and can be
solved by interpolation. Halving the timestep from 64 to 128 steps
reduces the errors in U, E and integrated escape by factors 4.01,
4.04 and 3.99. The 128-step absolute errors in units of the initial
energy are 2.89 × 10⁻⁶, 1.07 × 10⁻⁶ and 1.81 × 10⁻⁶. Both history
capacities agree to roundoff. The [test](../../../../../test/test_ir_coupled.jl)
also checks the coupled directional derivative, isotropic equilibrium,
nonzero absorption, scattering and repeat trials after a discarded
endpoint.

## The escaping signal

The original controls and both new trajectories reach the same
two-word clock after 4.3247019539667015 × 10¹⁰ seconds (about 1,370
years). Use integrated group 1 excess emission before attenuation as
the common normalization. All entries below are percentages at
clock 19, when c t / R = 0.99085. The characteristic and independent
columns use the actual new stage sources at their own resolution.
The original controls use the corresponding old sources.

| Accepted steps to final time | Original lab escape | New characteristic escape | Independent native rays | 16 subdivisions per annulus |
|---|---:|---:|---:|---:|
| 23 | 7.3198 | 0.35367025 | 0.35367025 | 0.36016162 |
| 90 | 11.3685 | 0.35366576 | 0.35366574 | 0.36015698 |

The [independent integration](../../newton/infrared/faces/matching/through741/proposal/fit/bath/README.md)
integrates the recorded signed emission up to the retarded time
along each chord. It brackets attenuation with the extrema of the
sampled extinction. Across all 23 matched times the new ray integrals
lie at most 1.85 × 10⁻¹⁰ of emitted energy outside these bounds.
Angular refinement changes the reference near first arrival by
about 1.84% relative. This exceeds the change from the two time
schedules. At the last clock the respective ray escape fractions
are 76.3183% and 76.1774%. Each agrees with its own independent
reference at that precision. The response to time resolution is
therefore still measurable in an integrated observable.

The [matched gas profiles](fine/paired.csv) differ between schedules
by at most 4.88 × 10⁻⁸ in relative temperature, 2.37 × 10⁻⁹ in
density, 4.26 × 10⁻⁸ in H₂ fraction and 6.77 × 10⁻⁵ cm s⁻¹ in
velocity. On each schedule changing the angular method alone gives
a smaller response relative to the [original 23-step gas](base/gas.csv)
and [90-step gas](fine/gas.csv). The peak relative temperature
change is below 7 × 10⁻¹². The largest pair depth is only
3.06 × 10⁻⁸. The two time grids cannot test the opaque cloud or
the specific retries at 741.

## Subtracting the background

The original differential equations still evolve a comoving flux
and combine several large terms to give the lab flux. At the first
BDF endpoint the [outer characteristic flux](base/surface.csv)
is 1.28 × 10⁻¹⁸ erg cm⁻² s⁻¹. Adjacent representable comoving
fluxes are spaced 3.47 × 10⁻¹⁸ apart near the initial value.
The lab reconstruction rounds to zero at this endpoint. The
cumulative first-step reconstruction also contains the TR stage,
which overestimates the signal. Subtracting the initial comoving
flux first helps expose the scale of the cancellation but cannot
recover all the lost bits.

When the streaming weight is exactly one the flux constraint
equates the lab power to the ray integral. The `--ray-rows` trial
substitutes this identity in the radiation energy equation and
in its contribution to a combined thermal row. This is a linear
combination of residual equations on the fixed mesh. It keeps the
comoving flux unknown, lab constraint, material force work, physical
coefficients and all original nonlinear tolerances. Use the same
expression in the Jacobian products. The trial refuses to substitute
in a partially diffusive face.

Compare [lab rows](base/clocks.csv) and [direct rows](ray/clocks.csv)
at fixed clocks. Normalize the volume integral of the absolute
scalar versus angular energy difference by cumulative raw group 1
emission. The gas solver still converges to a finite tolerance.
The directional intensities are independent of the rounded lab
power constraint once the material and force work are given.

| Clock | Lab rows | Direct rows |
|---|---:|---:|
| 1 | 2.38 × 10⁻⁷ | 6.11 × 10⁻¹⁵ |
| 19 | 5.30 × 10⁻⁸ | 1.24 × 10⁻¹⁰ |
| 23 | 1.87 × 10⁻⁸ | 3.36 × 10⁻¹⁰ |

At clock 23 the discrepancy falls by a factor of 56. After
accounting for the accepted scalar residual, the sum over all
stages and shells of the absolute [local budget defects](ray/stages.csv)
falls from 1.64 × 10⁻⁷ to 1.02 × 10⁻¹⁵ of raw emission. Scatter
contributes at most 4.49 × 10⁻¹⁶ of raw emission to this accounting
in any of the three trajectories. Both 23-step trials take 177
Newton iterations. GMRES iterations change from 294 to 288.
The [gas comparison](ray/paired.csv) gives at most 1.26 × 10⁻¹²
relative change in temperature between those trials.

The outward flux inferred by adding large lab-frame terms remains
imprecise even when the energy equation uses the accurate integral.
Keep both diagnostics. At the final clock the whole-system sum
of absolute imbalances divided by H₂ escape is 1.68 × 10⁻⁸ for
lab rows. For direct rows it is 1.78 × 10⁻⁸ with the original
ledger and 1.57 × 10⁻⁸ using the corresponding transported power.
On the [fine schedule](fine/clocks.csv) the lab-row imbalance
is 8.07 × 10⁻⁸ compared to 7.88 × 10⁻⁸ for its control. The larger
number of terms affects absolute sums. The gas accuracy and global
ledger warrant further testing over a longer trajectory. The direct
variant has only been tested on the 23-step schedule.

## Costs and artifacts

| Trial | Steps | Newton | GMRES | Seconds after step 1 | Original control seconds | Peak process RSS |
|---|---:|---:|---:|---:|---:|---:|
| [Lab rows](base.h5) | 23 | 177 | 294 | [127](base/cost.csv) | 102 | 6.85 GB |
| [Finer lab rows](fine.h5) | 90 | 554 | 939 | [451](fine/cost.csv) | 376 | 6.50 GB |
| [Direct rows](ray.h5) | 23 | 177 | 288 | [124](ray/cost.csv) | 102 | 6.46 GB |

Single-threaded step calls, with concurrent independent processes
on this machine. First calls include Julia compilation, about 340 s.
Peak process memory includes compilation and the gas solver. High
compilation cost and about 20–25% additional warm time remain
practical limitations. Each profile archive was unpacked and checked
against every raw dataset. The three records are experiments.
They contain neither a coupled restart nor a continuation of Run 63.

## Interpreting the data

The HDF5 files contain measured profiles and stage diagnostics only.
Each has version `titan-coupled-ir-v1`, the parent manifest hash, a
common radius grid in cm, step history (also in original CSV
precision), an endpoint group and groups `1` and `2` for TR and BDF.
The time index runs down rows in h5dump and across columns in Julia.
Indices start at one. Radius and face arrays have 101 entries per
time. Shell arrays have 100. Temperatures are in K, densities in
g cm⁻³, gas and convective velocities in cm s⁻¹, H₂ in Titan's
primordial abundance convention, and comoving group 1 flux in
erg cm⁻² s⁻¹. Times are in seconds and include the low clock word.

Within a stage, `h` is c times its positive duration in cm. `χ` is
extinction in cm⁻¹, `scatter` its scattering component, and `q` the
signed angular source in erg cm⁻⁴. Radiation energy densities and
radial pressure are excesses relative to `bath` or `bath/3` in
erg cm⁻³. The first and second scattering passes give interval
means `first` and `average`. Pressure is the final interval mean.
The angular field goes from `stored` to `energy`. The scalar
solver records `scalar` at the unextrapolated TR or BDF endpoint.
`lab` and `power_c` hold reconstructed and directly integrated
face power divided by c in erg cm⁻¹. `residual` is the solver's
group 1 energy row in erg s⁻¹. All profiles are losslessly compressed.

The independent check forms the excess energy change plus the
integrated outward minus inward power, less integrated emission
minus attenuation. The shell metric divides the absolute defect
by the sum of absolute terms before subtraction. For the scalar
comparison, use the solver's chosen face power, restore U*, remove
the scattering defect and subtract the integrated solver residual.
The CSV columns `ray_l1`, `gas_l1`, `row_l1`, `scatter_l1` sum
absolute angular defects, scalar closure defects, recorded scalar
residuals and scattering defects in erg. `storage_l1` integrates
the absolute angular versus scalar energy difference over volume.
`total_signed` and `total_l1` retain Titan's ordinary whole-system
ledger. `transport_signed` and `transport_l1` use the surface power
in the tested energy equation, adjusting the ledger by the difference
of recorded boundary integrals. This correction is subject to the
rounding of the original ledger. H₂ escape is separate. The gas
comparison uses relative differences for temperature, density and
H₂, absolute differences for the two speeds, with the maximizing
index in each case.

## Reproduction

Start with the [parent environment](../README.md#reproduction),
a new OUT, Python 3.12 and h5dump. The first block checks the time
series, independently integrates the emergent radiation, and compares
the energy budgets. It uses only versioned files and the installed
solver environment. No large Run 63 checkpoint tree is needed.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S")
dest=docs/verification/z19-ion-secant/characteristics
doc="$dest/coupled"
ref="$dest/../newton/infrared/faces/matching/through741/proposal/fit/bath"
"${j[@]}" scripts/cloud_ir_coupled.jl --test
for name in base fine ray; do
    opt=()
    if [[ $name == ray ]]; then opt=(--ray-rows); fi
    "${j[@]}" scripts/pack_ir_coupled.jl unpack "$doc/$name.h5" "$OUT/$name-read"
    python3 -B test/check_ir_coupled.py "${opt[@]}" --profiles "$ref/sequence.csv" \
        "$OUT/$name-read" "$OUT/$name-portable"
    for file in stages clocks; do
        cmp "$OUT/$name-portable/$file.csv" "$doc/$name/$file.csv"
    done
done
for name in fine ray; do
    python3 -B test/check_ir_coupled.py --compare "$OUT/$name-read" "$OUT/base-read" "$OUT/$name-paired.csv"
    cmp "$OUT/$name-paired.csv" "$doc/$name/paired.csv"
done
```

To regenerate the trials, reproduce the constant controls from
the [original comparison](../../newton/infrared/faces/matching/through741/proposal/fit/bath/README.md#reproduction)
under OUT with solver S at `7dafa1ed`. Use the same Y, pin and TABLES.
Cost measurements vary. The initial attempt used the source digest
from a different trial and stopped before stepping. The driver now
checks both solver files against the archived source and pinned
digests before running the experiment.

```bash
for name in base fine ray; do
    bins=1
    mode=lab
    opt=()
    if [[ $name == fine ]]; then bins=2; fi
    if [[ $name == ray ]]; then mode=ray; opt=(--ray-rows); fi
    control="$OUT/ir-bath/constant/bins-$bins"
    "${j[@]}" scripts/cloud_ir_coupled.jl "${opt[@]}" "$TABLES" "$Y" "$pin" \
        "$control/sequence.csv" "$OUT/$name" 128
    python3 -B test/check_ir_coupled.py "${opt[@]}" "$Y" "$pin" "$control" \
        "$OUT/$name" "$OUT/$name-check"
    for file in clocks gas stages surface; do
        cmp "$OUT/$name-check/$file.csv" "$doc/$name/$file.csv"
    done
    "${j[@]}" scripts/pack_ir_coupled.jl pack "$OUT/$name" "$OUT/$name.h5" "$mode" "$pin"
    h5diff -q "$OUT/$name.h5" "$doc/$name.h5"
done
```
