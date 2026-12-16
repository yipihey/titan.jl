# Resolving a stiff chemical transient within a cloud step

In the central shell at 234, splitting only failed TR-BDF2 steps
gave a positive solution after two half steps. Relative to the
finest graded grid it missed the final electron density by **37.8%**
and the integrated electron-impact destruction of H₂ by **11.6%**.
A local accuracy check reduced these differences to 6.56 and 0.93
parts per million, respectively, at a comparison tolerance of 10⁻⁶.

This experiment repeats the [five sensitive cells](../README.md#temporal-accuracy)
with their original starting inventories, temperatures, exterior
columns, densities, durations and incident radiation. The local
column and abundances vary. There is no post-step change to the
hydrodynamic solution. These tests cannot establish the accuracy
of a gas pressure, energy or radiation update.

## What controls the local interval

The local solver in `scripts/local_substeps.jl` at `32ffe7bd`
bisects a failed interval and integrates its two children in
chronological order. With accuracy control, compare the endpoint
of a successful coarse step with the endpoint of two consecutive
half steps. Keep the two halves when the maximum scaled difference
is within tolerance. There is no extrapolation. Keep all original
stage residual, positivity and inventory checks. A provisional
right step is invalidated if refining the left side changes its
input. The callback records only retained intervals. Each
comparison is local and does not bound the accumulated error.

The `nothing` control only subdivides on integration failure. Two
additional controls use the same comparison with different scales.

* For the **inventory** comparison, count the nuclei in each species
  relative to the corresponding H, D or He reservoir. Count the charge
  of each ion relative to total positive charge, equal to free electrons
  plus H⁻ in the finer solution. Check the fractional difference of the
  free electron density separately because it enters collision rates.
  Keep the most restrictive applicable scale for each species.
* For the **relative** comparison, divide every species difference
  by its own positive fine endpoint. This tests how much work is spent
  resolving a species whose contribution to the charge is negligible.

The tolerance sweep uses the cloud's 10⁻⁶ chemistry coupling scale
and factors of 100 on either side for sensitivity. The two norms
measure different quantities from that coupling test. No production
tolerance was selected. The only depth limit used in the final test
is the 53-bit precision of the dyadic Float64 time coordinate. A
preliminary depth limit of 18 stopped at the initial time in shell 22
at 246. At 10⁻⁶ this shell needed depth 21 at the start but its last
retained interval covered one quarter of the duration. Depth exhaustion
throws an error and does not return a completed state.

## Work and accuracy

[Results](summary.csv) include uniform subdivisions, grids with
fractional endpoints (i/N)² to concentrate resolution at the start
(`qN`), and both adaptive controls. [Differences](differences.csv)
are absolute differences divided by the corresponding value on
the 4,096-interval quadratic grid in the same cell. Each column
below takes its maximum separately over the five cases.

| Control | Attempts | Accepted | Final electrons | H₂ electron impact | H⁺ recombination | Final He²⁺ |
|---|---:|---:|---:|---:|---:|---:|
| Split failures only | 105 | 55 | 0.378 | 0.116 | 0.0631 | 1.00 |
| Inventory 10⁻⁴ | 844 | 362 | 1.32 × 10⁻⁴ | 2.34 × 10⁻⁵ | 2.21 × 10⁻⁵ | 0.739 |
| Inventory 10⁻⁶ | 3,154 | 1,286 | 6.56 × 10⁻⁶ | 9.34 × 10⁻⁷ | 1.10 × 10⁻⁶ | 0.739 |
| Relative 10⁻⁶ | 19,602 | 7,866 | 6.56 × 10⁻⁶ | 9.34 × 10⁻⁷ | 1.10 × 10⁻⁶ | 1.44 × 10⁻⁴ |
| Inventory 10⁻⁸ | 14,104 | 5,666 | 2.71 × 10⁻⁷ | 3.59 × 10⁻⁸ | 4.53 × 10⁻⁸ | 0.739 |
| Uniform 512 | 2,560 | 2,560 | 2.49 × 10⁻⁶ | 1.46 × 10⁻⁵ | 4.21 × 10⁻⁷ | 0.00396 |
| Quadratic 512 | 2,560 | 2,560 | 2.11 × 10⁻⁶ | 4.82 × 10⁻⁷ | 3.54 × 10⁻⁷ | 0.00922 |
| Quadratic 2,048 | 10,240 | 10,240 | 1.01 × 10⁻⁷ | 2.30 × 10⁻⁸ | 1.69 × 10⁻⁸ | 4.38 × 10⁻⁴ |

One attempt calls the two-stage integration once, including any
Newton retries. A failure can stop before the second stage. Counts
include discarded trials. They do not measure wall time. On these
five selected inputs the 512-interval quadratic grid did better than
the adaptive inventory test at 10⁻⁶ in the displayed columns with
less work. A fixed subdivision count cannot be justified across
the cloud from these examples. The 64-interval quadratic grid
[failed](rejected.csv) at substep 15 in shell 22 at 246. Its partial
result is excluded from endpoint comparisons.

The reaction columns are integrated **gross** counts in cm⁻³ before
forming relative differences. For each accepted interval of duration h
sum h [(1 − C₂) R(midpoint) + C₂ R(endpoint)] using the two actual
rate states. This follows by substituting the first stage into the
second stage history, with γ(1 + B) = 1 − C₂. The impact rate is
kₑ nₑ n(H₂). Recombination and ionization use the separate effective
atomic rates. Opposing reactions can nearly cancel in the net rate.

At 242, shell 22, the inventory test at 10⁻⁶ returned 5.91 × 10⁻⁶⁶
He²⁺ cm⁻³ and the reference returned 2.27 × 10⁻⁶⁵ cm⁻³, about
5 × 10⁻⁸³ per H nucleus. Increasing the inventory accuracy alone
barely changed the relative discrepancy. Report the trace species
as unresolved under this test. The last refinement of the reference
itself changes He²⁺ by up to 4.38 × 10⁻⁴, larger than the difference
of the strict relative test from that reference. The data support
monitoring charge and rates separately from trace-species accuracy.
They do not justify ignoring a species or relaxing a production gate.

## Reproduction

From the verification checkout use Julia 1.12.6, the molecular
inventory checkout at `32ffe7bd` as IV, and the [assembled series](../../../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/README.md#reproduction)
as a. Use fresh output directories.

```bash
bash test/verify_ion_adaptive.sh "$OUT/recomputed" "$IV" "$a"
bash test/verify_ion_adaptive.sh "$OUT/rechecked" "$OUT/recomputed/raw"
```

The second command checks existing logs. The [hashes](raw.sha256)
cover the full stage and interval tables, regenerated on demand.
The checker verifies exact time coverage, reconstructs internal
states and checks conservation and independent flux sums. It also
rebuilds the electron-impact coefficient from the evolving collider
densities, allowing 128 machine epsilons for logarithms, interpolation
and the exponential, and checks the 512-step results against the
parent study. Both commands compare the regenerated summaries with
the recorded tables.
