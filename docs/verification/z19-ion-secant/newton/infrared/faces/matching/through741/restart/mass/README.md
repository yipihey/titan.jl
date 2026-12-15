# Can the density field retain the imposed inflow?

The mass entering the fixed grid on a subsecond step can be
comparable to one representable density increment in the outer
envelope. The [archived steps and distributed comparison](inflow.csv)
measure this directly in the saved binary64 states. The input rate
is 3.1707113 × 10²² g/s from the prescribed outer density, velocity
and spherical area. For each accepted step subtract the densities
before multiplying by the volumes and sum over all shells.

| Run 63 step | Duration (s) | Expected inflow (g) | Stored gain (g) | Signed difference / inflow |
|---|---:|---:|---:|---:|
| 740 | 928.6524 | 2.94449 × 10²⁵ | 2.94441 × 10²⁵ | −0.00274% |
| 741 | 0.23998 | 7.60910 × 10²¹ | 6.37699 × 10²¹ | −16.19% |
| 742 | 0.20098 | 6.37253 × 10²¹ | 4.73949 × 10²¹ | −25.63% |

These percentages refer to the small boundary increment alone.
Across the full matched interval from 580 to the clock of 741
the signed discrepancy divided by integrated inflow is +1.09 × 10⁻⁷
in Run 63 and +3.22 × 10⁻⁸ in the distributed trial. For the
following 18 accepted steps in Run 63 the corresponding value
is −0.341%. Signed sums can conceal cancellation.

## A controlled test of representability

Repeat the [1.584 s interval](../README.md) with a fresh process
that also records continuity at every accepted stage. Compare
all HDF5 datasets with the original test. All 15 checkpoints
match their original distributed counterparts exactly. These
trials share a final clock with archived Run 63, whose physical
state differs. Never substitute them into the run.

The audit reconstructs the density and speed at the evaluation
time, chooses the upwind shell and recomputes the van Leer mass
flux at every face. It checks against the recorded fluxes on
both sides and verifies the external supply. The central boundary
has r = 0 and zero mass flux. A residual velocity of 4.52 × 10⁻³¹⁹
cm/s there has no effect on this calculation.

For each shell use the stored volume V and densities ρ₀, ρ₁, ρ₂
at the start, TR endpoint and BDF endpoint. Let M₁ and M₂ be the
inner minus outer mass flux times the respective stage durations.
With γ = 2 − √2 and B = (1 − γ)² / [γ(2 − γ)], the exact
continuity targets for the given converged fluxes are

```
ρ₁* = ρ₀ + M₁/V
ρ₂* = ρ₁ + B (ρ₁ − ρ₀) + M₂/V
Δm_error = V (ρ₂ − ρ₀) − (1 + B) M₁ − M₂ .
```

Use exact rational arithmetic on the recorded floating-point inputs.
At the BDF stage use the actual stored ρ₁. Round each target to the
nearest representable density and compare with the actual value.
Integrate the saved mass residuals with the same stage weights as
a separate check. Sum all interior flux contributions exactly to
zero. Account for the small difference between the represented
weighted stage durations and the requested duration separately.

The [shell data](shells.csv) use g for mass and erg for the
weighted thermal residual. The latter can include combined
radiation terms, so it cannot by itself measure gas energy error.
`actual` measures the stored gain, `expected` the integrated flux,
`gap` their difference, `row` the integrated continuity residual,
and `nearest` the contribution of nearest-density rounding.
`other_tr` and `other_end` count stage results differing from the
nearest density. `worst_row_g` measures the largest absolute
difference between a single step's integrated residual and gap.
`spacing_g` is a resolution scale from one density spacing per
shell. It is not a tolerance.

## Results and implications

Every one of the 3,000 shell-stage densities is the nearest
representable value to its fixed-flux target. In the [four
tests](mass.csv) the values of `nearest_g` reproduce the full
stage gap. The largest per-shell, per-step disagreement with
the weighted saved mass residual is 3.91 × 10⁸ g, less than
8 × 10⁻¹⁵ of the imposed inflow over the interval.

| Steps | Stored gain minus inflow (g) | Difference / inflow | Largest contribution by shell |
|---:|---:|---:|---:|
| 1 | +3.97 × 10²⁰ | +0.79% | 99 |
| 2 | −3.29 × 10²¹ | −6.56% | 100 |
| 4 | +1.70 × 10²⁰ | +0.34% | 98 |
| 8 | −1.46 × 10²² | −29.13% | 99 |

The CSV's `missing_fraction` uses the opposite sign, positive for
a deficit. With the exact same fluxes, rounding the final density
once per shell gives a +4.15 × 10²⁰ g discrepancy at all four
resolutions (`once_g`). To isolate storage precision, repeat both
stage updates with exact intermediates. After each one store the
nearest binary64 density and a second binary64 value for its
remainder. Use their sum at the next update. The largest sum of
absolute shell discrepancies in this experiment is 3.59 × 10⁵ g
(`gross_carried_g`), below 10⁻¹⁷ of the inflow. The signed
total is `carried_g`. This measures representation alone.

A smaller Newton tolerance cannot remove this fixed-flux rounding
error. Test a compensated mass increment alongside internal energy
and species storage before changing production. An actual algorithm
must account for finite-precision operations, recompute fluxes on
the evolved state and preserve any low parts in restart data. The
test does not correct any accepted state or establish the origin of
every energy discrepancy in the parent replay.

## Reproduction

Use the [short-step setup](../README.md#reproduction) and
[proposal environment](../../proposal/README.md#reproduction).
The new trace is separate from the previous trial. All checkpoints
of the distributed path through the comparison time are checked
by the ordered SHA-256 digest of their dataset digests.

```bash
set -eo pipefail
m=docs/verification/z19-ion-secant/newton/infrared/faces/matching/through741/restart/mass
sm="$OUT/ir-short-mass"
python3 -B test/check_ir_inflow.py "$Y" "$(dirname "$pin")" "$longer" "$OUT/inflow.csv"
cmp "$OUT/inflow.csv" "$m/inflow.csv"
"${j[@]}" scripts/cloud_ir_faces.jl --continuity --distributed --start=612 --refine-trial="$longer" \
    "$TABLES" "$Y" "$pin" "$sm" 741 1 2 4 8
python3 -B test/check_ir_mass.py "$Y" "$longer" "$sm" "$end741" 612 1 2 4 8
for name in mass shells; do cmp "$sm/$name.csv" "$m/$name.csv"; done
```
