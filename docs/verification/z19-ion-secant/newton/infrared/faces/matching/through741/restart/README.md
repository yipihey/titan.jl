# A subsecond check at the time of the infrared failure

Start at local step 612 of the [distributed trial](../README.md).
A single cold restart reproduces the complete local 613 state and
the clock of Run 63 step 741 exactly. That includes one extra line
transfer in place of a cache hit. Repeat from 612 in two, four
and eight equal intervals, preserving the final two-part clock.
The shortest interval is smaller than the original 0.240 s step.

## How much does the infrared flux change?

| Substeps | Duration (s) | Shell 28 group 1 energy (erg cm⁻³) | Outer F₁ (erg cm⁻² s⁻¹) |
|---:|---:|---:|---:|
| [1](bins-1/states.csv) | 1.584 | 0.08383131 | 613,647,565 |
| [2](bins-2/states.csv) | 0.792 | 0.08383402 | 612,629,284 |
| [4](bins-4/states.csv) | 0.396 | 0.08383546 | 612,124,713 |
| [8](bins-8/states.csv) | 0.198 | 0.08383619 | 611,867,064 |

The successive differences in flux shrink by factors of 2.02 and
1.96. This is closer to first-order behavior than the factor of
four expected for a smooth second-order result. All 30 stages
pass both power checks. The 15 accepted steps need no retries.
The [finest vs single step](bins-8/changes.csv) maximum temperature
change is 4.08 × 10⁻⁹ K rounded up. The maximum relative group 1
energy change is 0.00583%. The outer F₁ of shell 28 changes by
0.290%. The experiment refines a short interval on the modified
trajectory only. It cannot establish the physical radiation field.

## Energy accounting at short times

The [ledger check](ledger.csv) compares every recorded imbalance
with the storage, boundary work and sources. It also compares the
sum of storage increments with the [direct endpoint difference](components.csv).
The escaped H₂ energy varies by less than 5 × 10⁻¹⁴ relative.
It provides a scale for the energy errors. It is not an estimate
of the error in the H₂ solution.

| Substeps | Sum of absolute imbalances / escaped H₂ energy | Largest individual ratio |
|---:|---:|---:|
| 1 | 0.412% | 0.412% |
| 2 | 2.23% | 3.87% |
| 4 | 2.14% | 2.74% |
| 8 | 4.13% | 8.90% |

At eight substeps the total stored energy differs from the single
step by +1.376 × 10³⁵ erg, including +1.312 × 10³⁵ erg in gas
internal energy. Radiation contributes −2.04 × 10³⁰ erg.
Recompute every shell's internal energy using the same EOS.
Separate the difference of two products m e exactly into mean
mass times Δe and mean e times Δm. Use extended precision for
this accounting. The EOS evaluation and saved fields retain
their original precision.

The two sums are −1.392 × 10³⁴ and +1.451 × 10³⁵ erg respectively.
Shell 100 alone contributes +5.377 × 10³⁴ erg. Its density differs
by two Float64 spacings, giving +1.936 × 10³⁴ erg in the mass term.
The rest corresponds to two spacings of its specific energy.
The large gas discrepancy is sensitive to small changes in the
massive envelope. This split depends on the zero of specific
energy. It does not prove rounding explains every discrepancy or
that shell mass was conserved accurately. Test mass increments
alongside thermal increments before drawing physical conclusions
from these short steps.

The [fixed-grid mass audit](mass/README.md) now measures these
increments and compares them with both continuity rows.

## Reproduction

First verify the parent [through 741](../README.md#checks). Use
its folder as longer and set pin to the through759 manifest.
The process checks that both parent checkpoints stay unchanged.
The independent check compares the initial directional history
including low parts and requires both TR-BDF2 stages at the stated
durations. Checkpoint numbers in each series are local to that series.

```bash
end741="$OUT/distributed-end741"
"${j[@]}" scripts/cloud_ir_faces.jl --distributed --start=612 --refine-trial="$longer" \
    "$TABLES" "$Y" "$pin" "$end741" 741 1 2 4 8
for bins in 1 2 4 8; do
    dd="$end741/bins-$bins"
    python3 -B test/check_cloud_ir_window.py "$Y" "$pin" "$dd" 741 "$dd/check" 612 --refine-trial "$longer"
done
"${j[@]}" test/check_trial_energy.jl "$TABLES" "$Y" "$longer" "$end741" 612 1 2 4 8 > "$end741/components.csv"
python3 -B test/check_trial_energy.py "$end741"
```
