# Does the central motion reverse with shorter steps?

The [fixed enclosed mass test](mass/README.md) refines the last
interval through 32 substeps starting at 291. It also separates
LW timestep influence from gas absorption sensitivity.

Yes, with the same chemistry and grid. The [molecular inventory
test](../ions/README.md) shows why that result alone cannot establish
a physical reversal. All three calculations share the original
checkpoint at 288 and 100-shell grid. The [half](check-x2/collapse.csv)
and [quarter](check-x4/collapse.csv) steps reach each original
endpoint with identical high and low time words. No retries were
required. The replay step numbers are local to each branch.

| At the time of 292 | Original | Half | Quarter |
|---|---:|---:|---:|
| First interior velocity (cm s⁻¹) | +1081.98 | +1091.43 | +1096.14 |
| Central density (g cm⁻³) | 0.0882379 | 0.0882315 | 0.0882298 |
| Central temperature (K) | 51864.01 | 51863.12 | 51862.89 |
| Central H₂ by hydrogen nuclei | 0.03047644 | 0.03047551 | 0.03047528 |
| Shell 14 temperature (K) | 7904.13 | 7906.73 | 7907.52 |

The first face was inward on all three grids at the clock of
291. The finest run then gives −42.06 and +344.87 cm s⁻¹ at
621.18 and 1242.36 s after that clock. These samples bracket the
sign change without time interpolation.

The [central comparisons](refined/central.csv) give observed orders
of 1.94 in density, 1.93 in temperature and 1.01 in first-face
velocity. Differences in the velocity secant over the final common
interval grow on refinement. The [profile norms](refined/order.csv)
show an order of 1.97 for velocity but only 0.30 for turbulent speed
and 0.21 for IR energy. The IR maximum moves from shell 14 to 34.
The [central LW difference](refined/thermal.csv) between the half
and quarter runs is 1.33 × 10⁻⁵ of the peak field. Changing the
Planck function with temperature accounts for all but 4 × 10⁻¹⁵
on this scale. This does not establish global convergence.

The [warmed timings](refined/timing.csv) skip the first common
interval. The remaining 8,852.68 s take 84.64, 160.69 and 280.13 s.
Each process uses one thread. Timing includes diagnostic output.
Peak process RSS including startup is 6.61–6.95 GB.

## Reproduction

Use the [parent setup](../README.md#reproduction) in Bash with a
new output directory. The archived schedules are the final four
intervals of the original continuation. The two refinement drivers
only change the caps on the step durations. Reproduce the checks
with the archived HDF5 containers for identical file hashes.

```bash
export PYTHONPATH=test:scripts
v="$p/early292"
b="$v/turn"
ref="$OUT/turn-ref"
mkdir "$ref"
for f in steps cost work restart
do
    { head -1 "$v/leg/$f.csv"; tail -4 "$v/leg/$f.csv"; } > "$ref/$f.csv"
done
{ head -1 "$v/checked/collapse.csv"; tail -4 "$v/checked/collapse.csv"; } > "$ref/collapse.csv"
diff -r "$b/ref" "$ref"
for i in {289..292}
do
    ln -s "$(cd "$v/leg" && pwd)/step-$i.h5" "$ref/"
    ln -s "$(cd "$v/leg" && pwd)/checkpoint-$i" "$ref/"
done
for n in 2 4
do
    "${j[@]}" -L scripts/ir_refine_restart.jl -L scripts/mixed_energy_observer.jl \
        -L scripts/observe_hot_stages.jl scripts/ir_mixed_trial.jl \
        "$ref/steps.csv" "$n" "${inputs[@]}" "$v/leg/checkpoint-288" "$((288+4*n))" "$OUT/turn-x$n"
    bash test/verify_hot_steps.sh --lw "x$n" "$v/leg" "$b" "$OUT/verify-x$n" "${j[@]}"
    python3 -B test/verification_csv.py "$b/check-x$n" "$OUT/verify-x$n"
done
t="$OUT/turn-comparison"
python3 -B test/compare_ir_trials.py "$ref" "$b/x2" 2 4 "$t" "$b/x4"
python3 -B test/compare_ir_trials.py --refinement-work "$ref" "$b/x2" "$b/x4" 1 "$t/timing.csv"
python3 -B test/compare_hot_stages.py "$ref" "$b/check-x2" "$b/check-x4" "$t/central.csv"
python3 -B test/check_lw_temperature.py 200 "$v/leg" "$ref" "$b/x2" "$b/x4" "$t/thermal.csv"
diff -r "$b/refined" "$t"
```
