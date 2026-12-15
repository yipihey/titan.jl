# Independent LW comparison through the clock of step 190

Two adaptive trials start at [checkpoint 180](../../through180/checkpoint-180/sha256)
and end after 188.44 years. Both use the [material predictor](../../through180/interval/README.md)
and the same nonlinear acceptance tests. Only the accelerated trial
reuses the [angular derivative](../../through180/preconditioner/README.md)
when checking the joint equations. This uses the experimental full
matrix implementation. The compact solver interface needs its own
measurement. Neither trial contributed states to Run 66.

## Cost at equal physical time

| Measurement | Run 66 | Partition | Partition with angular derivative |
|---|---:|---:|---:|
| Accepted steps | 10 | 8 | 8 |
| Newton retries | 1 | 0 | 0 |
| Newton iterations in accepted attempts | 689 | 432 | 432 |
| GMRES iterations in all attempts | 24,526 | 5,490 | 1,293 |
| IR calls | 29,527 | 12,554 | 8,484 |
| H₂ transfers | 169 | 136 | 136 |
| Step timers (s) | 2222.77 | 1488.56 | 1209.03 |
| Compilation in timers (s) | 0 | 404.94 | 405.63 |
| Last 154.18 years (s) | 1620.36 | 958.76 | 711.56 |
| Peak RSS (GB) | 7.08 | 6.84 | 6.83 |

The [reference](../leg/cost.csv) and the [two](leg/cost.csv)
[trials](angular/trial/cost.csv) first coincide in time after
reference step 182 and trial step 181. Dropping this initial
interval removes compilation and the [reference retry](../retry/README.md).
For the remaining interval the measured speedup was 2.28× over
Run 66. Reusing the angular derivative alone reduced the remaining
timer by 25.8%. These single-thread measurements were made on a
shared machine and exclude checkpoint writes and offline checks.

The [work breakdown](angular/audit/work.csv) assigns 912 iterations
to the material predictor in both trials. Joint checks fell from
4578 to 381 iterations. The [127 accelerated directions](angular/trial/directions.csv)
each took three iterations. The largest relative residual on a
fresh full Jacobian product was 6.03 × 10⁻⁶, at most 60.3% of the
linear tolerance requested for that direction. All [incoming joint
checks](leg/incoming.csv) passed. The largest scaled residual or
update was below 3.84 × 10⁻⁹ against 10⁻⁶.

## Physics and numerical differences

Every accepted state, controller, stage dataset and IR history in
the two trials agreed exactly. Their [final differences](angular/audit/matched.csv)
are zero. During prediction, the [held group energy](held.csv)
differed from its correction by up to 12.62% of the corrected peak.
The largest corresponding change in the unshielded forward
dissociation rate times step duration was 2.98 × 10⁻⁹ or less.
This is a frozen-gas estimate. The separate [pulse test](../../through180/pulse/README.md)
checks recovery when LW alters the gas.

Compared with Run 66 at [the same final clock](coincidences.csv),
the maximum temperature difference was 0.2901 K in shell 2,
the maximum absolute difference in H₂ nuclei fraction was
0.000455 or less in shell 1, and density differed by up to
0.2021%. [Integrated line escape](audit/matched.csv) was
0.0243% larger. The [sum of absolute adjusted imbalances](audit/checked.csv)
divided by H₂ escape was 6.15 × 10⁻⁸ versus 7.42 × 10⁻⁸
for Run 66. Different [time grids](audit/timing.csv) contribute
to these differences. The last trial step was shortened to hit
the target clock. This comparison alone cannot establish time
convergence.

## Reproduction

Use the [Run 66 setup](../README.md#reproduction) with a fresh
output directory. Verify the stored trials against the packed
series and the [standalone retry experiment](../retry/README.md).

```bash
export PYTHONPATH=test:scripts
v="$r/through190"
p="$v/interval"
a="$p/angular"
series="$OUT/read190"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$v/cloud.h5" "$series"
cp "$v/history/"*.csv "$series/"
cp -R "$r/through180/checkpoint-180" "$v"/checkpoint-{181..190} "$series/"
for case in leg angular/trial; do
    src="$p/$case"
    dest=$(dirname "$src")
    name=$(basename "$src")
    python3 -B test/check_lw_endpoint.py - "$src" "$OUT/$name-updates.csv"
    python3 -B test/check_lw_partition.py --work "$src" "$OUT/$name-work.csv"
    cmp "$OUT/$name-updates.csv" "$dest/updates.csv"
    cmp "$OUT/$name-work.csv" "$dest/work.csv"
done
python3 -B test/check_lw_exposure.py --held "$Y/config.toml" "$OUT/held.csv" "$p/leg"
cmp "$p/held.csv" "$OUT/held.csv"
"${j[@]}" test/check_lw_endpoint_series.jl --partition "${inputs[@]}" \
    "$series" "$OUT/partition-check" 181 190 "$v/retry/control" "$p/leg"
diff -r "$p/audit" "$OUT/partition-check"
python3 -B test/check_lw_convergence.py --adaptive "$OUT/partition-check" "$p/leg" \
    "$v" "$OUT/coincidences.csv"
cmp "$p/coincidences.csv" "$OUT/coincidences.csv"
"${j[@]}" test/check_lw_preconditioner.jl "${inputs[@]}" "$series" "$p/leg" \
    "$a/trial" "$OUT/angular-check" 190
diff -r "$a/audit" "$OUT/angular-check"
```

To regenerate each independent trajectory, run the following
commands and repeat the checks with the new directories.
Timing, memory use and file digests can vary.

```bash
"${j[@]}" -L scripts/partition_interval.jl scripts/cloud_lw_partition.jl \
    "${inputs[@]}" "$series" "$OUT/partition" 181 190 "$series/steps.csv" reference
"${j[@]}" -L scripts/partition_interval.jl -L scripts/lw_angular_preconditioner.jl \
    scripts/cloud_lw_partition.jl "${inputs[@]}" "$series" "$OUT/angular" \
    181 190 "$series/steps.csv" reference
cmp "$p/leg/steps.csv" "$OUT/partition/steps.csv"
cmp "$a/trial/steps.csv" "$OUT/angular/steps.csv"
```
