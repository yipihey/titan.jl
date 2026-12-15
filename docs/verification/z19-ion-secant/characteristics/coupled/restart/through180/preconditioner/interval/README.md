# Reusing the angular derivative over nine adaptive steps

We repeated the [one-step experiment](../README.md) over a longer
interval from [Run 66 checkpoint 170](../../../through170/checkpoint-170/sha256).
The [control](../../interval/README.md) and angular trials both
used the partitioned LW predictor. Only the right preconditioner
in the joint check and the extra verification product changed.

## Results

| Measurement | Run 66 | Partition | Partition with angular derivative |
|---|---:|---:|---:|
| Accepted steps | 10 | 9 | 9 |
| Newton retries | 1 | 0 | 0 |
| GMRES, all attempts | 22,520 | 4,129 | 938 |
| IR calls | 27,035 | 9,521 | 6,428 |
| Total step timers (s) | 2,016.27 | 1,217.96 | 1,009.94 |
| Compilation in timers (s) | 0 | 402.14 | 411.38 |
| Step timers after 171 (s) | 1,831.66 | 739.29 | 541.59 |
| Cumulative allocation after 171 (GB) | 37.87 | 25.20 | 21.98 |
| Peak process RSS (GB) | 7.07 | 6.83 | 6.89 |

The [reference](../../leg/cost.csv), [partition](../../interval/leg/cost.csv)
and [angular](trial/cost.csv) timers cover the same physical interval.
The first step ends at a shared clock. Removing that step from
all three measurements removes all reported compilation, giving
a factor of 3.38 over Run 66 and a further 26.7% reduction in
time from the preconditioner alone. The runs used one thread
on a shared machine. These are single measurements, excluding
startup, checkpoint writes and offline verification. Allocation
sums bytes over time and can exceed resident memory.

The [work comparison](audit/work.csv) shows identical material
work of 644 GMRES iterations. The full joint checks fell from
3,485 to 294 iterations. Each of the [98 directions](trial/directions.csv)
took three iterations. Independently multiplying by the original
Jacobian gave a relative linear residual at most 3.48 × 10⁻⁶,
at most 34.8% of the requested tolerance. The 98 extra products
are included in the IR and timer totals.

All nine decoded states, stage datasets, controller values,
angular digests and radiation histories agree exactly between
the two partition runs. The [final differences](audit/matched.csv)
are zero. Their agreement with Run 66 is therefore the same
as in the [time and profile comparison](../../interval/README.md).
This comparison tests a weak field on this grid. It does not
establish behavior when a bright source alters the chemistry.
The [coupled pulse test](../../pulse/README.md) examines the
response when LW dissociation changes the outer H₂ abundance.

## Reproduction

Start from the [Run 66 setup](../../README.md#reproduction).
Follow the [control preparation](../../interval/README.md#reproduction)
through unpacking the reference and copying the history and
checkpoints into the new `$series` directory. Verify the stored
trials with the following commands.

```bash
d="$v/preconditioner/interval"
export PYTHONPATH=test:scripts
python3 -B test/check_lw_endpoint.py - "$d/trial" "$OUT/angular-updates.csv"
python3 -B test/check_lw_partition.py --work "$d/trial" "$OUT/angular-work.csv"
cmp "$d/updates.csv" "$OUT/angular-updates.csv"
cmp "$d/work.csv" "$OUT/angular-work.csv"
"${j[@]}" test/check_lw_preconditioner.jl "${inputs[@]}" "$series" \
    "$v/interval/leg" "$d/trial" "$OUT/angular-audit" 180
diff -r "$d/audit" "$OUT/angular-audit"
```

To regenerate this trial use both loaders in a fresh process
and repeat the checks above with the new directory.

```bash
"${j[@]}" -L scripts/partition_interval.jl -L scripts/lw_angular_preconditioner.jl \
    scripts/cloud_lw_partition.jl "${inputs[@]}" "$series" "$OUT/angular-interval" \
    171 180 "$series/steps.csv" reference
cmp "$d/trial/steps.csv" "$OUT/angular-interval/steps.csv"
```
