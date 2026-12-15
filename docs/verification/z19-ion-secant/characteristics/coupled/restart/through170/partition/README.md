# Weak LW test at the proposed duration for 168

The [previous experiment](../../through160/retry/weak/partition.md)
used two independent steps. Here both solvers started from the
[unmodified step 167 checkpoint](../checkpoint-167/sha256) at
the largest local chemical increment on this leg.

## Effect of the solver change

Both trials advanced 2.0345147295421422 × 10⁹ s with the same
H₂ transfer method and original tolerances. Each ran in a fresh
single-thread process. They started concurrently. The
[work comparison](comparison/work.csv) includes all iterations in
the fresh joint solves.

| Quantity | Coupled predictor | LW held in predictor |
|---|---:|---:|
| Predictor GMRES | 1,626 | 68 |
| Full check GMRES | 368 | 350 |
| Total GMRES | 1,994 | 418 |
| Newton iterations | 64 | 34 |
| Infrared calls | 2,791 | 973 |
| Step timer (s) | 634.29 | 505.01 |
| Compilation inside timer (s) | 416.48 | 416.61 |

All ten [joint checks](partupdates168.csv) passed. The GMRES
saving was 79.0%, and the step timer fell by 20.4%. These cold
timers include compilation and dedicated radiation corrections.
The [native profiles](comparison/profiles.csv) agree to within
6.30 × 10⁻¹¹ K in temperature and 1.17 × 10⁻¹⁵ in H₂ nuclei
fraction. The maximum difference in LW energy density was
7.59 × 10⁻¹¹ of the coupled predictor's peak.

## Effect of the step choice

[Run 66](verified-partition168/checked.csv) retried the first
proposal, then took two half steps to reach exactly this clock at
169. That path cost 6,189 GMRES iterations including the retry.
The comparison with the partitioned full step includes the change
of time discretization and the change of solver. Against the two
half steps the [largest absolute differences](verified-partition168/matched.csv)
are 0.02315 K in temperature and 0.000186 in H₂ nuclei fraction.
The relative density difference reaches 0.000400, and integrated
H₂ escape increases by 0.0521%. The full step has a larger energy
defect relative to escape, 5.46 × 10⁻⁹ versus 6.47 × 10⁻¹⁰.
The [coupled full step](verified-endpoint168/matched.csv) shows
the same discrepancy to the displayed precision. The large gain
against Run 66 cannot be attributed to holding LW alone.

## Reproduce

Use the [parent setup](../README.md#reproduction). Both trials need
the archived checkpoint 167. To verify against the original two-step
reference, also add checkpoints 168 and 169 to the unpacked profiles.

```bash
d="$v/partition"
series="$OUT/read170"
cp -R "$v"/checkpoint-{167,168,169} "$series/"
export PYTHONPATH=test:scripts
for mode in endpoint partition; do
    "${j[@]}" test/check_stream_window.jl "${inputs[@]}" "$series" "$d/${mode}168" \
        "$OUT/verified-${mode}168" "$mode" 169
    diff -r "$d/verified-${mode}168" "$OUT/verified-${mode}168"
    python3 -B test/check_lw_endpoint.py - "$d/${mode}168" "$OUT/${mode}168.csv"
done
cmp "$d/partupdates168.csv" "$OUT/partition168.csv"
cmp "$d/updates168.csv" "$OUT/endpoint168.csv"
python3 -B test/check_lw_partition.py "$d/endpoint168" "$d/partition168" "$OUT/cmp168"
diff -r "$d/comparison" "$OUT/cmp168"
```

To rerun the solvers in separate processes use the two commands
below. Compare the new step rows and repeat the checks above with
the new directories. Step timings can change.

```bash
"${j[@]}" scripts/cloud_lw_endpoint.jl "${inputs[@]}" "$series" "$OUT/endpoint168" 168
"${j[@]}" scripts/cloud_lw_partition.jl "${inputs[@]}" "$series" "$OUT/partition168" 168
```
