# Can we remove LW from the inner gas iterations?

Yes in two matched tests. The [partitioned predictor](../../../../../../../../../scripts/cloud_lw_partition.jl)
uses the same angular estimates and fully coupled acceptance tests
as the [endpoint experiment](../README.md). It holds group 3 energy
and flux fixed while solving for the other variables. They still
enter every material evaluation. A separate solve then updates the
LW energy and flux at fixed material state. A fresh, unmasked Newton
solve checks the joint system and can correct it. A final check
requires the LW equations to remain resolved. The experiment
aborts if it cannot establish joint convergence. Only the inner
predictor omits the LW equations.

The comparison keeps the original relative tolerances even in the
separate group solve. This isolates the cost of including weak LW
directions inside every gas iteration. A full system check requires
its own factorization and linear solve. The method discards cached
factorizations whenever the active equations change. The experiment
also asserts that the predictor leaves every LW value unchanged.

| Measurement | [151 endpoint](cmp151/work.csv) | 151 partition | [161 endpoint](cmp161/work.csv) | 161 partition |
|---|---:|---:|---:|---:|
| GMRES in predictor | 1,055 | 28 | 1,512 | 54 |
| GMRES in joint checks | 127 | 98 | 292 | 269 |
| Total GMRES | 1,182 | 126 | 1,804 | 323 |
| Newton iterations | 44 | 14 | 59 | 25 |
| IR calls | 1,666 | 419 | 2,492 | 728 |
| Restricted updates before + after predictors | 3 + 7 | 3 + 8 | 1 + 9 | 1 + 5 |
| Step timer (s) | 547.2 | 446.5 | 617.2 | 480.6 |
| Compilation in timer (s) | 414.1 | 406.8 | 406.0 | 412.4 |

These are isolated cold solves on a shared machine. The step timer
includes restricted updates. GMRES counts omit those updates. A
warm, multi-step test is needed to measure sustained throughput.
All [four](partupdates151.csv) and [eight](partupdates161.csv) joint
checks passed on their first evaluation. The accepted state still
satisfies the original system. No separate weak-field threshold
was needed for either test.

Both methods start at the same original checkpoint for each pair
and reach the same two-word clock with the same proposal. Over
[151](cmp151/profiles.csv) and [161](cmp161/profiles.csv) the largest
changes are 9.10 × 10⁻¹¹ K in temperature, 7.22 × 10⁻¹⁶ in H₂ nuclei
fraction and 4.73 × 10⁻⁹ of peak LW energy density. There were zero
violations of the necessary thin flux bound on the
[69](verified-partition151/band.csv) and [68](verified-partition161/band.csv)
tested faces. The [151](verified-partition151/checked.csv) and
[161](verified-partition161/checked.csv) energy defects divided by
escaped H₂ energy were 4.78 × 10⁻⁷ and 4.38 × 10⁻¹⁰.

These controls are independent solver trials. Run 66 itself
[accepted 151](verified-endpoint151/checked.csv) with a larger
gas residual and [needed two steps](../audit/checked.csv) to reach
the second clock. The differences between these two prediction
methods are far smaller than either difference from Run 66.
Agreement at two weak-field checkpoints cannot establish the
accuracy of the physical model or behavior during source turn-on.
The [exposure estimate](README.md) can screen for a weak group.
Keep full checks at all strengths. Switch back to the coupled
predictor on failed or costly corrections.

## Repeat the checks

Use the [parent setup](../../README.md#reproduction) for the unpacked
series and the [retry setup](../README.md#verification) for the
161–162 input. Run from the verification checkout. Each solver
invocation needs a fresh process.

```bash
p="$v/retry"
w="$p/weak"
export PYTHONPATH=test:scripts
cp -R "$prior/checkpoint-150" "$v/checkpoint-151" "$OUT/read160/"
for k in 151 161; do
    series="$OUT/read160"
    control="$w/endpoint151"
    target=151
    if [ "$k" = 161 ]; then
        series="$OUT/retry161/input"
        control="$p/endpoint"
        target=162
    fi
    python3 -B test/check_lw_partition.py "$control" "$w/partition$k" "$OUT/cmp$k"
    diff -r "$w/cmp$k" "$OUT/cmp$k"
    python3 -B test/check_lw_endpoint.py - "$w/partition$k" "$OUT/partupdates$k.csv"
    cmp "$w/partupdates$k.csv" "$OUT/partupdates$k.csv"
    "${j[@]}" test/check_stream_window.jl "${inputs[@]}" "$series" "$w/partition$k" \
        "$OUT/verified-partition$k" partition "$target"
    diff -r "$w/verified-partition$k" "$OUT/verified-partition$k"
    "${j[@]}" scripts/cloud_lw_partition.jl "${inputs[@]}" "$series" "$OUT/partition$k" "$k"
    cmp "$w/partition$k/steps.csv" "$OUT/partition$k/steps.csv"
done
"${j[@]}" scripts/cloud_lw_endpoint.jl "${inputs[@]}" "$OUT/read160" "$OUT/endpoint151" 151
"${j[@]}" test/check_stream_window.jl "${inputs[@]}" "$OUT/read160" \
    "$w/endpoint151" "$OUT/verified-endpoint151" endpoint 151
diff -r "$w/verified-endpoint151" "$OUT/verified-endpoint151"
python3 -B test/check_lw_endpoint.py - "$w/endpoint151" "$OUT/updates151.csv"
cmp "$w/updates151.csv" "$OUT/updates151.csv"
python3 -B test/check_lw_exposure.py "$Y/config.toml" "$OUT/exp151.csv" "$w/endpoint151"
cmp "$w/exp151.csv" "$OUT/exp151.csv"
```
