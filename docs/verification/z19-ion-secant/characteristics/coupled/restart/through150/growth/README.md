# Testing the growth limits in 5c940226 after two retries

The [original run](../README.md) retried 143 twice and 144 once.
To test the growth limits alone, repeat step 143 from checkpoint
142 with the [same driver as the earlier comparison](../../through130/growth/README.md).
The material state excluding the next proposal, the IR angular
digest, and the source history after 143 match exactly. The
comparison runs through the two-word clock of reference 148,
a span of 9.92441 × 10⁸ s. No trial state enters the explorer.

At 143 the original controller holds the accepted duration of
2.20371 × 10⁸ s. The [new policy](trial/growth.csv) selects 90%,
1.98334 × 10⁸ s. Step 144 accepts this without a retry, requiring
1,362 GMRES iterations compared with 2,800 in Run 66. The latter
includes a failure and accepts only 1.10185 × 10⁸ s. This comparison
identifies a benefit of the first recovery cut at this state.

On the next five decisions, the larger retained stage took
23, 24, 19, 21 and 18 Newton iterations. The trial applied the
0.85 factor each time. The last interval was shortened to match
the target clock. This last duration is specific to the comparison.

| Whole interval | Original | Growth trial |
|---|---:|---:|
| Accepted advances | 6 | 7 |
| Newton retries | 3 | 2 |
| Newton iterations on accepted attempts | 234 | 269 |
| GMRES iterations including retries | 10,990 | 10,728 |
| IR sweep requests | 14,187 | 13,516 |
| H₂ transfers excluding hits | 42 | 44 |
| Adjusted absolute imbalance / H₂ escape | 3.34 × 10⁻⁸ | 2.66 × 10⁻⁸ |

At [equal time](audit/matched.csv) the maximum absolute temperature
difference was 2.95 × 10⁻⁵ K. Integrated H₂ escape changed by
−2.63 × 10⁻⁷ in relative terms. The [work ledger](audit/checked.csv)
shows a 2.38% reduction in linear iterations and a 15.0% increase
in accepted Newton iterations. The smaller number of retries alone
overstates the benefit. On the earlier 126–128 interval the full
growth rule increased linear work. Keep the reference rule while
testing the solver that causes the retries. This trial does not
evaluate the other changes in that commit.

## Reproduction

Use the [parent setup](../README.md#reproduction) including the full
unpacked step table through 150 and the pinned solver. Use a fresh
copy of that series to avoid duplicating existing bundles. For the
stored comparison use `leg="$v/growth/trial"` and skip the simulation.

```bash
ref="$OUT/read150"
cp -R "$v"/checkpoint-{142,143,144,145,146,147,148} "$ref/"
leg="$OUT/growth148"
"${j[@]}" scripts/cloud_stream_growth_window.jl "${inputs[@]}" "$leg" \
    "$ref/checkpoint-142" "$ref/steps.csv" 148
cmp "$v/growth/trial/growth.csv" "$leg/growth.csv"
cmp "$v/growth/trial/steps.csv" "$leg/steps.csv"
"${j[@]}" test/check_stream_window.jl "${inputs[@]}" "$ref" "$leg" "$OUT/check-growth" growth 148
diff -r "$v/growth/audit" "$OUT/check-growth"
```
