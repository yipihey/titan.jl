# Why the two largest energy errors passed Newton convergence

Both [independent replays](replay.log) reproduce all four complete accepted
states exactly. Each starts with a cold H₂ cache. The first transfer of
each pair replaces one reuse. The second step has the original cache
history. The solver and inputs are those of [Run 60](../../README.md).

| Step | Method | Gas residual (erg) | Escaped minus held (erg) | Max gas defect in acoustic units | Final exit |
|---:|---|---:|---:|---:|---|
|175|BE|−1.280e39|−8.05e28|1.575e−5|rescue|
|176|BE|−1.567e34|−7.26e36|4.834e−14|ordinary|
|178|TR-BDF2|+6.529e34|−4.79e36|8.701e−14|ordinary|
|179|TR-BDF2|−1.941e39|−7.73e36|2.399e−5|rescue|

At both 175 and 179 the first endpoint field refresh required another
material solve. Its thermal change was [1.575e−5](175/closure.csv) and
[2.395e−5](178/closure.csv). Each second solve accepted a single
Cauchy correction with maximum scaled update [9.68e−13](175/solves.csv)
and [1.70e−14](178/solves.csv). The final transfer changed little.
Its thermal change fell to 7.06e−12 and 1.09e−11. This tests consistency
of successive radiation fields. A gas residual of almost the original
size remained on the same local energy scale.

The [Newton exit](175/exits.csv) used the largest absolute row divided
by its frozen solver scale and multiplied by its weight. At step 175
this was 1.219e−7 in the gas row at zone 44. At [179](178/exits.csv)
it was 1.866e−7 at zone 1. Both pass the rescue limit of half the
configured Newton tolerance, 5e−7. Multiplying each gas row by the
stage duration and dividing by the cell mass times sound speed squared
gives maxima at [zone 21](175/gas.csv) and [zone 15](178/gas.csv).
The largest absolute gas energy error occurred in zone 56 both times.
These are three different ways to locate a large residual.

[Checked totals](checked.csv) include the endpoint gas residual and,
for TR-BDF2, the midpoint residual weighted by 1 + B_BDF. Only the last
material solve of each accepted stage contributes. No zones combined
gas and radiation energy rows in these replays. The reevaluation gap
compares the held residual recalculated by the transfer routine with
the accepted Newton rows at the stage of maximum acoustic defect.
The remaining budget includes all other equations and summation error.
The [separate BE decomposition](../../fallback/balance.csv) agrees on
the leading contribution. These results localize a stopping issue.
They do not establish the accuracy of the underlying time discretization.

## Reproduce

Use the prefix and environment from the [interval check](../README.md)
and the exact solver project G. The observer changes the in-memory
solver only for logging. Timing columns depend on the machine.

```bash
pin="$OUT/through193/prefix.sha256"
p=docs/verification/z19-gravity-time/recovery/exits
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/cloud_retry_trace.jl --exits "$TABLES" "$Z" "$pin" "$OUT/exits" 2.840184e14 175 178
python3 -B scripts/cloud_exit_balance.py "$Z" "$pin" "$OUT/exits" 175 178 | cmp - "$p/checked.csv"
python3 -B test/check_cloud_exits.py "$Z" "$pin"
```
