# Faster infrared transport at small optical depth

In the [profile of step 151](profile/profile.csv), replaying the parent
warmed the code before sampling. The [step timer](profile/cost.csv)
measured 106.91 s and 2.04 GB allocated over the solve. Peak process
RSS including Julia was 7.06 GB. The transport object occupied
34.19 MB, including 9.29 MB of scratch space. The [flat profile](profile/flat.txt.gz)
contains 3,369 samples across the two transport calls and 6,535 in
the solver step. Counts are inclusive. The profiler sampled at 10 ms.
Use the paired measurements below to judge the speed change.

## Why five terms?

In the four series used for a flight of optical depth t, all terms
alternate and decrease for 0 ≤ t ≤ 2⁻¹⁶. The largest omitted coefficient
at order five is 1/(5! × 8) from the second moment. Truncating after
order four bounds the value remainder by t⁵/960 and the first derivative
remainder by 5t⁴/960. At the chosen binary split these are at most
8.62 × 10⁻²⁸ and 2.83 × 10⁻²². Both are far below the rounding error
of the order-one coefficients. The split is deliberately inside the
range where these bounds are small. No change is made to attenuation,
line transfer, ray sampling, history reduction or material tolerances.
Larger depths and nested derivatives use the full polynomial.

The test compares values and first derivatives with the original
evaluation and with high precision arithmetic near zero and on both
sides of the split. It then reproduces the [angular history](history.csv)
for 320 accepted stages. Each stage also checks pressure, energy and
power. For both stages of steps 1, 73, 133, 151 and 160 it checks
one additional directional derivative, perturbing extinction and
source together in proportion to their values. All comparisons with
the original Float64 results passed exactly on this machine. The
analytic truncation bounds do not guarantee identical rounding on
other inputs or processors.

Across [eight alternating pairs](timings.csv) per sampled stage the
[median time savings](summary.csv) were 13.51% for ordinary sweeps
and 41.91% for the directional derivative. The shorter branch won
78 of 80 and 80 of 80 pairs respectively.

## Whole steps

The [step timers](whole.csv) for 151 and 152 together fell from
206.82 s to 161.31 s, a 22.00% saving. Both steps were faster. Peak
process RSS rose from 6.82 GB to 7.06 GB. The trials ran concurrently
on one thread each and shared the machine with other work. Two timings
cannot establish an average saving over collapse.

Both processes repeated step 150 from 149 to warm the solver. They
then started from the original 150. For each of 150, 151 and 152 the
driver checked the complete step row, native material state, stage
datasets, angular digest and all radiation source slabs against
Run 66. The [control](direct/verified.csv) and the [short version](short/verified.csv)
write separate trial contracts. No state enters the reference calculation.

## Reproduction

Use the [parent setup](../README.md#reproduction), including the
unpacked archive and original single-thread environment. Run the
variants in separate Julia processes. Timings depend on machine load.

```bash
ref="$OUT/read160"
cp -R "$prior"/checkpoint-{149,150} "$v"/checkpoint-{151,152} "$ref/"
"${j[@]}" -L scripts/profile_stream.jl scripts/cloud_stream_observe.jl \
    "${inputs[@]}" "$ref" "$OUT/profile151" 150 151
"${j[@]}" test/bench_ir_thin.jl "$ref" "$OUT/bench" 160 1 73 133 151 160
cmp "$OUT/bench/history.csv" "$v/short-sweep/history.csv"
for variant in direct short; do
    "${j[@]}" scripts/cloud_stream_short.jl "$variant" "${inputs[@]}" \
        "$ref" "$OUT/bench/$variant" 150 152
    cmp "$OUT/bench/$variant/verified.csv" "$v/short-sweep/$variant/verified.csv"
done
PYTHONPATH=test:scripts python3 -B test/check_ir_thin.py "$v" "$OUT/bench" \
    "$OUT/summary.csv" "$OUT/whole.csv"
```
