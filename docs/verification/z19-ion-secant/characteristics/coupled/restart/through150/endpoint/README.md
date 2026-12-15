# Repeat of the BDF starting estimate at Run 66 step 141

From the original [checkpoint at 140](../../through140/checkpoint-140/sha256)
the [same experimental LW solve](../../through140/endpoint/README.md)
accepted the entire 1.469139702 × 10⁹ s proposal and reached both
clock words of reference step 142. It changed neither the controller
nor the angular source. All eight [full-system checks](updates.csv)
following the fixed-material corrections succeeded. No trial state
was used to continue Run 66.

| Work and diagnostics at the same clock | Reference 141–142 | Trial 141 |
|---|---:|---:|
| Accepted steps | 2 | 1 |
| Newton retries | 1 | 0 |
| Newton iterations on accepted attempts | 104 | 57 |
| GMRES iterations across all attempts | 5,049 | 1,669 |
| H₂ transfers excluding cache hits | 13 | 10 |
| Adjusted absolute imbalance / H₂ escape | 3.59 × 10⁻⁷ | 2.00 × 10⁻¹⁰ |
| Peak LW energy density (erg cm⁻³) | 7.766 × 10⁻²² | 2.071 × 10⁻²² |

The [matched states](audit/matched.csv) differ in gas temperature
by at most 0.00597 K and in density by at most 2.40 × 10⁻⁵ relative
to the reference. H₂ escape increases by 5.93 × 10⁻⁵ in relative
terms. Both [thin-face checks](audit/band.csv) satisfy the necessary
bound, but the largest normalized flux mismatch falls from 6.55 × 10⁻⁵
to 3.01 × 10⁻¹¹. The peak LW energy density is 73.3% lower. The
[work ledger](audit/checked.csv) counts GMRES separately from the
dense restricted solves. No wall-time speedup follows from GMRES
counts alone.

## Reproduction

Start with the [stored archive commands](../README.md#reproduction)
and the pinned environment. Use fresh output paths. The native
bundles supply the angular state. The profiles alone cannot do so.

```bash
p="$v/endpoint"
ref="$OUT/read150"
cp -R "$a/checkpoint-140" "$v"/checkpoint-{141,142} "$ref/"
python3 -B test/check_lw_endpoint.py - "$p/trial" "$OUT/updates141.csv"
cmp "$p/updates.csv" "$OUT/updates141.csv"
"${j[@]}" test/check_stream_window.jl "${inputs[@]}" "$ref" "$p/trial" \
    "$OUT/verified141" endpoint 142
diff -r "$p/audit" "$OUT/verified141"
```

To regenerate the trial, run the command below and repeat those
checks with `$OUT/endpoint141` in place of `$p/trial`.

```bash
"${j[@]}" scripts/cloud_lw_endpoint.jl "${inputs[@]}" "$ref" "$OUT/endpoint141" 141
```
