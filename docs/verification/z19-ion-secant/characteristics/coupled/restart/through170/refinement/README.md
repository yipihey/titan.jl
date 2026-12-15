# Time resolution during rapid three-body formation

The [Run 66 chemistry audit](../chemistry/integrated.csv) identified
step 167 as the largest local reaction exposure between 160 and
170. Three trials reread the original [166 checkpoint](../checkpoint-166/sha256)
and covered its proposed 2.0345147295421422 × 10⁹ seconds in
one, two and four equal steps. Each started with fresh workspaces.
A single Julia process shared compiled code. All three paths
reached the same two-word clock, including the low word.
None retried or modified the coupled acceptance criteria.

## Results

| Difference between successive resolutions | One to two | Two to four |
|---|---:|---:|
| Maximum temperature change (K) | 0.02363 | 0.007232 |
| Maximum relative density change | 2.878 × 10⁻⁴ | 7.406 × 10⁻⁵ |
| Maximum absolute change in H₂ nuclei fraction | 1.258 × 10⁻⁴ | 3.129 × 10⁻⁵ |
| Relative change in total H₂ escape | −4.117 × 10⁻⁴ | −1.007 × 10⁻⁴ |
| Maximum change in LW energy over finer peak | 1.259 × 10⁻⁴ | 2.956 × 10⁻⁵ |
| Maximum change in LW flux over finer absolute peak | 1.054 × 10⁻⁴ | 2.496 × 10⁻⁵ |

The [native profile differences](profiles.csv) shrink by factors
of 3.27 to 4.26. The [relative density and escape differences](audit/matched.csv)
use the coarser solution as denominator. The H₂ fraction and
escape changes shrink by roughly four on halving the duration,
consistent with second-order time convergence over this interval.
Different shells realize the maxima. A single interval gives
no global error bound.

Comparing [the same full step](coincidences.csv) with Run 66,
changing the solver moved temperature by at most 1.30 × 10⁻⁸ K
and H₂ nuclei fraction by 1.74 × 10⁻¹³. The full step took
406 GMRES iterations against 2,311 in Run 66. The group 3
energy change reached 0.112% of the reference peak in shell 1.
The measured and angularly required first-face luminosities
were 2.1120 and 4.1567 erg s⁻¹ in Run 66 and 2.112087 and
2.112085 erg s⁻¹ with the partitioned solver. A small effect
on chemistry does not guarantee an accurate radiation field.

The [joint solves](audit/centres.csv) passed all 58 incoming checks.
All [463 tested thin faces](audit/band.csv) satisfied the necessary
flux bound. The [energy defect](audit/checked.csv) divided by
integrated H₂ escape was 1.16 × 10⁻⁹, 1.14 × 10⁻⁸ and 1.45 × 10⁻⁹
at the three resolutions. That diagnostic did not decrease
monotonically. It measures conservation and cannot replace the
profile comparison.

## Reproduction

Use the [parent setup](../README.md#reproduction) with a fresh output
directory. The verification uses only the original 166 checkpoint,
the three trial paths, the [170 archive](../README.md) for the
coincident endpoint test and the original inputs.

```bash
export PYTHONPATH=test:scripts
d="$v/refinement"
for n in 1 2 4; do
    python3 -B test/check_lw_endpoint.py - "$d/split$n" "$OUT/check$n.csv"
    cmp "$d/check$n.csv" "$OUT/check$n.csv"
    python3 -B test/check_lw_exposure.py --held "$Y/config.toml" "$OUT/held$n.csv" "$d/split$n"
    cmp "$d/held$n.csv" "$OUT/held$n.csv"
done
"${j[@]}" test/check_lw_endpoint_series.jl --partition-refine "${inputs[@]}" \
    "$v" "$OUT/audit167" 167 "$d"/split{1,2,4}
diff -r "$d/audit" "$OUT/audit167"
python3 -B test/check_lw_convergence.py "$OUT/audit167" "$d"/split{1,2,4} \
    "$OUT/profiles.csv" "$v" "$OUT/coincidences.csv"
cmp "$d/profiles.csv" "$OUT/profiles.csv"
cmp "$d/coincidences.csv" "$OUT/coincidences.csv"
```

To regenerate the three solutions, run the experiment once and
repeat the checks on the resulting directories.

```bash
"${j[@]}" -L scripts/partition_refinement.jl scripts/cloud_lw_partition.jl \
    "${inputs[@]}" "$v" "$OUT/refine167" 167
for n in 1 2 4; do cmp "$d/split$n/steps.csv" "$OUT/refine167/split$n/steps.csv"; done
```
