# Time resolution at step 200

## A fixed interval during three-body formation

The central fraction of hydrogen nuclei in H₂ has risen to 97.15%.
Start from [checkpoint 199](../checkpoint-199/sha256). Each independent
trial covers 115,460,843.46634564 s (3.659 yr) on the same 100 cells.
All [three runs](audit/checked.csv) reach both words of the reference
clock without a retry. They use the experimental material predictor,
LW correction and full joint check. No experimental state enters Run 66.

Changing the nonlinear solver alone at [the same step size](coincidences.csv)
changes temperature by at most 1.59 × 10⁻¹⁰ K, the H₂ fraction by
8.89 × 10⁻¹⁶ and the LW energy by 3.14 × 10⁻⁷ of the reference peak.
The [single step](split1/steps.csv) uses 68 Newton iterations and
834 GMRES iterations compared with [80 and 2,307](../leg/steps.csv).
Both estimates of the local time error are 0.3863 of tolerance.
This comparison excludes the separate compact preconditioner experiment.

## How much does halving the timestep change the solution?

| Difference | One to two | Two to four | Reduction factor |
|---|---:|---:|---:|
| Maximum temperature change (K) | 0.24417 | 0.06539 | 3.73 |
| Maximum relative density change | 6.970 × 10⁻⁴ | 1.794 × 10⁻⁴ | 3.89 |
| Maximum absolute H₂ fraction change | 3.401 × 10⁻⁵ | 8.777 × 10⁻⁶ | 3.87 |
| Relative change in integrated H₂ escape | −3.861 × 10⁻⁵ | −9.270 × 10⁻⁶ | 4.17 |

The [maximum temperature difference](profiles.csv) moves from
shell 2 to 13. The [density and escape comparisons](audit/matched.csv)
use the coarser solution as denominator. The factors are consistent
with second order on this interval. The [earlier comparison](../../through180/refinement/README.md)
gave only 2.25 for temperature. Neither test bounds accumulated
trajectory error or checks spatial convergence.

All 105 incoming checks and [385 thin face tests](audit/band.csv)
passed. The largest change between held and corrected LW energy
was 9.78% of the corrected peak. The largest change in unshielded
forward dissociation rate times step duration was 2.56 × 10⁻⁹ or
less across the [one](held1.csv), [two](held2.csv) and [four](held4.csv)
step trials. This frozen-gas diagnostic assumes unit shielding factor.
The [explorer diagnostic](../lw/lw-step.csv) uses the net reaction
rate at each accepted endpoint, including shielding and reverse reactions.
Neither is an error bound.

## Competition between chemical binding and line loss

[Instantaneous powers](power.csv) use the same definitions as at
[step 180](../../through180/refinement/README.md#instantaneous-heating-and-cooling).
The native central values reproduce the [archived rates](../chemistry/power.csv)
at their stored precision and the original surface luminosity exactly.
The single trial and the reference agree on both central powers to
within 6 × 10⁻¹³ in relative terms.

Quartering the duration raises central binding power by 0.1955%
and lowers line loss by 0.2793%. Their ratio rises from 58.466%
to 58.745%. The instantaneous escaping power falls by 0.00247%.
Shell 53 contributes 12.68% of positive shell losses at every
resolution. The sum of absolute adjusted energy defects relative
to integrated line escape is 7.76 × 10⁻⁸, 2.95 × 10⁻⁸ and
7.09 × 10⁻⁸ respectively. This measure is not monotonic.

## Reproduction

Use the [parent setup](../README.md#reproduction) and a fresh output
directory. The archived trial states are independent of the saved
reference continuation. Rebuild all comparison and diagnostic tables.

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
    "$v" "$OUT/audit200" 200 "$d"/split{1,2,4}
diff -r "$d/audit" "$OUT/audit200"
python3 -B test/check_lw_convergence.py "$OUT/audit200" "$d"/split{1,2,4} \
    "$OUT/profiles.csv" "$v" "$OUT/coincidences.csv"
cmp "$d/profiles.csv" "$OUT/profiles.csv"
cmp "$d/coincidences.csv" "$OUT/coincidences.csv"
"${j[@]}" test/check_h2_refinement.jl "${inputs[@]}" "$v" "$d" "$OUT/power200" 200
cmp "$d/power.csv" "$OUT/power200/power.csv"
```

To regenerate the three solutions, run the experiment once and
repeat the checks on the resulting directories.

```bash
"${j[@]}" -L scripts/partition_refinement.jl scripts/cloud_lw_partition.jl \
    "${inputs[@]}" "$v" "$OUT/refine200" 200
for n in 1 2 4; do cmp "$d/split$n/steps.csv" "$OUT/refine200/split$n/steps.csv"; done
```
