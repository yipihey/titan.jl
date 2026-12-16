# Time resolution at step 180

The [chemical exposure](../chemistry/integrated.csv) was largest
in shell 55 at this endpoint over the 171–180 interval. Starting
from [179](../checkpoint-179/sha256), the partition solver covered
the same proposed 1.0812245423826058 × 10⁹ s once, twice at half
duration, and four times at quarter duration. Each resolution
reread the original state and started with fresh workspaces.
The calculations shared a process and compiled code. All three
reached both words of the same clock without a retry.

## Solver change at fixed duration

At the [full duration](coincidences.csv), changing the solver
alone changed temperature by at most 4.30 × 10⁻¹¹ K, and the
fraction of hydrogen nuclei in H₂ by at most 1.39 × 10⁻¹⁵.
The maximum change in LW energy was 1.58 × 10⁻⁵ of the
reference peak. The full partition step used 569 GMRES iterations
and 1,299 IR calls versus [2,458 and 2,918](../leg/steps.csv)
in Run 66. Both gave an embedded estimate of 0.322 of tolerance.
This is a single-interval comparison. It isolates the solver
change from the [adaptive time grid](../interval/README.md).

## Time refinement with the same solver

| Difference | One to two | Two to four |
|---|---:|---:|
| Maximum temperature change (K) | 0.05698 | 0.02535 |
| Maximum relative density change | 4.496 × 10⁻⁴ | 1.162 × 10⁻⁴ |
| Maximum absolute H₂ fraction change | 2.143 × 10⁻⁴ | 5.395 × 10⁻⁵ |
| Relative change in integrated H₂ escape | −4.358 × 10⁻⁴ | −1.075 × 10⁻⁴ |
| Maximum LW energy change over finer peak | 1.423 × 10⁻⁴ | 2.802 × 10⁻⁵ |
| Maximum LW flux change over finer absolute peak | 1.400 × 10⁻⁴ | 2.923 × 10⁻⁵ |

The [H₂ fraction difference](profiles.csv) peaks in shell 2 in
both comparisons and shrinks by a factor of 3.97. The [density
and escape differences](audit/matched.csv) use the coarser state
as denominator. They shrink by factors of 3.87 and 4.06. These
changes are consistent with second-order convergence for those
quantities over this interval.

The temperature difference shrinks by only 2.25. Its maximum
moves from shell 1 to shell 20 in the nearly isothermal core.
From the full step to the four quarter steps the largest
temperature change is 0.08233 K. The embedded error estimate
falls by about four on halving the duration, reaching 0.0172 to
0.0205 across the quarter steps. It does not establish a common
convergence order for all fields. More refinement is needed
before extrapolating temperatures.

All [78 incoming checks](audit/centres.csv) succeeded. All
[438 tested thin faces](audit/band.csv) satisfied the necessary
flux bound. The [absolute energy defects](audit/checked.csv)
summed over steps relative to integrated H₂ escape were
3.35 × 10⁻⁸, 1.06 × 10⁻⁸ and 3.66 × 10⁻⁸ at the three resolutions.
Conservation error did not fall monotonically.

## Instantaneous heating and cooling

The [endpoint replay](power.csv) uses the native states for Run 66
(`parts=0`) and the three experiments. It checks the two central
rates against the independent [binary export](../chemistry/power.csv)
at its stored precision and the reference surface luminosity exactly.
The column `centre` measures neutral net H₂ formation times the
dissociation energy per unit gas mass. Both it and `cooling` are in
erg g⁻¹ s⁻¹. The columns `binding`, `total` and `escape` are the
volume integrals of the binding rate and net H₂ line loss, and the
outer line luminosity, in erg s⁻¹. The binding diagnostic tracks a
contribution already in the equation of state.

With a single step both central rates agree with Run 66 to within
6 × 10⁻¹⁴ in relative terms. Quartering the step raises binding
by 0.0360% and lowers cooling by 0.0950% at the centre. Their
ratio increases from 93.557% to 93.680%. The instantaneous
luminosity falls by 0.00699%. Shell 56 accounts for 12.93% of
the sum of positive shell losses at all resolutions. These numbers
test time resolution on one mesh. They do not test grid convergence.

## Reproduction

Use the [parent setup](../README.md#reproduction) with a fresh output
directory. The verification uses only the original 179 checkpoint,
the three trial paths, the [180 archive](../README.md) for the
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
    "$v" "$OUT/audit180" 180 "$d"/split{1,2,4}
diff -r "$d/audit" "$OUT/audit180"
python3 -B test/check_lw_convergence.py "$OUT/audit180" "$d"/split{1,2,4} \
    "$OUT/profiles.csv" "$v" "$OUT/coincidences.csv"
cmp "$d/profiles.csv" "$OUT/profiles.csv"
cmp "$d/coincidences.csv" "$OUT/coincidences.csv"
"${j[@]}" test/check_h2_refinement.jl "${inputs[@]}" "$v" "$d" "$OUT/power180" 180
cmp "$d/power.csv" "$OUT/power180/power.csv"
```

To regenerate the three solutions, run the experiment once and
repeat the checks on the resulting directories.

```bash
"${j[@]}" -L scripts/partition_refinement.jl scripts/cloud_lw_partition.jl \
    "${inputs[@]}" "$v" "$OUT/refine180" 180
for n in 1 2 4; do cmp "$d/split$n/steps.csv" "$OUT/refine180/split$n/steps.csv"; done
```
