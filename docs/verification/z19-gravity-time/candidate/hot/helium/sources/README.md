# Net chemistry in the central cell after releasing helium

For the [two schedules](../schedule/README.md), six independent
[checkpoint replays](matches.csv) recover both stages and exactly
reproduce the full accepted states, including step histories and
both H₂ convergence tests. The trials end at the times of Run 60
steps 338, 347 and 357. Each entry below covers **one accepted step**
ending at 357. Its duration differs between trials.

| Trial | Central ΔxH₂ | Direct rates | Required by conservation | Local kinetic solution |
|---|---:|---:|---:|---:|
| Balanced | −0.00171508 | +36.3860 | −0.00162917 | −0.00162917 |
| Half intervals | −0.00033485 | −8.24040 | −0.00033105 | −0.00033105 |

The last three columns are chemical production integrated over the
step, divided by final cell mass, in fraction units. ΔxH₂ also
reflects mass change and transport. The positive number above one
in the first row is an erroneous net source. Fast reactions nearly
cancel. Even direct evaluation at the stored Float64 composition
can give a very large residual. Summing Float32 explorer channels
can introduce another error.

## Test of two alternatives

The [stage table](rows.csv) uses species indices 1 through 6 for
H⁺, H₂, He⁺, He²⁺, D⁺ and HD. The [report](report.csv) weights each
stage impulse by its evaluation mass. The first also gets the
TR-BDF2 history coefficient 1+B. The result is divided by final mass.
The same weighting applies to the measured residual, required minus raw.

* **Conservation.** For the recorded state add the time difference
  of each conserved species mass to the outward transport terms.
  Multiply by stage duration and divide by stage evaluation mass.
  This gives `required`. It uses no chemical rates.
* **Local kinetics.** Hold density, temperature, radiation, columns,
  nuclear composition, the metal ion background, advection and mixing
  fixed. Recompute atomic kinetics and solve all six species together.
  If q is the change from evaluated abundance z, solve
  `c + new_mass / (stage_mass θ) q = h rates(z + q)`. Here h is
  the stage duration and θ is ½ or 1. The left side uses differences
  of conserved products, with the corrected first stage carried
  into the second. The constant c can therefore differ from
  `required`. The [independent check](../../../../../../../test/check_stage_sources.py)
  reconstructs those products directly in decimal arithmetic.

The 128- and 256-bit finite-difference Newton solutions give the
same Float64 kinetic impulses for all 72 samples. The table inputs
and original thermodynamic data still have their native precision.
At 256 bits the maximum absolute stage residual is 3.76 × 10⁻⁶⁰
or less. The largest abundance correction is 9.31 × 10⁻¹⁶ or less.
Recomputing thermodynamics after rounding the corrected fractions
changes pressure by at most 7.21 × 10⁻¹⁶ relative and specific
internal energy by at most 0.00660 erg g⁻¹.

The maximum absolute stage discrepancy from the kinetic solution
is 2.48 × 10⁻¹⁵ for conservation alone. One Float64 Newton update
using automatic differentiation, reporting the source from the
corrected left side (`linear`), gives 1.49 × 10⁻¹⁵. That update
[cost](cost.csv) 0.37–0.43 ms and 50,032 allocated bytes for both
stages of one cell in a single warm measurement per step.

Use conservation for an accepted-step net budget where both stages
and transport are available. Keep the kinetic check independent.
Agreement in absolute fraction units can hide relative errors in
trace species. The check is conditional on the saved environment.
It neither validates the individual forward and reverse channels
nor justifies replacing the coupled residual by a storage identity.
No corrected state enters a simulation.

## Reproduction

Use the [schedule setup](../schedule/README.md) with S at `7dafa1ed`.
Name the balanced and half interval output directories
`ion-357-balanced` and `ion-357-2` under OUT.

```bash
a="$OUT/ion-357-balanced"
b="$OUT/ion-357-2"
stage="$OUT/stages-357"
o="$OUT/sources-357"
"${solver[@]}" scripts/cloud_trial_stages.jl "$TABLES" "$Z" "$pin" "$stage" \
  "$a" 357 369 "$b" 357 384 "$a" 347 356 "$b" 347 359 "$a" 338 339 "$b" 338 341
"${solver[@]}" scripts/cloud_local_chemistry.jl --sources "$TABLES" "$Z" "$pin" "$stage" "$OUT" "$o"
python3 -B test/check_stage_sources.py "$Z" "$d" "$stage" "$OUT" "$o" "$o/report.csv"
cmp "$stage/matches.csv" "$p/sources/matches.csv"
for file in rows report
do
  cmp "$o/$file.csv" "$p/sources/$file.csv"
done
```
