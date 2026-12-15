# Helium production suppressed in Run 60

Central He⁺ stayed at 1.5743945140727157 × 10⁻²⁷ of helium from
step 319 through 516. He²⁺ stayed at 1.4169874376846997 × 10⁻⁹⁰
from 321. The [history](history.csv) reports shell 1 and the shell
with the largest discrepancy for each endpoint. The independent
rate check covers all 100 shells at each of 207 endpoints. The
public explorer labels this run diagnostic.

The [coupled replays](release/README.md) recover helium production.
At the time of step 347 the central temperature decreases by 36.7 K.
An [earlier change at 266](step266/README.md) affects trace He²⁺
and the sixth radiation group without changing the iteration count.
The [two-stage source audit](sources/README.md) tests whether the
large hot-core reaction residuals persist after helium is released
and how accurately the net source can be recovered.
The [explorer comparison](explorer/README.md) includes both corrected
trajectories through the time of 357 and checks the downloadable data.
The [free comparison through 458](free458/README.md) follows the
coupled response without intermediate output times.

## Identifying the failure

The [stage records](stages.csv) compare the final Newton decision
and a fresh residual evaluation in the two stages of four replays.
All four recover the original endpoint. All 4,800 chemical rows
were checked. Both central helium rows are excluded from the
linear solve at the recorded decisions. In the last stage of 458
the He⁺ row has a negative residual, corresponding to production.
Its magnitude divided by the row scale is 0.2045. Multiplication
by the abundance weight 1.5744 × 10⁻¹⁹ brings that down to
3.22 × 10⁻²⁰ against a tolerance of 10⁻⁶. The mask covers 22
shells for He⁺ and 35 for He²⁺ there.

For an independent local diagnostic let x and y denote He⁺ and
He²⁺ fractions. The net transitions are S₁(1−x−y)−A₁gx and
S₂x−A₂y, respectively equal to dx/dt + dy/dt and dy/dt.
S and A have units s⁻¹. The fraction g of He⁺ in its ground
state enters recombination to He I in AtomSolve. Holding g and
the coefficients fixed, stationary fractions are proportional
to (A₁gA₂, S₁A₂, S₁S₂). This excludes transport and feedback.
At 347, 458 and 516 this diagnostic gives central x of 0.01330,
0.3868 and 0.4818. No equilibrium assumption enters the evolution.

## Local sensitivity and roundoff

The [local solves](local.csv) vary either H₂ and HD alone or all
six species in one central stage at a time. They retain the existing
atomic and chemical equations, recomputing atomic rates and electron
feedback. Fixed inputs include density, temperature, stage history,
radiation, columns, nuclear composition, the metal ion background,
advection and mixing. The stage storage response to a change in the
evaluated fraction is the new mass divided by θ times that change.
The reported gaps use stage interval divided by stage mass to convert
rate residuals to fractions. These gaps have no quadrature weight.

At 66,623 K and 0.12948 g cm⁻³ in the last stage of 458 the six
species solution gives x = 0.38313 and y = 0.003429. The local
[changes](effects.csv) include +0.644% gas pressure, +5.31% electron
density and +4.04 × 10¹¹ erg g⁻¹ specific internal energy.
An evolving temperature and radiation field can change these results.

Even solving only H₂ and HD, an abundance shift of 2.54 × 10⁻¹⁶
matters here. Rounding that root to one Float64 per species leaves
a maximum gap of 1.59. Retaining a second Float64 for the remainder
reduces it to 1.38 × 10⁻¹⁶ with high precision rate evaluation.
The calculation repeats at 128 and 256 bits with the same input
tables. This experiment isolates representation error. It does
not establish the cost or accuracy of a production implementation.
None of the local solutions is written into a checkpoint.

## Reproduction

Use the [Run 60 environment](../../README.md) with a fresh output
directory. Verify the prefix as in the [retry audit](../retries/README.md).
The following commands run from the verification checkout.

```bash
set -eo pipefail
p=docs/verification/z19-gravity-time/candidate/hot/helium
d="$OUT/through516"
pin="$d/prefix.sha256"
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G")
"${j[@]}" scripts/cloud_helium.jl "$TABLES" "$Z" "$pin" "$OUT/raw.csv" 310 516
python3 -B test/check_cloud_helium.py "$Z" "$d" "$OUT/raw.csv" | cmp - "$p/history.csv"
t="$OUT/ion-trace"
"${j[@]}" scripts/cloud_radiation_trace.jl "$TABLES" "$Z" "$pin" "$t" 1 458 347 332 357 --ions
"${j[@]}" scripts/cloud_local_chemistry.jl "$TABLES" "$Z" "$pin" "$t" "$OUT/local.csv" 332 347 357 458
cmp "$OUT/local.csv" "$p/local.csv"
python3 -B test/check_local_chemistry.py "$Z" "$d" "$t" "$OUT/local.csv" "$OUT/verified"
for f in stages effects
do
  cmp "$OUT/verified/$f.csv" "$p/$f.csv"
done
```
