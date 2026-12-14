# Restricting excessive radiation decreases in the fallback solve

This [offline sequence](sequence.csv) reproduces Run 60 step 173
from 172, then advances independently to the same two-part time
as Run 60 step 193. It takes five TR-BDF2 steps with no halving
or backward Euler fallback. The warm-up is excluded throughout.
This comparison covers 69.55 simulated years of one cloud.

| Quantity | Run 60 | [Gas check](../repeats/window/README.md) | Gas check and selective refit |
|---|---:|---:|---:|
| Steps | 20 | 21 | 5 |
| GMRES iterations | 28,633 | 32,160 | 5,940 |
| H₂ transfers | 112 | 229 | 30 |
| Newton retries | 8 | 6 | 0 |
| Wall time in steps (s) | 1,194.22 | 1,503.20 | 252.72 |
| Absolute imbalance in ppm of H₂ escape | 11.07 | 0.123 | 0.314 |
| Escaping H₂ energy (10⁴⁴ erg) | 2.97734 | 2.97631 | 2.97634 |

These [totals](summary.csv) measure both different Newton searches
and different time grids. The ratio of 4.73 in elapsed wall time
is a single sample with one thread per process on a shared machine.
In a [fresh process](control.csv) the one-part control took 260.02 s
and reproduced all five checkpoints under `h5diff`, including the
controller, angular history and level populations. The original and
refitted search records matched exactly, as did the gas checks and
all profile comparisons. This establishes repeatability on this host.
The [cost file](cost.csv) includes a separate warm-up row. Its
peak process RSS includes compilation and trial instrumentation.

## Mechanism and limits

At [six fallback sites](attempts.csv), three ordinary projected
directions passed. At the other three, all 12 damping trials failed.
The [refit](../energy/README.md) selects only radiation decreases
beyond the exact inverse branch of the positivity map. It retains
large positive changes. Refit the original linear model after adding
the offending entries to the penalty, keeping all physical equations.
New entries can violate the condition on each pass. The [observed
counts](restrictions.csv) were 25, 12 and 17 across 5, 3 and 4 passes.
All three refits passed a fresh nonlinear evaluation on the first
trial and repeated it identically. No residual tolerance changed.

The [refits](refits.csv) reduce weighted merit. This does not ensure
that the gas residual falls in the same iteration. At step 175 solve
11 its magnitude increased from 9.78e36 to 1.00e37 erg. Solve 12
closed the stage. All [accepted stages](checked.csv) satisfied the
additional gas test with peak local defect 5.16e−13 rounded up and
zero repeats. Escaping minus held H₂ energy was −9.3411e37 erg and
the total signed imbalance was −9.3378e37 erg.

## Sensitivity at matched time

The [profiles](fields.csv) show a maximum absolute temperature
difference of 0.00851 K and maximum fractional density difference
of 1.355e−4. The H₂ fraction differs by at most 2.944e−5 in absolute
units. The largest absolute group 3 energy difference is 5.201e−24
erg cm⁻³, **1.59% of that group's reference peak**. The largest
[outgoing IR intensity difference](directions.csv) is 1.118e−4 of
the bath in the stored ray units. The small temperature difference
alone cannot establish accuracy. Timestep subdivision, checks at
other stages of collapse and production tests remain necessary.

## Reproduce

Use the [parent interval](../README.md) and solver environment. Set
OUT to a workspace containing the verified Run 60 prefix through 193.
Use one thread in Julia and numerical libraries.

```bash
set -eo pipefail
p=docs/verification/z19-gravity-time/recovery/projection/decreases
pin="$OUT/through193/prefix.sha256"
trial="$OUT/decpj"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/cloud_projection_trial.jl "$TABLES" "$Z" "$pin" "$trial" --decrease-window 173 193
python3 -B scripts/compare_projection_window.py "$Z" "$OUT/through193" "$trial" 173 193 "$OUT/dec-report"
for name in sequence material search restrictions decreases decreases.csv.rows radiation
do
  cmp "$trial/$name.csv" "$p/$name.csv"
done
for name in attempts refits checked fields angular directions samples
do
  cmp "$OUT/dec-report/$name.csv" "$p/$name.csv"
done
python3 -B test/check_projection_window.py
python3 -B test/check_energy_probe.py
```

For the time refinement use only the accepted clock sequence from
the trial. Start every path from the same native step 172. The
one-part control must reproduce every coarse checkpoint under
`h5diff`. The finer paths have independent controller histories.
Check each step, retry counter and compensated clock against its
checkpoint. Compare the full radial profiles at all five shared
times in `shared.csv`. The reference comparison in `fields.csv`
always uses Run 60 step 193.

```bash
series="$OUT/dec-series"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/cloud_projection_trial.jl "$TABLES" "$Z" "$pin" "$series" --decrease-series 173 193 "$trial/sequence.csv"
for parts in 1 2 4
do
  python3 -B scripts/compare_projection_window.py "$Z" "$OUT/through193" "$series/bins-$parts" \
    173 193 "$OUT/report-$parts" --refine "$trial" "$parts"
done
for name in search material restrictions decreases decreases.csv.rows radiation
do
  cmp "$series/bins-1/$name.csv" "$p/$name.csv"
done
```

To isolate the gas acceptance decision, run `--native-retry 173 193`
instead of `--decrease-window 173 193` with a separate output path.
This uses the original Newton and GMRES implementation. Failure of
the gas check after line closure returns a failed stage immediately.
The existing controller can try a fresh endpoint Jacobian, halve the
step or use its usual backward Euler fallback. The admission log
counts rejected stages separately from timestep halvings.
