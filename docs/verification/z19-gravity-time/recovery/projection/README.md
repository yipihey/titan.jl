# A projected rescue over 69.55 simulated years

The [gas acceptance comparison](repeats/window/README.md) follows
the same interval. The [radiation search experiment](energy/README.md)
compares proposed directions at unchanged Newton iterates.
The [selective refit](decreases/README.md) applies the proposal over
the full interval while checking gas and radiation closure.

This scratch run starts at the step 172 checkpoint. It reproduces the
entire state at 173 with ordinary rescue and then uses the [same
projection](../../retries/stages/projection/README.md) whenever the
ordinary Newton and active set searches both fail. It accepts a new
direction only after a measured nonlinear decrease and an identical
second evaluation. The original fallback remains available. The
controller advances freely until the cap at the exact two-part clock
of the reference step 193. The projected trajectory reaches it at
its own step 183. The [warm-up](sequence.csv) is excluded from all totals.

| Quantity | Archived solver | Projected |
|---|---:|---:|
| Accepted steps | 20 | 10 |
| Backward Euler steps | 4 | 0 |
| Newton halvings | 8 | 2 |
| GMRES iterations | 28,633 | 11,447 |
| H₂ transfers | 112 | 58 |
| Seconds in steps | 1,194.22 | 544.15 |
| Escaping H₂ energy (erg) | 2.97734e44 | 2.97630e44 |
| Signed imbalance (erg) | −3.29725e39 | −3.47333e39 |
| Absolute imbalance per million parts of H₂ escape | 11.07 | 11.67 |

[Totals](summary.csv) include failed attempts. These are single timings
on a shared host with a single thread per run. The [trial](cost.csv)
peaked at 6.97 GB process RSS including Julia and compilation. Allocated
bytes per step are cumulative allocations. The controller took larger
steps, so the timing difference measures both the search and the change
of time grid. The experiment cannot establish equivalent accuracy.

Of [60 projected directions](attempts.csv), 10 passed. In trial step 175,
solve 11, iteration 3, a predicted residual norm of 3.28e−12 became at
best 1.22e−6 over [12 dampings](search.csv). The initial merit was
6.87e−7. The solver discarded this direction. Steps 175 and 179 both
needed retries. Trial step numbers after 173 are local.

The largest [shell differences](fields.csv) were 0.00779 K in temperature,
1.415e−4 fractional density, 6.92 cm/s in velocity and 3.172e−5 absolute
fraction of hydrogen nuclei in H₂. [Escaped minus held](summary.csv)
accounts for about 2% of either signed imbalance. The [angular IR
difference](directions.csv) reached 5.382e−5 of the bath on the outward
leg, including both compensated tails. The [angular moment
check](angular.csv) compares each field to its own stored energy.
See the [independent stopping checks](../exits/README.md) for a reason
that the energy discrepancy deserves investigation before adoption.
An [extra material check](repeats/README.md) detected the gas residual
but repeated solves then exhausted the iteration budget twice.

## Reproduce

Use a fresh output area, the environment and verified prefix of the
[parent interval](../README.md). G denotes the exact Run 60 solver.
Use one Julia thread and one thread per numerical library.

```bash
pin="$OUT/through193/prefix.sha256"
p=docs/verification/z19-gravity-time/recovery/projection
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/cloud_projection_trial.jl "$TABLES" "$Z" "$pin" "$OUT/trial" --window 173 193
python3 -B scripts/compare_projection_window.py "$Z" "$OUT/through193" "$OUT/trial" 173 193 "$OUT/report"
for f in sequence search radiation
do
  cmp "$OUT/trial/$f.csv" "$p/$f.csv"
done
for f in samples fields angular directions attempts
do
  cmp "$OUT/report/$f.csv" "$p/$f.csv"
done
python3 -B test/check_projection_window.py
```

The comparison checks the checkpoint clocks, geometry, control state,
step proposals, fallback counters and energy identity. Reproducing
the timing and memory columns exactly is not expected.
