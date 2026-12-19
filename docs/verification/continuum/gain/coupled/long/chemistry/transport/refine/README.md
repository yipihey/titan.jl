# Central H₂ fraction budget over step 291

Mixing delivered more H₂ to the central shell than its local reactions
destroyed over this interval. This remains true with one, three and
four accepted steps. All runs start from checkpoint 290 and end at
136830768262208.28 seconds. The unsplit replay matches checkpoint
291 exactly. No refined state re-enters the original trajectory.

| Target bins | Accepted steps | Inflow | Mixing | Chemistry | Actual Δx | Final T (K) |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | +0.00006141 | +0.00418718 | −0.00181390 | +0.00243470 | 1888.76 |
| 2 | 3 | +0.00006842 | +0.00410086 | −0.00175118 | +0.00241810 | 1894.42 |
| 4 | 4 | +0.00007054 | +0.00412207 | −0.00177670 | +0.00241590 | 1895.11 |

Here x = 2 n(H₂) / n_H,tot. The [integrals](transport.csv) use the
[two stage samples](convection.csv) of each accepted step. Inflow
is the integrated tracer influx in excess of gas entering with the
initial abundance. Dividing by final shell mass converts the three
terms to changes in x. This common reference keeps the partition
consistent across subdivisions. The instantaneous advection term in
the [endpoint analysis](../README.md) instead uses the abundance
at that instant.

The absolute difference between measured and reconstructed Δx
was below 3.0e−13 in each run. The [refined solutions](resolution.csv)
still differ. From one to four steps the chemical loss fell by
2.05%, mixing fell by 1.56% and the net increment fell by 0.772%.
From three to four steps, the net increment fell by 0.091%. These
differences are larger than the budget residual. They measure time
sensitivity in one shell over one interval at fixed spatial resolution.
They cannot establish convergence order or describe later, much faster
dissociation.

## Timing and rejections

The [controller counts](cost.csv) show no Newton or error rejections.
In the two-bin run the first [accepted step](substeps.csv) took
2827968575.078125 s. Another step of the same length would leave
0.015625 s, one Float64 tick at this age. The two remaining steps
each covered 1413984287.546875 s, consistent with the target scheduler
splitting the remainder. The trial did not record the proposal before
capping it. Its exact choice of limiter cannot be recovered here.

The original call includes compilation and deliberate pauses. The
other trials used 975 and 1,594 GMRES iterations. Their cumulative
allocations were 2.91 and 4.50 GB. See the [checkpoint digests](bins.sha256)
for the three trial endpoints.

## Reproduction

Use the [pilot](../../../README.md) at 601792e with its original
one-thread settings and H₂ tables. Set REFERENCE to its directory.
Use analysis 82b158a and a fresh OUT directory.

```sh
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/refine_cloud_step.jl "$TABLES" "$REFERENCE" "$OUT" 291 1 2 4 --convection
python3 -B test/check_cloud_convection.py "$OUT" docs/verification/continuum/gain/coupled/long/chemistry/transport/first.csv > "$OUT/transport.csv"
python3 -B scripts/refinement_cost.py "$REFERENCE" "$OUT" > "$OUT/cost.csv"
(cd "$OUT" && shasum -a 256 bins-*.h5) > "$OUT/bins.sha256"
```
