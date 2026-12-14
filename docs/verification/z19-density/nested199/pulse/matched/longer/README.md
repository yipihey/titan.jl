# An earlier pulse when the cloud takes shorter steps

These are diagnostic continuations of two step 34 checkpoints at
109,662.36 yr. Both start with the original z = 19 cloud. Neither
uses the later red dotted initial profile. No replay data are written
into the managed runs. All times below count from initialization.

The [continued fine replay](cold/README.md) develops a cold shell
inside the 15th interval. The final completed step is 115.

![Central temperature on both grids and the later density rise on the fine grid](pulse.png)

## The first half of the schedule

Use the first 14 of the [28 scheduled times](../targets.csv).
The [paired output](paired.csv) includes the initial state at goal zero.
Each trajectory advances continuously from its own checkpoint.
The solver can take extra steps when its accuracy tests require them.

| At 290,885.589 yr | 100 shells | 199 shells |
|---|---:|---:|
| Accepted steps since step 34 | 14 | 19 |
| Rejected by error estimator | 0 | 5 |
| Central temperature (K) | 155.659 | 142.296 |
| Central density (g cm⁻³) | 3.221e−21 | 2.819e−21 |
| Mass-weighted temperature inside 1.0752 pc (K) | 158.936 | 158.579 |
| Cumulative escaping H₂ energy since step 0 (erg) | 7.2100e45 | 7.2286e45 |
| GMRES iterations including retries | 251 | 622 |
| Timed solves excluding the first step (s) | 59.14 | 420.73 |

The first timed solve on each grid includes compilation and took
374.45 and 385.79 s respectively. Peak resident sizes to that point
were 6.85 and 6.59 GB. The [coarse](base/cost.csv) and [fine](fine/cost.csv)
tables include cumulative bytes allocated within each solve.

By the 13th common time the centres already differ by 5.34 K.
In the next interval the coarse grid takes one step while the finer
grid takes six. At the 14th target the largest temperature difference
within the original pressure fit is 17.17 K at a shell ending at
0.003655 pc. The largest outer-face velocity difference is 82.15 m/s
at 0.006127 pc. Compare the mass-weighted temperatures of both
children with the parent and the velocities at the common face.
The peak differences retain the sign of coarse minus fine.
Cumulative escaping H₂ energy differs by only 0.258%.

## Matching all accepted times

Repeat the 100-shell calculation from step 34, using each accepted
fine time through target 14 as a mandatory stop. Read only step
numbers, goals, both clock words and durations from the other replay.
Each code path uses the usual adaptive solver. The [additional run](follow/sequence.csv)
lands at every one of the 19 times with one accepted step each.
All 13 checkpoints before the extra subdivisions agree with the
original coarse replay in every HDF5 dataset and attribute.

At the [final matched time](follow.csv), the coarse centre is
155.658818 K, just 0.000296 K cooler than the single-step value.
The fine centre is 142.296386 K. The 13.3624 K discrepancy survives
matching **every accepted time since step 34**. Both initial fits,
their sampled radial structure and the evolved states at step 34
still differ. This comparison does not isolate the spatial order
of the solver or determine which history is more accurate.

## Compression and rebound

Between fine replay steps 55 and 70, from 292,069.76 to 294,674.10 yr,
the central temperature rises from 140.46 to 241.26 K. Density rises
from 2.766e−21 to 6.230e−21 g cm⁻³. The ratio ΔlnT / Δlnρ is 0.66634.
This is an Eulerian measurement. A similar ratio can occur with near
adiabatic compression, but a fixed shell also exchanges material with
its neighbours. At step 76 the centre has cooled back to 163.53 K.

* The [central flow](fine-flow.csv) keeps u(0) = 0. From steps 35
  through 76 the two inner temperatures agree to within 2.81e−10 K
  and the two u/r values to within 7.50e−11 relative to the larger
  absolute value. At step 70 the inner flow reverses and 105 faces
  change velocity sign. This is spatially extended.
* The largest absolute logarithmic density change moves from shell
  121 at step 53 to 114 at step 58. The corresponding outer radii
  are 0.00365 and 0.00148 pc. The maximizing shell can change each
  step. These positions do not follow a single mass element.
* The original [Run 58 record](../../pin/diagnostics.csv) has no
  accepted sample between 284,991.88 and 321,611.49 yr. Its later
  rebound near 460,000 yr and this earlier pulse need not represent
  the same event. The timestep history matters. This comparison does
  not identify a converged physical time or amplitude.

## Reproduction

Use the [parent commands](../README.md) with the same environment
and the verification scripts from this checkout. After the base
trajectory reaches target 14 and the fine trajectory reaches
accepted step 76, the following checks use only complete prefixes.
The primary run directories supply the two different initial states
and the same halo and boundary conditions.

```bash
m="$f/matched/longer"
python3 -B test/check_supported_history.py "$RUN" "$FINE" "$p" "$f/pin" "$v" "$OUT/prefix" \
  --through 14 --fine-step 76
for name in paired fine-flow
do
  cmp "$OUT/prefix/$name.csv" "$m/$name.csv"
done

"${j[@]}" scripts/cloud_retry_window.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$v/follow14" 34 41 4 \
  --clock-from "$RUN" "$p/prefix.sha256" --follow "$v/fine/sequence.csv" 14
python3 -B test/check_supported_history.py "$RUN" "$FINE" "$p" "$f/pin" "$v" "$OUT/follow" \
  --through 14 --follow "$v/follow14"
cmp "$OUT/follow/paired.csv" "$m/follow.csv"
python3 -B "$m/plot.py" > "$OUT/longer.svg"
rsvg-convert "$OUT/longer.svg" > "$OUT/longer.png"
```

The [fine sequence](fine/sequence.csv) extends to step 76 inside
interval 15. The [coarse sequence](base/sequence.csv) ends at the
14th target in this record. The 28-target comparison is incomplete.
Wall times and allocation counts are machine dependent.
