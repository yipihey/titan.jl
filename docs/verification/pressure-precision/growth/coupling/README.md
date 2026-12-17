# How much work goes into one Newton solve?

[Measured work](costs.csv) · [Matched endpoint](fields.csv) · [Control calls](control-calls.csv) · [Individual calls](individual-calls.csv)

Restart the [parent experiment](../README.md) at Run 92 step 116 and
trace every call to the gas solver. The two policies use identical
physical equations, Newton tolerances, line closure and time error
tests. They differ in how they limit **growth of the next step**.
The control uses the larger of two stage totals. The experiment uses
the largest count from a single gas solve within that attempt.

Step 117 gives identical physical fields. Its stage totals are 22
iterations each. There are seven gas solves at the first stage and
eight at the endpoint. The longest solve takes five iterations. For
the following step, the control proposes 8.383e8 s and the experiment
1.311e9 s. Both proposals succeed. The control matches the original
Run 92 HDF5 files through step 120. The target shortens the final step
of each replay. Both finish at exactly 1.373186e14 s including the
low part of the clock.

| Quantity | Control | Individual |
| --- | ---: | ---: |
| Accepted steps | 5 | 4 |
| Gas solves | 73 | 57 |
| Newton iterations | 201 | 162 |
| Most iterations in one solve | 5 | 5 |
| GMRES iterations | 1,079 | 910 |
| H₂ transfers | 78 | 61 |
| Peak normalized time estimate | 0.551 | 1.121 |
| Single measured step time sum (s) | 223.81 | 176.52 |

The [control](control-attempts.csv) and [individual](individual-attempts.csv)
attempts all pass. All time estimates peak in density. The largest
normalized LW component is below 2.26e-14. The solver had no retries
in this window. These totals exclude the initial compilation replay.
Times depend on other activity. Counts include all transfer updates.
The call records give cumulative GMRES within a stage, not per call.

Relative to the control, the largest absolute temperature difference
is 0.206 K or less and the largest pointwise fractional density
difference is 0.315% or less. Central H₂ fraction changes from 0.679097
to 0.680221. Escaped line energy differs by 0.0471%. These differences
measure sensitivity to the policy. Accuracy needs the two independent
refinements, especially given the larger normalized error estimate.
The production timestep rule is unchanged.

## First refinement

Limit the native controller to one eighth of the interval. It takes
nine steps, including two shorter ones to hit the same target. All
122 gas solves converge in five Newton iterations or fewer. The
accepted curvature estimate stays below 0.152. This comparison is
independent of the choice between the two coarser solutions.

| Maximum difference from the first refinement | Control | Individual |
| --- | ---: | ---: |
| Temperature (K) | 0.1904 | 0.3960 |
| Density, pointwise relative | 0.280% | 0.595% |
| H₂ fraction, absolute | 0.001043 | 0.002168 |
| Radial velocity, absolute (cm s⁻¹) | 65.80 | 135.09 |
| Integrated escaped line energy, relative | 0.0503% | 0.0974% |

The 15.7% reduction in linear work accompanies approximately twice
the measured differences. The individual policy exceeds 0.5% in
density. The nominal local time error scale does not guarantee global
accuracy.

## Second refinement

The [finest replay](results.csv) takes 17 steps at a cap of one
sixteenth of the interval. Its peak time estimate is 0.0413 or less.
All four runs reach the same clock without retries.

| Maximum difference from the finest replay | Control | Individual | First refinement |
| --- | ---: | ---: | ---: |
| Temperature (K) | 0.2309 | 0.4366 | 0.0405 |
| Density, pointwise relative | 0.337% | 0.652% | 0.057% |
| H₂ fraction, absolute | 0.001266 | 0.002390 | 0.000223 |
| Radial velocity, absolute (cm s⁻¹) | 79.14 | 148.42 | 13.33 |
| Integrated escaped line energy, relative | 0.0607% | 0.1078% | 0.0104% |

The two refinements agree more closely than either coarse policy
does with the finest replay. The remaining difference between them
limits the precision of this comparison. Retain the production rule.
In this interval the individual cap nearly doubles the density and
abundance differences. The normalized LW time estimate stays below
1.06e-13 across all four arms, so weakening its time error target
would leave the limiting component unchanged.

## Recheck the archive

Restore `r="$work/post"` as in the [parent report](../README.md).
Use a fresh work directory for the [four archived runs](coupling.tar.xz).

```bash
dir=docs/verification/pressure-precision/growth/coupling
(cd "$dir" && shasum -a 256 -c archive.sha256)
tar -xf "$dir/coupling.tar.xz" -C "$work"
python3 -B test/check_cloud_growth.py --coupling "$r" "$work/coupling" | cmp - "$dir/results.csv"
```

Run the commands in the [parent report](../README.md) to repeat the
experiment. The checker reconciles calls with both stage ledgers and
the per-step GMRES count, checks the line energy integral and verifies
the identical initial state and distinct first proposals. Run
`python3 -B test/test_cloud_growth.py` with `PYTHONPATH=test:scripts`
to test lost work on rejected attempts and corrupted traces.
