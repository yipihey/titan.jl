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

Run the commands in the [parent report](../README.md) to repeat the
experiment. The checker reconciles calls with both stage ledgers and
the per-step GMRES count, checks the line energy integral and verifies
the identical initial state and distinct first proposals. Run
`python3 -B test/test_cloud_growth.py` with `PYTHONPATH=test:scripts`
to test lost work on rejected attempts and corrupted traces.
