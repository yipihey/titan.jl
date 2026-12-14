# Cost of the molecular cloud at step 156

A single-thread [profile](cost.csv) reproduced the full archived states
at 155 and 156 from checkpoint 154. Discard the first replay for timing
because it compiles code and starts with an empty transfer cache.
Step 156 advanced 21.94 years in 193.6 s under the profiler. The
[original calculation](solver.csv) took 187.3 s for that step.
No retries occurred. The [central H₂ fraction](central.csv)
rose from 68.80% to 73.50% and the temperature reached 1,055.5 K.

## Where the work goes

Of [11,803 inclusive samples](samples.csv) for the complete step,
7,176 (60.8%) included the Jacobian-vector product, 3,042 (25.8%)
included the H₂ transfer solver, and 2,389 (20.2%) included the
thermodynamic response for convection. These counts overlap.
For comparison, H₂ transfer accounted for about 9% of the
[step 104 samples](../profile/README.md).

At step 156 the solver performed 4,232 GMRES iterations, 114 Newton
iterations and 30 transfers. The [coupled iteration](h2_stages.csv)
required 14 solves at the midpoint and 15 at the endpoint. These
counts measure repeated solves of the coupled gas and radiation
equations. The level population iterations within a transfer have
their own convergence test. At the endpoint the normalized sum of
absolute shell power differences was 4.67e−8. The largest difference
multiplied by the stage duration and divided by shell mass times
sound speed squared was 5.30e−7. Both met the existing 1e−6
criterion. The [step energy imbalance](conservation.csv) was
+4.98e40 erg, or 0.00973% of escaped H₂ energy.

The measured state occupied 0.247 MB, Newton workspace 20.76 MB
and line workspace 2.07 MB. The process reached 6.39 GB resident
including Julia, compilation, caches and profiling. The measured
step allocated 8.40 GB cumulatively. Julia reclaimed storage
during execution. The garbage collector took 0.48 s. The
workspace counts cannot explain total process memory on their own.

Prioritize reducing the number of coupled solves while preserving
the local and global line residual tests. Retain angular refinement
checks as the [line depths rise](../molecular/README.md).
The [fixed-duration trial](../profile/README.md#holding-the-accepted-durations-fixed)
does not support replacing the current linear solve.

## Reproduce

Use the solver and environment of the [Run 56 trajectory](../../README.md)
and the previous 154-step prefix. The profile includes time spent
in callees. Record a single inclusive entry per function from
156-flat.txt. Timings, memory use and sample counts vary.

```sh
b=docs/verification/z19-wide/three-body/cost156
d="$check/through-156"
python3 -B scripts/cloud_prefix.py "$RUN" 156 "$d" --extend
cat "$check/through-154/prefix.sha256" "$b/prefix.sha256" | cmp - "$d/prefix.sha256"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/profile_cloud_steps.jl "$TABLES" "$RUN" "$d/prefix.sha256" "$check/profile156" 155 156 2.840184e14
python3 -B scripts/cloud_prefix.py "$RUN" 156 "$d"
python3 -B scripts/cloud_chemistry.py "$RUN" 155 156 | cmp - "$b/central.csv"
for name in solver conservation h2_stages
do
  awk -F, 'NR==1||$1>=155' "$d/$name.csv" | cmp - "$b/$name.csv"
done
```
