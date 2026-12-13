# Central heating, pressure and solver cost

The [first-law trial](../README.md) advances about 1/386 as much
physical time per solver second in steps 282–283 than in 254–261.
Both windows contain only first-attempt successes. Their mean
accepted timesteps differ by a factor of 571. The later steps
actually take less wall time on average, 24.86 versus 36.75 seconds.

| Accepted steps | Physical years | Solver seconds | GMRES iterations | Steps with retries | Seconds on those steps |
|---|---:|---:|---:|---:|---:|
| 241–248 | 1,828.2 | 344.9 | 3,679 | 1 | 94.9 |
| 249–253 | 353.7 | 243.8 | 2,578 | 2 | 148.8 |
| 254–261 | 265.4 | 294.0 | 3,309 | 0 | 0 |
| 262–269 | 185.6 | 358.5 | 4,124 | 0 | 0 |
| 270–272 | 28.23 | 183.7 | 2,103 | 1 | 76.1 |
| 273–281 | 7.44 | 925.2 | 11,104 | 7 | 857.0 |
| 282–283 | 0.1161 | 49.7 | 541 | 0 | 0 |

The [intervals](work.csv) bracket the [changes in central H₂
supply](../density/sources/README.md), the step-261 replay, flow
reversal, and a cluster of retries. Each duration sums the accepted
timesteps using 31,557,600 seconds per year. Wall time covers the
stepper including all attempts. It excludes checkpoint writing and
diagnostic output. Exclude step 240 for compilation after restart.
Machine load varies. These are timings of this run.

[Steps 281 and 282](../adiabat/solver.csv) both took 1,665,441.865 s
of physical time. Step 281 had one Newton and one error rejection,
1,924 GMRES iterations, nine H₂ transfers and 156.36 solver seconds.
Step 282 had no rejections, 187 iterations, three transfers and
19.65 solver seconds. Newton counts cover the accepted proposal
only. GMRES and transfers include retries. Even at equal duration the
states differ. Timing a whole step with retries cannot isolate the
cost of the rejected attempts.

The [282](status282.toml) and [283](status283.toml) status captures
both report peak resident memory of 6.366 GB for this Julia process.
The two advances allocated 520 and 891 MB cumulatively, with 0.026
and 0.042 s of garbage collection. The peak includes initialization
and compilation. These snapshots alone cannot identify the dominant
allocation site or show long-term memory growth.

## The central shell

In the [extension of the H₂ measurements](rates.csv), x decreases
from 3.28e−5 at step 273 to 5.80e−6 at 283. Local mixing still
replaces 99.1% of the instantaneous chemical loss at 283. Central
temperature reaches 3,458 K while density falls to 2.59e−15 g cm⁻³.
The [acoustic measurements](acoustics.csv) use the
[original definition](../../../README.md) with the end-of-step
sound speed. At 283 the shell crossing takes 3,357 s. The timestep
spans 595 crossings, but the mean logarithmic temperature change
per crossing is only 1.66e−5. The ratio of convective gain to H₂ line
loss is 13,402, up from 1.12 at step 261. These two terms alone
do not determine the total heating.

| Step | First-face speed (cm/s) | Pressure | Gravity | Net at endpoint | Mean momentum change |
|---|---:|---:|---:|---:|---:|
| 280 | 1.853 | +1.835e−7 | −1.541e−12 | +1.785e−7 | +1.169e−7 |
| 281 | 2.231 | −3.426e−7 | −1.533e−12 | −3.497e−7 | +2.237e−7 |
| 282 | 2.819 | +7.438e−9 | −1.524e−12 | −3.923e−9 | +3.477e−7 |
| 283 | 3.939 | +3.716e−7 | −1.509e−12 | +3.493e−7 | +5.524e−7 |

Outward is positive. The final four columns have units cm s⁻².
The last column divides the change of dual mass times velocity by
the timestep and final dual mass. At 281 and 282 even the sign
differs from the instantaneous net force per gram. An endpoint
cannot establish closure of an implicit two-stage momentum update.
This feature requires stage measurements before interpreting it
as a force imbalance.

## Reproduce

Use the original TRIAL and environment from the [continuation](../matched/README.md).
HERE is this directory. OUT must be a fresh directory. Checking
the growing record includes every earlier archived byte. The live
status files are ephemeral and were copied at the indicated steps.
Their solver fields can be checked against the archived history.

```sh
set -e
mkdir "$OUT"
python3 -B scripts/cloud_prefix.py --at-least "$TRIAL" 283 "$HERE/../adiabat"
python3 -B scripts/cloud_cost.py "$HERE/../adiabat" 240 248 253 261 269 272 281 283 > "$OUT/work.csv"
python3 -B scripts/cloud_acoustics.py "$TRIAL" 241 283 > "$OUT/acoustics.csv"
python3 -B scripts/cloud_central_h2.py "$TRIAL" --profiles 274 283 > "$OUT/rates.csv"
for f in work acoustics rates
do
  cmp "$HERE/$f.csv" "$OUT/$f.csv"
done
python3 -B -m unittest test/test_cloud_cost.py test/test_cloud_prefix.py
```

To inspect a window on the explorer, pin the profile immediately
before it and select its last step. For steps 273–281 use profiles
272 and 281. The explorer reads rounded performance timings.

### Explorer checks

For the first-law trial and the pilot respectively, give the explorer URL
including the selected run. With Playwright on the Node module path, run

```sh
node test/explorer_acoustics.cjs "$FIRST_LAW_URL" "$HERE/acoustics.csv"
node test/explorer_acoustics.cjs "$PILOT_URL" "$HERE/../../../acoustics.csv"
```

The exported acoustic time, step ratio and temperature change per
crossing agreed at 43 trial and 68 pilot steps on a 375-pixel viewport.
The browser uses Float32 log radius and mean velocity. The independent
calculation uses checkpoint radius and velocity. Both use the same
Float32 Mach number. On this grid log₁₀(r/R☉) lies between −2 and −1.
The test allows half a Float32 spacing in that log, half a relative
spacing in velocity and 16 Float64 epsilons for the remaining arithmetic
and function evaluations. It checks for gaps on absent data, zero
speed, skipped steps, inconsistent clocks and changed radius.
