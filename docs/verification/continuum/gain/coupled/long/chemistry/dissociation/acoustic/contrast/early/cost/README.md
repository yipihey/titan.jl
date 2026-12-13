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
The [two-stage replays](momentum.md) explain the sign reversal at
both steps and reveal a 1.25% residual at 281.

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

## The timestep falls below a sound crossing

The [next twenty steps](transition-acoustics.csv) reach this point at
302. The comparison uses the first step shorter than a crossing in
each late heating window. These are different physical times, with
different overshoots. They do not rank the accuracy of the models.

| Quantity | [Pilot](../../../acoustics.csv) | [Face opacity](../../opacity/fast/cloud_acoustics.csv) | First law |
|---|---:|---:|---:|
| Step | 338 | 309 | 302 |
| Central T (K) | 4,649 | 4,715 | 4,367 |
| Central density (10⁻¹⁵ g cm⁻³) | 1.366 | 1.368 | 2.051 |
| Step / acoustic time | 0.521 | 0.674 | 0.881 |
| Δln T per acoustic time | 0.0372 | 0.0273 | 0.0108 |
| Outward first-face velocity (cm/s) | 8,271 | 6,514 | 2,670 |
| Outward convective flux (erg cm⁻² s⁻¹) | −10.51 | −8.00 | −4.12 |
| F/w divided by mean ρ k T / m_H | −968 | −690 | −362 |

All three runs show inward energy transport during central expansion.
The last two rows use the [pilot](transition-pilot.csv),
[opacity](../../opacity/fast/enthalpy.csv) and [trial](transition-enthalpy.csv)
face reconstructions. The scale ρ k T / m_H is a dimensional comparison.
Its mean over the two shells is nearly unchanged between trial steps
284 and 302. Over the same interval, the magnitude of F/w grows from
0.955 to 362 times this scale. Here w is turbulent speed, distinct
from the bulk velocity. At step 302 the equilibrium radiation density
at the gas temperatures averages 1.57 erg cm⁻³. The evolved groups
sum to only 3.13e−6 erg cm⁻³ on average. This disparity calls into
question the equilibrium parcel response in this region.

The central convective gain is 2.89e6 erg g⁻¹ s⁻¹ at 302. H₂ lines
remove 0.0154 erg g⁻¹ s⁻¹. Mixing supplies only 74.3% of the
[instantaneous molecular destruction](transition-rates.csv). At the
first face, pressure contributes +0.2297 cm s⁻², gravity −1.20e−12,
viscosity −0.00587 and advection −0.00954. Eight contiguous faces
move outwards. These are signs of the same central heating problem
as in the earlier calculations. Neither a protostar nor physical
convergence has been established.

### Repeated error retries

For each of 12 consecutive advances, 292–303, the saved proposal
is 1.2 times the preceding accepted duration. All 12 proposals fail
the error test once and pass after reduction. There are no Newton
rejections. The [last two steps](transition-work.csv) use 14 H₂
transfers and 83 GMRES iterations for 4,675 s of physical evolution
in 39.91 solver seconds.

The grid is Eulerian and the target and absolute bounds are inactive.
The [logged durations](../adiabat/solver.csv) divided by their
proposals range from 0.574 to 0.647, strictly inside the controller's
retry bounds of 0.2 and 0.7. Thus its formula allows an estimate of
the rejected indicator, (0.8 × proposal / accepted duration)².
The inferred range is 1.53–1.94, above the acceptance limit of 1.2.
Only accepted indicators are logged directly. The subsequent growth
proposal uses the reduced step's indicator and discards the earlier
error trend. A useful controller experiment would compare progress
to the same endpoint while retaining information about that trend.
These records alone cannot predict the result of changing the controller.

### Reproduce the transition

Use the same working directory, the pilot RUN and face-opacity
FACE_RUN as in the [density comparison](../density/README.md).
Check their prefixes as described there. Use a fresh OUT.

```sh
set -e
mkdir "$OUT"
python3 -B scripts/cloud_prefix.py --at-least "$TRIAL" 303 "$HERE/../adiabat"
python3 -B scripts/cloud_acoustics.py "$TRIAL" 284 303 > "$OUT/acoustics.csv"
python3 -B scripts/cloud_central_h2.py "$TRIAL" --profiles 284 303 > "$OUT/rates.csv"
python3 -B scripts/cloud_enthalpy.py "$TRIAL" 284 303 1 > "$OUT/enthalpy.csv"
python3 -B scripts/cloud_enthalpy.py "$RUN" 337 338 1 > "$OUT/pilot.csv"
python3 -B scripts/cloud_cost.py "$HERE/../adiabat" 283 292 301 303 > "$OUT/work.csv"
for f in acoustics rates enthalpy pilot work
do
  cmp "$OUT/$f.csv" "$HERE/transition-$f.csv"
done
PYTHONPATH=scripts python3 -B - "$TRIAL" <<'PY'
from cloud_prefix import attributes
from pathlib import Path
import sys
for step in range(291,304):
    path = Path(sys.argv[1]) / "ck" / f"ck_{step:09d}.h5"
    dt, proposal = map(float, attributes(path, "/meta/dt", "/meta/dt_next"))
    print(step, dt, proposal, proposal/dt)
PY
```

The [central infrared energy audit](radiation/README.md) isolates a
loss through the first face during the repeated retries. It compares
the pressure work on 84 identical states and includes a transparent
sphere test of the spatial discretization.
