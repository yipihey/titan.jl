# Which turbulent stops would change the timestep?

A blind quadratic forecast would have shortened **258 of 2,177 proposals**.
Three predicted times are below the configured minimum step of 10⁻⁴ s.
The shortest is 2.07 × 10⁻¹⁴⁶ s at Run 100 step 22. The calculation
continued normally there. An unconditional cap would create a serious
startup problem.

The following check uses the full precision face speeds of both managed
runs, including the signs of residuals near zero. It makes no changes
to the solver. The 137-shell run ends at an earlier physical time here.
It cannot establish spatial convergence of the later events.

[Run 100 counts](run100.csv) · [Run 101 counts](run101.csv) ·
[Speeds, snapshot powers, adjacent velocities and Mach numbers](samples.tar.xz)

## A scale already present in the equations

For positive turbulent speed w, the species diffusivity is proportional
to w² / √(w² + v²) with v = 10⁻⁵ times the arithmetic mean of the two
adjacent sound speeds. At w = v the effective speed is w / √2. We
use that transition to **classify** the selected face using the previous
snapshot. It is a property of the existing mixing prescription. It
does not imply that convective heat below v is negligible.

| Run | Forecast | All proposed cuts | At w ≥ v | Selected face ends at zero after a cut forecast at w ≥ v |
| --- | --- | ---: | ---: | ---: |
| 100 | Linear | 89 | 14 | 13 |
| 100 | Quadratic | 100 | 15 | 15 |
| 101 | Linear | 148 | 0 | 0 |
| 101 | Quadratic | 158 | 0 | 0 |

Run 100 has 110 positive-to-zero transitions in 93 steps. The 15
transitions at or above v occur on distinct steps between 612 and 1582.
The quadratic forecast selects all 15 on the correct face. The
linear forecast misses step 867. At step 889 a retry curtailed the
accepted interval before the linear prediction. Run 101 has 243
transitions in 160 steps. All start below v.

For Run 100 the largest magnitude of the initial convective luminosity
on a stopping face below v is 2.14 × 10²⁹ erg/s, compared with
8.30 × 10³⁵ erg/s above v. For Run 101 it is 2.53 × 10⁹ erg/s.
These are instantaneous powers. Duration matters, and the recent
[heat refinement](../refinement/README.md) shows why an endpoint
alone cannot measure the energy passed between shells.

Using the previous speed divided by the larger adjacent sound speed
and comparing to the timestep tolerance 0.0003125 would select just
five of the 15 Run 100 events. The actual timestep error estimator
uses stage curvature and additional weights. This comparison tests a
possible shortcut only. A speed threshold alone cannot guarantee the
precision of heat transport.

## What is and is not predicted

Each forecast uses three preceding accepted speeds and two unequal
time intervals. For each face with a positive, declining speed, solve
for the first future zero of the line or parabola. Choose the earliest
candidate, then check the mixing scale on that face. No future
information enters the forecast. A proposal would be shortened only
for a positive crossing strictly before its end. The summary counts
these mathematical proposals even if a cut would violate the solver
minimum step. No cap was applied.

The comparison detects **which step** contains an exact zero. The
unknown crossing time inside that step is unmeasured. A hit requires
the same face, a prediction inside the accepted duration and a zero
at the endpoint. When the solver retried and the prediction lies
beyond its accepted step, the outcome is unknown. This test does
not measure the response to taking a different step. Both the chosen
scale and the forecast were examined on these histories. A separate
trajectory is needed to establish predictive performance.

The checker also records negative residuals separately. Run 100 has
33 negative speeds in 28 states, with the last at step 320. Run 101
has 84 in 62 states through step 246. The largest magnitude across the
two is 3.57 × 10⁻¹⁵ cm/s. Newton's convergence check allows a small
negative residual relative to its velocity scale. Species mixing
vanishes there, while the heat flux still uses the signed speed.
The largest accompanying absolute face power was 5.82 × 10⁻⁸ erg/s.
The replay preserves the signed values.

## Reproduce

The archive includes the previous accepted duration, next proposal,
two time words, SHA-256 of each source checkpoint, interior face
speeds in cm/s and convective luminosities in erg/s. Column suffixes
are Julia face numbers, starting at 2. In events.csv the zero-based
speed index `zone` is one less than the Julia face in faces.csv.
Power is 4πr² times the Float32 explorer flux, positive outward,
using the checkpoint radius. At selected faces the prior sound speeds
are estimated from the explorer's absolute cell velocity (km/s) divided
by the cell Mach number. Both use the same mean of the two bounding
face velocities. A missing ratio is an error. Of all stops and proposed
cuts on Run 100 the largest ratio w/v below one is 0.771 and the
smallest above one is 1.074. Float32 rounding cannot explain this split.

```sh
set -e
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction/managed/extended/phase/turbulence/history
w=$(mktemp -d)
tar -xJf "$d/samples.tar.xz" -C "$w"
python3 -B test/test_turbulent_stop.py
for name in run100 run101; do
  python3 -B test/check_stop_history.py report "$w/$name.csv.xz" "$w/$name-scales.csv" "$w/$name"
  cmp "$d/$name.csv" "$w/$name/summary.csv"
done
```

To regenerate the inputs, use the original Run 100 and Run 101 directories
at revisions `d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb` and
`ed0646adb224b9fc80e050593ab8b1f83b91307b` respectively. The
capture checks every saved face speed against the checkpoint rounded
to Float32, as well as the grid, clocks and solver durations.

```sh
for name in run100 run101; do
  root="$RUN100"
  last=1620
  if [ "$name" = run101 ]; then root="$RUN101"; last=561; fi
  python3 -B test/check_stop_history.py capture "$root" "$last" "$w/data-$name.csv.xz"
  python3 -B test/check_stop_history.py scales "$root" "$w/data-$name.csv.xz" "$w/obs-$name.csv"
  cmp "$w/obs-$name.csv" "$w/$name-scales.csv"
  xz -dc "$w/data-$name.csv.xz" > "$w/check.csv"
  xz -dc "$w/$name.csv.xz" | cmp - "$w/check.csv"
done
```
