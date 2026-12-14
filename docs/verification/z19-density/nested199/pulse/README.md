# A central pulse in the 199-shell calculation

The [later heat exchange](enthalpy/README.md) at face 139 has a
different signature. There the convection closure transports heat
from cooler to hotter gas throughout a timestep refinement test.

At 449,934 yr Run 58 has a central temperature of 142.55 K. At
463,494 yr it reaches 158.89 K. Over these four steps the central
density increases by 18.33% and temperature by 11.46%. The ratio
of logarithmic changes is 0.645. This compares Eulerian states,
so advection, chemistry and cooling also contribute. The central
H₂ lines cool the gas at all five saved times.

![Run 58 temperature and inward moving density changes](pulse.png)

In the top panel the segments only connect accepted samples.
Run 57 has just two accepted samples in the plotted interval.
The [matched-clock test](matched/README.md) reproduces the second
sample at both resolutions. Subdividing each final interval in two
leaves a central difference of 16.24 K at 447,762.706 yr.
In the lower panel each color is the change of natural log density
divided by elapsed time in kyr. The time widths are proportional
to the actual step durations. The plot omits the innermost region
below 10⁻⁴ pc and the exterior beyond 0.1 pc. The following tests
include the central sphere.

* From steps 42 through 54, the [first two shells](flow.csv)
  differ by at most 1.77e−10 K. The relative difference in u/r
  on the first two positive faces stays below 4e−11. The velocity at
  the origin stays zero. This event shows no isolated wall heating.
* From steps 45 to 49 the [largest absolute change in log density](peak.csv)
  is a compression. Its location moves from shell 132 to 114,
  with outer radii decreasing from 0.0151 to 0.00148 pc.
  This sequence of maxima does not track a particular gas parcel.
* At step 50, [130 consecutive faces](centre.csv) starting at
  the first positive radius move outward, extending to 0.0117 pc.
  Steps 45–49 have no such connected outward region.

## Temporal resolution

At the location of peak change the step duration spans 6.4 to
15.7 local shell sound crossings in steps 45–49. The sound speed
uses the checkpoint face velocities and the stored Float32 Mach
number. A large ratio alone does not invalidate an implicit
solution. It does make the phase and amplitude of this rapid event
important tests of timestep refinement. The central sound crossing
in the tiny first sphere is millions of times shorter than a step.

At step 48 the peak log density change is 0.08456 while the global
error estimate is 0.441. They measure different quantities. The
[solver history](pin/solver.csv) includes repeated timestep error
rejections and a Newton retry at step 46. No smoothing or change
of the acceptance limit was applied. This is a diagnostic of the
z = 19 calculation. The [red dotted initialization](../../../red/startup/README.md)
starts later and has a different initial flow.

## Reproduction

Use the [nested calculation](../README.md) inputs and environment
with the original FINE directory through at least 54. Use the
Run 57 prefix through 328 for p. The figure uses Python 3.11 or
later and librsvg. Rendering can vary with local fonts.

```bash
f=docs/verification/z19-density/nested199/pulse
python3 -B scripts/cloud_prefix.py "$FINE" 54 "$f/pin"
python3 -B scripts/cloud_acoustics.py "$FINE" 42 54 | cmp - "$f/centre.csv"
python3 -B scripts/cloud_acoustics.py "$FINE" 42 54 --central-flow | cmp - "$f/flow.csv"
python3 -B scripts/cloud_acoustics.py "$FINE" 42 54 --peak-change | cmp - "$f/peak.csv"
python3 -B "$f/plot.py" "$FINE" "$p" > "$OUT/pulse.svg"
rsvg-convert "$OUT/pulse.svg" > "$OUT/pulse.png"
```
