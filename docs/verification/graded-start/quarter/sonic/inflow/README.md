# Inflow when the density criterion first selects a surface in Run 108

At step 629 central density rose through 0.01 g cm⁻³. The [earlier molecular
threshold](../README.md) had already been met. The dense slow region now
suffices for the surface criterion. No shock radius was reported through
step 634. The first selected mass of 0.000469 M☉ is gas already enclosed
when the marker appears. This event does not establish hydrostatic balance.

## Gas motion and surface selection

At step 632 the selected radius moved inward from 0.452204 to 0.423918 R☉.
Hold the larger radius fixed during the step. The enclosed mass there rose
by 2.21566e−5 M☉. Selecting the smaller radius at the endpoint excluded
7.45175e−5 M☉, giving a reported change of −5.23610e−5 M☉. All 24 sampled
parent radii gained mass over this step.

[States](states.csv) give the checkpoint SHA-256, seconds since step 620,
central density, zero-based radial face (origin 0), selected radius and
mass, candidate shock radius and the two mass terms. For outward motion
the shift uses the initial profile. Missing consecutive surfaces leave both
terms blank. Radii use R☉ and masses use M☉.

## Common volumes across grids

Use the rise from 0.010 to 0.013 g cm⁻³, the density criterion through
a common endpoint bracketed by all three records. Match epochs by the
first shell's density. The first shells have different volumes, so timing
can include sampling differences. Interpolate elapsed time, enclosed
mass and instantaneous inflow linearly in log central density between
adjacent checkpoints. Compare the change in enclosed mass divided by
elapsed time at identical fixed radii. This is a short collapse interval.

| Run | Duration (s) | Inflow at 0.3974 R☉ | At 0.8627 R☉ | At 8.8259 R☉ |
|---|---:|---:|---:|---:|
| 106 | 10978 | 0.217 | 0.568 | 0.153 |
| 107 | 7792 | 0.318 | 0.743 | 0.168 |
| 108 | 7001 | 0.360 | 0.826 | 0.173 |

All rates are inward positive in M☉ per Julian year. The largest mean
among the 24 radii occurs at 0.8627 R☉ on each grid. Its magnitude rises
11.2% between the two finer grids. At 1.1170 R☉ the fine rate falls to
0.555. Thus the shell between these faces drains even while the total
mass interior to each face grows. See the [event-aligned comparison](../../../../collapse-clock/front/paired/retreat/aligned/README.md).
Spatial convergence of the core remains unproven.
The [inflow decomposition](terms/README.md) separates speed and density
contributions and tests reconstruction at common spacing.
The [steady-flow benchmark](steady/README.md) checks flux errors against
analytic profiles and compares the first 7000 seconds on each mesh.

[Samples](samples.csv) store enclosed mass and inward flux reconstructed
with graded van Leer face density. Join to states by run and step.
[Rates](rates.csv) compare the mass difference rate to a trapezoidal
average of instantaneous flux and to linear density interpolation.
Maximum relative differences are below 0.045% and 0.070% respectively,
using each alternative as denominator. These checks include sampling
error. The instantaneous flux integral uses different quadrature from
TR-BDF2. Growth_ff is the log enclosed mass change per endpoint central
free-fall time, using the uniform sphere formula.

## Reproduction and mobile replay

Use a fresh output directory. Supply the runs in numerical order.
The browser test uses Playwright with Chromium and an explorer root URL
ending in a slash. Use the same states file on either explorer branch.

```sh
python3 -B scripts/graded_inflow.py "$run106" "$run107" "$run108" "$out"
python3 -B -m unittest test.test_graded_inflow test.test_graded_retreat test.test_graded_drain
node test/explorer_inflow.cjs "$base_url" "$out/states.csv"
```

The fixed-grid explorer prefers scalar masses at matching radii. If the
larger radius lacks a matching shock mass, it can use the Float32 log
mass at the same uniquely identified face in the other profile. The
rounding bound applies to both terms and is summed over the segment.
Unresolved step terms leave gaps. Both mobile builds checked 31 valid
splits and the missing intervals at 375 px. The step 632 flow differed
by 9.55e−12 M☉ within a bound of 2.40e−10 M☉. The bound covers profile
export rounding only. Exclude Run 107 step 1024 from timing comparisons
because the mobile tests borrowed its CPU slot.
