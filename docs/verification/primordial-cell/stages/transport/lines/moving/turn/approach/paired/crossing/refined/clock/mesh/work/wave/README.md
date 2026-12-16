# An inward disturbance in the 205-shell calculation

The [graded comparison and neutral H₂ reconstruction](reconstruction/README.md)
show a larger central reversal after grading alone. Conserving the
neutral partition in the remap reduces the initial velocity differences
between grids over a separate short test.

In the eight-way minmod experiment, six interior faces move outward
briefly, while the origin stays fixed at zero. The first moving face
reaches +0.0923 km/s and falls to −0.3524 km/s by 79,939 s. The first
shell has zero direct artificial viscous heating throughout this
interval. The velocity reversal extends beyond that shell, with a
measurable change in pressure support. Its origin remains unresolved.

[Velocity extrema](peaks.csv) · [Per-step observations](history.csv) ·
[All attempts](attempts.csv) · [Tighter clock](half/attempts.csv) ·
[Energy across the compression front](../README.md)

## Which faces respond first?

Follow the first ten original outer faces at identical enclosed masses
on each grid. For each, find the largest signed outward velocity among
accepted samples through 80,000 s after Run 69 checkpoint 260. A
negative maximum means all these samples were infalling. The history
retains the next sample to bracket the cutoff. No maximum uses data
beyond the cutoff. These are sample extrema, not fitted arrival times.

| Original face | Time of maximum (s) | Velocity (km/s) | Positive samples |
|---|---:|---:|---:|
| 10 | 65,370 | −0.5590 | 0 |
| 9 | 67,497 | −0.4124 | 0 |
| 8 | 71,031 | −0.2682 | 0 |
| 7 | 73,036 | −0.1132 | 0 |
| 6 | 74,913 | +0.0071 | 2 |
| 5 | 74,913 | +0.1165 | 2 |
| 4 | 74,913 | +0.1433 | 2 |
| 3 | 74,913 | +0.1342 | 3 |
| 2 | 74,913 | +0.1139 | 3 |
| 1 | 74,913 | +0.0923 | 3 |

The order is consistent with a disturbance moving inward. The
available samples cannot distinguish the arrival times at the six
inner faces. Over the same time interval, the maxima on face 1
were −0.0874 km/s on the 100-shell control, −0.0760 and −0.0451
km/s with two and four minmod subdivisions, and −0.0762 and
−0.0668 km/s with two and four bounded van Leer subdivisions.

At step 30 the first shell's pressure was 1.00464 times its neighbor's.
At step 34 the ratio was 0.99003. Trial steps 35 and 36 exceeded
the 0.10 change limit in central pressure (0.1420 and 0.1119).
The controller accepted each after halving the duration. These are
mechanical rejections. The inner face remains at r = 0 and u = 0.
The regular center uses the outer velocity divided by outer radius
for its limiting velocity gradient. With the tensor stress in this
experiment that gives zero shear across the central cell. Its
cumulative pressure work was +6.247 × 10¹¹ erg/g through 80,000 s,
while its cumulative direct viscous heating was zero. This cannot
exclude heating transmitted by waves from neighboring shells or
a numerical error in the pressure response.

Times in the files are seconds, masses g, radii cm, velocities cm/s,
and pressures dyn/cm². In the history the fields `p_in` and `p_out`
give the adjacent native pressures at the end of the step. The
momentum equation averages old and new pressures over the step.
Energy columns give changes per original shell in erg/g per step,
weighted by mass. In the extrema table energy columns are totals
through the last sample at or before the cutoff.

## What sets the timestep?

In the six runs, pressure had the largest measured mechanical change
in all 180 accepted steps up to and including the first sample bracketing
80,000 s. The three rejected attempts on the 205-shell grid also
converged in Newton before exceeding the pressure change limit. The
first was in shell 59. The next two were in shell 1. The proposed
duration also depends on the preceding change rate and a prediction
from the velocity divergence and viscous heating.

Repeat the 115-shell minmod calculation with the same starting profile
and halve the allowed mechanical change from 0.10 to 0.05. For pressure
the measure is the absolute natural logarithm of the final to initial
pressure ratio in each step. This changes the allowed step size while
keeping the Newton tolerance at 10⁻⁸.

| Grid and limit | Accepted | Rejected | Corrections in accepted steps | Corrections in rejected trials | LW largest across both | LW alone |
|---|---:|---:|---:|---:|---:|---:|
| 115 minmod, 0.10 | 28 | 0 | 230 | 0 | 60 | 0 |
| 115 minmod, 0.05 | 58 | 1 | 438 | 12 | 129 | 0 |
| 205 minmod, 0.10 | 37 | 3 | 297 | 29 | 83 | 0 |

The first 0.05 trial reached 0.05095 in shell 22. The controller
retried with half the duration. All ten inner faces continued to
fall inward through 80,000 s on both 115-shell grids. The largest
sampled velocity on face 1 changed from −0.07595 to −0.07559 km/s
([tighter history](half/history.csv), [extrema](half/peaks.csv)).
These extrema occur at different sample times. This check cannot
establish temporal convergence on the 205-shell grid.

Across all six runs and the tighter control, LW led 521 of 1,949
corrections. Another equation still exceeded tolerance every time.
These are overlapping prefixes of the [longer runs](../../density/endpoint/fine/README.md).
Do not add the counts together across reports.

Each attempts table records the trial endpoint in seconds, including
its low word, duration, limiting quantity, native shell and size of
the change. A rejected endpoint is never a physical sample.
`above_target` counts residual evaluations above 10⁻⁸. Each led
to a correction in these converged trials. For a failed Newton solve
it can include a terminal observation as well. `lw_largest` counts
those evaluations led by LW, `lw_alone` requires all other equations
to pass, and `possible` also requires LW to pass at 10⁻⁶.
`min_other` is the minimum over those above-target evaluations of
the largest non-LW residual. `max_lw_alone` is zero when LW never
failed alone. A [separate illumination test](../../../reuse/README.md)
shows that LW can fail alone when the field is bright.

## Test of the inner resolution change

The first split is at original shell 11. Just inside that radius
the cell width is 1.54, 3.09 and 6.18 times the width immediately
outside for two, four and eight subdivisions. In the graded control,
split original shell 9 into two parts and shell 10 into four. This
continues the geometric factor of two between successive subdivision
counts. Keep the eight parts of shells 11–25, their outer transition
and the initial cloud and solver parameters. There are 209 cells.
This tests the effect of the inner transition. It also changes
the two intervening shells' internal distribution, local viscosity
length and potentially the adaptive timestep sequence.

The initial-state test in `test/test_ion_mesh_grade.jl`
checks that original shells 11 and beyond retain identical gas,
mass and radiation data, with the corresponding faces identical.
The first eight masses and their face positions and velocities stay
fixed between reconstructions. The changed overlying columns can
affect the gas equation of state there. The test also reconstructs
the ungraded start exactly. The [evolved comparison](reconstruction/README.md#does-grading-alone-cure-the-reversal)
uses the same mass intervals through 80,000 s.

## Reproduction

From the verification checkout run

```sh
bash test/verify_ion_inner_wave.sh "$OUT/trace"
bash test/verify_ion_inner_wave.sh "$OUT/restart" "$IV" "$TABLES"
```

Use fresh output paths and the [parent environment](../README.md#reproduction).
The suffix contains steps 11–37 and the rejected attempts on steps
35 and 36. The first ten steps and initial rejection come from the
preceding archive. The second command also replays step 37 from step
36, repeats step 58 from 57 on the tighter clock, and runs the graded
initialization checks. To regenerate the tighter run use the
[original mesh command](../../README.md#reproduction) with the
thermal driver and arguments `2 true 0.05 280078.94998916204`.
The archive preserves the initial retry and first 58 steps. The
verifier checks the initial profile byte for byte against the ordinary
115-shell run and verifies the new bound on every attempt.

To run the separate graded experiment, use the [original mesh
command](../../README.md#reproduction) with the pinned solver,
the test and script directories from `7eaba339`, and arguments
`8 graded 0.1 280078.94998916204`. Give it a new run directory
named `g8`. To compare the same original faces, put that directory
beside `t8` and `level2` in a fresh extraction. Once the graded
history passes 80,000 s, run the following with the same input
snapshot and boundary directory as in the launch command.

```sh
PYTHONPATH=test:scripts python3 -B test/ion_inner_wave.py "$OUT/trace" \
  "$seed" "$boundary/boundary.toml" "$OUT/graded" 80000 t8 g8
```
