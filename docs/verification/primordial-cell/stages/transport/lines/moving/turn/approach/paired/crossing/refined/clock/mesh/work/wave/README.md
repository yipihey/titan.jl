# An inward disturbance in the 205-shell calculation

In the eight-way minmod experiment, six interior faces move outward
briefly, while the origin stays fixed at zero. The first moving face
reaches +0.0923 km/s and falls to −0.3524 km/s by 79,939 s. The first
shell has zero direct artificial viscous heating throughout this
interval. The velocity reversal extends beyond that shell, with a
measurable change in pressure support. Its origin remains unresolved.

[Velocity extrema](peaks.csv) · [Per-step observations](history.csv) ·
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
the ungraded start exactly. A comparison of evolved states is needed
before drawing conclusions.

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
36 and runs the graded initialization checks.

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
