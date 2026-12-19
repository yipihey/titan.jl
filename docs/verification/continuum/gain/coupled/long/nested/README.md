# Initial pressure sensitivity on nested z = 19 grids

The pressure reversal in the [spectral run](../README.md) warrants a
check of the initial profiles. The 199-shell calculation bisects the
logarithmic intervals of the 100-shell grid. Both have the same
innermost shell. All 101 coarse faces coincide exactly with fine faces
at initialization in radius, enclosed gas mass and velocity. Both runs
use identical configuration and boundary data. They do not have the
same cell averages.

## Why the inner density can rise with radius

On every log-linear part of the enclosed mass curve in panel B of
[the digitized input](../../../../../z19.md), write M ∝ r^s.
The corresponding density is s M / (4π r³). Thus s > 3 implies
increasing density, and a change in slope at fixed mass and radius
causes a jump in the reconstructed density. Titan uses finite-volume
mass differences. Those average the jump over different radial spans
as resolution changes.

The [input comparison](panels.csv) has a single interval with s > 3.
From 0.370493 to 0.455323 pc the exponent is 3.86531. At its outer
edge the slope changes to 2.53888. The one-sided densities from panel
B there are 3.721e−21 and 2.444e−21 g cm⁻³. In panel A the number
density decreases from 990 to 906 cm⁻³ across the same interval.

For a separate sensitivity check integrate the panel A power laws with
a nominal constant particle mass of 1.22 m_H. Extend its innermost
number density to the origin. At 0.199673 pc this gives 1.1251 M☉
compared to 1.7508 M☉ in panel B. At 0.455323 pc it gives 11.9761
versus 16.8717 M☉. This conversion is a diagnostic assumption.
Different plotting averages and sampling may also contribute.
Neither profile has been adjusted to force agreement.

## Same radius, different pressure gradient

The shared outer face of shells 84 and 167 lies at 0.449228 pc.
The following measurements are from [step zero](grid-0.csv).
Forces are signed outward. The pressure difference is the gas plus
turbulent pressure on the inner side minus that on the outer side,
recovered from the recorded acceleration times the dual mass divided by
area. The dual mass is the mean of the two adjacent shell masses.

| Quantity | 100 shells | 199 shells |
|---|---:|---:|
| Gravity (cm s⁻²) | −5.00854e−9 | −5.00854e−9 |
| Dual mass (g) | 2.32681e34 | 1.21948e34 |
| Pressure difference (dyn cm⁻²) | 1.08855e−11 | 1.20491e−11 |
| Pressure acceleration (cm s⁻²) | +1.12962e−8 | +2.38576e−8 |
| Net acceleration (cm s⁻²) | +5.89134e−9 | +1.85317e−8 |

The pressure difference rises by about 11% while the dual mass
falls by 48%. The acceleration ratio is 2.11. At the matched time
of [step 10](grid-10.csv), 2.2666015625e8 s, the pressure acceleration
still differs by a factor of 2.11. These are local values on two
different stencils. They identify sensitivity to the reconstruction.
They do not establish that it causes the later oscillation. Compare
integrated forces over finite regions as well as values at shared faces.

## Time refinement control and reproduction

Halving the curvature tolerance left all 29 accepted state trees
identical through 5.11332157954e11 s. The [step 29 forces](time-29.csv)
match on all 99 interior faces. This interval has identical accepted
steps, so it cannot measure time convergence. Step 30 reached
7.41433429034e11 and 6.00815985596e11 s. The comparison rejected these
unequal times.

Use the three fresh [runs](../README.md), Python 3.11 or newer,
h5dump and the scripts at 185d86f. BASE is the original spectral cloud,
GRID the 199-shell run and TIME the tighter 100-shell run. The files
use one-based indices of the inner shell, accelerations in cm s⁻² and
radius in cm. The export records Float32 accelerations. Grid, enclosed
mass and velocity comparisons use Float64 checkpoints.

```sh
python3 -B test/test_force_window.py
python3 -B scripts/abn02_density.py > panels.csv
for i in 0 10; do
  python3 -B scripts/compare_cloud_forces.py "$BASE" "$i" "$GRID" "$i" > "grid-$i.csv"
done
python3 -B scripts/compare_cloud_forces.py "$BASE" 29 "$TIME" 29 > time-29.csv
for i in {01..29}; do
  f="ck/ck_0000000$i.h5"
  h5diff -q "$BASE/$f" "$TIME/$f" /state || exit 1
done
```

Timing caveat for the retained runs on 12 December 2026. The 199-shell
process during step 11 and the experimental group scaling run during
first-call compilation were suspended for about 10 seconds for browser
verification within the four-core budget. Exclude those wall times
from speed comparisons. Neither the baseline nor the time refinement
was suspended.

The 199-shell job was also suspended for about 20 seconds in step 32
for the checkpoint reader tests and 17 seconds in step 39 for browser
checks. Additional scheduling pauses affected steps 52, 65, 74 and
75. Exclude those durations as well. The
[comparison tools](../../../../../../RUNS.md#compare-saved-epochs-during-cloud-collapse)
can now read the reference at step 93 during later evolution.

The [time comparison](time/README.md) follows both 100-shell runs to
the same elapsed time and measures the last pressure reversal.

For the December 12 power interruption at 16:02 PST exclude the
199-shell intervals 77–79, the tighter time run at 136 and the
100-shell pilot at 263 from timing comparisons. The last verified
checkpoints at suspension were 78, 135 and 262 respectively.

## Force balance through a common radius

The [integrated comparison](regions/README.md) separates the
force inside each sphere from the contribution of the final face.
At 0.16877 pc the sign of the initial pressure moment depends on
whether the next shell crosses the edge of the constant-density
core. At step 28 the gas at that radius moves outward on the
coarser grid and inward on the finer grid.

At [523,364.75 years](equal/README.md) both flows at this radius
are inward. The fine grid contains 11.6% less gas inside the sphere
and gives 41.7% less instantaneous H₂ cooling power there. The
full cloud's integrated H₂ escape differs by only 0.073%.
