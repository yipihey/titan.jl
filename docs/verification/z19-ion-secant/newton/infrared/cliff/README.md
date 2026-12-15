# The step from 929 seconds to 0.24 seconds

**The first failure at 741 comes after Newton convergence.** All
seven subsequent accuracy rejections are controlled by the group 1
infrared energy of shell 28. The solution in this shell already
has an [independently measured problem with radiative power](../faces/README.md).
Keep the angular and accuracy checks. Test the [spatial coupling
change](../faces/matching/README.md) before tuning growth factors.

The [replay](angular.csv) reproduces all three accepted states at
740, 741 and 742. At 740 neither stage used a Cauchy correction.
That resolves the uncertainty in the controller comparison below.
Both Newton rules give an upper growth factor of 1.50. A separate
limit on growth following a nonincreasing step reduces both to
1.20. Both would propose 1,114.383 s.

## What the solver counted

The first trapezoidal stage of 741 took eight Newton iterations.
The final material residual was 2.17 × 10⁻¹⁰ on its solver scale.
Both line closure errors were below 10⁻⁶. The corrected angular
means remained positive, but extrapolation to the end of the
step gave −0.000775 erg cm⁻³ on the first outward annulus of
shell 28. The stepper counted that failure under
`rejected_newton` and halved the step. The eight later
[midpoint energy tests](radiation_midpoints.csv) passed.
The [four accepted Newton iterations](solver.csv) exclude
all the work on discarded trials.

The second step of the analysis recomputes every recorded family
maximum in the [time error estimator](errors.csv) and checks its
input values against the original and accepted stage datasets.
The estimator takes the largest scaled curvature among density,
temperature, group energies, molecular and nuclear composition,
velocity and convection. The largest non-radiation value on any
completed attempt at 741 was 1.33 × 10⁻⁵.

| [Full duration (s)](winners.csv) | IR error before weighting | Weight | Reported maximum | Decision |
|---:|---:|---:|---:|---|
| 557.191 | 80.42 | 0.0164 | 1.32 | retry |
| 387.925 | 101.56 | 0.0293 | 2.98 | retry |
| 179.885 | 116.27 | 0.1028 | 11.95 | retry |
| 41.630 | 88.36 | 0.9267 | 81.89 | retry |
| 8.326 | 32.52 | 1 | 32.52 | retry |
| 1.665 | 4.72 | 1 | 4.72 | retry |
| 0.613 | 4.18 | 1 | 4.18 | retry |
| 0.240 | 1.15 | 1 | 1.15 | accept |

At 2,387 K this shell is below the existing 2,500 K thick-gas
branch. The group weight includes the ratio of the radiation
storage time to the proposed duration, capped at one, with the
radiation energy fraction as a lower bound. The storage estimate
uses total group energy times radial width divided by the larger
of the two sums of absolute face fluxes. The weight rises by a
factor of 56 between the first and fourth complete attempts.
The unweighted error is already large. The changing weight
amplifies the increase as the attempts get shorter. The control
law assumes a decreasing error when it predicts the next duration
from the previous one. This example violates that assumption.

The original acceptance limit is 1.2 and the requested relative
tolerance is 0.005. Step 741 passes the former while exceeding
one in normalized error. No tolerance or weight was changed.
Between [740 and 741](ir.csv) shell 28 warms by 0.00002086 K
while its group 1 energy rises by 6.85%. The outer F₁ briefly
turns inward. The audit also checks the adjacent binary explorer
samples for energy, absolute flux and reduced flux against the
original checkpoints. The signs here come from the checkpoints.

## Can more angular samples fix this step?

A second process with the same solver replayed 741, logging the
[face quantities](transition.csv) on all 17 stage evaluations that
reached the angular check. Both independent processes recovered
the original accepted HDF5 state exactly. The [ray reconstruction](coupling.csv)
finds 56 negative intensities on the first trial. In the worst
direction the previous value was 0.0087945. The raw mean 0.47046
was rescaled to 0.0040098 by the flux correction. Extrapolating
from this mean gives the independently measured negative intensity.
For the accepted endpoint the 10,100 directional means match the
stored intensities within 4.42 × 10⁻¹⁶ on the [usual scale](../faces/matching/README.md).

On a short step the inverse time length in the transport equation
can make the effective stage depth τ very large even in gas of
small spatial optical depth. For the BDF endpoint of the accepted
step in shell 28, τ is about 242. The straight-line upper bound on
the exponential in the [previous analysis](../faces/README.md)
becomes very loose. Retain that bound and also integrate the
exponential exactly with the area bounded by its outer value.
For radius R, extinction a including the inverse time length,
power divided by c denoted P, and largest effective directional
source qₘₐₓ, the second inequality is

```text
Pₒ ≤ exp(−τ) Pᵢ + 4π R² qₘₐₓ [1 − exp(−τ)] / a .
```

It follows from the same weighted radial divergence inequality
because qₘₐₓ ≥ 0 and r² ≤ R². Both bounds hold simultaneously.
The `continuous` column of the coupling audit uses the smaller upper
limit. The original chord report retains the secant value for comparison.
A unit-source analytic test integrates the exact spherical volume
at four depths. Rechecking the single-face, distributed and original
BE windows with the tighter test leaves all their results unchanged.

| [Stage](coupling.csv) | Net power / annular bound | Net power / tighter continuous bound |
|---|---:|---:|
| Initial rejected trapezoidal stage | 2.010 | 1.245 |
| First complete BDF endpoint | 1.953 | 1.121 |
| Accepted trapezoidal stage | 30.76 | 4.974 |
| Accepted BDF endpoint | 19.87 | 2.878 |

Across all 17 stages, 14 violate the annular bound and eight
violate the tighter continuous bound. All violations occur in
shell 28. These are one-sided tests of outward power. A negative
ratio means inward power and gives no test of an inward limit.
At the last BDF endpoint the [angular sweep](angles.csv) gives
−1.5770 × 10²³ erg cm⁻¹ while the moment equation gives
+1.8664 × 10²⁴ erg cm⁻¹ for the outer net power divided by c.
The sweep still points inward at 128 angular subdivisions per
annulus. No nonnegative angular solution of the prescribed
implicit stage can give the two recorded lab powers with those
fixed sources. Changing the coupled solution can change those
sources. The [first distributed replay](../faces/matching/README.md)
stops at the clock of 599. Later experiments reach [the clock
of 741](../faces/matching/through741/README.md) and cross the
[clock of 759](../faces/matching/through741/proposal/README.md).
They change the radiation field before the failure.

## What the controller could know

The [comparison](limits.csv) applies each of the temperature and
compression limits in `5c940226` to the actual states of Run 63
after steps 616–759. Neither limit would shorten a proposal.
For the [123 clean decisions](bounds.csv) with an observed
successor, retain every possible Cauchy flag consistent with
the observed factor and the stage counts. The proposed growth
limit would leave 78 decisions unchanged. In the remaining 45
the effect depends on an unrecorded flag. Of the 19 following
steps that retried, 17 would have the same proposal regardless.
The archived counts alone leave two cases open, after 625
and 740. The [paired replays](retries/README.md) resolve both.
The new growth limit leaves the initial proposal unchanged
before all 19 of these retries.
A screen at fixed states cannot predict the later trajectory.

The largest slowdown occurred with only three Newton iterations
in each stage of 740. The error estimate was 0.04337. The
controller permitted growth by a factor of 1.20 after a 928.65 s
step. A cap aimed at many iterations misses this case.

| [Interval](cost.csv) | Accepted | Simulated s | Wall s | GMRES | Solver retries | Error retries |
|---|---:|---:|---:|---:|---:|---:|
| 644 → 740 | 96 | 80,680.72 | 2,090.27 | 3,122 | 12 | 0 |
| 740 → 741 | 1 | 0.239981 | 192.94 | 173 | 1 | 7 |
| 741 → 759 | 18 | 28.09 | 303.43 | 223 | 0 | 0 |

The last interval recovered to a 5.14 s timestep. The process
stopped at its four-hour wall budget after 759. The [known
radiation inconsistency](../faces/README.md) already affects this
lineage. These numbers describe the numerical trajectory only.

## Reproduction

Use the [Run 63 environment](../../../README.md) and S at
`7dafa1ed`. To reproduce the stop independently of hardware,
use 432 steps from 327 with sufficient wall budget. Check
numerical contents and work counts separately from wall time
and local file hashes. Use the [previous prefix](../faces/README.md)
through 644.

```bash
set -eo pipefail
p=docs/verification/z19-ion-secant/newton/infrared/cliff
ac="$OUT/through759"
et="$OUT/cliff741"
python3 -B scripts/cloud_prefix.py "$Y" 759 "$ac" --extend
cat "$OUT/through644/prefix.sha256" "$p/extension.sha256" | cmp - "$ac/prefix.sha256"
python3 -B scripts/cloud_step_limits.py "$Y" "$ac" 616 759 > "$ac/limits.csv"
cmp "$ac/limits.csv" "$p/limits.csv"
python3 -B test/check_step_growth.py "$ac" --bounds | cmp - "$p/bounds.csv"
python3 -B scripts/cloud_cost.py "$ac" 644 740 741 759 | cmp - "$p/cost.csv"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S" \
  scripts/cloud_error_trace.jl --angular "$TABLES" "$Y" "$ac/prefix.sha256" "$et" 740 741 742
for name in angular errors; do cmp "$et/$name.csv" "$p/$name.csv"; done
python3 -B test/test_cloud_error.py
python3 -B test/check_ir_transition.py "$Y" "$ac" 735 759 28 | cmp - "$p/ir.csv"
python3 -B test/check_cloud_error.py "$Y" "$ac" "$et" | cmp - "$p/winners.csv"
ft="$OUT/faces741"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S" \
  scripts/cloud_ir_faces.jl "$TABLES" "$Y" "$ac/prefix.sha256" "$ft" 741 1
python3 -B test/check_cloud_ir_retries.py "$Y" "$ac" "$et" "$ft" 741 | cmp - "$p/coupling.csv"
python3 -B test/test_cloud_ir_chords.py
python3 -B scripts/cloud_ir_chords.py "$ft" 28 0,8,32,128 1 16 17 | cmp - "$p/angles.csv"
awk -F, 'NR==1||($7>=27 && $7<=29)' "$ft/faces.csv" | cmp - "$p/transition.csv"
```
