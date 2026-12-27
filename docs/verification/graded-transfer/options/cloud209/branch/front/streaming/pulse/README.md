# Resolving a pulse in the optical band

Run 110 uses six groups. This offline experiment changes only the weight
of group 2 (0.7551–11.2 eV) in the timestep curvature test. The equations,
Newton and line convergence criteria, and other controller variables stay
unchanged. A twofold or fourfold tolerance multiplier should increase a
step controlled by a smooth quadratic signal by √2 or 2, respectively.

Starting at step 3629, each path advances 932647.4269846553 s. The reference
uses the archived accepted path through 3686 and a fresh step ending at
136594496840000 s with zero low part. Both trials run freely to this same
clock. The final step of each path reproduced exactly after a checkpoint
reload. The test uses f441d875, the solver that produced Run 110.

| Optical multiplier | Steps | H₂ transfers | Newton | GMRES | Largest sampled optical difference / peak |
|---|---:|---:|---:|---:|---:|
| 1 (reference) | 58 | 233 | 579 | 3727 | — |
| 2 (intermediate) | 41 | 165 | 442 | 2953 | 0.223% |
| 4 (trial) | 32 | 129 | 349 | 2414 | 0.303% |

The fourfold trial saves 45% of the transfers. Summed solver wall times
were about 4526, 3679 and 3042 seconds, respectively. These include
different compilation costs and the reference uses historical timings.
Compare [work counts](work.csv) first. No endpoint errors were used to
select timesteps.

[Light curves](curves.csv) use the outward face luminosity in solar units
at shells 125, 162, 166 and 169. Temperatures are in K and molecular
fractions are dimensionless. [Differences](errors.csv) use linear
interpolation on the union of saved times. The peak is the maximum
sampled value, and integral_fraction is the signed trapezoidal difference
divided by the reference integral. The largest absolute optical integral
difference is 4.72e-5 of the reference. Sampling and numerical error both
contribute. The peak times are quantized by the accepted steps.

At the common endpoint, the largest absolute temperature discrepancy
fell from 0.072 K to 0.057 K when reducing the multiplier from four to
two. The largest chemistry difference increased from 4.55e-6 to 5.21e-6.
Some luminosity integrals also changed nonmonotonically. The reference is
itself a numerical solution. This interval supports testing less expensive
optical stepping, but does not establish a general error bound. The
experimental patch affects the whole group including opaque cells.
It is excluded from production.

## Effect of output times

[Sampling comparison](cadence.csv) reconstructs the piecewise linear
reference at the trial times, then joins those samples linearly.
The difference between this reconstruction and the original interpolant
is the sampling contribution. The remaining difference is between the
trial and reconstruction. Its maximum occurs at a trial node because
both curves have the same knots. It includes uncertainty from reference
interpolation. Absolute maxima use the field units and need not add.
Signed trapezoidal integral differences, each divided by the original
reference integral, add exactly in real arithmetic.

For both optical relaxations at all four measured faces, resampling
alone produces a larger maximum discrepancy than the observed total.
For example, the fourfold trial at face 166 has a signed fractional
integral difference of −2.24e-5, combining −1.10e-4 from sampling with
+8.81e-5 from differences at accepted times. Cancellation makes the
small integrated difference a poor accuracy test on its own. The
largest discrepancy at accepted times relative to the nominal peak
across the four faces is 0.101% for twofold and 0.147% for fourfold.

The optional tight replay quarters the global time error tolerance for
all families, starting from the same saved step 3629. For smooth
second-order curvature estimates this targets half the step size.
The replay checks exact final-step restart agreement. Compare its
own accepted clocks and work before interpreting it as a finer reference.

## Reproduction

Run from the integrated checkout using Julia 1.12.6. B is the Run 110
directory, LIT the verified H₂ tables and OUT an empty absolute directory.
QT is a clean f441d875 checkout with its original Julia manifest.
Create two independent checkouts of that revision, HALF and QUARTER,
with the same manifest. Use absolute paths for these checkouts.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
d=docs/verification/graded-transfer/options/cloud209/branch/front/streaming/pulse
git -C "$QUARTER" apply "$PWD/$d/optical.patch"
sed 's/0.25 : 1.0/0.5 : 1.0/;s/Fourfold relaxation/Twofold relaxation/;s/a nominal doubling of dt/a nominal sqrt(2) increase in dt/' "$d/optical.patch" | git -C "$HALF" apply -
pulse_replay() {
  julia --project="$1" --startup-file=no --compiled-modules=existing \
    "$d/replay.jl" "$LIT" "$B" "$OUT/$2" "$3"
}
pulse_replay "$QT" reference reference
pulse_replay "$QUARTER" trial trial
pulse_replay "$HALF" intermediate trial
# Optional time refinement on the original solver. Include before comparison
# to generate tight-errors.csv and append the refined curves and work.
pulse_replay "$QT" tight tight
PYTHONPATH=scripts python3 -B "$d/compare.py" "$B" "$OUT" "$OUT"
PYTHONPATH=scripts python3 -B "$d/cadence.py" "$OUT/curves.csv" "$OUT/cadence.csv"
PYTHONPATH=scripts python3 -B "$d/test_cadence.py"
python3 -B scripts/compare_cloud_states.py "$OUT/reference/step-3687.h5" "$OUT/trial/step-3661.h5" > "$OUT/endpoint.csv"
python3 -B scripts/compare_cloud_states.py "$OUT/reference/step-3687.h5" "$OUT/intermediate/step-3670.h5" > "$OUT/intermediate-endpoint.csv"
```

## Shock position and optical variability

Run 110 steps 3150–3860 contain seven complete intervals between
successive outward changes of the reported accretion shock face.
[Interval data](phase.csv) use the first accepted output with the new
face as phase zero and the next such change as phase one. The shock
diagnostic selects a sonic face using the velocity jump and local sound
speeds. A change identifies a grid location, with no subcell estimate
of the physical shock position. The lower and upper durations in seconds
allow either change to occur anywhere within its preceding step. The
normalization uses the initial central free-fall time of 3.59835e13 s.

| Shell crossed | Duration (s) | Steps | Peak H₂ curvature | Peak optical curvature |
|---|---:|---:|---:|---:|
|105|1,936,232|77|41|18|
|106|2,150,370|81|42|22|
|107|2,278,545|84|37|30|
|108|2,501,405|91|38|38|
|109|2,733,525|97|38|47|
|110|2,961,096|104|39|55|
|111|3,258,986|111|43|62|

Counts use the largest normalized term at acceptance over (first,last].
Other variables account for the remaining steps. The first to last
duration increases from 5.38e-8 to 9.06e-8 initial free-fall times.
Of 272 optical peaks, 271 occur at shells 162–169. These steps advance
23.2% of the elapsed simulation time, consume 38.9% of the 54,454
solver wall seconds and include 1,093 of 2,726 H₂ transfers. This
groups the cost of whole steps by their accepted error estimate.
It cannot assign that cost to a particular kernel or predict how
many steps a changed controller would save.

The shell column is the gas cell immediately outside the newly reported
face. The H₂ fraction in this fixed cell crosses 0.05 and 0.005 at
the linearly interpolated phases phase_x005 and phase_x0005. These
levels sample a decade of depletion. The change can include advection.
The h2_local column counts chemistry peaks for H₂ in this cell.
Radii r0 and r1 are in solar radii.

[Optical peaks](maxima.csv) include every strict interior sampled
maximum of group 2 luminosity in shells 125, 162 and 169. Here the
luminosity in solar units averages the inner and outer face powers,
unlike the outer face alone in the timestep trial above. The xH2
column uses the shell being crossed. Each of the 36 maxima agrees
with its checkpoint for both quantities at Float32 output precision.
The adjacent sample spacings before_s and after_s are in seconds.

At shell 125 two maxima recur in each of the last six intervals.
From interval 109 to 110 the earlier maximum grows from 16.01 to
20.16 solar luminosities while the later one grows from 16.85 to
19.02. This changes which peak dominates. A comparison of the global
maxima alone would suggest an abrupt shift from phase 0.337 to 0.215.
The two peaks individually move from 0.219 to 0.215 and 0.337 to
0.343. Their repeated timing relative to shell crossings motivates
a spatial refinement test before interpreting the pulses as physical
variability. Time refinement alone cannot resolve this question.

Run independently in a fresh output directory with the same B and d
as above. This reads the solver ledgers, Explorer profiles and peak
checkpoints without changing the live calculation.

```sh
PYTHONPATH=scripts python3 -B "$d/phase.py" "$B" "$OUT"
```
