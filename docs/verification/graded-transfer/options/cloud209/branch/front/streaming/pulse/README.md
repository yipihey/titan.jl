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

The tight replay quarters the global time error tolerance for
all families, starting from the same saved step 3629. For smooth
second-order curvature estimates this targets half the step size.
The replay checks exact final-step restart agreement. Its final step 3750 reproduced exactly with a fresh workspace.

### Matched tighter comparison

The [tighter path](tight/steps.csv) took 121 steps and 490 H₂ transfers
over the same 932647.4269846553 s, or 2.592e-8 initial free-fall times.
The change was a quarter of the nominal curvature tolerance in all
families. The other three paths retain the original global tolerance.
Their optical multipliers affect only group 2.

| Optical multiplier | H₂ transfers | Largest optical discrepancy on union | At accepted nodes | Endpoint max ΔT (K) | Endpoint max ΔxH₂ |
|---|---:|---:|---:|---:|---:|
| [1](reference-vs-tight.csv) | 233 | 0.233% | 0.0411% | 0.0597 | 4.26e-6 |
| [2](intermediate-vs-tight.csv) | 165 | 0.262% | 0.0865% | 0.1170 | 9.47e-6 |
| [4](trial-vs-tight.csv) | 129 | 0.328% | 0.1619% | 0.1316 | 8.81e-6 |

[Union discrepancies](tight-errors.csv) and [node discrepancies](cadence.csv)
are normalized by each tight light curve's sampled peak. Endpoint
differences use all 209 shells at the exact same clock. Temperature
differences peak in shell 110 and molecular differences in 111. The
fourfold path saved 44.6% of the nominal H₂ transfers at the expense
of about four times the peak optical discrepancy at accepted nodes.
This result is for one pulse. Spatial errors and the different
endpoint responses of the coupled gas still need separate checks.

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
pulse_replay "$QT" tight tight
PYTHONPATH=scripts python3 -B "$d/compare.py" "$B" "$OUT" "$OUT"
PYTHONPATH=scripts python3 -B "$d/cadence.py" "$OUT/curves.csv" "$OUT/cadence.csv"
PYTHONPATH=scripts python3 -B "$d/test_cadence.py"
for src in reference/step-3687 intermediate/step-3670 trial/step-3661; do
  python3 -B scripts/compare_cloud_states.py --refine-time "$OUT/$src.h5" "$OUT/tight/step-3750.h5" > "$OUT/${src%/*}-vs-tight.csv"
done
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

## Where the luminosity increases

[Face powers and storage](origin.csv) use the 13 local maxima in
the **shell-averaged** optical luminosity at shell 125. At each of
these same times the calculation samples the four shells from k−1
to k+2, where k is the shell being crossed. No propagation delay has
been subtracted. The inner and outer columns are signed outward
group 2 powers. Gain is outer minus inner. For the six intervals
with two peaks, the largest positive gain among these four shells
is always in k at the first peak and in k+1 at the second.

| Step | Shell | Temperature (K) | Inner | Outer | Gain | Storage rate | Shell optical depth |
|---|---:|---:|---:|---:|---:|---:|---:|
|3736|111|4556|0.069|25.220|25.152|0.00884|54.67|
|3736|112|2734|25.220|25.494|0.274|0.00007|0.103|
|3774|111|6790|0.028|2.525|2.497|0.03340|5085|
|3774|112|2792|2.525|21.272|18.747|0.00034|0.855|

All powers are in solar luminosities. Each face power uses checkpoint
radius and flux. The storage rate estimates the derivative of shell
volume times group energy density by fitting a quadratic through
three adjacent checkpoints on the unequal time grid. Left and right
are the two one-sided secants. For k and k+1, both stay below 0.034
solar luminosities in magnitude at every sampled peak. Required is
gain plus storage. It includes the effects of velocity-dependent
transport and radiation work, so it cannot by itself measure emission.
T, rho and E are in K, g/cm³ and erg/cm³. xH2 counts the fraction
of hydrogen nuclei bound in H₂.

Depth uses total extinction in cm²/g from the Float32 log opacity
profile times checkpoint density and shell width. Pair depth averages
this and the next shell's depth. Outer tie estimates the weight of the
thin flux constraint on the outer face from that pair and the configured
smooth ramp. On the outer face of k+1 this weight is 0.998–1 at the
six early peaks and 0.577–0.693 at the six later peaks. This association
makes the transition between flux closures worth testing along with
spatial refinement. It does not establish a numerical origin.

```sh
PYTHONPATH=scripts python3 -B "$d/origin.py" "$B" "$OUT/origin.csv"
```

## Independent vacuum propagation check

The outer optical pulse crosses seven wide shells between faces 162
and 169 (numbered by the shell inside each face). A spatial test can
isolate the propagation of a radial beam with no sources, scattering,
matter motion or background. The analytic output is the input
luminosity delayed by the radial distance divided by c.

In the fully thin VEF branch, `_thin_flux_over_c` returns the signed
angular factor times the upstream cell energy density. For an outward
radial beam the factor is one. A stationary shell with inner and outer
radii a and b and volume V then has stored energy U and outgoing
luminosity L related by

    U/L = V/(4π b² c) = (b-a)/c × (1 + a/b + (a/b)²)/3.

This is shorter than (b-a)/c. A steady radial beam has E proportional
to 1/r². Using the volume mean E with area V/(b-a) instead recovers
the correct residence time. This geometry already occurs in Titan's
spherical M1 cone treatment. This test concerns VEF in the radial
limit and does not change either closure.

### Timing and smearing

For a fixed positive residence time τ, energy conservation gives
τ dL/dt = L_in − L. The impulse response is exponential, with mean
τ and variance τ². Means and variances add across shells. This
[continuous-time calculation](vacuum.csv) is independent of the
step controller. On the Run 110 grid, the exact delay is 242,899 s
(6.75e-9 initial free-fall times). The existing radial limit gives
191,790 s, short by 21.04%. Its standard deviation is 81,106 s.
Changing the area restores the centroid, but the spread increases
to 102,720 s. The analytic radial beam has zero spread. A peak time
in a varying medium is a separate observable.

### Comparison with Run 110

[Driven calculation](driven.csv) starts both discretizations from
the same archived shell energies at step 3629 and uses the recorded
outer face luminosity at 162, linearly interpolated between step
endpoints. It uses TR-BDF2 on the accepted clock with the interpolated
inlet at the trapezoidal stage. After one analytic crossing time,
the existing radial limit differs from the measured face 169 power
by at most 0.050 solar luminosities at the sampled times. This tests
whether the simplified operator resembles this window. The full
solution has absorption, emission, angular structure and gas motion.
The comparison cannot assign the vacuum bias directly to that solution.

### Pulse accuracy at matched output times

For [radial refinement](shape.csv) each discrete model starts at
steady state for the first input value. This avoids imposing the
archived energy of one discretization on another. Subdivide every
shell equally in radius and every accepted interval equally in time.
Measure maximum absolute luminosity error against the delayed inlet
at the original sample times after one crossing. All errors below
are in solar luminosities using eight time subdivisions.

| Pieces per shell | Outer area | Mean area | Mean area with linear reconstruction |
|---|---:|---:|---:|
| 1 | 2.894 | 2.110 | 1.643 |
| 2 | 2.099 | 1.604 | 0.891 |
| 4 | 1.382 | 1.109 | 0.369 |
| 8 | 0.842 | 0.692 | 0.147 |
| 32 | 0.253 | 0.211 | 0.017 |

Changing from one to eight time subdivisions on the original mesh
changes the outer-area error by less than 0.004. Spatial error
dominates this benchmark. The [linear trial](linear.csv) extrapolates
from the current and upstream shell means of luminosity to the outer
face, using the specified inlet at the first boundary. It preserves
a linear ramp but gives negative outgoing flux for an initially dark
shell illuminated by a sudden positive inlet. It remains offline.
Correcting the centroid alone would leave substantial pulse smearing.
A production change also needs tests of positivity, a stationary
isotropic bath, diffuse and inward radiation, and the coupled front.

```sh
PYTHONPATH=scripts python3 -B "$d/test_vacuum.py"
PYTHONPATH=scripts python3 -B "$d/vacuum.py" "$B" "$d/curves.csv" "$OUT"
```

## Conserving radiation during a radial translation

A positive reconstruction alone cannot guarantee positive energy
after a TR-BDF2 step. In an isolated cell with a dark inlet and decay
time τ, define z = Δt/τ. Substitution into the two stage equations gives

    E_new/E_old = (1 − (√2 − 1) z) / (1 + (1 − 1/√2) z)².

The sign changes above z = 1 + √2. For the linear trial with zero
inlet the outgoing luminosity is twice the mean and τ is halved.
Applied to the original outer-area residence time of shell 163, the
isolated-cell threshold is exceeded by 4 of 58 nominal intervals,
10 of 41 intermediate intervals and 16 of 32 trial intervals. This
is a shutoff stress test. The actual input is illuminated, so these
counts do not imply negative values in the accepted solution.

In the stationary outward radial vacuum limit, set x = (r − r_in)/c.
Radiation energy in a shell is the integral of luminosity over x.
[The offline remap](remap.py) translates the luminosity profile by Δt,
including incoming light in reverse time order, and integrates overlaps
with the new shells and the exit interval. The two reconstructed
endpoints have the original mean. The upstream difference sets the
slope, bounded by the downstream mean. Local extrema and the final
shell have zero slope. Without the downstream bound, a unit shutoff
on 20 equal cells produced a maximum of 1.28125 at half a crossing
time per step. The bound prevents new extrema for these input data.
The reference implementation uses integer multiples of a common
binary time unit for overlap lengths so tiny exit intervals cannot
vanish when subtracting nearly equal floating-point widths.

### Interval-averaged flux and the cost of resolution

[Flux comparisons](remap.csv) use averages over all 58 nominal
intervals, including the initial transit. The input starts steady at
the first recorded value. For the three TR-BDF2 cases the exit integral
is inferred by energy conservation, so their balance column is only
an arithmetic check. For the remap the exit is independently integrated.
Its largest cumulative imbalance relative to initial energy was below
1e-15. Repeated projections can increase smearing, as the four-substep
trials demonstrate. These errors use interval means and cannot be
compared directly with the endpoint errors above.

| Pieces per shell | Outer area | Mean area | Linear | Bounded remap |
|---|---:|---:|---:|---:|
| 1 | 2.843 | 2.092 | 1.605 | 1.390 |
| 2 | 2.095 | 1.575 | 0.910 | 0.533 |
| 4 | 1.393 | 1.087 | 0.374 | 0.113 |
| 8 | 0.845 | 0.684 | 0.136 | 0.023 |

[Clock comparison](remap-clocks.csv) samples the same nominal inlet
at each trial's accepted times and observes all paths on the same 58
intervals. Intermediate observations integrate the relevant fraction
of a translation without projecting the state again. Sampling compares
the two exactly delayed, piecewise linear inputs. Transport compares
the remap with the delayed input it actually received. Total compares
the remap with the delayed nominal input. The three columns are maximum
absolute discrepancies in solar luminosities. At eight pieces per
shell the 32-step clock gives 0.053 total, versus 0.023 for 58 steps.
The seven-shell interval here is a diagnostic selection. No interface
between this algorithm and participating matter has been validated.
The model excludes opacity, inward rays, angular spread, gas coupling
and mesh motion. There is no production change or timing claim.

```sh
PYTHONPATH=scripts:"$d" python3 -B -m unittest test_vacuum test_remap
PYTHONPATH=scripts python3 -B "$d/remap.py" "$B" "$d/curves.csv" "$OUT"
```

## Is the outer segment actually passive?

[Integrated group 2 energy](budget.csv) compares the four coupled
trajectories from the same initial state to the common target time.
This uses the signed comoving fluxes at faces 162 and 169 and the
change in radiation energy in shells 163–169. The calculation checks
endpoint hashes and face powers and integrates checkpoint energy
densities over the fixed spherical shells. A positive remainder
means more energy left or accumulated than entered through these
two comoving fluxes.

For the 58-step path, local quadratic integration gives
6.12037e40 erg entering and 6.18390e40 erg leaving. Stored radiation
decreases by 4.78256e38 erg. The remaining 1.57082e38 erg is 0.257%
of the incoming energy. The tight path gives 0.262% with quadratic fits and
0.264% with trapezoids. Across all four paths the fraction ranges
from 0.253% to 0.262% with quadratic fits and 0.264% to 0.273% with
trapezoids. Interior intervals use the average of the two adjacent
three-point fits. The end intervals use their one available fit.

The remainder combines matter exchange, radiation work, advection,
the boundary-spectrum correction and numerical errors. The output
quadratures use accepted endpoints and omit the TR stage. Their
difference estimates sensitivity to sample spacing and is not a
rigorous error bound. These numbers alone cannot determine how
much gas cooling or heating would be lost in a vacuum treatment.

```sh
PYTHONPATH=scripts:"$d" python3 -B -m unittest test_budget
PYTHONPATH=scripts python3 -B "$d/budget.py" "$B" "$OUT" "$d/curves.csv" "$OUT/budget.csv"
```

Use the exact checkpoints listed in curves.csv. For a fresh replay
with different file hashes, use its newly generated curves.csv.

## Replaying the radiation source terms

The [endpoint audit](exchange.jl) uses the original solver and its
H₂ and CIA tables in a separate process. A zero increment with an
identical old state removes temporal storage from the residual.
The negative radiation energy residual then predicts the instantaneous
change of shell radiation energy. No checkpoint is advanced here.

[Each sampled row](exchange/exchange.csv) records emission and absorption
as separately rounded powers. Use the compensated continuum term when
taking their difference. Lines is the signed group source already in
the moment equation. The explicitly transported H₂ lines are separate.
Gain is outer minus inner comoving luminosity. Transport is inferred
from the residual and combines velocity-dependent transport, work and
the bath edge term. With these signs the rate is continuum plus lines
minus gain minus transport. Powers are in solar luminosities and
thermodynamic quantities use cgs units. Acoustic is shell mass times
sound speed squared in erg.

At the first maximum in the last complete interval, the gas in
shell 111 loses 19.508 solar luminosities to the continuum and 5.707
to grouped lines. At the second, the outer neighbour supplies 18.749
from the continuum and absorbs 0.00176 through lines. In shell 111
at that second maximum, each of the opposing continuum powers is
about 2.04e7 solar luminosities while their compensated net is −0.431.
Float32 emission and absorption totals would lose this difference.

### Energy exchange in the seven outer shells

[All nominal endpoints](exchange/interval.csv) span exactly the
earlier budget window. The [integrals](exchange/integral.csv) are
in erg, except the dimensionless last column. With local quadratic
integration over shells 163–169 the net continuum input to radiation
is 1.61101e38 erg. Grouped lines add 7.67e33 erg. The combined
transport term removes 2.85e35 erg. The integrated instantaneous
radiation rate differs from the measured storage change by +3.74e36
erg, versus −4.02e36 erg for trapezoids. These are endpoint
quadratures of a spatial operator, not a discrete conservation check
using the time integrator's own stages.

The net radiative loss of each gas shell to group 2 during this
pulse is 4.47e-8 to 3.04e-7 of its initial gas pressure times volume.
This compares with a local gas energy scale without assuming a fixed
heat capacity or interpreting the ratio as a temperature change.
The outer material emits appreciably more optical energy than it
absorbs. Its own energy reservoir changes little through this channel
over this interval. Longer exposures, chemical rates and ionizing
feedback require independent checks.

The Python verifier checks checkpoint hashes, field values, both
face powers, shell volumes, the compensated exchange and coverage
at all 36 maxima and all 59 nominal endpoints. The original output
must reproduce the hashes in curves.csv including the capped endpoint.
Use an empty destination for each evaluation.

```sh
julia --project="$QT" --startup-file=no --compiled-modules=existing \
  "$d/exchange.jl" "$LIT" "$B" "$OUT/exchange" "$OUT/reference"
PYTHONPATH=scripts python3 -B "$d/exchange.py" "$B" "$OUT/reference" \
  "$OUT/exchange" "$OUT/exchange/integral.csv"
```

[Optical flux transition sensitivity](tie/README.md) tests how the choice of closure affects both peaks and local gas evolution.

[Later dissociation and optical pulse](late/README.md) separates chemistry, advection and radiation limits in Run 110.

## Conservative radial transport with recorded sources

[The offline calculation](retarded.py) tests the outward radial limit
on a stationary grid. A photon retains the coordinate y = t − r/c.
For a shell with light-time boundaries a and b, stored energy at time t
comes from y in [t−b,t−a]. The energy crossing b during [u,t] comes
from y in [u−b,t−b] emitted at or inside b. Both integrals are computed
directly. No transmitted power is inferred by subtracting storage.
Records expire once even the last light from the inlet has passed the
outer face. Storage scales with shell count times the number of accepted
steps within one transit. Very short steps can make that count large.

Initial energy is taken from each saved shell and spread uniformly in
radial length, as for constant outward power. Boundary power and net
shell powers are linear in time between recorded endpoints. Within a
shell use constant net input per unit volume. At each emitting radius
integrate over the emission times that reach the required y interval.
The time integral is piecewise quadratic in radius. Splitting at clipping
points leaves polynomials of degree at most four including the spherical
volume factor, integrated exactly in real arithmetic by three-point
Gauss quadrature. No angular or gas evolution is solved here.

[Run 110 steps 3629–3687](retarded_pulse.csv) use the verified
[endpoint exchange data](exchange/interval.csv). Prescribe continuum
plus lines minus the transport term defined above. This signed source
is frozen from the original solution. It cannot respond to the new
radiation field. At most 24 time intervals were retained. Of 1.60824e38
erg of net prescribed input, 1.32117e38 erg crossed the outlet by the
end, measured by subtracting the source-free solution. Boundary input
was 6.11995e40 erg. A comparison of interval means against the independent
translated inlet is available only for the 35 intervals starting after
one crossing. The largest source-free difference was below 5e-14 solar
luminosities. Column max_shell_residual is the largest absolute local
energy mismatch divided by that shell's initial radiation energy. It
stayed below 1.4e-15 over all 406 shell intervals. The whole-segment
balance uses total initial energy. This verifies integration of the
prescribed powers only. Absorption of an evolving beam, inward intensity,
angular closure, moving matter and coupled stage consistency remain open.

    p=docs/verification/graded-transfer/options/cloud209/branch/front/streaming/pulse
    PYTHONPATH=scripts:"$p" python3 -B "$p/retarded_pulse.py" "$B" > "$p/retarded_pulse.csv"
    PYTHONPATH=scripts:"$p" python3 -B -m unittest discover -s "$p" -p 'test_*.py'

## Optical absorption and photon residence time

[Absorption by shell](absorption_check.csv) tests the same steps 3629–3687
using the energy absorption opacity kap_E. Extinction includes scattering
and would overstate heating. The script checks the archived instantaneous
power against c ρ κ_E times stored group energy at each of 413 samples.
Here max_tau_abs is the maximum sampled c ρ κ_E multiplied by the shell
light travel time. All seven values are below 9e-8.

| Calculation | Absorbed energy across shells 163–169 (erg) |
|---|---:|
| Archived endpoint trapezoids | 1.94125e34 |
| Source-free replay, outer area | 1.93541e34 |
| Source-free replay, mean area | 2.41096e34 |
| Direct attenuated beam | 2.41738e34 |
| Implicit beam, half steps | 2.41736e34 |
| Implicit with recorded emission and transport | 2.41992e34 |

The two source-free rows measure absorption on the computed field
without removing the absorbed energy. Only the area changes between
them. For inner and outer radii a and b, replacing outer area by
volume divided by width lengthens the steady radial residence time
by area_factor = 3 / (1 + a/b + (a/b)²). This increases integrated
absorption by 24.57% on these time-dependent inputs. The mean-area
result differs from the direct beam by −0.266% in total and by up to
1.37% in individual shells. Good integrated deposition can coexist
with a smeared pulse.

[Direct tracing](beam_absorption.py) integrates a radial ray's absorption
rate over the part of its path in each shell. Rate and boundary luminosity
are piecewise linear in time. The incident and initially stored light
have the same distribution as the history calculation. Each ray deposits
a fraction −expm1(−τ) of incoming energy before proceeding. Integration
over launch times splits wherever a face coincides with a clock sample.
quadrature_change compares one and two three-point Gauss panels per
smooth piece. beam_balance gives the larger absolute total mismatch
divided by initial plus incident energy. A steady slab test also checks
the exponential attenuation independently at optical depths up to three.

The [implicit check](absorption_check.py) instead uses a uniform
volumetric sink per shell. Solve from inside out. With endpoint sink
omitted in that shell, let U_free be its predicted energy and R the
stored response to one unit of endpoint source power ramped from zero.
The self-consistent endpoint is U_free / (1 + R c ρ κ_E). The stored
net powers include the sink. Half-step comparisons interpolate the
same coefficients and driving powers. max_balance reports the largest
absolute local energy mismatch across four trials normalized to that
shell's initial energy. Halving the step gives a maximum shell error
of 0.0088% against direct beam deposition without emission.

With recorded emission, grouped lines and transport, the integrated
absorption is 24.66% above the archived value. Evaluating the sink on
the previously prescribed net-source field (passive_erg) changes this
updated absorption by less than 7e-8 fractionally per shell. The increase
in absorbed energy is only 0.0030% of the recorded 1.61121e38 erg
continuum emission. These thin-shell tests constrain radial transport
and absorption with frozen gas. They cannot establish a coupled gas
temperature response or justify applying a radial closure in opaque
or nearly isotropic matter.

    PYTHONPATH=scripts:"$p" python3 -B "$p/absorption_check.py" "$B" > "$p/absorption_check.csv"
    PYTHONPATH=scripts:"$p" python3 -B -m unittest discover -s "$p" -p 'test_*.py'

## Experimental reconstruction of outward optical flux

[The patch](optical_geometry.patch) applies to an isolated copy of
8792e3ffbda5e6fee802ea669cdfc374eef1cb47. It modifies both interior VEF
assembly paths for the 0.7551–11.2 eV optical group on a sphere. The
group and exact edges identify the benchmark band. This scope excludes
IR history, LW response and ionizing groups. Inward rays, planar
geometry, M1, the surface boundary and production code remain unchanged.

Take q = inner radius / outer radius of the upwind shell. A steady
radial beam has a volume-mean energy density 3/(1+q+q²) times its
outer face energy density. A uniform isotropic component has equal
face and volume-mean density. For this mixture the angular moment
ratio h = H/J at the face equals the beam fraction of total face
energy. Therefore the outward constraint uses

    F/c = h E_shell / (1 + h (1−q)(2+q)/(1+q+q²)).

There is no division by h or subtraction of a background. The correction
vanishes continuously with h. It changes the target of the existing
flux equation. The same unknown flux still enters the two adjacent
radiation-energy rows with opposite signs.

[Finite disk tests](optical_disk.csv) use the analytic solid angle
of a uniform sphere in vacuum. With outer radius one, source radius d
at most q, the face intensity mean is (1−√(1−d²))/2, the flux moment
is d²/4 and the volume mean follows by integrating the mean against
r² dr. At q=0.77 and d/q=0.01, the flux error falls from 27.0% to
0.00076%. At d/q=1 the remaining error is 18.1%. This limits the
interpretation for broad angular distributions and near the shock.
The beam plus bath identity alone cannot justify a global switch.

[Endpoint ratios](optical_ratio.csv) for the seven recorded outer shells
span 0.99735 to 0.99915 in F/(c E_shell). Using those as proxies for
h gives factors 0.78973–0.79003 relative to the old fixed-state flux
target. The radial limit is 0.78959. These are diagnostics on the
archived states. They do not recover implicit stage angular ratios or
predict the change after the radiation field adjusts. An evolving
coupled replay and surface treatment remain to be checked.

The isolated Julia run passed 470 new checks and 45 existing checks.
It injects an interior flux at zero velocity, verifies both adjacent
energy rows and every other shell, and compares serial and chunked
assembly. The test forces two chunks on one Julia thread in a disposable
process. It does not test thread scheduling. Exclude Run 112 steps
148, 149 and 152 from wall timing because that worker yielded its slot.

From the integration checkout, set tmp to a fresh empty directory and
B to Run 110. Include the local Julia subpackages and matching Manifest.

    p=docs/verification/graded-transfer/options/cloud209/branch/front/streaming/pulse
    cp -R Project.toml Manifest.toml src subpackages scripts data test "$tmp/"
    cp "$p"/{test_optical_geometry.jl,optical_geometry.patch} "$tmp/"
    (cd "$tmp" && git apply optical_geometry.patch && \
        JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 \
        julia -O0 --startup-file=no --gcthreads=1 --project=. --compiled-modules=existing \
        -e 'module BathRegression; include("test/test_thin_flux.jl"); end; include("test_optical_geometry.jl")')
    PYTHONPATH=scripts:"$p" python3 -B "$p/optical_ratio.py" "$B" > "$p/optical_ratio.csv"

### Restart response of the optical patch

The archived state at Run 110 step 3629 satisfies the original fully
tied optical face constraints to 3.87e-13 solar luminosities. Applying
the new reconstruction changes the assembled momentum row on 98 of 208
interior faces. [The measured changes](optical_start/changes.csv) agree
with the analytic changes within 4.9e-15 solar luminosities. Both
snapshots used the same solver revision 9d4b9379 with and without the
patch. Their stored state, angular moments, face weights and powers
agree exactly in the fields checked. Both Julia probes independently
checked the complete state against a fresh read of the parent.

The row diagnostic multiplies the momentum residual by c/L_sun. For
weight one it measures saved power minus the power required by the
flux constraint. At fixed energy an increase in this row corresponds
to an equal decrease in required power. The [shell diagnostic](optical_start/forcing.csv)
therefore subtracts the inner decrease from the outer decrease to
obtain the radiation energy rate shift. It covers only the 96 shells
bounded by two fully constrained interior faces. It does not project
fluxes onto a new state or alter the checkpoint.

Shell 145 is at the transition from Δln r of 0.0646 to 0.2584. Its
inner and outer decreases are 1.07944 and 3.89087 solar luminosities.
The difference is 1.07622e34 erg/s compared with stored optical energy
9.26077e36 erg, a response time of about 861 s. Multiplying the initial
rate by the archived next step of 15443.58 s gives 17.95 times the
stored energy. The same signed ratio is −0.00707 for shell 163.
These are instantaneous sensitivities. They cannot predict the
accepted step. A restart changing the flux rule excites its own
transient, so this experiment cannot validate a continuous trajectory.

The first full trial used Julia -O0, one thread and existing modules.
It passed the unchanged-state check and reached the 600 s process
limit without writing an accepted state. This includes compilation.
No rejection or convergence conclusion can be drawn from that timeout.
The stage logger now writes each solve on completion. The first -O1
launch stopped before reading the state because the isolated copy
lacked the molecular manifests. Include both as below. Exclude Run 112
steps 159 and 161 from timing because the worker yielded its CPU slot.

Use two fresh copies of the same integration revision, one with
optical_geometry.patch applied. Keep the project manifest, scripts,
subpackages, data and docs/verification/h2/{tables.toml,cia/tables.toml}.
From the integration root with CONTROL and TRIAL pointing to the two
copies, set B to Run 110 and LIT to the molecular data directory.
OUT must be an existing directory with unused child names.

    p=docs/verification/graded-transfer/options/cloud209/branch/front/streaming/pulse
    driver="$PWD/$p/optical_start.jl"
    export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    (cd "$CONTROL" && julia -O0 --project=. --startup-file=no --gcthreads=1 --compiled-modules=existing "$driver" "$LIT" "$B" "$OUT/control" probe)
    (cd "$TRIAL" && julia -O0 --project=. --startup-file=no --gcthreads=1 --compiled-modules=existing "$driver" "$LIT" "$B" "$OUT/trial" probe)
    PYTHONPATH=scripts:"$p" python3 -B "$p/optical_start.py" "$OUT/control" "$OUT/trial" "$OUT/audit"

Omit probe to attempt one free step in a fresh output directory.
For a matched control use the trial's dt_used in seconds in place
of probe. A cap is an upper bound. Check both actual accepted clocks
and modes before comparing any states.
