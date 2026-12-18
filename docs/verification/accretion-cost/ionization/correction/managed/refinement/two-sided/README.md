# Does the IR flux converge, and does a change arrive on time?

**Two-sided matching greatly reduces the sensitivity of the mean flux
to timestep on this interval. Light can still arrive too early.**
Keep both results separate from the continuous calculation. The
first test advances the full experimental cloud. The second propagates
a prescribed change through frozen gas from that replay.

[Data and checkpoints](stages.tar.xz) · [SHA-256](inputs.sha256) ·
[Steps](joint/steps.csv) · [Time refinement](joint/peak.csv) ·
[Between methods](differences.csv) · [Field changes](fields.csv) ·
[Ray checks](transport.csv) · [Light travel](arrival.csv) ·
[Characteristic histories](characteristic.csv) ·
[Timing on a bright background](illuminated/README.md)

## Coupled test

Start from trial step 1458 on the [Run 100 branch](../../README.md).
Compare the [original solver](../README.md) with the
[two-sided matching rule](../../../../../../continuum-work/face/interface/README.md)
and its [joint IR and LW preconditioner](../../../../../../continuum-work/face/interface/paths/factor/README.md).
Only the offline replay installs those methods. It uses the same
configuration, chemistry, transfer inputs, tolerances and initial
angular history as the control. Each schedule spans 13,076.7582 s
and lands on the same two-word clock. Both two-step endpoints
reproduce after a fresh workspace restart from halfway.

Each entry below is the largest absolute change over all faces on
halving the timestep, in erg cm⁻² s⁻¹. The interval mean integrates
the comoving flux using the two TR-BDF2 weights. It excludes advection
and pressure work.

| Quantity | 1 to 2 steps | 2 to 4 steps |
| --- | ---: | ---: |
| Control mean | 16,836.7 | 30,838.8 |
| Two-sided mean | 268.8 | 67.7 |
| Control endpoint | 16,724.7 | 30,598.5 |
| Two-sided endpoint | 14,289.3 | 1,500.8 |

At face 33 the [new mean](joint/flux.csv) changes by −61.75 and
−2.56. Both new mean maxima occur at face 25. At four steps the two
methods still differ by +839,840 at face 33, 0.135% of the trial
peak. The maximum endpoint temperature difference is 0.000295 K and
the maximum H₂ fraction difference is 1.66 × 10⁻⁷, both in shell 32.
The inherited angular history and fixed gas grid limit what the
test establishes about accuracy.

[Work and energy](joint/work.csv) show no rejected steps. On four
steps both paths took 32 Newton iterations and 21 H₂ transfers.
GMRES work rose from 156 to 165 iterations and elapsed time from
97.7 to 99.1 s. The [first step](joint/timing.csv) included 402 s
of compilation and the peak process RSS was 6.75 GB. These are
single-thread samples on a shared laptop. The trial used 32 IR
columns from faces 2–33 plus 101 LW columns in all 34 recorded
factor builds, including the restart. Exclude Run 101 step 516
and steps affected by analysis on both live runs from timing tests.

At four steps the sum of absolute global energy imbalances fell
from 1.330 × 10³⁵ to 1.215 × 10³⁵ erg, but the sum of absolute
continuum residuals rose from 1.023 × 10³⁸ to 1.108 × 10³⁸ erg.
These different sums include different cancellations. See the
[local response](joint/limits.csv), [weak groups](joint/positivity.csv)
and [coupled changes](joint/coupled.csv) under the parent definitions.
The trial has no demonstrated global energy advantage.

## Check every ray

For every stage, recover the coefficients and reproduce all stored
angular values in Julia. Reintegrate the incident beams directly
with the interface jumps added at entry. Independently, Python
uses total intensity, the saved mean in each direction, a separately
integrated source and the annular geometry. It reconstructs the TR
mean by averaging the initial and intermediate fields and forms the
BDF history by extrapolation. Each signed intensity jump contributes
πr² times the jump to the predicted power divided by c. No jump is
allowed at a fully angular face. Incident, emergent and stored total
intensities all stayed positive.

* Across 14 stages, maximum directional mean error was 9.76 × 10⁻¹⁶
  relative to the larger of the mean and the bath. Errors in net
  power relative to the sum of both hemispheres were at most
  1.07 × 10⁻¹⁵ against the corrected ray solution and 5.29 × 10⁻¹⁵
  against the lab power used by the gas and radiation equations.
* The formal energy check sums net surface loss, storage change
  and extinction minus emission over each shell. Its largest error
  divided by the sum of absolute terms was 1.55 × 10⁻¹⁶.
  The maximum relative difference between stored angular and scalar
  energy was 3.61 × 10⁻¹². Neither test establishes physical arrival
  times or gas convergence.

## Time of flight

Use the first TR extinction from the four-step schedule for 3,269.19 s.
A unit outward excess switches on at face 33 at time zero. Incoming
illumination and local emission remain fixed. The unit background is in
equilibrium. This experiment measures only the transmitted perturbation.
It does not claim that the cloud underwent this switch.

Compare energies crossing spheres as fractions of total injected energy.
For a ray of path length s and optical depth τ, the exact fraction is
exp(−τ) max(0, 1 − s/(c Δt)). Weight by projected annular area divided
by the projected area of the source. The earliest physical arrival at
face 45 takes 3,432.15 s. All signals there before the test ends are
premature. No tolerance is used to locate the front.

| Time steps | Pieces per illuminated segment | Premature fraction at face 45 |
| ---: | ---: | ---: |
| 1 | 1 | 0.06524 |
| 4 | 1 | 0.04111 |
| 64 | 1 | 0.07891 |
| 64 | 4 | 0.02651 |
| 64 | 16 | 0.002891 |
| 64 | 64 | 0.000300 |

For an independent separation of time and path errors, divide the
signal by its material transmission. Set x = s/(c C₂ δt), with δt
one substep and C₂ the implicit TR-BDF2 coefficient. The response
is exp(−x) times a polynomial in xʲ/j!. Integrating an implicit stage
prepends the unit boundary value to the coefficient array. Apply
the TR extrapolation, BDF combination and time quadrature to these
arrays. The checker also tests the inventory identity coefficient
by coefficient. It uses 96 decimal digits to resolve cancellations
up to 64 steps.

On the single step the continuous-path time discretization alone
gives 0.06399 at face 45. At 64 steps it gives 0.000221, leaving
0.07869 from path representation with one piece. Refining just
the timestep cannot resolve the light front here. On the native
mesh the continuous characteristic reference differs by at most
0.000409 in mean power from a reference subdividing each impact
annulus 64 ways. The 16 to 64 subdivision difference is 0.000043
or less. Neither changes the earliest radial arrival.

## A bounded-history test

The existing offline characteristic integrator carries linear pieces
along the paths. A perfectly dark perturbation stays dark up to its
arrival. A capacity of two can represent one dark and one illuminated
region. It cannot in general represent multiple separated pulses.

At 64 steps the unreduced history peaked at 143,520 pieces over
2,208 illuminated segments. With the cap, peak retained pieces fell
to 4,388. The maximum absolute mean error over all receiving faces
rose from 1.66 × 10⁻⁶ to 1.53 × 10⁻⁵ of input power. The maximum
endpoint error was 0.000701 of input power. All 14 characteristic
schedules had zero premature signal and the single-step mean and
endpoint errors were at most 1.12 × 10⁻¹⁶ on the native geometry.
Inventory plus absorption plus transmitted energy agreed with the
input within 4 × 10⁻¹⁵ for all methods. Counts refer to retained
pieces, excluding scratch space and array capacity.

The next test needs a time-dependent, emitting and scattering cloud.
An initially illuminated background can hide a front from a rule
that recognizes zero contrast. The archive supports testing the
recorded source and opacity changes separately before any new
coupled treatment is considered.

## Reproduction

Use Python 3.12, h5dump and h5diff. From the verification checkout,
rebuild the reports. The generated light/profiles.csv contains
every receiving face and the separate temporal and spatial errors.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction/managed/refinement/two-sided
w=$(mktemp -d)
for p in "$d" "$d/.." "$d/../.."; do (cd "$p" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$d/../../measurements.tar.xz" -C "$w"
tar -xJf "$d/../replays.tar.xz" -C "$w"
tar -xJf "$d/stages.tar.xz" -C "$w"
python3 -B test/test_matched_stages.py
python3 -B test/check_matched_stages.py "$w/compare/trial" "$w/resolve" "$w/joint" "$w/rays" "$w/check" 1459
python3 -B test/check_exterior_step.py "$w/rays" "$w/step.csv" "$w/front.csv" "$w/light"
for f in "$w/check/control/"*.csv; do cmp "$f" "$d/../${f##*/}"; done
diff -r "$w/check/joint" "$d/joint"
for f in differences fields transport; do cmp "$w/check/$f.csv" "$d/$f.csv"; done
for f in arrival characteristic; do cmp "$w/light/$f.csv" "$d/$f.csv"; done
```

To regenerate the raw trials, use Julia 1.12.6, the recorded manifest,
a clean solver checkout B at `b5830409d6b7bbd651134ec692a7624db3da94f2`
and the verified v1 molecular inputs in LIT. These checkpoints include
the trial angular treatment. Never resume them as the reference run.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
j=(julia --project="$B" --startup-file=no --compiled-modules=existing -t1)
r="$w/repeat"
mkdir "$r"
"${j[@]}" test/precision_defect.jl --save-tr --exchange --native --interface-factor \
    --single "$LIT" "$w/compare/trial" "$r/joint" 1459 1 2 4
"${j[@]}" -O1 test/ir_matched_stages.jl "$LIT" "$w/compare/trial" "$r/joint" "$r/rays" 1459
"${j[@]}" -O1 test/test_exterior_step.jl
"${j[@]}" -O1 test/ir_exterior_step.jl "$r/rays" "$r/step.csv"
"${j[@]}" -O1 test/ir_exterior_front.jl "$r/rays" "$r/front.csv"
for f in "$r/joint/"*/*.h5; do h5diff -q "$f" "$w/${f#"$r/"}"; done
diff -r "$r/rays" "$w/rays"
cmp "$r/step.csv" "$w/step.csv"
cmp "$r/front.csv" "$w/front.csv"
```
