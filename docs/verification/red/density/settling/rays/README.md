# Is the central infrared energy trapped?

Run 49 starts at the ABN02 red dotted profile. Run 46 starts at z = 19.
They are distinct experiments. A transient angular calculation through the
saved gas in each case gives much less infrared energy in shell 2 than
the evolution code. The difference can reverse the sign of the inferred
buoyancy at the outer face of that shell. A small acoustic adjustment
of the mapped cloud and a growing error in central radiation pressure
can coexist. The former is no reason to disregard the latter.

| Run and step | Elapsed yr | Evolved / replayed IR energy density | Replay excess / bath | HD component / bath |
|---|---:|---:|---:|---:|
| 49, 76 | 219,138 | 13.8760 | 5.56348e−6 | 5.56264e−6 |
| 49, 88 | 242,163 | 52.7623 | 2.34896e−4 | 2.34778e−4 |
| 46, 255 | 4,133,567 | 25.9075 | 4.92895e−7 | 4.92892e−7 |
| 46, 365 | 4,346,100 | 62.7801 | 1.34232e−4 | 1.34171e−4 |

The [red history](red.csv) and [z = 19 history](z19.csv) give baseline
results. See the [red comparisons](red-audit.csv) and [early-start
comparisons](z19-audit.csv) for sensitivities at each accepted endpoint.
Time is in seconds. The clock includes the low part from the solver
ledger. The bath and excesses have units of erg cm⁻³. Pressures are
radial stress **in excess of the bath stress** in dyn cm⁻². Shell
numbers start at one. Outer power is signed, positive outward in erg/s.

In the [saved force analysis](../README.md), replace just group 1 stress
in each ambient pressure by the bath stress plus replayed excess stress.
Keep the original density, gas, other radiation and Γ₁. At step 76,
the shell 3 minus shell 2 IR stress changes from −3.89545e−9 to about
1e−25 dyn cm⁻². The residual sign at this scale is insignificant.
The dimensionless Δln ρ − Δln P / Γ₁ changes from +4.17314e−4 to
−6.08875e−4. The sign changes this way at all 44 samples from steps
33 through 76. Later drive columns are blank because that independent
force analysis ends at 76. This substitution tests the sensitivity of
a diagnostic. It gives neither a new convection law nor the response of
the fluid to a different radiation field.

## Independent angular evolution

The [stationary diagnostic](../infrared.md) omits time dependence.
Here we retain the previous angular field at every step. Use concentric
annuli on the projected disk with boundaries at the spherical faces.
For projected area A, the mean half path L through each shell is the
volume of the shell within that annulus divided by 2A. Thus 2 Σ AL is
the shell volume. Stable differences of square roots avoid loss of
significance even for the narrow-shell test with fractional width 2⁻³².
The inward and outward halves have separate stored intensities. Each
ray turns within a shell. No flux crosses the origin.

Use 4πI/c units and subtract the same isotropic lab bath B throughout.
The initial excess and incident excess are both zero. For h = c Δt
and piecewise constant extinction χ, backward Euler gives

    a = χ + 1/h
    S = (j + I_old/h)/a
    I_out = I_in exp(−aL) + S [1 − exp(−aL)]
    I_mean = S + (I_in − S) [1 − exp(−aL)]/(aL)

Here j is the excess source per cm. For aL < 0.5 use Titan's existing
Bézier series to evaluate the small weights without cancellation. The
stored mean and escaping power come from the same solution. Radial
stress uses the integral of μ² for each constant half-path mean in the
first three shells. Precompute these geometric weights at extra precision.

Reconstruct the group 1 energy equation coefficients from the original
checkpoints and tables. Verify the initial energy and comoving flux,
the fixed grid and the original atomic plus HD group line source in all
54,100 shell samples. Keep the separate H₂ line transfer out of this
continuum source. At fixed gas state HD cooling is affine in E. Divide
its zero-field emission by c to get j_HD and by its group equilibrium
energy density once more to get χ_HD. Include χ_HD in extinction and
use j_HD − χ_HD B in the excess source. The HD component uses only that
term with the same total extinction and scattering. For comparison,
freezing the original net line rate instead changes the z = 19 excess
at step 255 by −1.22786e−6 B. It produces negative excess at 112 samples,
with positive total energy. Even an angular replay needs the HD response.

Iterate isotropic scattering from zero excess, retaining the old time
level throughout. The largest total scattering depth q along the
discrete chords bounds the iteration norm since attenuation is at most
one. Require q < 1. Stop when q/(1−q) times the maximum update is at
most one floating-point spacing at the magnitude of the first update.
This bounds iteration truncation in exact arithmetic. Here q stays below
7.15e−6 and the baseline takes at most three sweeps per step. The
energy balance cancels scattering. The column gap sums absolute shell
residuals of storage plus net escape minus net emission in erg. Scale
sums absolute storage, excess source and absorption contributions.
Maximum gap/scale is 1.80e−14 for Run 49 and 6.63e−15 for Run 46.

The spatial and temporal controls split each shell in radius and each
step in time, respectively, in two. Each delta is variant minus baseline
in units of B. Refining both changes shell 2 energy by at most 8.87e−10 B
and 5.39e−7 B respectively. Through step 255 the latter was 4.46e−11 B. **All variants use the same endpoint gas.**
They ignore velocity terms, hold other rates fixed, and retain the
influence of prior coupled evolution on that gas. They cannot establish
coupled accuracy, identify a unique defective operator or replace a run.

## Resolving a small net flux and a short step

At a face, outgoing and incoming intensities can agree to nearly all
stored digits. Start with D = 0 at the tangent, where D is outgoing
minus incoming intensity. For an incident beam I at the outer face
of a segment and t = exp(−aL), two formal solutions give

    D_outer = t D_inner + (1−t) [(S_out−I) + t (S_in−I)].

The two sources can differ through angular history. Evaluate 1−t with
the same stable weights as emission. The [red](red-power.csv) and
[z = 19](z19-power.csv) first-face powers compare this recurrence to
direct subtraction and a separate 256-bit inward and outward sweep.
All use the same discrete path lengths and final scattering source.
The reference includes the stored angular rounding remainders.
The maximum relative differences from the reference are

| Run | Direct subtraction | Paired recurrence |
|---|---:|---:|
| 49 | 4.06e−8 | 9.33e−15 |
| 46 | 3.31e−7 | 2.19e−11 |

The power files use erg/s for reference, direct, paired, central
storage, source and sink. The last three quantities refer to excess
over the incident bath. The numerical error above cannot explain a
factor of 63 in energy.

Let w = (1−t)/(aL) and v = 1−w. The path mean is w I + v S.
When the old intensity has the larger weight v/(ha) > 1/2, compute
the increment as w (I−I_old) + v (j−χ I_old)/a. Otherwise form the
mean directly, which avoids subtracting away a departing pulse.
Carry the rounding remainder of the addition per half path with the
old-state weight. Sum changes of the stored angular values including
the remainders before averaging over each shell. The tests accumulate
64 increments each one sixteenth of a spacing at unity.

Run 46 steps 352–354 have identical rounded times. The high and low
clock components distinguish them. Check each pair using the solver's
own compensated addition and target rule. The final step lasts
0.00036290 s at an elapsed time of 4.3461 Myr. The column rounded_gap
in the power files recomputes the sum of absolute shell residuals in
erg from differences of the rounded shell means, with identical
angular fields, sources and face powers. Dividing by the corresponding
baseline scale gives a maximum 7.88e−4 in Run 46. Using the stored
angular changes gives 6.63e−15. Run 49 reaches about 1.80e−14 either
way. This tests the replay accounting. It does not repair the original
coupled calculation.

## What cools a convective parcel?

The [thin heat exchange check](heat.md) separates transport extinction
from the local temperature response of the gas radiation terms. At
step 88 in shell 2 of the red start, the fixed gas pressure response
is 2.33% of the thin eddy estimate. In the z = 19 start the ratio
can exceed unity or even change sign. A pure scattering test isolates
one inconsistency shared with v1.

## Final numerical stop in Run 46

The [status](cloud/status.toml) and [last checkpoint digest](cloud/latest.toml)
record failure after step 365. The next proposed retry, 9.07254e−5 s,
was below the configured minimum of 1e−4 s. The failed branch in
Trbdf2 halves the duration before reporting it. It therefore reports
a proposal, not an accepted increment. The [accepted steps](cloud/solver.csv)
include 11 advances with repeated rounded times. This failure differs
from a clock that cannot advance. The [exact replay from checkpoint 364](cloud/retry.md) shows that
the final attempted endpoint encountered a nonpositive angular
source denominator in the cold second shell. The physical state
rolled back to step 365.

Following the [central heating analysis](../../../../h2/exchange/cia/centre/README.md),
the [final endpoint rates](cloud/centre.csv) cover steps 334–365.
Shell temperatures at the end are 12,370.61, 20.39 and 2,348.89 K.
Convective transport heats the first shell at 1.455e12 erg g⁻¹ s⁻¹
and cools the second at 8.620e11 erg g⁻¹ s⁻¹. Explicit H₂ cooling
in the first shell is 0.974 erg g⁻¹ s⁻¹. This trajectory is unreliable
for stellar inference.

[Signed continuum absorption](cloud/gain.csv) occurs in shell 2 from
step 358 through 365. At the last step the net continuum absorption
coefficient is −7.831e−21 cm⁻¹ and scattering is +9.113e−21 cm⁻¹.
The first replay implementation rejected a negative absorption at
358. The scattering contraction proof requires nonnegative **total**
extinction and nonnegative scattering. Keep net absorption signed
in both the transport and energy equations. A three-shell regression
compares with a direct linear scattering solve, including a zero
extinction case. Negative total extinction remains outside this
method's tested regime. These are continuum group coefficients,
distinct from the H₂ line solver's monochromatic inputs.

The [coupled red control](momentum.md) tests the existing momentum row
with the same initial state, boundary and gas physics as Run 49.

## Transparent pulse check

Use the [characteristic solution](../pulse.md) at radial midpoints
as the reference for the numerical shell averages. For an isotropic
pulse, upstream squared distance is uniform between (r−ct)² and
(r+ct)². Integrate the initial polynomial over the portion inside R/2.
The [pulse table](pulse.csv) includes two time resolutions at each n.
At ct/R = 0.5 and 4n steps per crossing, the volume integral of absolute
profile error divided by initial excess energy decreases as follows.

| Shells | 16 | 32 | 64 | 128 | 256 |
|---|---:|---:|---:|---:|---:|
| Relative L1 error | 0.292 | 0.202 | 0.125 | 0.0738 | 0.0417 |

There is still numerical spreading. On the finest grid at half a
crossing the first shell retains 0.01047 of the bath versus 1.01e−5
at its midpoint analytically. At a full crossing the excess is 6.07e−26.
All sampled excesses are nonnegative. Absolute integrated imbalance
relative to initial pulse energy stays below 1.77e−14.

Storage scales quadratically. Two angular fields plus shared geometry
for one group occupy 406,376, 1,637,592 and 6,534,208 bytes for 100, 200
and 399 shells on this machine by Julia summarysize. These figures exclude
the rest of the solver, temporary arrays and Julia itself. The six replay
variants took 3.36 s for Run 49 and 3.18 s for Run 46,
excluding Julia startup and reconstruction of the prescribed media.
These measurements do not predict the cost of coupled transport.

## Reproduction

Use the [analysis environment](../README.md) with SOLVER at
`f88990ef899d7d68bc3b3cdea4d613c3a2f61d34`. Use CLOUD_SOLVER at
`1fbb2d22d4c6475b43a7cd241910acda84b4363d` for extracting the z = 19
medium. FIT and CLOUD are the
original Run 49 and 46 directories. TABLES contains the pinned external
tables. Run from the analysis repository. The manifests and summaries
do not include the raw checkpoints.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=docs/verification/red/density/settling/rays
out=$(mktemp -d)
run_julia() {
  julia --startup-file=no --compiled-modules=existing -t1 --project="$SOLVER" "$@"
}
run_julia -O2 test/test_h2_tables.jl "$TABLES"
run_julia -O2 test/test_cloud_time_rays.jl
run_julia -O2 test/test_cloud_ir_history.jl
run_julia -O2 scripts/cloud_ray_pulse.jl | cmp - "$p/pulse.csv"
python3 -B scripts/cloud_prefix.py "$FIT" 88 "$p/fit"
python3 -B scripts/cloud_prefix.py "$CLOUD" 365 "$out/cloud" --extend
cmp "$out/cloud/prefix.sha256" "$p/cloud/prefix.sha256"
cmp "$out/cloud/solver.csv" "$p/cloud/solver.csv"
replay_ir() {
  name=$1
  run=$2
  prefix=$3
  step=$4
  model=$5
  shift 5
  julia --startup-file=no --compiled-modules=existing -t1 --project="$model" -O0 \
    scripts/cloud_ir_medium.jl "$TABLES" "$run" \
    "$prefix/prefix.sha256" "$out/medium$step" "$step"
  run_julia -O2 scripts/cloud_ir_history.jl \
    "$out/medium$step/medium.csv" "$out/replay$step"
  run_julia -O2 scripts/cloud_ray_balance.jl "$out/medium$step/medium.csv" | cmp - "$p/$name-power.csv"
  cmp "$out/replay$step/base.csv" "$p/$name.csv"
  python3 -B scripts/cloud_ir_audit.py "$out/replay$step" "$prefix" "$@" |
    cmp - "$p/$name-audit.csv"
}
replay_ir red "$FIT" "$p/fit" 88 "$SOLVER" --red
replay_ir z19 "$CLOUD" "$p/cloud" 365 "$CLOUD_SOLVER"
awk -F, 'NR==1 || $1>333' "$out/medium365/energy.csv" | cmp - "$p/cloud/centre.csv"
awk -F, 'NR==1 || $8<0' "$out/medium365/medium.csv" | cmp - "$p/cloud/gain.csv"
python3 -B -m unittest discover -s test -p 'test_cloud_ir_audit.py'
```

## Explorer

Attach a verified comparison explicitly. The server checks the run
inputs and checkpoint hashes before serving the replay. It checks the
clock including its low component and the accepted timestep for every
joined sample. Solver frames remain unchanged on disk. A later live
frame has no replay value. The exported history includes the comparison
CSV digest only for the covered interval.

```sh
bin/titan explore "$FIT" "$CLOUD" \
  --ir-replay "$FIT" "$p/fit/prefix.sha256" "$p/red-audit.csv" \
  --ir-replay "$CLOUD" "$p/cloud/prefix.sha256" "$p/z19-audit.csv"
```

Use **Compare shell 2 IR** or append `?run=run1&view=ir-replay` to the
base URL for this two-run example. The history selector also gives
the solver and replay excesses, their signed gap, the HD contribution
and sensitivity to refinement and frozen line rates. Each signed curve
uses the incident bath as its denominator. Subtract the bath from the
solver energy before dividing to preserve small excesses. A negative
gap means the solver holds less radiation than the replay. The older
audit files without the two additional columns still work. They omit
these tracks. With Playwright and Chrome, check both runs at phone width with
`node test/explorer_ir.cjs "$BASE_URL" run1 run2`.
