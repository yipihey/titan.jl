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
43,100 shell samples. Keep the separate H₂ line transfer out of this
continuum source. At fixed gas state HD cooling is affine in E. Divide
its zero-field emission by c to get j_HD and by its group equilibrium
energy density once more to get χ_HD. Include χ_HD in extinction and
use j_HD − χ_HD B in the excess source. The HD component uses only that
term with the same total extinction and scattering. For comparison,
freezing the original net line rate instead changes the z = 19 excess
at step 255 by −1.22786e−6 B. It produces negative excess at 95 samples,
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
Maximum gap/scale is 2.08e−14 for Run 49 and 6.37e−14 for Run 46.

The spatial and temporal controls split each shell in radius and each
step in time, respectively, in two. Each delta is variant minus baseline
in units of B. Refining both changes shell 2 energy by at most 8.87e−10 B
and 4.46e−11 B respectively. **All variants use the same endpoint gas.**
They ignore velocity terms, hold other rates fixed, and retain the
influence of prior coupled evolution on that gas. They cannot establish
coupled accuracy, identify a unique defective operator or replace a run.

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
relative to initial pulse energy stays below 7.4e−14.

Storage scales quadratically. Two angular fields plus shared geometry
for one group occupy 242,888, 990,904 and 3,973,936 bytes for 100, 200
and 399 shells on this machine by Julia summarysize. These figures exclude
the rest of the solver, temporary arrays and Julia itself. The six replay
variants took 2.08 s for Run 49 and 1.63 s for Run 46 in one process,
excluding Julia startup and reconstruction of the prescribed media.
These measurements do not predict the cost of coupled transport.

## Reproduction

Use the [analysis environment](../README.md) with SOLVER at
`f88990ef899d7d68bc3b3cdea4d613c3a2f61d34`. FIT and CLOUD are the
original Run 49 and 46 directories. TABLES contains the pinned external
tables. Run from the analysis repository. The manifests and summaries
do not include the raw checkpoints.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=docs/verification/red/density/settling/rays
early=docs/verification/h2/exchange/cia/z19
out=$(mktemp -d)
run_julia() {
  julia --startup-file=no --compiled-modules=existing -t1 --project="$SOLVER" "$@"
}
run_julia -O2 test/test_h2_tables.jl "$TABLES"
run_julia -O2 test/test_cloud_time_rays.jl
run_julia -O2 test/test_cloud_ir_history.jl
run_julia -O2 scripts/cloud_ray_pulse.jl | cmp - "$p/pulse.csv"
python3 -B scripts/cloud_prefix.py "$FIT" 88 "$p/fit"
python3 -B scripts/cloud_prefix.py "$CLOUD" 255 "$early"
replay_ir() {
  name=$1
  run=$2
  prefix=$3
  step=$4
  shift 4
  run_julia -O0 scripts/cloud_ir_medium.jl "$TABLES" "$run" \
    "$prefix/prefix.sha256" "$out/medium$step" "$step"
  run_julia -O2 scripts/cloud_ir_history.jl \
    "$out/medium$step/medium.csv" "$out/replay$step"
  cmp "$out/replay$step/base.csv" "$p/$name.csv"
  python3 -B scripts/cloud_ir_audit.py "$out/replay$step" "$prefix" "$@" |
    cmp - "$p/$name-audit.csv"
}
replay_ir red "$FIT" "$p/fit" 88 --red
replay_ir z19 "$CLOUD" "$early" 255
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
  --ir-replay "$CLOUD" "$early/prefix.sha256" "$p/z19-audit.csv"
```

Use **Compare shell 2 IR** or append `?run=run1&view=ir-replay` to the
base URL for this two-run example. The history selector also gives
the excess, HD component and sensitivity to refinement and frozen line
rates. With Playwright and Chrome, check both runs at phone width with
`node test/explorer_ir.cjs "$BASE_URL" run1 run2`.
