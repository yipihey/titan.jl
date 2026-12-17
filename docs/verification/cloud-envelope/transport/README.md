# Separating IR flux error from timestep selection

The [short-step study](reconstruct/README.md) repeats the steady and
time-dependent checks at 2,000 K and in the hot core. It also measures
the effect of ray reconstruction on a coupled controller retry.

The [path refinement tests](paths/README.md) compare terminal and
time-averaged fluxes and measure the cost of retaining ray histories.

[Coupled work](coupled/work.csv) · [State comparisons](coupled/profiles.csv) · [Angular consistency](coupled/angles.csv) · [Independent ray solutions](fixed/reference.csv) · [Time refinement](fixed/refinement.csv) · [Replay archive](rays270.tar.xz)

The [previous comparison](../README.md) found a final IR flux difference
of 6.90% of the peak when both the gas arithmetic and the accepted
timesteps changed. Here all coupled tests start at Run 93 step 244
and reach the exact two-word time of step 270, 1,984.1903892187431 s
later. Face 0 is the origin. Subtract one from the one-based flux
index in profiles.csv to recover the physical face. Fluxes are in
erg cm⁻² s⁻¹.

## Separating the changes

The **direct** schedule has seven accepted steps and **matched**
has five. The first two durations are identical. The reference solver
at `5e6046298d7b60e85b9d2466c9f4f2c6ae90726e` rejected an
831.94 s attempt on the way to the five accepted times. The
**anchored** replay uses the same five accepted durations with
the factored isotope and fixed energy reference experiments. The
maximum IR flux difference over all five comparisons is
5.25 × 10⁻⁶, about 8 × 10⁻¹⁵ of the final peak. Changing the
schedule alone with the reference solver changes the final flux by
3.994 × 10⁷ at face 31. The difference in the adaptive experiment
comes predominantly from the accepted durations. The solver
arithmetic can still change which durations succeed.

## Independent fixed-material test

Start at the common step 246 checkpoint. Hold extinction and the
full signed emission term including scattering and work fixed for
854.3988588263632 s. Retain the incident CMB and the same annular
averaging of path lengths. No moment matching or material updates
enter this test. In particular a formal angular flux deep in the
opaque gas is not the solver's diffusive flux. At face 31, radius
3.747 × 10¹² cm, the solver gives the angular constraint weight
0.638. At face 30 the weight is zero.

The checkpoint stores two directional means per annulus and shell.
Compare two initial representations consistent with those means.

* **constant** assigns the stored mean everywhere in the segment.
* **shape** recovers the incident value that produces the stored
  mean under stationary emission and extinction over that segment.
  If this would require a negative total incident intensity, use zero
  and reduce the old emission just enough to reproduce the mean.
  This only defines the profile inside the old segment. Physical
  emission during the step stays unchanged.

For each representation, follow the ray back from each face a distance
c Δt or to the boundary, whichever comes first. Include the turn at
the point of closest approach. In the excess over the bath, a length
ℓ contributes `q (1 − exp(−χℓ)) / χ` plus the incoming value
times `exp(−χℓ)`. Use `q ℓ` in vacuum. This calculation uses the
initial profile once at the foot of the characteristic and never
projects a stage back onto the mesh. It recomputes lengths from
sphere and cylinder intersection volumes independently of the solver.
The 64- and 80-digit evaluations give the same binary64 results.
The independent stationary solution agrees with the Julia steady
sweep within 3.1 × 10⁻¹⁶ relative over 101 faces. Tests include
absorption, uniform emission in a sphere, turning rays and a
transparent ramp.

Repeat the two recorded schedules, subdividing every duration equally.
The following maxima run over all faces. Errors compare each method
to its own independent initial profile on the same angular grid.

| Subdivisions | Constant schedule difference | Shape schedule difference | Constant direct error | Shape direct error |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 45,369,108 | 213,276 | 49,325,507 | 232,177 |
| 2 | 42,114,412 | 59,892 | 72,126,802 | 177,249 |
| 8 | 24,556,642 | 9,252 | 98,343,636 | 211,372 |
| 32 | 7,117,773 | 1,968 | 105,918,154 | 219,488 |

More frequent projection of nonuniform rays onto constant means
can accumulate spatial error even as two schedules approach each
other. Shape improves this test considerably. Its error at face 39
also persists under refinement. Agreement between two schedules
alone would miss that problem. The third schedule **both** checks
the effect of taking the 831.94 s interval in one piece. The
**split** columns compare it with **matched**. Columns ending in
`_31` give signed differences there.

## Reintroducing the coupled physics

Use the same [one-segment reconstruction](../../pressure-precision/growth/acceleration/dissociation/newton/spacing/infrared/coupled/README.md)
as in the earlier step 195 test, with the integrated gas correction.
Repeat each accepted schedule with both representations of the old
intensity. The modified sweep runs in a separate process. Moment
matching, the pressure and work terms, H₂ line transfer, chemistry,
all six continuum groups and the original convergence tests remain
active. Both modified runs take every requested step without retries.

| Maximum endpoint difference over the grid | Constant | Shape |
| --- | ---: | ---: |
| IR flux | 39,940,051 | 353,200 |
| Relative to the corresponding seven-step peak | 6.449% | 0.0563% |
| IR energy density (erg cm⁻³) | 1.1732e-3 | 2.2705e-5 |
| Temperature (K) | 0.001187 | 0.001187 |
| H₂ fraction | 5.114e-8 | 5.114e-8 |
| LW energy density (erg cm⁻³) | 1.407e-4 | 1.407e-4 |

The worst IR flux difference moves from physical face 31 to 32.
The maximum absolute difference falls by a factor of 113. At each
accepted time all saved directional means including the bath remain
nonnegative. The largest relative difference between scalar IR
energy and the angular integral across all five cases is 5.09 × 10⁻¹⁰
rounded up. These endpoint checks cannot establish positivity at
every intermediate iterate.

| Replay | GMRES | H₂ transfers | Solver seconds after first call | Absolute imbalance (erg) | Radiation residual (erg) |
| --- | ---: | ---: | ---: | ---: | ---: |
| direct | 252 | 36 | 124.7 | 2.565e35 | 4.252e37 |
| shape-direct | 246 | 36 | 122.4 | 2.963e35 | 3.785e37 |
| matched | 324 | 26 | 120.0 | 1.819e35 | 1.790e37 |
| shape-matched | 196 | 26 | 84.6 | 1.611e35 | 1.814e37 |
| anchored | 209 | 26 | 92.3 | 4.474e34 | 1.760e37 |

Only **matched** paid for an 831.94 s attempt. The other five-step
runs targeted its accepted half steps directly. Their smaller GMRES
counts do not demonstrate that the original proposal would succeed.
The seven-step comparison has no discarded work. The 2.4 s timing
difference there is small for one measurement. Peak process RSS
for shape-direct was 3.27 GB including compilation. Solver timings
exclude the observers and file writes. The imbalance sums absolute
step errors using the original gas energy reference throughout.
The radiation residual sums absolute stage contributions across
all groups and shells before cancellation.

The modified sweep increases the seven-step imbalance by 15.5%.
It also costs more on first use. The improvement in flux consistency
warrants broader tests of spatial resolution, shorter steps, moving
fronts and restart before adopting a production change. The independent
fixed-material calculation omits moment matching and feedback and
cannot validate those effects. Neither test resolves the hot
shielding issue identified in the parent study.

## Reproduction

Start from the [parent setup](../README.md) with its restored
`$work/to270` and `$work/match270` archives, `LIT`, precompiled
solver project `Y` and one Julia and BLAS thread. All scripts run
in the verification checkout. The archive contains observed results
only. The process-local methods are absent from checkpoint metadata.
These files must stay separate from continuous runs.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
d=docs/verification/cloud-envelope/transport
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/rays270.tar.xz" -C "$work"
python3 -B -m unittest test_ir_schedule test_envelope_energy test_native_surface_window test_cloud_exchange test_hot_retries test_thermal_retry
python3 -B test/check_ir_schedule.py "$work" "$work/rays270/frozen" "$work/ray-fixed"
diff -r "$d/fixed" "$work/ray-fixed"
python3 -B test/check_ir_schedule_replay.py "$work" "$work/rays270" "$work/ray-coupled"
diff -r "$d/coupled" "$work/ray-coupled"
```

To repeat all three coupled integrations and prescribed sweeps use
a new output directory and a fresh process for each case. Repeat
the checks above using `$fresh` as the archive directory in place
of `$work/rays270`. Timings and memory can change.

```bash
fresh="$work/fresh-rays"
mkdir "$fresh"
jl=(julia --startup-file=no -t1 --compiled-modules=strict --project="$Y")
"${jl[@]}" -O1 test/ir_schedule.jl "$LIT" "$work" "$fresh/frozen"
"${jl[@]}" -e '
    include("test/factored_isotope.jl")
    @assert Base.isprecompiled(Base.PkgId(Titan))
    lit,root,out,replay=ARGS
    define_reference(;install=true)
    install_factored()
    Base.invokelatest(refine_window,lit,root,out,244,249,45,[1];control=false,replay,
                      radiation_budget=true,observe_step=record_gas)
' "$LIT" "$work/to270/window" "$fresh/anchored" "$work/match270"
for schedule in direct matched; do
    "${jl[@]}" test/ir_schedule_replay.jl "$LIT" "$work" "$fresh/shape-$schedule" "$schedule"
done
```
