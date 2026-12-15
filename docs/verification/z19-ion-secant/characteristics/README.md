# Infrared transport along characteristic paths

This experiment replays the first 1,370 years of [Run 63](../README.md)
on the original 100-shell Eulerian grid. It uses the prescribed group
1 extinction and signed emission from the two constant-history
[cloud trajectories](../newton/infrared/faces/matching/through741/proposal/fit/bath/README.md).
The initial excess over the bath and incoming excess are zero. No gas
variables, H₂ line solutions or solver checkpoints are changed. The
radiation response is coupled back to the material in a separate
[streaming cloud trial](coupled/README.md). That trial reproduces
the early arrival test while evolving gas and H₂ together.

The [memory and pressure study](bounded/README.md) extends the
prescribed test through the timestep drop at 741. It measures how
reducing angular storage and refining optically thick segments affect
the flux through shell 28.

## Result

At 0.99085 centre-to-surface light crossings the independent integration
gives 0.35367% of integrated excess emission escaping through the
surface. The original method gives 7.3198% in 23 steps and 11.3685% in
90 steps. The characteristic calculation gives **0.35367% on both
schedules**. See [all 46 comparisons](comparison.csv), in fractions of
the cumulative group source before attenuation. At most 1.45 × 10⁻¹⁶
of that source lies outside the independent extinction bounds. This
precision applies to the prescribed stage quadrature and native
annuli only. Resolving each impact annulus into 16 changes the reference
to about 0.3602%.

In the [transparent test](switch.csv), light from the compact source
reaches the exterior only after the predicted delay. For 92 comparisons
covering two source radii and two time resolutions, the largest absolute
difference from the exact same-chord answer is 3.34 × 10⁻¹⁶ or less.
The continuous sphere gives a different answer due to angular resolution.
At the same crossing the compact source gives 1.02869% in these annuli
and 1.05474% in the continuum.

## Discretization and conservation

Each directed half chord of length L and physical duration h = c Δt
forms a rectangle in position and light travel distance. Follow parallel
characteristics from the bottom (old spatial profile) and left (incoming
time profile) to the right (exit signal) or top (new spatial profile).
The input edge is partitioned at its stored knots and at the ray through
the top right corner. All widths are preserved. The old edge runs from
downstream to upstream, the incident edge from early to late. The two
cuts are at h and h − L respectively. Two-word positions resolve inner
shell crossings even during long steps.

On one strip let u go from 0 to 1, input intensity I be linear in u,
and travel distance s = t + d u be constant or increasing after orienting
the strip. With w(x) = (1 − exp(−x))/x and v(x) = (1 − w(x))/x, integrate
both the outgoing intensity and the path integral over u analytically.

    exit = exp(−χs) I + q s w(χs)
    integral = I s w(χs) + q s² v(χs)

The second integral gives the space-time intensity needed to compute
absorption independently of the face powers. Use the shared small-depth
series, including for derivatives. The weights of 1−u and u against
u w(xu) have respective Taylor coefficients 1/(i+3)! and (i+2)/(i+3)!
in powers of −x. Keep the same 16 terms below x = 1/2 as for v.

Store the exact strip mean with half the endpoint difference as its
linear slope. Limit only slopes that would make the reconstructed total
intensity negative at an end. Reject a negative total mean. This
projection is exact in vacuum for affine inputs. At finite extinction
the profile curves and the projection loses information.

When h exceeds the full flight through the enclosed chord, the same
light can appear in both incident and outgoing integrals. Accumulate the
gain of the overlapping interval directly, plus the early exit and minus
the late input. Start pairing inward and outward contributions at the
turning point. For disjoint time intervals or zero incident power use
the direct difference. The largest [shell residual](cloud.csv) in 226
stages falls from 2.36 × 10⁻⁷ or less with direct subtraction to
5.11 × 10⁻¹⁶ or less with pairing. The denominator sums the magnitudes of
the old and new excess energies, both integrated face powers, emission
and absorption before cancellation. Raw, net, stored and escaped
energies are cumulative erg. Gap and the sum of absolute local defects
use the cumulative raw source as denominator. The checks allow 64 ulps
at unity for the independently ordered sums, as in the parent comparison.

## Opaque spheres expose a resolution limit

In the [absorbing tests](absorbing.csv), illuminate either half the
radius or the whole unit sphere until c t = 1 with constant emissivity.
Use 4 or 16 shells, radial optical depth 0, 1, 10 or 100, and 1, 4, 16
or 64 intervals. Integrate (1−s) exp(−χs) from the near to the far edge
of the source on each chord, stopping at s = 1. For the numerical
solution, subdivide the initial and exterior inputs at a maximum width
of 1/parts. No interior strip can broaden, so the resolution is fixed
before solving. Zero parts leaves the natural knots unchanged.

| Parts | Largest absolute error / emitted | Largest error / exact escape |
|---:|---:|---:|
| 0 | 6.74 × 10⁻⁵ | 2.33 × 10¹³ |
| 32 | 1.18 × 10⁻⁷ | 0.682 |
| 128 | 7.27 × 10⁻¹⁰ | 0.00700 |
| 512 | 1.08 × 10⁻¹¹ | 2.99 × 10⁻⁵ |

The worst unrefined relative error corresponds to 1.47 × 10⁻¹² escaping
instead of 6.31 × 10⁻²⁶. At 512 parts the same case gives 6.31386 × 10⁻²⁶.
These are refinement experiments. There is no proposed universal
production spacing. A moving shock and a changing photosphere still
need tests. The early cloud replay uses natural knots throughout.

## Solver work and restart

Only the parts of the previous profile within h of the downstream end
can leave during this interval. The rest travel exactly h with common
coefficients. Their contribution to both integrals is affine in the old
mean. For repeated residual evaluations combine the fully trapped pieces
into one mean, preserving the strip that straddles the cut. Rebuild
this input for a different timestep or previous field. Recompute the
full profile on acceptance. [Trial](trial.csv) powers match exactly at
all faces and both energy measures agree within 8.60 × 10⁻¹⁶ relative
to local excess. The small-grid derivative tests compare the full and
reduced Jacobians and check the full response against finite differences.

For the 180-stage schedule, compression reduced the summed number of
input strips from 117.7 million to 35.0 million. [Measured calls](cost.csv)
took 2.39 s for full sweeps, 0.11 s for preparation and 1.68 s for one
reduced trial per stage. The peak single full field measured 49.6 MB.
Process RSS reached 1.09 GB including Julia, compilation and both full
and trial workspaces. The benchmark includes a direct power comparison
in the full sweep. It excludes gas solves and file operations.

The two HDF5 inputs contain Float64 faces in cm, bath in erg cm⁻³,
stage lengths in cm, extinction in cm⁻¹ and excess emission in erg cm⁻⁴.
The last two have shell then stage indices in Julia. [Source hashes](sources.csv)
identify the complete original face traces. Durations use the positive
TR-BDF2 quadrature weights from the parent benchmark. Each file retains
all stages for reproducibility.

The [fresh-process restart test](restart.csv) keeps whole source
intervals back to a full diameter crossing or the initial state.
No older illumination can remain on a straight chord. At 3.345 R/c the
finer replay needs only stages 154–172, 30,552 bytes of source arrays
in addition to grid and bath. It reproduces the 2,697,120 bytes of
active strips and indices. Each of four tests checks the [SHA-256
digests](hashes.csv) of all knot positions, profile means, slopes,
indices and shell energies, followed by the next state, powers and
space-time means. The hashes use native little-endian Float64 and
64-bit Int arrays. This establishes restart of prescribed transport
only. It assumes consistent bath, grid, precision and reconstruction.

**Unrestricted memory cost.** The [projection](storage.csv)
counts one current piece per segment plus all older knots whose
downstream distance exceeds their age. Timestamp coincidences can
reduce the count. The geometry prediction agrees with every measured
stage. Extrapolating only the storage calculation over the archived
759-step schedule gives 11,249,151 pieces at the last endpoint.
The two stage profiles there would take about 720 MB in payload
alone. A smaller restart file leaves this cost in memory. The next
solver experiment needs bounded storage, pressure moments and a
consistent treatment of the space-time absorption and flux in the
material equations. Substituting a terminal value for a time average
would change the energy budget.

## Reproduction

Start in the verification checkout with solver S at `7dafa1ed`
and the [parent environment](../newton/infrared/faces/matching/through741/proposal/fit/bath/README.md#reproduction).
Use a fresh OUT. The first block needs only the two versioned source
records, the reference tables and the installed solver project.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S")
dest=docs/verification/z19-ion-secant/characteristics
ref=docs/verification/z19-ion-secant/newton/infrared/faces/matching/through741/proposal/fit/bath
a="$OUT/replay"
"${j[@]}" scripts/cloud_ir_characteristics.jl --packed="$dest" "$ref" "$a"
"${j[@]}" test/test_ir_characteristics.jl "$a/absorbing.csv"
"${j[@]}" test/check_ir_characteristic_restart.jl "$dest" "$a/restart.csv"
for x in cloud sources hashes trial switch absorbing restart; do
    cmp "$a/$x.csv" "$dest/$x.csv"
done
```

To regenerate the inputs, first reproduce the parent constant
trajectories in `$OUT/ir-bath`. Use Run 63 as Y and the manifest
through 759 as pin. The Python check matches the two-part clocks to
the pinned HDF5 data, recomputes the number of live pieces and
checks both the analytic and independent transport comparisons.

```bash
initial="$OUT/ir-bath"
b="$OUT/regenerated"
"${j[@]}" scripts/cloud_ir_characteristics.jl "$initial" "$ref" "$b"
python3 -B test/check_ir_characteristics.py "$Y" "$pin" "$ref" "$initial" "$b"
for n in 1 2; do h5diff -q "$b/sources-$n.h5" "$dest/sources-$n.h5"; done
for x in cloud sources hashes trial switch comparison storage; do
    cmp "$b/$x.csv" "$dest/$x.csv"
done
```
