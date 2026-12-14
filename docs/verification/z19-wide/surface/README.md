# Run 56 reaches the protostar criterion and loses it again

**The present calculation cannot establish protostar formation.**
It first satisfies the code's criterion at step 229, loses it at
251 and satisfies it at 255 with *no* interior face in the Mach 0.1
core. The [force measurements](faces.csv) and an independent smooth
sphere test identify a serious transport error in optically thick
material. Preserve this trajectory for diagnosis. The
[final archive](stop/README.md) records seven separate sequences
of positive flags through step 365.

The [energy audit](ledger/README.md) separates a loss of precision
in IR storage from a temporal error in gravity work. The
[intensity-weighted experiment](weighted/README.md) tests a change
to the angular streaming update on four individual intervals.
The [two-part energy experiment](increments/README.md) repeats
them with compensated scalar storage. The [gas storage test](gas-increments/README.md)
and the [density update test](density-update/README.md) follow the
remaining outer-shell mass and energy errors at four timestep sizes.
The archived solution is unchanged.

## Which mass changed?

[Checkpoints](prefix.sha256) through step 255 extend the
[earlier prefix](../three-body/hd-cycle/README.md#reproduce).
The saved milestone agrees exactly with the full state at 229.
All face labels below count from the **outer boundary of shell 1**.
Subtract one from the solver array index. A zero core or surface
label means no qualifying interior face.

Append `?run=run56&view=surface` to the explorer base to open the
first flagged frame. The [phone replay test](../../../../test/explorer_surface.cjs)
checks the history export, first crossing, small mass display and
all 2,976 radiation, gravity, pressure and net momentum values in the
inner 24 faces of these 31 frames at the stored Float32 precision.

| Step | Central T (K) | H nuclei in H₂ | Mach 0.1 core face | Surface face | Surface mass (M☉) |
|---:|---:|---:|---:|---:|---:|
| 229 | 6,953 | 0.231 | 10 | 17 | 0.000801 |
| 240 | 9,771 | 0.108 | 15 | 17 | 0.001575 |
| 243 | 10,006 | 0.103 | 16 | 17 | 0.001646 |
| 244 | 10,007 | 0.103 | 9 | 17 | 0.001662 |
| 251 | 8,962 | 0.131 | 1 | — | — |
| 255 | 11,596 | 0.077 | — | 17 | 0.001731 |

The [surface record](surface.csv) distinguishes two diagnostics.
The contiguous slow core ends before the first face with speed
at least 0.1 times the inner sound speed. The protostar test uses
a different slow region, a central density and abundance test and
a candidate sonic jump or a high-density fallback. Neither measures
force balance. The nominal surface here lies one face inside
the first qualifying supersonic inflow. The estimator samples
the inflow **two faces farther out** using the arithmetic mean
density. At 229 it gives 0.214 M☉/yr while the discrete mass flux
at the same face gives 0.191 M☉/yr. At 255 the two values are
0.268 and 0.223 M☉/yr. Both are instantaneous rates.

[Separate the changes](changes.csv) by first advancing time at the
old radius and then moving to the newly selected face. From 243 to
244 the Mach 0.1 core mass fell from 0.001125 to 0.00000964 M☉.
Only 2.88e−6 M☉ left the previous radius. Moving the boundary
inward by seven shells accounts for the other 0.001113 M☉.
The selected surface stayed at face 17 and gained 1.60e−5 M☉.

## Radiation momentum

The [checkpoint audit](../../../../scripts/cloud_surface.jl)
reconstructs the momentum and continuity residuals with zero time
increments. For the velocity derivative at fixed radius it subtracts
u dM/dt from the conservative momentum derivative before dividing
by the dual mass M. The static mismatch uses gravity, gas plus
turbulent pressure, and radiation alone. It excludes viscous and
advective terms. The maximum absolute mismatch in the slow core
divided by local gravity reaches 1.62 at 240. A large ratio alone
can reflect weak central gravity.

At step 240, face 13, in cm/s², the signed gravity is −11.264,
gas plus turbulent pressure +9.484, radiation +20.042, and the
fixed-radius velocity derivative +18.214. The [group breakdown](groups.csv)
compares κ F/c with the discrete spherical radiation pressure gradient
using the actual Eddington factors. Group 1 has continuum optical
depth 1.90e10 across the centre pair. Its force is +20.042 while
the stationary gradient gives +1.32e−9. Group 2 gives +1.39e−7
by both measures. Groups 3–6 are smaller still. At step 251, face 1,
the group 1 force is −9.19, gas plus turbulent pressure contributes
−36.45 and gravity −0.507. Several forces matter during the reversal.

The stationary gradient is only a reference for moving gas. Group 1 uses a time-dependent angular
sweep to impose lab-frame face power. Its material force uses the
comoving flux. The remaining groups use a first moment equation
in opaque gas. The instantaneous comparison alone cannot measure
a temporal momentum term.

## What entered the gas equation

[Separate one-step replays](replays.csv) reproduce the complete
accepted state at 229, 240, 244 and 251. The [stage reconstruction](../../../../scripts/cloud_ir_stages.jl)
also recovers the angular history exactly at both integration
points. The table uses the [actual solve points](stage-forces.csv)
in cm/s². The gradient and inertia columns evaluate the terms
in Titan's usual radiation momentum equation on those states.
For that equation the expected group force is gradient minus inertia.
Run 56 instead uses the angular power equation in the IR group.

| Step | Face | Point | Gravity | IR force | Gradient | Inertia |
|---:|---:|:---|---:|---:|---:|---:|
| 229 | 13 | BDF | −4.628 | +0.170 | +2.93e−9 | +1.35e−14 |
| 240 | 13 | TR | −11.221 | +13.206 | +8.39e−10 | +6.25e−14 |
| 240 | 13 | BDF | −11.264 | +20.042 | +1.32e−9 | +2.32e−14 |
| 244 | 1 | BDF | −0.654 | +3.633 | +1.52e−9 | +3.75e−15 |
| 251 | 1 | BDF | −0.507 | −9.185 | −1.52e−8 | −8.53e−14 |

At step 240 on face 13 the TR and BDF lab fluxes are respectively
1.7883e8 and 2.7915e8 erg cm⁻² s⁻¹. Both agree to roundoff with
c times the adjacent source jump divided by four. The angular
power constraint misses by less than 2e−5 erg cm⁻² s⁻¹.
The large force enters both actual stages even with this small
algebraic residual. This is a spatial transfer error. The
test below isolates the mechanism from any motion or chemistry.
Determining its contribution to the full trajectory requires a
fresh calculation with verified transport.

The [coupled momentum trial](momentum/README.md) repeats all four
intervals. It recovers the opaque force scale but separates angular
and moment energies near the photosphere. Keep both solutions as
diagnostics.

## Independent transfer test

The [production sweep](../../../../scripts/cloud_ir_diffusion.jl)
uses a unit sphere with uniform extinction χ, c Δt = 1, incoming
intensity 1 and source S = 2 − r² in units of 4πI/c. The old
isotropic intensity equals S. The backward Euler equation along a
ray with unit direction n has effective extinction a = χ + 1.
A particular solution is S + 2 n·r/a − 2/a², by differentiation.
At r = 1/2 its exact flux divided by c is 1/(3a). Every incoming
boundary correction is bounded by (2/a + 2/a²) exp(−a/2), at most
2.53e−30 for this test. The smallest bounds underflow in Float64.

| Shells | a | a Δr | Existing flux / exact | Offline flux / exact |
|---:|---:|---:|---:|---:|
| 1024 | 128 | 0.125 | 1.00381 | 1.000033 |
| 128 | 128 | 1 | 1.20834 | 1.00160 |
| 16 | 128 | 8 | 6.00078 | 1.03309 |
| 16 | 1024 | 64 | 48.00026 | 1.00596 |
| 16 | 1,048,576 | 65,536 | 49,152 | 1.000006 |
| 16 | 2³⁸ | 1.72e10 | 1.29e10 | 1.000000000023 |

The [existing flux](diffusion.csv) converges as the mean free path
is spatially resolved. At large optical depth each incident
hemisphere sees the constant source in the adjacent shell.
Then F/c tends to (S_left − S_right)/4. For a smooth linear gradient
the correct scaling is −(dS/dr)/(3a). The error factor is therefore
approximately 3a Δr/4. A finer angular quadrature alone cannot
repair that radial jump.

The [offline experiment](../../../../scripts/cloud_ir_reconstruction.jl)
uses the same disk, paths, means and opacity. Interpolate in r²
between adjacent volume means, extrapolating at the boundaries.
Use the common face source and its chord derivative at both ends.
The derivative vanishes at a turning point. Four constraints plus
the original path mean fix a quartic polynomial. Integrate it
against the exponential transfer kernel, retaining the small offset
from the exit source. This test source is exactly linear in r².
The [local conservation check](smooth.csv) normalizes the largest
difference between shell power divergence and integrated exchange
by peak absolute power. It stays below 6e−15. This checks accounting
with the same segment integral and does not validate gas coupling.

The experiment prescribes a static smooth medium and tests a single
implicit interval. It does not solve the moving, nonlinear problem.
It requires positive controls in this test. Steep sources, varying
opacity, angular history, irradiation, velocity terms and recovery of
the correct comoving diffusion flux all require separate tests before
a production change. No opacity switch, force limiter or timestep
relaxation has been applied.

## Repeat

Use the [Run 56 environment](../README.md) and previously verified
prefix through step 210. Set URL to the authorized explorer base
including its trailing slash. Run one process at a time.

```sh
s=docs/verification/z19-wide/surface
p="$check/through-255"
tmp=$(mktemp -d)
python3 -B scripts/cloud_prefix.py "$RUN" 255 "$p" --extend
cat "$check/through-210/prefix.sha256" "$s/prefix.sha256" | cmp - "$p/prefix.sha256"
for f in diagnostics solver conservation radiation_budget h2_stages
do
  awk -F, 'NR==1||$1>=211' "$p/$f.csv" | cmp - "$s/$f.csv"
done
run_audit() {
  julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" "$@"
}
run_audit scripts/cloud_surface.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$tmp/audit" 225 255 24
python3 -B test/check_cloud_surface.py "$tmp/audit" "$p/diagnostics.csv" > "$tmp/audit/changes.csv"
for f in surface faces groups changes
do
  cmp "$tmp/audit/$f.csv" "$s/$f.csv"
done
node test/explorer_surface.cjs "${URL}?run=run56" "$tmp/audit/surface.csv"
node test/explorer_hover.cjs "${URL}?run=run56"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/cloud_saved_stages.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$tmp/stages" 240 251 229 244
run_audit scripts/cloud_ir_stages.jl "$TABLES" "$RUN" "$p/prefix.sha256" \
  "$tmp/stages" "$tmp/audit/stage-forces.csv" 229 240 244 251
cmp "$tmp/audit/stage-forces.csv" "$s/stage-forces.csv"
python3 -B test/check_ir_stages.py "$tmp/audit"
run_audit scripts/cloud_ir_diffusion.jl | cmp - "$s/diffusion.csv"
run_audit scripts/cloud_ir_reconstruction.jl | cmp - "$s/smooth.csv"
run_audit test/test_cloud_ir_reconstruction.jl
```

Intermediate TR files are diagnostic snapshots without accepted
clocks. Never use them as restart inputs. The first replay incurs
compilation costs. Allocation totals measure cumulative bytes.
