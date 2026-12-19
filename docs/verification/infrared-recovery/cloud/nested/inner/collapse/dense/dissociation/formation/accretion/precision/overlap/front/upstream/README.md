# A cold shell ahead of the accretion shock

At step 2191, **the compatible gravity correction removed seven times
the heat supplied by compression** in shell 32. The H₂ lines heated the
gas slightly. Changing how density is interpolated to faces can reverse
the sign of this correction on the very same state. An interpretation
of the temperature dip as a physical cooling layer needs a spatial
convergence test.

## What the calculation recorded

The [15 endpoints](powers.csv) of Run 104 from step 2185 through 2199
span 44.38 days on the 101-shell fixed grid. The gas in shell 32
cooled from 1491.53 K to 1369.16 K at step 2191 and warmed to
1476.03 K. The temperature there controlled 12 of the 14 accepted
steps after 2185. At step 2197 a temperature estimate in shell 31
caused a retry. The [timestep records](step_errors.csv) include the
discarded proposal. Shell 32 is fixed in space. At the minimum the
inflow Mach number was 10.47 and the shell mass divided by the inward
mass rate through its inner face was 4.43 days. The 5.69-day step
2186 exceeded this turnover time.

The table gives instantaneous contributions at step 2191 in L☉,
positive into the gas. It omits internal energy advection, the continuum
exchange, time discretization and other terms. These are local powers.
The global conservation residual cannot establish their spatial accuracy.

| Term | Power |
|---|---:|
| Gas compression | +26.201 |
| Artificial viscosity | 0 |
| Compatible gravity correction | −183.891 |
| Kinetic advection and redistribution | +19.215 |
| Net H₂ lines after return from the continuum | +0.101 |

The [gravity work derivation](../../../../../transport/work/README.md)
compares the binding power released by mass flux to the work of the
gravitational force on the staggered momentum grid. Inserting the work
of the mass flux in a constant field between shell midpoints splits
the correction into −183.622 L☉ from mass transport relative to the
dual mass and −0.269 L☉ from replacing that field with the actual
discrete potential difference. Removing the correction would break
the energy accounting.

## Sensitivity to density at faces

For this offline check, hold the entire snapshot fixed and change
only the density reconstruction in the mass flux. Recompute the
associated gravitational and kinetic terms. The four formulas are
specified in the [density study](../../../../../transport/work/density/README.md).
Fluxes below are ratios to the original inward flux at each face.
The instantaneous net mass rate is positive for accumulation.

| Reconstruction | Inner | Outer | Gravity (L☉) | Kinetic (L☉) | Net mass rate (g/s) |
|---|---:|---:|---:|---:|---:|
| Original radial slope | 1 | 1 | −183.89 | 19.21 | +1.24 × 10²¹ |
| Volume centroid | 1.014 | 1.011 | −166.28 | 19.42 | −1.07 × 10²² |
| Bounded parabola | 1.237 | 1.079 | +53.81 | 19.81 | −6.66 × 10²³ |
| Inverse area | 1.095 | 1.054 | −77.21 | 20.01 | −1.71 × 10²³ |

The sign reversal with the parabola occurs in all 15 snapshots.
Every alternative in the table changes the sign of the net mass
rate at the minimum. Choosing a rule solely for its smaller gravity
correction could introduce a large transient. None of the changes
were applied to the evolving calculation.

## H₂ formation and transport

The gas at the minimum had 99.848% of its hydrogen nuclei in H₂.
For comparison on a common scale, multiply the chemical formation
rate by the ground-state binding energy of 4.478007 eV per molecule.
Multiply the advective contribution to the molecular fraction by the
same energy per molecule. At step 2191 these give +69.447 and −69.413 L☉.
The binding energy is already included in the equation of state.
Adding these powers again would double count molecular binding.

For the fraction x and signed outward mass flux F the advection
contribution to shell mass times dx/dt is
Fᵢ(xᵢ − x) − Fₒ(xₒ − x), with subscripts for the two reconstructed
face values. Both turbulent face speeds and the recorded diffusivity
are zero throughout the sample. To recover dx/dt divide the two powers
in erg/s by `h2_scale_erg`, the binding scale for x = 1 at the local
hydrogen abundance. The summed endpoint rates integrated by trapezoids
give a change of +1.3432 × 10⁻⁴ versus the measured +1.7428 × 10⁻⁴.
The 23% difference relative to this small net change warrants checking
the actual implicit stages. Endpoint quadrature alone cannot separate
time sampling from a solver residual. The [stage replay](stages/README.md)
attributes 99.995% of that gap to sampling and reconciles the energy
and H₂ equations. A [comparison on nested grids](nested/README.md)
tests the gravity correction at an earlier epoch.

## Independent checks and precision

The script pairs checkpoint and explorer clocks including their low
parts, then checks temperature, density, velocity and H₂ fraction across
the stencil. The gravitational and momentum transport accelerations
reconstructed from checkpoint data agree with both recorded face values
after rounding to Float32 in every snapshot.

To recover gas pressure without assuming a constant adiabatic exponent,
use the solver's turbulent pressure ρ(w₁²+w₂²)/3 from the checkpoint
and the recorded turbulent to gas pressure ratio in shell 31. Propagate
total pressure outwards by subtracting each measured pressure
acceleration times the dual mass divided by face area. Subtract
turbulent pressure in the destination shell. Repeat from shell 30.
Both estimates use the final pressure difference. Their rounding
intervals overlap at all 15 endpoints. At step 2191 they give
311.18068 and 311.18078 dyn/cm². The columns p and other give the
two estimates. Widths propagate half a Float32 spacing in the input
ratios and accelerations and exclude discretization errors.

The power columns use L☉. The binding energy scale uses erg.
Temperatures are in K. Times are in seconds. The columns ending in
`_h2_adv` use each trial mass flux with the original fraction
reconstruction. The first row has no previous interval.

## Explore gravity work at other radii

In the live explorer select Run 104, step 2191 and zone 32. The
**Estimated gas work by shell** chart under Structure compares
`gravity_work_est`, `compression_est` and `kinetic_adv_est` in L☉. Each field can
be probed, tracked or exported. Appending
`?run=run104&view=gas-work&step=2191&zone=32` to the explorer root
opens that comparison directly. Dotted segments cool the gas.
The plot leaves a gap for zero on a log axis. Read the signed value
in the probe.

These are estimates from the stored Float32 profiles. The explorer
selects fixed, regular Eulerian spheres with the compatible Newtonian
work prescription and the coupled gas EOS. The [outer velocity estimate](../../../../../apertures/impulse/README.md)
supplies the direction of transport. An unresolved velocity sign
leaves gaps at the adjacent shells. The gravity estimate ends where
the face stencil leaves the uniform part of the supplied halo.
Pressure uses the solver's diagnostic sound speed cₛ² = (5/3)P/ρ,
recovered from the mean speed and Mach number. This is separate from
the adiabatic exponent used in the convection model.

For an interior face at x with neighbours a and b, let M be the
enclosed mass at a and D be half the sum of the adjacent shell
masses. The explorer sums mass from the centre. It computes the
potential jump without subtracting nearly equal values of m/r.

    ΔΦ = G [ M(b−a)/(2ab) + D(b−x)/(xb) + πρhalo(b−a)(b+a)/3 ]

The first term vanishes at a = 0. With radial velocity u and positive
inward acceleration magnitude g, each adjacent shell receives a
specific power u(g − 4πx²ρface ΔΦ/D)/2. Multiplying by shell mass and
summing the two face contributions gives the displayed power.

The kinetic estimate uses those same face fluxes. Let F be the mean
of the inner and outer signed mass fluxes, u and v the bounding speeds
and w the face velocity reconstructed at the shell midpoint from the
upwind side according to F. The spatial contribution to the gas is

    F (v − u) [(u + v)/2 − w] + Kᵢ − Kₒ

At each face K is the signed mass flux times the squared velocity
difference across its donor shell divided by eight. The origin has
zero flux and velocity. The outermost zone is omitted because the
imposed boundary flux is unavailable. The [implicit-stage analysis](stages/README.md)
also includes the kinetic time and history terms. Use that analysis
for integrated quantities. Select the field before choosing **Track
zone** to export its history.

A phone-sized browser test compared 1,095 gravity estimates (73 shells
at 15 times) with an independent evaluation using checkpoint masses,
radii, densities and velocities. All signs agreed. Maximum absolute
and relative differences were 0.00401 L☉ and 0.00112% or less. In
shell 32 the largest difference from the independent pressure work
above was below 0.000036 L☉. These limits apply to this sample.
Differences of nearly equal powers can lose significant digits.
The test also covers uniform contraction and expansion, unresolved
face velocities, halo limits, the profile and history CSVs, refresh,
and the existing forces view.

## Reproduce

Use the [parent environment](../README.md) and the managed Run 104.
The input copies contain only steps 2184–2199. Verify the checkpoint
digests and the explorer and controller inputs before comparing powers.

```sh
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/front/upstream
(cd "$d" && shasum -a 256 -c SHA256SUMS)
w=$(mktemp -d)
python3 -B - "$RUN104" "$w/input" <<'PY'
from cloud_slice import _copy_interval
from pathlib import Path
import sys
_copy_interval(Path(sys.argv[1]),2184,2199,Path(sys.argv[2]),1862,None)
PY
cmp "$d/inputs.sha256" "$w/input/pin/prefix.sha256"
cmp "$d/step_errors.csv" "$w/input/pin/step_errors.csv"
(cd "$w/input" && shasum -a 256 export/frames.f32 export/frames.json export/perf.csv) | cmp - "$d/export.sha256"
python3 -B -m unittest test_upstream_work test_formation_work test_formation_density
python3 -B test/check_upstream_work.py "$w/input" "$w/powers.csv" 2185 2199 31 32
cmp "$d/powers.csv" "$w/powers.csv"
```

For the browser check, keep the input slice from the preceding
commands. Set URL to the local explorer root serving Run 104. Use
Node with Playwright and Chromium.

```sh
python3 -B test/gas_work_reference.py "$w/input" "$w/reference.csv" 2185 2199
node test/explorer_gas_work.cjs "$URL" "$w/reference.csv" "$d/powers.csv"
node test/explorer_hover.cjs "${URL}?run=run104"
```
