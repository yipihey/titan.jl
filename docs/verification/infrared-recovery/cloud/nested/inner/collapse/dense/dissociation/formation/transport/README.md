# Does the sonic crossing trace an accretion shock?

**The first flag on Run 100 is too early to identify this crossing as
a steady accretion shock.** The sonic radius retreats faster than the
gas at the first sonic face. The same happens at the comparable
chemical stage on the finer grid. Even the fastest inflow farther out
in the measured region is subsonic relative to this moving radius.
A distinct shock elsewhere cannot be excluded by this test.

[Matched stages](matched.csv) · [Motion](motion.csv.xz) ·
[Band balances](budgets.csv.xz) · [Replay](transport.tar.xz) ·
[Checksums](inputs.sha256)

| Sample | Sonic radius (R☉) | Speed V (km/s) | Relative inward Mach at first sonic face | Range over speed estimates | Maximum farther out including that face |
|---|---:|---:|---:|---:|---:|
| Run 100, 576, first flag | 2.513 | −7.52 | −0.059 | −0.243 to −0.051 | 0.230 |
| Run 101, 578, central criterion | 2.401 | −8.02 | −0.244 | −0.247 to −0.231 | 0.143 |
| Run 101, 611, first flag | 1.103 | −3.94 | 0.565 | 0.558 to 0.617 | 1.412 |

The maximum first reaches unity at step 592 on Run 100 and 599 on
Run 101. Varying how the motion is measured gives 591–596 and 599–601.
These are sampling diagnostics. The first occurrence of supersonic
inflow anywhere in the interval cannot establish a formation time.

## Compare at equal density

Use the volume mean in the original central sphere. On the refined grid
the two shells have volume weights 1/8 and 7/8. Interpolate linearly
in this increasing mean density between consecutive outputs. The
matched table gives the endpoints and weight. The first two densities
correspond to 10²⁰ and 10²¹ hydrogen nuclei per cm³ at the input H mass
fraction. The last is the density scale of the code's fallback test.

| Mean ρ (g cm⁻³) | Run | Steps | Sonic radius (R☉) | Peak relative inward Mach | Heating centroid (R☉) | Viscous power (erg/s) |
|---|---:|---|---:|---:|---:|---:|
| 2.23141 × 10⁻⁴ | 100 | 570–571 | 3.046 | 0.123 | — | 0 |
| | 101 | 573–574 | 2.837 | 0.059 | — | 0 |
| 2.23141 × 10⁻³ | 100 | 599–600 | 1.381 | 1.142 | 1.081 | 4.039 × 10³⁵ |
| | 101 | 601–602 | 1.263 | 1.047 | 1.042 | 1.717 × 10³⁵ |
| 10⁻² | 100 | 623–624 | 0.9965 | 2.209 | 0.9959 | 7.314 × 10³⁶ |
| | 101 | 623–624 | 0.9466 | 1.921 | 0.9798 | 5.471 × 10³⁶ |

At the last density, refinement shifts the sonic radius inward by 5.0%.
The heating centroids are within 0.034 R☉ of the respective crossings,
but power falls by 25.2% and the viscous contribution to entropy
production falls from 8.009 to 6.125 × 10³² erg K⁻¹ s⁻¹. All heating
sums cover the common inner region. Two resolutions do not demonstrate
convergence of the dissipation. The [integrated work comparison](work/README.md)
also finds a large, resolution-dependent gravity correction to the
gas energy in the same layers.

## Why the local jump test fails

Take the upper endpoint of the last bracket on each grid, step 624.
The following forces use 10³¹ dyn and the narrower sampled bands.
Momentum storage equals inner thrust minus outer thrust plus the
remaining three forces.

| Run | Inner thrust | Outer thrust | Gravity | Geometry | Radiation | Momentum storage |
|---|---:|---:|---:|---:|---:|---:|
| 100 | 9.448 | 4.247 | −8.395 | 2.632 | 7.54 × 10⁻⁷ | −0.562 |
| 101 | 9.340 | 4.273 | −9.338 | 3.722 | 7.25 × 10⁻⁷ | −0.549 |

On Run 101 the inward Mach numbers at the two midpoints are 0.139
and 1.411. Even choosing the speed that enforces planar mass
continuity leaves a normalized momentum flux difference of 0.720.
Doubling the width increases it to 0.926. Gravity is as large as the
inner thrust, and the spherical geometry term is also substantial.
These bands cannot be treated as uniform states on either side of a
thin steady shock. Further identification needs spatial refinement
across the compression layer and a full energy and entropy budget.
This offline check leaves the solver and milestones unchanged.

## What the calculation tests

The [formation replay](../README.md) finds the first pair of faces
bracketing inward Mach 1 using the smaller adjacent EOS sound speed.
At a fixed time, linearly interpolate that Mach number in log radius.
Differentiate the inferred radius with the quadratic through the
previous, current and next two-part timestamps. For intervals h₀ and
h₁ the derivative is the weighted mean of the left and right slopes
with weights h₁ and h₀. Positive speed V is outward.

The sensitivity range uses those two one-sided slopes and the centred
estimates for three choices of location. These are Mach interpolated
in log radius, Mach in radius, and the zero of −u−c in radius. The
signed inward Mach number relative to the moving crossing is (V−u)/c.
The maximum is taken from the first sonic face outward through the
36th original shell, or all 72 children. This range probes the
sensitivity to measuring motion on discrete outputs. It excludes
errors shared by all the estimates.

A separate marker weights the shell midpoint by its instantaneous
artificial viscosity heating rate. Its speed includes changes in the
distribution of heating. A vanishing sum leaves a gap. The sum of
heating divided by each shell's temperature is the contribution of
that numerical dissipation to entropy production, in erg K⁻¹ s⁻¹.
The total entropy budget would also have to include transport,
radiation, reactions and other dissipation.

## A translating band in a spherical flow

For each sonic face j use shell centres j−w and j+w as inner and outer
boundaries. Take w = 1, 2 on Run 100 and w = 2, 4 on Run 101 to probe
comparable logarithmic widths. This includes momentum nodes j−w
through j+w−1. Stored speeds are in cm/s. The band follows the first
sonic face independently of the protostar flag.

First test a locally uniform planar state on each boundary. Write
U for the solver's reconstructed transport velocity, P for gas plus
turbulent pressure, and Q for the artificial viscosity stress.
The mass and momentum flux densities are

    J = ρ (U − V)
    Π = J (U − V) + P + Q

The columns inner_j and outer_j use g cm⁻² s⁻¹, and inner_pi and
outer_pi use dyn cm⁻². The unique speed making J equal on both
sides is v_mass = Δ(ρU)/Δρ for different densities. At that speed,
pi_gap_mass is the inner minus outer Π divided by their sum. This is
a thin, stationary jump test on the sampled states. A failure can
arise from including a large part of the core or the upstream flow.
There is no assumption that such a jump is resolved.

Then evaluate the actual spatial operator. For each shell boundary
at its arithmetic midpoint x, use A = 4πx² and Titan's dual mass flux
F (the average of its two face mass fluxes). Freeze V at this instant.
Translate both boundaries at V, sweeping a local state with density ρ
and velocity U. The outward flux and thrust are

    F′ = F − AρV
    G′ = F′ (U − V) + A (P + Q)

The inner and outer columns give shell indices. Their signs both use
outward positive. F generally differs from AρU. The sweep is an
instantaneous reconstruction at the midpoint of a staggered mesh.
Using the same swept state on both sides of a balance cancels it
algebraically, so closure alone cannot validate that reconstruction.

For each node with dual mass M and velocity u sum the native rates
of M and Mu − VM. Add outer minus inner swept rates AρV and
AρV(U−V) respectively. These storage columns use g/s and dyn. With
Δ denoting outer minus inner, the discrete identities are

    mass_storage + ΔF′ = 0
    momentum_storage + ΔG′ = gravity + radiation + geometry

Gravity includes gas and the fixed halo. Radiation is the force on
the gas. The geometry column is the area correction from summation
by parts. For a node of radius r between midpoints x and y, the
pressure contribution is 4π[(r²−x²)Pₓ + (y²−r²)Pᵧ]. The stress
contribution is 4π[(x³/r−x²)Qₓ + (y²−y³/r)Qᵧ]. This retains the
solver's spherical stress lever. A frame accelerated with the marker
would need an additional inertial term.

For a separate storage estimate, sample the same nodes in neighbouring
checkpoints and differentiate the summed M and M(u−V), keeping the
central V and the node indices fixed. Add the same instantaneous
sweep as above. The `*_fd_gap` columns divide this estimate minus the
native rate by the sum of absolute transport and sweep scales. Momentum
also includes the stress, pressure, gravity, radiation and geometric
scales. A small difference on these scales can still matter for a
nearly cancelled net term. The roundoff checks use 64 times binary64
epsilon on uncancelled scales for recombining the elementary operations.
No criterion for accepting a solver step uses these figures.

## Reproduce the measurements

The full replay used Run 100 steps 561–630 and Run 101 steps 564–630.
The 137 endpoints give 133 centred measurements and 266 bands.
The largest normalized algebraic discrepancies in mass and momentum
were 9.44 × 10⁻¹⁷ and 1.06 × 10⁻¹⁶ or smaller. The largest independent
storage differences on the same scales were 3.73 × 10⁻⁴ and 1.39 × 10⁻⁴.

The supplement stores native transport rows, the additional face rows,
the extended scalar table and the full checkpoint digests. It reuses
the parent archive's 93 sets of faces and six transition checkpoints.
With Python 3.12 and XZ, verify the archives, run the synthetic checks
and reproduce all three output tables byte for byte.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
(cd "$d/transport" && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/samples.tar.xz" -C "$w"
python3 -B test/check_inner_formation.py --selected "$w" "$w/first.csv"
cmp "$w/first.csv" "$d/onset.csv"
tar -xJf "$d/transport/transport.tar.xz" -C "$w"
for n in 101 137; do
  cat "$w/flux$n/additional.csv" >> "$w/table$n/faces.csv"
done
python3 -B test/test_formation_transport.py
python3 -B test/check_formation_transport.py "$w" "$w/report"
for f in budgets motion; do
  xz -dc "$d/transport/$f.csv.xz" | cmp - "$w/report/$f.csv"
done
cmp "$w/report/matched.csv" "$d/transport/matched.csv"
```

For an independent extraction from all original checkpoints, keep the
same shell and set RUN100 and RUN101 to the original run directories.
Use Julia 1.12.6 with the [pinned projects and tables](../../../README.md#reproduction)
H, Z and LIT. This longer check also compares six force fields on all
7,344 sampled faces to the saved explorer data at its native precision.
The complete checkpoints remain in the local runs.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
u=$(mktemp -d)
for n in 101 137; do
  if [ "$n" = 101 ]; then
    solver="$H"; src="$RUN100"; start=561; nr=36
  else
    solver="$Z"; src="$RUN101"; start=564; nr=72
  fi
  s="$u/cloud$n"
  python3 -B scripts/cloud_slice.py "$src" "$start" 630 "$s"
  cmp "$w/flux$n/through630.sha256" "$s/pin/prefix.sha256"
  mkdir "$s/milestones"
  cp "$src/milestones/protostar_criterion.h5" "$s/milestones/"
  j=(julia --startup-file=no --project="$solver" --compiled-modules=existing -t1 -O0)
  "${j[@]}" scripts/cloud_surface.jl "$LIT" "$s" "$s/pin/prefix.sha256" "$u/table$n" "$start" 630 "$nr"
  "${j[@]}" test/formation_transport.jl "$LIT" "$s" "$u/flux$n" "$start" 630 "$nr"
  python3 -B test/check_cloud_surface.py "$u/table$n" "$s/pin/diagnostics.csv" --balance > "$u/static$n.csv"
  cmp "$w/flux$n/transport.csv" "$u/flux$n/transport.csv"
  cmp "$w/table$n/faces.csv" "$u/table$n/faces.csv"
done
python3 -B test/check_inner_formation.py --through 630 "$u" "$u/onset.csv"
cmp "$w/onset.csv" "$u/onset.csv"
```
