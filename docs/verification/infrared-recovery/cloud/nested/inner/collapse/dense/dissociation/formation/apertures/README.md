# Does core expansion occur at the same enclosed mass?

**No.** Run 100 and Run 101 both develop outward motion in the inner gas
while the envelope is still moving inward. The [nested grid](../../../../../README.md)
changes the phase of this event enough to reverse the sign of the measured
mass change in a fixed sphere. Neither the central temperature maximum nor
this temporary expansion demonstrates nuclear ignition.

The [integrated momentum comparison](impulse/README.md) separates
force and timing differences, tests both solver stages and checks
the new outer-face velocity estimate in the explorer.

## Comparing the same spheres

The two runs begin independently at z = 19. Their solver trees differ in
the ABN02 grid builder. The 137-shell grid bisects the first 36 shells of
the 101-shell grid. We check the initial pressure fit, halo and shared
faces. At 447 accepted states (Run 100 steps 560–800 and Run 101 steps
560–765), we verify the two-word clock, checkpoint, exported profiles
and gravity including the static halo. All 4,470 sphere measurements use
the same ten physical radii. Faces below count positive radii from one.

We compare the first upward crossing of each specified gas mass inside a
fixed radius. The analysis rejects repeated crossings. This avoids the
[resolution dependence of the original surface flag](../README.md).
Mass is the sum of density times spherical volume from the origin.
All interpolations here are between stored outputs. No interpolated
state enters a calculation. Across the first and last mass thresholds
at 0.862703 R☉ the finer grid arrives 332,887 and 322,351 s earlier,
respectively. The [clock offsets](lags.csv) vary during collapse.

Mean net inward rates in M☉ yr⁻¹ are shown as Run 100 / Run 101. Each
row uses its own fixed radius to define all four mass crossings.

| Radius (R☉) | 0.0020 → 0.0025 M☉ | 0.0025 → 0.0030 M☉ | 0.0030 → 0.0031 M☉ |
|---:|---:|---:|---:|
| 0.8627 | 0.623 / 0.628 | 0.518 / 0.407 | 0.371 / 0.288 |
| 1.1170 | 0.500 / 0.501 | 0.435 / 0.379 | 0.355 / 0.344 |
| 1.4464 | 0.414 / 0.424 | 0.369 / 0.361 | 0.320 / 0.335 |
| 1.8729 | 0.347 / 0.371 | 0.320 / 0.341 | 0.291 / 0.321 |

[Crossings](crossings.csv) interpolate each scalar in enclosed mass
between saved endpoints. [Rates](rates.csv) also measure the net mass
change at every other shared radius over that same interval. Positive
rates indicate accumulation. For each grid, `anchor` sets the events
and `face` selects the sphere measured between them. The duration uses
the low clock words. The minimum and maximum use the full brackets
of saved times and, away from the anchor, the extreme endpoint masses
independently. These ranges measure sensitivity to sample choice.
They cannot exclude an unsampled extremum or bound the integration error.

During the last interval at 0.8627 R☉, the net rate inside 0.5146 R☉
is +0.603 [0.488, 0.736] on Run 100 and −0.231 [−0.241, −0.222]
on Run 101. These ranges exclude zero with opposite signs. The outer
aperture still gains mass on both grids.

## Reversal and force balance

The [outward crossing](turn.csv) uses linear interpolation of the
saved face velocity through zero. Each of the six brackets also
contains the largest measured enclosed mass at that radius. The table
reports the gas mass inside the larger, fixed 0.8627 R☉ sphere when
that event occurs. The time offsets use each run's own maximum sampled
central temperature in this window.

| Radius (R☉) | Run 100 mass (M☉) | Run 101 mass (M☉) | Run 100 offset (s) | Run 101 offset (s) |
|---:|---:|---:|---:|---:|
| 0.3974 | 0.003157 | 0.002953 | 240 | 986 |
| 0.5146 | 0.003206 | 0.002970 | 5,945 | 2,553 |
| 0.6663 | 0.003304 | 0.003080 | 20,820 | 13,963 |

The central temperature peaks at 51,819 K on step 701 and 53,251 K
on step 688. Each grid samples a different central volume. At the
0.5146 R☉ reversal the signed pressure, gravity and radiation moment
divided by the magnitude of the gravity moment is +0.1410 on Run 100
and +0.0503 on Run 101. The corresponding artificial viscosity terms
are −0.1010 and −0.0105. Including advection, the net values are
+0.0390 and +0.0397. Similar net forces here conceal different
balances between the terms.

Moments weight acceleration by radius times dual gas mass. Only the
interior share of the dual cell at the last face contributes.
`static_abs` takes the absolute value of the three-term sum at each
face before integrating. It can expose cancellations across faces.
The moments use the exported Float32 forces. Viscous accelerations
through each reversal radius were independently reconstructed from
the checkpoint and agreed after Float32 rounding.

For the quadratic viscosity used here, the mixing of neighbouring
shells in this diagnostic matters. Write Qᵢ = 4π r̄ᵢ³ qᵢ for
cell-centre radius r̄ᵢ and artificial stress qᵢ. The radial moment
through face n telescopes to Q₁ − (1 − f) Qₙ − f Qₙ₊₁, with
f = mₙ / (mₙ + mₙ₊₁) using shell masses. Q₁ vanishes by regularity.
This boundary contribution and total viscous heating are different
observables.

Grouping the fine state into pairs at the same clocks, conserving
mass and retaining shared face velocities, changes the magnitude of
this moment at 0.5146 R☉ from 3.40 × 10⁴¹ to 4.49 × 10⁴² erg.
The instantaneous heating integrated inside the sphere rises from
3.16 × 10³³ to 8.28 × 10³³ erg s⁻¹. The grouped result changes
widths, strains and the boundary weights together. The `native` and
`shared` columns are identical by construction for Run 100.

## Coupled sensitivity test

We replayed Run 100 step 713 over 313.09936 s. The control reproduced
the entire native endpoint including controller state. From the same
starting checkpoint we also halved the artificial viscosity length
from two local cell widths to one, then repeated both settings in two
equal time bins. The shorter length approximates the length scale of
the bisected mesh. The grid, gravity, transport, chemical and radiative
physics stay fixed. Each replay advances independently with fresh
solver workspaces. No modified state enters either continuous run.

| Widths | Steps | Final u at 0.5146 R☉ (km/s) | Enclosed mass change (g) | GMRES | Sum of absolute energy imbalances (erg) |
|---:|---:|---:|---:|---:|---:|
| 2 | 1 | +0.034398 | +1.43 × 10²⁵ | 41 | 2.34 × 10³⁴ |
| 1 | 1 | +0.279551 | −5.95 × 10²⁶ | 45 | 4.48 × 10³² |
| 2 | 2 | +0.034403 | +2.22 × 10²⁵ | 63 | 7.51 × 10³⁴ |
| 1 | 2 | +0.279603 | −6.00 × 10²⁶ | 71 | 3.94 × 10³⁴ |

All four [trials](coupled.csv) start with u = −0.05491 km/s at this
face. Net mass gain over the step can coexist with outward motion at
the endpoint. The settings give opposite net mass changes for both
subdivisions. Changing the length shifts the temperature immediately
outside the face by about −39 K with almost no change in central
temperature. The absolute energy imbalance grows under time refinement
for both settings. One step does not determine the optimal stress
width or the origin of the earlier thermal peak. The native setting
remains unchanged. Velocity columns in the CSV are in cm/s,
temperatures in K, and energies in erg. Maximum state differences
use the native one-step result as reference.

## Reproduction

Use Run 100 (d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb) and Run 101
(ed0646adb224b9fc80e050593ab8b1f83b91307b) for R100 and R101.
H is the unmodified Run 100 project. LIT holds the original molecular
tables. Use Julia 1.12.6 and Python 3.12 with h5dump and h5diff.
From the verification checkout run

```sh
set -eu
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/apertures
w=$(mktemp -d)
python3 -B -m unittest test_aperture_history test_cloud_viscosity test_formation_work \
  test_formation_transport test_formation_density test_front_h2 test_front_response \
  test_cloud_lineage test_cloud_resume
python3 -B test/capture_apertures.py "$R100" "$R101" "$w/native" 560 800 765 12 21
python3 -B scripts/aperture_history.py "$w/native/base.csv" "$w/native/fine.csv" \
  "$w/results" 15,16,17,18 0.002 0.0025 0.003 0.0031
python3 -B test/check_aperture_turn.py "$R100" "$R101" "$w/native" \
  "$w/results/turn.csv" 15 12 13 14
python3 -B scripts/cloud_slice.py "$R100" 712 713 "$w/input"
julia --startup-file=no --compiled-modules=existing --project="$H" -O2 -t1 \
  test/aperture_viscosity.jl "$LIT" "$w/input" "$w/coupled" 713
python3 -B test/check_aperture_viscosity.py "$w/input" "$w/coupled" \
  "$w/results/coupled.csv" 713 13
for f in crossings rates lags turn coupled; do cmp "$w/results/$f.csv" "$d/$f.csv"; done
```

The local archive `aperture-713.tar.xz` contains the two extracted
histories with input digests, the original step slice, all four coupled
trials with intermediate checkpoints, and the five analysis tables.
Its size is 2,722,976 bytes with SHA-256
`6ab281d26b9222b3d9513e44429771645b0e4e75d0b8ccf1ef8540c1fbe9fd6b`. After verifying the archive and extracting it we regenerated
the five tables byte for byte. The reversal check also reads the
original managed checkpoints to reconstruct stresses.
