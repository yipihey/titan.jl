# The first shell in a moving 100-shell cloud

The first mass shell changes direction three times at each of seven
time resolutions. In Run 69 the gas at the same enclosed mass is
moving outward at all eleven comparison times. This difference survives
adding H₂ line exchange to the moving shells. The experiment changes
the mesh, boundary, composition and energy equation together. It cannot
identify one of these changes as the cause, or establish a stellar bounce.

![Velocities at equal enclosed mass](results/velocity.svg)

## What moved

Start a separate experiment from [Run 69](../../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/turn/mass/transport/coupled/README.md)
checkpoint 292. The [preceding experiment](../flow/README.md) imposed the
mass fluxes. Here the 99 interior face velocities respond to gas pressure,
spherical tensor viscosity, gas gravity and the same static [dark halo](boundary.toml).
The centre stays at zero radius with zero speed. The initial speed there
was smaller than the smallest normal Float64. Keep the imposed outer
speed of −294,748 cm/s, with the surface now moving with the gas.
No mass crosses either boundary. The gas mass of each shell is its
initial density times its initial spherical volume.

Follow the innermost [3.36027 × 10²⁷ g](results/start.csv). For comparison
interpolate the original Run 69 velocities linearly in radius after
locating this mass using the stored shell density. The plot uses points
for the original samples. Motion between those samples remains unknown.

Each interval of the source calculation has N equal parts.
[Zero times](results/turns.csv) interpolate between the bracketing velocities.
Precision here distinguishes the refinements. The brackets give the
actual temporal resolution.

| N | First inward turn (s) | Outward turn (s) | Next inward turn (s) | Final speed with sign (m/s) |
|---:|---:|---:|---:|---:|
| 1 | 1,300 | 7,131 | 12,826 | −6.63 |
| 4 | 721 | 6,279 | 11,939 | −10.04 |
| 16 | 463 | 6,120 | 11,692 | −7.43 |
| 32 | 420 | 6,095 | 11,664 | −7.34 |
| 64 | 398 | 6,084 | 11,653 | −7.26 |

At 13,728.326 s the matched Run 69 velocity is +41.40 m/s.
Across all eleven common times and all shells the [32 to 64 differences](results/refinement.csv)
peak at 1.86 m/s in velocity (face bounding shell 15), 0.0144% in
temperature, 0.0302% in pressure and 5.59 × 10⁻⁵ in the fraction of
hydrogen nuclei in H₂. Spatial convergence remains untested.

The [first 36.02 s](results/history.csv) give a mean pressure acceleration
of +50.380 cm/s² against gravity of −51.486 cm/s². Viscosity contributes
zero on this face during this step. The core starts at 51,864 K with
zero stored H⁻ and H₂⁺, as in the [transport initialization](../flow/README.md).
After this first step 22.43% of its hydrogen nuclei are in H₂⁺ and
the gas has reached 54,279 K. This very fast readjustment is a serious
confounder. A physical test needs to carry the inventory from earlier
cooler gas with radiation feedback throughout.

## Discrete balances and failures

The shell solve uses backward Euler for the twelve populations with a
shared final temperature, density, pressure and energy. It uses the
neutral energy reference, updates overlying columns from the surface in,
and applies work at the mean endpoint pressure. The swept area is
4π(r₀² + r₀r₁ + r₁²)/3. Multiplication by mean speed and duration avoids
losing tiny changes through subtraction of rounded radii. Each shell uses
the same tractions for the momentum impulse and work, including the
viscous heating. Gravity on a free face uses the adjacent half masses
for inertia, G M/(r₀r₁) for fixed enclosed gas mass M and midpoint halo
acceleration. The latter is exact for a uniform halo core and approximate
farther out. The audit measures discrete work.

The tridiagonal matrix holds the external columns fixed while probing
each face. The full residual always recomputes the columns. The initial
one-part step stalled at a scaled momentum residual of 5.17 × 10⁻⁴.
Rebuild the matrix if the observed contraction would miss the target
in the remaining iterations. After a failed chord, try a fresh derivative
before backtracking. The first step then took eight corrections and
two matrix builds. Earlier 16- and 32-part trials failed a local chemical
solve while probing the derivative. The probe now uses √ε times the
smaller of sound speed and shell width divided by duration. This limits
the artificial velocity in the distant envelope while resolving changes
in narrow zones. All seven runs use the same limits of 32 corrections,
64ε for local material defects and 256ε for normalized momentum. Failed
attempts are excluded from the trajectories.

The Python audit recomputes swept volumes, mass, nuclear and charge sums,
pressure work, stress, halo acceleration, kinetic energy and boundary
power. It checks the first 16 shells and all 100 at each substep, including
the traction at the cut and excluding the constrained face kinetic energy.
It uses the stored thermodynamics. It does not independently solve the
equation of state or the reaction network. The 320ε momentum check allows
64ε beyond the solver for summation order and independently reconstructed
forces. Work checks propagate local energy and momentum bounds with
rounding allowances. Across [1,397 substeps](results/summary.csv) the
largest momentum defect is 5.62 × 10⁻¹⁴ or less. The largest whole-cloud
energy remainder divided by the sum of absolute work and storage terms
is 7.22 × 10⁻⁸. Compared with the full hydrogen thermal scale it is
below 3.64 × 10⁻¹⁶. Storage precision in the massive envelope matters.

## H₂ exchange

Repeat all 44 steps at N = 4 and the first eight at N = 32. Use the
finite concentrations directly as collider densities. Recompute atomic
populations and continuum opacity at each trial state. Titan adds the
monochromatic collision-induced absorption at the line frequencies
after excluding its band mean from the background. The transfer subtracts
the line-free continuum. Apply only the resulting excess line power to
the gas. There is no second analytic H₂ loss in the infrared group.

Use the difference in excess luminosity between the two faces divided by
shell mass as the specific gas loss. In the opaque centre direct subtraction
of two material rates can disagree even in sign with this difference.
At the first N = 32 trial in shell 1 the two estimates were +2.90 × 10¹⁵
and −1.15 × 10⁴ erg/s respectively, against 1.91 × 10³⁶ erg/s escaping.
Neither local sign is resolved by the global check. The [line ledger](results/lines.csv)
counts opposing signs and reports the absolute discrepancy summed without
cancellation, normalized by the sum of absolute face differences.

Start with zero exchange, then predict with the last full transfer. On
each iteration repeat the entire gas step from the same old state and
solve the spectrum at the resulting state. Use the native 10⁻¹² transfer
tolerance and 10⁻⁶ relative and local thermal coupling tests. Require the
material and face powers to agree in the summed norm to 10⁻⁶ as well.
Keep both the applied power and the refreshed power in the ledger.

For the longer comparison 49 transfers over 44 steps give 2.6173 × 10⁴⁰
erg of integrated surface power. The refreshed and applied integrals
differ by 9.32 × 10³³ erg. The largest accepted shell thermal defect is
3.11 × 10⁻¹¹ or less and the summed material discrepancy stays below
1.97 × 10⁻¹³. The largest changes relative to omitting line exchange are
0.00338% in temperature, 1.15 × 10⁻⁶ in H₂ fraction and 0.000232 cm/s
in velocity. First-face speeds agree exactly at saved precision in both
comparisons. These numbers apply only to this hot interval.

The **continuum field remains prescribed** by linear interpolation in
time at the original shell indices. The moving grid samples different
radii. Radiation affects rates and atomic populations. The experiment
omits direct multigroup energy exchange and force, convection, turbulent
mixing and nuclear burning. It cannot set a Lyman–Werner timestep rule.
The [coupled LW test](../../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/turn/mass/transport/coupled/README.md#how-accurately-must-we-predict-the-lw-band)
measures that sensitivity separately.

## Reproduction

Use Julia 1.12.6, solver checkout IV at
`d6161874a92f71ac0c76520a1d5ca97ab7c9cd22` and the same table root
as Run 69. The first command checks the archived input and raw results,
reconstructs the balances and reproduces the plot. The second also runs
the Julia tests, rebuilds all profiles and compares the cold restart.
Both commands require new output directories.

The [checkpoint](checkpoint/latest.toml) follows the fourth of
32 substeps in the first interval. It carries the radii, velocities,
inventories, thermodynamic state and last predicted specific loss.
A fresh process reads those values and rebuilds the transfer workspace.
The joined profile, power and iteration files through substep eight
match the uninterrupted calculation byte for byte. The older fixed-grid
restart also reproduced its checkpoint and joined output after the two
drivers began sharing their inventory reader and writer.

```bash
bash test/verify_ion_dynamics.sh "$OUT/check"
bash test/verify_ion_dynamics.sh "$OUT/rebuild" "$IV" "$TABLES"
```

Each Julia process used one CPU thread and single-threaded BLAS. The
five coarsest runs together took 146 s. Separate 32- and 64-part runs
took 124 and 182 s. The two line comparisons took 71 and 220 s for
8 and 44 substeps. These are process times including compilation and
output on a shared machine with overlapping trials. Peak resident
memory stayed below 1.62 GB per process. The [compressed archive](archive.sha256)
holds the full shell and iteration records. All times, lengths, speeds,
energies, luminosities and number densities in the tables use cgs units.
