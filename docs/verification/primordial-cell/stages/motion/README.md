# Resolving a reversal of the central gas

**The central velocity can change sign several times between
two archived profiles.** In a controlled calculation of the two
innermost mass shells, the shared face switches from infall to
expansion, back to infall, then to expansion again in the final
2,484.72 s. Two smooth reconstructions of the imposed outer radius
give the same sequence. Across the final two temporal refinements
all six crossing times change by less than 7 s.

![Velocity in the last interval with three outer boundary histories](velocity.svg)

This result belongs to an isolated, driven system. It does not
establish how many reversals occurred in the original
[100-shell calculation](../../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/README.md)
or whether a hydrostatic core formed. The earlier [fixed-volume
test](../energy/README.md) replaced the pressure gradient on a
fixed grid. That instantaneous response cannot predict the
velocity of a moving mass surface after pressure work and gravity
have acted.

## What was evolved

Start at the [original step 279](../../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/support/summary.csv).
Keep the origin at zero. Follow the first two gas masses,
1.561764 × 10²⁷ and 1.819152 × 10²⁷ g, for 46,081.97 s to the
clock of 292. The shared face starts at 2.0871 × 10⁹ cm with
velocity −18,995.64 cm/s. Its position, velocity and both shell
densities, pressures, temperatures and molecular inventories
evolve together. The boundary faces have prescribed motion.

The archived state has no H⁻ or H₂⁺ storage. Initialize both to
zero once, exactly as in the [energy study](../energy/README.md).
Carry all 12 densities forward. For each proposed new volume V,
multiply the old densities by V_old/V before evaluating the implicit
reaction step. This makes the storage term for each species the
change in particle count divided by V and Δt. Use the same
elemental totals per gram and the original non-LTE EOS.
The calculated central fraction of H nuclei in H₂⁺ reaches
0.225 near the end. This large fraction is model dependent.
The [dissolution uncertainty](../../dissolution/README.md), missing
initial ion histories, kinetic and thermodynamic partition function
mismatch and high-temperature rate extrapolations remain.

Use backward Euler for the stiff chemical balances in this test.
Constrain each gas energy change by Δe = −p̄ Δ(1/ρ), with p̄ the
average of old and new pressures. The moving face satisfies

    r₁ − r₀ = Δt (u₁ + u₀)/2
    μ (u₁ − u₀)/Δt = A (p̄_left − p̄_right) − μ g
    μ = (m_left + m_right)/2
    A = (4π/3) (r₀² + r₀ r₁ + r₁²)
    g = G m_left/(r₀ r₁) + (4πG/3) ρ_DM (r₀ + r₁)/2.

Here A times displacement is the exact swept volume. Gravity
times displacement equals the change in specific potential at
the free face. All radii lie inside the uniform central extension
of the configured static halo. The two internal pressure work
terms cancel the pressure contribution to the kinetic energy
change. Thus the total gas, free-face kinetic and free-face
potential energy change equals the work supplied at the outer
boundary. The boundary drive owns the motion of the outer face.

The six radiation energy densities are interpolated in time and
volume-averaged over each moving shell from the archived Eulerian
profiles. Overlying columns use the same time interpolation outside
the imposed boundary and the calculated outer shell inside it.
Radiation enters the rates and atomic state. Radiation transport,
radiative heating and cooling, turbulent and viscous work, burning
and feedback on the exterior are absent in this experiment.
The reduced system has only one free mechanical mode. It can
sustain waves that would propagate into neighboring shells or damp
in the full cloud. No production physics or state was changed.

## Boundary and resolution tests

At each archived clock find the radius enclosing each original
cumulative mass by integrating the piecewise constant density in
spherical volume. Interpolate face velocity in radius. Use three
paths through the outer radii. Hermite interpolation uses all
the measured velocities. The cubic spline keeps the two end
velocities and imposes continuous acceleration at the interior
knots. Linear segments permit abrupt velocity changes.

| Outer path | Final speed (m/s, signed) | Max velocity difference from half as many substeps (m/s) | Peak absolute mean acceleration (cm/s²) | Final interval reversals |
|---|---:|---:|---:|---:|
| Hermite | +11.314 | 0.139 | 3.47 | 3 |
| Cubic spline | +10.925 | 0.112 | 2.83 | 3 |
| Linear | +66.351 | 0.966 | 40.52 | 5 |

The [summary](summary.csv) compares every common time, in cgs
units, between successive refinements. Each of the 13 intervals
is subdivided N times with N from 1 to 1,024 in powers of two.
At N = 32 and 64 the final Hermite velocities agree within
0.105 m/s, but their histories differ by up to 8.65 m/s.
At N = 512 and 1,024 the maximum discrepancy falls to
0.139 m/s. The last two refinements use at most 9.86 and 4.93 s
per substep. These comparisons measure sensitivity to resolution,
without assigning an error bound to the full calculation.

The [common clocks](endpoints.csv) include the archived radius and
interpolated speed for the same enclosed mass. Its final archived
speed is +8.38 m/s, compared with +10.82 m/s at the original
fixed radius. These locations differ by 4.70 × 10⁸ cm.
[Reversals](turns.csv) list strict sign changes, time brackets
in seconds from the preceding archived clock and linear estimates
within each bracket. For the last Hermite interval they occur at
369, 852 and 1,252 s. The spline gives 372, 843 and 1,216 s.
A converged endpoint speed alone is insufficient to diagnose this
motion. Test the full pressure and velocity histories at the same
enclosed mass in future coupled runs.

## Numerical checks and failures

* The first secant trial initially used a full explicit pressure
  kick. At step 285 this trial left the shell. Estimate the
  initial slope instead with a neighboring radius separated by
  √ε times the radius, the one-sided finite-difference scale.
  Every trial solves both chemical and energy systems. The iteration
  limit of 32 guards against a stalled secant solve. At most six
  evaluations were needed. The momentum check allows 256ε on
  the sum of both pressure magnitudes, gravity impulse and
  velocities to accommodate two 64ε chemical solves and subtraction.
* At 900 K a compression test stalled at a scaled energy defect
  of 1.58 × 10⁻¹⁴. Work can fall between adjacent representable
  increments in the presence of large binding energy. Form the
  work-adjusted energy target before differencing with the EOS.
  Retain the 64ε nonlinear tolerance. Independently check Δe plus
  work on the original energy scale, allowing for storage rounding.
* For each of 79,833 substeps check both masses, nuclei, charge,
  positive abundances, gross reaction flux errors, velocity, gravity,
  pressure work and the imposed radius. The independent spline uses
  second derivatives instead of the driver's velocity equations.
  Across all trials the sum of absolute energy mismatches divided
  by total absolute boundary work stays below 2.80 × 10⁻¹¹.
  Signed errors and boundary work in erg are recorded separately.

## Reproduction

Use Julia 1.12.6, the molecular inventory checkout at `c3cd690c`
as IV and the [assembled series and pinned cloud root](../../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/README.md#reproduction)
as a and Y. Run from the verification checkout. The first command
rechecks the [archive](trials.tar.xz) and regenerates all derived
tables and the figure. The second also runs the unit tests and
regenerates all three integrations in separate one-thread processes.

```bash
bash test/verify_ion_motion.sh "$a" "$Y" "$OUT/recorded"
bash test/verify_ion_motion.sh "$a" "$Y" "$OUT/rebuilt" "$IV"
```
