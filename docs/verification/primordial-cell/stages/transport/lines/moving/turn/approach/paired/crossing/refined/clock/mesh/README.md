# Does the Lyman–Werner band determine the cost on finer grids?

The [energy analysis](work/README.md) compares neighboring mass
intervals, tests eight-way refinement and follows the two bounded
van Leer grids through the next time bracket.

The [van Leer comparison](limiter/README.md) tests how much the
initial reconstruction influences velocities, pressure and H₂ on
the same mass intervals around 100,000 s.

The [200,000 s comparison](density/README.md) follows these runs into
the front and distinguishes differences in compression timing from
differences in pressure at comparable mean density.

**No isolated LW failure appeared in 1,008 Newton corrections across
the three refined grids.** The LW energy equation led 264 times. In
every case another equation or the momentum test still exceeded 10⁻⁸.
The adjacent 0.7551–11.2 eV group led the final correction in all 127
coupling passes that needed one. A looser LW acceptance test alone
would have saved no corrections along these paths. This counts recorded
iterates and cannot predict the cost of a different iteration sequence.

[Summary](results/summary.csv) · [Limiting equations](results/ranking.csv) ·
[Shell budgets](results/heating.csv) · [Time brackets](results/bracket.csv) ·
[Differences](results/comparison.csv) · [Remap](results/remap.csv)

## Early interval from Run 69 checkpoint 260

Each run uses the 0.10 limit on mechanical work and state changes
from the [time study](../README.md), with the original target
280078.94998916204 s. This archive ends at the **first accepted step
at or after 100,000 s** on each grid. The target was never shortened
to force a common sample. The four trajectories are independent and
the 100-shell control is reused from the time study.

| Grid | Time bracket (s) | Steps | Corrections | LW largest | LW alone | Maximum cumulative direct loss |
|---|---:|---:|---:|---:|---:|---:|
| 100 | 99,512–101,214 | 39 | 317 | 85 | 0 | 2.23 × 10⁻⁹ |
| 115 flat | 99,723–101,284 | 43 | 348 | 94 | 0 | 1.51 × 10⁻⁹ |
| 115 T | 98,589–100,220 | 39 | 318 | 82 | 0 | 1.35 × 10⁻⁹ |
| 145 T | 98,855–100,314 | 42 | 342 | 88 | 0 | 1.10 × 10⁻⁹ |

Loss counts hydrogen nuclei removed from H₂ by direct LW destruction
as a fraction of all hydrogen nuclei per shell. The maximum summed
loss counting only endpoints at 10–10,000 K is below 2.70 × 10⁻¹¹.
Hotter states exceed the tested shielding range. Gross absorption in
the cool region reached 37 times the thermal scale. Absolute **net**
LW heating per step with both endpoints in range was below
2.59 × 10⁻¹¹ of the initial shell PV. Keep the paired emission and
absorption terms coupled. These diagnostics cannot validate an
approximation under stellar illumination.

The [one retry](results/retries.csv) in the flat case had a 0.1082
pressure change, above 0.10. Bisection passed with 0.0504. All 13
above-tolerance observations from this retry are separate from the
accepted count. None was limited by LW alone.

## What changing the grid alters

Original parents 11–25 bracket the limiting shells 14–22 of the time
study with three neighbours on each side. Each parent is split into
two or four equal radial widths once, before evolution. The innermost
shell begins at r = 0. The static halo, imposed outer velocity, six
continuum groups, separate H₂ line exchange, finite chemistry and
other [component limitations](../README.md) are unchanged. In particular
the trials start with zero H⁻ and H₂⁺, omit convection and turbulence
and do not represent a continuous evolution from z = 19.

The [first attempt](results/failures.csv) reconstructed specific gas
energy with a limited slope at fixed composition per gram. That slope
includes changes in chemical binding. It produced 9 and 14 outward
temperature increases through parent 25, up to 142 and 475 K. The
He⁺⁺ equation still failed after 64 corrections. Halving the first
step on the 115-shell grid also failed. Only completed failures are
archived. Both tests were interrupted before accepting a state.

The [revised construction](results/initial.csv) limits density and
temperature slopes using the smaller same-sign neighbour gradient,
or zero at an extremum. Evaluate at volume centroids, centering density
in volume and temperature in mass. At unchanged abundances per gram
evaluate the equation of state including the new columns, subtract
the parent mean specific energy defect and invert again. The
factor-of-two temperature bracket must enclose the target or the
experiment fails. Bisection ends at adjacent floating point numbers.
The flat control holds density and specific energy constant in each
parent. None of these three starts has a temperature inversion through
parent 25. Continuum energy density stays constant per parent and
luminosity is linear in volume.

Velocity varies linearly in mass between the original faces. This
preserves the trapezoidal radial momentum. For parent mass M, endpoint
velocity difference Δu and child mass fractions w, subdivision changes
the trapezoidal kinetic energy by −M Δu² (1 − Σw³)/12. This is a real
change in the discrete starting energy. No compensating heat was added.
It totals −2.97, −3.02 and −3.78 × 10³⁹ erg for flat, 115 T and 145 T.
The largest local magnitude is 0.470% of the parent PV. Relative mass,
volume, gas energy and momentum defects are below 6.3 × 10⁻¹⁶. Energy
uses the larger of absolute parent energy and PV, momentum uses mass
times the larger endpoint speed. The check allows 64 machine epsilons
for reconstruction and summation, including the kinetic identity.

### Spatial uncertainty

Combine children over the original mass interval. Average pressure
by volume, temperature and H₂ by mass, use total mass divided by total
volume for density and take radius and velocity at the common outer
face. Comparing the two T grids immediately after 100,000 s gives
8.12% pressure difference in parent 12, 0.00664 absolute H₂ fraction
difference in parent 18 and 502 m/s velocity difference on face 20.
Across all four pairs of samples bracketing the requested time these
differences span 3.11–12.27%, 0.00077–0.01334 and 412–600 m/s respectively.
Relative differences use the right grid's later value throughout.
These are sampled differences, not mathematical bounds. Pressure
sensitivity decreases from the 23.5% maximum between 100 and 115 T.
H₂ sensitivity increases from 0.00504. Spatial convergence remains
unresolved. Each mesh also chooses different timesteps.

## Reproduction

From the verification checkout use one core. The first command checks
hashes, extracts the archives, reconstructs the balances, compares all
tables and produces lossless Float64 profiles. The second serves them
on loopback. The third also rebuilds each start and repeats the
transition across 100,000 s with the original driver and solver from
Git. Use the pinned Julia environment and molecular data described
in the [parent study](../README.md).

The archived checks passed on Julia 1.12.6 with 711 assertions for
flat and 1,599 for the two T grids. New processes loaded the preceding
checkpoints. Step 43 (flat), 39 (115 T) and 42 (145 T) reproduced
the stored state, line powers, clock and the per-step diagnostic
tables exactly. The two T tests share one process and construct
separate solver workspaces.

```sh
bash test/verify_ion_mesh.sh /tmp/mesh-review
bin/titan explore --cloud-mesh /tmp/mesh-review/view
bash test/verify_ion_mesh.sh /tmp/mesh-cold "$IV" "$TABLES"
```

For a fresh trajectory from the initial profile, use the corresponding
extracted driver from the last command. Set DRIVER to flat-driver for
the flat case and thermal-driver for the T cases. Use PARTS and LINEAR
equal to 2 false, 2 true or 4 true respectively. The control is the
parent study's level2. Run each simulation separately with the one-thread
settings exported by the verification script.

```sh
seed=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early260/leg
boundary=docs/verification/primordial-cell/stages/dynamics
julia --startup-file=no --compiled-modules=existing -O1 -t1 \
  --project=/tmp/mesh-cold/solver "/tmp/mesh-cold/$DRIVER/test/ion_mesh.jl" \
  "$seed" "$boundary" "$TABLES" "$NEW_OUT" "$PARTS" "$LINEAR" 0.1 280078.94998916204
```

The viewer reports actual sample times. Select a fine shell to probe
its enclosed mass midpoint on all grids. Each curve shows the native
shell containing that mass. Outer-face quantities can therefore refer
to different faces. Use the parent averages above for comparisons at
matching boundaries. In this saved prefix the control extends through
the full interval while the refined histories end earlier.
