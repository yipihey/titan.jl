# Eulerian gravitational work experiment

The [step 6400 audit](../late/README.md) found that the change in
gravitational potential energy associated with the mass flux and the
work of the gravitational force did not cancel. The discrepancy was
concentrated in the slow, pressure-supported stellar interior.

This branch tests an opt-in correction to the gas energy equation.
The existing momentum equation, pressure gradient, gravity, radiation
force and van Leer mass flux remain unchanged. The new term vanishes
for a stationary grid with no flow. It can add or remove internal energy
in moving gas. This choice preserves a stationary discrete solution and
makes the local thermal response an important part of validation.

## Discrete model

For a fixed grid let D[k] be the mass of cell k, m[j] the mass interior
to face j, M[j] the half sum of adjacent cell masses and phi[j] the
nodal potential from self gravity and the static halo. Endpoints have
only one half mass. Write U = sum(M phi), as in EnergyLedger.

The derivative q[k] of U with respect to D[k] contains the endpoint
average of phi and the self-gravity contribution of every exterior
node. Subtraction across interior face j cancels all but one term.

```text
q[j] - q[j-1] = (phi[j+1] - phi[j-1])/2 + G M[j]/r[j]
q[n]          = (phi[n] + phi[n+1])/2 - G D[n]/(2 r[n+1])
```

For positive outward flux F[j], continuity gives dD[k]/dt = F[k] − F[k+1].
The contribution to dU/dt is F[j] times the jump in q. Gravitational
power in momentum is −M[j] u[j] g[j] with g positive inward. Add their
signed sum to the thermal **residual**. This subtracts the mismatch
from the internal energy evolution. The two adjacent cells share it
in proportion to their masses, giving the same specific power on both
sides. The interior stencil remains local and participates in automatic
differentiation. At the outer edge the ledger carries F[n+1] q[n] as
a boundary flux. There is no interior correction on the inflow face.

At fixed radii U is quadratic in cell masses. The original tests below
used the spatial correction alone. Their midpoint quadrature integrates
the derivative exactly for a single centered step. Their BDF2 and
backward Euler stages can retain a time integration defect.
The correction does not guarantee entropy stability or fully resolved
temperature and abundance profiles near a shock.

## Discrete time increment

The experimental compatible work option now includes the binding
energy increment in the implicit gas equation. At fixed radii write
Q for the quadratic part of U. Each shell contributes its two half
weights, exactly as in the energy ledger. For a state increment d,

```text
Q[k](d) = −(G/2) dD[k] (dm[k]/r[k] + dm[k+1]/r[k+1])
```

Here D is shell mass and m is enclosed mass at a face. Omit the
central self term. The static halo is linear in the gas masses. It
contributes to the force and flux work but has no quadratic increment.

For a stage from x to y, the work evaluated with the gradient at
x + θ(y−x) falls short of U(y)−U(x) by (1−2θ)Q(y−x), a signed
quantity. Add this amount divided by stage duration to the thermal
residual in each shell. It vanishes for the centered stage.

For BDF2 the old state is the extrapolation x = (1+B)s − B a of
the TR endpoint s and the start a. Its binding energy differs from
the extrapolated binding energy by B(1+B)Q(s−a). Include this in
the same per-shell history vector as the kinetic correction. Together
the two terms give B Q(y−a) − (1+B) Q(y−s). For a smooth solution the
second-order terms cancel since B = (1+B)(1−γ)². The correction thus
preserves second-order consistency. No energy is redistributed after
acceptance. Errors in mass conservation, enclosed mass constraints
and the other residuals can still appear in the total energy ledger.

The independent potential test differentiates the entire discrete
binding energy on a nonuniform grid with and without a static halo.
The coupled tests cover the nonzero-increment Jacobian and closed
spheres in compression, expansion and equilibrium for both time
integrators. Run them with `bin/titan test gravity`.

## Reproduction

The switch defaults to false, including for older configuration files.
Use a dynamic spherical Eulerian model with Newtonian gravity, regular
centre, zero point mass and a wall or prescribed inflow at the exterior.
The static halo is optional. Other grid modes, hydrostatic-only solves
and relativistic gravity are outside the scope of this experiment.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
bin/titan setup
bin/titan test gravity
bin/titan refine massive --span 65536 --compatible-gravity-work --out runs/gravity
```

For a paired control use a fresh directory and omit the flag.
Use `cloud` with a span of 1048576 s for the early collapse control. The Julia
entry point used here is shown below. It starts a new lineage and changes
only the work option in the configuration read from the fixture.

```sh
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. \
  scripts/refine.jl runs/gravity-direct massive 65536 true
```

Inspect the full energy imbalance in energy.csv. The column gravity_gap
still measures the original mismatch between force work and potential
change. With the switch enabled its cancellation occurs inside the gas
equation. The column remainder subtracts the raw gap again and therefore
cannot serve as a closure metric in this mode.

## Pressure support and shock tests

The [test suite](../../../test/test_gravity_work.jl) uses an ideal gas
with neither radiation nor convection to isolate the hydro response.

- At 24 zones a pressure profile built from the discrete stationary
  momentum equation stayed within 7.20e-10 cm/s of rest after twenty
  centered 10 s steps.
- For an independent check, a continuum sphere with density proportional
  to sin(x)/x and pressure proportional to density squared was truncated
  inside a fixed wall at 80% of its zero-density radius. Initial shell
  masses use the analytic integral. Each mesh was evolved independently
  for 100 s. Mass-weighted RMS velocity in cm/s was as follows.

| Zones | Original | Compatible work |
|---:|---:|---:|
| 24 | 189.986 | 189.982 |
| 48 | 48.5753 | 48.5749 |
| 96 | 12.2101 | 12.2100 |

Doubling resolution reduced the spurious motion by nearly four in both
cases. The prototype preserves the observed order of the pressure
balance. It has little effect on hydrostatic drift at fixed resolution.

| Closed sphere, 10 s | Original relative imbalance | Compatible work |
|---|---:|---:|
| Compression | 2.113e-7 | 7.019e-16 |
| Expansion | 9.900e-8 | 3.509e-16 |

The 100-zone spherical Noh shock used Newtonian gravity at low density.
The shock radius was 0.74% high and median shocked density 0.06% low.
Median temperature was 12.96% high, within the existing coarse-grid
benchmark tolerance. This is a weak-gravity shock test. It leaves
uncertainty near a strongly self-gravitating accretion shock.

The full directional derivative test gave maximum relative error
4.45e-9 with repeatable automatic derivatives. An [independent derivative
check](../../../test/test_gravity_operator.jl) differentiates the entire
discrete binding energy and checks interior transfers and both boundary
flow directions with and without an external halo.

## Paired stellar test

The saved 100-zone massive star was advanced by 65,536 s on revision
f78495a with Julia 1.12.6 on Apple silicon. Use the [pinned environment](../abn02-manifest.toml).
All 83 [file hashes](short-inputs.toml) were verified against the
revision and the manifest. Both sets used the same experimental
chemistry. The only configuration change was compatible_gravity_work.
All 14 steps reached their specified cap without fallback or rejection.

| Equal steps | Control imbalance / largest term | Prototype imbalance / largest term |
|---:|---:|---:|
| 1 | 0.460190 | 2.2952e-6 |
| 2 | 0.460193 | 2.3346e-6 |
| 4 | 0.460192 | 2.3549e-6 |

The largest signed term by magnitude was the boundary work, about
1.052e45 erg. The four-step absolute imbalance dropped from 4.839e44 erg
to 2.476e39 erg. This compares the full ledger in [control](short-false-energy.csv)
and [prototype](short-true-energy.csv). A small residual persists under
refinement. No energy was patched after acceptance.

The pressure-supported boundary stayed at face 38. In the [four-step
comparison](short.csv), the maximum velocity difference inside this
boundary was 0.091% of the control sound speed. Central temperature rose
by 10.05 K relative to the control at about 1.476e8 K. The maximum
temperature difference was in [zone 51](profile.csv) in cool supersonic
infall at about 5519 solar radii. The temperature there fell from
5088.78 K to 5067.39 K, a 0.42% change. Check the local thermal response
across mesh resolutions and the choice of how to share work between cells.
The power in profile.csv is instantaneous at the initial state.

Maximum cellwise relative temperature differences between two and four
steps were [6.66e-5 with the correction](short-true-changes.csv) and
[2.89e-11 in the control](short-false-changes.csv). The fixture was
evolved with the earlier equations. Turning on a new work term creates
a transient. Comparing this short restart cannot establish the long-term
stellar structure or the accuracy of the accretion history.

To regenerate the paired tables from two study directories, use

```sh
julia --project=. -t1 docs/verification/gravity/compare.jl runs/control runs/gravity runs/pair.csv
julia --project=. -t1 docs/verification/gravity/profile.jl runs/control runs/gravity runs/profile.csv
```

## Large-step limit

The 2³⁰ s trial using the earlier experiment's interval ran for over
eight minutes including compilation without an accepted step. It was
interrupted during the first-stage linear solve. To distinguish a
rejection from a slow compilation, the [instrumented replay](trace.py)
limits the controller to a single trial, retaining the original 25 Newton
iterations, error tolerances and advance equations. To repeat it from a
clean checkout with the pinned revision in local Git history, run

```sh
python3 docs/verification/gravity/trace.py runs/long-probe
(cd runs/long-probe && julia --startup-file=no --compiled-modules=existing \
  -O0 -t1 --project=. probe.jl 1)
```

Use the convergence status printed by the probe. It can exit normally
after a rejected trial. The study runner rejects unequal step histories.

The [trace](long-trace.txt) confirms that the first stage failed after
25 Newton iterations. The largest weighted residual fell only from
0.3333 to 0.3277, on HD in zone 84. The step correction fell to 2.82e-12,
so a small update would have been a misleading convergence criterion.
The reported retry dt is half the rejected interval. No time advanced.
The dominant row identifies where to inspect the residual. It does not
prove that HD caused the failure.

## Early collapse control

The [initial cloud](cloud-inputs.toml) was advanced for 1,048,576 s on
the same revision. The [paired runs](cloud.csv) also completed all
14 steps at the requested caps. With four equal steps the relative
imbalance dropped from 2.40e-5 to 6.43e-8. Maximum fractional temperature
change between branches at the endpoint was 1.38e-8. The cloud has no
protostar, so the Mach threshold here identifies slow gas.

## Decision

Keep the correction disabled by default. The focused tests passed 121
assertions. With the original defaults, the solver regression suite passed
12,309 assertions, production passed 176, smoke passed 73 and workflow
passed eight. Four Python supervisor tests also passed. The entire Julia
suite and hosted CI were not run.

Test the modified equations from earlier states, with adaptive timesteps
through contraction and several independently evolved spatial resolutions.
Compare per-zone thermal work, entropy, radiation flux and accretion-shock
structure before choosing a work distribution. Inspect the first-stage
line search by zone and compare it with the unmodified solver. Do not
infer a new valid timestep ceiling from these two trial intervals.

The [experimental force and heat partition](split.md) tests a different
distribution of the same spatial correction on cold inflow.
