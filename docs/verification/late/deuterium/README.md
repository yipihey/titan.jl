# Deuterium transport on the historical burning grid

The [joint isotope tests](transport/README.md) trace Newton acceptance
in the depleted shell, check the total mass flux of all 19 isotopes
and isolate a second error in helium-3.

[Integrated balances](totals.csv) · [D residuals](trace.csv) ·
[Interior faces](faces.csv) · [Matched profiles](profiles.csv) ·
[Error controller](controller.csv) · [Test results](unit.log)

**The original transport loses control of the deuterium balance near
a depleted shell.** In the 15-step replay with compatible gravity,
the star contains 5.593e23 mol more D than inflow and reactions predict.
This is 20.6% of the net amount burned during the interval.
The sum of the two stages' weighted D residuals in shell 27 accounts
for 5.593e23 mol. Reconstructing the isotope flux within the two
neighboring cell values reduces the signed discrepancy to −3.126e17 mol.
This comparison changes just the isotope reconstruction. The same
initial state, gravity, reaction network and tolerances apply throughout
the table.

| Actual steps | Target count | Original D gap / burnt | Bounded isotopes | All reconstructed fields |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | +6.30e−8 | −9.90e−9 | −8.25e−9 |
| 3 | 2 | +0.0387 | −2.35e−8 | −2.10e−8 |
| 7 | 4 | +0.227 | −6.11e−8 | −2.11e−8 |
| 15 | 8 | +0.206 | −1.15e−7 | −6.64e−8 |
| 16 | 16 | +0.196 | −1.39e−7 | −6.78e−8 |
| 32 | 32 | +0.170 | −1.44e−7 | −5.46e−8 |

The entries are fractions. The numerator is the change in D inventory
minus net D inflow minus the signed contribution of reactions. The
denominator is positive net nuclear destruction. At 32 steps the
sum of absolute per-step gaps divided by net destruction is 1.49e−7
for bounded isotopes and 8.06e−8 for all fields. The reduction survives
taking absolute values. Both variants eliminate all excursions of D
beyond the adjacent cell values at the measured quadrature points.
The single large step misses the failure entirely.

**Keep the change experimental.** On the 32-step grid, changing only
the isotopes changes the temperature profile by at most 0.319 K.
Applying the same rule to all van Leer faces changes it by up to
16,884 K. With the original reconstruction, going from 16 to 32 steps
changes temperatures by as much as 89,295 K in shell 2. Convergence
of the thermal profile remains unresolved. The isotope comparison
also leaves open whether the sum of mass fractions at a face is
preserved. A scalar bound alone cannot guarantee this. Check species
sums and the acceptance of individual equations in depleted zones
before changing production transport. A grid study needs a physical
remap and independent resolution of the burning layer.

## Gravity work and controller sensitivity

* `native` uses the historical settings. For its single step the
  potential changes by +6.17905e47 erg and force work contributes
  −5.90847e47 erg. Their sum agrees with the measured +2.70580e46 erg
  imbalance to 1.42e36 erg. This imbalance is about 1,901 times the
  entire nuclear heat release of 1.42300e43 erg. Shell 29 accounts
  for 78.46% of the d + p heating.
* `gravity` enables Titan's existing compatible gravity work.
  `finer` repeats that configuration for 16 and 32 targets.
  The one-step imbalance becomes −4.94e36 erg. The 32-step sum
  of absolute imbalances is 2.68e38 erg. Accounting for gravity
  matters even when an isotope balance appears satisfactory.
* `bounded` and `allfaces` start from `gravity`. The first changes
  just nuclear isotope faces. The second changes every call to
  `vanleer_face`, including density, energy, chemistry and radiation.
  At 32 steps the original, isotope-only and all-field variants take
  806, 802 and 809 GMRES iterations respectively.
* `paired` starts from `native` and tests the
  [factored isotope history and constant gas energy offset](../../infrared-recovery/cloud/transfer/precision/ledger/density/inventory/README.md).
  With an unchanged estimator, the offset affects its radiation
  weight through the absolute gas energy. For one step the estimate
  moves from 0.738176 to 0.730513 in group 2, shell 45. Across the
  26 accepted states in this trial the maximum difference from the
  original estimate on the same state is 0.01751. Inserting just
  the constant into the original estimator reproduces the shifted
  estimates within 1.12e−15.
* `combined` adds compatible gravity to `paired` and restores the
  reference in the error estimator. Its estimates match the ordinary
  estimator exactly on those saved states. Neither change prevents
  negative D face values. All 300 accepted steps across these trials
  used TR-BDF2 with zero recorded Newton or error retries.

## Why a positive abundance can give a negative flux state

At an inward moving face the old reconstruction extrapolates the donor
cell mean by a harmonic mean of the adjacent slopes. If the upstream
slope is very steep, this tends to twice the slope between the donor
and receiver. On a uniform mesh the extrapolation distance is half
the distance between their centers. On an expanding mesh the inward
distance can be larger. The extrapolation can pass the receiver value
even with a monotone sequence of positive abundances.

At the first stage of substep 13 in the 15-step gravity replay, the
face between shells 27 and 28 has u = −1.0583e5 cm/s. The abundances
in shells 27, 28 and 29 at the stage quadrature point are
6.271e−18, 1.307e−7 and 7.168e−6 mol/g. Twice the donor-to-face distance
divided by the center separation is 1.12177. The reconstructed face
abundance is −1.252e−8 mol/g. Its product with the inward mass flux
transports D outward from an almost depleted shell. The large positive
residual in the receiving shell persists at acceptance. A negative face
state alone need not violate global conservation because both cells see
the same flux. The unsatisfied abundance equation is the direct evidence
of a conservation failure.

### Reconstruction under test

Use the same upwind cell k, its upstream neighbor u and downstream
neighbor d. Set a and b to the upstream and downstream slopes measured
in the same radial coordinate. Preserve donor values at extrema and
when the three-point stencil is unavailable. Otherwise set θ to the
fraction of the k-to-d center spacing between the donor center and
the face. Interpolate from qₖ to q_d with weight

    w = θ a / [θ a + (1 − θ) b]
    q_face = qₖ + w (q_d − qₖ)

For equal spacing θ = 1/2 and this is the original harmonic slope.
For equal slopes w = θ, giving exact interpolation of linear data.
When the slopes have the same sign, both w and its complement lie in
[0,1]. Each face has a single value for both neighboring balances.
This uses different one-sided slopes for a donor on an irregular grid.
It is a face reconstruction, without a new conserved cell profile.

[The implementation](../../../../test/graded_face.jl) divides the
smaller slope by the larger to avoid products spanning a wide range.
It evaluates the result starting from the closer endpoint in abundance
to preserve a small complement. The branch at equal weights selects
between algebraically equivalent expressions. No abundance floor is
added. [Tests](../../../../test/test_graded_face.jl) cover both flow
directions, uniform and irregular spacings, extrema, linear data,
reflection, signed values, extreme scales and the automatic derivatives.

## What the audits check

A fixed 100-shell historical state at step 2637 supplies the initial
conditions, controller and next proposal of 63,737.661441429984 s.
Each trial advances that same physical duration. The schedules request
1, 2, 4, 8, 16 or 32 equally spaced target times. If the controller
proposes less than the duration to a target and can reach it in two
equal halves, the comparison uses those halves. It never lengthens a
proposal. For this reason `n` counts targets, and `steps` counts actual
accepted steps. The first attempt at comparing a fixed number of steps
landed at different times. We excluded those pilot runs and required
equality of both clock words for every endpoint comparison.

* The nuclear check integrates dY/dt on both stages with shell mass,
  independently counts net D destruction from the heating of d + p
  and p + p, and compares the result with measured storage minus
  boundary inflow. Its two rate calculations share Titan's nuclear
  network. It tests accounting and coupling, without independently
  calibrating the rates. Mixing and interior advection telescope.
  The storage audit multiplies the saved density, binary64 volume
  and abundance in BigFloat before differencing. Negative face
  transport is the time integral of |mass flux| times the magnitude
  of a negative D face abundance. It measures a flux error scale.
  The signed isotope gap is measured separately.
* The shell check reassembles unweighted D residuals with the same
  arithmetic as the trial. The first stage uses its full TR-BDF2
  weight. A saved intermediate state is for diagnosis only and has
  no independent restart clock. The stages with negative D face
  values can be located directly in [the trace](trace.csv).
* The gravitational audit sums force times velocity and nodal mass
  on the interior faces. It independently differentiates the full
  discrete potential with respect to shell masses, including all
  exterior enclosed-mass terms. Multiplying the differences by the
  corresponding mass fluxes gives `transport`. For the fixed grid,
  the predicted change in potential is transport minus outward
  boundary work plus the TR-BDF2 quadratic storage term. The column
  `potential_gap` compares this prediction with the measured change.
  In the compatible runs the code already adds the spatial and
  temporal terms and accounts for the outer potential flux. The
  column `uncancelled` always gives force work plus change in
  potential *before* these corrections. It must not be subtracted
  a second time in those runs.
* The controller check records its largest radiation error and the
  result of changing only the energy zero on the same saved states.
  The original and modified estimators read the same temperatures,
  densities, abundances, velocities, radiation fields and pressures.
  We verify the instrumented original against Titan on every step.

### Scope

This is an isolated verification problem from the [regression
library](../../../../test/fixtures/abn02/README.md). It has a nonzero
stored inner radius of −0.704 cm and a historical H₂ flag but no
molecular level populations or line-table manifest. The first pilot
mistakenly assumed the flag was false and stopped before advancing.
The trials preserve the stored inputs, including Titan's warning
that there is no line transfer in this fixture. They cannot establish
the thermal history of a cloud that includes H₂ transfer. No new
result here is a continuation of the flagship simulation. Process-local
methods are absent from checkpoint configuration. Never resume their
outputs as production runs.

## Reproduction

Use this verification checkout at or after `8bf91a64`. For the
solver set D to a separate clean checkout of Titan at
`dba3c264a4d4c0e5c55654fb2b81c0bcdd3013af`. This is also where Julia
reads the [historical fixture](../../../../test/fixtures/abn02/README.md).
Use the same file in both trees. The analysis checks the SHA-256 digest.
The measurements used Julia 1.12.6 on Apple silicon, Python 3.12.7,
`h5dump` and one thread per process. Run the following Bash blocks from the
verification root, in order.

The first block uses the [saved endpoints and intermediate states](states.tar.xz)
and [raw stage and face data](budgets.tar.xz). It reproduces the
tables without Julia. The comparison checks the two-part clocks,
matching configurations, ledger identities, shell sums and D counts
inferred from heating. The allowance of 400 binary64 spacings in the
last comparison budgets one per shell, stage and reaction channel
for differing summation orders. It has no effect on the solver.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
a=docs/verification/late/deuterium
(cd "$a" && shasum -a 256 -c inputs.sha256)
u=$(mktemp -d)
for key in states budgets; do tar -xJf "$a/$key.tar.xz" -C "$u"; done
python3 -B test/check_burning_grid.py "$u" "$u/check"
for key in totals profiles controller faces trace; do cmp "$a/$key.csv" "$u/check/$key.csv"; done
```

The second block solves all grids again. To repeat just the inventory
measurements, skip the solver loops and set `v` to a fresh directory
containing only the unpacked states archive. Start at the call to
`check_burning_inventory.jl` after setting the Julia options and `jl`
array. The resulting five tables matched byte for byte when we
remeasured the archived states. Comparisons of fresh solutions across
platforms may require numerical comparison. Each trial also records
elapsed and compilation times, allocations and peak process memory
in `cost.csv`. The seven processes peaked at 2.92–3.52 GiB each
including Julia compilation. The solver timings exclude checkpoint I/O.

```bash
test "$(git -C "$D" rev-parse HEAD)" = dba3c264a4d4c0e5c55654fb2b81c0bcdd3013af
cmp "$D/test/fixtures/abn02/deuterium.h5" test/fixtures/abn02/deuterium.h5
export JULIA_NUM_THREADS=1 JULIA_CPU_THREADS=1 JULIA_NUM_GC_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --project="$D" --startup-file=no -t1 -e 'using Titan'
jl=(julia --project="$D" --startup-file=no --compiled-modules=existing -t1)
"${jl[@]}" test/test_graded_face.jl
v=$(mktemp -d)
for mode in native paired gravity combined; do
    "${jl[@]}" test/trial_burning_inventory.jl "$mode" deuterium "$v/$mode" 1 2 4 8
done
"${jl[@]}" test/trial_burning_inventory.jl gravity deuterium "$v/finer" 16 32
for mode in bounded allfaces; do
    "${jl[@]}" test/trial_burning_inventory.jl "$mode" deuterium "$v/$mode" 1 2 4 8 16 32
done
"${jl[@]}" test/check_burning_inventory.jl deuterium "$v" native paired gravity combined finer bounded allfaces
for mode in gravity bounded allfaces; do
    "${jl[@]}" test/burning_deuterium_rows.jl deuterium "$v/$mode" 8 "$v/$mode-rows.csv"
done
python3 -B test/check_burning_grid.py "$v" "$v/check"
for key in totals profiles controller faces trace; do cmp "$a/$key.csv" "$v/check/$key.csv"; done
```
