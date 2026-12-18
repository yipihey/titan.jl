# Science workflow verification

## Continuous ABN02 runs from z = 19

The calculations have reached the first candidate protostellar surface
and early accretion. The stellar endpoint remains open. Follow a single
run ID for a physical history. Every changed solver option in a replay
starts a separate comparison.

The [independent 101-shell calculation through step 1024](accretion-cost/README.md)
measures mass inflow at fixed radii against Run 99 over 6.92 days.
The same checkpoints test faster H₂ population iteration, timed
restarts and the effect of the Julia package image on reproducibility.
The [light travel tests](accretion-cost/ionization/angular/delay/README.md)
trace the escaping infrared flux through the collapse history.
The [pulse and compression tests](accretion-cost/ionization/angular/delay/memory/README.md)
show why good agreement on smooth radiation alone can be misleading.
The [radiation restart](accretion-cost/ionization/angular/delay/memory/window/README.md)
reproduces all tested face fluxes on the prescribed history and
measures the storage and reconstruction cost.

At the Run 99 mass crossing the [molecular-ion inventory](infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/through1308/mass/ions/README.md)
fails the trace assumption. [Finite-rate tests](infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/through1308/mass/ions/finite/README.md)
measure the force sensitivity and identify missing H₂⁺ radiation.
The [boundary replay](infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/through1308/mass/edge/README.md)
measures outward net radiation through the CMB. An [independent start](infrared-recovery/cloud/nested/README.md)
checks the gas and IR background through step 1024.

| Run | Solver | What the data establish |
|---|---|---|
| 96 | `6607545c` | [Surface motion and gas inflow](z19-wide/three-body/hd-cycle/join/intersection/results/start/continuous/accretion/README.md) after the first flag. The [LW response](lw-predictor/control/accretion/README.md) separates photodissociation from continuum heating. |
| 97 | `82909445` | [Dissociation with 302 molecular levels](z19-wide/three-body/hd-cycle/join/intersection/results/start/continuous/spectrum/README.md) compared at equal density and molecular fraction against Run 96. |
| 98 | `c65077b5` | [Independent start](infrared-recovery/cloud/README.md) with the Run 97 physical inputs, IR reconstruction and thermal recovery. [Matched collapse and solver costs](infrared-recovery/cloud/infall/README.md) through 10¹⁸ cm⁻³. |

The [Run 98 precision tests](infrared-recovery/cloud/transfer/precision/ledger/retry/span/README.md)
compare 17 accepted timesteps at identical clocks. The experimental
[Run 99 branch](infrared-recovery/cloud/transfer/precision/ledger/retry/span/branch/README.md)
starts at Run 98 step 1059 with compensated radiation and density
storage. It measures signed surface radiation against the CMB and
identifies the helium ionization error behind the retry at step 1091.

The [Run 99 history through step 1131](infrared-recovery/cloud/transfer/precision/ledger/storage/run99/README.md)
separates gas accretion from the change in mass when the detected
surface crosses a grid face. [Gas energy and isotope transport](infrared-recovery/cloud/transfer/precision/ledger/storage/README.md)
traces the growth in energy discrepancies on shorter timesteps and
tests two changes to the arithmetic in offline replays.

The [turbulent speed at step 1104](infrared-recovery/cloud/transfer/precision/ledger/storage/run99/convection/README.md)
reaches zero at one face. Seven replays compare time resolution and
heat transport there, including two predictions from prior speeds.
The [next 54 steps](infrared-recovery/cloud/transfer/precision/ledger/storage/run99/later/README.md)
test those predictions and trace the later retries to H₂ abundance
and infall velocity.

The [shock benchmark](infrared-recovery/cloud/transfer/precision/ledger/storage/run99/shock/README.md)
checks the viscous energy balance and the resolution of a spherical shock
on subdivisions of the inner cloud grid.
The [101 and 202 shell starts](infrared-recovery/cloud/nested/README.md)
match the pressure fit at a common radius and refine the central sphere.
The [cold shell on the finer grid](infrared-recovery/cloud/nested/pulse/README.md)
shows how convection and H₂ exchange behave as the gas crosses 54.5 K.
The [local radiation test](infrared-recovery/cloud/nested/pulse/absorption/README.md)
estimates how much of an equilibrium change the parcel could sustain.
The [radiation boundary and retry audit](infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/README.md)
compares incident and net flux and traces the cost of step 1197.
The [second continuum correction](infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/correction/README.md)
avoids two retries in isolated replays. A local IR flux discrepancy
persists under time refinement.
The [20-step comparison](infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/correction/interval/README.md)
tests the correction with and without forced intermediate clocks.
The [Run 99 archive through 1308](infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/through1308/README.md)
continues the original solver through the later retries.
The [0.01 solar mass crossing](infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/through1308/mass/README.md)
occurs at a fixed surface radius.

For the recurring short steps in Run 96, see the [infrared cycle](infrared-recovery/cycle/README.md)
and the [first recovery test](infrared-recovery/README.md). The
[exterior transport check](infrared-recovery/cycle/boundary/README.md)
traces the outgoing radiation at fixed physical times. Check
[known gaps](../MISSING_PHYSICS.md) before drawing conclusions about
stellar irradiation. The linked reports include solver hashes and
commands. The verification checkout contains the analysis tools and
can differ from the simulation source.

## Earlier experiments

The [cloud chemistry study](lw-predictor/origin/chemistry/README.md)
compares three time resolutions with three adaptive schedules and
reconstructs the charge balance. Run `bin/titan explore --cloud-chemistry`
to inspect the central histories and final shells.

The [LW refinement study](lw-predictor/origin/refine/README.md) separates
LW stalls from loss of precision in the IR surface flux. It compares
strict and guarded controls and replays a cold checkpoint.

The [original z = 19 LW test](lw-predictor/origin/README.md) finds a
regime where LW alone prevents convergence. It compares the existing
guard at matched times, repeats a cold restart and tests a bright pulse.

The [LW and inner motion study](primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh/work/wave/reconstruction/motion/README.md)
compares four remaps through 100,000 s and checks which Newton corrections
could end earlier by relaxing the LW energy equation alone.

The [pressure and H₂ reconstruction study](primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh/work/wave/reconstruction/README.md)
compares twelve equal-duration starts, checks the graded inner grid
and follows the original fine mesh through 100,000 seconds.

The [inner velocity trace](primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh/work/wave/README.md)
compares the first ten moving faces through 80,000 seconds across
six grids and tests the initialization of a graded grid.

The [energy comparison](primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh/work/README.md)
follows pressure work and viscous heating across the compression front.
It includes the first 205-shell tests and the mass range explorer.

The [four-grid endpoint](primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh/density/endpoint/fine/README.md)
checks all 8,820 Newton corrections for an LW bottleneck, replays
the line search and compares pressure and H₂ at matching densities.

The [initial pressure comparison](primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh/density/endpoint/arrival/README.md)
tests a bounded van Leer slope in the moving grid, compares five
initializations over the same duration and checks the H₂ and HD
reaction totals against the stored shell abundances.

The [LW cost study](primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/reuse/README.md)
tests a cheaper Newton iteration in the moving cloud, including a
separate pulse that destroys 7.2% of the outer shell's H₂.

The [finite molecular ion calculation](primordial-cell/README.md)
compares the central pressure force at 14 clocks, tests the response
to a sudden change in illumination and checks the chemical potentials
against the gas free energy. All are local tests of the cloud physics.

The [Run 66 archive](z19-ion-secant/characteristics/coupled/restart/README.md)
follows the z = 19 cloud with time-dependent infrared transport.
The [step 180 analysis](z19-ion-secant/characteristics/coupled/restart/through180/README.md)
links the checkpoints, energy and chemistry tables and explorer
tests. The cloud is undergoing three-body H₂ formation. The
[comparison with the ABN02 red curve](z19-ion-secant/characteristics/coupled/restart/continuation/README.md)
shows an unresolved difference in collapse time and temperature.
The [solver comparison at fixed times](z19-ion-secant/characteristics/coupled/restart/through170/schedule/README.md)
and the [brighter LW field test](z19-ion-secant/characteristics/coupled/restart/through180/response/README.md)
are independent numerical experiments.

The [red dotted profile](red/README.md) and [startup comparison](red/density/matched/README.md)
follow an independent ABN02 start nine Myr after the z = 19 output.
The [coupled energy audit](h2/exchange/cia/README.md) verifies the
line and continuum split in both clouds with collision-induced absorption.

The [cloud H₂ energy audit](h2/exchange/README.md) checks the six radiation
groups, line heating and escape, and convection in the fitted z = 19 cloud.

The [ABN02 convection investigation](cloud-convection.md) separates
the initial density inversion, parcel response, cold chemistry and a
solver stall. It links the measured histories and reproduction tests.

The [low-temperature hydrogen tests](cold-hydrogen/README.md) quantify
threshold integration error and sensitivity to the unresolved spectrum
in the first radiation group.

The [z = 19 spectral cloud](continuum/gain/coupled/long/README.md)
records inputs, accepted checkpoints and force diagnostics for
an earlier collapse study. Its time and step limits are computational
budgets. The [thin-flux measurements](continuum/freefall/contraction/trace/flux/mask/scale/closure/README.md)
quantify an unresolved weak-band error. The
[mixing comparison](continuum/freefall/heating/mixing/README.md)
separates H₂ transport from chemistry. Both studies include independent
diagnostic replays. None of those replays continues the spectral cloud.

The [late-state follow-up](late/README.md) identifies a large gravity
work discrepancy at step 6400 and compares the code variants on equal
timesteps. Consult it before interpreting accretion results.

The [H₂ comparison](h2/README.md) distinguishes the analytic exchange
from the recovered line transport calculation. The [collider and explorer
check](h2/iterated/README.md) reproduces the three independent H₂ profiles
with the original external tables. The [controller checks](controller/README.md)
cover minimum timesteps, fixed-step accuracy and measured memory. The
[fixed-face checks](grid/README.md) cover radius constraints during Newton
steps and the treatment of historical offsets on restart. The
[explorer audit](explorer/README.md) checks recorded fields against
checkpoints and measures cancellation in stellar momentum balance.

## What is ready

Use the refactored baseline for development and controlled early collapse
experiments. The experimental solver is a separate research candidate for
late stellar evolution. Keep its results labelled by revision. Neither
branch has established numerical convergence of the accreting star or its
final mass.

The baseline started from b2dc1a5. The separate experimental branch ports
the local changes in the four numerical files and Explorer captured on
12 December. It includes altered reaction terms, composition constraints,
Newton acceptance logic and step control. The two branches intentionally
differ. Compare the port against its own original implementation.

## Repeatability

Tests used Julia 1.12.6 on Apple silicon. Each comparison below used the
same state and recipe. HDF5 comparisons used h5diff on datasets and
attributes.

- The log-grid initial state and first accepted step on the baseline
  matched the original committed solver. The first step took 2e6 seconds
  of physical time and nine Newton iterations.
- On the experimental branch, one step from both the cloud and the massive
  fixture matched the captured experimental implementation. The latter
  accepted a 1.3464664117332213e9 s step with 23 Newton iterations. A
  separate run of the original committed solver at that state was stopped
  after over seven minutes without an accepted step. This is an unresolved
  robustness case. Different compilation modes and thread counts preclude
  a speed comparison.
- The original experimental calculation from the massive fixture also
  reached 8.141112942049492e12 s with identical physical arrays at relative
  error tolerances 0.02, 0.01 and 0.005. The same time cap bound all three
  steps. This does not measure temporal order.

The production suite passed all 176 assertions on each branch. D2 used 50
accepted steps and six zones, with a fresh workspace on restart. D4
measured orders 2.067 and 2.097. D1 includes special handling of
Fischer–Burmeister corners, viscosity switches and cancellation-prone
ionization-front rows. The unmodified finite difference test does not
pass every nonsmooth row. Consult test/test_production_gates.jl before
interpreting the gate count.

Also passed on the baseline were 12,309 solver and microphysics regression
assertions, 262 rate and coupling assertions and 525 Explorer assertions.
Those three suites and the baseline production checks predate the energy
ledger correction below. Both branches passed 57 smoke assertions after
the correction. The experimental production checks also include it.
Four Python supervisor tests passed on the baseline. The final managed
continuation test passed all eight assertions. The 12-zone split run
reproduced the uninterrupted state, diagnostics, energy history and
Explorer profile bytes, removed a stale solver entry and preserved the
original checkpoint. Its first relative energy imbalance was 6.58e-13.
The full Julia suite
and hosted CI remain unverified.

## What the stellar radii measure

For the massive fixture at step 6400 the shared diagnostics give the
following estimates. These use different faces of a single saved state.

| Surface | Radius in solar radii | Enclosed mass in solar masses |
|---|---:|---:|
| Contiguous Mach below 0.1 | 201.210 | 158.6913 |
| Eulerian accreting surface | 535.574 | 158.6954 |
| Accretion shock | 684.088 | 158.6967 |
| Rosseland photosphere | 1820.883 | — |

Use `bin/titan replay massive --out runs/surfaces --steps 0` to inspect
these quantities without advancing. The previous CSV and Explorer
conventions can be compared using R_surface and R_hydrostatic.

## Early collapse study

For the historical run, use revision 1f812bb with the [recorded environment](abn02-manifest.toml)
copied to the project root as Manifest.toml, then run the following commands.

```sh
bin/titan setup
JULIA_NUM_THREADS=1 bin/titan study --out runs/early --until 5e8 --steps 24
```

[Input fingerprints](abn02-early.toml) and [measured endpoints](abn02-early.csv)
are included. All 79 recorded hashes were checked. The historical metadata
includes a generated fe_lte HDF5 table from an unrelated test. Coupled
primordial kinetics bypass this table. Its absence in a fresh checkout
changes the file list. New study archives omit it and include the launcher.
Use the current baseline for corrected energy accounting.

The seven runs varied one axis at a time. Each reached the
same time, in 12 steps except adaptive ALE which took 13. The central
temperature was about 252.934 K. The 100 versus 400 zone fixed-grid
temperature difference was 2.4e-10 relative. The corresponding Mach-based
radius differed by 4.50%. At 100 zones the adaptive versus fixed-grid
radius differed by 12.40%. The surface estimator reported no protostar in
any case. The reported radii therefore characterize the slow cloud.
The three fixed-grid tolerance cases had the same timestep history.

## Energy accounting

The early study exposed a missing advective radiation term at the outer
inflow boundary. The total incident radiation density is a T⁴ for an
incoming bath. On reversal the advected density is the sum of the
outermost zone's group energies. Using the grid-relative flux in the
ledger changed the first 100-zone step's relative imbalance from
9.39354e-9 to 2.99785e-13. The state was identical. This fixes the
accounting only. The archived study was computed before the correction,
and its endpoint CSV contains total energy, not the erroneous imbalance.
Do not use old conservation.csv files to assess inflow runs. The ledger
still uses E/3 for boundary radiation pressure, so departures from the
isotropic limit merit an independent check.

## Remaining scientific work

Repeat the resolution study through formation and contraction. Vary the
timestep enough to obtain distinct histories and compare at matched
physical times. Investigate the fixed-grid central face drift in the
[fixture notes](../../test/fixtures/abn02/README.md). Validate the heavy
network against independent rates or trajectories and add separate
breakout and pair-instability fixtures when available.
