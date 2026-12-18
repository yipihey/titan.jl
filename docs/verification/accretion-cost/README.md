# Accretion through fixed spheres after the first protostellar surface

The [surface IR survey](background/README.md) checks the incident CMB,
escaping flux and light travel time across 2,202 saved states.
The [stepwise mass budget](surface/README.md) separates flow from
surface selection through step 1437 of Run 100.

The independent 101-shell collapse with compensated storage from
initialization reaches **0.18387 M☉ yr⁻¹** through 3.140 R☉ over a
6.922-day interval. At the same age, Run 99 gives **0.18385 M☉ yr⁻¹**.
The fixed sphere measures how quickly gas accumulates inside that radius.
The detected surface moves across cells and encloses different material.
Neither rate establishes the eventual stellar mass.

[First crossings](events.csv) · [Common times](common.csv) ·
[Profiles](profiles.csv) · [Accretion](accretion.csv) ·
[Mass accounting](balance.csv) · [Solver work](cost.csv) ·
[Archive](inputs.tar.xz) · [Checksums](inputs.sha256)

## Which history is continuous?

* `start` (Run 100) follows one independent [z = 19 initialization](../infrared-recovery/cloud/nested/README.md)
  with solver `d8a19c71` through step 1024. It stores density and
  radiation remainders from step zero. It has the same initial
  radius, mass, density, temperature, velocities, radiation moments,
  level populations and abundances as the older run.
* `parent` follows Run 98 (`c65077b5`) through step 1059.
* `branch` is the [Run 99 experiment](../infrared-recovery/cloud/transfer/precision/ledger/retry/span/branch/README.md)
  on that checkpoint. The handoff verifies the gas and radiation
  state, controller, history and new low words. From there it uses
  the same source, physical configuration and boundary as `start`.
  Its prior collapse used an older solver. None of its states enter
  the independent calculation.

Both starts first report a surface on step 576 at 6679 K. Their endpoint
times differ by 102.05 s within steps of length 8849 s. This cannot
resolve a physical shift in surface formation. Up to the first central
ρ/m_H above 10²² cm⁻³ both take 634 steps, 8772 accepted Newton
iterations and 3975 line transfers. Several numerical changes separate
the revisions, including storage, thermal correction and line transfer.
These runs alone cannot attribute a difference to one change.

## How much mass crosses each radius?

Use the TwoSum clocks from the Run 99 handoff and the independent step
1024. The intervening time is 598025.053134 s. The independent start
brackets the first clock with steps 848 and 849. The branch brackets the
second clock with 1235 and 1236. The widths are 1443.87 and 5353.12 s.
Linear interpolation applies to the reported observables only. No
interpolated state is input to the solver. The maximum central
temperature difference at the two clocks is 1.70 K. At the final clock
both have central ρ/m_H near 7.96 × 10²² cm⁻³ and H₂ escape power
1.9732 × 10³⁶ erg s⁻¹.

| Fixed radius (R☉) | Independent (M☉ yr⁻¹) | Branch (M☉ yr⁻¹) |
|---:|---:|---:|
| 1.117 | 0.11812 | 0.11812 |
| 1.873 | 0.17699 | 0.17698 |
| 3.140 | 0.18387 | 0.18385 |
| 4.066 | 0.17897 | 0.17896 |
| 5.264 | 0.17003 | 0.17003 |

For each fixed face, sum the densities including their low words times
the spherical volumes from the origin. Retain exact fractions of the
stored floating-point values through interpolation and subtraction.
Divide by elapsed seconds and use 31557600 s per year. The sensitivity
to choosing an adjacent endpoint is recorded as the sum of absolute
mass changes across both brackets. At 3.140 R☉ this spans 9.95 × 10⁻⁶
and 2.64 × 10⁻⁵ M☉ respectively. Both exceed the difference between
runs of 2.11 × 10⁻⁷ M☉. These spans describe sampling sensitivity,
without bounding substep fluctuations or spatial discretization error.

At the outer edge the inflow supplies 9.535797805 × 10⁻⁶ M☉. The
enclosed gas mass increases by that amount within 1.8 × 10⁻¹⁵ in
relative terms in both histories. This tests the net mass update with
the fixed outer boundary and reflecting origin. Local mass transport,
shock resolution and the binding of accreted gas require separate tests.

## Where does the cost diverge?

| Interval | Steps | Newton rejections | Time rejections | All GMRES | Outside accepted stages | Wall (s) |
|---|---:|---:|---:|---:|---:|---:|
| Parent 635–1059 | 425 | 85 | 0 | 34118 | 12029 | 16810 |
| Independent 635–849 | 215 | 0 | 2 | 9222 | 74 | 4903 |
| Branch 1060–1236 | 177 | 1 | 5 | 10733 | 688 | 5459 |
| Independent 849–1024 | 176 | 4 | 3 | 10773 | 767 | 5106 |

Cost windows count whole steps including any overlapping boundary
step in full. Step 849 appears in both independent rows. The first two
intervals span 149906 and 150879 seconds. The latter two span 602547
and 598395 seconds. Never add the overlapping rows. The accepted count
comes from the H₂ stage records. The remaining GMRES work may include
repeated stage attempts. Wall times include first-use and restart costs
and were sampled at different times on a shared machine.

Once both use the same solver the savings from avoiding the early
rejections are largely exhausted. The independent calculation advances
117 physical seconds per wall second here. If that rate persisted,
even one simulated year would take over three days. This local cost
motivates reducing work per transfer and tracking the evolution of
accepted timesteps. It cannot predict the cost in the stellar phase.

## What sets the timestep in Run 100?

The [three time resolutions](ionization/README.md) compare the gas,
accretion rate, escaping light and internal IR flux at the same ages.
The surface shows net outward flux in all six bands. The internal IR
flux near face 33 remains sensitive to the timestep.

An instrumented replay of 1022–1024 preserved all three checkpoints.
The [largest errors](peaks.csv) in H⁺ abundance and temperature
are in shell 19, between 1.873 and 2.425 R☉. Its H⁺ fraction increases
from 0.00722 to 0.01195 as the temperature rises from 10699 to
11411 K. The table reports normalized curvature from the TR-BDF2
estimator, with the existing weights, logarithmic offsets and time
tolerance of 0.0003125. The acceptance limit is 1.2.

| Step | H⁺ | Temperature | Largest IR | Largest LW |
|---|---:|---:|---:|---:|
| 1022 | **0.6001** | 0.4783 | 0.001478 | 0.00000124 |
| 1023 | **0.5466** | 0.4995 | 0.000881 | 0.00000137 |
| 1024 | 0.5493 | **0.5902** | 0.000554 | 0.00000173 |

Recomputing every term from the recorded triples recovers the solver
maximum and its initial and final values agree with the checkpoints.
Reducing the LW weight alone would leave this maximum unchanged on
every step. This tests the timestep controller only. Radiation can
still contribute substantially to linear and nonlinear work.

## Reusing work in H₂ population iteration

The [shell-by-shell comparison](wings/README.md) also skips continuum
bins that cannot affect the remaining line moments. It checks both
cloud grids and the accreting core, then replays three coupled steps.

Only the external intensity and the effective escape coefficient
enter statistical equilibrium. The population sweep now skips the
two additional moments J̄ and Λ* until it computes the final field.
Every line still propagates its incoming intensity through the wings.
The final sweep still evaluates the angular moments, signed excess,
continuum absorption and luminosity at every face.

A second saving applies to the existing unit-weight case. If both
extremes of the signed profile depth satisfy the Float64 unit criterion,
the sampled mean transmission q is one and the path weight w is one
half in every bin. The continuum depth c obeys |c| ≤ eps()/4. Thus
q + c w also rounds to one. Both opacity branches add exactly the
same Doppler quadrature weight to β. Sum it once in frequency order
per crossing, preserving the original signed opacity in the intensity
calculation. No new cutoff, frequency pruning or change in ALI
tolerance is involved.

[Paired transfer timings](operators.csv) · [Coupled steps](steps.csv)

| Frozen state | Frequency bins | Baseline median (s) | Trial median (s) | Reduction |
|---|---:|---:|---:|---:|
| Run 99 step 1059 | 371 | 2.800 | 2.692 | 3.86% |
| Independent step 1024 | 445 | 3.034 | 2.851 | 6.02% |

Each row uses four alternating pairs after warmup, 231 lines, 101
rays and three iterations. All eight pairs were faster. Each pair
agrees bit for bit on the populations, four angular moments, three
energy rates and all face luminosities. The populations also match
the stored checkpoint. Allocations are unchanged within each pair.

For a coupled test load only the revised formal solution in a fresh
process with the original solver. Starting at 1021, both replays
reproduce all three subsequent HDF5 states exactly. Step 1022 needs
an extra transfer because the workspace is new. It includes 76–77 s
of compilation. Excluding this step, the wall times are 62.47 and
59.90 s over 9349 physical seconds. Both include about 0.19 s of
compilation and use 120 GMRES iterations, 26 Newton iterations and
ten line transfers. Peak memory including startup was 3.08 and 3.29 GB.
The observed saving of 4.1% is a single comparison under shared load.
The result covers the operator change in isolation. The development
checkout also contains a separate experimental thermal correction
which is absent from this replay.

The candidate passed `bin/titan test` for smoke, h2, solver, production
and workflow, including 12726 solver checks and 518 production checks.
The separate `julia --project=. test/test_h2_reuse.jl "$LIT"` passed
64 checks with v1 tables. The two-step 12-zone Eulerian workflow
reached 5 × 10⁶ s. Building the fresh Julia package image for the
solver tests took 887 s and the compiler process reached at least
22 GB resident memory. This is a development cost. Neither the
package build nor the tests are part of the step timings above.

## Replay environment

The [profile samples](samples.csv) cover steps 1023 and 1024 of
the original solver after one restart step. Of 4248 recorded
stepper stacks, 1950 include the H₂ solver and 2018 include Newton.
Of the H₂ samples, 1122 cover population ray sweeps and 819 cover the
final diagnostic sweep. The profiler requested 10 ms intervals. These
counts are inclusive and depend on compiler inlining and sampling.
The in-memory sizes reported by Julia are 0.26 MB for the state,
21.25 MB for the Newton workspace and 2.09 MB for the line workspace.
They exclude compiled code, other workspaces and temporary arrays.

The first attempt to profile directly from the archived source failed
the exact state comparison at step 1022. Both the regular stepping call
and the profiling call reproduced 1022–1024 in the checkout that launched
the run. At verification time the two live calculations and both timed
replays mapped the same native Titan library. The profiler now records
the library digest when it observes a single file and saves the failed
state for comparison. A common source commit and Julia version alone
do not establish a bitwise identical restart.

The same profiling call with the same solver revision and Julia
flags reproduced the failure when launched from the archived source.
The [library log](images.csv) found one Titan native library for the
checkout and none for the archive. This isolates the loading context
as a reproducibility concern. It does not identify an individual
compiler operation. The [failed checkpoint comparison](divergence.csv)
finds no difference in clock, controller, IR history, temperature,
velocity, chemistry, isotopes, level populations or leading density
words. Density changes in 43 low words by at most 9.05 × 10⁻²⁴ g cm⁻³.
Maximum absolute changes are 1.54 × 10⁻²¹ erg cm⁻³ in radiation energy
and 2.22 × 10⁻¹⁶ erg cm⁻² s⁻¹ in radiation flux. These are one-step
measurements. Divergence over longer integrations remains unbounded.
Retain the production checkpoint. The archived-source replay fails
the exact gate and supplies no timing data for the comparison.

## Live monitoring

The updated explorer adds Run 100 while preserving the identities
of the previous 34 entries. The 101 in the directory name `cloud101`
is the number of shells. The Funnel catalog was checked separately.
The [mobile test](mobile.jsonl) used the same viewer on loopback
in a 375 × 812 Chromium viewport. It followed three consecutive frames
of Run 100 at steps 1065–1067, after the interval analyzed above.
At each update, the decoded binary profiles matched the full local
file prefix by SHA-256. The central temperature and timestep matched
the diagnostics exactly. The original plot data contain 133 Float32
fields per shell. Byte equality verifies that stored precision.

| Step | Total decoded bytes | Profile payload (bytes) | Frame index (bytes) | Performance history (bytes) |
|---:|---:|---:|---:|---:|
| 1065 | 57278312 | 12816817 | 493934 | 56919 |
| 1066 | 57332044 | 32174 | 745 | 126 |
| 1067 | 57385776 | 32165 | 744 | 123 |

Payloads use HTTP body lengths after compression. The test also
fetches full histories for comparison. Those extra validation reads
are excluded. For a live source set URL to the local viewer URL
including `?run=run100` and START to the run directory. With Playwright
and Chromium available use
`node test/explorer_cloud_live.cjs "$URL" "$START"`. The test waits for
two updates. A later invocation will measure different steps.

## Reproduction

In the verification checkout use Python 3.12 and the HDF5 command
line tools. The archive includes the relevant checkpoint subset and
prefix records for all steps. The raw simulation directories remain
the source of the other checkpoints.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost
(cd "$d" && shasum -a 256 -c inputs.sha256)
w=$(mktemp -d)
tar -xJf "$d/inputs.tar.xz" -C "$w"
python3 -B test/test_common_time.py
python3 -B test/check_accretion_cost.py "$w/data" "$w/out"
for x in "$w/out/"*.csv; do cmp "$x" "$d/${x##*/}"; done
```

For fresh coupled replays, use the checkout H at
`d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb` and N at
`60380f7bc75865ba5f2a8b044a9f5b25619d8296`. LIT is the original directory of v1 molecular
tables. Use Julia 1.12.6 and preserve the package image environment.
In the same shell, compare each new state including all low words,
controller and radiation history. Timing and allocation counts vary.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
j=(julia --project="$H" --startup-file=no --compiled-modules=existing -t1)
r="$w/data/start"
"${j[@]}" scripts/compare_h2_sweeps.jl --candidate "$N" "$LIT" "$w/pairs" 4 \
    "$r" 1024 "$w/data/branch" 1059
for file in fields support; do cmp "$w/pairs/$file.csv" "$w/data/final/$file.csv"; done
for method in reference candidate; do
    change=-
    if [[ "$method" == candidate ]]; then change="$N"; fi
    "${j[@]}" test/profile_population_sweep.jl "$change" "$LIT" "$r" "$w/$method"
    for k in 1022 1023 1024; do
        h5diff -q "$w/$method/trial-$k.h5" "$r/ck/ck_00000$k.h5"
    done
done
"${j[@]}" scripts/profile_cloud_steps.jl "$LIT" "$r" "$r/pin/prefix.sha256" \
    "$w/profile" 1022 1024 3.15576e14
"${j[@]}" test/profile_population_sweep.jl --errors - "$LIT" "$r" "$w/errors"
cmp "$w/errors/peaks.csv" "$w/data/peaks.csv"
```

For the project-path comparison run `scripts/profile_cloud_steps.jl` with
`--project="$START/source"` in place of `--project="$H"` and a fresh
output directory. Compare `image.csv` across both directories.
An exact-state failure stops the command and preserves that checkpoint.
The loading environment is machine-dependent. A future run may
reproduce all three states in both launch contexts.

To capture the records again, set START, PARENT and BRANCH to the
three managed runs. Use the original input directories for these
commands. The branch intentionally changes storage at the handoff
and requires a separate comparison of the archived parent checkpoint.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
u=$(mktemp -d)
python3 -B scripts/cloud_prefix.py "$START" 1024 "$u/pin" --extend
python3 -B scripts/cloud_prefix.py "$PARENT" 1059 "$u/early" --extend
python3 -B - "$PARENT" "$BRANCH" "$u" <<'PY'
from pathlib import Path
import sys
from check_precision_branch import join
from cloud_prefix import collect,publish
parent,branch,root=map(Path,sys.argv[1:])
join(parent,branch)
publish(root/"branch",collect(branch,1250,start=1059),True)
PY
python3 -B test/check_accretion_cost.py capture "$u" "$START" "$PARENT" "$BRANCH"
for name in parent branch start; do diff -qr "$u/data/$name" "$w/data/$name"; done
```
