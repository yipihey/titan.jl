# Accelerated continuation from Run 108 checkpoint 681

The [shell 60 replay](front/README.md) follows Run 110 through
step 776 and checks temporal refinement at the dissociation front.

The [second timing interval](#steps-694717) extends the comparison
through the last saved step of Run 108, including a process restart.

The two workers evolved independently with one CPU each. The child
used f441d87, whose solver source matches aae10932. The only changes
to the parent configuration were midpoint_secant and h2_local_start.
The package image took 909 s to build once. Both workers used Julia
1.12.6 package images, one BLAS thread, identical Manifests and
the original line and CIA tables.

## Results through 693

| Measure | Run 108 (682e39d6) | Accelerated |
|---|---:|---:|
| Physical seconds | 6614.816951685 | 6614.816951607 |
| H₂ transfers | 60 | 48 |
| Newton iterations | 123 | 123 |
| GMRES iterations | 603 | 598 |
| Warm solver seconds (683–693) | 1491.98 | 690.99 |
| Peak line defect | 7.626e−11 | 5.439e−11 |
| H₂ escape (erg) | 1.364527859034e40 | 1.364527859018e40 |
| Signed energy imbalance (erg) | +4.118e35 | +4.200e35 |

The [parent](parent/solver.csv) and [trial](trial/solver.csv) took
12 steps without retries. The warm comparison excludes the first step
on each path because the trial compiled during that step. The observed
53.7% reduction includes the optimized transfer kernels and metal cache
as well as the two iteration settings. The [matched-solver replay](../README.md)
isolates the iteration changes together. These short comparisons on a
shared laptop provide no timing guarantee for later regimes. The worker
reported peak RSS of 3.414 GB. Compilation ran in a separate process.

The [history](history.csv) compares like step numbers. The maximum
clock separation was 77.5 ns. Density differences include stored low
words and are relative to the parent. Absolute differences reached
4.26e−8 K in temperature, 4.38e−6 cm/s in velocity, 6.88e−13 in H₂
fraction and 1.20e−12 in HD fraction. For each [radiation group](radiation.csv),
diff is the largest absolute energy density difference (erg/cm³),
scale is the peak absolute parent energy density, and flux is the
largest absolute flux difference (erg/cm²/s). The largest diff/scale
was 1.33e−11 or less. These comparisons measure solver agreement only.

The [trial diagnostics](trial/diagnostics.csv) show central temperature
rising from 43,204 K to 46,967 K. The Mach 0.1 core mass estimate
rose from 0.000495 to 0.000782 solar masses. The protostar flag was
already set at the branch point. The final shock radius remains
unresolved and reported nuclear luminosity is zero. The step budget
ended this experiment. It establishes no stellar endpoint.

The SHA-256 columns in history pin each checkpoint. The two initial
containers carry different configurations. Julia state equality and
h5diff on state, controller and meta confirmed the same initial state.
The [restart](work.csv) from 692 reproduced the entire trial state at
693 exactly with one extra transfer to refill the cache. The restart
label control means comparison against the saved trial checkpoint.
Exclude Run 107 steps 1052 and 1062 from timing because the worker
yielded its CPU slot.

## Reproduce

Use the archived parent at 681 to start the child, and the full
parent through at least 693 for comparison. Set child to the clean
f441d87 checkout. Use fresh output paths and the same thread limits.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
julia --project="$child" --startup-file=no -t1 -e 'using Titan'
"$child/bin/titan" branch "$at681" --out "$trial" --existing-cache --h2-tables "$tables" --every 1 --snap 1 --steps 12 --until 3.15576e14 --wall 1800 --h2-iteration midpoint_secant --h2-local-start
julia --project="$child" --startup-file=no --compiled-modules=existing -t1 scripts/graded_branch_history.jl "$tables" "$run108" "$trial" "$out" 693 --restart
python3 -B -m unittest test.test_graded_branch_history test.test_graded_lines
```

The worker CSV files are preserved in trial. Parent rows are the
matching steps from the original worker. The restart check targets
the last requested comparison step, independently of the live worker's
latest checkpoint. Repeating the 692 → 693 replay after Run 110 resumed
reproduced the archived state, stage, history and radiation tables
byte for byte. Exclude Run 107 step 1104 from timing because the
replay borrowed that worker's slot.

## Resumed experiment and control archive

Run 108 reached its six-hour wall budget at step 717. The
[parent manifest](parent/through717.sha256) pins its initial state,
717 accepted checkpoints and input files. The local prefix check
validated the saved clocks, solver history, diagnostics, radiation
budgets and line stages. Run 110 is the separate accelerated branch.
The [trial manifest](trial/through693.sha256) pins the 13 checkpoints
from 681 through 693 before resuming. Each list describes its own
run directory. The hashes identify the retained HDF5 containers.
Copies regenerated in a fresh calculation can have different timestamps.

The [parent measurements](parent/allocations.csv) and
[summary](parent/windows.csv) retain a timing reference for the
independent continuation. Steps 694–717 advanced 16,054.83 physical
seconds in 3,507.23 timed solver seconds with zero rejections.
Allocation traffic averaged 765.68 MB per step. The worker high-water
mark was 3.15 GB. Garbage collection used 0.050% of solver time.
Exclude Run 107 step 1101 from timing because its worker yielded
the CPU for the prefix verification.

Verify the stored containers with the paths set to absolute locations.
Use the original Julia runtime and thread settings above for resume.
The resume command applies once to the trial stopped at 693.

```sh
data="$PWD/docs/verification/graded-transfer/options/cloud209/branch"
(cd "$run108" && shasum -a 256 -c "$data/parent/through717.sha256")
(cd "$trial" && shasum -a 256 -c "$data/trial/through693.sha256")
python3 -B scripts/allocation_windows.py "$run108" "$data/parent/allocations.csv" 682-693 694-717 | cmp - "$data/parent/windows.csv"
"$child/bin/titan" resume "$trial" --existing-cache --h2-tables "$tables" --every 1 --snap 1 --steps 1000 --until 3.15576e14 --wall 21600
```

The explorer identifies Run 110 by the verified Run 108 checkpoint
at 681. Its allocation observer starts at 693. Earlier counters for
the trial are unavailable. Use the observer's --append option on
the same output after the worker publishes its running status.

## Steps 694–717

Run 110 sustained a **2.23× warm speedup** on this machine across
23 steps, or 2.10× including the first resumed step. The control
was already warm at 694. The [timing windows](resumed/performance.csv)
measure solver time, excluding launcher and output overhead. The
two workers ran at different times on a shared laptop.

| Warm steps 695–717 | Run 108 | Run 110 |
|---|---:|---:|
| Physical seconds | 15527.609831052 | 15527.609831479 |
| Wall seconds | 3364.56 | 1509.29 |
| Newton iterations | 234 | 234 |
| GMRES iterations | 1213 | 1216 |
| H₂ transfers | 115 | 92 |
| Rejections | 0 | 0 |
| Allocation traffic per step (MB) | 762.35 | 767.03 |
| Garbage collection (% of wall time) | 0.051 | 0.116 |
| Process peak RSS (GB) | 3.149 | 3.527 |
| H₂ escape (erg) | 3.203099662738e40 | 3.203099662825e40 |
| Peak H₂ coupling defect | 1.141e−10 | 8.266e−11 |
| Signed imbalance (erg) | +6.129e35 | +6.240e35 |
| Sum of absolute imbalances (erg) | 6.361e35 | 6.814e35 |

The speedup occurred with slightly more allocation traffic and similar
iteration counts. It includes kernel and iteration changes. The transfer
count alone cannot account for it. The first resumed step allocated
10.77 GB cumulatively, including compilation. RSS is a process lifetime
high-water mark, so the warm interval includes earlier peaks.

Across [all 24 resumed steps](resumed/history.csv), the maximum clock
separation was 0.427 microseconds. Peak differences were 1.17e−11
relative density, 1.37e−7 K temperature, 1.43e−5 cm/s velocity and
2.81e−12 absolute H₂ fraction or less. Each of the [six radiation
groups](resumed/radiation.csv) stayed within 3.54e−11 of its own
peak energy density scale. The integrated H₂ escape difference was
2.56e−11 relative. The energy comparison independently combines the
midpoint and endpoint powers with weights 1/√2 and 1−1/√2.

The sum of absolute energy imbalances increased 7.1% warm and
11.9% including restart. For scale, the warm absolute sums were
1.99e−5 and 2.13e−5 of the escaped H₂ energy. This normalization
does not assign the imbalance to H₂. The close solution agreement
checks this particular accelerated interval. Spatial convergence,
long-term drift and performance at later stages remain open.

### Where the energy difference appears

The [shell storage audit](resumed/storage.csv) locates most of the
warm increase in shells 200–209, the same outer region implicated in
the [earlier 101-shell audit](../../../../collapse-clock/ledger/README.md).
These are differences between two accepted solutions. They cannot
identify the cause of an individual nonlinear residual.

| Contribution to change in sum of absolute imbalances (erg) | Steps 695–717 |
|---|---:|
| Measured increase | +4.529e34 |
| Gas specific energy term, all shells | +4.539e34 |
| Of which outer ten | +3.426e34 |
| All boundary work, including escaping lines | +1.100e30 |

For signed parent and trial imbalances a and b, the weight is
(a+b)/(|a|+|b|), or zero when both vanish. Multiplying b−a by this
weight gives |b|−|a|. Applying it to every component preserves
cancellation and assigns 75.6% of the warm increase to the outer
ten shells. Their maximum temperature difference over all 24 endpoints
is 2.33e−10 K. The absolute differences in escaping minus held H₂
energy sum to 4.77e29 erg across the 24 steps. This independent
coupling check is not an additional ledger term.

Each run uses its own pinned solver for the EOS and cell volumes.
Rebuild energies with 256-bit arithmetic from those values, including
stored density and radiation tails. Half of each shell mass goes to
each face for kinetic, turbulent and gravitational energy. For shell
mass m and specific energy e, split the internal increment exactly
as m_new Δe (thermal, including binding energy) plus e_old Δm
(mass_term). The two error columns give recomputed minus reported
total change after converting individual increments back to Float64.
Both remain below 2e25 erg, far below the inter-run differences.

The remaining energy columns are trial minus parent, in erg.
Gross sums absolute differences of the thermal term before combining
shells. The outer ten account for 86.6% of this measure over all
24 steps. Reevaluate the neutral-reference EOS and restore the
composition-dependent offset before differencing. Outer specific
energy spacing improves by a factor of 128 (min_gain and max_gain),
yet outer gross differences rise from 8.66e35 to 8.97e35 erg.
Higher precision in the report cannot recover accuracy already lost
in the evolution. The restored values are diagnostic only.

### Accepted residuals at steps 698 and 699

These steps have the largest absolute differences in signed imbalance
and opposite signs of the difference. Replaying each step from disk
with an empty line cache reproduced both workers' saved states and
ledgers exactly. The [parent terms](resumed/parent_terms.csv) and
[trial terms](resumed/trial_terms.csv) use the [accepted-equation
decomposition](../../../../collapse-clock/ledger/README.md). Gas and
continuum equations are combined once per shell. Both stages carry
their actual integration weights.

| Step | Run 108 imbalance | Run 110 imbalance | Change in outer ten gas plus radiation residuals |
|---|---:|---:|---:|
| 698 | 4.730e34 | 4.220e33 | −4.206e34 |
| 699 | 1.549e34 | 6.388e34 | +4.389e34 |

Values are in erg. In the [paired outer shells](resumed/paired.csv),
net is the sum of the changes in midpoint gas, endpoint gas and
integrated radiation residuals. For all 20 samples this differs from
the change in m_new Δe by less than 3.25e−8 of one energy spacing.
Each net difference is within the same distance of an integer from
−2 to +2 in those units. One spacing is the parent shell mass times
the Float64 spacing of its EOS specific energy. In shell 209 at 699
the difference is one spacing, about 1.72e34 erg. Recomputing the
specific energy term with the restored reference on the same states
gives 1/128 of that spacing. At 698 that same comparison changes
from −2 to −2.266 spacings.

The [parent](resumed/parent_summary.csv) and [trial](resumed/trial_summary.csv)
spacing probes gave identical energies at both adjacent representable
temperatures in 38 of 40 outer shell samples. This locates a precision
limit in the accepted gas equations. It does not establish that a
different energy representation would reduce the bias after evolving
the coupled system. No state, energy zero or tolerance was changed.

### Can a nearby temperature close the gas equation?

Hold the two accepted stages' fluxes, work, sources and all other
state variables fixed. Vary only the temperature used in final gas
storage. The weighted intermediate storage cancels in the sum of
the two stages. Use the integrated gas row after removing any
duplicated radiation rows. This isolates a scalar numerical limit
and omits the physical feedback from changing temperature.

| Run | Step | Archived | Restored at archived T | Best original | Best restored |
|---|---:|---:|---:|---:|---:|
| [108](resumed/parent_roots.csv) | 698 | 8.41e34 | 8.13e34 | 2.07e34 | 2.00e32 |
| 108 | 699 | 3.58e34 | 6.48e34 | 1.67e34 | 2.48e32 |
| [110](resumed/trial_roots.csv) | 698 | 4.70e34 | 4.74e34 | 2.07e34 | 2.34e32 |
| 110 | 699 | 6.39e34 | 9.29e34 | 1.67e34 | 3.36e32 |

Values are sums of absolute gas residuals over shells 200–209 in erg.
For the restored calculation add the final minus initial change in
m (e_neutral + offset − e_original) to the archived row. Evaluate
this correction with 256-bit arithmetic after the binary64 EOS.
At each tested T add final mass times the change in the corresponding
specific energy relative to its value at the accepted temperature.
The offset is constant during this search but can differ between
the two endpoints. The CSV columns gas and rebased are signed
residuals at the archived T in K. The steps columns count signed
binary64 temperature spacings from that T.

Double the displacement until the sign changes, then bisect down to
adjacent temperatures. Keep the smallest absolute residual sampled.
The original search reaches the nearest integer energy spacing in
all 40 cases. The restored search beats that limit in every case
with relative temperature displacements below 5.11e−14. It need not
find a global minimum on the rounded EOS. The restored sums after
search are 50–104 times smaller than the original minima. Changing
only the accounting at archived T makes three sums larger. Test the
representation inside a coupled solve before considering adoption.
Run 107 lent its core during step 1181.

### Reproduce the comparison

Use the child environment above, a fresh output directory and the
archived measured rows. The comparison uses accepted steps and retains
the separate clock words. Checkpoint files must match the input
archives for these timings to apply. The two long tables in resumed
contain only the new rows from 694 onward. The trial allocation log
and energy ledgers are linked by accepted step and solver clock.
Exclude Run 107 step 1122 from timing as the comparison borrowed its
CPU slot.

```sh
julia --project="$child" --startup-file=no --compiled-modules=existing -t1 scripts/graded_branch_history.jl "$tables" "$run108" "$trial" "$out" 717
python3 -B scripts/graded_branch_report.py "$out" 694 "$run108" "$trial" "$data/parent/allocations.csv" "$data/resumed/trial_allocations.csv"
cmp "$out/performance.csv" "$data/resumed/performance.csv"
mkdir "$storage"
julia --project="$srcQ" --startup-file=no --compiled-modules=existing -t1 scripts/graded_branch_energy.jl "$tables" "$run108" "$storage/parent" 693 717
julia --project="$child" --startup-file=no --compiled-modules=existing -t1 scripts/graded_branch_energy.jl "$tables" "$trial" "$storage/trial" 693 717
python3 -B scripts/graded_branch_energy.py "$storage" "$data/resumed" | cmp - "$data/resumed/storage.csv"
mkdir "$captures"
for label in parent trial; do
    if [ "$label" = parent ]; then
        project="$srcQ"
        run="$run108"
    else
        project="$child"
        run="$trial"
    fi
    julia --project="$project" --startup-file=no --compiled-modules=existing -t1 scripts/ledger_capture.jl "$tables" "$run" "$captures/$label" 698 699
    julia --project="$project" --startup-file=no --compiled-modules=existing -t1 scripts/graded_ledger.jl "$tables" "$run" "$captures/$label" "$captures/$label-terms" 698 699
    python3 -B scripts/graded_ledger.py "$captures/$label-terms" 698 699 --nz 209 --control-only | cmp - "$data/resumed/${label}_summary.csv"
    julia --project="$project" --startup-file=no --compiled-modules=existing -t1 scripts/graded_storage_root.jl "$tables" "$run" "$captures/$label-terms" "$captures/$label-roots.csv"
    cmp "$captures/$label-roots.csv" "$data/resumed/${label}_roots.csv"
done
python3 -B scripts/graded_branch_energy.py --stages "$captures" "$storage" "$data/resumed" | cmp - "$data/resumed/paired.csv"
python3 -B -m unittest test.test_graded_branch_history test.test_graded_lines
```

Use a fresh storage directory and the original 682e39d6 project
for srcQ. The energy checks borrowed Run 107's CPU slot during
steps 1124 and 1125. Exclude them from timing comparisons.

## First hot central maximum

The [checkpoint samples](first_peak.csv) cover the same central sphere
of radius 1.6118792043e9 cm on each grid. It contains one, two and
four shells respectively. We compare each run at its own sampled peak.

| Run | Shells | Step | Mean density (g/cm³) | Mass-weighted T (K) | Face velocity at peak → next step (cm/s) |
|---|---:|---:|---:|---:|---:|
| 106 | 101 | 701 | 0.089155 | 52035 | −13.6 → +311.3 |
| 107 | 137 | 688 | 0.092050 | 53577 | −4.6 → +280.4 |
| 110 | 209 | 728 | 0.091741 | 53694 | −34.5 → +177.2 |

Both sphere averages decrease for two samples after the maximum.
The shared face moves from inward to outward gas flow on every grid.
This argues against a disturbance confined to the innermost cell.
Relative to Run 107 the Run 110 peak is 0.34% lower in mean density
and 0.22% hotter. It occurs about 118306 s earlier on the simulation
clock. The differences include accumulated phase drift and changes to
solver settings. These samples establish neither spatial convergence
nor the physical cause of the reversal.

Regenerate with Python and h5dump using the three run directories.
The CSV retains both parts of the clock in seconds, first-cell density
and temperature in cgs and K, and volume-averaged density in g/cm³.

```sh
python3 -B scripts/graded_first_peak.py "$run106" "$run107" "$run110" > first_peak.csv
```
