# Accelerated continuation from Run 108 checkpoint 681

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
