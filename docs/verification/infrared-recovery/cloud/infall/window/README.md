# Which radiation group should the linear solver target?

In the [hotter accretion replay](hot/README.md), the same method
saved linear iterations but showed no elapsed time benefit.

[Work and energy](work.csv) · [Group choices](selection.csv) ·
[Equal-time profiles](matched.csv) · [Angular balance](balance.csv) ·
[Restart](restart.csv) · [Inputs and results](cases.tar.xz)

In a continuous replay of 28.4 days of Run 98 around a central
hydrogen number density of 10¹⁷ cm⁻³, redirecting the angular
preconditioner saved 52% of GMRES iterations and 11% of measured
solver time. The trial kept every radiation equation, H₂ transfer
and accuracy test. Its endpoint agrees closely with the original.
This interval includes two of the [original probes](../README.md).
It tests accumulation of differences in a favorable interval.
It cannot establish a general speedup.

| Steps 490–501 | Run 98 | Conditional choice |
|---|---:|---:|
| Elapsed physical seconds | 2,453,292.536 | 2,453,292.536 |
| Solver seconds | 255.0 | 228.0 |
| GMRES iterations | 1,767 | 849 |
| Newton iterations | 131 | 136 |
| H₂ transfers and cache reuses | 60 and 12 | 60 and 12 |
| Rejected steps | 0 | 0 |
| Sum of absolute energy imbalances / gross H₂ escape | 8.44 × 10⁻⁸ | 8.19 × 10⁻⁸ |

## What changed

Start each step with the angular response of the Lyman–Werner (LW)
band, group 3. On the first directly checked linear solve, sum
the squared weighted residuals over all locations for each equation.
If that solve passes and group 2 flux contributes the largest sum,
use the angular response of group 2 (0.7551–11.2 eV) on subsequent
fresh preconditioner builds in the step. A reused factor keeps its
original group. The decision expires at the step boundary. This
choice uses the residual already calculated by GMRES. It requires
no radiation energy cutoff or new tolerance.

Group 2 flux led on all 12 steps, with 88.8–96.2% of that squared
norm. This measures the distribution of the remaining linear
residual, independent of how much the band affects H₂ dissociation.
All 173 directions passed direct checks against the full Jacobian.
The largest ratio of recomputed relative residual to requested
tolerance was 0.971. The audit accounts for every GMRES iteration
and rejects a trace with a missing or failed direction.

The timers cover the call to advance one step. Checkpoint writing
and export are outside the timers. The trial logs direct checks and
the managed run records midpoint diagnostics. These are single
measurements on a shared machine. The trial process reached 3.32 GB
resident memory including compilation. Extra Newton work and
unchanged line transfer work limit the benefit.

## Accuracy and restart

Start from the saved state at 488. Step 489 uses the original solver
choice, reproduces the entire state and warms the caches. Exclude it
from both totals. Each subsequent proposal comes from the trial's
own controller. Only the last step was shortened, by 0.98 μs, to
reach both words of the original clock at 501. Both runs used
TR-BDF2 throughout. With a new workspace, loading trial step 495
and repeating 496 reproduced the state, controller and group choice
exactly. Both cold starts replaced one H₂ cache reuse with one sweep.

Largest differences at the common endpoint across 101 shells or
102 faces are as follows. Relative differences divide the largest
absolute change by the peak absolute Run 98 value of that field.

| Quantity | Maximum difference | Location |
|---|---:|---:|
| Gas temperature | 2.35 × 10⁻¹⁰ K | shell 50 |
| Fraction of H nuclei in H₂ | 1.15 × 10⁻¹⁴ absolute | shell 32 |
| Density | 2.07 × 10⁻¹⁴ relative | shell 14 |
| IR flux | 3.07 × 10⁻¹⁴ relative | face 33 |
| Group 2 energy density | 3.02 × 10⁻¹² relative | shell 1 |
| LW energy density | 9.14 × 10⁻¹¹ relative | shell 7 |
| LW flux | 8.88 × 10⁻⁹ relative | face 8 |

The LW flux change is 1.21 × 10⁻¹⁹ erg cm⁻² s⁻¹ in absolute units.
Face 1 is the origin. Reconstructing shell means from the saved IR
rays with 80 decimal digits gave a maximum relative discrepancy of
2.28 × 10⁻¹² across both paths including 489. Directional energies
were nonnegative throughout the sample. Agreement between these
runs cannot measure shared spatial, temporal or physical errors.

Keep this a replay experiment. The cold cloud, transitions between
dominant groups, failed directions and hotter accretion still need
continuous tests. The [LW sensitivity study](../../../../lw-predictor/control/accretion/README.md)
shows why weak direct photodissociation alone is insufficient
grounds to loosen the thermal solve. Use managed checkpoints for
continuation. The trial configuration does not encode the
experimental choice.

The [live explorer check](remote98.json) matched 564 Run 98 frames
byte for byte against the local binary export and checked the
profiles from 489 through 501 against their managed HDF5 snapshots.
The explorer contains the managed solution. Its version changes as
new frames arrive.

Run 97 yielded one CPU during this work. Omit steps 654–655 and
657–658 from Run 97 timing comparisons to cover these pauses.

## Reproduce from the archive

Use Bash, Python 3.11 or newer, HDF5 command line tools and XZ in
the verification checkout. The archive includes the Run 98
checkpoints, solver files used for instrumentation, recorded costs,
all trial checkpoints and both linear solve logs.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cloud/infall/window
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/cases.tar.xz" -C "$w"
python3 -B test/check_krylov_window.py "$w" "$w/report"
for f in selection work balance matched restart; do
    cmp "$p/$f.csv" "$w/report/$f.csv"
done
python3 -B -m unittest test_krylov_window test_ir_infall
```

For a fresh solution keep the shell above. Use the [Run 98 environment](../../README.md)
and Julia 1.12.6. Set J to a precompiled solver checkout at
`c65077b53d199de2a43b4af495bbd7a31755e6ea` and LIT to the verified
H₂ and CIA tables. Source instrumentation applies only to this process.
Exclude wall time when comparing new solver output.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
u=$(mktemp -d)
julia --project="$J" --startup-file=no --compiled-modules=existing -t1 \
    test/cloud_krylov_window.jl "$LIT" "$w/reference" "$u/work" 489 501 496
cp -R "$w/reference" "$u/work/"
python3 -B test/check_krylov_window.py "$u/work" "$u/report"
for f in selection balance matched restart; do
    cmp "$p/$f.csv" "$u/report/$f.csv"
done
diff <(cut -d, -f1-4,6- "$p/work.csv") <(cut -d, -f1-4,6- "$u/report/work.csv")
# Optional fresh capture from the original managed Run 98 directory
# python3 -B test/check_krylov_window.py --capture "$R98" "$u/reference"
# Optional check against the mounted explorer
# python3 -B scripts/explorer/verify.py "$URL" run98 "$R98" --checkpoints 489 501
```
