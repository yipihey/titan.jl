# Storing the radiation exchange remainder in all six groups

**The two rejected proposals now pass. Infrared flux still needs a
convergence test.** These are short branches from Run 98. Neither
result is a continuation of the managed calculation.

## Matched clocks

With the setting off, the precompiled candidate reproduces the four
managed checkpoints exactly, including counters, H₂ populations and
radiation histories. The [first unsuccessful control](README.md)
used a different compilation state and test order. Their individual
effects remain unknown.

With the setting on, each branch starts from the same physical state.
The new low words start at zero and the existing IR low word is copied.
The early interval starts at 665 and lasts 982.3040967253418 s. The
late interval starts at 706 and lasts 368.59643787184564 s. The control
retries a full step and advances in halves. The three trials cap the
step at each target clock, with one, two or four subintervals.
The last two early quarter steps adjust by one floating-point spacing
in opposite directions to hit both clock words.
All use TR-BDF2. The trials have zero rejections. Restarting the second
half from disk with fresh solver workspaces reproduces both final
checkpoints exactly.

| Interval | Schedule | GMRES iterations | H₂ transfers | Absolute imbalance / gross H₂ escape | Absolute continuum residual (erg) |
|---|---|---:|---:|---:|---:|
| [Early](early/work.csv) | Control | 216 | 13 | 1.13e-5 | 1.66e37 |
| Early | Full | 61 | 6 | 3.59e-5 | 2.66e34 |
| Early | Halves | 64 | 11 | 1.61e-5 | 4.46e34 |
| Early | Quarters | 124 | 21 | 5.41e-5 | 3.69e37 |
| [Late](late/work.csv) | Control | 170 | 11 | 1.57e-4 | 5.83e37 |
| Late | Full | 32 | 6 | 4.84e-5 | 2.41e34 |
| Late | Halves | 58 | 11 | 1.64e-4 | 2.97e37 |
| Late | Quarters | 120 | 21 | 1.87e-4 | 1.17e38 |

Work includes failed attempts. Removing the discarded 124 and 105
iterations from the controls gives **92 versus 64** and **65 versus 58**
on identical accepted steps. The larger savings in the full trials
include taking fewer steps. Compilation and cache state make elapsed
times unsuitable for estimating throughput here.

At the same two accepted clocks, the maximum endpoint temperature
differences from the controls are 9.28e-11 and 5.67e-11 K. Absolute H₂
fraction differences stay below 5.56e-15. Peak-normalized IR flux
differences are 4.74e-15 and 1.02e-14 or smaller. These tests isolate
the change in arithmetic from the effect of stepping farther.

## What still changes with timestep

The entries are maximum absolute differences at the shared final time.
Divide the IR flux difference by the peak absolute flux on the coarser
grid. The face numbers are one-based indices in the stored flux array.

| Interval | Subintervals | Temperature (K) | H₂ fraction | Normalized IR flux | Face |
|---|---|---:|---:|---:|---:|
| [Early](early/profiles.csv) | 1 to 2 | 0.01951 | 1.518e-6 | 1.500e-4 | 33 |
| Early | 2 to 4 | 0.005054 | 4.799e-7 | 1.552e-4 | 33 |
| [Late](late/profiles.csv) | 1 to 2 | 0.001967 | 8.042e-8 | 1.488e-4 | 33 |
| Late | 2 to 4 | 0.0004897 | 3.245e-8 | 1.404e-4 | 32 |

Temperature differences shrink close to fourfold. The IR flux and
angular history differences barely decrease or grow. Neither the
total energy ledger nor the continuum residual decreases consistently.
The ledger sums absolute whole-step imbalances before dividing by
gross escaped H₂ energy. This ratio uses a cooling scale and depends
on the interval.

The [early](early/radiation.csv) and [late](late/radiation.csv)
continuum tables integrate absolute radiation equation residuals over
both stages separately using the TR-BDF2 weights. The peak ratio
divides the shell sum by that shell's final radiation energy across
all groups. For example, the late second half reaches 337.86 in
shell 1 with group 4 contributing most. The late full step peaks at
0.107 in shell 14. This measures residuals relative to stored energy
in stiff equations. A large ratio alone cannot quantify the error
in the field. Large inner residuals and the IR flux difference at
faces 32–33 need separate investigation.

## Lyman–Werner sensitivity

Use the [same rate interpolation and outward column](../grid/README.md#molecular-sensitivity-to-lw)
on each trajectory. Sum Δt times the maximum per-molecule forward
rate over shells and the two ends of each subinterval. Values are
dimensionless. The last column sums maxima of the endpoint rate times
Δt and the local H₂ abundance, a first-order absolute sensitivity to
an order-unity change in the field at fixed material conditions.

| Interval | Schedule | Exposure, all shells | Exposure, 10–10,000 K | Absolute H₂ sensitivity, all shells |
|---|---|---:|---:|---:|
| [Early](early/exposure.csv) | Control | 4.807e-7 | 6.678e-12 | 1.720e-8 |
| Early | Full | 4.847e-7 | 7.266e-12 | 1.730e-8 |
| Early | Halves | 4.807e-7 | 6.678e-12 | 1.720e-8 |
| Early | Quarters | 4.787e-7 | 6.396e-12 | 1.715e-8 |
| [Late](late/exposure.csv) | Control | 2.904e-7 | 2.581e-14 | 8.935e-9 |
| Late | Full | 2.913e-7 | 2.641e-14 | 8.954e-9 |
| Late | Halves | 2.904e-7 | 2.581e-14 | 8.935e-9 |
| Late | Quarters | 2.899e-7 | 2.551e-14 | 8.926e-9 |

Fourteen shells are above the fit range. At the late control endpoint
the highest direct rate occurs in shell 10 at 42,899 K. Omitting
shielding in the diagnostic gives a late control exposure of 8.87e9.
The direction and domain of the shielding estimate matter enormously.
Interior flashes, shielding feedback, indirect reactions and changes
in gas heating are outside this calculation.

In both controls the LW group reaches 14.14% of local radiation
energy. Retain the gas and radiation checks. A future approximation
would need to bound its contribution to the H₂ error budget, heating
and force throughout the step, with a fully coupled retry whenever a
bound fails. Neither the [step 707 failures](README.md) nor the
[earlier timestep estimates](../grid/README.md) support loosening
the LW accuracy here.

## Reproduce

Use the verification scripts at `9e73a5b6` with Bash, Python 3.12.7,
HDF5 tools and the [trial archive](replays.tar.xz). The checker
validates both clock components, the two controls and the restarts.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cloud/transfer/precision
w=$(mktemp -d)
(cd "$p/.." && shasum -a 256 -c inputs.sha256)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/../results.tar.xz" -C "$w" retry
tar -xJf "$p/controls.tar.xz" -C "$w" cloud
tar -xJf "$p/replays.tar.xz" -C "$w"
python3 -B test/check_compensated_exchange.py "$w" "$w/check"
for epoch in early late; do
    for name in work profiles radiation exposure; do
        cmp "$p/$epoch/$name.csv" "$w/check/$epoch/$name.csv"
    done
done
```

To recalculate in a separate directory, set H to clean precompiled
solver `1796675b8337e5604bc442cef8bc46da78a5180b` and LIT to
the Run 98 table directory. Use Julia 1.12.6. The binary checkpoint
comparisons are part of the check. The raw costs include machine-
and process-dependent timing.

```bash
export JULIA_NUM_THREADS=1 JULIA_CPU_THREADS=1 JULIA_NUM_GC_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
u=$(mktemp -d)
cp -R "$w/cloud" "$w/retry" "$u/"
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 \
    test/compensated_exchange.jl "$LIT" "$u/cloud" "$u/late" 706 "$u/retry" "$u/early" 665
python3 -B test/check_compensated_exchange.py "$u" "$u/check"
for epoch in early late; do
    for name in work profiles radiation exposure; do
        cmp "$p/$epoch/$name.csv" "$u/check/$epoch/$name.csv"
    done
done
```
