# Radiation precision in the first hot core of Run 98

[Gas closures](recovery.csv) · [Exact parent replays](work.csv) ·
[Source data](controls.tar.xz) · [Explorer check](explorer.json)

The [matched precision tests](matched.md) reproduce both original
retries with the candidate disabled and track the gas, H₂ and flux
differences on three nested grids with it enabled.
The [local correction tests](corrections.md) identify why gas
closure can leave large residuals in separate radiation equations.
The [eight-step comparison](grid.md) follows the IR flux and
angular history at every shared time.
The [coupled correction replay](polish.md) reduces the continuum
residual sharply while leaving the IR time discrepancy in place.
The [CMB and envelope audit](ledger/README.md) reconstructs the
moving outer flux on Run 98 and separates radiation errors from gas
energy and isotope rounding in the massive outer shells.

## Where the linear work went

The original solver spent 141 GMRES iterations on step 707.
The first 105 were a single rejected trapezoidal stage.
All 25 internal Newton solves converged, but both radiation correction
proposals failed the gas energy test after every return. The original
solver then advanced the same 368.59643787184564 s in two halves.
The successful stages used 36 and 29 linear iterations. The time
error estimator never saw the discarded proposal.

The [step 666 diagnostic](../README.md) defines the gas test. For
each attempted correction the audit reconstructs its maximum over
101 shells, using the same group order. At step 707 the IR-inclusive
correction reduces the worst normalized gas defect in the first
return from 83.04 to 1.041. Its worst shell is 5. Group 2 contributes
−0.653 and group 4 contributes −0.310 in units of the gas tolerance
to the radiation sum. The gas row subtracts that sum. The largest
absolute ratio across the 25 corrected returns is 1.321.

| Term omitted at fixed fields | Remaining failed calls out of 25 |
|---|---:|
| IR, group 1 | 24 |
| Group 2, 0.7551–11.2 eV | 0 |
| Lyman–Werner, group 3 | 25 |
| Group 4 | 17 |
| Group 5 | 25 |
| Group 6 | 25 |

Group 2 is largest at the worst shell on all 25 IR-inclusive returns.
No group was removed in any solve. The fallback that leaves IR
unchanged is a second decision for each call, so its work must not be
counted again. On the accepted retry, call 28 recorded a pre-check
but no proposed correction. The pinned solver returns before making a
proposal when the choice of combined or separate equations changed
after Newton. The raw trace includes the 101 pre-check rows.

## Reproducibility

With the earlier H₂ optimization and its package image, the two
intervals reproduce the complete managed checkpoints at 666, 667,
707 and 708. Exact HDF5 comparisons include both clocks, all solver
counters, populations and angular histories. A fresh transfer cache
replaces one reuse by a transfer at the first step of each interval.
The table includes the extra transfer and all rejected attempts.

The candidate at `1796675b8337e5604bc442cef8bc46da78a5180b`
adds opt-in compensated energy storage and absorption on the
transient fixed grid. Each extra group adds one Float64 per shell.
The initial conversion preserves the original IR remainder and adds
zeros to the other groups. No tolerances change.

A first experiment used the existing-cache launch policy before
the candidate package image was built. After the trial trajectories,
the candidate with the setting disabled **failed** the exact control
at 707. The first step spent 396 s compiling. The failure log and
outputs are preserved under `unverified/`. The first driver did not
save the mismatched control. These outputs cannot establish a speedup.
The revised driver requires a precompiled package, runs the control
first and saves any divergent state for diagnosis.

A check over the phone-accessible service matched all 743 published
frames and 39,922,876 bytes of binary profiles, with independent
checkpoint checks at 700–740. Repeat with the service URL and the
full managed Run 98 directory using
`python3 -B scripts/explorer/verify.py "$URL" run98 "$R98" --checkpoints 700 740`.
The [next check](explorer-775.json) covered 778 frames and 41,803,496
bytes, with checkpoint comparisons at 741–775 using the same command
with those bounds.

## Verification commands

Use Bash, Python 3.12.7 and HDF5 tools from the verification checkout.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cloud/transfer/precision
w=$(mktemp -d)
(cd "$p/.." && shasum -a 256 -c inputs.sha256)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/../results.tar.xz" -C "$w" retry
tar -xJf "$p/controls.tar.xz" -C "$w"
python3 -B test/check_compensated_exchange.py --controls "$w" "$w/check"
for name in recovery work; do cmp "$p/$name.csv" "$w/check/$name.csv"; done
python3 -B -m unittest test_cloud_states test_cloud_radiation test_thermal_retry test_hot_proposal
```

For numerical reproduction, use precompiled clean Julia 1.12.6
checkouts of the original (J, `c65077b53d199de2a43b4af495bbd7a31755e6ea`)
and optimized (G, `a586c5563a8cf702f1f69d593960c66a7e139ea6`)
solvers and the verified Run 98 tables at LIT. The original process
observes both thermal proposals. G runs the same interval without
the observer and verifies the states before recording each step.

```bash
export JULIA_NUM_THREADS=1 JULIA_CPU_THREADS=1 JULIA_NUM_GC_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
u=$(mktemp -d)
cp -R "$w/cloud" "$w/retry" "$u/"
flags=(--startup-file=no --compiled-modules=existing -t1)
julia --project="$J" "${flags[@]}" test/hot_recovery.jl "$LIT" "$u/cloud" "$u/control" 706
julia --project="$G" "${flags[@]}" test/compensated_exchange.jl --control-only "$LIT" \
    "$u/cloud" "$u/parent707" 706 "$u/retry" "$u/parent666" 665
python3 -B test/check_compensated_exchange.py --controls "$u" "$u/check"
for name in recovery work; do cmp "$p/$name.csv" "$u/check/$name.csv"; done
```
