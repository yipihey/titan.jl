# Run 36 ends in a numerical stall

The run exhausted its 512-step budget at 1370.455 yr. It is unusable
for physical interpretation well before this point due to the
[parcel and chemistry failures](../drivers/). All 513 checkpoints
pass the clock and digest checks. Those checks cannot detect a clock
advancing over repeated physical fields.

Every accepted step from 137 through 512 has an identical HDF5
`/state` to step 136 under h5diff with zero tolerance. In particular,
the H₂ populations and abundance arrays are unchanged. During these
[376 steps](intervals.csv) the solver reports the following totals.

| Quantity | Value |
|---|---:|
| Sum of step lengths | 39.06005 s |
| Maximum embedded error estimate | 0 |
| Escaped H₂ energy | 1.51471e37 erg |
| Total energy change | 0 erg |
| Accumulated energy imbalance | 1.79849e37 erg |

The relative imbalance per step is only 5.08e−19. Normalization to
the bulk energy hides complete loss of the expected incremental change.
The explorer history includes the signed step imbalance divided by
|ΔE| + |outward work| + |net sources|. This fraction is +1 throughout
steps 137–512. It is undefined when all three terms vanish. Inspect
the absolute terms and the checkpoints as well. A large fraction alone
can reflect subtraction roundoff when the exchanges are small.

This is distinct from a stationary solution with balanced fluxes.
The archived solver records two nonlinear iterations, zero Newton or
error retries and the same 0.10388311122595836 s proposal every time.

In solver 5f07fbd, for two iterations split over two successful
TR-BDF2 stages, zero estimated error, no retries and the controller
as limiter, the unchanged proposal is consistent with the Cauchy
fallback. Its growth rule requires a strictly positive small error.
NewtonKrylov.jl can also declare convergence after failed backtracking
if the current residual meets its scaled tolerance. The ledger does
not distinguish that exit from a rounded correction. A stage replay
is needed before changing either criterion. This is not evidence for
increasing the timestep by force.

## Reproduce

RUN is Run 36, HERE is this directory and OUT is a new local path.
The [manifest](prefix.sha256) includes all checkpoint hashes.
The audit tests for zero recorded energy change and nonzero imbalance,
then compares adjacent physical states exactly, excluding clocks
and adaptive control. The same scan reported no such intervals in
Runs 34, 37, 39 and 41 through steps 242, 276, 105 and 33 respectively.
It cannot identify other types of stagnation.

```sh
set -e
python3 -B scripts/cloud_prefix.py --extend "$RUN" 512 "$OUT"
cmp "$HERE/prefix.sha256" "$OUT/prefix.sha256"
python3 -B test/check_cloud_stall.py
python3 -B scripts/cloud_stall.py "$RUN" 512 | cmp - "$HERE/intervals.csv"
node test/explorer_step_energy.cjs "$VIEW" "$RUN/conservation.csv"
```

VIEW selects Run 36 in the explorer. The Playwright test verifies
the 375-pixel mobile layout and all 512 history ratios against the
conservation ledger, including the missing value at initialization.
