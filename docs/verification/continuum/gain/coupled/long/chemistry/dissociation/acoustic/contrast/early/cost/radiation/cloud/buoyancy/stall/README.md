# Run 36 ends in a numerical stall

The [first-iterate retry experiment](retry/) changes the physical
state at step 137 but still fails the incremental energy check.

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

## Why step 137 was accepted

An isolated [stage replay](exits.csv) starting from checkpoint 136
reproduced the entire checkpoint 137 at zero tolerance, including the
next proposal. Both stages exhausted Newton backtracking and attempted
one Cauchy fallback. Neither accepted a correction. On iteration one
the no-descent branch in NewtonKrylov.jl declared convergence because
the weighted maximum residual was below max(0.5 tol, 1e−10), with
tol = 1e−6 here. The convection admissibility check also passed.

| Stage | Weighted maximum | Acceptance bound | Block | Row |
|---|---:|---:|---:|---:|
| TR | 1.63295e−7 | 5e−7 | 84 | 12 |
| BDF2 | 8.16473e−8 | 5e−7 | 84 | 12 |

In both cases row 12 is radiation energy group 4 in shell 84
(13.58994 to 24.58739 eV). Its raw residual was −1.03940e32 erg/s.
Weight was 0.308801 and row scales were 1.96557e38 and 3.93115e38
erg/s. This identifies the largest scaled row, without identifying
which row prevented descent or attributing the global imbalance to
group 4.

The [completed step](substeps.csv) has no change and zero estimated
error. In Trbdf2.jl, after a Cauchy attempt, both routes to growth
require strictly positive small error. The zero-error branch chooses
the maximum factor, here one. The next step repeats the same problem.
Simply tightening the tolerance can push the solver to smaller steps
where the time derivative contributes a larger row scale. A correction
needs to distinguish equilibrium from unresolved net exchange and
to test cumulative evolution against a resolved reference. This probe
does not change solver acceptance.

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
python3 -B test/test_cloud_stall.py
python3 -B scripts/cloud_stall.py "$RUN" 512 | cmp - "$HERE/intervals.csv"
node test/explorer_step_energy.cjs "$VIEW" "$RUN/conservation.csv"
```

Use a fresh Julia 1.12.6 process with SOLVER set to 5f07fbd, the
original H₂ TABLES and a new directory name PROBE. The script checks
the exact Newton source digest, then adds two observations in memory
only. The [cost](cost.csv) includes compilation.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_GC_THREADS=1
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project="$SOLVER" \
  scripts/cloud_stall_stage.jl "$TABLES" "$RUN" "$PROBE" 137
h5diff -q "$RUN/ck/ck_000000137.h5" "$PROBE/bins-1.h5"
cmp "$HERE/exits.csv" "$PROBE/exits.csv"
python3 -B scripts/refinement_cost.py "$RUN" "$PROBE"
```

VIEW selects Run 36 in the explorer. The Playwright test verifies
the 375-pixel mobile layout and all 512 history ratios against the
conservation ledger, including the missing value at initialization.
