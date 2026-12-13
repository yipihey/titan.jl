# Last accepted step and rollback in Run 46

The z = 19 experiment stopped with a cold second shell beside an
overheated central cell. The [gas energy diagnosis](../README.md)
explains why these states are unsuitable for physical inference.

The [stage trace](retry.csv) starts from checkpoint 364 with fresh
solver and H₂ workspaces. A separate in-memory copy of the pinned
TR-BDF2 driver calls the original stage solver and records its return
values. The replay checks equality of the entire accepted state,
including populations, clock and controller, against checkpoint 365
before investigating the failed advance. It then verifies the same
failure mode and proposed retry as the [failure record](status.toml),
and equality of every state field except the controller after rollback.
Rejection counters can change on a failed step. The replay writes no
simulation state.

| Step | Proposed duration (μs) | Result |
|---|---:|---|
| 365 | 725.803 | First stage converged. Both endpoint attempts failed. |
| 365 | 362.902 | Both stages converged. Exact match to the last checkpoint. |
| 366 | 362.902 | First stage failed after 11 nonlinear iterations. |
| 366 | 181.451 | First stage converged. Endpoint evaluation raised an exception. |
| 366 | 90.725 | Below the configured 100 μs minimum. No solve attempted. |

The [exception](retry.txt) is reported as EOSConvergenceError because
Titan uses this exception type to reject an invalid trial. Its source
is the angular radiation closure. The first stage at the last attempted
duration reached 19.474568640557802 K in zone 2. The endpoint evaluation
raises at this same temperature and density 2.355234957806865e−16 g/cm³.
In MultigroupOpacity.vef_source the denominator κ_P + σ_S is
−1.8071496571008376e−6 cm²/g. The exception prints this signed value
in the field called rnorm. It is not a norm of the nonlinear residual.
No stage result is returned for that evaluation.

## Identify the rejected group

The [six group coefficients](opacity.csv) come from the residual
workspace at the exception, before any further evaluation or rollback.
Match the density and temperature to **one** zone and the denominator
to **one** group by exact Float64 equality. The match is **group 1,
infrared below 0.7551 eV**. Only that group has a nonpositive source
denominator. The seven recorded stage outcomes and exception text
reproduce byte for byte with this inspection.

| Group 1 term | cm²/g |
|---|---:|
| Hydrogen bound-free, net | −1.27954018e−4 |
| Helium bound-free, net, both stages | −3.68336e−18 |
| Other Planck terms by subtraction | +8.74559242e−5 |
| Total κ_P | −4.04980937e−5 |
| Scattering σ_S | +3.86909440e−5 |
| Source denominator | −1.80714966e−6 |
| Group transport opacity | +5.53921193e−5 |

In src/kinetics/AtomSolve.jl the bound-free rate sums level absorption
minus stimulated recombination. The opacity evaluator adds the three
atomic net rates divided by density. The negative hydrogen term
outweighs the positive remainder and scattering together. This
identifies the immediate failure in the angular source, separate
from the cause of the steep temperature split. The sign of a group
average cannot establish amplification at any individual H₂ frequency.
The Rosseland transport mean stays positive and cannot substitute for
the source denominator. The other column includes roundoff from
subtraction and should not be used to identify a tiny individual
process.

This state differs from the last accepted profile, where T₂ is
20.38762460090701 K. There is also a distinction between the
Planck-mean κ_P used in this source function and the energy-weighted
κ_E used in the [infrared energy replay](../README.md). The negative
absorption in the accepted samples does not establish a negative
source denominator in those samples. The replay through step 365 and
the failed trial are consistent. The result gives no justification
for clipping signed opacities or reducing the timestep floor.

All temperatures in the stage table are solver values in K at return.
Failed iterates are diagnostic only. Proposal and stage duration are
in seconds, with theta = 0.5 for the first stage and 1 for the endpoint.
Transfers counts new H₂ solves. Reuse can give zero new transfers.
The proposal at termination is a halving of the last attempted
duration. It was never tried or committed.

## Repeat in a new process

Use CLOUD, CLOUD_SOLVER and TABLES from the [replay instructions](../README.md).
The script checks the executable environment against the runtime in
[latest.toml](latest.toml) and the timestep driver against its digest.
Compilation can take several minutes on this machine.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=docs/verification/red/density/settling/rays/cloud
out=$(mktemp -d)
julia --startup-file=no --compiled-modules=existing -O2 -t1 \
  --project="$CLOUD_SOLVER" scripts/cloud_failed_retry.jl "$TABLES" \
  "$CLOUD" "$p/prefix.sha256" "$out/retry" >"$out/report" 2>"$out/exception"
cmp "$out/retry/stages.csv" "$p/retry.csv"
cmp "$out/retry/opacity.csv" "$p/opacity.csv"
cat "$out/exception" "$out/report" | cmp - "$p/retry.txt"
```
