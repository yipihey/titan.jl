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
No stage result is returned for that evaluation. The frequency group
is absent from the exception. It cannot be assigned by this trace.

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
cat "$out/exception" "$out/report" | cmp - "$p/retry.txt"
```
