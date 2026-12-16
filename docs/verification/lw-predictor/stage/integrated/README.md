# Fresh nonlinear LW restart at step 200

The two newly integrated steps from the checkpoint at 200 reproduced
the uninterrupted material and radiation states, angular histories,
clock words and LW allowances exactly. The first step after restart
required one extra H₂ line transfer. At 202 the transfer count also
matched. No production setting changed.

## Experiment

Start at the pinned Run 66 reference checkpoint 199. Advance through
202 with the [budget-aware driver](../restart.md). As soon as the
bundle for 200 was published, check its digest and start a second
one-thread Julia process. Read the step 200 bundle, reconstruct
the angular history and integrate through 202 using the same driver.
Only the published checkpoint is shared between the solves. These
are experimental branches. The earlier [warm experiment](../README.md)
is a third, independent reference without serialized allowances.

The [comparison](confirmed.csv) uses local solve numbers relative
to the beginning of each leg. It verifies the full material, prediction,
initial guess, check, stage energy, sensitivities and verification logs.
All three legs agree on overlapping intervals. Compare the decoded
native arrays, stage HDF5 datasets, light slabs, both clock words,
source history and angular digest at each accepted step. Derive the
chemical dose and each of the 100 energy sums from the older stage
logs, including those preceding the restart, and compare them with
the saved contract. The largest shell sum at 202 is 1.348 × 10⁻⁸.
The accumulated chemical dose is 5.736 × 10⁻¹¹.

| Step | Newton | GMRES | Radiation calls | H₂ transfers / cache hits, whole | H₂ transfers / cache hits, resumed |
|---:|---:|---:|---:|---:|---:|
| 200 | 68 | 227 | 1,328 | 23 / 0 | — |
| 201 | 74 | 253 | 1,405 | 23 / 1 | 24 / 0 |
| 202 | 85 | 317 | 1,600 | 25 / 1 | 25 / 1 |

The initial work comparison failed on the resume counters. In
`src/solver/H2Coupling.jl` at `436ed0f4`, the most recent transfer
is reusable only when the input fields are exactly equal. The
restart initializes an empty workspace. The [checker](../../../../../test/check_integrated_lw.py)
requires the additional evaluation and corresponding missing hit
on the first resumed step only. It checks the file size against
each bundle and excludes bytes and machine-dependent timings from
the equality comparison. Individual files can differ in metadata.

## Cost and limits

The two shared steps advance 230,921,687 s. The uninterrupted
warmed timers report 134.29 and 152.12 s and 13.28 GB of cumulative
allocations. The resumed timers report 520.52 s including 391.24 s
of compilation, then 145.57 s. Peak RSS including startup was
7.05 GB and 6.74 GB respectively. Wall time of the two commands
including setup and output was 858.30 and 754.75 s. Other one-thread
checks ran concurrently. These times cannot isolate the cost of a
cache miss or establish a general speedup.

This tests a warm cloud interval without a rejected timestep.
It leaves restarts across a rejected attempt, changing illumination,
mixed transport, evolving meshes and stellar feedback unverified.
The method still requires the original reference and remains experimental.

## Reproduce

Run in the verification checkout with the [pinned setup](../../reproduce.md)
and LW at `436ed0f4`. Use Julia 1.12.6 and Python 3.12 with HDF5 tools.
The [archive](steps.tar.gz) contains both live runs, their checkpoints,
individual solver logs, timing data and the separately recorded input
digest. Its SHA-256 is
`75a1f82b52ef70c6eb19fb3992f7ca5e457ef7d8a4337182eecfbf27397e880d`.
The first command verifies the archive. The second regenerates the
integrations sequentially and performs the same checks.

```bash
bash test/verify_integrated_lw.sh "$OUT/checked"
bash test/verify_integrated_lw.sh "$OUT/integrated" "$LW" "${inputs[@]}"
```
