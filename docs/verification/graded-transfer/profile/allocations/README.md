# Run 108 memory and coupled step cost

Run 108 uses 209 shells and solver 682e39d6. In live.csv, each row
is one accepted step including its internal retries. The worker times
`advance_step!` with Julia `@timed`. The timer excludes checkpoint and
explorer writes. Allocated bytes count cumulative Julia allocation traffic.
RSS is the process high-water mark from `Sys.maxrss()`, including compilation
and native memory since process start. A flat peak does not rule out a leak.

Steps 399–423 allocated 1.583–2.335 GB per step. GC accounted for
0.132% of elapsed time. Peak RSS was 3.337 GB throughout. This is a short
window in the cloud regime.

## Dense collapse

The [later samples](dense.csv) extend this comparison to three complete
windows before and during the [shell retreat](../../../collapse-clock/front/paired/retreat/README.md).
Each row includes all work for one accepted step. The [totals](windows.csv)
use elapsed physical and solver seconds summed separately, and likewise
weight the GC fraction by solver time. MB denotes 10⁶ bytes.

| Steps | MB per step | GC fraction (%) | Wall s per step | Physical s per wall s |
|---|---:|---:|---:|---:|
| 399–423 | 1891 | 0.132 | 126.60 | 61814 |
| 565–593 | 866 | 0.085 | 98.78 | 74.77 |
| 608–624 | 804 | 0.069 | 106.95 | 19.16 |
| 640–666 | 756 | 0.060 | 118.86 | 7.35 |

In all three dense windows every step used five transfers. There were
no rejections. Mean accepted physical time fell from 7386 to 2049 to
873 s. From the first dense window to the last, wall time per step
rose 20.3% while Julia allocation traffic fell by about 13%.
GC alone explains little of this cost. Allocation and memory access
also consume CPU time outside GC, which these counters cannot isolate.
The worker restarted between the first and second windows, so their
peak RSS values refer to different processes.

Regenerate from the observer file and the matching solver history.
The script validates the snapshot and rejects missing or repeated
steps within a requested interval. Both endpoints are included.

```sh
python3 -B scripts/allocation_windows.py "$run108" "$log" 399-423 565-593 608-624 640-666
python3 -B -m unittest test.test_allocation_windows test.test_watch_allocations
```

## Measuring a running worker

New managed histories store counters directly in solver.csv. On restart
the worker retains the old header. For older workers with status counters,
start the observer with a fresh destination outside the run.

```sh
python3 -B scripts/watch_allocations.py "$run108" "$out.csv"
```

The observer records a matching published row at most once. It stops
when the worker exits its running state. Polling can miss fast steps.
For a resumed worker on the same ledger, wait until it reports running
and repeat the command with `--append`. This requires an exclusive file
lock and checks provenance, ordering, complete rows and each recorded
solver field before continuing. Use a fresh file for a different worker
lineage or a rollback. Never interpolate missing steps.
The science-explorer-midpoints server at 2b47c9af reads the new columns
directly. For this legacy run the launcher passes
`memory_logs=[(Path(run),Path(log))]` to `server`. It verifies provenance,
both clock parts, timestep, elapsed time and iteration counts. The Steps
download retains the full measured wall time separately from the rounded
perf.csv value.

## Offline replay

Use Julia 1.12.6 with the archived Manifest, tables and matching runtime.
Prime the solver's package cache before the test. Use a fresh process and
output directory for each solver. Run from the audit checkout.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 scripts/graded_allocations.jl "$tables" "$run108" "$out" 399 sample
```

The script reconstructs the transfer cache for checkpoint 398 before
timing. Each pass requires exact state equality to checkpoint 399.
work.csv binds the checkpoints and counts. phases.csv records elapsed
seconds, bytes, allocation counts and GC seconds. The warm pass uses CPU
sampling. The separate sample pass uses Julia allocation sampling.
Use `timing` in place of `sample` to omit the third pass.

| Warm phase | Calls | Seconds | MB allocated |
|---|---:|---:|---:|
| H₂ transfer requests (11 solves, 1 reuse) | 12 | 94.89 | 39.8 |
| Single-direction residuals (Jv) | 295 | 26.83 | 1319.4 |
| Multi-direction residuals (band assembly) | 90 | 6.68 | 530.0 |
| Ordinary residuals | 36 | 3.23 | 210.7 |
| Whole step including other work | 1 | 144.83 | 2199.3 |

Phase instrumentation adds overhead. Compare with live step 399 at
139.23 s and 2195.4 MB. The three residual categories use scalar type
and derivative width for this specific solver. The raw CPU profile also
covers setup outside the timer. sample.csv groups the first matching src
frame per sampled allocation at probability 0.0005. Counts and summed
object sizes are sampled, with rare large allocations underrepresented
in a single draw. Of 682,464 attributed bytes, 429,128 were in ZoneResponse.jl
and 78,160 in AtomTables.jl. Inspect derivative projection, scattering,
response setup and LU pivot storage for reuse opportunities. Check nested
calls for aliasing and validate the full step before adopting changes.

## Matched performance candidate

Repeat with solver aae10932 and mode `timing` for optimized-work.csv
and optimized-phases.csv. This applies the same three file changes as
[the 101-shell experiment](../throughput/README.md) to 682e39d6,
preserving the 209-shell initialization. Both passes reproduced the
saved endpoint, timestep, 24 Newton iterations, 253 GMRES iterations,
11 H₂ transfers and one reuse. The warm total fell from 144.83 to
125.95 seconds (13.0%). Transfer time fell from 94.89 to 79.83 seconds.
Both warm runs allocated 2,199,287,072 bytes over 9,768,733 allocations.

Only one warm comparison was made. The machine was shared and clocks
can vary. The improvements cannot be extrapolated across all epochs.
Run 108 itself continued with its original solver.
