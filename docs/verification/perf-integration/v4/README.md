# Single-core replay of the local v4 performance candidate

The candidate is a frozen, uncommitted snapshot of perf-atom-blocksolver-v4
at main e888c654 plus the local src and subpackages diff. The other
checkout continued to change. The evidence applies only to the snapshot
with SHA-256
`591986466bf5e6edaf4a292ed3d6a906070b042804077e414d0e6a8bc1340c90`
of the binary git diff. The patch is retained locally in
titan-upstream-audit/v4-812/source.patch pending upstream publication.
Both exports predate our separate subnormal block pivot correction.

Both paths advanced 2462.8640844 s (6.844e-11 initial free-fall times)
from the same Run 110 step 954 to 136594465397000 s. All 51
[endpoint arrays](endpoint.csv) agreed exactly. The two step logs
match through column 14, including the compensated time, error estimate,
H₂ closure and energy ledger. Both runs repeated step 964 exactly from
disk. These checks cover ten steps at one density.

| Measurement | [main](old/steps.csv) | [candidate](new/steps.csv) |
|---|---:|---:|
| First advance, s | 1637.64 | 5418.66 |
| Julia reported compilation within first advance, s | 1562.19 | 5345.60 |
| Steps 956–964, s | 525.50 | 533.14 |
| Warm cumulative allocations, decimal GB | 17.619 | 17.719 |
| Warm garbage collection, s | 2.54 | 2.43 |
| Warm Newton / GMRES iterations | 99 / 478 | 99 / 478 |
| Warm H₂ transfers | 36 | 36 |

Wall seconds are measured inside advance_step!, excluding checkpoint
I/O and energy verification. Allocation counts in detail.csv are
cumulative. During compilation the candidate reached a sampled RSS of
17.66 GiB. Candidate ran first, then main, with another core running
the original simulation. Compilation costs depend on cache availability.
A single comparison at this load cannot distinguish a 1.45% warm
slowdown from timing noise. There is no demonstrated single-core
benefit here. Leave the bundle out pending more targeted evidence.

## Reproduction

Use two separate exports of e888c654 including src, subpackages,
Project.toml, scripts, configs, data, test and docs/verification/h2.
Copy the same Julia 1.12.6 Manifest.toml to both. Apply the checked
patch to the candidate export only. From each export in turn run
with absolute paths to this directory AUDIT, verified input tables LIT,
and Run 110 B as in the [previous benchmark](../README.md). Choose
a fresh OUT per invocation.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
julia --project=. --startup-file=no --compiled-modules=existing \
    "$AUDIT/interval.jl" "$LIT" "$B" "$OUT"
python3 -B scripts/compare_cloud_states.py "$OLD/step-964.h5" "$NEW/step-964.h5" > endpoint.csv
```
