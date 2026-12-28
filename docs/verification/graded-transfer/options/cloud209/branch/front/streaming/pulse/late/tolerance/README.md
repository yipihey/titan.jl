# How much time does the timestep tolerance buy?

On Run 110's 209-zone grid, using nz100's nominal 0.02 tolerance
increases throughput by 2.19 times over this interval. That accounts
for only a small part of the [cross-run difference](../../../../../nz100/README.md).
These short replays start from the same proposal, so controller growth
limits matter. They cannot predict the speedup of a long trajectory.

Each replay begins at checkpoint 4915 and ends at the two-part clock
(136594543667000, 0) of checkpoint 4931. The duration is 789299.9826741742 s
or 2.194e−8 of Run 110's initial free-fall time. Only solver.dterr_rtol
changes. The 0.25× case had one error rejection. All four final steps
reproduced exactly after checkpoint reload. The baseline also reproduced
the archived [endpoint fields](endpoint.csv) exactly.

| Tolerance | Steps | H₂ transfers | Solver seconds | H₂ at accepted clocks | H₂ on union of clocks |
|---|---:|---:|---:|---:|---:|
| 0.000078125 | 32 | 134 | 2748 | reference | reference |
| 0.0003125 | 16 | 65 | 1353 | 0.0324% | 0.129% |
| 0.00125 | 10 | 41 | 910 | 0.0397% | 0.244% |
| 0.02 | 6 | 25 | 618 | 0.0537% | 1.320% |

The last two columns give maximum absolute differences in the fraction
of hydrogen nuclei bound in H₂ in shell 120, divided by the reference
peak. [Accepted clocks](accepted.csv) sample each trial at its own
accepted times and interpolate the tight replay linearly. The
[union](fine.csv) also samples between trial steps using linear
interpolation. At 0.02 the difference is much larger between steps.
This matters when reconstructing events from Explorer samples. Neither
metric measures the exact solution. Both involve sampling error and the
tight path itself needs refinement. At the shared endpoint, where no
interpolation is required, the 0.02 trial differs by +7.55e−6 in H₂
fraction and −0.794 K in shell temperature. At 0.00125 the differences
are +5.19e−7 and −0.0549 K. Test 0.00125 over more fronts before
considering a production change.

[Cost](cost.csv) includes Julia compilation inside the timed solver calls,
excludes the separate restart check and excludes checkpoint I/O. Warm
bytes sum allocations after the first step, not resident memory. Each
path used a fresh one-thread process alongside the live solver. Machine
load varied. [Work counts](work.csv) are more portable. The four x*
directories retain the input hashes, per-step timings and solver details.
In [curves](curves.csv) temperatures are in K, H₂ is dimensionless and
L fields are optical luminosities in solar units at the indexed shell's
outer face. Endpoint indices are one-based and values use cgs units.

## Reproduction

Use the [parent replay environment](../../README.md), archived solver
f441d875, Run 110 and fresh output directories. Set one Julia and BLAS
thread. Run from the analysis checkout.

    t="$d/late/tolerance"
    mkdir -p "$OUT/results"
    for m in 64 4 1 0.25; do
        julia --project="$QT" --startup-file=no --compiled-modules=existing "$t/replay.jl" "$LIT" "$B" "$OUT/x$m" "$m" || exit 1
    done
    PYTHONPATH=scripts python3 -B "$t/analyze.py" "$B" "$OUT" "$OUT/results"

The [next shell study](next/README.md) tests the same fourfold change and a one-step growth limit after error rejection.
