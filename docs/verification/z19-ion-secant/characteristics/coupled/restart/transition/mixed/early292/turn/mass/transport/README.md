# Where does the hot cloud spend its time?

Two coupled replays of the [same eight substeps](../README.md)
identify H₂ line transfer as the first target for speed. This is
the molecular cooling calculation. Weak Lyman–Werner dissociation
in group 3 is a separate process. Both replays retain the original
line solver, all radiation groups and all tolerances. The separate
line experiment below tests a faster implementation on saved states.

## Coupled measurements

After the first substep, seven steps advance 2,174.129 s. Each run
uses 56 Newton iterations, 203 GMRES iterations, 35 fresh H₂
transfers, seven reuses and 483 IR transport calls. There are no
retries. The [timings](results/warm.csv) include work inside the
step timers, including about 0.24 s of further compilation in each.
Peak process RSS includes cold startup and profiling.

| Version | Solver samples in H₂ | Step time | IR time | Total allocated | IR allocated | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|
| Reference | 13,539 / 18,624 | 150.87 s | 5.06 s | 4.59 GB | 3.22 GB | 6.92 GB |
| IR storage trial | 14,667 / 20,051 | 160.97 s | 4.80 s | 3.01 GB | 1.64 GB | 7.56 GB |

[Inclusive sample counts](results/samples.csv) use the Julia
`advance_step!` wrapper as denominator. Of those in `_transfer!`,
over 99% also appear in the formal solution. The profiler requested
a 5 ms interval and retained frames with at least 30 samples in
the printed reports. The [IR timers](results/transport.csv) cover
`transport!`, excluding material coefficient preparation. These
measurements cannot isolate the cost of group 3 within Newton.

The storage trial cuts cumulative allocation by 34.4%. Its observed
peak RSS and elapsed time increased. These are single runs on a
shared machine with overlapping compilation and other work.
There is no evidence here for a whole-step speedup or a reduction
in required RAM. Keep this path experimental.

## Exact work reduction for H₂ lines

The [whole-ray method](../../../../../../../../../ray-support/README.md)
omits only frequencies outside every existing shifted line profile
on **both** legs. A shell with zero local line opacity still has
to propagate a signal from another shell. The independent
[support check](lines/support.csv) examines every shell, frequency
and sign. Both versions retain the same six-width cutoff, 415 global
frequency samples, 100 rays and 231 transitions.

| Input | Reference | Whole-ray interval | Time saved |
|---|---:|---:|---:|
| Parent 291 | 3.115 s | 2.489 s | 20.1% |
| Eight-step endpoint 299 | 3.093 s | 2.478 s | 19.9% |
| Run 68 endpoint 323 | 3.015 s | 2.452 s | 18.7% |

The two endpoints are refinements at the same physical time.
[Median times](results/lines.csv) include a complete statistical
equilibrium solve and diagnostic sweep, excluding state extraction.
Each input has one warmup and [four timed pairs](lines/timings.csv)
with alternating order. Each pair converged in three iterations at
the existing 10⁻¹² tolerance with identical solver statistics and
allocated bytes. All [nine arrays](lines/fields.csv) matched bit
for bit, including populations, energy exchange and luminosity.
The populations also matched each archived state exactly.

Multiplying the measured line fraction by the paired savings
suggests roughly 14% less step time if the same speedup holds
for all stage transfers and everything else costs the same.
The [coupled trial](coupled/README.md) measured 14.0% here and
11.1% with adaptive steps and three retries.
A [different coupled window](../../../../../../../../../ray-support/README.md#coupled-replays)
on Run 63 saved 6.54%. The candidate's [prior production checks](../../../../../../../../../ray-support/README.md#additional-regression-checks-on-the-candidate)
also record four outstanding D1 failures.
Exact agreement tests the implementation
at fixed quadrature and cutoff. It does not establish convergence
of that discretization or the physical validity of the cloud.

## IR storage and coefficient reuse

For the unsubdivided grid each chord starts with one incoming
boundary strip. A directed segment can split at most one incoming
strip because only one input edge can straddle the outgoing corner.
Each chord leaves at least one outgoing time strip. Thus the old
count plus one per directed segment bounds the new spatial history.
The experiment reserves that many entries and reuses analytic
coefficients for parallel strips of equal travel time. It keeps
every strip and retains the original history reduction rule.

[Prescribed sweeps](results/prescribed.csv) use both stages of
each archived step, three passes per call, and rotate measurement
order. Median times for full histories at eight steps were 30.52 ms
original, 28.83 ms reserved and 19.86 ms with coefficient reuse.
At 32 steps the medians were 35.65, 33.78 and 22.57 ms.
The compact Newton inputs show little change. The coupled trial
uses the optimization only when retaining a full history.

Each prescribed test checks all strips, moments and pressures at
the bit level, including a directional derivative for the compact
input. The [coupled checks](results/equality.csv) compare both
replays to the archived eight-step solution for all steps including
warmup. Controller decisions, material states, profiles, angular
histories and the energy records match. Implementation metadata
is checked separately. Reconstructing both histories independently
gives 975,795 identical strips at the endpoint.

## Reproduction

Use the [parent environment](../README.md#reproduction) from this
verification checkout. Install Julia 1.12.6 and use solver
`7dafa1ed41e8c15c987782523e3d5d6bf12e268e`. The first command
checks the [archive](archive.sha256), regenerates the summaries,
runs the synthetic tests and rebuilds the angular histories.
The second reruns the experiments, with RAY_SOLVER pointing to
`9f4d8dab316e88be712255e67043b087dfd72b57`. Use fresh output paths.
It extracts the exact parent files to preserve their input hashes.
The runner uses one CPU thread per process and runs sequentially.

```bash
bash test/verify_core_transport.sh "$SOLVER" "$OUT/check-transport"
bash test/verify_core_transport.sh "$SOLVER" "$OUT/new-transport" "$RAY_SOLVER" "${inputs[@]}"
```

The original timing processes partly overlapped. Fresh timings,
sample counts, memory high water marks and HDF5 file hashes may
vary. The new calculation checks scientific data directly.
