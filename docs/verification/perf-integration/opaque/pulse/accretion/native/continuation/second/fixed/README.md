# Equal-duration replay of the shell 126 pulse

Does the opaque H₂ treatment change the emitted optical pulse when the
time grid is identical? The [adaptive comparison](../README.md) found
a 1.02% discrepancy relative to peak optical luminosity outside shell 126.
The largest discrepancy occurred during the decline at screened step 6190.

Both offline trials start from the same unchanged Run 110 checkpoint
6162. Both use 9dabf9be, with only the opaque-core option changed. They
use Run 110's next 33 accepted durations through 6195, spanning
3,243,318.773 seconds (9.013e−8 initial central free-fall times).
No later state enters either evolution. The [driver](replay.jl) supplies
each duration as the next proposal and upper bound. All normal error
and physical acceptance tests remain in force. A retry or a different
two-part clock fails the experiment. Neither path retried. This removes
the expense and history of rejected proposals, so compare costs only
between these two replays.

The full replay matches every original /state array under h5diff over
all 33 steps. The [state comparison](states.csv) measures the maximum
difference in optical luminosity outside shell 126 between the two
replays as 1.29e−12 of the full sampled peak. The largest fractional
temperature difference at any shell is 9.62e−13. Maximum normalized
differences in H₂ abundance and optical flux are 7.53e−14 and 3.29e−12,
respectively, using the peak absolute full value of each field per
step. The maximum stage H₂ closure metric is 1.76e−7, below 1e−6.

This isolates the direct effect of screening on this time grid. The
adaptive comparison also inherited different earlier trajectories.
It is sensitive to step selection and cannot by itself establish
which time grid better resolves the pulse. The fixed trials do not
measure temporal or spatial convergence.

| [Solver work](steps.csv) | Full | Screened |
|---|---:|---:|
| Wall seconds | 2892.04 | 1743.50 |
| Wall seconds after the first call | 2730.49 | 1623.51 |
| H₂ transfers | 132 | 132 |
| Newton iterations | 375 | 390 |
| GMRES iterations | 2724 | 2835 |
| Cumulative allocated GB after the first call | 28.64 | 30.48 |
| GC seconds after the first call | 2.73 | 2.98 |

Both ran sequentially with one thread alongside the live one-thread
Run 110. The timings exclude replay setup and checkpoint output.
Cumulative allocated bytes are not resident memory. The additional
Newton work is concentrated at steps 6164–6167. At step 6165 alone
the screened replay needed 29 iterations versus 14 in the full replay.
Despite the extra work screening was 1.66 times as fast overall.

## Reproduction

From the analysis checkout set SOLVER to a separate checkout of
science-cloud209-screen at 9dabf9be, B to Run 110, LIT to the table
directory and OUT to a fresh directory. Use Julia 1.12.6 with the
same existing package image as the native comparison, and h5dump
and h5diff on PATH.

    export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
    f=docs/verification/perf-integration/opaque/pulse/accretion/native/continuation/second/fixed
    mkdir -p "$OUT"
    for mode in full screen; do
        julia --project="$SOLVER" --startup-file=no --compiled-modules=existing "$f/replay.jl" "$B" "$LIT" "$OUT/$mode" "$mode" || exit 1
    done
    PYTHONPATH=scripts python3 -B "$f/analyze.py" "$B" "$OUT" "$OUT"
