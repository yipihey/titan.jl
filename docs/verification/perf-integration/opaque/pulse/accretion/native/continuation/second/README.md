# Run 110 and screened transfer through the next heating pulse

Both runs continued from their own step 6118 after the [first crossing](../README.md).
They landed on a common two-part clock at 136594623667000 s after
20,000,000 s (231.48 days or 5.5581e−7 of the initial free-fall time).
Each used 287 steps. The [Explorer checks](../../../../../../../../RUNS.md)
and checkpoint audit covered all 574 accepted frames.

| [Work](work.csv) | Run 110 | Screening only |
|---|---:|---:|
| Solver wall seconds | 24059.30 | 12638.99 |
| Simulated seconds per solver second | 831 | 1582 |
| Error retries | 15 | 14 |
| Newton retries | 0 | 0 |
| H₂ transfers | 1224 | 1219 |
| Surface mass at final clock (solar masses) | 0.3521321734 | 0.3521321653 |

The measured speedup was 1.90×, including initial compilation inside
the solver and excluding checkpoint and display I/O. These single-thread
runs overlapped on one machine. The [shock crossing intervals](crossings.csv)
overlap. The [final state](endpoint.csv) differs by at most 0.084 K
in temperature over 209 zones and by 1.42e−5 or less relative to the
local temperature. Total escaped H₂ energy differs by about 3.9e−8
relative to Run 110. These comparisons do not bound the common model
or discretization error.

## Sensitivity to the timestep controller

At step 6163 the two [unrestricted growth factors](growth.csv) agree
to 1.1e−9 in absolute value. The reference midpoint took seven Newton
iterations across three solves. The screened midpoint took six across
two solves. The archived controller caps growth at 1.2 in the first
case and permits 1.205479 in the second. This explains the 1913 s
difference in step 6164. The [solver records](solver.csv) contain the
following independently accepted durations. Use physical time for
comparisons beyond this point.

The [optical luminosity outside shell 126](curves.csv) peaks at 786.20
and 786.28 solar luminosities, respectively. The largest difference
on the union of the accepted clocks is 8.04 solar luminosities, or
1.02% of the reference peak, 9,690,869 s into the interval. The
[time-integrated signal](errors.csv) differs by −0.0145%. Flux is
integrated over the outer face and the sampled histories use linear
interpolation as in the first comparison.

On the decline the screened solution reaches half of the reference
peak about 706 s earlier, or 1.96e−11 initial free-fall times. The
[interpolated offsets](fall.csv) at 75%, 50%, 25% and 10% are all
within 17 s of −706 s. The bracketing steps are 2302–4337 s long.
This is evidence for timing sensitivity. The two runs alone cannot
separate the direct transfer approximation from changes in the time
grid, and the interpolated crossing estimates are not independent
time measurements. Test identical prescribed clocks before inferring
a physical shift in this pulse.

## Reproduction

Use the two step 6118 runs from the preceding experiment. In f441d875
for REF and 9dabf9be for SCREEN, using the same package cache setup,
single thread and input tables, resume each separately.

    bin/titan resume "$RUN" --existing-cache --h2-tables "$LIT" --every 1 --snap 1 --steps 1000 --until 136594623667000 --wall 28800

From the analysis checkout, use a fresh OUT directory. The audit checks
both starting checkpoint hashes and the original shared step 6046.
Omit the hold directory to select the second interval.

    m=docs/verification/perf-integration/opaque/pulse/accretion/native/continuation
    mkdir -p "$OUT"
    PYTHONPATH=scripts python3 -B "$m/audit.py" "$REF" "$SCREEN" "$OUT"
    PYTHONPATH=scripts python3 -B "$m/second/phase.py" "$OUT" "$REF" "$SCREEN"

[The equal-duration replay](fixed/README.md) isolates screening on the archived time grid through the pulse decline.
