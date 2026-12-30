# Two more shock crossings with screened H₂ transfer

From the [second interval](../second/README.md) at step 6405, both
209-zone calculations advanced 40,000,000 s (463 days or 1.11162e−6
of the initial free-fall time) to exactly 136594663667000 s.
The [solver logs](solver.csv) and [work totals](work.csv) include
retries and any compilation inside the solver. File output is excluded.
These are concurrent one-thread histories on the same laptop.

| Measure | Run 110 | Screened |
|---|---:|---:|
| Accepted steps | 546 | 544 |
| Solver hours | 13.22 | 6.75 |
| Simulated seconds per solver second | 840 | 1646 |
| Transfers | 2357 | 2347 |
| Accuracy retries | 34 | 34 |
| Newton retries | 1 | 0 |
| Final surface mass (solar) | 0.416159941 | 0.416159913 |

The 1.96× speedup comes primarily from cheaper steps. Escaped H₂
energy differs by 7.37e−8 relative to Run 110. Both [crossing
brackets](crossings.csv) overlap, including the second crossing at
steps 6932 and 6931. The largest [endpoint](endpoint.csv) temperature
difference is 0.222 K at shell 129. The largest fractional change
in local temperature across all shells is 9.42e−5 or less.

The [curves](curves.csv) include the two initial states and all 1090
accepted frames checked against checkpoints and Explorer exports.
T is gas temperature in K and H2 is the stored molecular fraction.
IR and L are group 1 and 2 fluxes times spherical area at the
numbered shell's outer face, in solar luminosities. Compare at the
union of accepted times using linear interpolation on each history.

The largest [IR128 difference](errors.csv) is 8.19 solar luminosities
at 33224141 s, 2.44% of the reference peak or 6.29% of the local
reference luminosity. Integrating the absolute difference divided by
the integral of the absolute reference luminosity yields 0.0182%
for IR128 and at most 0.0214% across [all sampled bands and faces](pulses.csv).
This measure avoids cancellation across the pulse. It cannot detect
structure missed between accepted samples. The comparison supports
screening for integrated quantities in this window. Retain the full
reference for transient timing and the upcoming cold precursor, where
a small thermal difference could change the opacity sharply.

## Reproduce

Use the [parent instructions](../README.md) for the two solver checkouts
and table path. Resume both separately from their own step 6405 with the
same options, changing the target to 136594663667000. From the verification
checkout with Python 3.11, h5dump and h5diff, use a fresh output directory.

    p=docs/verification/perf-integration/opaque/pulse/accretion/native/continuation
    mkdir "$OUT"
    PYTHONPATH=scripts python3 -B "$p/audit.py" "$REF" "$SCREEN" "$OUT" --third
    PYTHONPATH=scripts python3 -B "$p/third/pulses.py" "$OUT"
