# Run 110 surface crossing from step 6046

The full-transfer path and two research branches advanced 5,728,103.236 s
(66.30 days, 1.592e−7 of the initial central free-fall time) from the same
209-zone state and controller through a change of accretion shock face.
All landed at 136594603667000 s with zero low part and unchanged timestep
tolerance 0.0003125. Only the full-transfer path belongs to Run 110.

| [Path](work.csv) | Solver s | Physical s per solver s | Accepted | Error retries | H₂ transfers | GMRES |
|---|---:|---:|---:|---:|---:|---:|
| f441d875 full | 5815 | 985 | 72 | 2 | 299 | 4114 |
| 9dabf9be screened | 3126 | 1833 | 72 | 2 | 298 | 4157 |
| 2924a3c5 screened with post-retry growth hold | 3114 | 1839 | 72 | 2 | 298 | 4143 |

Screening improved throughput by 1.86×. Each run used one Julia and
one BLAS thread. The research branches ran sequentially, overlapping
the full calculation. Times include startup inside accepted solver calls
and retries, excluding checkpoint and Explorer I/O. The full path resumed
while the two experiments branched. Their initialization costs and first
transfer counts can differ. A single 0.37% timing difference between
screened paths provides little evidence of a benefit from the growth hold.

## Physical agreement

The reference surface mass grew from 0.30878 to 0.31881 solar masses.
In shell 126 the temperature rose from 2521 to 2938 K while the fraction
of hydrogen nuclei in H₂ fell from 0.5264 to 0.1149. The [shock brackets](crossings.csv)
overlap for all paths. The nominal radii are face locations in solar radii.
The change of diagnostic face is discrete, so interpolation of surface
mass can amplify a small shift in sampling time.

With screening alone the maximum fractional temperature difference over
all cells at the [endpoint](endpoint.csv) is 9.35e−13. The maximum absolute
H₂ fraction difference divided by its peak reference value is 4.08e−14.
The escaped H₂ energy totals about 1.182e43 erg for each path. The
maximum difference in the sampled optical luminosity outside shell 126
is 5.87e−12 of the reference peak for screening alone, rising to 3.98e−4
with the growth hold. The latter changes the integrated signal by −1.97e−6
in relative terms. These measurements cover one crossing.

[Errors](errors.csv) use linear interpolation on the union of the
[accepted times](curves.csv), with elapsed seconds measured from the
two-part initial clock. Each L column uses optical radiation group 2
flux at the outer face of the specified shell times its area, divided
by 3.828e33 erg/s. Temperatures are in K and abundances are dimensionless.
The maximum absolute difference is normalized by the largest absolute
sample of the baseline. Integral differences use trapezoidal integration
and endpoint differences use the common final clock. The [solver history](solver.csv)
includes all accepted calls in the window.

## Reproduction

Use the checkout revisions above, Julia 1.12.6 with existing package
caches, the original H₂ tables, and one thread for Julia and numerical
libraries. PARENT is a preserved Run 110 directory at step 6046. The
[checker](audit.py) verifies the original checkpoint hash and all three
initial states, controller groups and metadata. Set the common arguments
in each solver checkout and use a fresh path for each experiment.

    set -- --existing-cache --h2-tables "$LIT" --every 1 --snap 1 --steps 1000 --until 136594603667000 --wall 28800
    # f441d875 on an independent full copy of PARENT
    bin/titan resume "$REF" "$@"
    # 9dabf9be
    bin/titan branch "$PARENT" --out "$SCREEN" --h2-opaque-core "$@"
    # 2924a3c5
    bin/titan branch "$PARENT" --out "$HOLD" --h2-opaque-core "$@"

From the analysis checkout with h5diff and h5dump on PATH, choose a
fresh output directory. The audit checks the local Explorer data against
the solver and checkpoint fields for all 216 accepted frames. It also
accepts longer runs containing the exact scheduled endpoint.

    mkdir -p "$OUT"
    PYTHONPATH=scripts python3 -B docs/verification/perf-integration/opaque/pulse/accretion/native/continuation/audit.py "$REF" "$SCREEN" "$HOLD" "$OUT"

## Nuclear fuel before appreciable burning

The [inventory check](fuel.py) reads all 5438 Run 110 diagnostic rows
from steps 681–6118. The largest absolute discrepancy between the sum
of the six recorded nuclear powers and the recorded total, divided by
the sum of absolute component powers, is 5.04e−16 or less. Rows with
zero component norm have exactly zero total. This verifies accounting,
not reaction rate accuracy.

The first positive D + p contribution occurs at step 2742 when the
maximum temperature passes the network evaluation threshold of 100000 K.
It contributes only 2.68e−23 solar luminosities then and 3.39e−17 at
6118. Do not classify this software threshold as deuterium ignition.
The [sampled states](fuel.csv) span steps 2741–2743 and 6047–6118.
The largest absolute departure of the 19-isotope sum Σ AᵢYᵢ from one
is 4.02e−13 across these states. The small systematic drift warrants
tracking through later burning. No abundance was rescaled. D/H here
means Y_d/Y_p by number, and He3_max is the maximum molar abundance
over all zones. The audit also verifies the Explorer mass fractions
of ¹H, D, ³He, ⁴He, C, N and O at Float32 log precision.

    PYTHONPATH=scripts python3 -B docs/verification/perf-integration/opaque/pulse/accretion/native/continuation/fuel.py "$REF" "$OUT/fuel.csv"

[The next 231 days](second/README.md) test screening through another crossing and quantify divergence in accepted clocks.

[Two further shock crossings](third/README.md) compare 463 days of accretion and measure the integrated absolute radiation differences.
