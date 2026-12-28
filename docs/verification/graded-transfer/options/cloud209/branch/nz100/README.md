# Comparing early accretion in nz100 and Run 110

The [summary](summary.csv) uses accepted steps after the first reported
0.1 solar masses (steps 456 and 3607 respectively). The first window ends
at the first accepted endpoint at least 40 million seconds later. Both
advance about 1.1e−6 of the [209-zone initial free-fall time](../front/mesh60/README.md).
The second window ends upon first reporting at least 0.2 solar masses.
Divide summed accepted durations by summed solver wall seconds to include
rejected attempts. Output and checkpoint I/O outside advance_step! are excluded.

| Run | Steps to 0.2 | Median dt (s) | Mean wall (s) | Total wall (h) | Physical s per wall s |
|---|---:|---:|---:|---:|---:|
| Eulerian nz100 | 47 | 1,062,185 | 5.35 | 0.070 | 199,754 |
| Run 110 | 1,283 | 23,077 | 80.98 | 28.86 | 434 |

The ratio of **mean** accepted durations is 30.4 and the ratio of mean
costs is 15.1, giving a 461-fold throughput difference. The duration-based
window gives 435-fold, with final reported masses 0.1883 and 0.1897.
Steps with retries account for 7.8% of Run 110 wall time to 0.2.
Median accepted Newton counts are 14 and 10, respectively.

The external run banner reports 66a17d2d. Its checkpoint 500 records
four chunks and dterr_rtol 0.02. Run 110 uses the archived f441d875
solver with 209 zones, one worker and 0.0003125. Both use Newton tolerance
1e−6, GMRES tolerance 1.5e−5 and H₂ coupling tolerance 1e−6.
Controller definitions, initial conditions and physics can differ across
revisions. The first external step reports central density 1.85e−18
g cm⁻³ versus our starting 3.41e−21. The external driver selects the face
before a nearby shock or falls back to a subsonic core. Run 110 reports
the contiguous Mach < 0.1 core. At the mass endpoint the central temperatures
are 76,584 and 111,937 K. These differences preclude attributing the gain
to any one option or inferring equivalent accuracy.

Reproduce with Python 3 using the original run directories, in this order.
The external CSV is rounded, so sum dt_s instead of differencing t_s.

    python3 compare.py /path/to/eulerian_abn02_death_nz100 /path/to/branch675/cloud209
