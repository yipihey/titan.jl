# Comparing early accretion in nz100 and Run 110

## December 29 live run, using comparable surfaces

The external directory has been reused. The [new comparison](surface.csv)
starts after step 317 of nz100 and step 3594 of Run 110, when each first
reports 0.1 solar masses. Use Run 110's M_surface to match the external
M_star_Msun criterion (the face before a nearby shock, with a subsonic
fallback). This differs from the older comparison below.

    python3 compare.py --surface /path/to/eulerian_abn02_death_nz100 /path/to/branch675/cloud209

| Through 0.3 solar masses | nz100 | Run 110 |
|---|---:|---:|
| Accepted steps | 60 | 2308 |
| Physical seconds | 103089325 | 98093991 |
| Fraction of Run 110 initial free-fall time | 2.865e−6 | 2.726e−6 |
| Median accepted step (s) | 976350 | 23538 |
| Mean accepted step (s) | 1718155 | 42502 |
| Mean solver seconds per step | 6.15 | 82.22 |
| Solver seconds including retries | 368.84 | 189770.13 |
| Physical seconds per solver second | 279499 | 517 |
| Central temperature (K) | 77389 | 114015 |

The first accepted endpoint crossing each target includes some overshoot.
The throughput ratio is 541, with factors of 40.4 in mean step duration
and 13.4 in cost per step. Stopping instead after at least 40 or 80 million
seconds gives ratios of 579 and 563. On Run 110, counting accepted rows in
step_errors.csv for steps 3595–5902 gives 1525 maxima in radiation group 2
(E,2) and 637 in molecular abundance (x,2). Rejections alone explain little
of the difference. Even steps with retries total only 10.9% of our wall time.

Checkpoint 375 of nz100 records four chunks, TOV 1PN gravity and a 0.02
timestep tolerance. Run 110 uses one worker, Newtonian gravity and 0.0003125.
The initial central densities also differ as described below. The temperature
gap warrants a common-input refinement study before adopting these settings.

## Earlier nz100 trajectory with the default Run 110 core mass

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

## Would the upstream shock weighting reach our limiting cells?

The [detector audit](shock.csv) applies the unmodified two-shell detector
from c1aec9a9 to consecutive accepted Run 110 checkpoints 3594–5902.
It detects a pair in 2238 of 2308 steps. Only 61 recorded maxima lie in
a field and shell affected by the pair rule (51 temperature, 9 H⁺,
1 H₂). None of the 1525 optical maxima qualify. The detector's hot
shell and the diagnostic surface are different indices.

This is an overlap count on fixed accepted states. The test excludes
rejected trial states and cannot predict a new trajectory, a second
largest error, or a different shock width on 100 zones. It isolates
the pair rule from other changes to weights, tolerances and step growth.
Run with the pinned commit available locally and the archived environment.

    julia --project="$QT" --startup-file=no docs/verification/graded-transfer/options/cloud209/branch/nz100/shock_overlap.jl "$B"
