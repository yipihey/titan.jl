# Refining the trajectory up to the time of Run 63 step 599

The [trial](sequence.csv) starts from the identical checkpoint at
580 and passes through all 16 midpoints and all 16 endpoints of
the [original distributed trial](../early/sequence.csv). Both clock
parts match at every target. The controller can take extra steps.
The longest fine step is half of its corresponding coarse interval.

| Largest absolute or relative difference | Across 16 common times | At the last time |
|---|---:|---:|
| T (K) | 18.19 | 0.4183 |
| T relative | 0.2095% | 0.00377% |
| Density relative | 0.3702% | 0.00773% |
| Group 1 energy relative | 0.6332% | 0.2043% |
| H₂ fraction absolute | 0.00455 | 0.0000330 |
| HD fraction absolute | 0.00599 | 0.0000170 |

The [paired differences](refinement.csv) compare the coarse and
fine distributed solutions. The [other differences](changes.csv)
compare the fine solution with the archive. Shell 28 ends with
0.0803391 erg cm⁻³ vs 0.0803456 in the coarse trial and 0.0007502
in the archive. The transport effect there is much larger than
the sensitivity to this time refinement. Earlier differences in
the gas are larger than those at the endpoint. Two resolutions
do not establish the converged trajectory.

The trial used 61 accepted TR-BDF2 steps, 674 Newton iterations
in accepted attempts, 5,165 GMRES iterations and 306 H₂ transfers
including retries. Local step 618 has one solver retry with 250
GMRES iterations in total. The [stage trace](link.csv) records
only the accepted pair on this step. It cannot identify the
earlier failed equation. No time error retries occurred.
[Timing](cost.csv) totals 2,587 s including compilation.

Across 122 [recorded stages](coupling.csv) no power bounds or
directional positivity checks failed. The maximum history error
was 2.66 × 10⁻¹⁴ rounded up. Total H₂ escape was 1.296184 × 10⁴³
erg. The sum of absolute imbalances divided by that energy was
1.37 × 10⁻⁷. Reproduce with the [half-step protocol](../README.md#refinement-protocol).
The [hashes](files.sha256) identify the retained local trial.
