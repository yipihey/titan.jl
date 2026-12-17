# Crossing 2,000 K with neutral HD exchange continuous

[Run 96](start/README.md) starts from z = 19. The
[IR retry replay](after/README.md) investigates an artificial
output clock on a different branch.

[Matched profiles](report/rate/profiles.csv) · [Radiation control](report/controls.csv) · [Time refinement](report/native/refinement.csv) · [Restart, trials and ledgers](capture.tar.xz)

## Controlled comparison

Run 95 used solver `5cca66b4375fc5eb9ce5d0da346754240602c9fc`.
Start both trials from the same step 422 checkpoint, with all 101
shells cooler than the new intersection. Keep all equations, tolerances,
grid, molecular tables and initial proposal. The rate-only replay
installs the exact revised switch in that solver in a dedicated Julia
process. It checks source digests and verifies that the only method
change is the comparison temperature. The combined trial uses
`6607545c565d626c57a2536a90d3b4e5048c1388` with revised continuum
exchange arithmetic and gas correction as well. Both use the original
LW checks. These are experimental branches of a single saved state.

The comparison ends at the exact two-part Run 95 step 451 clock,
48,549,329.421857804 s after the restart. The archive retains the
prefix through trial step 461 in each branch. Original, rate-only
and combined results include work spent on rejected attempts.

| Measurement | Original | Rate only | Combined |
|---|---:|---:|---:|
| Accepted TR-BDF2 steps | 29 | 39 | 39 |
| Stage retries | 19 | 0 | 0 |
| Time error retries | 8 | 2 | 2 |
| Linear iterations | 7,301 | 2,898 | 2,900 |
| H₂ transfers | 280 | 225 | 225 |
| Shells above 2,000 K | 0 | 17 | 17 |
| Central fraction of D in HD | 0.963209 | 0.960949 | 0.960949 |
| Sum of absolute energy imbalances / escaping H₂ energy | 1.56 × 10⁻⁸ | 1.51 × 10⁻⁸ | 1.56 × 10⁻⁸ |

[Rate-only work](report/rate/work.csv) · [Combined work](report/cross/work.csv)

The rate-only branch used 60.3% fewer linear iterations. Maximum
absolute differences from Run 95 were 0.00182 K in temperature,
1.02 × 10⁻⁶ in the fraction of hydrogen nuclei in H₂ and 0.00226
in the fraction of deuterium nuclei in HD. Differences include
the response of the adaptive timestep. The two trials agree to
4.73 × 10⁻¹⁰ K and 1.90 × 10⁻¹⁴ in HD at this clock.
The [thermal balance discrepancy](../README.md) remains substantial.

The first shared step, 423, used the same duration in all cases.
The maximum temperature difference was 2.23 × 10⁻⁶ K and the HD
fraction difference 4.14 × 10⁻⁵ for the rate change alone.
This first step tests the earlier rate switch. The later comparison
tests the original stall.

## A separate test of the native timestep

The archived clock is unusually demanding. At combined step 436 the
time remaining is 2,306,217.059151931 s to displayed precision. A
single Float64 duration misses the target by about 7 × 10⁻¹¹ s.
The offline comparison repeatedly shortens durations to land exactly
without changing a saved clock. Its last accepted step is 0.077 s.
Subsequent step growth from such a cap can be expensive. Keep this
output schedule out of the continuous production calculation.

Restart separately from combined step 436 at 1,991.18762 K.
First repeat the capped step 437. Julia state equality and h5diff
both pass. All decision and energy fields match. The cold restart
performs six line transfers. The warm step performed five and reused
one identical endpoint field from the transient cache.

Starting again from 436, allow the full controller proposal of
2,341,100.823719289 s. Compare with two and four equal subdivisions
to exactly the same physical time. The proposal advances about
34,884 seconds beyond the Run 95 comparison clock. All three
calculations accepted every stage with no retries. Exactly 25 shells
are above 2,000 K in all three final profiles.

| Substeps | Central T (K) | Linear iterations | Step wall time (s) | Absolute imbalance / escaping H₂ energy |
|---:|---:|---:|---:|---:|
| 1 | 2,000.142016 | 152 | 29.2 | 1.49 × 10⁻⁹ |
| 2 | 2,000.137709 | 200 | 35.2 | 1.52 × 10⁻⁷ |
| 4 | 2,000.136863 | 286 | 64.6 | 8.92 × 10⁻⁸ |

[Native work](report/native/refined_work.csv) · [Central states](report/native/refined_states.csv)

Successive maximum temperature differences fall from 0.00431 to
0.000968 K. Density differences relative to the coarser peak fall from
4.12 × 10⁻⁵ to 1.06 × 10⁻⁵. H₂ fraction differences fall from
5.45 × 10⁻⁷ to 1.42 × 10⁻⁷ and HD fraction differences from
2.79 × 10⁻⁷ to 7.60 × 10⁻⁸. Energy imbalance does not decrease
monotonically. In the two-step trial the gap between escaped and
held line energy is 6.66 × 10³⁵ erg, comparable to the total
imbalance of 6.92 × 10³⁵ erg. The smallest imbalance on one step
cannot establish superior accuracy. This short convergence test
does not establish accuracy over the collapse or at other mesh sizes.

Wall times use the step timers in one Julia process after the
restart check. The longer control runs include different cold
compilation costs and brief scheduling pauses for viewer checks.
Use the linear work counts for those comparisons. Full compilation
of Titan itself took about 15 minutes and briefly exceeded 19 GiB
resident on this host. The combined replay reported a process peak
of about 2.8 GiB. Cold compilation is a separate efficiency issue.

## Solver checks

The experimental checkout passed smoke, workflow, solver (12,691
checks), production (518) and unit tests (26 for the join and 262
other checks). The 12-zone Eulerian CLI check reached step 2 and
released its writer lock. It used analytic H₂ cooling. The replays
above used the coupled H₂ line solver and collision-induced absorption.
The CLI test alone would not exercise that combination.

## Reproduce

Follow the [parent environment and table setup](../README.md).
Use the verification checkout for these commands. J and X point
to the original and experimental solver checkouts in the same
repository. The rate-only process reads the experimental source
from Git. Each command uses a single Julia thread and single-threaded
numerical libraries. The original diagnostic jobs also requested a
second, later target. The archive ends before that extension and the
`--match` option reproduces just that prefix.

```sh
set -eo pipefail
p=docs/verification/z19-wide/three-body/hd-cycle/join/intersection
work=$(mktemp -d)
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
(cd "$X" && for tier in smoke workflow solver production unit; do bin/titan test "$tier"; done)
(cd "$X" && bin/titan run eulerian --out "$work/eulerian" --nz 12 --steps 2 --existing-cache)
(cd "$X" && bin/titan status "$work/eulerian")
(cd "$p" && shasum -a 256 -c steps.sha256)
(cd "$p/results" && shasum -a 256 -c archive.sha256)
tar -xJf "$p/steps.tar.xz" -C "$work"
tar -xJf "$p/results/capture.tar.xz" -C "$work"
src="$work/capture"
python3 -B test/check_hd_refinement.py --match "$work/steps" "$src/rate" "$src/cross" "$work/report"
python3 -B test/check_hd_refinement.py --native "$src/cross" "$src/native" "$work/report/native"
diff -r "$p/results/report" "$work/report"

julia --startup-file=no --project="$J" --compiled-modules=existing -t1 test/hd_rate_only.jl "$LIT" "$work/steps" "$work/rate" --match
julia --startup-file=no --project="$X" -t1 test/hd_crossing.jl "$LIT" "$work/steps" "$work/cross" --match
julia --startup-file=no --project="$X" --compiled-modules=existing -t1 test/hd_refine.jl "$LIT" "$work/steps" "$work/cross" "$work/native"
python3 -B test/check_hd_refinement.py --match "$work/steps" "$work/rate" "$work/cross" "$work/check"
python3 -B test/check_hd_refinement.py --native "$work/cross" "$work/native" "$work/check/native"
```
