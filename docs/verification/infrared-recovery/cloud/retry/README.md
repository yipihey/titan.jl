# Why Run 97 cut its step from 529 s to 13 s

The [additional timing schedules](refinement/README.md) test the
sensitivity of the infrared flux to the requested comparison clocks.

Keep the coupled Lyman–Werner (LW) accuracy tests. The direct
photodissociation rate is small under the current shielding prescription,
but the timestep cut came from the infrared (IR) group. The existing
[IR correction](../../README.md) also works with Run 97's RACPPK H₂
spectrum. This test changes no production tolerances or input states.

[Attempts](attempts.csv) · [Gas balance](gates.csv) ·
[Accepted and rejected estimates](estimates.csv) · [Work and energy](work.csv) ·
[Matched profiles](profiles.csv) · [IR flux](faces.csv) ·
[LW exposure](exposure.csv) · [Archived cases](cases.tar.xz)

## Where the work went

Two independent observer runs reproduce the complete saved step 680
from checkpoint 679, including all 71 Newton updates and 255 GMRES
iterations. Neither the ordinary update test nor the residual check
after a small update failed on LW alone.

1. The first trapezoidal stage runs out of its budget of 25 field
   iterations. All 25 internal Newton solves converge. All require
   a separate gas energy check because a small combined gas and
   radiation residual can hide a large gas residual. Only correction
   23 passes that check and allows a new H₂ line field. Another gas
   solve is required with the refreshed field. The final two fail
   gas closure. This stage alone costs 110 GMRES iterations.
2. The controller halves the proposal. The next four rejections are
   time errors in shell 32 of IR energy. The largest LW time error
   among all five estimates is 5.42 × 10⁻⁹ against a limit of 1.2.
   The first attempt never reaches the estimator. The accepted
   12.7053 s step is limited by IR energy in shell 31.

The gas diagnostic divides |gas residual| × stage duration by
10⁻⁶ × shell mass × sound speed squared. Closure requires a ratio
at most one in every shell. For a combined row, subtract all six
radiation rows before testing. The columns without_1 through without_6
omit one term from that subtraction at fixed fields, then recompute
the maximum over all 101 shells. Separate gas equations are unchanged.
Omitting LW (3) leaves all 24 failures. Omitting IR (1) leaves zero,
with maximum ratio 0.636. This arithmetic isolates a contribution.
No state is accepted by omitting a term.

## Same inputs and same end time

The initial central temperature is 33,906.68 K. Each path advances
529.1600286062576 s from the same Run 97 checkpoint with the normal
acceptance tests. The only solver source change is ThermalClosure.jl.
It tries a correction to IR energy including the low word of its
compensated representation, checks the full residual again and retains
the original fallback. Constant uses the original angular history.
Shape also turns on reconstruction inside ray segments. The shape
trial with a midpoint target encounters three IR rejections starting
at 264.58 s. It needs ten accepted steps to hit both targets.

| Path | Accepted steps | Rejections | GMRES | H₂ transfers | Sum of absolute energy imbalances / gross H₂ escape |
|---|---:|---:|---:|---:|---:|
| Original with final time cap | 18 | 6 | 716 | 123 | 5.78 × 10⁻⁴ |
| Constant | 1 | 0 | 34 | 6 | 4.55 × 10⁻⁵ |
| Shape | 1 | 0 | 40 | 6 | 4.55 × 10⁻⁵ |
| Shape with midpoint target | 10 | 3 | 369 | 69 | 2.24 × 10⁻⁴ |

Work includes discarded attempts. The reference uses the actual
Run 97 steps 680–695 followed by two offline steps to reach the
exact comparison clock. Restarting with an empty line cache can
replace a reuse by a transfer. Wall times mix compilation and warm
work, so these counts cannot establish elapsed speedup. Exclude
Run 97 timings at 680, 710 and 711 from future benchmarks because
the worker was temporarily paused for diagnostics. Neither trial
nor capped reference is a continuation input.

Comparing the two shape paths, the largest absolute differences
are 0.00536 K and 1.75 × 10⁻⁷ in H₂ fraction (rounded up).
The largest IR flux difference is 0.262% of the one-step peak at
face 33. Comparing one-step shape to the capped original instead
gives 3.95% of the original peak at face 32. The original reference
is itself sensitive to the imposed final time.

| Face 32 sample | Elapsed s from Run 97 step 679 | Flux (erg cm⁻² s⁻¹) |
|---|---:|---:|
| Run 97 step 695 | 506.973 | 4.94582 × 10⁸ |
| Original after two short final caps | 529.160 | 5.16777 × 10⁸ |
| Run 97 actual step 696 | 553.922 | 4.99847 × 10⁸ |
| Shape | 529.160 | 4.92037 × 10⁸ |
| Shape with midpoint target | 529.160 | 4.91210 × 10⁸ |
| Run 98 actual step 650 | 457.376 | 4.91618 × 10⁸ |

Face 32 separates shells 31 and 32. The two caps of about 11.09 s
replace the natural interval of 46.95 s. The comparison can induce
a flux transient. The continuous [Run 98](../README.md) started at
z = 19 with both solver options. Its steps 649–654 span this interval
without rejections, taking 848–1,054 s each. Its flux stays within
0.02% of its value at 648. These are separate, unaligned observations.
Time convergence of the IR flux and spatial accuracy remain open.

## How much can LW chemistry change?

Use the same duration on every path. Multiply the peak forward
photodissociation rate at either endpoint by the duration. The
result bounds the integrated exposure per molecule only for linear
interpolation of the rates. It misses interior flashes, reverse
reactions, new formation and temperature feedback.

The maximum is 1.62 × 10⁻⁷ with the code's inclusive outward H₂
column. Fifteen shells exceed the shielding fit's 10,000 K range.
Excluding those shells gives 1.76 × 10⁻¹⁵. Without shielding the
estimate reaches 4.32 × 10⁹. This sensitivity warrants checking the
column geometry for an internal source before interpreting a late
dissociation front. At the endpoint LW energy reaches 14.0% of the
total radiation energy in the center. Small net molecular destruction
alone cannot justify freezing this band.

If further acceleration is needed, test a cheaper predictor against
the full coupled residual. For an interval Δt, check estimated defects
Δt |δẋ(H₂)|, Δt |δq| and Δt |δa| against the unused local budgets for
abundance, specific energy and velocity. Retain radiation transport
and the original acceptance tests. Return to the full solve whenever
a bound is unavailable. The [earlier heating probes](../../../lw-predictor/control/collapse/history/hot/README.md)
show why chemistry alone is insufficient. No new switch is warranted
by these data.

## Reproduce the comparison

From this verification checkout, use Bash, Python 3.11 and the HDF5
command line tools. All clocks are in seconds. Preserve both words
when comparing endpoints on the cloud clock of 1.37 × 10¹⁴ s.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cloud/retry
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/cases.tar.xz" -C "$w"
python3 -B test/check_hot_proposal.py compare "$w" "$w/report"
for f in attempts gates estimates work exposure profiles faces
do
    cmp "$p/$f.csv" "$w/report/$f.csv"
done
```

To regenerate the numerical data, point OLD and NEW to clean,
instantiated and precompiled Titan checkouts at
`829094450a96063e1a686579ca0192a8c74091a2` and
`c65077b53d199de2a43b4af495bbd7a31755e6ea`. Use Julia 1.12.6
and the verified input tables in LIT as for [Run 98](../README.md).
Run the commands sequentially. Each diagnostic runs in a fresh process.
The observer records intermediate values in memory without changing
the installed methods on disk. To make the input slice from the
original managed run, replace the copy with
`python3 -B test/check_hot_proposal.py capture "$R97" "$u/r97"` and
`python3 -B scripts/cloud_slice.py "$R98" 648 654 "$u/r98"`.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
u=$(mktemp -d)
cp -R "$w/r97" "$w/r98" "$u/"
julia --project="$OLD" --startup-file=no --compiled-modules=existing -t1 \
    test/lw_limits.jl "$LIT" "$u/observe" "$u/r97" r97 680
julia --project="$OLD" --startup-file=no --compiled-modules=existing -t1 \
    test/hot_control.jl "$LIT" "$u/r97" "$u/control" 679
julia --project="$NEW" --startup-file=no --compiled-modules=existing -t1 \
    test/hot_proposal.jl "$LIT" "$u/r97" "$u/trials" 679 \
    constant-1 shape-1 shape-2
python3 -B test/check_hot_proposal.py compare "$u" "$u/report"
for f in attempts gates estimates work exposure profiles faces
do
    cmp "$p/$f.csv" "$u/report/$f.csv"
done
```
