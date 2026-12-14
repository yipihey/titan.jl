# Why step 103 cost three times as much as 104

The [timed replay](cost.csv) from step 101 reproduced every accepted
state through 104 exactly, including the controller. Discard the
first step for timing because it contains compilation. Steps 103
and 104 cover the same duration, 4.13483438293e9 s each.

| Step | Wall (s) | Linear iterations | H₂ transfers | Cumulative allocations (GB) |
|---|---:|---:|---:|---:|
| 103 | 136.24 | 2,416 | 7 | 6.03 |
| 104 | 44.86 | 801 | 5 | 1.87 |

Relative to the Julia profiler's inclusive count on profile_step!,
the Jv routine accounts for 6,393/9,550 and 1,975/3,209 samples.
H₂ ALI accounts for 831 and 584 respectively. The convection response
accounts for 2,573 and 785. These samples can overlap. The highest
process RSS was 6.84 GB including compilation. The state, Newton
workspace and line workspace occupied 0.247, 20.76 and 2.07 MB by
summarysize. These object counts exclude compiler storage and
other caches.

A separate [linear trace](linear.csv) and [Newton trace](iterations.csv)
locate a costly retry. In solve 6, the midpoint correction at the
original proposed step, all 50 linear systems met their requested
targets. Each of the 25 iterations solved once and again with an
augmented mask. Together these took 900 GMRES iterations. The
[accepted fallback directions](cauchy.csv) reduced the merit from
4.01668e−6 to 3.97954e−6, less than 1%. The peak weighted residual
was in the gas energy equation, first at the centre and then in
shells 23–24. Elsewhere in step 103, 18 of the 115 linear solves
missed the requested target. The GMRES success flag records a
finite result, so the trace checks the target separately. The timestep
was retried. Focus on why the line search repeatedly selects this
direction before changing transfer fidelity or linear tolerances.
The trace alone does not establish a cause or a safe early exit.

## Which rows reject the Newton direction?

The [trial trace](trials.csv) reproduces both checkpoints exactly
and the three original trace tables byte for byte. For each trial
step length α it records the weighted residual norm split between
equations included in the linear solve and those omitted by its
active set. Their quadrature sum reproduces the full line-search
norm to 5.56e−15 relative over all 435 Newton trials. A finite
value in a masked row still counts in the nonlinear convergence
test. Retaining that test is important.

In solve 6 all 25 iterations used all 12 damping attempts. In
**298 of 300 trials**, the omitted equations alone exceeded the
line-search target. In 201 trials the included equations alone
would have met it. The largest component of the discrepancy
R(trial) − (1−α) R(start), using the fixed line-search weights,
was always in a masked radiation energy equation. Row 10 is group
3 (11.2–13.589935 eV, the Lyman–Werner band). The first iteration
points to shell 12, the remaining 24 to shell 3. The gas energy
equation was the largest residual **before** the trials.

For example, the first full step moves the signed scaled value of
that shell 12 equation from +2.28e−18 to −0.002195. At α = 1/2048,
the masked norm is 1.07e−6 and the remaining norm is 4.015e−6.
Together they exceed the 4.0167e−6 target. These are normalized
solver quantities. They do not directly measure gas heating or
the energy in the UV field. The difference from ideal contraction
can include nonlinearities and mapped step constraints as well as
linear error.

The [offline experiment](../../../../../scripts/cloud_masked_rows.jl)
keeps the masked variable corrections at zero, retaining all rows
in the GMRES minimization only when the active set grows. It leaves
the first linear solve, nonlinear thresholds and evolution equations
alone. The projected linear problem can be inconsistent. Compare
rejections, iterations and achieved time before interpreting its
output. Only compare fields when both clock components agree.
This diagnostic cannot supply a continuation checkpoint.

The first attempt at recording the trial used a nested reader that
reassigned the trial state while reading the reference. Discard
its endpoint comparison and ledger. Reference loading now has
independent scope. Require the trial step, its duration and the
full clock to agree before using its ledger. The optional final
argument selects the reference step without changing the proposed
duration. The full proposed step from 102 ends at the saved clock
of 104, after two equal half-steps in the original calculation.

## One full step against the archived halves

The [corrected replay](masked/comparison.csv) reproduced step 102
exactly. It then accepted the entire 8.26966876586e9 s proposal at
step 103. Both clock components matched the archived step 104.
The step counts and controller histories necessarily differ.
In [solve 6](masked/iterations.csv) the [first full Newton trial](masked/trials.csv)
reduced the norm from 4.016684e−6 to 4.011115e−6. The omitted
rows contributed 3.53e−7 to the new norm. This solve finished
in nine iterations and 306 GMRES iterations with no fallback.
Solve 5 already took a different path. Across
the full trial, [18 of 68 linear solves](masked/linear.csv) still
missed their requested targets.

| From step 102 to the same clock | Original solver | Full residual in augmented solve |
|---|---:|---:|
| Accepted steps | 2 | 1 |
| Newton retries | 1 | 0 |
| GMRES iterations including rejected proposals | 3,217 | 1,588 |
| H₂ transfers | 12 | 5 |
| Central T (K) | 612.71653 | 612.75926 |
| Escaped H₂ energy (erg) | 4.658421e44 | 4.659474e44 |
| Energy imbalance (erg) | +7.0861e39 | +8.3297e40 |
| Imbalance / escaped energy | 0.00152% | 0.01788% |

Maximum absolute differences over the cloud were 0.04295 K or
less in T, 6.88e−19 g/cm³ in density, 9.17 cm/s in face speed
and 2.24e−5 in chemical fractions. The reduced work came with
an 11.76-fold increase in energy imbalance. This experiment changes
the solver path and the accepted step duration together. It gives
no timing estimate at fixed accuracy. Keep it offline.

## Holding the accepted durations fixed

Cap both proposals at the durations of archived steps 103 and 104,
starting with the same reproduced step 102. The [original solver](masked/control.csv)
matches the archived temperature, density, velocity, abundances
and level populations exactly at both endpoints. The complete state
comparison remains false. The cap avoids the original rejected
proposal, so the rejection history differs. The [experimental solve](masked/trial.csv)
also reaches both clocks with no retries.

| Two equal steps | Original | Full residual in augmented solve |
|---|---:|---:|
| Newton iterations | 72 | 100 |
| GMRES iterations | 2,004 | 2,923 |
| H₂ transfers | 10 | 10 |
| Energy imbalance (erg) | +7.0861e39 | +1.8924e40 |
| Central T (K) | 612.71653 | 612.75495 |

At fixed durations the experimental method requires 46% more
GMRES iterations and has 2.67 times the energy imbalance. Its
maximum absolute temperature difference is 0.03842 K, comparable
to the difference observed with a full step. Changing the solver
path contributes to that discrepancy even at the same time resolution.
The apparent saving above includes avoiding a rejected proposal and
accepting a longer step. Do not adopt this change as a general
acceleration. The experiment leaves the live solver unchanged.

Use one Julia thread and the original solver and input hashes
from the [parent record](../../README.md). Use fresh output
directories. Timing and sampling counts vary between invocations.

```sh
julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$SOLVER" \
  scripts/profile_cloud_steps.jl "$TABLES" "$RUN" "$check/later/prefix.sha256" "$check/profile" 102 104 2.840184e14
julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$SOLVER" \
  scripts/cloud_newton_trace.jl --published-pair "$TABLES" "$RUN" "$check/later/prefix.sha256" "$check/trace" 102 2.840184e14
for name in iterations cauchy linear trials
do
  cmp "$check/trace/$name.csv" "$record/three-body/profile/$name.csv"
done
julia --startup-file=no --compiled-modules=existing -t1 -O0 --project="$SOLVER" \
  test/check_cloud_archive.jl "$RUN" "$check/later/prefix.sha256"
julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$SOLVER" \
  scripts/cloud_masked_rows.jl "$TABLES" "$RUN" "$check/later/prefix.sha256" "$check/masked" 102 2.840184e14 104
cmp "$check/masked/comparison.csv" "$record/three-body/profile/masked/comparison.csv"
for name in iterations cauchy linear trials
do
  awk -F, 'NR==1||$1==103' "$check/masked/$name.csv" | cmp - "$record/three-body/profile/masked/$name.csv"
done
# Repeat both solver paths with each proposal capped at the original duration.
julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$SOLVER" \
  scripts/cloud_masked_rows.jl "$TABLES" "$RUN" "$check/later/prefix.sha256" "$check/fixed" 102 2.840184e14 104 --fixed-pair
for name in control trial
do
  cmp "$check/fixed/$name/comparison.csv" "$record/three-body/profile/masked/$name.csv"
done
```
