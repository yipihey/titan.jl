# Starting the H₂ transfer iteration from local level populations

On Run 97 step 347, a local estimate saved 16 of 64 ray sweeps at
unchanged gas and radiation tolerances. Combining it with the existing
TR midpoint predictor saved 29 of 64. The [matched profiles](profiles.csv)
show that the midpoint predictor accounts for most of the difference
from the control. This is a one-step experiment on a cold collapsing
cloud. The production runs continue independently.

The [integrated solver check](restart/README.md) separates the effect of
the infrared thermal correction from the population starting guess and
tests continuation through the next saved clock.

## Which work is avoided?

One transfer repeatedly traces all rays to update populations by
accelerated lambda iteration (ALI). One final sweep computes diagnostics
at the resulting populations. Separately, the coupled step refreshes
transfer as the gas changes. The existing midpoint predictor reduces
the number of refreshes. The new guess reduces ALI iterations inside
a refresh.

After the gas solve, recompute local statistical equilibrium with the
updated colliders and temperature, holding the same incident radiation
and escape factors as in that gas solve. Use the populations only as
the initial iterate of full transfer. This preserves every direction,
frequency, level, transition, continuum term and boundary condition.
Convergence still requires maximum absolute change below 10⁻¹² for
both populations and ortho fraction. The 10⁻⁶ stage closure requirement
on relative line power and local thermal error remains unchanged.

At the TR stage, use the estimate when refreshing a converged gas
solve. At the endpoint, use it only after a prediction, which cannot
supply an accepted endpoint. Discard the cache entry for any estimated
start. This keeps the ordinary initial transfer and the final endpoint
transfer reproducible from the state alone. In all five runs including
warmup the explorer reloaded the saved endpoint into a fresh workspace
and reproduced the stored population matrix exactly.

## Coupled results

All cases start independently from Run 97 checkpoint 346 and reach
the exact two-part clock of 347 after 74,604,311.85817029 s.
The control and warmup reproduce the original checkpoint exactly.
All cases use an empty transfer cache at restart and accept on the
first attempt. The live step reused one transfer. The comparison
excludes the warmup and the subsequent independent explorer checks.

| [Method](coupled.csv) | Transfers | Sweeps | Newton | GMRES | Step (s) | Absolute energy imbalance / escaped line energy |
|---|---:|---:|---:|---:|---:|---:|
| Original | 16 | 64 | 34 | 190 | 45.96 | 1.19 × 10⁻⁷ |
| Local populations | 16 | 48 | 34 | 191 | 40.50 | 1.19 × 10⁻⁷ |
| Midpoint predictor | 12 | 48 | 26 | 136 | 34.90 | 1.44 × 10⁻⁸ |
| Both | 12 | 35 | 26 | 136 | 30.46 | 1.44 × 10⁻⁸ |

These are single timings on a shared machine. Cumulative allocation
increases slightly from 933 to 938 MB for the local estimate alone,
and drops to 725 MB with both options. An isolated replay cannot show
accumulated accuracy or long-term throughput.

With the local estimate alone the largest absolute differences were
5.21 × 10⁻¹¹ K in temperature and 5.56 × 10⁻¹⁶ in the hydrogen fraction
bound in H₂. With both changes these were 2.78 × 10⁻⁴ K and
3.72 × 10⁻¹⁰. The earlier [time refinement](../../../z19-wide/three-body/hd-cycle/join/intersection/results/start/coupling/seed/tight/README.md)
shows why midpoint prediction needs separate energy checks at finer steps.

## Frozen profiles

The [nine endpoints](frozen.csv) span central temperatures from 154 K
to 35,812 K. Each trial uses the same current gas and geometry. The
ordinary LTE start reproduces stored populations. Reusing the previous
checkpoint populations took just as many sweeps as LTE in all five
Run 97 cases. An isolated-cell equilibrium with CMB illumination helped
at two of those five. Even starting from the exact saved populations
can change the last bits after an additional update. This last case
is a diagnostic only.

Using the previous field with the current gas took three sweeps instead
of four at all five Run 97 points and Run 96 step 493. At Run 96 steps
584, 597 and 819 it took two. Relative to the original profile peak,
the largest change in net cooling was 2.73 × 10⁻¹⁰ across nine cases.
The maximum change in face luminosity was below 10⁻¹⁵ of its peak.
The table reports maximum absolute differences divided by the maximum
absolute reference value for each of nine fields. A zero reference
peak leaves a blank. Timings include guess formation from available
coefficients. Constructing the *previous* field for the offline test
is outside the timed solve. The coupled calculation already has the
held radiation field. These fixed-gas tests do not establish accuracy
of the underlying level set at high temperature.

## Reproduction

Use a verification checkout, Python 3.11+ and HDF5 command line tools.
The [archive](trials.tar.xz) contains the original inputs for each
selected step, with both checkpoints, sliced solver rows, provenance,
the observed source methods and trial results.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/h2/sweep/start
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/trials.tar.xz" -C "$w"
python3 -B -m unittest test_cloud_states
python3 -B test/check_line_population.py "$w" "$w/check"
for f in coupled profiles frozen; do cmp "$w/check/$f.csv" "$p/$f.csv"; done
```

For fresh solves set B to a precompiled clean checkout of `82909445`
and X to `6607545c`. Set LIT to the verified table root. The coupled
code changes the methods in a single Julia process after checking
the source digests. The installed code and active simulations stay
unchanged. Run sequentially.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export OMP_NUM_THREADS=1 JULIA_IMAGE_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
cmd=(julia --startup-file=no --compiled-modules=existing -t1)
for f in full hot paired; do mv "$w/$f" "$w/$f-old"; done
"${cmd[@]}" --project="$B" test/line_population_start.jl "$LIT" "$w/r97" "$w/full" 347 365 245 73 312
"${cmd[@]}" --project="$B" test/line_population_trial.jl "$LIT" "$w/r97" "$w/paired" 347 compile control local mid both
"${cmd[@]}" --project="$X" test/line_population_start.jl "$LIT" "$w/r96" "$w/hot" 493 584 597 819
python3 -B test/check_line_population.py "$w" "$w/repeat"
cmp "$w/check/profiles.csv" "$w/repeat/profiles.csv"
for f in full hot; do cmp "$w/$f-old/fields.csv" "$w/$f/fields.csv"; done
for mode in compile control local mid both; do
    h5diff -q "$w/paired-old/$mode/trial-347.h5" "$w/paired/$mode/trial-347.h5"
    cmp "$w/paired-old/$mode/calls.csv" "$w/paired/$mode/calls.csv"
done
```

Timing, allocation and compiler data can vary.
