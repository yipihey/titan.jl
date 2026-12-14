# Reusing the GMRES basis at a stalled line search

The separate [advance experiment](advance/README.md) applies the
correction during one full timestep and compares it with the original
three-step trajectory and two runs with prescribed durations.

The [paired trials](matched.csv) cover 50 calls to the Cauchy fallback
on [four reproduced steps](../README.md). All 50 scratch corrections
reduced the measured nonlinear merit more than the recorded fallback.
They are observations along the **original trajectory**. Successive
iterations in the same solve are correlated. No candidate was applied
to the reference state. These data alone cannot establish solver speed,
accuracy or convergence over a full timestep.

| Step | Material solve | Iterations tested | Original merit ratio | Projected merit ratio |
|---|---:|---:|---:|---:|
| 139 | 4 | 1 | 0.993480 | 0.991275 |
| 140 | 8 | 25 | 0.999948–0.999995 | 0.009230–0.009233 |
| 140 | 11 | 1 | 1 (no step) | 0.182162 |
| 140 | 15 | 1 | 0.995410 | 0.934444 |
| 151 | 7 | 22 | 0.999695–0.999982 | 0.114337–0.114464 |

The ratio is the trial norm divided by its starting value at that
iteration. These are weighted residuals. They are not temperature
errors. At step 139 the full projected correction actually **increased**
the norm. The seventh trial at 1/64 of the step passed. The other
49 sites passed the strict decrease and Armijo checks on their first
trial. In solve 8, step 140, the predicted linear ratio of about
3.3e−5 was much smaller than the measured 0.00923. A nonlinear
evaluation remains essential.

## Method

During the last GMRES call before each fallback, save every Jacobian
product JZ before orthogonalization. Z is the existing matrix of
right-preconditioned directions. Constrained variables have zero
entries in every column. The missing equations can still respond
to other variables. Compute a least-squares fit minimizing
‖W(R + JZ y)‖₂ with the same frozen weights W as the nonlinear merit,
including those equations. Use Z y as the proposed direction. No new
Jacobian products are needed. The extra Float64 matrix for this grid
has 4,343 rows and 40 columns, or 1,389,760 bytes before allocation
overheads. The diagnostic also uses a separate Newton workspace.

The probe reuses the solver's mapping to physical changes, tries at
most the first 12 fresh-band damping factors and evaluates the full
nonlinear residual on a copy. It skips the solver's relaxed acceptance
branches. It then discards that copy and lets the original Cauchy search
run. Both [139–140](139/iterations.csv) and [150–151](150/iterations.csv)
matched the [archived states](replay.log) exactly. The paired check
compares the solve and iteration, clock duration, integration weight,
number of directions, mask count and starting merit against the
separate stage replay.

## Reproduce

Use the environment and source checkouts from the [stage study](../README.md).
Set OUT to a fresh directory. The scratch data used script revision
`9afdba60`. The original process also warned that it replaced the
GMRES docstring when installing the observation in memory. The current
probe excludes that docstring. No solver file is edited.

```bash
set -eo pipefail
mkdir "$OUT"
d=docs/verification/z19-gravity-time
p="$d/retries/stages"
pin="$OUT/prefix.sha256"
cat "$d"/{startup,continuation,crossing,origin,three-body,retries,formation}/prefix.sha256 > "$pin"
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER")
"${j[@]}" test/test_cloud_projection.jl
python3 -B test/test_cloud_projection.py
"${j[@]}" scripts/cloud_krylov_projection.jl "$TABLES" "$Z" "$pin" "$OUT/probe" 2.840184e14 139 150
python3 -B scripts/cloud_projection_compare.py "$p" "$OUT/probe" 139 150 | cmp - "$p/projection/matched.csv"
```
