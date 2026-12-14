# Molecular reverse products at high density

Solver trial `71a469a5` on `science-neutral-balance` uses
exp(log K) × x for normal Float64 coefficients and products.
This avoids the rounding introduced by adding log x to log K.
When either factor exp(log K) or the product is outside that range,
the original scaled logarithm handles extreme values, including
representable products of an overflowing coefficient and a tiny
density. The same helper serves the H₂ and HD reverse products.
Reaction fits, physical constants and convergence criteria are unchanged.

## At exactly the same state

[Steps 216–241](fixed.csv) use the same densities, temperatures,
log equilibrium constants and common collider factors as the
[original calculation](../rounding.csv). In each file original_error
means the error of the loaded solver's neutral H₂ pair against
the high precision pair. In fixed.csv it equals direct_error at
all 26 states. Relative to the magnitude of the net with that one
pair recomputed at high precision, the largest absolute pair error
falls from 1.659 to 0.0643. The sign mismatch at 239 is absent.
This metric is sensitive to an almost vanishing denominator.

## After one coupled step

Each [probe](probe.toml) starts at the preceding Run 57 checkpoint.
All three [replays](resolution.csv) accept the full interval and
match both clock words. Across all shells and intervals, the
[endpoint comparison](endpoints.csv) finds a largest relative
temperature difference of 1.16e−13, relative density difference
below 4e−15 and absolute H₂ fraction difference below 5.3e−15.

At step 239 the full H₂ rate in molecules cm⁻³ s⁻¹ is

| Evaluation | Central rate |
|---|---:|
| Saved state, original arithmetic | −1.622e14 |
| Saved state, one neutral H₂ pair in high precision | +2.461e14 |
| Saved state, direct product | +2.619e14 |
| Replayed state, direct product | −1.682e15 |

Even the small state differences between these last two evaluations
strongly affect the residual source. The sign of the instantaneous
net remains unreliable. Prefer changes of resolved abundances and
time-integrated budgets when assessing evolution. A local arithmetic
improvement cannot resolve the equilibrium inconsistency or show
long-term convergence. No probe was fed back into the managed run.

## Tests

The initial test incorrectly expected ordinary log for tiny positive
densities. The existing fallback rescales such inputs first. The
revised test checks the retained path and a BigFloat reference.
The 12 reverse-product assertions, smoke, managed workflow and all
12,316 solver checks passed. The two-step Eulerian CLI case completed
without retries. Production passed 396/399. The same D1 assertions
at lines 442, 472 and 532 failed on 900a318f. See the [derivative
audit](../../../production-slopes/README.md). No gate was relaxed.

## Reproduce

Use the [255-step prefix](../README.md), original data and Julia
1.12.6 with one Julia, GC and BLAS thread. Set TRIAL to the solver
checkout with the same Manifest.toml. Use fresh directories.

```bash
set -eo pipefail
mkdir "$OUT"
f=docs/verification/z19-density/surface
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$TRIAL")
"${j[@]}" scripts/cloud_hd_cycle.jl "$TABLES" "$RUN" "$PIN" "$OUT/fixed" 216 241 --rounding
cmp "$OUT/fixed/rounding.csv" "$f/product/fixed.csv"
python3 -B test/check_h2_rounding.py "$OUT/fixed" "$f/central.csv" > "$OUT/check.csv"
"${j[@]}" scripts/cloud_hd_replay.jl "$TABLES" "$RUN" "$PIN" "$OUT/product" product 239 237 255
cmp "$OUT/product/probe.toml" "$f/product/probe.toml"
"${j[@]}" scripts/cloud_hd_endpoint.jl "$TABLES" "$RUN" "$PIN" "$OUT/endpoints.csv" "$OUT/product" product 239 237 255
cmp "$OUT/endpoints.csv" "$f/product/endpoints.csv"
cd "$TRIAL"
bin/titan list-problems
bin/titan test smoke
bin/titan test workflow
bin/titan test solver
bin/titan run eulerian --out "$OUT/check" --nz 12 --steps 2
bin/titan status "$OUT/check"
bin/titan test production
```

PIN is the path to prefix.sha256. The CLI example used a single-thread
Julia wrapper with existing compiled modules and -O0. The solver,
workflow and production tiers used -O2. The smoke tier sets -O0.
