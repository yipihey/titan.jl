# Density changes near Float64 resolution

This trial on `science-density-update` combines the two-part gas storage
of `a77d2466` with the [Newton update](../../../src/hydro/Residuals.jl)
of `51036e84`. It leaves temperature, chemical coordinates, physical
rates, stopping criteria and checkpoint format unchanged.

For a change d in log density, ρ exp(d) is mathematically equivalent
to ρ + ρ expm1(d). In floating point the first version rounds the
factor before multiplying. Just above one the spacing is twice that
just below one. A positive change that should advance the density can
leave it unchanged. For example, at ρ = 1.75 and d = 0.49 eps(1),
exp(d) rounds to one while the exact new density rounds up.

Both the [trial residual](../../../src/hydro/ResidualAssembly.jl)
and the accepted density now use `fma(ρ,expm1(d),ρ)` for
|d| ≤ log(2). Over this interval the density ratio is between ½ and 2.
The change in magnitude is at most the old density, and subtraction
removes at most half of it. For larger steps the direct exponential
avoids cancellation during rarefaction. At d = −48 the increment form
would give zero. This is a choice of arithmetic for the same function.
It neither clips d nor changes the permissible density range.

ForwardDiff uses the same primal value and the analytic derivative with
respect to d, equal to the new density. The [focused tests](../../../test/test_density_update.jl)
cover both signs, both sides of the arithmetic switch, large changes,
a 256-bit reference and equality between a line search evaluation and
an accepted step. The comparison allows two local spacings for rounding
the transcendental function and final product.

## Checks

Use the Run 56 environment with Julia 1.12.6 and one numerical thread.

```sh
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. \
  -e 'include("test/test_gas_increments.jl"); include("test/test_density_update.jl")'
bin/titan test smoke
bin/titan test workflow
bin/titan test solver
bin/titan test gravity
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. test/test_residual_identity.jl
bin/titan test production
```

All 245 focused checks passed, including the 81 gas storage checks.
Smoke, workflow, 12,316 solver checks, 178 gravity checks and
36 residual identity checks passed. The step 240 checkpoint
reproduced the next accepted state and its explorer frame exactly.
The two-step Eulerian run reached its budget and released the writer
lock. Production passed 396 of 399 checks. The two ABN02 derivative
checks and the ionization-front thermal derivative check at lines
442, 472 and 532 of `test/test_production_gates.jl` remain open.
No check was relaxed. The ABN02 group 2 flux derivative error changed
from 3.368e−4 to 3.470e−4 and group 4 from 1.249e−4 to 1.100e−4.

See `docs/verification/z19-wide/surface/density-update` on
`science-red-verification` for the matched cloud intervals.
The older gas storage documentation applies to the previous solver
and is preserved separately on `science-gas-increments`.
