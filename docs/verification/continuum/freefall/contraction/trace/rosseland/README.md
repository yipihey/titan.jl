# A nonfinite Rosseland weight derivative

The initial replay at 0538fe3 showed nonfinite estimated residuals. In a
separate diagnostic branch, 4f12bf2, we stopped GMRES at its first
nonfinite product in each solve and recorded a copy of that direction.
At [step 148](summary.csv) this reduced the work to 606 Krylov iterations.
The accepted state matched the full reference checkpoint. This measures
early rejection only. It leaves the derivative error intact.

The [first failure](invalid.csv) occurs in the 13th Krylov direction
of solve 1, residual 4. The energy equation in block 9 is affected.
[Intermediate derivatives](fields.csv) trace this to the Rosseland
opacity of zone 10 and to the two adjoining convective fluxes. The
temperature is 408.19831511150267 K with tangent −63040.73411869657 K.
At the 24.5873888 eV edge, x = hν/(kT) is 698.9857339642834 with tangent
107948.93603509305. The derivative of expm1(x) overflows, even though
the contribution x⁴/expm1(x) is finite at 6.489721478086136e−293.

Revision 016f24c evaluates the same contribution as
x⁴ exp(−x) / (−expm1(−x)). Its tangent is −6.965495282836652e−288.
There is no new opacity floor, tolerance or group exclusion. The inherited
small-x expansion and truncation above 700 remain. The tests compare
both the value and its tangent against a high-precision evaluation and
an analytic derivative. All 60 checks passed. The standalone edge test
does not establish convergence of a nonlinear solve.

To repeat the rejection experiment, use 4f12bf2 and the original managed
cloud. Only the step 148 rows are archived here. The serialized
diagnostic direction is local to the originating Julia process version
and is unnecessary for the deterministic unit test.

```sh
julia -t1 -O2 --compiled-modules=existing --project=. --startup-file=no \
    scripts/trace_cloud.jl "$TABLES" "$OUT" "$CLOUD" 148 166
# In the separate 016f24c checkout
julia -t1 --project=. --startup-file=no test/test_rosseland_tail.jl
```
