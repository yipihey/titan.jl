# Repeated Cauchy steps at machine precision

Diagnostic revision 0538fe3 adds one rejection path to [the observed
solver](../README.md). The normal convergence tests come first. A
Cauchy rescue with dimensionless correction at most ε and reduction in
merit at most nε times its starting value is retried with a fresh
assembly. Here ε is the Float64 spacing at one and n is the residual
length. The second scale estimates the rounding uncertainty of a sum of
n terms. Only a second consecutive such rescue with bitwise unchanged
maximum residual rejects the stage. This heuristic cannot certify the
absence of a better step. It never accepts a stage.

In [four one-step replays](summary.csv) the complete accepted state
matched the original a120310 checkpoint. At step 115, solve 4 ended
after six Newton iterations instead of 25. The number of Cauchy rescues
fell from 21 to two. The successful single rescue in solve 6 remained.
GMRES work for this timestep fell from 869 iterations to 679, elapsed
time from 129.38 to 95.86 seconds and cumulative allocation from 5.75
to 4.09 GB. These are single timings of instrumented replays. Step 112
includes compilation. The GMRES counts at 112 and 116 were unchanged.

Step 148 still required 869 iterations, with nine nonfinite linear
residual estimates in [linear.csv](linear.csv). That requires separate
investigation. The smoke suite and 20 targeted checks passed. This
experiment has not passed the workflow, solver or production gates and
has not changed the ongoing run.

```sh
# From revision 0538fe3, Julia 1.12.6, one Julia and BLAS thread
julia --project=. --startup-file=no test/test_cauchy_stall.jl
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project=. \
    scripts/trace_cloud.jl "$TABLES" "$OUT" "$CLOUD" 112 115 116 148
```
