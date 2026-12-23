# H₂ advection and destruction in Run 108 shell 62

During steps 636–640 the H₂ fraction in shell 62 rose from 0.081641
to 0.098573 and set the largest accepted temporal error estimate.
Temperature fell from 9662 to 8839 K. At all five endpoints, advection
increased the fraction faster than local chemistry destroyed molecules
in a conditional solve. The magnitude of mixing stayed below 0.12% of
advection. This concerns a fixed spherical shell and the final stage
only. The integrated first-stage reaction is unknown.
The [full replay of step 640](energy/README.md) recovers both stages
for that step and tests how the scalar correction affects other equations.
The [joint H₂ and HD check](pair/README.md) separates errors from
representing the abundances and evaluating the reaction rates.

| Step | Advective rate | Mixing rate | Conditional chemistry | Raw / conditional chemistry |
|---|---:|---:|---:|---:|
| 636 | 1.571e−5 | 9.408e−9 | −1.356e−5 | 1.637 |
| 637 | 1.737e−5 | 3.475e−9 | −1.483e−5 | 1.162 |
| 638 | 1.913e−5 | −4.409e−9 | −1.616e−5 | 0.965 |
| 639 | 2.091e−5 | −1.412e−8 | −1.754e−5 | 1.019 |
| 640 | 2.280e−5 | −2.623e−8 | −1.907e−5 | 0.275 |

Rates are changes per second in the fraction of hydrogen nuclei bound
in H₂. The endpoint advective rate is (A − x₁ F)/M₁ where F is net
gas inflow and A is net inflow of mass times fraction. At 636 the raw
chemistry alone would reverse the inferred sign of the total rate.
At 640 the neutral and HD channels individually contribute about
+36,190 and −36,997 s⁻¹. Other channels also enter this cancellation.
The [HD cycle discrepancy](../../../cycle.md) limits the physical
interpretation of the underlying kinetic model.

## Independent check of the endpoint equation

Let M denote shell mass, x the fraction, subscripts 0, γ and 1 the
start, intermediate stage and endpoint. With γ = 2 − √2, define
B = (1 − γ)²/[γ(2 − γ)] and h = Δt (1 − γ)/(2 − γ).
Subtract xγ times the mass equation from the tracer equation.
The unavailable intermediate mass cancels. With mixing flux difference
D and chemical increment q the resulting identity is

    x₁ − xγ = B M₀/M₁ (xγ − x₀) + h/M₁ (A − xγ F) + h D/M₁ + q.

The [balance](balance.csv) records early and late abundance changes
and these history, advection and mixing increments. The required q
assumes zero residual in the combined row. Its difference from the
raw increment is the combined defect in fraction units. The use of
xγ in this identity differs from x₁ in the instantaneous rate above.

Independently use the [scalar increment equation](../increment.md)
with history (M₁ − h F)xγ + B M₀(xγ − x₀). Keep temperature, other
abundances including HD, shielding, transport and radiation fixed.
The selected reaction increment is solved from the kinetics. It is
not set equal to the required q. Its endpoint fraction shifts by
at most 63 Float64 spacings. The [increments](increments.csv) use
128 and 256 bit arithmetic and require identical Float64 rounding
of q. One Float64 linear correction and a second with half the
derivative spacing each differ from the reference by less than
10⁻¹⁵ in absolute fraction. This is a measured bound for these five
samples. The comparison of the combined equation with the independent
shift allows eight abundance spacings for Float64 arithmetic in the
history and flux differences. Channel inputs are limited to the
checkpoint precision. This exercise does not validate the thermal
response, change the solver, or supply a corrected heating rate.

## Reproduce

Use Julia 1.12.6 with the Run 108 project at 682e39d6, its original
Manifest, tables and run directory. Use a new output path. The Julia
script includes the precision audit, which instruments the reaction
routine. Run in a separate process. Exclude Run 107 steps 1032–1033
from performance studies because it yielded its slot.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 scripts/graded_endpoint.jl "$tables" "$run108" "$out" 625 640 59 66
python3 -B scripts/graded_endpoint.py "$run108" "$out"
python3 -B -m unittest test.test_graded_endpoint test.test_graded_increment
```

[Endpoint rows](endpoint.csv) use cgs. Mass rate, adv, mix and chem
are conservative g/s terms. The six channels count molecules cm⁻³ s⁻¹
and nH counts hydrogen nuclei cm⁻³. Each row pins its checkpoint by
SHA-256. Python reconstructs gas and tracer advection independently
for all 128 samples with a 10⁻¹⁴ face-scale allowance for operation
ordering. [Accepted peaks](peaks.csv) provide the saved intermediate
fraction and the logarithmic error estimate. Run 108's selected
variable changed back to density at step 641 outside this window.
