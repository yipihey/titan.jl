# The difference of two large inflows in shell 32

At the last checkpoint before the Run 104 hydrogen failure, both
faces carry gas inward at nearly the same rate. A small change in the
interpolation of density can reverse the sign of mass accumulation.

| At the step 2332 state | Original | Graded |
|---|---:|---:|
| Inner rate, face 32 | −3.854390 | −3.936808 |
| Outer rate, face 33 | −3.866102 | −3.925391 |
| Inner minus outer | +0.011712 | −0.011417 |

Rates are in 10²⁴ g/s, positive outward. Each uses 4πr²u times the
density reconstructed from the volume averages. The two reconstructions
use identical binary input values for each face. The [stencils](chemical/endpoints.csv)
are the union of the four neighbouring shells needed at each of the
two faces. The [rates](chemical/rates.csv) include cross-evaluations
at the chemistry-only endpoints. The outer values at the start agree
with the [separate Julia audit](../flux.csv).

## How large an error can a smooth stationary profile produce?

This test prescribes only continuity on an annulus. In dimensionless
radius, use density b + r⁻² and velocity −1/(1 + br²). The inward
mass rate divided by 4π is one everywhere. The shell mean between
a and c is b + 3/(a² + ac + c²). Reconstruct from these exact means
on logarithmic shells with the measured radius ratio R = 1.294824
across shell 32. Keep the comparison surfaces at 1 and R and bisect
the log interval repeatedly. The test uses rational arithmetic on the
binary radii and grid ratios. There is no time integration.

The first two error columns measure the fractional underestimate of
inflow at radius 1 for b = 0. It is the same on every face, so a test
of divergence alone misses it. Adding b = 1 leaves the slopes
unchanged. The fractional error then varies with radius as 1/(1+r²).
The last two columns give the spurious mass gain between 1 and R as a
fraction of the exact inflow. It must equal the first error multiplied
by 1/2 − 1/(1+R²). Both identities are checked by exact equality.

| Subdivisions | Original inflow | Graded inflow | Original gain | Graded gain |
|---:|---:|---:|---:|---:|
| 1 | 6.271% | 5.365% | 0.793% | 0.678% |
| 2 | 1.517% | 1.378% | 0.192% | 0.174% |
| 4 | 0.366% | 0.347% | 0.0462% | 0.0438% |
| 8 | 0.0893% | 0.0869% | 0.0113% | 0.0110% |

The measured shell gain or loss at 2332 is about 0.3% of the inflow.
Even smooth data can produce a numerical divergence of that scale on
this mesh. The analytic profile does not bound the error near a shock
or determine which sign is correct. Timestep refinement alone cannot
establish spatial accuracy here. The tests require improvement faster
than first order on this smooth profile. The observed error ratios
approach four.

From the verification checkout run

```bash
PYTHONPATH=test:scripts python3 -B -m unittest test_material_transport test_material_inventory
```

The rate tests use the existing rational implementation in
`test/material_transport.py`. Its `steady_flux(r, q, b)` returns the
two inward magnitudes for radius r and grid ratio q = R^(1/n).
The [replay](README.md) gives the endpoint extraction commands.
