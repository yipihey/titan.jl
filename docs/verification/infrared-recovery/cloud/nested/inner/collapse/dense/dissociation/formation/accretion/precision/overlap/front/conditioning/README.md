# How much does a large H₂ residual move the local solution?

We re-evaluated both stages of [step 2072](../README.md) in Run 104.
Each of the 1, 2, 4 and 8 substep histories starts at the original
step 2071. Only copies of the 30 saved stages are perturbed. The
calculation used all six chemical fractions in shells 27–29, with
the same boundary conditions, transport and reaction routines as
the solver. Temperature, density, velocities, radiation, nuclear
composition, turbulent state, original history and all other shells
were held fixed during each chemical solve. A separate test varies
one temperature at a time.

**The direct net rate in the hot inner shell is unreliable even
when the conditional correction to its H₂ fraction is tiny.** In
shell 27, the molecular fraction is about 4.46 × 10⁻⁶ and its
change over the interval is about −4.35 × 10⁻⁸. The measured
transport implies a chemical loss in all four histories. The
directly accumulated source changes sign.

| Substeps | Direct source | Required by balance | Absolute residual before | After local correction |
|---:|---:|---:|---:|---:|
| 1 | +7.501 × 10⁻⁶ | −7.4370 × 10⁻⁸ | 7.575 × 10⁻⁶ | 8.610 × 10⁻⁷ |
| 2 | +3.952 × 10⁻⁶ | −7.4354 × 10⁻⁸ | 1.115 × 10⁻⁵ | 1.593 × 10⁻⁶ |
| 4 | −1.948 × 10⁻⁷ | −7.4351 × 10⁻⁸ | 9.776 × 10⁻⁶ | 5.339 × 10⁻⁷ |
| 8 | −1.396 × 10⁻⁶ | −7.4350 × 10⁻⁸ | 1.147 × 10⁻⁵ | 2.675 × 10⁻⁶ |

All entries are contributions to the dimensionless molecular
fraction over 126,483.502 s. For shells 28 and 29 the direct
sources keep their sign and agree with the required losses to
about 1.3 × 10⁻⁵ relative or better across these refinements.

| Shell | Max relative H₂ shift | Max absolute H₂ shift | T brackets | H₂ brackets | Any species brackets | Larger residual after |
|---:|---:|---:|---:|---:|---:|---:|
| 27 | 3.19 × 10⁻¹⁴ | 1.42 × 10⁻¹⁹ | 11 | 2 | 4 | 3 |
| 28 | 3.34 × 10⁻¹⁴ | 3.31 × 10⁻¹⁹ | 10 | 0 | 2 | 3 |
| 29 | 2.05 × 10⁻¹⁴ | 8.89 × 10⁻¹⁵ | 4 | 0 | 1 | 5 |

Counts are out of 30 stages per shell. An adjacent temperature
can reverse the residual more often than an adjacent molecular
fraction. The predicted changes can reach 196 representable
spacings in H₂, and substituting the joint correction sometimes
increases the residual. Rounding a single abundance cannot account
for all the observed behavior. Shell 29 controls the H₂ timestep
in this example. Its conditional correction is much smaller than
the 9.85 × 10⁻⁶ peak difference between coarse and refined endpoints.
These measurements give no basis to loosen the accuracy control,
change physics or replace a production source with a balance estimate.

The worst scaled condition number was 7.68 × 10¹¹. A preliminary
check assuming all elimination error scales with the original row
failed, with a maximum componentwise backward error of 2.31 × 10⁻¹³.
Pivoted elimination mixes equations. We now compare each absolute
linear residual in pivot order with γ₃ₙ |L| |U| |δ|, where
γ₃ₙ = 3nu/(1 − 3nu), n = 18 and u = 2⁻⁵³. The factors are
independently reconstructed at 80 digits. This is a check on
these stored systems, since a different pivot sequence in a tie
could change the scale. All 90 systems passed. The largest absolute
difference in relative correction versus the independent solve was
2.80 × 10⁻²³. This agreement checks the linear algebra only.

## What was measured

The rows of the [summary](conditioning.csv) refer to one Eulerian
shell and a complete time interval. For each stage take the actual
chemical residual R in g/s, the effective stage duration h, the
endpoint mass m and the endpoint chemical fraction x. The scaled
equation is (h/m) R / x, with the scale frozen at the saved state.
We vary each fraction by a relative ±2⁻ᵖ for p = 16, 17, 18 around
the cube root of Float64 epsilon, the usual balance between centered
difference truncation and subtraction error for a smooth function.
The denominator uses the actual separation after rounding.

Each of the 90 dense matrices J is 18 by 18. Julia solves for the
relative displacement δ using J δ = −(h/m) R / x. We substitute
x (1 + δ) into all 18 equations simultaneously and measure the new
nonlinear residual directly. No correction is passed from TR to BDF,
to a later step or to the production run. This is a conditional
response of a chemical subsystem. The test cannot certify the full
coupled Jacobian, spatial accuracy, rate coefficients or accumulated
trajectory error.

* `condition_max` gives the largest estimated 2-norm condition
  number of the scaled matrix. `backward_max` reports the largest
  componentwise residual of the linear solve divided by
  |J| |δ| + |b|, where b is the scaled right hand side.
  `discrepancy_max` compares the relative corrections to a separate
  80-digit Gaussian elimination with partial pivoting on the same
  rounded matrices and right hand sides.
* `max_species` covers all six relative corrections in this shell.
  `max_relative`, `max_dx` and `max_ulps` refer to H₂ alone. The
  latter two give the predicted absolute change and its size in
  units of the spacing at x, before rounding the trial state.
  `max_spread` is the largest within-stage range of predicted
  H₂ changes across the three differentiation spacings.
* `change`, `source` and `residual` are the measured change in
  x = 2 n(H₂)/n(H nuclei), the integrated native chemical source
  and the signed equation residual. `required_source` subtracts
  measured advection, mixing and mass imbalance from the change.
  This diagnostic includes solver error and rounding in the balance.
* `abs_before` and `abs_after` weight the absolute H₂ residuals with
  the [TR-BDF2 product rule](../README.md). `worsened` counts stages
  where the absolute residual rose. These comparisons use p = 17.
* `temperature`, `molecular` and `chemical` give the weighted sum
  of the largest absolute change in R per stage from changing one
  input by one representable value up or down. The three sets of
  inputs are endpoint temperature, endpoint H₂ and any of the six
  endpoint fractions in the same shell. `bracket_T`, `bracket_x`
  and `bracket` count stages for which the base and sampled values
  span zero in the respective set. These are sensitivity measures.
  They do not bound all errors or imply an exact zero exists.

## Reproduction

Use the [parent experiment](../README.md) environment, input,
held stages and channels. The parent archive also contains these
three inputs. Run from the verification checkout.

```sh
export PYTHONPATH=test:scripts
python3 -B -m unittest test_front_response test_front_h2
julia --startup-file=no --compiled-modules=existing --project="$D" -O2 -t1 \
  test/front_response.jl "$LIT" "$w/input" "$w/held" "$w/probe" 2071 27 29 1 2 4 8
python3 -B test/check_front_response.py "$w/input" "$w/held" "$w/channels.csv" \
  "$w/probe" "$w/check" 2071 27 29 1 2 4 8
cmp "$w/check/conditioning.csv" "$d/conditioning/conditioning.csv"
```

The local archive `response-2072.tar.xz` contains the three probe
tables and their SHA-256 manifest. Its 166,640 bytes preserve
843,824 bytes of measurements. SHA-256 is
`986903f3f8d851bc35d1c1f2832625b9c17ad795aea3a3d14546b8b0f633dbeb`.
To use the archived outputs in place of the Julia probe, extract
the archive into the work directory and run `shasum -a 256 -c raw.sha256`
there. Regeneration after extraction matched the entire 270-row
stage table and the 12-row summary byte for byte. The shared stage
reader also reproduced all 180 rows of the original molecular
channel analysis exactly.
