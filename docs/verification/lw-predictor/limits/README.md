# When can Titan spend less time on Lyman–Werner radiation?

Use a cheaper **intermediate prediction** when both molecular
exposure and energy exchange permit it. Keep both radiation stages,
the timestep controller and the final coupled solve. Rechecking
[70 completed error estimates](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/weak.csv)
with the LW component removed left every maximum unchanged. In
the final twelve accepted intervals the largest error was H₂ in
shell 14 ten times and temperature in the same shell twice.

![Exposure and energy sensitivity before the shielding fit runs out](limits.svg)

These are [92 archived intervals](limits.csv) on the
[early infrared branch](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/README.md).
The plot zooms in from 235 to the last interval with all shells
in the shielding fit. Each curve uses its own shell maximum.
The step numbers describe this experiment only.

* The unshielded test first crosses 10⁻⁶ at 243 in shell 2 and
  remains above it through 292. The shielded exposure at 243
  peaks in shell 97 at 4.12 × 10⁻¹⁷. The unshielded test is
  deliberately conservative. The outward shielding column in
  the current chemical model cannot certify the response to a
  new source inside the cloud.
* At 250 the LW energy at the unshielded maximum is within
  0.047% of the local Planck value. A large field can coexist
  with a small net exchange. The error from replacing it by an
  old value depends on the absorption rate.
* At 257 the [frozen gas energy response](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/dose/README.md)
  to using the previous field first exceeds 10⁻⁶ in units of
  ρ cₛ². The associated change in log H₂ survival is only
  3.80 × 10⁻¹⁴. This is a stiffness diagnostic. Implicit
  relaxation changes the actual gas response.
* From 262 onward some temperatures exceed 10,000 K. The
  table flags these intervals and omits the global band energy
  estimate. Shielded rates here extrapolate the fit.

## What fractional field error would spend a whole allowance?

For each shell at both endpoints, take the full duration Δt,
band energy density E and the configured conversion C to a
forward rate. The unshielded exposure is D = Δt C E. The
shielded curve includes the endpoint's temperature and inclusive
outward H₂ column. For the direct forward reaction a rate error
δk held for Δt changes log survival by −Δt δk.

For the separate [band absorption check](../stage/README.md),
multiply D by the total energy weight per unit dose including
fluorescence. This gives B in units of the local hydrogen thermal
energy density n_H,tot kT. Both D and B are linear in E at fixed
material. For a common fractional field perturbation, the
`fractional_scale` column is the smaller of 10⁻⁶/max D and
10⁻⁶/max B. It spends the entire allowance on one perturbation.
The energy curve in the figure uses the different, measured
frozen exchange response to lagging the field one interval.

| Step | Unshielded max D | Shielded maximum | Max B | Fractional scale |
|---:|---:|---:|---:|---:|
| 242 | 2.73 × 10⁻⁷ | 5.56 × 10⁻¹⁷ | 2.08 × 10⁻⁵ | 0.0480 |
| 243 | 1.49 × 10⁻⁶ | 4.12 × 10⁻¹⁷ | 1.06 × 10⁻⁴ | 0.00940 |
| 244 | 7.02 × 10⁻⁶ | 2.91 × 10⁻¹⁷ | 4.76 × 10⁻⁴ | 0.00210 |
| 250 | 0.0336 | 1.16 × 10⁻¹⁷ | 1.41 | 7.10 × 10⁻⁷ |

This scale illustrates why a fixed percentage performs poorly.
The estimate assumes incident radiation without shielding for
the absorption calculation. Near thermal equilibrium, gross
absorption greatly exceeds net exchange. **Do not use the scale
as a timestep or convergence requirement.**

## What the solver can use

In the [tested predictor](../stage/lines/span/control/README.md)
apply the exposure test to both iterates at the live stage.
Charge only the proposed omitted corrections to cumulative
chemical and per-shell absorption estimates. Use the existing
10⁻⁶ coupling and Newton tolerances as the respective comparison
scales. Retain the momentum, energy, flux, positivity and residual
checks. If any check fails, continue the usual iterations at the
same proposed timestep. Keep both cumulative estimates across
restarts. The shortcut applies only under the tested cloud
conditions. A varying source requires a bound over the interval
or [time resolution of the illumination](../onset/README.md).

The endpoint comparison here cannot identify actual skips,
bound an interior flash or establish a physical error tolerance
for stellar illumination. The separate coupled comparison
measured 540 versus 474 LW solves in nine warmed intervals.
The maximum absolute change in H₂ fraction over eleven shared
clocks was below 5.7 × 10⁻¹⁵. No production option changed.

## Reproduction

From the verification checkout use the
[assembled series](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/README.md#reproduction)
as a. Use fresh output paths. The first test checks clock words,
grid identity and all recorded direct exposures. The second
replays the saved timestep and predictor comparisons.

```bash
export PYTHONPATH=test:scripts
d=docs/verification/lw-predictor/limits
python3 -B test/check_lw_exposure_limits.py "$a" "$OUT/limits.csv"
cmp "$OUT/limits.csv" "$d/limits.csv"
cmp "$OUT/limits.svg" "$d/limits.svg"
bash test/verify_lw_work_control.sh "$OUT/controller"
```
