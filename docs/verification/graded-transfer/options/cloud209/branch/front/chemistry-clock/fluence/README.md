# Radiation crossing fixed faces during the core interval

Over 72,462.864 s starting at Run 110 step 954, compare each variant
against Run 110. The trial uses the [managed controller](../controller.md).
The tight run divides the global tolerance by four. They end at steps
1053 and 1224 respectively, with identical compensated clocks to Run 110
step 1092. All three start with identical fluxes.

At face 119, Run 110 transports 6.806e38 erg outward in group 1 (IR).
The trial has a lower final flux but slightly higher integrated energy.

| Variant | Final flux difference (erg cm⁻² s⁻¹) | Signed energy difference | Absolute difference integrated over time |
| --- | ---: | ---: | ---: |
| Chemistry ×4 | −22,173 | +0.00614% | 0.00627% |
| Global ÷4 | −8,851 | −0.01905% | 0.01905% |

The similar magnitudes in the last two columns show little cancellation
at this face. The largest normalized integral of absolute differences
occurs at face 54 for both groups 1 and 2. It reaches 0.672% for the
trial and 0.847% for the tighter run. Use the [face table](faces.csv)
for physical magnitudes. The face with the largest absolute discrepancy
in erg for group 1 is 185, and for group 2 it is 119.

## Interpretation

Linearly interpolate saved fluxes over the union of both grids in
elapsed time. Integrate the signed and absolute differences separately,
splitting sign changes exactly. Multiply by the fixed face area 4πr².
Both fractions use the integral of the absolute Run 110 flux as the
denominator. A zero denominator leaves a blank. Face indices start at
one and the zero-area origin is omitted. Flux differences use variant
minus Run 110. The peak is over all interpolation knots.

This measures transport inferred from saved states. The integrator
also uses intermediate stages, so these numbers cannot certify its
discrete energy balance. These two radiation groups exclude the separate
H₂ line transfer ledger. The test covers one early shock interval.
Local flux sensitivity and later phases still require investigation.

## Reproduction

Use the [archived inputs](inputs.csv) with the run roots for Run 110,
the managed trial and the tighter replay. Choose a fresh output directory.

```sh
d=docs/verification/graded-transfer/options/cloud209/branch/front/chemistry-clock/fluence
PYTHONPATH=scripts python3 -B "$d/test_flux.py"
PYTHONPATH=scripts python3 -B "$d/compare_flux.py" "$run110" "$managed" "$tight" "$out"
cmp "$d/faces.csv" "$out/faces.csv"
```
