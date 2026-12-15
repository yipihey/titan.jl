# When does convection limit the timestep?

The [wakeup audit](wakeup.csv) covers steps 275–312. It checks
3,762 interior faces and compares the original solver's replay of
each snapshot against ten fields in the explorer's binary profiles.
The independent timestep calculation uses the original growth
thresholds and estimated sound speed. The reported peak speed
ratio uses the actual face-averaged TDC sound speed instead.

* At 281, face 16 limits the next proposal to 22,909.629 s. The
  maximum speed is on face 17. The [next step](../compression/README.md)
  rejected on H₂ curvature in shell 12.
* At 285, 287 and 288 the wakeup rule allows the current duration.
  The existing controller selects a shorter proposal in every case.
  Convection sets the next duration only once in this interval.
* The largest ratio of convective speed to TDC sound speed is
  0.1214 or less at 307. At face 12 the superadiabatic excess
  changes from +0.00751 at 311 to −0.00436 at 312. The heat
  flux changes from +6.98 × 10¹³ to −4.19 × 10¹³ erg cm⁻² s⁻¹.
  The speed is still 1.16 × 10⁵ cm/s. A time-dependent, spatially
  coupled speed need not coincide with the instantaneous steady
  root. This observation does not establish the physical accuracy
  of the closure.

Neither extra physical bound from `5c940226` shortens any
[proposal at 284–312](limits.csv). At 299 a different test rejects
the converged TR stage. With transport and coefficients frozen,
the sum of positive continuum energy residuals at zero group
energy in shell 14 amounts to 1.099 × 10⁴¹ erg after quadrature.
Group 5 is the largest contributor. The [ratio to shell acoustic
energy](radiation_midpoints.csv) is 0.1454 against a limit of 0.005.
Halving the step from 3900.231 s to 1950.116 s brings the ratio
to 1.08 × 10⁻¹⁶. The accepted error indicator of 0.118 is a
different measurement. The controller holds the duration for
the next step to avoid immediate regrowth.

## Reproduction

Use the [Run 63 environment](../../README.md) and a new OUT.
The complete face table can be regenerated from the pinned run.
The tracked subset retains face 12 for the flux reversal.

```bash
p=docs/verification/z19-ion-secant/newton/secant/surface/convection
d="$OUT/through312"
o="$OUT/convection312"
python3 -B scripts/cloud_prefix.py "$Y" 312 "$d" --extend
cmp "$d/prefix.sha256" "$p/prefix.sha256"
python3 -B scripts/cloud_step_limits.py "$Y" "$d" 284 312 > "$d/limits.csv"
cmp "$p/limits.csv" "$d/limits.csv"
python3 -B test/check_step_growth.py "$d" --bounds | cmp - "$p/bounds.csv"
"${j[@]}" scripts/cloud_convection.jl "$TABLES" "$o" "$Y" {275..312}
python3 -B test/check_cloud_wakeup.py "$Y" "$d" "$o/convection.csv" 275 312 | cmp - "$p/wakeup.csv"
awk -F, 'NR==1 || $2==12' "$o/convection.csv" | cmp - "$p/face12.csv"
for name in radiation_midpoints solver
do
  awk -F, 'NR==1 || $1>=275' "$d/$name.csv" | cmp - "$p/$name.csv"
done
```
