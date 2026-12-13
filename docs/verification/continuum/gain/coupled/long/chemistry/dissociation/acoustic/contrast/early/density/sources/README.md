# What supplies central H₂ as dissociation begins?

The [first-law trial](trial.csv) has a local chemical loss in the
innermost shell from step 249 onward in this interval. Its molecular
fraction x = 2 n(H₂) / n_H continues to rise through step 253. The
adjacent gas supplies molecules by turbulent mixing. The sign of the
total instantaneous rate changes between steps 253 and 254.

| Step | Central T (K) | x | Chemistry (s⁻¹) | Mixing (s⁻¹) | Advection (s⁻¹) | Net (s⁻¹) |
|---:|---:|---:|---:|---:|---:|---:|
| 249 | 1,738 | 0.02457 | −7.792e−14 | +7.631e−13 | +7.219e−16 | +6.859e−13 |
| 253 | 2,023 | 0.03036 | −1.093e−11 | +1.100e−11 | +1.440e−14 | +8.998e−14 |
| 254 | 2,068 | 0.03025 | −1.907e−11 | +1.848e−11 | +2.477e−14 | −5.650e−13 |
| 261 | 2,460 | 0.005551 | −1.910e−10 | +1.881e−10 | +3.014e−13 | −2.671e−12 |
| 269 | 2,945 | 0.0001438 | −1.511e−10 | +1.508e−10 | +1.810e−13 | −1.186e−13 |
| 273 | 3,144 | 0.00003280 | −9.754e−11 | +9.742e−11 | 0 | −1.156e−13 |

At step 261, mixing supplies 98.44% of the instantaneous chemical
loss and inflow supplies 0.158%. The ratio of step duration to the
local chemical time is 33.8. At step 269 it is 691, yet x falls by
42.7% during the step. The chemical time uses only the endpoint
chemistry. The actual abundance change includes transport and the
variation of the rates throughout the step. These quantities have
different denominators. The explorer uses x at the start of the step
for fractional change and x at its end for chemical time.

The [integrated step-261 budget](refine/README.md) independently
reproduces the loss from both solver stages and compares one, two, four and eight output intervals.

Flow at the first interior face reverses between steps 270 and 271.
An outflow takes the central abundance with it, so the advective
contribution to the fraction is zero even with a nonzero mass flux.
This is a local measurement in a very small central volume.

## Comparison at the pilot peak

Use the [density brackets](../pilot330.csv), taking the first saved
endpoint at or above the target. The [pilot](pilot.csv) at 330 has
a chemical rate of −6.870e−11 s⁻¹ with mixing +6.172e−11 s⁻¹.
The [face opacity experiment](opacity.csv) at 275 gives −1.60855e−10
and +1.60744e−10 s⁻¹ respectively. The [lower diffusion experiment](low.csv)
still has positive chemical production at 268. The latter cloud peaks
in the centre, while the others peak near shell 40. See the
[temperature and pressure comparison](../README.md) for limitations.

## How the rates were checked

The reconstruction uses checkpoint abundances on both sides of the
face. Subtracting Float32 abundances could lose the gradient. The
central diffusivity at the origin is zero, so twice the saved first
zone average gives the first interior diffusivity D. The conductance
is area times mean adjacent density times D divided by the separation
of the two zone centres. Multiplication by the outer minus inner
abundance and division by the central mass gives the signed mixing
rate. The [earlier transport analysis](../../../../../../transport/README.md)
defines advection with mass dilution removed. Chemistry is twice the
signed molecular production rate divided by hydrogen nuclei density.
The binary significand and exponent preserve very weak chemical rates.

The CSV reports a Float32 precision allowance in s⁻¹. It uses one
Float32 epsilon on each of the two reconstructed rates, including
one subnormal spacing for the averaged diffusivity when larger.
This covers rounding to nearest and allows for Float64 arithmetic.
It estimates export precision only. At all 39 trial samples it is
below 0.032% of the absolute net rate. It cannot bound timestep,
spatial or physical model errors.

The [pilot checks](pilot-check.csv) and [opacity checks](opacity-check.csv)
compare with full-precision residual replays on 26 saved states.
They require identical clocks, central and face abundances, mass flux
and advection. The sum of the absolute mixing and chemistry differences
and the difference in their combined rate must each fit inside the
allowance. The largest sum used 40.2% of it.

## Reproduce

Use the four original run paths and environment in the
[density comparison](../README.md). Check the recorded histories as
described there. TRIAL needs coverage through step 273. HERE is this
directory and OUT is a new directory.

```sh
set -e
mkdir "$OUT"
python3 -B scripts/cloud_prefix.py --at-least "$TRIAL" 273 "$HERE/../../adiabat"
python3 -B scripts/cloud_central_h2.py "$TRIAL" --profiles 235 273 > "$OUT/trial.csv"
python3 -B scripts/cloud_central_h2.py "$RUN" --profiles 280 330 > "$OUT/pilot.csv"
python3 -B scripts/cloud_central_h2.py "$FACE_RUN" --profiles 240 299 > "$OUT/opacity.csv"
python3 -B scripts/cloud_central_h2.py "$LOW" --profiles 240 273 > "$OUT/low.csv"
python3 -B test/check_cloud_profile_h2.py "$RUN" "$OUT/pilot.csv" \
  "$HERE/../../../../../../transport/first.csv" "$HERE/../../../../../face/convection.csv" > "$OUT/pilot-check.csv"
python3 -B test/check_cloud_profile_h2.py "$FACE_RUN" "$OUT/opacity.csv" \
  "$HERE/../../../opacity/convection.csv" > "$OUT/opacity-check.csv"
for f in trial pilot opacity low pilot-check opacity-check
do
  cmp "$HERE/$f.csv" "$OUT/$f.csv"
done
```
