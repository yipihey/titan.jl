# Optical energy in transit and absorbed in the envelope

Allowing absorption to respond to the radiation field shifts the
interpolated 8 L☉ crossing at face 65 by **0.32 seconds** relative to
the [prescribed net source](../README.md). This is a difference
between two reconstructions on identical sampling, far below the
timing resolution of the data. The 2.58 day lead of Run 104 persists.

The energy absorbed between faces 46 and 65 changes substantially in
relative terms. The comparison covers steps 1880–1934, using launch
history from 1862. These are integrated optical group quantities.

| Quantity | Recorded endpoint reconstruction | Outward characteristics |
|---|---:|---:|
| Absorbed (erg) | 1.39481 × 10³⁵ | 1.76482 × 10³⁵ |
| Transmitted at 65 (erg) | 6.70029 × 10⁴⁰ | 6.38475 × 10⁴⁰ |
| Optical acceleration integrated at 65 (cm/s) | 1.62523 × 10⁻⁹ | 1.54869 × 10⁻⁹ |

Only 2.34 parts per million of the incident energy is absorbed in the
characteristic solution. The difference in absorption is 4.31 × 10⁻⁵
of the integrated prescribed source. The material state, opacities,
angular factors, line terms, pressure work, force work and advection
remain prescribed. We allow the explicit continuum loss to follow the
transported energy. The acceleration is evaluated separately as
∫χ F/c dt. It is a contribution from one band to the velocity impulse
per unit mass. No momentum or gas temperature is updated.

## Why the absorbed energy changes

Write U for the energy in a shell with outer area A, width Δr and
volume V. At fixed luminosity L and speed v, the original donor implies
U = LV/(Av). Constant r²E gives U = LΔr/v. Their ratio AΔr/V is 1.26648
here. Applying that ratio to the recorded absorption gives 1.76651 ×
10³⁵ erg, within 0.096% of the characteristic calculation. The largest
individual shell difference is 1.71% at face 65. This estimate uses
the original signal shape. It helps diagnose the storage error but
cannot repair the pulse timing. See the [spatial refinement](../README.md).

## Conservative check

Let λ = c ρ κ be the local continuum removal rate. At each saved time
we check the signed continuum source against emissivity times mass
minus λU and reconstruct force work from both neighboring face fluxes.
Between endpoints we interpolate each coefficient linearly. Recorded
absorption integrates the product of λ and the stored energy, with
the same prescription for momentum opacity and flux.

Trace packets labeled by launch time u. An interval du occupies width
W du, where W = v(tin) dtin/du in a shell with spatially constant
speed. Its energy J du at entry is Lin(tin) dtin/du du. Within the
shell at radius r, evolve

    dJ/dt = W 4πr² S(t)/V − λ(t)J
    dtout/du = W/v(tout).

S includes the emitted continuum power and all previously prescribed
terms except continuum removal. We integrate the survival exponential
and the absorbed fraction separately using expm1 for small optical
depths. We split the launch integral wherever a face crossing coincides
with an input knot. Each packet is also split at every intervening
knot. The two window edges count radiation in flight in each shell.

The integrated input plus volume sources and initial storage equals
output plus absorption and final storage within 3.60 × 10⁻¹⁶ of the
incident energy in every shell. The volume source integral in this
check comes directly from the time series. Halving the intervals of
the four-point Gaussian integration changed absorbed energy by at
most 4.76 × 10⁻¹⁵ relative. The tests include a slab of depth 10⁻²⁰,
a spherical emitter, time-varying removal and changing speeds. In
the last case a single Gaussian panel missed the analytic integral
by 3.86 × 10⁻⁶ in test units. Four panels reduced that to 2.60 × 10⁻¹⁰.
These errors describe numerical integration of the prescribed problem.
They do not constrain the uncertainty of the coupled calculation.

[Budget](report/budget.csv) gives energies in erg and kick in cm/s.
Delta columns give fine minus coarse quadrature. Geometry is AΔr/V,
radial_estimate is the corresponding absorbed energy, response is the
peak absolute change in L☉ from the frozen source, and days refer to
the first rising 8 L☉ crossing since step 1862. [Curves](report/light.csv.xz)
are in L☉. The [coefficients](rates.csv.xz) give removal in s⁻¹,
emission in erg/s, face opacity in cm²/g, mass in g and velocity in cm/s.

## Reproduction

```sh
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/optical/travel
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c checksums.sha256)
(cd "$d/absorption" && shasum -a 256 -c checksums.sha256)
python3 -B test/test_optical_packets.py
python3 -B test/check_optical_packets.py "$d/samples.csv" "$d/absorption/rates.csv" "$w/result"
python3 -B test/verification_csv.py "$d/absorption/report" "$w/result"
```

To recover the rates, run the [parent checkpoint procedure](../README.md)
with the current verification scripts and use its working directory.

```sh
python3 -B test/check_optical_packets.py "$w/samples.csv" "$w/rates.csv" "$w/packets" "$w/medium/budget.csv"
xz -T1 -dc "$d/absorption/rates.csv.xz" | cmp - "$w/rates.csv"
python3 -B test/verification_csv.py "$d/absorption/report" "$w/packets"
```
