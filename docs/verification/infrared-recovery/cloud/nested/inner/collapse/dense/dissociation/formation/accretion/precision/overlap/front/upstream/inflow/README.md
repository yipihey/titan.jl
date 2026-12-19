# Does the cold shell move with the shock?

The [cold minimum](../README.md) repeats. The correction that reconciles
gravity work on the momentum grid with binding energy transported by the
mass flux becomes larger **relative to compression heating**. Its absolute
power falls. H₂ line heating remains small and positive.

| Shock face | Third shell outside | Step | T (K) | Mach | Gravity (L☉) | Compression (L☉) | H₂ lines (L☉) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 27 | 30 | 1948 | 1961.59 | 8.50 | −218.19 | 45.98 | +0.034 |
| 28 | 31 | 2061 | 1760.67 | 9.12 | −201.33 | 37.47 | +0.050 |
| 29 | 32 | 2191 | 1369.16 | 10.47 | −183.89 | 26.20 | +0.101 |

The [measurements](minima.csv) use all 318 saved profiles over steps
1911–2228 of Run 104. The shock face here is the number of enclosed
shells at the code's diagnosed accretion shock. It advances discretely.
The first two intervals cover full stays at one face. The final one
ends at the study cutoff. Each minimum is interior to its interval and
unique even allowing half a Float32 spacing on every log temperature.
The table uses the full checkpoint at each minimum. The second shell
outside the shock reaches its minimum two accepted steps earlier in
all three intervals. It has nonzero viscous heating. At the third shell
viscous heating and turbulent mixing vanish at all three minima.

The power ratios are −4.75, −5.37 and −7.02. Over 99% of the gravity
correction at these minima comes from the mismatch between mass
transport and the mass used by the momentum equation. The [work split](../../../../../../transport/work/README.md)
defines both terms. The bounded parabola reverses the sign of this
correction on all three frozen profiles. A change in the density flux
also affects the subsequent solution. The data alone do not justify
switching schemes.

## Independent smooth-flow check

To isolate the spatial error, take a pressureless test fluid in a
fixed point potential with GM = 1, u = −√(2/r) and ρ = r⁻³ᐟ².
It has constant inward flux 4π√2 and u²/2 = 1/r. The radii form a
geometric sequence with q = exp(h). Integrating ρ over each shell
[a,b] gives the exact volume mean 2/(a³ᐟ²+b³ᐟ²). No halo, chemistry,
shock, time step or self-gravity enters this check.

For comparison with the Explorer Mach diagnostic define the pressure
scale P = ρ̄[(uᵢ+uₒ)/2]² / [(5/3) Mach²] and compression scale
C = 4πP(a²uᵢ−b²uₒ). This is a normalization only. The point-mass
problem has no physical compression heating. Divide the discrete
gravity correction and the kinetic advection terms by C. The
[inflow table](inflow.csv) uses Mach 1. Multiply those ratios by
Mach² to change the pressure scale.

For the shell [1,q] let d be its mean density. The harmonic slope
uses neighbouring secants whose ratio is q⁵ᐟ². The reconstructed
density at 1, also the numerical to exact mass flux ratio, is

    F = d [1 + 2(q⁵ᐟ² − q)/((1+q)(1+q⁵ᐟ²))].

At either face, the centred difference of the point potential equals
the local gravity times the distance between adjacent shell midpoints.
The ratio of dual mass to the product of that distance, face area and
exact density is

    D = 2 sinh(3h/2) / (3 sinh h).

Both fluxes have the same bias. A zero change of shell mass therefore
coexists with a discrepancy in work. With m the shell mass, the
gravity correction is −m√2(1+q⁻⁵ᐟ²)(1−F/D)/2. Expanding at h = 0 gives
F = 1 − 9h²/16 + O(h³) and D = 1 + 5h²/24 + O(h⁴). The resulting
gravity correction divided by C tends to −(185/432) h² Mach² at leading
order. Kinetic redistribution contributes +(5/72) h² Mach². The tests
compare the face calculation with closed forms for both powers and
check the extrapolated coefficients.

| Subdivision | Flux ratio F | D | Gravity / C at Mach 10 | Kinetic / C at Mach 10 |
|---:|---:|---:|---:|---:|
| 1 | 0.957162 | 1.013904 | −3.320 | +0.466 |
| 2 | 0.989770 | 1.003477 | −0.772 | +0.118 |
| 4 | 0.997537 | 1.000869 | −0.186 | +0.029 |
| 8 | 0.999398 | 1.000217 | −0.046 | +0.007 |

At the measured Mach numbers the smooth model gives gravity ratios
of −2.40, −2.76 and −3.64. The real magnitudes are about twice as
large. Spatial resolution matters even in smooth inflow. The next
test needs coupled refinement across the moving shock. The analytic
test cannot establish convergence of the cloud or the temperature
that the refined solution will reach.

## Reproduce

Use the [parent environment](../README.md) and set RUN104 to the
managed calculation retaining every checkpoint and profile. Start
in the verification checkout. The last two columns of minima.csv
identify the full log-temperature sequences in each sampled shell
and the selected checkpoint files.

```sh
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/front/upstream/inflow
(cd "$d" && shasum -a 256 -c SHA256SUMS)
w=$(mktemp -d)
python3 -B -m unittest test_ballistic_inflow test_upstream_work
python3 -B test/check_ballistic_inflow.py "$RUN104" "$w/inflow"
cmp "$w/inflow/minima.csv" "$d/minima.csv"
cmp "$w/inflow/inflow.csv" "$d/inflow.csv"
```
