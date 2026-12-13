# Three-body H₂ formation in the spectral pilot

The first crossover in steps 175–236 occurred at the [centre](central.csv)
between 205 and 206. In the [densest shell](peak.csv) it was between
204 and 205. This uses the first maximum of the saved Float32 log
density. It can move between shells and is not a Lagrangian trajectory.
The brackets are sampled times. Earlier steps were outside this check.

| Zone | Step | Myr | T (K) | H nuclei (cm⁻³) | H⁻ | Neutral three-body | Net |
|---|---:|---:|---:|---:|---:|---:|---:|
| Centre | 205 | 4.01794 | 146.91 | 2.792e6 | 8.230e−12 | 8.131e−12 | 1.673e−11 |
| Centre | 206 | 4.02062 | 147.56 | 2.833e6 | 8.406e−12 | 8.453e−12 | 1.723e−11 |
| Centre | 236 | 4.27080 | 328.44 | 1.747e7 | 2.346e−10 | 8.907e−10 | 1.122e−9 |
| Shell 43 | 236 | 4.27080 | 314.88 | 1.822e7 | 2.451e−10 | 1.054e−9 | 1.300e−9 |

All reaction columns give molecules cm⁻³ s⁻¹ and include reverse
reactions. At step 236 the central neutral channel supplied 79.35% of
net local production, yet only 0.1816% of hydrogen nuclei were in H₂.
The ratio of step duration to the local chemical change time,
Δt |R_net| / n(H₂), reached 0.0202 at the centre and 0.0224 at the
peak over this interval. This estimate uses endpoint rates. Mixing
and advection can also change abundance.

## Independent forward-rate calculation

Use temperatures in kelvin and number densities in cm⁻³. With H the
neutral atomic density, the reference forward rate is

    H² [ k_H H + (k_H / 8) n(H₂) + k_He n(He) ].

The coefficients in cm⁶ s⁻¹ are k_H = 5.5e−29 / T from
[Palla, Salpeter & Stahler 1983, Table 1](https://adsabs.harvard.edu/pdf/1983ApJ...271..632P#page=3)
and k_He = 6.9e−32 T^−0.4 from
[Glover & Abel 2008, Table A1, reaction 32](https://arxiv.org/pdf/0803.1768#page=26).
The latter paper gives the molecular collider ratio in section 2.1.5.
The independent calculation reads the full precision nuclear abundances
and chemical fractions. It uses the solver's elemental mass convention,
including deuterium, and computes D/H directly from nuclear abundances.
It checks the saved zone, temperature, density and abundances at the
precision of the explorer.

Over the 124 samples, 104.1–328.5 K, the signed neutral rate agreed
with the forward estimate to within 5.67e−8 relative. The six channel
sum differed from the saved net by at most 7.29e−8 of the sum of
absolute rates. The export rounds each binary fraction separately to
Float32. Agreement at this precision tests the normalization and
collider weights in cold gas. It cannot validate the reverse rate in
hot gas.

**Rate choice matters.** The cloud starts from the digitized ABN02
conditions. Its rate for the atomic hydrogen collider differs from
the one attributed to ABN02 in [Glover & Abel, equation 21](https://arxiv.org/pdf/0803.1768#page=4).
The abn_forward column substitutes that fit, retains the same 1/8
factor and helium term and freezes the gas state. At the centre the
reference used by Titan gives 20.9 times this alternative at step 206
and 13.5 times at 236. The alternative forward rate remains below the
recorded H⁻ channel in all 124 samples. The gas would respond to a
rate change. These ratios cannot predict a revised crossover time.
No rate has been changed.

## Line transfer

Using the populations saved in the same checkpoints, the [line
audit](depths.csv) bounded the absolute optical depth of any single
line by 0.004481 over the 62 frames and 231 transitions. The bound
sums each shell’s longest chord times the absolute peak extinction.
A velocity shift cannot raise a Gaussian above its peak. At step 236
the largest systemic-frequency depth on a diameter was 0.001538 for
line 146, (v,J) = (1,3) → (0,1) at 2.12183 μm. This is a bound for
individual lines on the saved mesh. Continuum extinction, line
overlap and later evolution are separate questions.

## Reproduction

Use analysis e218f55, solver 601792e, Python 3.11+, h5dump and the
inputs of the [pilot](../README.md). The depth summary includes each
input checkpoint digest. LINES must be a new directory. The complete
per-transition output is lines.csv in that directory.

```sh
python3 -B test/test_cloud_chemistry.py
python3 -B scripts/cloud_chemistry.py "$RUN" 175 236 > central.csv
python3 -B scripts/cloud_chemistry.py "$RUN" 175 236 --zone peak > peak.csv
julia --startup-file=no --project="$SOLVER" scripts/line_depths.jl "$TABLES" "$LINES" "$RUN" 175 236
```

The [extension to step 280](late/README.md) measures when both regions
reach 10⁸ H nuclei cm⁻³ and tracks the change in the deepest line.
