# HD emission along Run 60

The [saved states](rates.csv) cover all 100 shells from step zero
through step 110. At step 57 the independent ten-level calculation
gives 2.4214e−4 erg g⁻¹ s⁻¹ of central HD cooling, compared with
3.8592e−4 from Titan. The difference varies in size and sign. At
step 80 Titan gives **less** central cooling. No constant correction
would reproduce all of these fixed-state comparisons.

The calculation uses the [Run 57 data and independent checks](../../z19-density/hd/README.md)
for the HD rotational ladder and HD–H collisions. It assumes a fixed
54.5 K blackbody and statistical equilibrium. Titan uses its evolving
IR group, fit coefficients and interpolation. Both calculations use
the same saved gas state and HD abundance at each point. This
comparison does not evolve that abundance under a changed loss
function. It cannot assign a temperature error to HD in isolation.

| Step | Central T (K) | Central fit / thin | Integrated fit / thin | Central bridge / vacuum | Largest depth bound |
|---:|---:|---:|---:|---:|---:|
| 50 | 184.10 | 1.618 | 1.356 | 1.591 | 0.0000621 |
| 57 | 179.01 | 1.594 | 1.421 | 1.698 | 0.0000855 |
| 61 | 129.19 | 1.363 | 1.490 | 1.396 | 0.000399 |
| 69 | 101.92 | 1.073 | 1.302 | 1.022 | 0.00570 |
| 80 | 219.03 | 0.802 | 1.139 | 1.002 | 0.00115 |
| 110 | 619.51 | 1.097 | 1.210 | 1.000 | 0.0253 |

## Which assumption matters?

All powers are rates at a saved instant. The central columns are in
erg g⁻¹ s⁻¹ and spherical volume integrals are in erg s⁻¹. Positive
values cool the gas. Neither rate includes H₂.

- **thin** solves ten levels including CMB excitation and stimulated
  emission. **vacuum** solves the same system without the bath.
- **bridge** takes the low-density and LTE limits of that same
  vacuum system, combining them as L₀ L∞ / (L₀ + L∞). At step 57
  this alone overestimates the vacuum rate at the centre by 69.8%.
- **fit_emit** uses Titan's fitted limits and the same interpolation.
  It is 90.0% of the central bridge estimate at step 57.
  **fit** applies the net exchange factor using the stored IR energy
  and an independent Planck integral up to the first group edge.
  At the same step this factor is 0.9914, while the ratio of the
  ten-level bath and vacuum rates is 0.9511.

Using a trapezoid on the saved endpoints across steps 49–69 gives
1.869e46 erg for the integrated fit and 1.315e46 erg for the thin
estimate. These are estimates along a single gas trajectory. The
solver has its own stage quadrature and the gas evolves in response
to its cooling. The two trapezoids do not represent independent
simulations or an energy conservation test.

## Bounds on optical depth and relaxation

Use the Gaussian line centre formula of [van der Tak et al., section 3.1](https://arxiv.org/pdf/0704.0155#page=4)
with Doppler speed b = √(2 k T / m_HD). For transition u → l the
opacity per unit length at the peak is

```text
α = A λ³ n_HD [(g_u/g_l) p_l − p_u] / (8 π^(3/2) b).
```

Each local peak bounds the magnitude at every frequency, even when
velocity shifts separate the peaks. Take the largest absolute peak
at or outside each radius. This decreasing envelope can be written
as a sum of filled spheres with nonnegative weights. Its central
diameter bounds all chord integrals. The largest of the nine line
bounds in the interval 50–69 is 0.005695 rounded up. These bounds
hold for the computed populations and thermal widths. They do not
include continuum opacity, other molecules, or a change of populations
under internal irradiation.

The [relaxation calculation](../../../../scripts/cloud_hd_opacity.py)
freezes the rates and asks how long it takes any two normalized
populations to contract by a factor e in total variation. For rate
matrix Q choose a uniformization rate λ twice the largest exit rate.
The transition matrix P = I + Q/λ then has at least half the probability
on the diagonal. Square P repeatedly until the maximum distance
between any two rows of P^m is at most 1/4. This bounds the distance
of all mixtures after m events and contraction continues thereafter.
At time 4m/λ the event count N is Poisson with mean 4m. Applying
Markov's inequality to exp(−N) gives

```text
Pr(N < m) ≤ exp[m−1 + 4m(exp(−1)−1)] < 0.080
1/4 + 0.080 < 1/e.
```

Thus 4m/λ is a conservative timescale, evaluated numerically in
Float64. Between steps 50 and 69 this time is below 3.88e−5 of
the accepted timestep in every shell. At step one the bound reaches
50 times the step duration. The bound alone cannot certify a
stationary population during startup. A long numerical step also
cannot rule out rapid unresolved gas changes.

## Reproduce

Use the [original cloud](../README.md) as Z and the previous cloud
as RUN. Supply the digest-checked CDMS and FRIGUS files described
in the [HD input instructions](../../z19-density/hd/README.md)
as CAT and WHEEL. Use a fresh OUT directory. The tests recover the
tabulated integrated intensities for all 12 catalog lines, check
two-state relaxation and chords, and reproduce 70 Run 57 central
HD rates from the archived Julia residual evaluation with maximum
relative difference 6.72e−14.

```bash
set -eo pipefail
mkdir "$OUT"
d=docs/verification/z19-gravity-time
h=docs/verification/z19-density/hd
cat "$d"/{startup,continuation,crossing,origin,three-body}/prefix.sha256 > "$OUT/prefix.sha256"
python3 -B scripts/cloud_hd_levels.py "$h/spectrum.csv" "$CAT" "$WHEEL" | cmp - "$h/levels.csv"
python3 -B test/check_cloud_hd_spectrum.py "$h/spectrum.csv" "$CAT" "$WHEEL"
python3 -B test/check_cloud_hd_opacity.py "$CAT" "$WHEEL" "$RUN"
python3 -B scripts/cloud_hd_opacity.py "$Z" "$OUT/prefix.sha256" "$CAT" "$WHEEL" 110 | cmp - "$d/hd/rates.csv"
python3 - "$d/hd/rates.csv" <<'PY'
import csv, math, sys
with open(sys.argv[1]) as f:
    rows = list(csv.DictReader(f))
for field in ("fit_erg_s","thin_erg_s"):
    print(field, math.fsum(float(b["dt_s"])*(float(a[field])+float(b[field]))/2
          for a,b in zip(rows[49:69],rows[50:70],strict=True)))
PY
```

## Replay in the explorer

Open `?run=run60&view=hd-cooling` on the 60-run viewer. The comparison
opens at the last measured step if the selected frame lacks these data.
Choose the cloud or vacuum comparison from the history menu. The existing
`view=hd` still shows fractionation. Replays attach to a verified
checkpoint sequence, with one row per accepted step. The initial frame
and steps after 110 have no replay data. Exported rows carry the digest of
the replay CSV wherever a measurement is present.

The [public viewer check](public.json) covered 131 frames at step 130.
The phone-sized Chromium test verified all 2,750 attached measurements
against CSV, checked all three comparison ratios at step 57 and exercised
hover, tapping, seeking, export and gaps. The abundance check covered
1,000 shell samples. Its maximum relative discrepancy was 9.16e−8
rounded up. The original Run 57 cooling comparison still passed all 350
measurements in the staged viewer.

Using the same variables as above, generate and attach a replay.
Supply `--ir-replay` when starting a viewer with the original Z directory.
Use the name assigned to Z in the viewer. For a single run this is run1.
The mobile comparison test also needs at least one frame beyond the audit.

```sh
pin="$OUT/prefix.sha256"
python3 -B scripts/cloud_hd_opacity.py "$Z" "$pin" "$CAT" "$WHEEL" 110 --explorer > "$OUT/replay.csv"
python3 -B test/check_cloud_hd.py "$Z" "$pin" 0 23 35 36 68 69 72 74 90 104 > "$OUT/frac.csv"
bin/titan explore "$Z" --ir-replay "$Z" "$pin" "$OUT/replay.csv"
```

From another terminal with the same variables and URL set to the
printed base URL, including its trailing slash, run

```sh
python3 -B scripts/explorer/verify.py "$URL" run1 "$Z" --ir-replay "$pin" "$OUT/replay.csv"
node test/explorer_hd_loss.cjs "$URL" run1 "$OUT/replay.csv"
node test/explorer_hd.cjs "${URL}?run=run1&view=hd" "$OUT/frac.csv"
```
