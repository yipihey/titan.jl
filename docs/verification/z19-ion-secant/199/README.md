# Independent spatial refinement of Run 63

**Diagnostic only.** The [step 83 cold shell](cold/README.md)
loses energy by convection to a hotter neighbour even when the
step is subdivided four ways. Treat subsequent evolution as
unverified.

The 199-shell comparison starts at z = 19 under the same solver
`7dafa1ed`, physics, convergence tolerances and time controller as
[Run 63](../README.md). It retains the central sphere from the
origin to 0.03 R☉ and bisects every other shell in log radius.
This tests the spacing around a future shock. Convergence of the
central cell requires a separate experiment.

The [initial check](initial.csv) and [shared face history](shared.csv)
verify all 101 coincident faces, the same configuration, inflow,
static halo and exterior gas. As in the [previous nested grid
experiment](../../z19-density/nested199/README.md), keep the pressure
fit at 1.075166 pc by requesting the mass actually enclosed at the
original interface. The 100-shell input requests 72.48364 M☉ and
selects the first enclosing face, at 126.79960 M☉. The 199-shell
request uses that latter mass. Sampling the same fit raises the
initial central density by 0.425%. The central temperature is
identical. This is a discretization difference already present
before evolution.

## Matched startup

All 24 [checkpoints](prefix.sha256) through step 23 coincide in both
parts of the time coordinate. Neither calculation rejected a step.
At 1,370.415 years the central temperatures differ by 0.000152 K.
The largest difference of **velocity changes** within the fitted
region is 0.145 m/s. The difference of velocities at that time is
0.750 m/s, including the initial mismatch. The [paired shell
comparison](shells.csv) sums extensive quantities across children
before taking ratios. [Integrated H₂ escape](totals.csv) is
3.3313 × 10⁴³ versus 3.3399 × 10⁴³ erg, a 0.257% increase.

Excluding step one, reported step time rises from
[100.16 s](original.csv) to [318.63 s](cost.csv) on one Julia
thread. This includes the cost of the larger transfer problem and
is subject to different concurrent machine loads. These numbers
only cover startup. They establish no convergence of later shock
heating or the stellar radius. Keep this run separate from the
original calculation.

## Common clocks through the restart

The [continuation](34/solver.csv) adds eleven [verified checkpoints](34/extension.sha256).
Both clocks still match exactly at 109,662.36 years, step 34.
The [shared faces](34/shared.csv) show a growing difference in the
velocity changes inside the fitted region. At step 34 the largest
difference is 15.08 m/s at coarse face 80, measured relative to
each grid's initial velocity. Central temperatures are 174.01 and
173.05 K. Integrated H₂ escape [differs by 0.252%](34/totals.csv).
Agreement of this integral can hide local differences in the
[paired shells](34/shells.csv). The step 35 proposals differ, so
later comparisons require synchronization in physical time.

Steps 25–34 take [46.02 s](34/original.csv) and [150.24 s](34/cost.csv).
Each run uses 80 Newton iterations and 30 line transfers with no
retries. The 3.26-fold cost increase persists after excluding the
restart and compilation step.

The [public replay](public.json) and [mobile browser](mobile.jsonl)
checked Run 65 across the restart. The browser retrieved the first
2,540,832 profile bytes in 446,885 bytes of compressed payload and
reused all earlier bytes at both updates. It transferred another
37,773 and 62,297 profile bytes through steps 24 and 26. The full
decoded profiles matched by SHA-256 and displayed central temperature
and timestep matched the archived diagnostics at each check.

## The pulse returns on the finer grid

In the independent [Run 65 continuation](pulse/solver.csv) the
[central temperature](pulse/centre.csv) rises from 142.56 K at
449,938 years to 158.89 K at 463,500 years. Central density rises
18.33% while the central H₂ lines cool the gas. As in the
[earlier fine calculation](../../z19-density/nested199/pulse/README.md),
the compression extends well beyond the first sphere.

* The [largest absolute log density change](pulse/peak.csv) at
  steps 45–49 moves inward from shell 132 to 114. At step 50
  the first 130 positive-radius faces move outward.
* At steps 42–54, the [first two shells](pulse/flow.csv) differ
  by at most 1.20 × 10⁻¹⁰ K. Their outer-face velocities divided
  by radius agree to 8.12 × 10⁻¹¹ relative. The origin is at rest.
  There is no evidence of isolated heating at the origin here.
* Steps 45–49 span 6.4 to 15.7 local acoustic crossings at the
  peak change. Estimate the sound speed from the mean face speed
  and exported Float32 Mach number. The [earlier refinement](../../z19-density/nested199/pulse/matched/longer/README.md)
  found strong sensitivity to time resolution. The recurrence
  alone cannot establish the physical amplitude of this wave.

## Reproduction

Use the [Run 63 shell environment](../README.md) and initial 100-shell
calculation Y. Set FINE and OUT to fresh paths. Checkpoints and logs
remain in FINE. The original Julia launcher uses existing compiled
modules, optimization level 2 and one thread. The second invocation
continues the verified checkpoint. Check the committed step at each
wall stop before continuing.

```bash
set -eo pipefail
"$S/bin/titan" run z19 --cloud-msun 20000 --nz 199 --rtol 0.005 \
  --compatible-gravity-work --h2-tables "$TABLES" --cia --transient-ir \
  --support-msun 126.79960170393508 --h2-iteration secant --every 1 --snap 1 \
  --steps 128 --wall 2400 --until 43247019539.667015 --out "$FINE"
cmp "$Y/config.toml" "$FINE/config.toml"
cmp "$Y/boundary.toml" "$FINE/boundary.toml"
d="$OUT/fine23"
python3 -B scripts/cloud_prefix.py "$FINE" 23 "$d" --extend
python3 -B scripts/abn02_initial.py "$FINE" 23 > "$d/initial.csv"
python3 -B test/check_supported_grid.py "$Y" 23 "$FINE" 23 "$d/paired" --history
python3 -B scripts/cloud_cost.py "$d" 0 1 23
python3 -B scripts/cloud_prefix.py "$Y" 23 "$OUT/base23" --extend
python3 -B scripts/cloud_cost.py "$OUT/base23" 0 1 23
"$S/bin/titan" resume "$FINE" --h2-tables "$TABLES" --every 1 --snap 1 \
  --steps 1024 --wall 14400 --until 2.840184e14
d="$OUT/fine34"
python3 -B scripts/cloud_prefix.py "$FINE" 34 "$d" --extend
head -28 "$d/prefix.sha256" | cmp - "$OUT/fine23/prefix.sha256"
python3 -B test/check_supported_grid.py "$Y" 34 "$FINE" 34 "$d/paired" --history
head -25 "$d/paired/shared.csv" | cmp - "$OUT/fine23/paired/shared.csv"
python3 -B scripts/cloud_cost.py "$d" 23 24 34
python3 -B scripts/cloud_prefix.py "$Y" 34 "$OUT/base34" --extend
python3 -B scripts/cloud_cost.py "$OUT/base34" 23 24 34
python3 -B scripts/cloud_prefix.py "$FINE" 54 "$OUT/pulse" --extend
head -39 "$OUT/pulse/prefix.sha256" | cmp - "$d/prefix.sha256"
tail -20 "$OUT/pulse/prefix.sha256" | cmp - docs/verification/z19-ion-secant/199/pulse/extension.sha256
python3 -B scripts/cloud_acoustics.py "$FINE" 42 54 > "$OUT/pulse/centre.csv"
python3 -B scripts/cloud_acoustics.py "$FINE" 42 54 --central-flow > "$OUT/pulse/flow.csv"
python3 -B scripts/cloud_acoustics.py "$FINE" 42 54 --peak-change > "$OUT/pulse/peak.csv"
```

For a live check set PUBLIC to the explorer root and run during
continuation. The observed steps and byte counts depend on timing.

```bash
python3 -B scripts/explorer/verify.py "$PUBLIC" run65 "$FINE"
node test/explorer_cloud_live.cjs "${PUBLIC}?run=run65" "$FINE"
```
