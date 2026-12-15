# Independent spatial refinement of Run 63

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
```
