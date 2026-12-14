# Run 58 and the effect of refining the outer grid

**Interrupted at step 106.** The [last verified files and thermal response](../ir-response/README.md)
record the failure in shell 138. Retain this run for diagnosis only.

This is a new resolution comparison from the same low-density z = 19
profile as [Run 57](../README.md). Both calculations use solver
900a318f. This run uses 199 shells and retains the original timestep
policy. No numerical trial or earlier solution contributes state.

## What changes on the finer grid?

Keep the central sphere from zero to 0.03 R☉ unchanged. Split each
of the other 99 shells in half in log radius. All 101 original faces
coincide exactly. This tests the outer spacing and its effect on the
central solution. It leaves central-cell convergence open.

The original pressure fit requests 72.48364088190752 M☉. Its first
enclosing face contains 126.79960170393508 M☉ at 1.07516597 pc.
Repeating the lower request on the finer grid would move the interface
to 94.69 M☉. Instead request the original enclosed mass as in the
[fixed-face survey](../../z19-wide/same.csv). The [initial audit](initial.csv)
verifies the same halo and gas profile constraints. Initial velocities
and gas masses match exactly at the interface and on every shared face
outside it. Sampling the pressure fit on different shells changes the
interior, including a 0.425% higher central density at initialization.

The [comparison](shared.csv) separates the initial mismatch from
subsequent motion. For each shared face compute the difference in
velocity between runs, and separately the difference of their changes
since time zero. Take the largest magnitude of each within the fit.
The initial mismatch is 0.695 m/s, reaching 0.750 m/s at 1,370 yr.
The maximum difference in the changes themselves is 0.145 m/s.
The maxima may occur on different faces. The [early z19 state](../startup/core.csv)
already includes outward motion. Its peak speed alone cannot measure
a startup wave.

| Quantity | 100 shells | 199 shells |
|---|---:|---:|
| Initial pressure support / gravity in fitted region | 0.7342 | 0.7696 |
| Peak speed change within fitted region (m/s) | 0.688 | 0.635 |
| Final central T (K) | 174.808646 | 174.808494 |
| Integrated escaping H₂ energy (erg) | 3.331305e43 | 3.339869e43 |
| Solver seconds for steps 2–23 | 89.97 | 313.67 |

All 24 clocks match in both parts. The [motion history](core.csv)
finds a maximum absolute temperature difference between the first two
zones of 2.78e−10 K or less. This early test cannot rule out wall
heating later. The [shell comparison](shells.csv) sums extensive
quantities before recovering temperature by mass and H₂ abundance by
hydrogen nuclei. The [integrated escaping energy](totals.csv) increases
by 0.257%. Both runs take 23 steps without rejection. At the finer
resolution [solver time after the first step](cost.csv) increases
by a factor of 3.49, using one Julia thread. Peak RSS was 6.05 GiB
including compilation. The runs had different concurrent loads.

The [phone check](live.jsonl) followed two automatic updates, from
step 0 through 2 and 5. It checked the selected frame against the
provenance digest, temperature and timestep in the managed run.
The [step 23 route check](explorer.json) covers 24 frames totalling
2,540,832 profile bytes. The [archive digest](archive.sha256)
identifies the local copy from before continuation. All 134 files
were checked byte for byte. The startup records stay fixed as Run 58
continues from its own checkpoint.

## After resuming from step 23

All 35 saved times through step 34 match exactly in both clock
components. Step 35 lands at different physical times and is
excluded. The [shared history](common/shared.csv) uses one row per
accepted time from step 0. It measures velocity changes relative to
each run's own initial profile, including the initial outward flow.

| Age (yr) | Central T, 100 / 199 shells (K) | Peak velocity change, 100 / 199 shells (m/s) | Largest difference of changes on shared faces (m/s) |
|---:|---:|---:|---:|
| 1,370 | 174.809 / 174.808 | 0.688 / 0.635 | 0.145 |
| 14,531 | 174.527 / 174.509 | 7.61 / 8.43 | 2.99 |
| 109,662 | 174.012 / 173.046 | 70.62 / 83.73 | 15.08 |

The last row has a 0.252% difference in [integrated escaping H₂
energy](common/totals.csv). This close agreement hides larger local
differences. The [largest temperature difference](common/shells.csv)
after mass averaging is 9.65 K in shell 97 near 40 pc. The largest
difference in line power occurs in shell 93 near 14 pc. The central
temperature difference grows to 0.97 K. Origins stay at rest on both
grids. The velocity difference warrants a longer comparison, with
matched output times when the controllers choose different steps.

Steps 25–34 take [43.06 s](common/base-cost.csv) and
[146.48 s](common/cost.csv), respectively, with no rejection.
Step 24 includes fresh compilation on both grids. The original
startup archive ends at step 23. The [longer record](common/pin/prefix.sha256)
pins the continuing managed directory through 34.

The [later compression and rebound](pulse/README.md) reach the
centre around 460,000 yr. The two innermost temperatures track one
another, while the velocity reverses across many shells. This wave
is poorly sampled in time in the 100-shell reference.
In a [separate replay with shorter intervals](pulse/matched/longer/README.md)
the fine solution shows a pronounced earlier compression near
295,000 yr. At [face 139](pulse/enthalpy/README.md) the original
trajectory develops a separate problem with the dilute-gas response.

## Reproduction

Use the [Run 57 setup](../README.md) with the same Julia environment,
solver tree, input tables and one thread. Keep the 100-shell reference
in RUN. Select a fresh FINE directory. The following startup comparison
also works on the original prefixes after either run has continued.

```bash
"$SOLVER/bin/titan" run z19 --cloud-msun 20000 --nz 199 --rtol 0.005 \
  --compatible-gravity-work --h2-tables "$TABLES" --cia --transient-ir \
  --support-msun 126.79960170393508 --every 1 --snap 1 --steps 128 --wall 2400 \
  --until 43247019539.667015 --out "$FINE"
d=docs/verification/z19-density/nested199
python3 -B scripts/cloud_prefix.py "$FINE" 23 "$d"
python3 -B scripts/abn02_initial.py "$FINE" 23 | cmp - "$d/initial.csv"
python3 -B scripts/red_reversal.py "$FINE" 23 --core --z19 | cmp - "$d/core.csv"
python3 -B scripts/cloud_line_budget.py "$d" | cmp - "$d/lines.csv"
python3 -B scripts/cloud_cost.py "$d" 0 1 23 | cmp - "$d/cost.csv"
python3 -B test/check_supported_grid.py "$RUN" 23 "$FINE" 23 "$OUT/paired"
for name in shared totals shells
do
  cmp "$OUT/paired/$name.csv" "$d/$name.csv"
done
"$SOLVER/bin/titan" resume "$FINE" --h2-tables "$TABLES" --every 1 --snap 1 \
  --steps 1024 --wall 14400 --until 2.840184e14
# Once step 34 is committed, use p for the Run 57 prefix through 328.
python3 -B scripts/cloud_prefix.py "$FINE" 34 "$d/common/pin"
python3 -B test/check_supported_grid.py --history "$RUN" 34 "$FINE" 34 "$OUT/common"
for name in shared totals shells
do
  cmp "$OUT/common/$name.csv" "$d/common/$name.csv"
done
python3 -B scripts/cloud_cost.py "$d/common/pin" 23 24 29 34 | cmp - "$d/common/cost.csv"
python3 -B scripts/cloud_cost.py "$p" 23 24 29 34 | cmp - "$d/common/base-cost.csv"
python3 -B scripts/cloud_line_budget.py "$d/common/pin" | cmp - "$d/common/lines.csv"
```

Use the original managed directory to check archived hashes and
timings. For a new run create a fresh prefix with `--extend` and
keep its measured costs and digests separately. The explorer uses
`?run=run58&view=wave` in the existing catalog. Use the local run
identifier when serving a different selection.
