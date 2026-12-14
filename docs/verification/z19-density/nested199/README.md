# Run 58 at 1,370.415 years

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
```

Use the original managed directory to check archived hashes and
timings. For a new run create a fresh prefix with `--extend` and
keep its measured costs and digests separately. The explorer uses
`?run=run58&view=wave` in the existing catalog. Use the local run
identifier when serving a different selection.
