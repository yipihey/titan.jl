# First nonzero nuclear diagnostic in Run 63

The nuclear network returns zero below 100,000 K in
[network_rates!](../../../../src/kinetics/NucNet.jl). The first
nonzero **endpoint** records the model crossing this cutoff.
Nuclear power is still tiny. This is not evidence of ignition
or a main sequence star.

| [Step](nuclear.csv) | Centre (K) | Hottest shell (K) | Shells with nonzero net power | Net luminosity (L☉) |
|---:|---:|---:|---:|---:|
| 562 | 98,349.9 | 99,997.0 | 0 | 0 |
| 563 | 98,467.2 | 100,246.9 | 1 | 5.3323 × 10⁻²⁰ |
| 583 | 100,014.4 | 103,564.1 | 8 | 4.9418 × 10⁻¹⁹ |

Shell 12 first crossed the threshold. Its contribution remained largest
through 583. Deuterium capture accounts for nearly all the recorded
power. Step 583 is the first central crossing. Endpoint sampling cannot
locate the first internal stage above the cutoff.

We loaded each of 584 checkpoints, called the existing network directly
with its density, temperature and isotope abundances, and integrated
over spherical shell masses. All 4,088 nuclear scalar values (net and
six process groups) matched the diagnostic history, exported track and
frame metadata exactly. The hottest shell in each binary profile agrees
with the saved state at Float32 log precision. This checks evaluation,
aggregation and export. The rates themselves, isotope transport and
integration through burning still need independent tests.

## Relevance to 5c940226

The [next 64 steps](solver.csv) after the [previous survey](../timesteps/late/README.md)
used 839 accepted Newton iterations and 7,179 GMRES iterations including
retries. The [seven retries](cost.csv) were all time error rejections.
The 21 steps starting with 563 advanced 6,851,569 s in 835 wall s.
There is no Newton failure here motivating an isotope correction.

Neither proposed [physical limit](limits.csv) shortened the 64
incoming proposals. Among the [57 eligible growth decisions](bounds.csv),
46 stay fixed, ten are uncertain and only the proposal for 522
would definitely shrink (1.20 to 1.10). That step passed immediately.
All four eligible decisions preceding retries stay fixed. The other
three retries follow earlier retries, outside this comparison.
Keep the controller and nuclear equations unchanged.

## Reproduction

Use the [parent environment](../README.md), solver S at `7dafa1ed`
and the [519-step prefix](../timesteps/late/README.md).

```bash
set -eo pipefail
p=docs/verification/z19-ion-secant/nuclear
d="$OUT/through583"
python3 -B scripts/cloud_prefix.py "$Y" 583 "$d" --extend
cat "$OUT/through519/prefix.sha256" "$p/extension.sha256" | cmp - "$d/prefix.sha256"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S" \
  scripts/cloud_nuclear.jl "$Y" "$d/prefix.sha256" 0 583 > "$d/nuclear.csv"
python3 -B test/check_cloud_nuclear.py "$Y" "$d"
awk -F, 'NR==1||$1>=519' "$d/nuclear.csv" | cmp - "$p/nuclear.csv"
awk -F, 'NR==1||$1>=520' "$d/solver.csv" | cmp - "$p/solver.csv"
python3 -B scripts/cloud_cost.py "$d" 519 562 583 | cmp - "$p/cost.csv"
python3 -B scripts/cloud_step_limits.py "$Y" "$d" 519 583 > "$d/limits.csv"
cmp "$d/limits.csv" "$p/limits.csv"
python3 -B test/check_step_growth.py "$d" --bounds | cmp - "$p/bounds.csv"
```
