# The first saved crossing of 10⁻¹⁴ g/cm³

The [peak-density brackets](paired.csv) refer to the same static halo,
gas grid and initial cloud. Time is measured from the blue z = 19
initial profile. Ranges use the states on either side of the crossing.

| Run | Steps | Age (yr) | Centre (K) | Central hydrogen nuclei in H₂ |
|---|---|---:|---:|---:|
| [57](../../z19-density/fallback/README.md) | 143–144 | 4,353,278–4,353,298 | 685.04–686.92 | 7.30–7.47% |
| [60](../README.md) | 156–157 | 4,350,539–4,350,558 | 684.31–685.96 | 7.18–7.33% |

The saved brackets put the crossing 2,720–2,759 years earlier in
Run 60. This compares two adaptive calculations with different solver
revisions. It does not separate the effects of gravity work, radiation
and time integration. The [earlier time refinement](../crossing/window/README.md)
demonstrates accumulated density errors well before this phase.

## The molecular cloud

At step 157 neutral three-body chemistry contributes 99.89% of
[central net H₂ production](central.csv) and 96.66% of
[volume-integrated net production](integrated.csv). The [binding
power](binding.csv) is 77.73% of H₂ line cooling at the centre and
14.07% integrated over the cloud. This diagnostic measures energy
already included in the equation of state. No heating was added.

Across steps 141–157 the [first two temperatures](core.csv) differ by
at most 3.11e−8 K and the largest single share of positive H₂ cooling
is 9.72% rounded up. The largest residual speed at the origin is
1.61e−24 cm/s rounded up. The zero-velocity constraint remains imperfect.
The minimum [Jeans length in local cell widths](resolved.csv) is 16.94
at the seven sampled times. The largest accepted timestep divided by
local net H₂ production time is 0.0474. These are endpoint diagnostics.
No protostar has been identified.

The [timed steps](total.csv) took 1,032.85 seconds to advance
458.80 years with 24,886 GMRES iterations and 102 H₂ transfers.
Four steps with retries took 457.83 seconds including final successes.
No [radiation midpoint](radiation_midpoints.csv) check asked for a retry.
[H₂ escape](lines.csv) across these steps totals 1.22894e45 erg.
Absolute individual step imbalances sum to 6.82806e39 erg.

## Reproduce

Use Run 57 as RUN, Run 60 as Z and a fresh directory path in `dir`.
Run from the verification checkout in Bash. Both inputs remain separate.

```bash
set -eo pipefail
d=docs/verification/z19-gravity-time
p="$d/formation"
python3 -B scripts/cloud_prefix.py "$Z" 157 "$dir" --extend
python3 -B scripts/cloud_cost.py "$dir" 140 151 157 > "$dir/cost.csv"
python3 -B scripts/cloud_line_budget.py "$dir" > "$dir/lines.csv"
python3 -B scripts/red_reversal.py "$Z" 157 --core --z19 --report-origin > "$dir/core.csv"
python3 -B scripts/cloud_acoustics.py "$Z" 141 157 > "$dir/acoustics.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 141 157 > "$dir/central.csv"
for k in integrated binding
do
  python3 -B scripts/cloud_chemistry.py "$Z" 141 157 --zone "$k" > "$dir/$k.csv"
done
python3 -B scripts/cloud_cost.py "$dir" 140 157 > "$dir/total.csv"
python3 -B scripts/cloud_resolution.py "$Z" 141 146 150 151 152 156 157 > "$dir/resolved.csv"
cat "$d"/{startup,continuation,crossing,origin,three-body,retries,formation}/prefix.sha256 | cmp - "$dir/prefix.sha256"
for k in solver core diagnostics conservation radiation_budget radiation_midpoints h2_stages lines
do
  awk -F, 'NR==1 || $1+0>140' "$dir/$k.csv" | cmp - "$p/$k.csv"
done
for k in central acoustics integrated binding cost total resolved
do
  cmp "$dir/$k.csv" "$p/$k.csv"
done
python3 -B scripts/cloud_density.py "$RUN" "$Z" --shell 67 --density 1e-14 | cmp - "$p/paired.csv"
```
