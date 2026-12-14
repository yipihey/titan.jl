# Central H₂ recovery and continued destruction farther out

The [neutral three-body rate](central.csv) becomes positive at step
295. The sum over **all** H₂ chemical channels stays negative until
299, when the [central fraction](response.csv) also begins to rise.
The first two shells differ in temperature by at most 2.15 × 10⁻⁶ K
from 279 through 300. The [largest share](edge.csv) of positive line
cooling in one shell is 11.68%. There is no large central temperature
or single-shell cooling spike in these snapshots.

| Step | Central T (K) | Central H₂ fraction | Neutral three-body | HD exchange | All channels |
|---:|---:|---:|---:|---:|---:|
| 294 | 1943.98 | 0.935187 | −70,427 | −57,618 | −127,453 |
| 295 | 1981.66 | 0.929536 | +12,691 | −197,581 | −183,769 |
| 298 | 2078.66 | 0.920572 | +4,827,780 | −4,955,509 | −121,480 |
| 300 | 2126.93 | 0.922961 | +31,846,566 | −30,700,508 | +1,162,859 |

Rates count H₂ molecules per cm³ per second at the accepted endpoint.
The positive neutral term at 300 gives an apparent [binding power](binding.csv)
of 28,649 erg g⁻¹ s⁻¹, almost 1,920 times local H₂ line cooling. The
neutral channel misses the large opposite contribution from HD exchange.
The EOS already accounts for chemical binding. The neutral term cannot
be interpreted as a separate heating rate to add to the gas.

The [HD balance discrepancy](../../../z19-density/hd-cycle/README.md)
seen in Run 57 remains relevant. Even the sign of the neutral term
at 300 changes under the fixed-state partition-sum sensitivity check.
The local derivative gives a 65 s response time, versus a 4.46 × 10⁶ s
accepted step. A frozen-temperature, single-channel derivative cannot
describe the full stiff H₂–HD system. The reversal in the computed
state has yet to be validated as a physical effect.

## Which shells are changing?

Count consecutive shells from the origin with strictly negative stored
net H₂ chemical source. At 298 there are 44 shells out to 1.3951 × 10¹⁴
cm containing 0.316 M☉. Gravity at this face is −2.154 × 10⁻³ cm/s²
and the pressure contribution is +9.247 × 10⁻⁴ cm/s². Among these shells
the smallest local Jeans wavelength divided by shell width is 13.75,
at shell 40. This uses the gas sound speed recovered from saved Mach
numbers and the uniform gas reference √(π / Gρ). It is a sampling
indicator. A spatial convergence test is still needed.

At 299 the connected count drops to zero. The [volume integral](integrated.csv)
over all destroying shells still grows in magnitude from 4.10 × 10⁴⁶
at 298 to 4.60 × 10⁴⁶ molecules/s at 300. A positive central rate
excludes detached layers from the connected region. Empty regions
leave the force and resolution columns blank. The inner radius remains
exactly zero. The tiny nonzero origin velocity and mass are retained.

## Explorer and reproduction

Use `?run=run60&view=h2-net` for the net rate divided by the sum of
absolute channel rates. The central ratio goes from −0.01241 at 298
to +0.01859 at 300. Each channel already includes reverse reactions.
The chart uses the separately saved net rate. The phone-sized Funnel
test checked 144 exported central and peak values against the profiles.

The [12 steps](cost.csv) advanced 4.32 years in 489 solver seconds.
One error rejection occurred at 298. The sum of absolute [energy
imbalances](lines.csv) was 3.83 × 10⁻⁸ of H₂ escape.
Use Z, TABLES and the through-288 prefix PREV from the
[preceding audit](../README.md), a fresh OUT and the explorer URL.

```bash
set -eo pipefail
d=docs/verification/z19-gravity-time/dissociation/edge
part=docs/verification/continuum/gain/coupled/long/chemistry/dissociation
python3 -B scripts/cloud_prefix.py "$Z" 300 "$OUT" --extend
cat "$PREV/prefix.sha256" "$d/prefix.sha256" | cmp - "$OUT/prefix.sha256"
python3 -B scripts/cloud_line_budget.py "$OUT" > "$OUT/lines.csv"
for k in solver diagnostics conservation radiation_budget radiation_midpoints h2_stages lines
do
  awk -F, 'NR==1 || $1+0>288' "$OUT/$k.csv" | cmp - "$d/$k.csv"
done
python3 -B scripts/cloud_cost.py "$OUT" 288 300 | cmp - "$d/cost.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 289 300 | cmp - "$d/central.csv"
for kind in integrated binding peak
do
  python3 -B scripts/cloud_chemistry.py "$Z" 289 300 --zone "$kind" | cmp - "$d/$kind.csv"
done
python3 -B scripts/cloud_acoustics.py "$Z" 289 300 | cmp - "$d/acoustics.csv"
python3 -B scripts/cloud_molecular_core.py "$Z" 289 300 --fixed-shell 49 | cmp - "$d/molecular.csv"
python3 -B scripts/cloud_central_h2.py "$Z" --profiles 289 300 | cmp - "$d/transport.csv"
python3 -B scripts/cloud_dissociation.py "$TABLES" "$part/dunham.csv" "$d/central.csv" \
  --solver "$d/solver.csv" | cmp - "$d/response.csv"
python3 -B scripts/cloud_resolution.py "$Z" {279..300} --dissociation | cmp - "$d/edge.csv"
python3 -B -m unittest discover -s test -p test_cloud_resolution.py
node test/explorer_h2_tracks.cjs "${URL}?run=run60&view=h2-net" "$d/central.csv" "$d/peak.csv"
```
