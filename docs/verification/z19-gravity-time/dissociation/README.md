# Net H₂ destruction in the centre of Run 60

The [central chemistry](central.csv) changes from net formation to
net destruction between steps 279 and 280. That brackets the reversal
between 4,351,805.91 and 4,351,807.54 yr from the blue output. The largest
sampled H₂ fraction is at step 280. An endpoint derivative can be
negative while the fraction still increased over the preceding step.

| Step | Temperature (K) | H nuclei in H₂ | Net neutral rate (cm⁻³ s⁻¹) | Net all channels (cm⁻³ s⁻¹) | Central shells losing H₂ |
|---:|---:|---:|---:|---:|---:|
| 279 | 1499.59 | 0.990837 | +52.46 | +52.59 | 0 |
| 280 | 1520.73 | 0.990904 | −53.93 | −53.75 | 39 |
| 288 | 1745.22 | 0.967659 | −10658.17 | −10713.92 | 44 |

At 288 the [connected inner region](integrated.csv) extends to
1.3951 × 10¹⁴ cm. Local chemistry there destroys 8.19 × 10⁴⁵ molecules/s.
The whole cloud still produces 1.80 × 10⁴⁷ molecules/s net. The
[transport reconstruction](transport.csv) gives a chemical contribution
of −2.251 × 10⁻¹⁰ s⁻¹ to the central fraction. Advection after removing
dilution contributes +5.57 × 10⁻¹⁹ s⁻¹ and mixing is negligible.
The [stellar diagnostic](diagnostics.csv) still identifies no protostar.
The [next twelve steps](edge/README.md) show why a reversal of a
single channel cannot identify the end of dissociation.

At step 284 the magnitude of the central [neutral dissociation energy
sink](binding.csv) first exceeds local H₂ line cooling in these samples.
At 288 these terms are 359.96 and 136.40 erg g⁻¹ s⁻¹. The dissociation
energy is already in the EOS. This comparison omits compressional work
and other energy terms and cannot determine the sign of dT/dt.

## The near cancellation of formation and dissociation

At 288 the [independent ideal-gas reconstruction](response.csv) gives
2,898,796 forward and 2,909,455 reverse reactions per cm³ per second.
The difference reproduces the recorded neutral rate to 0.003 cm⁻³ s⁻¹.
Replacing the 258-level EOS partition sum by the full spectroscopic
list at fixed state changes the reverse rate by 0.25% and the net
destruction rate by 68%. This is a sensitivity measurement. Changing
the level set consistently would also affect the EOS and thermal history.
Both lists give the same bracket for the sign reversal.

For a local check let A, M and He be the number densities of neutral
hydrogen atoms, molecules and neutral helium. Freeze T, He, A + 2M and
the other chemical species. K is the equilibrium value of A²/M. For the
neutral channel alone the reconstructed net molecular production rate is

```text
C = k₄ (A + M/8) + k₃₂ He
R = C (A² − K M)
dR/dM = −(15/8) k₄ (A² − K M) − C (4A + K)
```

The relaxation time is −1/(dR/dM) for a negative slope. The first term
accounts for the changing collider mix. The equilibrium fraction uses
the positive root of A² = K M at the same neutral inventory.

| Step | Step / neutral relaxation time | H₂ fraction at fixed-state equilibrium |
|---:|---:|---:|
| 279 | 0.849 | 0.991680 |
| 280 | 0.944 | 0.990471 |
| 281 | 1.675 | 0.989142 |
| 284 | 10.81 | 0.982321 |
| 288 | 83.41 | 0.967600 |

At 288 the step is 2.178 × 10⁷ s and the local relaxation time is
2.611 × 10⁵ s. Yet the net chemical rate times the step divided by
the molecule density is only 0.00507. The latter measures net change
at the endpoint and can vanish even for very fast exchange. The step
also spans 0.151 of the [central free-fall time](acoustics.csv). A stiff
implicit method can track a moving equilibrium on steps longer than a
fast mode. The fixed-temperature derivative alone cannot certify the
coupled integration or prescribe a timestep limit.

## Cost and reproduction

These [30 steps](cost.csv) advanced 233.75 yr in 5,029 solver seconds
including a restart. There were no retries. The sum of absolute
[energy imbalances](lines.csv) was 3.19 × 10⁻⁸ of H₂ escape.
Use the original [Run 60](../README.md) directory Z, literature table
root TABLES and a fresh directory OUT from the verification checkout.

```bash
set -eo pipefail
p=docs/verification/z19-gravity-time
d="$p/dissociation"
part=docs/verification/continuum/gain/coupled/long/chemistry/dissociation
python3 -B scripts/cloud_prefix.py "$Z" 288 "$OUT" --extend
cat "$p"/{startup,continuation,crossing,origin,three-body,retries,formation,line-depth,fallback,recovery,thick,trapping,molecular,dissociation}/prefix.sha256 | cmp - "$OUT/prefix.sha256"
python3 -B scripts/cloud_line_budget.py "$OUT" > "$OUT/lines.csv"
for k in solver diagnostics conservation radiation_budget radiation_midpoints h2_stages lines
do
  awk -F, 'NR==1 || $1+0>258' "$OUT/$k.csv" | cmp - "$d/$k.csv"
done
python3 -B scripts/cloud_cost.py "$OUT" 258 288 | cmp - "$d/cost.csv"
python3 -B scripts/cloud_chemistry.py "$Z" 259 288 | cmp - "$d/central.csv"
for kind in integrated binding
do
  python3 -B scripts/cloud_chemistry.py "$Z" 259 288 --zone "$kind" | cmp - "$d/$kind.csv"
done
python3 -B scripts/cloud_acoustics.py "$Z" 259 288 | cmp - "$d/acoustics.csv"
python3 -B scripts/cloud_molecular_core.py "$Z" 259 288 --fixed-shell 49 | cmp - "$d/molecular.csv"
python3 -B scripts/cloud_central_h2.py "$Z" --profiles 259 288 | cmp - "$d/transport.csv"
python3 -B scripts/cloud_dissociation.py "$TABLES" "$part/dunham.csv" "$d/central.csv" \
  --solver "$d/solver.csv" | cmp - "$d/response.csv"
python3 -B test/test_cloud_dissociation.py
```
