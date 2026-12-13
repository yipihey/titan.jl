# Central heating ends in a clock precision failure

The 2596df8 [donor cloud](../../) stopped after step 345 at
136911894852413.73 s. Adding the attempted 0.007567820583372783 s
leaves that Float64 time unchanged. The next representable time is
0.015625 s later. The [status](../status.toml) identifies the failure
and the [last checkpoint](../latest.toml). The run has no protostar.
No attempt was made to bypass the failed step.

The [last four accepted durations](cost.csv) sum to 0.051421 s but
the stored clock advanced 0.0625 s. They used 103.5 solver seconds.
A more precise clock would address this rounding. The unresolved
energy transport problem is already apparent [before this interval](../../reversal/).

| Quantity at step 345 | Value |
|---|---:|
| Central temperature (K) | 10,409 |
| Central density (g cm⁻³) | 1.370e−15 |
| Peak density in shell 41 (g cm⁻³) | 9.468e−15 |
| Temperature there (K) | 730 |
| Pressure acceleration at the first face (cm s⁻²) | +668.73 |
| Gravity there (cm s⁻²) | −7.99e−13 |
| Outward speed there (km s⁻¹) | 0.491 |
| Convective heating of shell 1 (erg/s) | 3.42e25 |
| H₂ line heating of shell 1 (erg/s) | 1.23e14 |

The [acoustic measurements](acoustics.csv) show a central sound
crossing time of 1,933 s. At the last endpoint the [first-face
convective power](enthalpy.csv) is inward. Dividing its flux density
by the turbulent speed gives −31,956 erg cm⁻³. Its magnitude is
5.29e7 times the adjacent mean ρ k T / m_H. The heating cannot be
explained by the line source at this time.

The [reconstructed radiation trial](face.csv) brackets the
[donor stop](donor.csv) between steps 252 and 253. Step 253 is
632,158 seconds later and has a central temperature of 2,401 K.
Its peak density is only 7.462e−15 g cm⁻³. The two runs have
different collapse histories, and the comparison cannot establish
whether the later trial avoids the heating problem.

## Reproduce from the archived runs

Follow the [parent instructions](../../) for DONOR and FACE, verify
both prefixes, then set HERE to this directory and choose a new OUT.
The Explorer verified all 346 profiles and 17,161,600 exported bytes.

```sh
set -e
mkdir "$OUT"
cmp "$DONOR/latest.toml" "$HERE/../latest.toml"
cmp "$DONOR/status.toml" "$HERE/../status.toml"
python3 -B scripts/cloud_cost.py "$HERE/.." 1 266 288 312 341 345 > "$OUT/cost.csv"
python3 -B scripts/cloud_acoustics.py "$DONOR" 313 345 > "$OUT/acoustics.csv"
python3 -B scripts/cloud_enthalpy.py "$DONOR" 313 345 1 > "$OUT/enthalpy.csv"
python3 -B scripts/cloud_density.py "$DONOR" --window 344 345 --shell 65 > "$OUT/donor.csv"
python3 -B scripts/cloud_density.py "$FACE" --window 252 253 --shell 65 > "$OUT/face.csv"
for file in cost acoustics enthalpy donor face
do
  cmp "$OUT/$file.csv" "$HERE/$file.csv"
done
node test/explorer_clock.cjs "$DONOR_URL" "$DONOR"
```
