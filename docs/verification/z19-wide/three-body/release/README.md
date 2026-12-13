# Molecular binding and H₂ line losses through step 135

At 4,353,245 yr the [central gas](central.csv) has reached
683.35 K and 4.388e9 hydrogen nuclei/cm³. Hydrogen bound in H₂
has increased from 4.36% at step 114 to 7.17% at step 135. Net
neutral three-body reactions account for 99.89% of local and
96.50% of [volume-integrated](integrated.csv) net H₂ production.
The largest local Δt × |net molecular rate| / n(H₂) during these
21 steps is 0.05621 at step 135 in shell 56. That diagnostic uses
the final state and excludes transport.

## Energy scale

For 2H + M ⇌ H₂ + M with unchanged neutral collider M, the
difference between two atomic ground states and the molecular
ground state is D₀ = 4.478007 eV per molecule. This follows from
`2 E0_H − E0_H2` in `src/eos/FreeEnergyEOS.jl`. The non-LTE
internal energy in `src/eos/NonLTE.jl` already includes these
levels. Multiply the **net** neutral rate in molecules cm⁻³ s⁻¹
by D₀ in erg, with the sign of formation positive. No factor of
two enters because the exported rate counts molecules. No energy
is added to the solve. Other channels can involve photons,
ionization or HD. The comparison excludes those channels,
translation, excitation, compression and advection.

| Step | Binding at centre (erg g⁻¹ s⁻¹) | Net H₂ line loss at centre (erg g⁻¹ s⁻¹) | Central ratio | Cloud ratio |
|---:|---:|---:|---:|---:|
| 69 | 1.585e−6 | 1.445e−5 | 0.110 | 2.41e−6 |
| 72 | 2.571e−5 | 2.266e−5 | 1.135 | 1.76e−5 |
| 114 | 1.612 | 2.404 | 0.671 | 0.0766 |
| 135 | 4.028 | 5.213 | 0.773 | 0.1348 |

The [endpoint history](binding.csv) shows an early central ratio
above one at steps 72–79. At step 72, dividing the
[HD source](../../ir/balance.csv) by the [central density](../../ir/central.csv)
gives 0.001405 erg g⁻¹ s⁻¹ of HD cooling, over 50 times
the neutral binding power per gram.
The maximum ratio is 3.048 at step 75. This does not imply net
gas heating. The first 60 shells at that step have binding power
above positive line loss, out to 8.71e15 cm. The column
`inner_radius_cm` stops at the first failure of that condition.
A zero radius means no such connected central region.

The cloud ratio divides two signed volume integrals using the
checkpoint radii. At 135 they are 1.294e34 and 9.597e34 erg/s.
A nonpositive line loss leaves the corresponding ratio blank.
The denominator uses the solver's net line loss after continuum
return. Do not subtract absorbed power again. Across 135 endpoints
the relative difference between integrated loss and recorded
`h2_escape` is at most 2.54e−8. This checks export and integration
consistency. The two diagnostics share a transfer solution.
Integrating the molecular rates before multiplying by D₀ gives the
same binding power to 2.23e−16 relative.

## Time and cost

The [21 steps](cost.csv) took 1,337 wall seconds to advance 556 yr,
including 549 s on four steps with retries. There were 27,648
GMRES iterations and 125 transfers. The [signed energy imbalance](lines.csv)
over the interval was −6.78e−6 times the escaped H₂ energy. This
ledger uses the integrator's stages. The table above uses instantaneous
endpoints. Neither test proves timestep convergence.

From the analysis checkout use the same RUN and step 114 pin as
the [parent record](../../README.md).

```sh
b=docs/verification/z19-wide/three-body/release
d="$check/through-135"
python3 -B scripts/cloud_prefix.py "$RUN" 135 "$d" --extend
cat "$check/next/prefix.sha256" "$b/prefix.sha256" | cmp - "$d/prefix.sha256"
python3 -B scripts/cloud_chemistry.py "$RUN" 1 135 --zone binding | cmp - "$b/binding.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 115 135 | cmp - "$b/central.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 115 135 --zone integrated | cmp - "$b/integrated.csv"
python3 -B scripts/cloud_cost.py "$d" 0 23 24 90 104 114 135 | cmp - "$b/cost.csv"
python3 -B scripts/cloud_line_budget.py "$d" > "$d/lines.csv"
for file in solver lines
do
  awk -F, 'NR==1 || $1+0>=115' "$d/$file.csv" | cmp - "$b/$file.csv"
done
python3 -B test/test_cloud_chemistry.py
```
