# Chemical equilibrium at the saved specific energy

At step 292 the direction of the first face acceleration still changes
when H⁻ and H₂⁺ enter the inventory and temperature and ionization respond
together. These are local sensitivity calculations. They hold all other
forces and the density profile fixed. No checkpoint or rate law changes.

| H₂⁺ treatment | Central T (K) | H nuclei in H₂⁺ | Pressure / gravity | First acceleration (cm s⁻²) |
|---|---:|---:|---:|---:|
| Both molecular ions omitted | 51,864 | 0 | 1.01145 | +0.588 |
| Helmholtz EOS rotor | 52,075 | 1.52% | 0.99182 | −0.422 |
| Kinetic oscillator | 52,357 | 25.87% | 0.85063 | −7.692 |
| Lower partition sum | 53,533 | 12.65% | 0.98140 | −0.959 |
| Upper partition sum | 53,787 | 13.65% | 0.98451 | −0.798 |

Helium equilibrates in this table. Holding its ions fixed gives −0.683
and −0.497 cm s⁻² for the two [bound-level cases](../README.md).
The limits on the partition sum do not establish limits on the
acceleration. The hot core is sensitive to how molecular ions are
counted even in this equilibrium limit. An evolving kinetic solver
still has to conserve the inventories, use consistent nonideal terms,
account for reaction energy and reproduce the preceding collapse.

## Calculation and checks

[Targets](targets.csv) come from 100 shells at each clock from 279 to
292. [Solutions](equilibrium.csv) use the inner 13 shells, five spectra
and both treatments of helium. Number concentrations are particles per
hydrogen nucleus. The molecular hydrogen nuclei fractions are twice
`m` and twice `mp`. Keep deuterium species and neutrons fixed. Eliminate
neutral H, neutral He and electrons by elemental and charge balance.

Use Titan's Helmholtz free energy density f with thermal atomic levels.
For a changed H₂⁺ partition sum Z, add −kT n(H₂⁺) log(Z/Z₀) with
Z₀ = 2 max(T/42.7 K, 1). Differentiate (f − ρ u_saved)/(n_H,tot kT)
in composition and log temperature. At fixed density these derivatives
vanish at chemical equilibrium and the saved energy. A separate
log-density derivative gives P/(n_H,tot kT). Check pressure and energy
against the independent EOS path with an extra internal energy per H₂⁺
of kT d log(Z/Z₀)/d log T. [Face forces](forces.csv) use original
turbulent pressure and geometry.

All 1,820 solutions passed a positive chemical Hessian and positive
relaxed heat capacity check for local stability. Maximum pressure
and energy discrepancies on this thermal scale were 1.52 × 10⁻¹⁴
and 8.29 × 10⁻¹² or smaller. The 10⁻¹¹ gradient tolerance resolves
the tabulated effects. At both ends of the interval and radial sample,
repeat at 10⁻¹² with initial molecular ions multiplied by 1,000 and
temperature by 1.1. Check the heat capacity by energy perturbations.
These tests concern the local inversion only. The kinetic screening
and molecular ion assumptions of the advancing solver remain unverified.

## Reproduction

Use the [parent setup and external level tables](../README.md#reproduction)
and fresh output paths. Run from the verification checkout.

```bash
export PYTHONPATH=test:scripts
"${j[@]}" test/ion_targets.jl "${inputs[@]}" "$orig/leg" "$OUT/targets.csv" 200 279 292
python3 -B test/ion_levels.py "$data" "$OUT/levels.csv"
"${j[@]}" test/compare_ion_equilibrium.jl "$OUT/targets.csv" "$OUT/levels.csv" "$OUT/equilibrium.csv"
"${j[@]}" test/test_ion_equilibrium.jl "$OUT/targets.csv" "$OUT/levels.csv"
python3 -B test/check_ion_equilibrium.py "$orig" "$OUT/targets.csv" "$OUT/equilibrium.csv" "$data" "$OUT/forces.csv"
for name in targets equilibrium forces
do
    cmp "$OUT/$name.csv" "$orig/ions/equilibrium/$name.csv"
done
```
