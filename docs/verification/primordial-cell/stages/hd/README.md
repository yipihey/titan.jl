# Does the HD exchange imbalance change the pressure?

In 72 isolated cells from [Run 69](../../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/turn/mass/transport/coupled/README.md),
making two exchange cycles agree with the existing association rates
reduces the final HD abundance by 26.8–69.1% relative to the native
rates. The largest relative pressure change is just 1.55 × 10⁻⁶.
This sensitivity matters for predicting HD. It gives little reason
to attribute the central pressure change to these cycles alone.

## What changed

The native H₂ and HD associations require the equilibrium quotient
Q = n(HD) n(H) / [n(D) n(H₂)] to equal
B = exp[(D₀(HD) − D₀(H₂)) / kT]. Neutral exchange gives k54/k55,
while exchange via D⁺ gives k50 k52 / (k51 k53). At 51,864 K in
the first central sample these three values are 1.008, 5.948 and
1.494. The discrepancy is in the model coefficients before solving.

Each rate choice runs in a separate verification process. Both
alternatives hold the D–H charge exchange pair k50 and k51 fixed.

* **keep_forward** preserves k52 and k54, then infers k53 and k55
  from the common quotient B.
* **keep_reverse** preserves k53 and k55, then infers k52 and k54.

This is a sensitivity test. It does not determine the correct
thermodynamic quotient or identify which fit is reliable. The
association model itself needs checks of the molecular partition
functions and mass factors. Some cells exceed the fitted temperature
range. Other reaction pathways and radiation can drive currents even
with these ratios imposed. Neither change enters the coupled solver.

## Local experiment

Take shells 1, 2 and 13–16 at each accepted state 292–303. Start each
cell separately with the recorded material and zero H⁻ and H₂⁺ because
the original trajectory lacks their inventories. Carry both ions and
all other solved abundances thereafter within that cell. Hold density,
gas specific energy, incident field and overlying columns fixed.
Recompute temperature, pressure and local columns. Integrate for the
duration of the preceding accepted interval using one, two or four
backward Euler steps. These independent relaxations neither replay
that interval nor advance the cloud.

The [differences](results/differences.csv) compare the four-part
[states](results/states.csv) with native rates at the same resolution
and with two parts at unchanged rates. Temperature differences are
in K. Other state differences are relative to the reference. H₂
counts hydrogen nuclei and HD counts deuterium nuclei.

| Maximum absolute change | Keep forward | Keep reverse | Two to four parts, all choices |
|---|---:|---:|---:|
| Temperature (K) | 0.00956 | 0.00956 | 3.64 × 10⁻¹¹ |
| Pressure (relative) | 1.54 × 10⁻⁶ | 1.54 × 10⁻⁶ | 4.17 × 10⁻¹⁵ |
| H₂ (relative) | 6.33 × 10⁻⁵ | 6.33 × 10⁻⁵ | 2.51 × 10⁻¹⁴ |
| HD (relative) | 0.691 | 0.691 | 2.56 × 10⁻¹⁴ |

These long endpoints agree closely under subdivision. The comparison
cannot establish accuracy during the initial fast relaxation. The
[force calculation](results/forces.csv) replaces only gas pressures
on either side of face 1. At 292 the recorded acceleration of +0.588
cm s⁻² becomes −2.803 cm s⁻² with native finite inventories. Changing
the exchange coefficients moves this result by just 2.51 × 10⁻⁶
cm s⁻² or less. No motion is evolved.

At 292 in shell 14 the signed HD production from the two exchange
pairs divided by their gross sum changes from +0.156 to values below
3 × 10⁻¹² in magnitude. In the centre it changes from +0.088 to
−0.000087 and −0.000138. Near cancellation, use the gross rate as
the rounding scale. Tiny signed differences may have unresolved signs.

## Reproduce

Use the verification checkout and fresh output paths. For a rebuild
use Julia 1.12.6 and the molecular inventory checkout IV at
`c3cd690cc20d1f436b048ca1fe7364f715868493` with its project environment.

```bash
bash test/verify_hd_hot_cell.sh "$OUT/recorded"
bash test/verify_hd_hot_cell.sh "$OUT/rebuilt" "$IV"
```

The test checks the source checkpoints, physical clocks and initial
states, the coefficient identities and all 1,512 substeps. It compares
the two signed exchange rates with 60-digit products and verifies
charge, element inventories and energy. The 64 and 128 machine-epsilon
scales follow the [local inventory checks](../energy/README.md).
They measure algebraic closure at fixed inputs. They do not bound the
physical error in the rates or the time integration.
