# Chemical relaxation and the meaning of shielding

## Range of the fit

The [2011 shielding study](https://arxiv.org/pdf/1106.3523#page=7)
reports agreement within a factor of two for its static comparison
at 500 < T < 5000 K and H₂ columns up to 10²⁰ cm⁻². The
[2019 study](https://arxiv.org/pdf/1810.10010#page=2) examines the
dependence on molecular populations with incident irradiation
and densities up to 10⁷ cm⁻³. Neither establishes a prescription
for a locally generated, nearly thermal field in this core.

At 260, [72 of 100 shells](summary.csv) exceed that column,
including the centre at 3.26 × 10³⁰ cm⁻². Only 12 shells meet
both the column and temperature criteria of that static comparison.
Even in those shells the illumination and density can differ.
The [temperature screen](../range264/coverage.csv) alone misses
this limitation. No threshold in this audit affects a step.

## Two competing pairs

Read each original checkpoint at 253–264, recompute the native
sources, reconstruct the forward and reverse rates separately,
and verify the signed net terms. The [shell data](pairs.csv.xz)
use cm, s, K and number densities in cm⁻³. Reaction rates count
H₂ molecules per cm³ per second. The last three endpoints also
exceed Titan's nominal temperature range in some shells.

Consider the difference between the saved rates and a test with
the LW shielding factor set to one in both directions. Let D be
the new net LW source minus the original one. The frozen estimate
is Δt D / n(H₂). It can exceed one because it ignores any chemical
response. To isolate what the neutral three-body and LW pairs can
undo, let z be a change in molecular density and consume 2z neutral
atoms. Hold the collider coefficient, molecular availability ratio,
equilibrium constant, gas temperature, radiation field and all other
rates fixed. With a = n(H), b = n(H₂), total forward formation F
and total loss L of these two unshielded pairs, the implicit
perturbation solves

    z / Δt = D + F [(1 − 2z/a)² − 1] − L z/b.

Use the root continuous from z = 0 at D = 0. The Julia test
evaluates it at 256 bits and checks −b < z < a/2. The independent
Python check substitutes the recorded changes into the balance
at Float64 precision, reconstructs the outward column and verifies
the forward photorate using the checkpoint band edges. For the
neutral three-body pair alone, the inverse relaxation time under
these assumptions is 4 F₃ / a + L₃ / b. This calculation estimates
the difference under forced local chemistry. It does not replace
the full transport or reaction equations.

At 261 the central density of H nuclei is 3.78 × 10²⁰ cm⁻³.
The unshielded forward LW loss is 6.94 × 10⁻⁹ of the neutral
collisional loss. The neutral pair relaxes in 8.63 × 10⁻¹¹ s
versus a 28,859 s step. The frozen change is +95.2 per molecule,
but the implicit change is +2.85 × 10⁻¹³ per molecule, or
+3.84 × 10⁻¹⁴ of hydrogen nuclei. The largest absolute fraction
change is 1.91 × 10⁻¹¹ in shell 43, with the opposite sign.
The reverse LW reaction is essential for the sign in the centre.

## Reproduction

Use the [joined series](../README.md#reproduction) as `a` and
the [original environment](../../README.md#reproduction).

```bash
"${j[@]}" test/check_lw_competition.jl "${inputs[@]}" "$a" "$OUT/pairs264" 200 253 264
python3 -B test/check_lw_competition.py 200 "$a" "$OUT/pairs264/pairs.csv" "$OUT/pairs264/summary.csv"
xz -dc "$p/early264/competition/pairs.csv.xz" | cmp - "$OUT/pairs264/pairs.csv"
cmp "$p/early264/competition/summary.csv" "$OUT/pairs264/summary.csv"
```
