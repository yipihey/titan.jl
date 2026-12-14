# Shell 138 cools while the H₂ lines heat it

Run 58 fails the dilute-gas convection check. At 490,995.68 yr
the central temperature is 151.89 K. Shell 138 at 0.03286 pc has
fallen to **5.14 K**, while shell 139 is at 217.10 K. In the
original explorer use `?run=run58&view=convection&step=93&zone=138`.
This endpoint diagnostic follows [the integrated test at face 139](../README.md).
There is no claim of timestep convergence at step 93.
The [subsequent IR test](../../../../ir-response/README.md) reaches step 106.
Append `&field=parcel_to_cooler` to the explorer link to see negative
flux where convection carries heat toward hotter gas.

## What is driving the cold shell?

[Shell 138](response.csv) crosses the radiation temperature of
54.5 K between steps 79 and 80. The H₂ lines change from cooling
to heating over the same interval. By step 93 they heat the gas
at 1.78e−7 erg g⁻¹ s⁻¹. Net convective transport removes 1.99
erg g⁻¹ s⁻¹, 11.2 million times as much. The outer face transports
9.39e30 erg s⁻¹ toward the hotter gas. A radiation bath alone
imposes no temperature floor.

The [face response](drivers/transfer.csv) exposes two distinct
mechanisms at this saved state.

1. **Direction.** The outer density is higher by Δlnρ = 0.0930.
   The pressure jump is ΔlnP = 0.00235 including evolved radiation
   stress and 3.836 using material pressure alone. The equilibrium
   radiation term in the displaced parcel gives a mean Γ₁ of 1.262.
   The resulting Δlnρ − ΔlnP / Γ₁ is +0.0911 for the production
   background and −2.946 for the material comparison. These pressure
   jumps are inferred by inverting that expression. The group energy
   density corresponds to 54.500001 K and 54.500000 K in the two
   shells. Nearly uniform radiation dominates the pressure scale.
2. **Magnitude.** The [two parcel heat capacities](sides.csv)
   are 4.78e9 and 1.18e19 erg g⁻¹ K⁻¹. Their arithmetic mean is set
   almost entirely by the hotter outer shell. The production F/w
   equals 171,717 times the mean gas thermal scale. Freezing chemistry
   changes the flux from 7.268e−5 to 7.279e−5 erg cm⁻² s⁻¹.
   With frozen composition and no explicit equilibrium radiation in
   the parcel it falls to 1.773e−10 at the same background and speed.
   This sensitivity does not validate a replacement model.

Neither side is near the Γ₁ floor proposed in `54c5d2d`.
Its [offline application](limits.csv) changes no production drive
signs across all 198 faces over steps 69–93. The pressure gradient,
the thermodynamics of displaced gas and the response time of its
chemistry must be considered together. No damping, temperature floor,
flux cap or switch of physical model was applied to the run.
Using the [archived v1 frequency and geometry](legacy/README.md)
together still gives 1.93 erg g⁻¹ s⁻¹ of cooling at step 93.

## Reproduction

Use the [parent environment](../README.md), including the Julia
command array, and a fresh OUT. This record pins through 93.
The parent record through 83 is unchanged.

```bash
c="$e/cold"
python3 -B scripts/cloud_prefix.py "$FINE" 93 "$OUT/pin" --extend
cmp "$OUT/pin/prefix.sha256" "$c/prefix.sha256"
pin="$c/prefix.sha256"
"${j[@]}" -e 'include("scripts/cloud_drivers.jl");include("scripts/replay_tables.jl")
  lit,root,pin,out=ARGS
  replay_tables(lit,root)
  drivers(root,pin,out,93,138;first=69)' "$TABLES" "$FINE" "$pin" "$OUT/drivers"
"${j[@]}" scripts/cloud_parcel_limits.jl "$TABLES" "$FINE" "$pin" "$OUT/limits" 69 93 --evolved
python3 -B test/check_cloud_face_response.py "$FINE" "$pin" "$OUT/drivers" "$OUT/limits" 138 "$OUT/response.csv"
cmp "$OUT/response.csv" "$c/response.csv"
cmp "$OUT/limits/summary.csv" "$c/limits.csv"
awk -F, 'NR==1||($2==138&&$3=="true"&&$4=="false")' "$OUT/limits/limits.csv" | cmp - "$c/sides.csv"
for name in chemistry feedback transfer
do
  cmp "$OUT/drivers/$name.csv" "$c/drivers/$name.csv"
done
```
