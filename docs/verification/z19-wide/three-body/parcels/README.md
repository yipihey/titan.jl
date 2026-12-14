# Why is Run 56 quiet at zero turbulent velocity?

The [centre](central.csv) first exceeds 10¹² hydrogen nuclei per
cm³ at a saved endpoint in this interval at step 164. Its temperature
is 1,260.8 K and 93.79% of H nuclei are bound in H₂. The first two
[shells](core.csv) differ by 1.97e−9 K. Zone 53 accounts for 13.34%
of the instantaneous positive H₂ cooling.

At each endpoint from 160 through 164 every stored turbulent speed
is zero. The recalculated advective and diffusive tendencies vanish.
The buoyancy drive is negative on all 99 interior faces, so the
nonnegative speed constraint admits zero there. This explains the
numerical state. Whether this is physically reasonable depends on
the parcel thermodynamics.

## Which terms change the result?

The [diagnostic](../../../../../scripts/cloud_parcel_limits.jl)
holds the gas, chemical abundances, column densities, halo and
evolved radiation fixed. The ambient pressure gradient uses the
actual gas and radial radiation pressures throughout. Change only
the derivatives used for the parcel. Compare the linear response
at zero turnover frequency with the same calculation at frozen
composition. For each, include or omit the explicit equilibrium
radiation terms. All changes are offline. The [summary](summary.csv)
gives the following counts at **each** of the five times.

| Parcel | Chemistry | Zones with Γ₁ ≤ 0 | Zones with cₚ ≤ 0 | Positive faces | Faces changing sign with 54c5d2d |
|---|---|---:|---:|---:|---:|
| Gas + equilibrium radiation | Zero frequency | 0 | 0 | 0 | 0 |
| Gas + equilibrium radiation | Frozen | 0 | 0 | 0 | 0 |
| Gas | Zero frequency | 2 | 33 | 7 | 2 |
| Gas | Frozen | 0 | 0 | 0 | 0 |

At the outer face of [zone 67](positive.csv) in step 164, the
gas is 697 K and the radiation energy density corresponds to
54.51 K. Equilibrium radiation pressure at the gas temperature
is 170 times the gas pressure. The optical depth across a mixing
length using the model's transport opacity is 2.54e−8. This is a
different quantity from the [H₂ line depths](../thick/README.md).
The equilibrium radiation contribution to the parcel response in
this regime still needs physical justification.

The buoyancy numerator is Δlnρ − ΔlnP / Γ₁, using the mean Γ₁
of the two neighboring zones. In the gas-only zero-frequency
case these indices are −0.14788 and +0.30340. Their small mean
amplifies the pressure contribution. The outer zone's effective
cₚ is −7.14e8 erg g⁻¹ K⁻¹. All seven positive faces touch a
zone with nonpositive cₚ. These derivatives come from a reactive
response around the saved state and do not establish an equilibrium
instability.

## Decision on 54c5d2d

Apply its smooth floor to each zone's Γ₁ before averaging, leaving
the other derivatives untouched. For the production response the
smallest Γ₁ is above 1.3333. The largest absolute change in the
dimensionless drive is below 1.7e−10. For the gas-only reacting
case the positive set moves from zones 67–73 to 66–72 and the drive
at 67 changes from +7.350 to +0.213 at step 164. The same 33
heat capacities remain nonpositive. Keep the floor out of the
solver. This comparison probes only buoyancy at fixed state. It
does not test a change to the sound speed or the step controller.

## Reproduce

Use the [Run 56 environment](../../README.md) and the
[161-step prefix](../thick/README.md#reproduce). Both the original
and gas-only response are reproduced separately with a full
line replay and a gas residual snapshot. The test checks the
production sign and acceleration on all faces and consistency
of the two copies of each interior shell's derivatives.

```sh
b=docs/verification/z19-wide/three-body/parcels
p="$check/through-164"
python3 -B scripts/cloud_prefix.py "$RUN" 164 "$p" --extend
cat "$check/through-161/prefix.sha256" "$b/prefix.sha256" | cmp - "$p/prefix.sha256"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/cloud_eddy_balance.jl "$RUN" "$p/prefix.sha256" "$check/eddy164-cia" 160 164 99 "$TABLES"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/cloud_parcels.jl "$TABLES" "$check/parcel164" "$RUN" 160 161 162 163 164
a="$check/limits164-map"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/cloud_parcel_limits.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$a" 160 164
python3 -B test/check_parcel_limits.py "$a" "$check/parcel164" "$check/eddy164-cia" | cmp - "$b/positive.csv"
cmp "$a/summary.csv" "$b/summary.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 162 164 | cmp - "$b/central.csv"
python3 -B scripts/red_reversal.py "$RUN" 164 --core --z19 --report-origin |
  awk -F, 'NR==1||$1>=160' | cmp - "$b/core.csv"
python3 -B scripts/cloud_prefix.py "$RUN" 164 "$p"
```
