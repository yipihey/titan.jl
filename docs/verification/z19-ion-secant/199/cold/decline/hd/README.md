# Why the cold shell levels off

The [frequency grid audit](grid/README.md) follows Run 65 to
its wall budget at step 129. The subkelvin gas increases the
cost of explicit H₂ transfer throughout the cloud.

Run 65 shell 138 cools from 3.665 K at 98 to 0.14258 K at 118.
The [timestep recovers](cost.csv) as the net rate approaches zero.
This interval is outside the validity of the molecular fits and
the [convective response](../../pressure/README.md) remains suspect.
Exclude it from scientific interpretation.

## Two large terms nearly cancel

The [endpoint rates](energy.csv) at 118 give −2.17655 from
convection and +2.12700 from HD, in erg g⁻¹ s⁻¹. Explicit H₂
adds only 1.74 × 10⁻⁷. After all terms the material rate is
−0.01417 in the same units. These are specific internal energy
rates at a fixed shell, with the energy of the changing shell
mass removed. They are not an integration of the temperature
equation. The [flux](faces.csv) still points toward the hotter
neighbour at 235.28 K. Its [parcel heat capacity](response.csv)
is 1.89 × 10¹⁹ erg g⁻¹ K⁻¹.

In solver `7dafa1ed`, `_molecular_ir` in `ZoneResponse.jl`
routes HD into group 1 while explicit H₂ uses a separate transfer.
Subtract all three atomic contributions from the [grouped
lines](groups.csv). Independently reconstruct the remaining
heating as

    q = (n_HD / ρ) Λ(T_fit, n_H) [ E₁ / (a T⁴ b₁(T)) − 1 ]

Here b₁ is the Planck energy fraction in the group. Both HD fits
in `PrimordialNet.jl` stop at T_fit = 10 K. The denominator
continues to use the gas temperature. In the [21 samples](hd.csv)
the emission per gram varies by less than 0.05% while the energy
ratio rises from 48,898 to 2.135 × 10¹⁰. The reconstructed HD
heating agrees to within 1.03 × 10⁻¹³ relative throughout.
The lower limit on emission turns the balance into a rapidly
growing heat source below the fit domain. This accounts for the
plateau after the [initial reversal](../../README.md).

## Independent check with a specified spectrum

Use a 54.5 K blackbody, as at the run boundary, and the 12
rotational transitions of the [pinned HD ladder](../../../../../z19-density/hd/README.md).
For each lower level there is one upward transition. The maximum
gross absorption per molecule over *any* population distribution
on the ladder is the largest of

    hν A_ul (g_u / g_l) / [ exp(hν / kT_bath) − 1 ]

This follows by weighting by nonnegative lower-level fractions
summing to at most one. Spontaneous and stimulated emission
can only reduce the net heating. Using the [CDMS intensity
convention](https://cdms.astro.uni-koeln.de/classic/predictions/description.html),
the largest value is 3.032 × 10⁻²² erg/s for 0 → 1.
This check needs no collision rates at subkelvin temperatures.

| Step | Gas K | Group HD heating (erg g⁻¹ s⁻¹) | Heating / bath limit |
|---:|---:|---:|---:|
| 98 | 3.6650 | 4.87 × 10⁻⁶ | 0.088 |
| 101 | 2.0179 | 5.30 × 10⁻⁵ | 0.954 |
| 102 | 1.6514 | 1.18 × 10⁻⁴ | 2.13 |
| 110 | 0.29095 | 0.12265 | 2,209 |
| 118 | 0.14258 | 2.1270 | 38,304 |

The local group energy stays within 10⁻⁷ relative of the
boundary blackbody energy in this group. Its frequency distribution
is unknown. The bound applies only to this prescribed spectrum
and ladder. A group integral alone cannot constrain the intensity
at each resonance. Neither a replacement HD rate nor a temperature
floor has been introduced. The first issue to resolve is the
convective transport driving this collapse in temperature.

## Reproduction

Use the [earlier pinned interval](../README.md#reproduction)
and the catalog from the [HD check](../../../../../z19-density/hd/README.md).
Set CAT to the path of c003501.cat. Use fresh output directories.

```bash
p=docs/verification/z19-ion-secant/199/cold/decline/hd
d="$OUT/fine118"
python3 -B scripts/cloud_prefix.py "$FINE" 118 "$d" --extend
cat "$OUT/fine98/prefix.sha256" "$p/extension.sha256" | cmp - "$d/prefix.sha256"
python3 -B scripts/cloud_cost.py "$d" 98 110 118 | cmp - "$p/cost.csv"
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S")
"${j[@]}" scripts/cloud_shell.jl "$TABLES" "$FINE" "$d/prefix.sha256" "$d/shell" 98 118 138
"${j[@]}" scripts/cloud_exchange.jl "$TABLES" "$FINE" "$d/prefix.sha256" "$d/groups" 98 118 138
python3 -B test/check_cloud_exchange.py "$FINE" "$d/groups" "$d/shell"
python3 -B test/check_cold_hd.py "$FINE" "$d/prefix.sha256" "$d/groups" "$CAT" 98 118 138 | cmp - "$p/hd.csv"
for name in groups energy; do cmp "$d/groups/$name.csv" "$p/$name.csv"; done
for name in faces response; do cmp "$d/shell/$name.csv" "$p/$name.csv"; done
```

Both endpoint commands require the original tables when the
configuration specifies collision-induced absorption. For older
runs without those tables the six-argument form still works.
