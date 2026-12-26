# Upstream interface opacity audit at f5335992

The merge replaces a nine-argument streaming-front closure with a
15-argument law in the radiation residual. It acts in every radiation
group. The intended benefit is to prevent a translucent ionized region
from trapping radiation behind an unresolved absorption jump.
All 1,074 checks in upstream test_ifront_closure.jl passed. Two additional
[limit probes](limits.txt) narrow the claims that can be made.

## Downstream opacity can still have a negative derivative

Use pure absorption, half columns 1 and 0.1 g/cm², upstream opacity 0.25
cm²/g, h = 0.6, radiation energies 4 and 1 erg/cm³ and slab averaging.
At downstream opacity 7.65 the uncapped half-cell depths sum to 1.015.
The excess downstream depth is 0.74. Increasing that opacity from
7.55 to 7.75 reduces the effective opacity from 0.99874 to 0.99510.
ForwardDiff and a centered difference both give −0.01825141 at 7.65.

There are two blends. Let G denote the slab mean after capping, S the
series mean after capping and r the streaming weight including the
ramp in excess optical depth. The result is G exp(r log(S/G)).
Its logarithmic derivative contains r′ log(S/G). When the opaque
cell has little mass S can be smaller than G. Increasing r then
lowers the result even when both component derivatives are positive.
A monotone cap alone does not guarantee a monotone blend. This is a
partial derivative with the energy and Eddington factors held fixed.
It does not demonstrate multiple coupled solutions.

## Local detailed balance alone does not preserve the slab mean

Take pure absorption opacities 1 and 10 cm²/g, both half columns
100 g/cm² and h = 0.001. Set each emissivity equal to c κ E locally.
For energy ratios 1, 2 and 4 the effective opacities are 3.16228,
1.90057 and 1.00499. The slab mean stays at 3.16228. The new overload
takes emissivities and energy opacities but does not read them. Its
translucent branch uses the radiation energy ratio and upstream depth.
These inputs test algebraic source balance. They are insufficient to
establish a physical stellar LTE profile. A steep group-energy gradient
can activate the gate even when local absorption balances emission.

## Direct relevance to the cloud

Re-evaluate the upstream residual at 14 [archived states](inputs.csv)
with θ = 1, the saved duration and the state itself as history. Verify
every reconstructed opacity against the assembled workspace. Compare
the two overloads with identical upstream material coefficients. This
isolates the change in the face law. No gas state was advanced.
Across 10,560 interior group–face pairs, none had a negative partial
with respect to extinction on the more absorbing side. The
[exceptions to equality](faces.csv) were confined to two groups.

| Group | Changed pairs | Max relative opacity change | Max absolute Δa (cm/s²) |
|---|---:|---:|---:|
| 3, Lyman–Werner | 80 | 0.260% | 3.75e−26 |
| 4, H-ionizing up to the He I edge | 104 | 13.62% | 1.01e−17 |

The direct acceleration uses (new − old) F / c at fixed flux.
This comparison excludes the response of the flux, gas, angular
solution and time integration. The cold sample does not validate
the hot H II phase. Before using this law there, repeat the unequal
column derivative test through the ramp and verify photon absorption,
momentum deposition and front motion against resolved fronts. A new
physical interpolation would require a separate model decision.

In faces.csv, j includes the origin as face 1. a,b are total extinction
and sa,sb scattering in cm²/g. m,p are adjacent masses in g, A is area
in cm², h is the angular flux factor and E,D are group energies in
erg/cm³. old and new use the nine and 15 argument laws. base uses
interface_chi. deriv holds the other inputs fixed and dacc is in cm/s².

## Reproduce

Use an isolated checkout of f533599204217de11f740fe7cb06cca68ef2ff45
with the recorded Julia environment. Run from the audit checkout.
The scripts depend on that revision's internal methods.

```sh
julia --project="$upstream" -t1 "$upstream/test/test_ifront_closure.jl"
julia --project="$upstream" -t1 scripts/check_front_limits.jl
julia --project="$upstream" -t1 scripts/check_front_states.jl "$tables" "$out" \
  "$run106:1,166,310,438,560,752,940,1176" "$run107:310,438,773,865" "$run209:310,350"
```
