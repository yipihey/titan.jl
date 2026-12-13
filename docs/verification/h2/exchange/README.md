# Does Run 39 count H₂ line cooling twice?

**No second H₂ rovibrational source appears in the six group equations
in this interval.** At fixed gas, velocity, composition and radiation
state, supplying the explicit H₂ field changes only the thermal residual.
Every radiation energy and flux row stays identical. This checks the
implemented split. It does not establish spectral accuracy at high opacity.

The [CIA follow-up](cia/README.md) checks the same split on the red
start and the z = 19 start with collision-induced continuum absorption.

## What was evolved

The [initial pressure fit][fit] changed the mass distribution within
0.936148 pc at initialization. It retained the measured temperature,
H₂ and signed velocity as functions of enclosed gas mass, the exterior,
and the static Figure 2A dark matter halo. The pressure gradient
supports 75.88% of gravity by construction where the pressure differences
are representable. The largest shell density change is 24%. The first
ten pressure differences round to zero. The calculation has a regular
centre, 100 shells and active convection. There is no ongoing smoothing.
This is a sensitivity run with no measurement of the missing 3D stresses.

The [checkpoint index](reference/prefix.sha256) covers steps 0–221 of
`z19-spectral-support`, solver `26e42dd950227ea71ab4be0c5ca77845ae255df8`.
At 4.345472 Myr the [central shell](centre.csv) is at 818.75 K and
3.307e−14 g cm⁻³ with 1.976e10 H nuclei cm⁻³. Its net H₂ cooling
is 29.52 erg g⁻¹ s⁻¹. No protostar has been established. The 221
[accepted advances](reference/solver.csv) report 9043 solver seconds
under concurrent load. This is an evolving experiment. Its original
atomic rates and convection closure remain in use.

## Energy paths and falsification test

1. [ZoneResponse](../../../../src/hydro/ZoneResponse.jl) places analytic
   H₂ cooling in the IR group only when explicit transfer is absent.
   [ResidualAssembly](../../../../src/hydro/ResidualAssembly.jl) suppresses
   it both during preparation and with a line field. HD and atomic
   exchange remain. Scattering and Lyman–Werner chemistry have different
   roles. **This solver had zero H₂ collision-induced continuum absorption.**
   See the [separate recovery and fixed-state tests](../cia/README.md).
2. [Coupling](../../../../src/solver/H2Coupling.jl) uses the Planck mean
   extinction of each line's group and its group emissivity with a Planck
   shape. The incident field here is a 54.5 K CMB. The
   [ray sweep](../../../../src/kinetics/H2Formal.jl) transports excess
   over a continuum-only solution. The [material response](../../../../src/kinetics/H2Material.jl)
   subtracts continuum absorption of that excess from net line emission.
   This returns energy to the gas locally. A positive loss cools the gas.
   The excess escaping at the outer boundary enters the
   [ledger](../../../../src/hydro/EnergyLedger.jl) once alongside the
   group fluxes. Do not add the line loss again to the IR luminosity.
3. The [offline check](../../../../scripts/h2_exchange.jl) repeats the
   preparation and coupled residuals on each saved endpoint. It checks
   identical opacities, continuum emissivities and all nonthermal rows.
   A third evaluation selects the analytic formula privately and confirms
   that only IR and thermal rows can change. This positive control gives
   a measurable IR signal at every sampled state. It is a different
   radiation calculation and cannot be added to the explicit result.
   No control state is advanced or saved as a checkpoint.

The [222 evaluations](exchange.csv) reproduce every saved population
and escaping power exactly. Of 231 transitions, 181 lie below the
0.7551 eV edge. The other 50 contribute at most 0.05549% of net line
production here. These bins describe the frequencies of the lines.
They do not measure energy injected into the corresponding groups.
At step 221, net emission is 2.182777493910e35 erg/s. The continuum
returns 4.853107e25 erg/s to the gas. The escaping line power is
2.182777493425e35 erg/s. Summing the absolute return over shells
gives at most 2.224e−10 of the net emission in this interval.

For each endpoint divide the sum of absolute shell errors by the sum
of absolute net line powers before continuum return.

| Compared quantities | Largest relative difference |
|---|---:|
| Thermal row change vs gas loss | 2.672e−14 |
| Material loss vs emission minus return | 3.387e−16 |
| Gas loss vs difference of neighbouring line luminosities | 1.670e−13 |

An initial attempt to compare the complete residual bit for bit failed
at step zero. The assembly adds gravity work and any thermalized group
transport after the line loss. Subtracting final thermal rows need not
recover the increment exactly. The first comparison above measures
this error without imposing a cutoff. All other rows must agree exactly.

## Time-integrated check and turbulence

The [independent reduction](../../../../scripts/cloud_exchange.py)
reproduces the held and escaping step energies from all 442
[stage records](reference/h2_stages.csv) using weights 1/√2 and
1 − 1/√2. The largest shellwise L1 coupling defect is 8.57e−7 and the
largest thermal defect is 7.32e−7 against the existing 1e−6 stage target.
The [ledger](reference/conservation.csv) gives 3.0194e47 erg escaped,
1.7542e40 erg summed absolute differences between held and escaping
energies, and 5.6062e43 erg summed absolute whole-system imbalance.
The last quantity includes other physics and numerical errors.

Across 21,879 interior face samples at 221 accepted endpoints, the
[monitor](monitor.csv) finds the following extrema. Positive speeds
define moving parcels. The deficit is a linear inference from the
closure. The warm pressure share tests how much of either shell's gas
pressure an LTE radiation pressure increase would consume.

| Quantity | Extremum | Step |
|---|---:|---:|
| Turbulent speed | 103.11 cm/s | 89 |
| Turbulent pressure / gas pressure | 4.49e−7 | 88 |
| Absolute density deficit on a moving face | 0.02749 at face 66 | 84 |
| Warm pressure share | 0.02718 | 84 |
| Largest absolute convective face power / H₂ escape | 0.01694 | 82 |

An internal luminosity redistributes heat. It cannot be treated as a
net energy loss. The monitor includes 75 negative speed samples with a
minimum of −5.58e−12 cm/s. They violate the nonnegative speed condition.
Their summed absolute face power at any endpoint is at most 5.95e−29
of escaping line power. They remain in the data. These tests cannot
validate the [parcel response](../../parcel-history/README.md) in dilute
gas or exclude shared heating near the origin.

The ray calculation reconstructs a local continuum spectrum from
group coefficients. It does not use the evolving angular intensity
at each line frequency. It has no stellar line source here. The endpoint
test checks energy exchange, not the force from an anisotropic line
field. Repeat after continuum trapping and stellar illumination become
important. The measured endpoint precision cannot substitute for angular,
frequency, radial and timestep convergence.

## Reproduce

Use the analysis checkout for the scripts. Set SOLVER to the clean
solver revision above, RUN to the original run and TABLES to the
directory with the [verified line files](../tables.toml). The manifest
pins checkpoints held separately. Python requires h5dump. Use the run
Manifest.toml with one Julia thread and single-threaded numerical libraries.

```sh
set -eu
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
here=docs/verification/h2/exchange
ref=$here/reference
out=$(mktemp -d)
python3 -B scripts/cloud_prefix.py "$RUN" 221 "$ref"
julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$SOLVER" \
  scripts/h2_exchange.jl "$TABLES" "$RUN" "$ref/prefix.sha256" 221 "$out/check"
julia --startup-file=no --compiled-modules=existing -t1 -O0 --project="$SOLVER" \
  scripts/cloud_contrast.jl "$RUN" "$ref/prefix.sha256" "$out/faces" 1 221 --pressure
python3 -B scripts/parcel_profiles.py "$out/faces/contrast.csv" "$RUN" 1 221 \
  "$out/run39-parcel-pressure" "$ref/prefix.sha256"
python3 -B scripts/cloud_exchange.py "$RUN" "$ref" "$out/faces/contrast.csv" > "$out/monitor.csv"
cmp "$here/monitor.csv" "$out/monitor.csv"
cmp "$here/centre.csv" "$out/faces/energy.csv"
cmp "$here/exchange.csv" "$out/check/exchange.csv"
```

The browser replay of the accepted interval is Run 44. Run 39 remains
the live trajectory. Run 43 is a separate heated polytrope benchmark.

[fit]: ../../continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/initial/pressure/supported/README.md
