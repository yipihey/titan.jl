# Does the infrared gradient survive an independent angular solution?

At step 76 of [Run 49](README.md) the answer is **no** for stationary
transfer through the same instantaneous medium. The discrepancy is
large enough to question the subsequent central evolution. These
checks change neither the gas state nor the production equations.

## An independent check of the continuum

Use the same group 1 extinction, source function and external CMB
as the solver's angular closure. The source includes scattering of the
saved energy. Solve along straight rays through concentric piecewise
constant shells. Propagate from the outer sphere, with path endpoints
at ±√(r² − b²) for impact parameter b. Sample the inward and outward
beams at a shell's radial midpoint. Angular averages of 4πI/c and of
μ² times that quantity give the group energy density and radial stress,
both in erg/cm³. Integrate the isotropic bath analytically. Treat
the excess as constant within each angular bin, using the exact
integral of μ² over the bin.

This is a stationary diagnostic with fixed sources. It uses no evolved
flux, prescribed Eddington factor or interpolation of radiation between
checkpoints. Its opacity and emission inputs are shared with the solver.
It does not include velocity terms, a separate H₂ line field or
time-dependent transport. It tests the radiation field implied by
the continuum closure inputs. The [line exchange audit](../../../h2/exchange/cia/README.md)
separately checks how the solver partitions H₂ cooling.

The [124 analytic checks](../../../../../test/test_cloud_ir_sphere.jl)
cover radial, grazing and oblique paths through uniform spheres, including
the vacuum and high optical depth limits, an equilibrium bath and an
emitting inner sphere. For [all 76 accepted steps](ir.csv), the first
three shells agree within 2.23 × 10⁻¹⁶ in relative energy and pressure
between 16 and either 64 or 256 angular bins per hemisphere. This small
difference is specific to near-isotropy here. It does not bound radial
discretization or opacity errors.

## Run 49 from red

| Step | Evolved / stationary E in shell 2 | Stationary E / bath − 1 | Radial extinction depth to the centre |
|---:|---:|---:|---:|
| 38 | 1.011 | 2.71 × 10⁻¹⁰ | 1.00 × 10⁻⁷ |
| 55 | 1.073 | 1.37 × 10⁻⁹ | 9.61 × 10⁻⁸ |
| 69 | 2.444 | 2.04 × 10⁻⁸ | 9.85 × 10⁻⁸ |
| 72 | 4.083 | 5.14 × 10⁻⁸ | 1.07 × 10⁻⁷ |
| 75 | 9.769 | 2.07 × 10⁻⁷ | 1.28 × 10⁻⁷ |
| 76 | 13.876 | 3.58 × 10⁻⁷ | 1.39 × 10⁻⁷ |

At step 76 shell 2 has an evolved energy density of 9.262 × 10⁻⁷
compared with 6.675 × 10⁻⁸ erg/cm³ along the rays. The evolved group
stress decreases by 3.895 × 10⁻⁹ dyn/cm² from shell 2 to 3.
The two stationary pressures agree to stored precision at 256 angles.
The light crossing time of the 66.83 pc radius is 218 yr. The last
interval of 5,487 yr gives a logarithmic growth time of 15,633 yr for
the evolved energy in shell 2. These times motivate a stationary check
but do not establish the radiation history between saved outputs.

## A limiting case to investigate

In the fully thin limit the solver constrains flux through the angular
ratio H/J and a donor energy. A static transparent sphere illuminated
isotropically has H/J = 0. An interior perturbation to the evolved E
then produces no restoring flux on such faces if the source and angular
solution stay fixed. The constraint supplies no independent equation
driving the radiation pressure towards the stationary solution.

For uniform isotropic energy, the advective and work fluxes add to
4uE/3. In this limit the prescribed bath dipole and bin-edge correction
leave 4u(E − E_bath)/3. In a uniform compression without further
exchange, the excess would therefore grow as ρ^(4/3). Between steps
75 and 76, the measured excess in shell 2 increases by a factor of
1.468, compared with 1.460 from this scaling. Earlier the scaled excess
changes substantially. This agreement on one interval suggests a
mechanism, without isolating its cause. A transparent perturbation test
and a time-dependent transport comparison are needed before changing
the closure. Do not reset E to the stationary solution.

## Cross-check from z = 19

Run 46 has a different starting state and only 100 zones. Its
[earlier interval](z19-early.csv) gives shell 2 energy ratios of 10.23
and 25.91 at steps 230 and 255. The [later interval](z19-late.csv)
gives 71.36 at step 290 and 104.55 at step 295 (4.345 Myr). The radial
optical depth is 3.12 × 10⁻⁷ at the last sample. The discrepancy occurs
in both starts. This comparison cannot distinguish time and grid errors
from closure errors. The two runs are independent experiments.

## Reproduce the rays

Use the [replay environment](README.md) with CLOUD pointing to
[Run 46](../../../h2/exchange/cia/README.md). The dynamics are identical
in these solver revisions. Early checks use the previously verified
Run 46 prefix. The additional [six hashes](z295.sha256) and input
digests pin the later sample only.

```sh
set -eu
p=docs/verification/red/density/settling
early=docs/verification/h2/exchange/cia/z19/prefix.sha256
out=$(mktemp -d)
(cd "$CLOUD" && shasum -a 256 -c "$OLDPWD/$p/z295.sha256")
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" -e '
include("test/test_cloud_ir_sphere.jl")
ir_sphere(ARGS...,1,76)' "$TABLES" "$FIT" "$p/fit/prefix.sha256" "$out/red"
cmp "$out/red/ir.csv" "$p/ir.csv"
awk -F, 'NR==1||$3<=3' "$p/energy.csv" | cmp - "$out/red/energy.csv"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" -e '
include("scripts/cloud_ir_sphere.jl")
tables,root,early,late,out=ARGS
ir_sphere(tables,root,early,joinpath(out,"ir255"),230,255)
ir_sphere(tables,root,late,joinpath(out,"ir295"),290,295)' \
  "$TABLES" "$CLOUD" "$early" "$p/z295.sha256" "$out"
cmp "$out/ir255/ir.csv" "$p/z19-early.csv"
cmp "$out/ir295/ir.csv" "$p/z19-late.csv"
```

The [compact pulse test](pulse.md) isolates the error in the thin flux
constraint and checks the existing momentum equation on the same data.
