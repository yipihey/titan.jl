# Does equilibrium radiation fit inside the ambient pressure?

The [coupled step 83 replays](replay/README.md) separate the
pressure gradient from the parcel response and check the time
available for chemical adjustment.

The solver evaluates parcel thermodynamic derivatives with
equilibrium radiation at the local gas temperature. In contrast,
the buoyancy calculation uses the **actual** radial stress of
the evolved radiation field in its ambient pressure. Test whether
a literal LTE parcel at the same temperature could be in pressure
balance with that background before displacement.

For each shell compute

```
P_ambient = P_gas + Σ f_g E_g
q = a T_gas⁴ / (3 P_ambient)
```

Use the solver's radial Eddington factors f_g. Turbulent stress
is excluded as in the implemented buoyancy term. If q ≥ 1, the
equilibrium radiation pressure alone leaves no positive gas
pressure at fixed ambient stress. Unity follows from positivity.
The criterion is diagnostic. It is neither a switch for convection
nor a criterion for the stability of a stratified gas. A value
below unity cannot establish LTE. This test concerns the background
assumed by a thermodynamic interpretation of the derivative. The
solver does not explicitly evolve a pressure-balanced parcel.

## Run 65 at the cold shell

At step 82 all 199 shells fail this pressure check. At 83 only
shell 138 passes, after cooling below the bath. The [adjacent
states](pair.csv) show why testing just the colder side is
insufficient.

| Step 83 | Shell 138 | Shell 139 |
|---|---:|---:|
| Gas T (K) | 51.610 | 176.579 |
| Maximum T for zero residual gas pressure (K) | 54.507 | 54.527 |
| Gas pressure (dyn cm⁻²) | 1.173 × 10⁻¹¹ | 4.350 × 10⁻¹¹ |
| Radial radiation stress (dyn cm⁻²) | 2.225 × 10⁻⁸ | 2.225 × 10⁻⁸ |
| q | 0.804 | 109.982 |
| Parcel cₚ (erg g⁻¹ K⁻¹) | 2.499 × 10¹⁵ | 3.412 × 10¹⁸ |

Shell 139 contributes 99.927% of the sum in the arithmetic face
average of cₚ. The face carries 4.203 × 10³⁰ erg/s from shell 138
to 139 at the endpoint. The [integrated direction](../README.md)
persists under time subdivision. This identifies a failure of a
literal LTE interpretation on the side dominating the coefficient.
The direction of buoyant driving also depends on the ambient
gradient. Changing the heat capacity alone would not resolve both
issues.

## Where does this affect transport?

The [fine-grid survey](fine-check.csv) and [Run 63 survey](base-check.csv)
count incompatible shells and record the face of maximum absolute
convective power. For each snapshot sum absolute powers over
interior faces and report the fraction touching at least one
incompatible shell. Each face contributes once. Separately report
the fraction directed toward hotter gas. These are measures of
where transport occurs. They do not measure net luminosity. Empty
fractions mean zero total absolute power.

At the four late Run 63 samples, 464, 468, 477 and 519, 44 of
100 shells fail the pressure condition. None of the nonzero
convective power touches those shells. On the [strongest faces](core.csv)
the larger q of the two adjacent shells is at most 2.42 × 10⁻⁵.
At step 477, 20.6% of the summed absolute power is still directed
toward hotter gas. This distinguishes the two diagnostics. The
evidence supports treating radiation in the dilute cloud as a
separate research issue. It does not justify disabling convection,
discarding all radiation contributions or applying a new threshold.

## Reproduction

Use the same solver, launcher and environment as the [step 83
replay](../README.md), the [519 prefix](../../../timesteps/late/README.md)
and fresh OUT. The verifier checks the selected checkpoint hashes,
reconstructs radial stress from the checkpoint group energies and
exported Float32 Eddington factors, and checks the face flux after
Float32 rounding. The stored pressure rows use Float64 throughout.

```bash
set -eo pipefail
p=docs/verification/z19-ion-secant/199/cold/pressure
d="$OUT/through519"
c="$OUT/fine83"
o="$OUT/pressure"
mkdir "$o"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S" -e '
include("scripts/cloud_contrast.jl")
include("scripts/replay_tables.jl")
lit,base,pin,fine,nested,out=ARGS
for (name,root,manifest,steps) in (("fine",fine,nested,[0,23,34,45,49,54,60,64,69,72,76,77,78,79,80,81,82,83]),
                                  ("base",base,pin,[0,23,34,83,190,266,464,468,477,519]))
    open(joinpath(out,name*".csv"),"w") do io
        pinned_snapshots(lit,root,manifest,steps) do s,cfg,bc,L
            parcel_background(s,cfg,bc,L,io)
        end
    end
end
' "$TABLES" "$Y" "$d/prefix.sha256" "$FINE" "$c/prefix.sha256" "$o"
python3 -B test/check_parcel_background.py "$FINE" "$c" "$o/fine.csv" | cmp - "$p/fine-check.csv"
python3 -B test/check_parcel_background.py "$Y" "$d" "$o/base.csv" | cmp - "$p/base-check.csv"
awk -F, 'NR==1||($1>=69&&$2>=137&&$2<=140)' "$o/fine.csv" | cmp - "$p/pair.csv"
awk -F, 'NR==1||($1>=464&&$2>=20&&$2<=23)' "$o/base.csv" | cmp - "$p/core.csv"
```
