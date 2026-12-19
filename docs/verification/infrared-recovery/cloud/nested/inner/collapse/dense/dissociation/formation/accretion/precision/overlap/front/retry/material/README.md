# Material advection during ABN02 collapse

We tested the [Run 104 failure mechanism](../README.md) on all
233,300 interior faces from 2,333 saved states through step 2332
of the 101-shell lineage. The [scan](cloud.csv) uses the instantaneous
Eulerian velocity, arithmetic radial centres and EOS energy rebuilt
from each checkpoint. It samples the endpoints, leaving intermediate
solver evaluations untested. All interior velocities were nonzero.

| Field | Original outside adjacent range | Original negative | Largest excursion |
|---|---:|---:|---:|
| Density | 154 | 0 | 1.06 × 10⁻¹⁴ |
| Specific internal energy | 7,112 | 204,853 | 0.196 |
| H₂ | 2,775 | 481 | 0.127 |
| HD | 3,104 | 548 | 0.127 |
| He⁺ | 1,582 | 256 | 0.125 |
| He²⁺ | 13,903 | 12,192 | 0.128 |
| Helium-3 nuclear abundance | 941 | 255 | 0.128 |

Excursion is distance outside the adjacent range divided by the larger
absolute endpoint. Counts include roundoff. The EOS has a signed energy
reference, so negative specific energy is allowed. The most negative
helium-3 face value is only −1.89 × 10⁻³⁰. A trace species can diagnose
a reconstruction error without being dynamically important.

Titan's existing spacing-aware harmonic interpolation keeps every
directly reconstructed scalar between the adjacent values in this
sample. This bound does not extend to combinations. For example, neutral
helium inferred from the two ions stays positive but leaves the adjacent
neutral range 3,349 times. Its largest excursion rises from 13.7% to 15.2%.
The peak absolute change in the nuclear baryon sum from donor to face
is 3.91 × 10⁻¹⁵ originally, 4.05 × 10⁻¹⁵ with independently graded
species and 5.55 × 10⁻¹⁷ with the optional joint isotope reconstruction.
The latter was evaluated offline only. No chemical or nuclear abundances
were reset.

## Local flux change

[Four stencils](stencils.csv) record the speed in cm s⁻¹, radius and
four cell centres in cm, then the four cell values from j−2 through
j+1 and both face values. The independent check uses rational arithmetic
on the binary inputs. It compares to the stored reconstructions within
16 local floating-point spacings to allow roundoff across the slope
differences, products, ratios and final addition. This affects only
the verification of rounded output.

At step 998, face 15, the largest specific energy excursion occurs
between +1.556 × 10¹⁰ and −1.699 × 10¹⁰ erg g⁻¹. Reconstruction gives
+1.888 × 10¹⁰ originally and +1.497 × 10¹⁰ with spacing weights. The
[signed advected internal energy](flux.csv) changes from −12.902
to −10.408 L☉. Updating density first accounts for −0.229 L☉ and
then updating energy contributes +2.723 L☉. At step 2332, face 33,
only the density reconstruction changes this term, by +174.696 L☉.

The calculation uses 4πr²uρ times specific internal energy with positive
outward mass flow and 3.828 × 10³³ erg s⁻¹ per L☉. A negative energy
reference can yield a positive signed flux during infall. These are
instantaneous changes at fixed state. They omit pressure work, kinetic,
gravitational and radiation terms. They cannot measure the change in
total luminosity or establish accuracy of an evolved solution.

## Reproduction

Use the [parent setup](../README.md) with the optimized control B,
same data and four managed directories, PYTHONPATH=test:scripts,
d set to this directory and w to an empty working directory.

```sh
(cd "$d" && shasum -a 256 -c SHA256SUMS)
xz -dc "$d/../raw/cloud.csv.xz" >"$w/cloud.csv"
set -- "$RUN100" 0 1454 "$RUN102" 1455 1772 "$RUN103" 1773 1862 "$RUN104" 1863 2332
julia --project="$B" --compiled-modules=existing --startup-file=no -t1 -O2 \
  test/material_faces.jl "$LIT" "$w/cloud.csv" "$@" | cmp - "$d/cloud.csv"
set -- "$RUN100" 70 24 "$RUN100" 998 15 "$RUN104" 1944 8 "$RUN104" 2332 33
julia --project="$B" --compiled-modules=existing --startup-file=no -t1 -O2 \
  test/material_stencils.jl "$LIT" "$w/cloud.csv" "$@" | cmp - "$d/stencils.csv"
python3 -B test/material_transport.py <"$d/stencils.csv" | cmp - "$d/flux.csv"
python3 -B -m unittest test_material_transport
```

The separate solver trial at 471c4992f6764ec7adf0d98cc9ce6da837f76fbd
uses the graded formula for material quantities and the corresponding
mass flux in the gravity diagnostic. Radiation advection retains its
own limiter. The archived fixed-state comparison uses B throughout.

The [coupled replay](replay/README.md) follows the change in shell
mass, temperature and H₂ under this revision. Its [steady spherical
test](replay/mass.md) checks the accuracy of mass transport separately.
