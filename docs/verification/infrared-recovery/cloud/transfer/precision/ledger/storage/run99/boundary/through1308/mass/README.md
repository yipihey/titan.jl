# A hundredth of a solar mass inside the candidate surface

The [radiation boundary replay](edge/README.md) separates net escape
from motion through the CMB at the mass crossing.
The [molecular-ion check](ions/README.md) finds that H₂⁺ cannot be
treated as a trace species here. The inferred core force is sensitive
to the treatment of ion populations.

The [surface budget](surface.csv) covers steps 1308–1330 of Run 99.
Its first checkpoint is identical to the [previous endpoint](../README.md).
The radius selected by the diagnostic stays fixed at 2.42496 solar radii
during this interval. The enclosed mass increases by 0.000502266 solar
masses in 128935.05 s, a mean of 0.12051 solar masses per year. No
part of this change comes from switching faces.

| Step | Enclosed solar masses | Central temperature (K) |
|---|---:|---:|
| 1327 | 0.009980830 | 69,891 |
| 1328 | 0.010009378 | 69,958 |

The interval bracketing 0.01 solar masses lasts 7429.48 s. This is a
mass marker during early accretion. The nuclear luminosity reported by
the solver remains zero. The central fraction of hydrogen nuclei in H₂
is still 0.02959 and needs independent verification in this hot, dense gas.

## Pressure and gravity

The [support calculation](support.csv) independently checks the stored
mass, selected faces and gravitational acceleration. The detected core
at step 1328 comprises 18 shells and extends to 1.87281 solar radii.
Pressure plus radiative acceleration divided by the magnitude of gravity
is 1.000004 at the outer face of the innermost shell. The largest
departure within the core occurs at its edge, where the ratio is 1.272.

For the core as a whole, weight each acceleration by radius and the
adjacent shell half masses inside the core. In units of the magnitude
of the gravity moment, pressure contributes +1.01558, radiation
+3.30 × 10⁻⁷, viscosity −0.01468 and advection −0.000747.
The net is +0.000147. The cancellation is much closer in the integrated
moment than for individual faces. The selection is not proof of a
hydrostatic structure or a converged shock position.

## Reproduction

In the verification checkout with Python 3.12 and HDF5 tools,
verify the [archive](states.tar.xz) and reconstruct both tables.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
g=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/through1308/mass
w=$(mktemp -d)
(cd "$g" && shasum -a 256 -c inputs.sha256)
tar -xJf "$g/states.tar.xz" -C "$w"
tar -xJf "$g/../extension.tar.xz" -C "$w" live/ck/ck_000001308.h5
cmp "$w/live/ck/ck_000001308.h5" "$w/mass/ck/ck_000001308.h5"
python3 -B test/check_surface_history.py --slice "$w/mass" "$w/out" 1308 1330
for f in "$w/out/"*.csv; do cmp "$f" "$g/${f##*/}"; done
```
