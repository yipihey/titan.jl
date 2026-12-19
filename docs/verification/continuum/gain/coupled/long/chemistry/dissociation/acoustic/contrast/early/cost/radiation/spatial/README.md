# Spatial order of radiation transport through a spherical face

The [first-order change](../README.md) removes a large outward
loss at a local energy minimum. On a smooth gradient it reduces
the accuracy of the transported energy. Using the same reconstructed
energy for advection and pressure work recovers approximately
second-order accuracy for the isotropic test.

| Method | Inward error at 256 shells | Order | Outward error at 256 shells | Order |
|---|---:|---:|---:|---:|
| [Centred, 341bbab](centred.csv) | +8.77e−7 | 2.048 | +8.18e−7 | 1.946 |
| [Cell donor, 2596df8](donor.csv) | +6.57e−4 | 1.013 | −6.45e−4 | 0.987 |
| [Reconstructed, af78d1e](face.csv) | +3.43e−6 | 2.016 | +3.35e−6 | 1.983 |

Errors are signed differences in flux divided by u E₀. Orders use
log₂ of the absolute error ratio between 128 and 256 shells. The
centred scheme still has the smallest smooth-field error here. It
also fails the independent depleted-donor test. The reconstructed
variant is experimental.

## Manufactured profile

Set the shell energy densities to the exact volume averages of
E₀ [1 + (r/R)²] in the existing grey sphere with optical depth 1e−8.
The gas and boundary have the same temperature and the angular
closure is isotropic. Only the face at R/2 has a nonzero speed,
±10⁵ cm/s. Subtract the static radiation energy rows to eliminate
emission and absorption. With prescribed zero comoving flux, the
continuum transport is u(E + P) = 5 u E₀ / 3 at the face. All
36 configurations have zero measured departure of f from 1/3.
The two adjacent row changes cancel within the recorded rounding
bound. This isolates one spatial operator. It does not test the
dynamical response or convergence of an evolving radiation field.

## Reconstruction

In af78d1e the pressure donor uses the existing van Leer face value
of E. The angular factor and spherical correction still come from
the gas donor. The [streaming test](streaming/) finds a first-order error from this
combination and measures a correction for anisotropic radiation.
Energy advection follows the grid-relative velocity. Work follows
the absolute gas velocity. The two reuse a single face value when
their directions agree. The diffusion pressure is unchanged.

The usual harmonic slope can overshoot on a stretched mesh.
For radii 0, 1, 5 and 6, cell centres are 0.5, 3 and 5.5. With
positive averages 10, 1 and 0.01, extrapolating from the middle cell
to radius 5 gives a negative value. The radiation reconstruction
restricts a face value to the closed interval spanned by its two
neighbours. This bound applies to energy advection as well as thin
work. It is inactive on the smooth profiles in this table. Its
directional branches, reversed flow, constant data and linear data
are covered in the [focused test log](focused.txt). The change is
local to radiation. No gas variable or saved solution is clipped.

## Reproduce

Use the three Julia projects from the table with the same manifest
and Julia 1.12.6. Set one thread including BLAS. Run from the
analysis checkout using a new OUT directory.

```sh
set -e
mkdir "$OUT"
for name in centred donor face
do
  case "$name" in
    centred) project="$ADIABAT" ;;
    donor) project="$WORK" ;;
    face) project="$FACE" ;;
  esac
  julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$project" \
    scripts/radiation_work_refinement.jl "$OUT/$name.csv"
  cmp "$HERE/$name.csv" "$OUT/$name.csv"
done
(cd "$FACE" && julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. -e '
using Titan
module TestWork; include("test/test_radiation_work.jl"); end
module TestThin; include("test/test_thin_flux.jl"); end
module TestBath; include("test/test_background_transform.jl"); end')
```
