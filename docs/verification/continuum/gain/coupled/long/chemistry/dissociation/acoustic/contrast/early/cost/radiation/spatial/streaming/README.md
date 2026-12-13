# Pressure work in a freely streaming radiation field

The isotropic spatial test cannot detect double counting of spherical
dilution. For radial rays, the sphericality factor q at a face is the
ratio of the two cell centre radii. Starting with the radiation energy
already reconstructed at the face, multiplying or dividing by q
introduces a first-order error. Its sign depends on the gas velocity.

The trial c1c4bec interpolates the Eddington factor f linearly between
the two centres to the face itself. It multiplies by the same bounded
donor energy as before. This keeps the pressure between zero and the
energy when the angular moments are realizable. The diffusion operator
still uses q to compare moments stored at different radii. Its paired
pressure work and transition weight are unchanged.

## Test of the thin pressure operator

Use units where the face radius and the energy density there are both
one. For a uniformly bright sphere of radius a = 1/2, the intensity is
constant for direction cosines from μ₀ = √(1−a²/r²) through 1 and zero
elsewhere. Integrating the zeroth and second angular moments gives

    E(r) = (1−μ₀(r)) / (1−μ₀(1))
    f(r) = (1+μ₀(r)+μ₀(r)²) / 3
    P(1) = f(1) E(1) = 0.8720084679…

For a point source use E = 1/r² and f = 1. The script integrates E
over the spherical shell volumes analytically and samples f at the
centre radii. It calls the solver's actual energy reconstruction and
thin work pressure routines on the four cells covering both stencils.
The cell width is 1/n. The table gives signed pressure errors divided
by E(1) at n = 512. Orders use the last two resolutions.

| Source | Gas velocity | [af78d1e](original.csv) | Order | [c1c4bec](angular.csv) | Order |
|---|---|---:|---:|---:|---:|
| Point | Inward | +1.952e−3 | 1.00 | −3.173e−6 | 2.00 |
| Point | Outward | −1.954e−3 | 1.00 | −3.185e−6 | 2.00 |
| Sphere | Inward | +1.833e−3 | 1.00 | −3.570e−6 | 2.00 |
| Sphere | Outward | −1.837e−3 | 1.00 | −3.584e−6 | 2.00 |

The [focused tests](focused.txt) also cover nonuniform spacing, derivatives
and conservation of assembled work for the isotropic case. Supplying
the exact angular moments isolates pressure reconstruction. Errors in
the radiation sweep, the evolving solution and the transition to
diffusion require separate checks. Neither source is a cloud simulation.

## Reproduce

Set HERE to this directory. Use clean solver projects FACE at af78d1e
and ANGULAR at c1c4bec, Julia 1.12.6 and the same installed manifest.
Run from the analysis checkout. Use a fresh OUT.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_GC_THREADS=1
mkdir "$OUT"
julia --compiled-modules=existing -O0 -t1 --startup-file=no --project="$FACE" \
  scripts/streaming_work.jl > "$OUT/original.csv"
julia --compiled-modules=existing -O0 -t1 --startup-file=no --project="$ANGULAR" \
  scripts/streaming_work.jl > "$OUT/angular.csv"
cmp "$HERE/original.csv" "$OUT/original.csv"
cmp "$HERE/angular.csv" "$OUT/angular.csv"
julia --compiled-modules=existing -O0 -t1 --startup-file=no --project="$ANGULAR" \
  "$ANGULAR/test/test_radiation_work.jl"
```
