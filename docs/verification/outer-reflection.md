# Radiation at a reflecting outer wall

Solver c68aa748dec35ee3fc2da1df508ebd4e8541c8f8 branches from the
unmodified Run 36 solver 5f07fbdb. The [closed slab failure](continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/stall/retry/README.md)
also occurred with the experimental Newton retry policy. The wall fix
is independent of that policy.

The radiation flux equation imposed zero flux at a mirror. The angular
sweep used to compute the radiation pressure still saw the outer bath.
At a reflecting surface the incident intensity must equal the emerging
intensity at each absolute direction cosine. A prescribed average
intensity is insufficient when the illumination depends on angle.

## One additional pass on reflected rays

Let t be one-way transmission along a ray, τ the corresponding optical
depth and b and c the source contributions arriving at the inner and
outer ends for zero incidence. The existing quadratic source layers
supply both b and c. With prescribed inner intensity I₀ the incident
intensity at the outer mirror is c + t I₀. With reflection or a tangent
turn at the inner end, solve

    I = c + t (b + t I)
    I = (c + t b) / [−expm1(−2τ)].

The denominator retains the thin limit when t rounds to one. A closed,
fully transparent ray has no unique static intensity. We choose zero
homogeneous illumination, so a completely empty field uses the previous
isotropic closure. This is an angular closure convention. The evolved
radiation energy stays in the moment equations. The grazing limit at a
surface of nonzero extinction is the surface source. At coincident
optical nodes only, the unresolved source slope is zero.

A reflected field has no external isotropic background to subtract.
For the spherical mirror integrate μ² times the linearly interpolated
intensity analytically in each angular interval to recover isotropic
pressure on coarse grids. Open rays retain the original quadrature.
Both residual paths use the same wall type and the nonlocal cache
includes it.

## Tests and reproducibility

Set SOLVER to the mirror revision with the Run 36 package manifest,
RUN to the original Run 36 archive and ANALYSIS to this checkout.
Use a fresh OUT directory. Run Julia 1.12.6 with a single thread.

```sh
set -e
cd "$SOLVER"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_GC_THREADS=1
mirror_julia() {
    julia --compiled-modules=existing -O0 -t1 --startup-file=no --project="$SOLVER" "$@"
}
mirror_julia "$ANALYSIS/scripts/cloud_mirror.jl"
mirror_julia "$ANALYSIS/scripts/cloud_mirror_cache.jl" "$RUN" 0 1 20 69 136
mirror_julia test/test_outer_reflection.jl
bin/titan test smoke
bin/titan run eulerian --out "$OUT" --nz 12 --steps 2
bin/titan status "$OUT"
```

* The original three-cell test passes all 14 assertions. Changing the
  external bath from 54.5 K to 10,000 K produces identical states.
  Both integrators preserve E and T. The largest interior flux is
  3.82e−6 erg cm⁻² s⁻¹, about 1.7e−18 of cE.
* The smoke suite passes including 92 mirror assertions. Analytic
  checks cover a repeating two-source path from τ = 1e−25 to 1000,
  illumination of one wall, tangent rays and isotropy. Short
  quadrature checks budget 32 or 64 machine epsilons for arithmetic
  roundoff. The differentiation test compares both geometries at
  two perturbation sizes, allowing for central difference truncation
  and subtraction error. The two-step Eulerian check reached 5e6 s
  with final relative energy imbalance 3.08e−13.
* The archived-cloud comparison passes 90 assertions at five states,
  each with six groups and 100 shells. All open K/J, H/J and outer
  hemisphere factors match the previous angular solver exactly.
  A boundary change on a checkpoint copy gives identical results
  through the cached and direct paths and recovers the original
  values when reversed. The largest mirrored wall |H/J| is 1.50e−16.
  No archived run was evolved with the wall changed.

These tests verify the closure and short advances. They do not
certify accuracy of the cloud convection model or global evolution.
