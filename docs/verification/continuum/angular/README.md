# Spherical angular integration and the infrared source

The central radiation pressure of an isotropic field is E/3. For an
externally illuminated cloud, Titan used to preserve this relation
only for the incident background, which it integrates separately.
Even an isotropic excess gave a pressure error near the origin. A
second problem affected the infrared source. HD cooling contributed
to the radiation energy equation but was absent from the angular
sweep used to set the flux and pressure factors.

The original static comparison below isolates these effects. The
[subsequent coupled control](coupled.md) tests the molecular source
and quadrature together. An independent [source turn-on test](turnon.md)
isolates an error in the timing of the radiation response.

## A grid error that persists under refinement

Take a unit sphere with constant source 2, incoming intensity 1,
no motion and extinction τ per unit radius. At position r and
outward direction cosine μ, the path from the upstream boundary is

    d = sqrt(1 − r² + r²μ²) + rμ
    I = 1 + (1 − exp(−τd)).

At zero depth the derivative with respect to τ equals d. Its odd
part rμ determines the flux derivative. Since J = 1 and H = 0 at
zero depth, d(H/J)/dτ = r/3. At the surface the outgoing intensity
has derivative 2μ, giving a derivative of 1/6 for the outgoing
hemisphere's mean direction cosine. At large depth all directions
at each shell centre approach intensity 2. Thus K/J approaches 1/3
independently of the angular mesh. The test takes the smallest
centre-to-surface depth to be at least 50 so residual attenuation
is below Float64 relative precision.

The ray from the origin and a tangent ray give just μ = 1 and 0
at the first shell centre. The old trapezoid integration assigned
K/J = 1/2 to a constant excess. After restoring the equal bath the
total K/J was 5/12. The first noncentral face samples the same three
angles on any of these meshes. Applying the trapezoid rule to μ
times the odd intensity also biases its dipole.

| Test | Original | Revised |
|---|---:|---:|
| Thick central K/J | 0.41666667 | 0.33333333 |
| First face flux derivative / exact | 1.325962 | 1.000000 |
| Surface derivative / exact, 1 shell | 2.303848 | 1.000000 |
| Surface derivative / exact, 256 shells | 1.000594 | 1.000000 |

See [original](original.csv) and [revised](revised.csv) data. The
maximum absolute error in the revised face derivatives is 4.45e−16
or less. The pressure ratio error is at most 2.78e−16. These are
limiting solutions. They do not imply such accuracy for arbitrary
angular distributions.

## Change to the solver

Use the same piecewise-linear reconstruction of intensity in μ for
all the angular moments. Integrate it analytically against 1 for J,
μ for H, and μ² for K. The pressure rule was already used at
reflecting boundaries. Apply the flux rule at interior faces and
both hemispheric boundaries. Only shell centres require K and
only interfaces require H. This changes no ray geometry, opacity,
source, or rule for selecting radiation equations.

Two earlier tests needed better references. At the finest grid the
squared flux error dropped to 5.95e−15 for the absorbing sphere,
below the 6.98e−10 change in the old reference on doubling the
quadrature bins. Integrate paired rays with two Gauss points per
interval, removing the bath analytically. The reflected wall
test now checks the reconstructed angular field by independent
Simpson integration and checks convergence against the continuous
returning intensity. The test tolerances remain unchanged.

## Separate angular pressure from the emission model

Use [Run 49](../../red/density/settling/rays/momentum.md) at step 27.
Hold the 200 shells, their level populations, the incident bath B,
and the energy density in the scattering source fixed. Require the
unmodified source calculation to reproduce every angular factor
f, h and g_out from the solver residual in its own project exactly.
Here f = K/J, h = H/J, and g_out is the outward hemisphere flux
divided by its zeroth moment. Use the following probes at fixed gas
conditions in both versions.

* **original** uses the existing group 1 Rosseland extinction for
  attenuation and the Planck absorption plus scattering in the
  source denominator. It omits group line terms.
* **hd** adds HD to the source numerator and the corresponding
  absorption to both extinctions. Its zero-field power per volume
  is Q₀. Its absorption per unit length is Q₀/(c a T⁴ b₁) with b₁
  the Planck fraction of group 1. This follows directly from
  hd_cooling. The test verifies that HD plus atomic lines reproduce
  the entire group 1 line term at the saved energy.
* **energy** also uses κ_E + σ_S for the continuum in both places
  and includes the existing net atomic line power in the numerator.
  This freezes the net atomic term at one state. It does not
  establish a positive emission and absorption decomposition for
  atoms in general.

None of the probes inserts the separate H₂ transfer power in group 1.
The static comparison used 61d97be4 with only the quadrature change.
From d344865d onward the solver uses the HD variant for this state.
The probe verifies the matching choice against the actual solver.
The energy variant remains diagnostic only. No saved state is patched.

For an independent check of the flux near the origin, integrate a
uniform net group source Q per volume within the first sphere.
Symmetry gives F(r) = Qr/3. Evaluate Q with the incident group energy
and no net scattering. Compare h at the first moving face with
Qr/(3cB) in the transparent limit. This is a leading-order estimate,
not an exact reference at finite depth. The radial optical depth of
this cloud is about 1.0e−7 in all three sweeps.

### Static energy and momentum together

At fixed angular factors take x = E/B − 1 and y = F/(cB). Neglect
time derivatives and velocity terms in the existing moment equations.
Keep the original face drag, absorption, HD response, frozen atomic
rates and boundary condition. For each shell k, the outward area
times y equals the inward area times y plus Vₖ(sₖ − αₖ xₖ). Here
s = Q/(cB) and α includes both continuum and HD net absorption.
For face drag D = M_face κ_face/A and sphericality factor q, solve

    q f_right (1 + x_right) − f_left (1 + x_left)/q + D y = 0.

Begin with y = 0 at the origin. The outer flux condition is linear
in the unknown central excess. March twice to solve for the intercept
and slope and once at the resulting central value. These transparent
columns are suitable for shooting. This algorithm is not intended for
high optical depths. The residual column measures the final surface
flux defect in units of cB.

In a uniform emitting sphere with τ = 1e−6 and the source given above,
the exact central excess is 1 − exp(−τ). Relative errors of the
[static test](../../../../test/test_steady_moments.jl) decrease through
12.11%, 7.24%, 4.17%, 2.35%, 1.30% and 0.715% for 8 to 256 shells in
successive doublings. This includes the surface and centre sampling
errors of the finite-volume equations.

## Result on the red cloud

Flux ratios use the leading-order central flux from the energy
equation. The central ray and static shell 2 columns are excess
energy densities divided by the incident energy density. The
[original angular integration](old-static.csv) and the
[revised integration](new-static.csv) use identical gas.

| Source | First face flux ratio, old | Revised | Central ray, both | Static shell 2, old | Revised |
|---|---:|---:|---:|---:|---:|
| original | 0.000762 | 0.000575 | 9.5164e−11 | 2.0988e−10 | 9.4886e−11 |
| hd | 1.35264 | 1.02012 | 2.3518e−7 | 5.2196e−7 | 2.3271e−7 |
| energy | 1.32664 | 1.00051 | 2.3154e−7 | 5.1394e−7 | 2.2911e−7 |

The centre intensity follows one ray and is independent of angular
integration. Column constant checks it with a piecewise constant
source along that ray instead of Bézier interpolation. In the energy
probe the first cell's f − 1/3 changes from 3.86e−8 to zero in
Float64. The old angular pressure bias alone more than doubles the
excess recovered by the static moment equations. The surface flux
in units of cB is 3.548e−13 for all six solves. It measures the
total emission and barely distinguishes the errors in central energy.

For scale, the [time-dependent angular replay](../../red/density/settling/rays/red-audit.csv)
gives a shell 2 excess of 2.31459e−7 at this clock. The static energy
probe is 1.01% lower with the revised integration. Its central ray
is 0.036% higher. The comparison involves different spatial sampling
and time treatments. It points to two independent defects and does
not validate a coupled evolution. In particular the slightly closer
shell 2 result for hd involves cancellation with the error in the
angular source. Check central intensity, flux and pressure together.
Do not select a closure on the basis of one shell's energy alone.

## Reproduction

Use the [Run 49 archive, TABLES, FIT and SOLVER](../../red/density/settling/rays/README.md#reproduction).
The revised project uses the same manifest and Julia 1.12.6. Run
from this checkout. The old and new Julia processes load their
respective solver modules. The same external comparison scripts
are used for both.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
b=docs/verification/continuum/angular
p=docs/verification/red/density/settling/rays
probe() {
  project=$1
  shift
  julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$project" "$@"
}
probe "$SOLVER" scripts/angular_limits.jl | cmp - "$b/original.csv"
probe . scripts/angular_limits.jl | cmp - "$b/revised.csv"
probe "$SOLVER" scripts/cloud_angular_source.jl "$TABLES" "$FIT" "$p/fit/prefix.sha256" 27 | cmp - "$b/old-static.csv"
probe . scripts/cloud_angular_source.jl "$TABLES" "$FIT" "$p/fit/prefix.sha256" 27 | cmp - "$b/new-static.csv"
probe . test/test_steady_moments.jl
probe . test/test_angular_limits.jl
probe . test/test_thin_flux.jl
probe . test/test_outer_reflection.jl
probe . test/test_vef_lte.jl
```
