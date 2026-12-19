# Sensitivity to concentrating the initial gas

The [coupled pressure fit](supported/) follows up these offline tests
with convection enabled and the measured signed velocity retained.

## Pressure sign

The [initialization audit](../) identifies inward pressure forces near
0.35 pc. In spherical symmetry the force from thermal pressure points
outward if pressure **decreases** with radius. A flat pressure profile
provides no support. The sign alone does not fix the size of the force
relative to gravity or the observed rate of infall.

Two offline experiments use Titan's gas equation of state with zero
initial turbulent velocity. Neither changes an accepted state or writes
a simulation checkpoint.

1. Integrate the density from panel A of Figure 2 with particle mass
   1.22 m_H, then sample temperature and H₂ at each new midpoint mass.
   This reduces the largest outward pressure rise from 50.00% to 0.380%
   on the log grid and from 29.41% to 0.402% on the smooth grid.
   Both profiles retain two small pressure reversals. The total mass
   falls by 9.15%, so this is a distinct reconstruction.
2. Conserve the original mass from panel B. Fit pressure that never
   increases outward to within roundoff. Re-evaluate temperature and H₂
   at the new midpoint masses and repeat the fit. The outer gas mass
   and halo are unchanged.

| Grid | Mass moved inward (M☉) | Central density change | Largest local density increase | Largest local density decrease |
|---|---:|---:|---:|---:|
| [Log](log.csv) | 1.221 | +0.508% | +30.27% in shell 83 | −13.04% in shell 84 |
| [Smooth](smooth.csv) | 0.681 | +0.442% | +22.74% in shell 82 | −5.09% in shell 83 |

Mass moved counts only positive changes in shell mass. Cumulative mass is
everywhere at least its original value to roundoff. The net mass changes
are −5.82e−14 and +7.92e−15 M☉. Maximum remaining relative pressure
increases are zero and 2.22e−16. Both fits leave only 18 of 99 interior
faces with an outward thermal force distinguishable from roundoff
(pressure drop above 16 Float64 spacings of the inner pressure).
The central density alone is a poor measure of this perturbation.

### Method and scope

For fixed Kᵢ = Pᵢ/ρᵢ and shell volume Vᵢ, use weighted decreasing
isotonic regression with weights Vᵢ/Kᵢ. Pool adjacent blocks wherever
the pressure rises. Their weighted mean conserves the combined shell
mass since the fitted mass is Σ VᵢPᵢ/Kᵢ. This minimizes the weighted
squared pressure change for these fixed coefficients. The
[driver](../../../../../../../../../../../../../../../../../scripts/abn02_pressure.jl) first evaluates the original pressure p, the
linear fit p_target, the EOS result p_fixed at fixed T and composition,
and p_remap after sampling T and H₂ at changed masses. The last step
by itself leaves pressure rises up to 0.107% and 0.060%.

The final refit starts each projection from the original masses with
the previous iterate's K. Convergence to within 32 machine epsilons
in fractional density takes six and seven iterations. This allows for
roundoff through the EOS and mass interpolation. The solver reports
failure after 53 iterations, one per Float64 significand bit. The
stopping rule affects only this diagnostic. The nonlinear iteration
has no claim to a global minimum. Columns fit_delta_msun, fit_rho,
p_fit and iters report these results. Densities and pressures are cgs.
The independent panel A test is p_panel_a.

A pressure sign constraint does not reconstruct unresolved velocity
dispersion. It changes cooling, self-gravity and the mass-radius
relation. The actual acceleration of the 3D gas cannot be inferred
from one sequence of averaged radial profiles. Keep the unmodified
cloud as the reference. A dynamical test needs a fresh initialization
including the velocity, radiation and chemistry at the new masses.

## Convection control with original gas

[Run 38](history/) is a fresh cloud at 86966bab90d269a71d0525f80e6b6b9406cdebd7
with stellar convection disabled for the entire control. It includes
the [verified H₂ acceleration](../../../combined/sweep/).
It reached exactly 43247019539.667015 s in 23 steps. [Run 36](../../)
reached that time in 69 steps using the evolved radiation stress in
the convection gradient. The two solvers differ in implementation.
Their [initial state](../initial-state.csv), initial forces and boundaries
agree. The configurations differ only in convection.enabled.
This is a finite resolution experiment with different adaptive step
histories. It does not isolate all components of convection.

| Shell | Initial T (K) | Run 36 T (K) | Run 38 T (K) |
|---|---:|---:|---:|
| 1 | 174.824 | 174.81177 | 174.81178 |
| 83 | 178.487 | 23.057 | 178.353 |
| 84 | 179.127 | 4187.073 | 178.967 |
| 85 | 178.115 | 177.971 | 177.899 |

The [equal-time comparison](target.csv) shows the maximum fractional
density difference is 1.12e−4. Run 38 retains an inward pressure
acceleration of −1.54e−8 cm/s² on face 83 without the temperature split.
The pressure inversion alone did not reproduce the runaway on this
interval. Neither experiment establishes the correct convection
closure, an activation threshold, or the cause of late central heating.

## Reproduction

With solver 86966ba, Julia 1.12.6, verified v1 tables, one Julia and
one BLAS thread, run from the solver checkout. RUN38 must be new.

```sh
bin/titan run z19 --nz 100 --rtol 0.005 --compatible-gravity-work \
  --h2-tables "$TABLES" --no-convection --every 1 --snap 1 --steps 128 \
  --until 43247019539.667015 --wall 3600 --out "$RUN38"
```

Use the analysis checkout, HERE set to this directory, SOLVER set to
the solver checkout and OUT a new path. The history hashes verify
the original artifacts only. New runs receive new provenance.

```sh
set -e
python3 -B scripts/cloud_prefix.py "$RUN38" 23 "$HERE/history"
python3 -B scripts/compare_cloud_states.py --no-convection "$RUN36/ck/ck_000000069.h5" \
  "$RUN38/ck/ck_000000023.h5" | cmp - "$HERE/target.csv"
julia --compiled-modules=existing --startup-file=no -t1 -O0 --project="$SOLVER" test/check_cloud_pressure.jl
julia --compiled-modules=existing --startup-file=no -t1 -O0 --project="$SOLVER" \
  scripts/abn02_pressure.jl "$RUN36" "$HERE/../../initial.csv" "$RUN37" "$HERE/../../smooth.csv" "$OUT"
for grid in log smooth; do cmp "$OUT/$grid.csv" "$HERE/$grid.csv"; done
```
