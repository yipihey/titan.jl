# Does the thin eddy loss measure gas cooling?

Both generations of Titan feed transport opacity into the radiative
loss term of time-dependent convection. This gives a demonstrably
wrong limit for pure coherent scattering. On the two saved clouds
the mismatch depends strongly on state. There is no support here
for a constant rescaling or for replacing the transport opacity
everywhere.

## Two limits

In archive/julia/TitanResidFast.jl the function mg_kappa_eddy takes a
harmonic mean of interface extinctions weighted by the temperature
derivative of the Planck function. The current src/hydro/ZoneResponse.jl
forms the harmonic mean within each zone and averages the two results
at a face. The conduction contribution leaves the result unchanged at
the precision of all sampled zones. Both versions of tdc_ay use the
same opacity κ in the numerator and in τ = κρℓ,

    U = ac T³ ℓ κ / [c_P a_b (1 + τ²/3)].

Here a is the radiation constant and a_b the velocity scale returned
by tdc_ay. The [v1 derivation](../../../../../../archive/docs/POPIII_CONVECTION.md)
in M7 identifies the thin heat loss coefficient as 4ac T³ κ. In a grey
LTE material with constant true absorption κ_a and coherent isotropic
scattering σ, the gas loss at fixed radiation energy E is

    Q = c κ_a (a T⁴ − E)
    ∂Q/∂T = 4ac T³ κ_a.

Scattering cancels in this energy exchange but enters the transport
extinction κ_a + σ. With pure scattering the derivative vanishes while
the eddy formula predicts a nonzero loss for finite σ. In optically
thick thermalized material the same eddy formula tends to the diffusion
limit with transport opacity in the denominator. The [grey tests](../../../../../../test/test_cloud_heat_exchange.jl)
check both limits and characterize the current discrepancy. These are
local consistency tests of Titan's equations.

## Probe at the saved temperatures

For each of three shells at selected checkpoints, perturb only that
shell in a scratch copy and reevaluate the coupled residual. Take
Q positive for gas cooling in erg g⁻¹ s⁻¹,

    Q = Σ_g [η_g − c κ_E,g E_g + Λ_g/ρ]
    K = (∂Q/∂ln T) / (4ac T⁴).

The last term includes atomic lines and HD. The continuum includes
collision-induced absorption. The explicit H₂ line solution stays
fixed and contributes no term to this partial derivative. Neither
the spatial response of the radiation nor that of the explicit
abundances is included. Internal atomic populations and effective
opacities are reevaluated. A negative derivative means heat loss
decreases as temperature rises. It does not specify the sign of Q.

Use logarithmic derivatives evaluated as centered fractional differences.
For a gas-pressure constraint, compute δ = P_lnT / P_lnρ from the same
two probes and subtract δ times the density column from the temperature
column. This holds gas pressure fixed to first order with an imposed
radiation field. The parcel thermodynamics inside the solver include
equilibrium radiation and a chemical response. These probes do not
assume those derivatives or supply a replacement parcel model.

| Run | Step | Shell | T (K) | Transport κ | K at fixed density | K at fixed gas pressure | K at fixed gas pressure / κ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Red 49 | 1 | 2 | 254 | 6.458e−8 | 7.579e−12 | 6.705e−13 | 0.0000104 |
| Red 49 | 76 | 2 | 489 | 9.725e−9 | 1.448e−10 | 1.431e−10 | 0.0147 |
| Red 49 | 88 | 2 | 718 | 1.239e−8 | 2.921e−10 | 2.882e−10 | 0.0233 |
| z = 19, 46 | 1 | 1 | 175 | 2.981e−5 | −8.098e−10 | −1.926e−9 | −0.0000646 |
| z = 19, 46 | 128 | 1 | 134 | 3.142e−9 | 1.386e−8 | 1.385e−8 | 4.41 |
| z = 19, 46 | 320 | 1 | 4809 | 4.278e−6 | 1.865e−8 | 1.809e−8 | 0.00423 |
| z = 19, 46 | 333 | 1 | 8067 | 2.733e−4 | 7.632e−4 | 7.247e−4 | 2.65 |
| z = 19, 46 | 333 | 2 | 2571 | 7.110e−6 | 2.455e−6 | 2.483e−6 | 0.349 |

The [red](fit/heat.csv) and [early-start](cloud/heat.csv) tables
give κ and K in cm²/g. Eddy and ross are zonal opacities. The maximum
outer-face τ is 6.35e−9 rounded up. IR columns give group 1 Rosseland
extinction and energy-weighted scattering and net absorption. These
weights differ, so subtracting the scattering column from the
Rosseland mean cannot isolate absorption. Emission, signed absorption
and lines sum to net. The suffix _p indicates fixed gas pressure.

Halve the fractional increment from 2⁻¹¹ to 2⁻¹² to test truncation
and subtraction sensitivity. Both are small compared with unity but
resolve the temperature differences in Float64. Change columns sum
absolute differences over groups and components. Dividing by the
absolute fine net gives maxima of 2.64e−5 and 2.73e−5 rounded up
for fixed density and pressure respectively. This checks differencing
only. In particular, the [late pathological states](cloud/retry.md)
and their large signed responses cannot calibrate a physical closure.
A zone derivative alone does not determine a face flux or demonstrate
the origin of the instability.

## Reproduction

Use the [same pinned projects, clouds and tables](README.md#reproduction).

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=docs/verification/red/density/settling/rays
out=$(mktemp -d)
probe() {
  project=$1
  shift
  julia --startup-file=no --compiled-modules=existing -t1 -O0 --project="$project" "$@"
}
probe "$CLOUD_SOLVER" test/test_cloud_heat_exchange.jl
probe "$SOLVER" scripts/cloud_heat_exchange.jl "$TABLES" "$FIT" \
  "$p/fit/prefix.sha256" "$out/fit" 1 16 32 48 64 76 88
probe "$CLOUD_SOLVER" scripts/cloud_heat_exchange.jl "$TABLES" "$CLOUD" \
  "$p/cloud/prefix.sha256" "$out/cloud" 1 128 255 295 320 333 334 350 358 365
for run in fit cloud; do
  cmp "$out/$run/exchange.csv" "$p/$run/heat.csv"
done
```
