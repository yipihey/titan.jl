# H₂ transport at fixed gas state

Commit `0e6b886` uses projected annuli and the mean chord through each
half-shell to integrate its volume exactly. It accumulates luminosity through
each interface separately from the material energy integral. The test uses
the [original tables](../tables.toml), spin mixture from the archived local
solution, CMB illumination, zero continuum and no stellar source. See the
[parent check](../README.md) for the central face convention and inputs.
These are separate saved profiles. Evolution still uses analytic H₂ cooling.

## Reproduction

Use fresh output directories, the [Julia environment](../../abn02-manifest.toml)
and [source digests](inputs.toml).

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_THREADS=1
bin/titan test h2
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project=. scripts/h2_reference.jl ../popiii_lit runs/field cloud bounce --native
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project=. scripts/h2_reference.jl ../popiii_lit runs/refine dense --native --study
```

[Results](results.csv) join native.csv and cost.csv on fixture within each
output directory. For shell volume V, define the error as
V(Λ_net − Λ_cont) − (L_outer − L_inner). The signed sum and sum of absolute
errors divided by Σ V |Λ_net| give closure and closure_l1. L measures the
excess over the continuum-only solution. Raw collisional sums lose precision
near LTE. At bounce they differ from the radiative integral by 1.85%.

| 100 shells | Escaping power (erg/s) | Sum of absolute shell errors / Σ V abs(Λ_net) | Seconds |
|---|---:|---:|---:|
| Cloud | 2.07492e33 | 1.07e-14 | 2.79 |
| Dense | 7.71454e35 | 1.37e-13 | 3.98 |
| Bounce | 7.71628e35 | 1.44e-13 | 4.43 |

Times and allocated bytes cover one native solve with prepared collision
matrices. Peak RSS includes Julia, the archived comparison and previous
studies in that process. These timings exclude Newton coupling.

## Accuracy beyond energy closure

For the dense profile, two and four annuli per shell lower escaping power by
0.143% and 0.199%. Splitting each gas shell into two and four pieces with
one annulus per piece raises it by 0.050% and 0.054%. The latter also
changes the velocity sampling. Doubling frequency resolution changes the
base result by less than 5e-13 relative. Tightening the maximum absolute
population change from 1e-8 to 1e-12 leaves all printed digits unchanged.
The grid studies measure sensitivity on one gas profile. They cannot bound
the error of a time-dependent collapse.

The independent uniform-sphere integral in test/test_h2_transfer.jl gives
the following relative luminosity errors.

| Rays | Line alone | Line plus thermal continuum |
|---:|---:|---:|
| 16 | 7.30e-4 | 1.67e-3 |
| 64 | 6.84e-5 | 1.73e-4 |
| 256 | 5.78e-6 | 1.55e-5 |

Further checks must vary the collider mixture with populations and verify
the material derivative, continuum return and boundary budget during evolution.
