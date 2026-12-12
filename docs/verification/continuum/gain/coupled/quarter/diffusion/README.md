# Turbulent energy diffusion at fixed elapsed time

The default v1 driver in 6e912d8 used 0.01 for the fifth entry of
TDCPAR (α_t) in julia/popiii_run_body.jl. The default v2 configuration
uses 1. This experiment tests just that coefficient, which diffuses
turbulent energy. Pressure and species mixing coefficients stay fixed.
The inputs and boundaries match exactly, with the sole exception of
α_t. The only source change in src between f47f5a3 and d2b9ea5 is
a validation check on α_t. The two runs adapt their own timesteps.

| At 226,380 years | α_t = 1 | α_t = 0.01 |
|---|---:|---:|
| Steps | 59 | 63 |
| Central temperature (K) | 154.7695 | 156.5959 |
| Central density (g cm⁻³) | 3.33677e−21 | 3.39087e−21 |
| Escaped H₂ energy (erg) | 3.8489413e45 | 3.8489406e45 |
| Reduced imbalance / escaped H₂ energy | 1.7092e−7 | 1.5846e−7 |
| Solver seconds after step 1 | 669.0 | 784.9 |

The [largest local temperature difference](differences.csv) was
2.096 K, while the mass-weighted relative L1 difference was 2.94e−8.
The centre has very little mass. The relative change in integrated
H₂ loss was about 1.82e−7. The [energy reduction](intervals.csv)
uses [per-step increments](increments.csv). The smaller coefficient
does not resolve the [later heating question](../../../../freefall/heating/README.md)
on this short interval. One timing per setting does not establish a
speed difference. Keep the default unchanged pending later comparisons.

Reuse the [reference](../README.md) from f47f5a3. In d2b9ea5 with
the same runtime, line tables and new output directories run

```sh
bin/titan run z19 --nz 100 --rtol 0.005 --compatible-gravity-work \
  --h2-tables "$TABLES" --every 1 --snap 1 --steps 256 \
  --until 7144017782260.681 --alpha-t 0.01 --out "$TRIAL"
julia --project=. test/test_cloud_audit.jl
julia --project=. scripts/compare_clouds.jl --vary-diffusion \
  "$REPORT" "$REFERENCE" "$TRIAL"
```
