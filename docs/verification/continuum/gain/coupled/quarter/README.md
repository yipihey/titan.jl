# Cold cloud at 226,380 years

Both fresh runs reached 7,144,017,782,260.681 s in 59 accepted steps
with the same grid, halo, incident radiation and relative tolerance
0.005. The [initial states](initial.csv) differ at floating point
precision in density and line populations. The new [reservoir](reservoir.csv)
supplied 5.04851e34 g instead of 6.07856e34 g. Integrated inflow and
measured change in enclosed gas mass agree to within 8e−13 in relative
terms in both runs.

| Quantity | a120310 | f47f5a3 |
|---|---:|---:|
| Centre temperature (K) | 154.76947747 | 154.76947755 |
| H₂ line energy escaped (erg) | 3.85092e45 | 3.84894e45 |
| Signed energy discrepancy (erg) | 4.92422e42 | 6.57866e38 |
| Discrepancy divided by escaping line energy | 1.279e−3 | 1.709e−7 |
| Compute seconds after first step | 670.2 | 669.0 |

The [independent reduction](intervals.csv) differences the endpoint
energies in extended precision and uses the recorded boundary and
source terms. The remaining discrepancy includes their rounding and
discretization. See [per-step values](increments.csv). The changes
include inflow sampling, work accounting, central initialization and
spectral continuum coupling. This comparison cannot isolate their
individual contributions. Agreement at the centre misses the 0.7345 K
largest local temperature change. The [relative L1 changes](differences.csv)
are 0.0916% in density by volume, 0.0288% in temperature by trial gas
mass and 0.1013% in H₂ gas loss by volume. These results cover only the
early, diffuse phase.

Use Julia 1.12.6 on arm64 macOS, one thread including BLAS, -O2 and
--compiled-modules=existing. Run the same command in each clean checkout,
setting OUT to z19-time-quarter and z19-spectral-quarter respectively
under D. The [hashes](inputs-and-states.sha256) cover controls, dependencies
and all 120 checkpoints. Use the comparison script at 55bf7bb.

```sh
bin/titan run z19 --nz 100 --rtol 0.005 --compatible-gravity-work \
  --h2-tables "$TABLES" --every 1 --snap 1 --steps 256 \
  --until 7144017782260.681 --out "$OUT"
julia --project=. scripts/compare_clouds.jl --vary-reservoir \
  --vary-initial=rho,h2_pops "$D/cloud-quarter-compare" \
  "$D/z19-time-quarter" "$D/z19-spectral-quarter"
```

The [diffusion study](diffusion/README.md) varies the turbulent energy diffusion coefficient on the same grid.
