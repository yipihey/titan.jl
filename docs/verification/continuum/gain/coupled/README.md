# Group-specific H₂ continuum in the cloud solver

Candidate f47f5a3 uses signed extinction from each line's own continuum
group and distributes the group's integrated emissivity with a Planck
shape. This is still a group approximation. Of 231 lines, 50 are outside
the infrared band. On the two [frozen gas states](bands.csv) the
group-specific rows match the [independent offline diagnostic](../bands.csv).
Relative differences in emergent line power from the grey approximation
were −1.27e−13 and −9.49e−14. Neither sample had negative net continuum
extinction in the selected bands. The dense regime remains untested.

The 12-zone backward Euler check has zero accepted steps. At 2e6 s the
third field iteration with [compatible gravity work](compatible.csv) had
held gas loss 2.672729318877901e33 erg/s and escaping line luminosity
2.6727293188778996e33 erg/s. The full energy discrepancy was −5.675e36
erg, compared with −1.931e40 erg for the [original work](original.csv).
Excellent line closure alone would have missed the work discrepancy.

Julia 1.12.6 with one thread and single-threaded BLAS passed smoke,
workflow, solver (12,309 checks), production (184), line transfer (1,593),
exact field reuse (30) and implicit retry (18) at this revision. The
two-step 12-zone Eulerian check also passed. These gates used -O0 and
--compiled-modules=existing. For the direct comparisons use frozen
managed directories ending at steps 55 and 86 respectively.

```sh
julia --project=. scripts/compare_h2_bands.jl "$TABLES" "$BANDS" "$OUTER55" "$CLOUD86"
julia --project=. scripts/h2_stage_check.jl "$TABLES" "$STAGE" 12 2e6
```

The separate time comparison uses -O2 and the same runtime and BLAS
thread limits. This revision combines changes to the initial radiation
field, boundary treatment, energy reporting and line transfer. Do not
assign any trajectory difference to the spectral approximation alone.

```sh
bin/titan run z19 --nz 100 --rtol 0.005 --compatible-gravity-work \
    --h2-tables "$TABLES" --every 1 --snap 1 --steps 256 \
    --until 7144017782260.681 --out "$NEW"
```

The [matched early cloud comparison](quarter/README.md) measures the combined changes in two 100-shell calculations.
