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

## Integrated development checkout

Merge ae67895 has the same src tree as c1c9e5c. Relative to 1242aea,
the only later source edit is in the explorer recorder. The solver
and radiation inputs were unchanged during the following checks on
Julia 1.12.6, arm64 macOS, one thread including BLAS, -O0 with
--compiled-modules=existing.

| Revision | Check | Result |
|---|---|---|
| 1242aea | Smoke, 12-zone Eulerian run for two steps, restart workflow | Passed |
| 1242aea | Solver and production | 12,309 and 184 passed |
| 1242aea | H₂ transfer, reuse and implicit retry | 1,593, 30 and 18 passed |
| 1242aea | Explorer integration | Two test reader errors handling Unicode in the field descriptions |
| 6830787 | Smoke and integration after repairing the test reader | 613 recorder and 32 chemistry checks passed |
| c1c9e5c | Smoke and integration with signed heating | 620 recorder and 32 chemistry checks passed |
| c1c9e5c | Restart workflow | 17 continuation and 14 time and error checks passed |

For the standalone table-dependent checks use the pinned input directory.

```sh
bin/titan list-problems
bin/titan test smoke
bin/titan run eulerian --nz 12 --steps 2 --out "$NEW"
bin/titan status "$NEW"
for suite in h2 integration workflow solver production; do
  bin/titan test "$suite" || exit 1
done
julia --startup-file=no --project=. test/test_h2_reuse.jl "$TABLES"
julia --startup-file=no --project=. test/test_h2_stages.jl "$TABLES"
```

The production and solver suites have not been repeated for the
recorder-only change. The long control, the alternate active set,
the clock scheduling experiment and the diffusion study each use
separate checkouts. Resume them with their recorded source.

The [extended z = 19 trial](long/README.md) checks reproducibility through its first 34 accepted steps.
