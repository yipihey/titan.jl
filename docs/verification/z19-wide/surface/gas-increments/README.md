# Gas storage and rounding in Run 56

Compare `1f9b0a95` on `science-ir-increments` with `a77d2466` on
`science-gas-increments`. The trial uses two-part products of density,
volume and specific energy in continuity and gas storage, including
the BDF history. Only the difference is rounded before division by
the stage duration. Both solvers retain the same energy reference,
boundary, physical terms, timestep controls and tolerances.

Both intervals are separate experiments beginning at pinned Run 56
checkpoints. Each trial repeated the one-step reference exactly,
then used 2, 4 and 8 equal time intervals. All 30 accepted durations
and both components of every clock matched the control. No retries
occurred. Across the [eight comparisons](compare.csv) the largest
fractional temperature and density differences were 7.28e−13 and
1.13e−14. The largest absolute velocity difference was 5.99e−9 cm/s.

## Results

The [stage budget](refinement/balance/terms.csv) uses the same
[partition and signs](../increments/refinement/balance/README.md)
as the control. This time the storage term uses the two-part products
as evaluated by the solver. In the [shell table](refinement/balance/shells.csv)
the product gap, spacing and adjacent-temperature probes still use
ordinary rounded products to measure what the previous method would
lose on the new states. They are comparison scales only.

| Step | Parts | Control storage gap (erg) | Trial storage gap (erg) | Control imbalance (erg) | Trial imbalance (erg) |
|---|---:|---:|---:|---:|---:|
| 229 | 4 | −1.101e34 | −3.869e25 | +6.507e37 | +6.489e37 |
| 229 | 8 | +2.851e34 | −2.128e26 | +1.653e37 | +1.642e37 |
| 240 | 4 | −2.466e34 | +7.254e25 | +6.607e35 | +6.890e35 |
| 240 | 8 | +4.689e34 | −2.418e24 | +6.979e35 | +6.484e35 |

At 240 with eight parts, the [integrated absolute gas residual](refinement/balance/summary.csv)
fell from 9.560e35 to 8.529e35 erg. Its signed sum rose from
4.869e35 to 4.960e35 erg. The total imbalance increased at four
parts. The smaller storage discrepancy is a clear arithmetic
improvement. It does not establish convergence of the coupled result.

Both one-step replays selected the same duration. At 240, solving
241 with retained workspaces and after a [fresh restart](restart.csv)
gave identical states including the angular radiation history.
All 133 radial fields and 48 scalar values matched on recomputing
the explorer frame. This is a solver and frame check only.

## Density rounding

The trial has negative mass gaps on all eight intervals. At 240
with eight parts, the mass gap is −3.235e22 g and the sensitivity
to shifting the energy reference is +3.159e35 erg in the convention
of the parent analysis.

The [offline continuity experiment](../../../../../scripts/cloud_density_rounding.jl)
holds fluxes, volumes and history fixed at each converged TR and BDF
stage. Let R be the signed mass residual in grams, reconstructed at
256-bit precision. The diagonal Newton step in log density is
d = −R/(ρV). Compare three candidate densities.

* Current uses ρ exp(d).
* Shifted uses fma(ρ, expm1(d), ρ). This rounds the small change
  together with the old density.
* Nearest rounds the high-precision solution ρ − R/V to Float64.

The [probe table](density/probe.csv) records each unweighted R,
the remaining gap and the density change in units of local spacing.
The [summary](density/summary.csv) integrates both stages with
the TR-BDF2 weights. Rows with first = 91 are a subset of the
all-shell rows with first = 1. The independent mass sum rounds
the duration after integration. The ledger uses rounded stage
durations before the global flux sum.

Across 6,000 shell-stage pairs the direct exponential missed the
nearest density 914 times. It left 669 densities unchanged when
the nearest solution was higher, and zero when it was lower.
The shifted expression matched the nearest value in every probe.
Near one, the spacing above one is twice that below one. Rounding
the exponential factor first therefore loses more small positive
changes. At 240 with eight parts the frozen-flux signed mass gap
would change from −3.235e22 to −1.123e22 g using the shifted map.
These probes never alter a checkpoint. Their hypothetical changes
are independent and cannot predict coupled evolution.

## Repeat

Use the [Run 56 variables](../README.md#repeat) and Julia 1.12.6
with one numerical thread. Set GAS to the trial solver checkout,
OLD to the [control refinement directory](../increments/README.md#repeat)
with the original per-level HDF5 files, and OUT to a new directory.
The solver files for this experiment are also present at `32995e8b`,
which adds 81 focused tests.

```sh
d="$s/gas-increments"
mkdir "$OUT"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$GAS" \
  scripts/cloud_storage_trial.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$OUT"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$GAS" \
  scripts/check_cloud_restart.jl "$TABLES" "$RUN" "$p/prefix.sha256" 240 \
  "$OUT/restart" "$OUT/trial/240/bins-1.h5"
cmp "$OUT/restart/restart.csv" "$d/restart.csv"
r="$OUT/refinement"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$GAS" \
  scripts/cloud_refined_balance.jl "$TABLES" "$RUN" "$p/prefix.sha256" - "$r" "$r/balance" 229 240
python3 -B test/check_refined_balance.py "$r/balance" "$r" > "$r/balance/summary.csv"
cmp "$r/balance/summary.csv" "$d/refinement/balance/summary.csv"
python3 -B test/compare_gas_increments.py "$s/increments/refinement" "$r" \
  --states "$OLD" "$r" | cmp - "$d/compare.csv"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$GAS" \
  scripts/cloud_density_rounding.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$r" "$OUT/density" 229 240
python3 -B test/check_density_rounding.py "$OUT/density/probe.csv" "$r/balance/summary.csv" \
  | cmp - "$d/density/summary.csv"
```

The dash checks the final substep dump against each published
endpoint in the same replay. Only the free step is solved twice.
The [digests](checkpoints.sha256) identify our local trial artifacts
under the Run 56 analysis directory in `gas-increments`. Timing and
HDF5 metadata may differ in another run.
