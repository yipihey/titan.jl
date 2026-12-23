# Why does halving the timestep increase the energy residual?

The [endpoint sensitivity test](rounding/README.md) checks the effect
of representable EOS changes on the coupled residuals of these same steps.

Most of the signed imbalance accumulates in the massive outer cloud.
The ten outer shells contribute about 90% of the signed gas plus
radiation residual over both intervals. There are more evaluations of
nearly unchanged large energies as timesteps shrink. The precision
probes support a rounding contribution but do not identify all of it.

| Substeps per interval | Gas + radiation (erg) | Shells 92–101 (erg) | Outer share of unsigned sum | Flat outer samples |
|---:|---:|---:|---:|---:|
| 1 | 4.728e34 | 4.244e34 | 87.3% | 20/20 |
| 2 | 1.061e35 | 9.938e34 | 90.5% | 39/40 |
| 4 | 2.414e35 | 2.154e35 | 87.3% | 80/80 |

Sum the two stage gas contributions and the radiation residual in
each [shell](shells.csv) of each accepted step first. The unsigned
columns in the [summary](summary.csv) sum the magnitudes of those
local results. Flat means no change in the endpoint specific energy
for the nearest representable temperature in either direction.
The peak and gross columns describe gas alone, as in the
[earlier audit](../../../ledger/README.md). Use net_peak for the
combined quantity.

The [separate gas and radiation sums](terms.csv) for the eight
quarter steps are +1.60e37 and −1.58e37 erg. A gas-only ranking would
flag shells 11–15. In thermalized cells the solver advances a combined
energy equation. The diagnostic subtracts the radiation rows from it
to reconstruct gas. Counting either large term alone mislocates the
conservation defect. The line mismatch totals −1.49e28 erg and
the gravity work discrepancy totals −1.54e31 erg for this path.
Neither accounts for the measured growth. These are local results
for Run 106 and do not establish energy closure later in the star.

## Does higher precision in the endpoint sum fix it?

No. On all 14 accepted substeps, recomputing shell masses and
accumulating the internal energy changes with 256-bit arithmetic
reproduced the original Float64 changes exactly. Density tails are
included. The mesh volumes and the EOS evaluation remain Float64.
The original ledger already uses a high and low part for storage.

Next, evaluate the EOS with the neutral reference and restore the
ground-state term at each endpoint in high precision. Keep every
saved state, boundary flux and source term fixed. The table reports
signed imbalance in erg over both intervals, replacing only the
internal storage change. These are arithmetic sensitivity tests.
They say nothing about how a re-solved state would change.

| Reference inventory | 1 step per interval | 2 | 4 |
|---|---:|---:|---:|
| Original | 4.726e34 | 1.060e35 | 2.414e35 |
| Count individual species | 3.064e34 | 9.715e34 | 2.307e35 |
| Add elemental number densities | 3.731e34 | 1.038e35 | 2.374e35 |
| Use X and D/H directly | 4.012e34 | 8.931e34 | 2.438e35 |

In [storage.csv](storage.csv), saved and raw give the original and
recomputed internal energy changes. The other three columns restore
E0_H times the number of H and D nuclei per gram from the individual
species, nH_tot + nD_tot, or X (1 + D/H) / M_H. The last formula
preserves the [existing isotope convention](../../../ledger/inventory.md).
Outer is the change from raw to analytic for the last ten shells.
In exact arithmetic the three counts agree for these states. The
spread measures sensitivity to rounding before the final reduction.
None removes the growth under temporal refinement.

Repeat the [reversal](../README.md) with a fresh OUT and append
`--ledger` to the graded_reversal.jl invocation. Keep the intermediate
TR states only for diagnostics. Use a new LEDGER directory.

```sh
julia --startup-file=no --project="$SOURCE" --compiled-modules=existing \
  scripts/graded_ledger.jl "$TABLES" "$F" "$OUT" "$LEDGER" 835 836
python3 -B scripts/graded_ledger.py "$LEDGER" 835 836 > "$LEDGER/summary.csv"
julia --startup-file=no --project="$SOURCE" --compiled-modules=existing \
  scripts/graded_storage.jl "$TABLES" "$F" "$OUT" "$LEDGER/storage" 835 836
cp "$LEDGER/storage/storage.csv" "$LEDGER/"
python3 -B test/test_graded_ledger.py
```

All fourteen accepted substeps reproduced the previous replay's
recorded values except allocation and wall time. Each refined
trajectory must resume from its own previous endpoint. The verifier
checks both the component sums and the original step ledgers.
