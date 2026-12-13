# Mass and energy crossing the outer face

Two effects need separate tests. A different prescribed reservoir changes
the solution. A different energy diagnostic can be checked with all states
held fixed.

## Fixed inflow at 22.55 pc

The old grid construction imposed the average density and representative
temperature of the last cell. Changing its width changed the incoming gas
even with a fixed outer radius and velocity. For the first ABN02 epoch
the inward speed is 0.401344 km/s. The reconstructed mass profile has
logarithmic slope (3.76775 − 3.67024)/(1.36697 − 1.27742) at the face.
For a log-linear segment, differentiating M(r) gives
ρ = (d log M/d log r) M/(4πr³). At a knot the inner segment is the one
represented inside the domain. Inside the uniform core use its prescribed
density. Evaluate T(M) at that same face.

| Sampling | ρ (g cm⁻³) | T (K) | Inward mass rate (M☉/yr) |
|---|---:|---:|---:|
| Original 100 shells | 3.48447e−24 | 884.64 | 1.35034e−4 |
| Original finer outer spacing | 3.23545e−24 | 902.20 | 1.25384e−4 |
| Face, either grid | 2.89400e−24 | 922.52 | 1.12152e−4 |

The imposed mass rate on the original grids exceeded the face estimate
by 20.4% and 11.8%. This is an input sensitivity. The digitized profile
and the assumption of a fixed external supply still limit the model.
New fixed grids use the face. Existing checkpoints retain their boundary
files. Archived test fixtures use their original last-cell values.

## Replaying the energy diagnostic

The momentum and gas internal energy equations together leave pressure
work at a prescribed-velocity boundary with the adjacent cell pressure,
including turbulent pressure. The advective part uses the upstream energy.
For inflow without prescribed species fractions, use the same historical
composition as the residual. The second TR-BDF2 stage forms a ratio of
extrapolated species and total masses. Extrapolating fractions gives a
different result if shell mass changes.

[Four accepted steps](replay.csv) were replayed from the preceding
checkpoints using the original solver and fresh workspaces. At each step
the entire final state compared exactly equal and the old change in total
energy, flux work, source integral and imbalance all reproduced exactly.
Only the boundary diagnostic changed. Relative to the step's escaped H₂
energy, the largest absolute imbalance in the sample went from 1.8054%
to 0.000735%. These checks do not measure cumulative drift or establish
convergence. The legacy explorer history retains the recorded budget.

Use the [first free-fall trial](../freefall/README.md) before its resume,
with Julia 1.12.6 and the same single-thread environment. Set ORIGINAL to
a checkout of a120310, T to the verified table directory and D to a
working directory with the original z19-freefall-100 run. Set CANDIDATE
to the historical candidate at f6b9ff721226f165b82585a0b4bacb729a9255c5.
Run these commands from the analysis checkout. The project selects the
old solver. The script loads the candidate ledger by path. Later angular
pressure accounting requires stage information absent from the old solver.

```sh
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project="$ORIGINAL" "$CANDIDATE/scripts/inflow_audit.jl" "$T" "$D/face-replay" "$D/z19-freefall-100" 35239384443425.62 42 58 73 86
```

## Complete interval through 1.11667 Myr

The [full replay](full.csv) matched the entire state and all four original
ledger quantities on **86 of 86** steps. Each step began at its own saved
predecessor. The revised ledger changes only the boundary work diagnostic.
This test keeps the old last-cell reservoir throughout. The effect of
changing the reservoir itself requires a new integration.

The [interval sums](budget.csv) use the original
[high-precision changes in stored energy](../freefall/first/increments.csv)
for both ledgers. Subtract the recorded rounding difference from each
imbalance before summing. This corrects endpoint summation error only.
The flux, source and residual evaluations retain their original precision.
The scale is the sum of absolute escaped H₂ energies, 2.33927e46 erg.
All 86 escaped energies were positive.

| Ledger | Signed imbalance (erg) | Signed fraction | Sum of absolute errors / scale |
|---|---:|---:|---:|
| Original | −1.56708e44 | −6.69902e−3 | 7.35457e−3 |
| Revised | +1.39020e41 | +5.94286e−6 | 5.95595e−6 |

The absolute error sum also falls by over three orders of magnitude.
Cancellation between steps cannot explain the improvement. The remaining
imbalance and timestep sensitivity still need separate investigation.

Run as above against the [frozen step 86 files](../freefall/first/z19-freefall-100.sha256).
Check the hashes before starting. The trial script and ledger from the
inflow branch are identical to the copies at f6b9ff7. The last command
checks step numbers, times, ledger entries and H₂ energies against the
complete original histories before computing either sum.

```sh
history="$PWD/docs/verification/continuum/freefall/first"
frozen="$D/first-dynamical/frozen/z19-freefall-100"
(cd "$frozen" && shasum -a 256 -c "$history/z19-freefall-100.sha256")
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project="$ORIGINAL" "$CANDIDATE/scripts/inflow_audit.jl" "$T" "$D/face-all" "$frozen" 35239384443425.62 {1..86}
python3 -B scripts/inflow_interval.py "$D/face-all/replay.csv" "$history"
```
