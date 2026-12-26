# Run 108 coupled grid check

Replay checkpoint 448 to 449 with the optimized aae10932 solver. A
process-local specialization forwards the angular and frequency counts
to each spectral material-field solve. A separate counter must equal
the number of actual transfers. The cold and final control endpoints
must exactly match checkpoint 449. Every trial used eight transfers
with an initially empty cache and reached the same TR-BDF2 time after
1,408,120.0288544616 seconds on the same mesh. The live worker could
reuse its preceding endpoint and made seven transfers.

| Trial | Angular annuli | Samples per width | Wall s | Largest endpoint temperature difference from fine (K) |
|---|---:|---:|---:|---:|
| control | 1 | 2 | 92.39 | 0.021496 |
| coarse | 1 | 1 | 63.51 | 0.021498 |
| split | 2 | 1 | 98.04 | 0.006869 |
| angle | 2 | 2 | 162.07 | 0.006873 |
| frequency | 1 | 4 | 157.12 | 0.021496 |
| fine | 4 | 2 | 296.77 | 0 |

Fine is the angular comparison at production frequency resolution. It
is not a converged solution. The largest temperature difference versus
fine occurs in shell 155. Coarse versus control changes the central
temperature by +2.804e−5 K, the central molecular hydrogen fraction by
−1.35e−8 and the next timestep by +4.01e−7 fractionally. The 31% time
saving is a single comparison. Cumulative drift, sensitivity to moving
frequency bins and later optical depths need separate tests.

All temperatures are in K, density in g/cm³, velocities in cm/s, energies
in erg and time in seconds. In comparison.csv, changes are trial minus
reference and shifts are ratios minus one. The controller, escaped energy
and timing columns describe the entire step on both rows. Stages are the
TR intermediate state and BDF endpoint. Inputs are hashed in inputs.csv.

Use Julia 1.12.6, the archived manifest, one BLAS thread and the original
tables. The replay checks both clock parts and stage line coupling. The
simulation was unchanged. Exclude step 913 of Run 107 from timing because
it yielded its CPU for this replay.

```sh
julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 scripts/graded_coupled_grid.jl "$tables" "$run108" "$out" 449
python3 -B scripts/compare_coupled_grid.py "$out" > "$out/comparison.csv"
```
