# Run 108 continuous replay from checkpoint 419

In two separate single-threaded processes, advance four times from the
same saved state. Keep the evolving state, controller, H₂ cache and
Newton workspace between steps. The reference checkpoints are read for
comparison only. Each step requires exact Julia state equality. The
script verifies checkpoint digests again at the end. This replay uses
the solver's own proposal away from a stopping target.

Use the [allocation replay environment](../README.md). Prime both project
caches. Run from the audit checkout with the optimized project aae10932
first, then the original 682e39d6. Choose empty output paths.

```sh
julia --project="$candidate" --startup-file=no --compiled-modules=existing -t1 scripts/graded_window.jl "$tables" "$run108" "$new" 420 423
julia --project="$control" --startup-file=no --compiled-modules=existing -t1 scripts/graded_window.jl "$tables" "$run108" "$old" 420 423
python3 -B scripts/compare_graded_window.py "$old/window.csv" "$new/window.csv" "$run108/solver.csv"
```

The two window ledgers are saved as candidate.csv and control.csv.
The matching original worker rows are in ../live.csv. Step 420 includes
compilation. Each of steps 421–423 used 18 Newton iterations, nine H₂
transfers and one reuse. GMRES counts were 178, 174 and 175. Both
implementations proposed identical next steps including the proposal
for 424. The timed region is the coupled advance, excluding file I/O.

| Steps 421–423 | Control | Candidate |
|---|---:|---:|
| Physical seconds | 13,917,059 | 13,917,059 |
| Wall seconds | 357.19 | 300.34 |
| Physical seconds per wall second | 38,963 | 46,338 |
| Allocated bytes | 4,766,427,744 | 4,766,427,744 |

The observed 15.9% wall reduction is for a single sequential comparison.
Machine load and temperature could affect its magnitude. The allocation
counts are unchanged in bytes. Exclude step 906 of the separate Run 107
from timing analysis because its worker yielded a core for the replay.

The original Run 108 ledgers here show the central temperature rising
from 1839.9 K at step 421 to 1860.1 K at 423. Over those three steps
the largest absolute energy imbalance divided by the magnitude of flux
work was 5.72 × 10⁻⁹ or less. The absolute fractional difference between
held and escaped H₂ energies was below 8.82 × 10⁻¹¹. These are observed
bounds for this fixture. They check the source trajectory's internal
accounting. Neither the ratios nor identical replay establish physical
accuracy of the transport or convergence with grid resolution.
