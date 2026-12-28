# Dissociation under timestep refinement

Run 110 step 4916 starts from checkpoint 4915. Every schedule spans
55773.48577779244 s (1.55e-9 initial free-fall times). The original
step reproduced exactly. Each finer schedule used one accepted TR-BDF2
step per bin. All paths reached the same two-part physical clock.

| Steps | Shell 120 H₂ fraction | Temperature (K) | Change in fraction from preceding resolution |
|---:|---:|---:|---:|
| 1 | 0.0232710161 | 3481.6450 | |
| 2 | 0.0232733737 | 3481.6203 | +2.358e-6 |
| 4 | 0.0232757416 | 3481.5955 | +2.368e-6 |
| 8 | 0.0232798067 | 3481.5529 | +4.065e-6 |
| 16 | 0.0232874813 | 3481.4724 | +7.675e-6 |

The [successive differences](difference.csv) grow. Sixteen steps change
the inferred depletion by 0.52% of the original step's net loss.
The controller's normalized curvature of 0.776 cannot establish
convergence. The finest result should not be used as ground truth.

[Stage-integrated budgets](budget.csv) remove advective dilution using
the initial fraction and the integrated mass inflow. In shell 120 the
one-step contributions are +0.35200602 from advection, −0.00011725 from
mixing and −0.35507343 from chemistry. The observed change is −0.00318466.
The absolute closure gap stays below 3.58e-9 in this shell on all paths.
Between one and sixteen steps the integrated chemistry term shifts by
+1.502e-5 out of the +1.647e-5 total difference. This locates the change
in the inventory. Temperature and radiation can affect that term.

[Tightening Newton convergence](tolerance/endpoints.csv) from 1e-6 to
1e-7 at fixed schedules of 1, 2, 4 and 8 steps changed x by less than
7e-15. At four steps tightening line coupling alone by the same factor
left the endpoint T and x unchanged. The repeated four-step control
matched the complete state. The cause of the drift remains unresolved.
The next check should separate the energy and species storage terms
at the two internal stages before changing the chemical model.

## Reproduction

Use the [parent environment](../README.md) with e set to the late
directory and an empty absolute OUT. The optional last argument to
graded_front.jl selects five levels instead of the default three.

```sh
f="$e/refinement"
julia --project="$QT" --startup-file=no --compiled-modules=existing scripts/graded_front.jl "$LIT" "$B" "$OUT/grid" 4916 117 123 5
julia --project="$QT" --startup-file=no --compiled-modules=existing "$f/tolerance.jl" "$LIT" "$B" "$OUT/grid" "$OUT/grid/tolerance"
awk -F, 'NR==1 || $1==4916' "$B/step_errors.csv" > "$OUT/grid/peak.csv"
PYTHONPATH=scripts python3 -B "$f/check.py" "$B" "$OUT/grid"
```

[Stage gas energy](energy/README.md) separates storage from the exchange terms through eight steps.
