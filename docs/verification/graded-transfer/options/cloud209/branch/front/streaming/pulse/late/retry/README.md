# Avoiding immediate growth after an error retry

Run 110 repeatedly rejected proposed steps during dissociation. In one
example an accepted retry of 50129 s was followed by a proposal of
60155 s, rejected on the same temperature row. After a successful
retry, use the accepted duration as the upper bound for just the
next proposal. This uses the last duration that passed all checks,
allows further reductions and adds no tolerance. The offline replay
compares consecutive rejection counters and supplies the existing
dt_cap argument. Production defaults and saved states stay unchanged.

Each comparison uses fresh solver workspaces, identical starting
checkpoints, the same output time and the original acceptance tests.
Both cold controls reproduced the archived physical fields at every
common step and the capped reference endpoint. Each final step was
repeated exactly after a checkpoint reload. The experimental cap needs
the preceding checkpoint to recover retry history.

| Window | Initial free-fall times | Accepted | Error retries | H₂ transfers | GMRES | Solve seconds |
|---|---:|---:|---:|---:|---:|---:|
| [119](119/cost.csv) | 5.75e-9 | 7 → 6 | 5 → 2 | 54 → 35 | 1081 → 731 | 1192 → 789 |
| [120](120/cost.csv) | 5.88e-9 | 8 → 7 | 6 → 2 | 63 → 39 | 1234 → 795 | 1350 → 860 |

Times include compilation within step calls and exclude the restart
checks, checkpoint I/O and diagnostic cap lookup. Cumulative allocations
fell from 20.06 to 16.79 GB and 21.60 to 17.49 GB, respectively. These
are single measurements with one Julia thread and a concurrent live
solver. Neither the timing nor allocation totals predict full-run cost.
The Newton column in work.csv sums reported iterations on accepted
attempts. GMRES and H₂ transfers include rejected attempts.

The maximum final absolute temperature differences over all shells
were 0.0219 and 0.1058 K. H₂ fraction differences reached 2.66e-7
and 3.18e-7. Comparing the interpolated paths at their combined sample
times gives larger local temperature differences of 2.26 and 2.49 K.
The intervals were chosen for repeated rejections and span 207056 and
211726 s. The trial needs a longer comparison including isolated retries
and recovery before changing defaults. See also the [unresolved temporal
drift](../refinement/README.md) earlier in the same front.

## Reproduction

Use the [parent environment](../README.md) and an empty absolute OUT.

```sh
for zone in 119 120; do
  dir="$OUT/$zone"
  mkdir "$dir"
  for mode in reference control trial; do
    julia --project="$QT" --startup-file=no --compiled-modules=existing "$e/retry/replay.jl" "$LIT" "$B" "$dir/$mode" "$mode" "$zone"
  done
  PYTHONPATH=scripts:"$d" python3 -B "$e/retry/report.py" "$B" "$dir" "$dir/results" "$zone"
done
```

The retained tables place the report beside each window's three
input and work directories. Identifiers in curves.csv refer to the
original HDF5 containers. Regenerated files may have different hashes.
