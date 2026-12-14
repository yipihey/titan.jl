# Can a growing species leave the active set?

Two short, independent Run 60 replays change one decision in both
the predictor and the post-GMRES check. When a chemical residual
is negative and its correction finite and positive, allow the line
search to try that correction even if its magnitude exceeds 50 in
the solver coordinates and the old abundance has little weight.
True floor and simplex bounds remain. No source, tolerance, timestep
policy or checkpoint changes. The trials keep the original H₂
transfer iteration and both stage closure tests.

The first trial restricts this exception to helium. The second
applies it to all chemical species and starts before the plateau.
Each first reproduces an entire accepted step from the previous
archived checkpoint. The subsequent intervals end at the exact
two-part physical clock of the indicated reference step. Intermediate
step numbers need not denote identical times.

| Interval | Elapsed s | Steps | Newton in accepted attempts | GMRES including retries | Transfers | Error rejections |
|---|---:|---:|---:|---:|---:|---:|
| [He only, 331 to 347](he-331/work.csv) | 258,785.84 | 16 → 16 | 243 → 248 | 1,063 → 1,091 | 89 → 86 | 2 → 1 |
| [All, 318 to 335](all-318/work.csv) | 1,416,586.31 | 17 → 17 | 254 → 254 | 1,444 → 1,420 | 109 → 109 | 4 → 4 |

Neither interval had Newton rejections. The repeated anchor is
excluded from totals. In the [He trial](he-331/history.csv) central
He⁺ reaches 0.0131541 at the time of 347, compared with 1.57 × 10⁻²⁷.
The largest [profile differences](he-331/profiles.csv) in density,
temperature and H₂ are central. Density increases by 0.316%,
temperature falls from 29,557.28 K to 29,520.61 K and H₂ increases
by 0.0003793. Absolute step energy imbalances summed and divided by
H₂ escape change from 1.121 to 1.099 parts per million. The absolute
continuum residual sum increases from 3.25 to 3.70 × 10³⁹ erg.

In the [earlier trial](all-318/history.csv) central He⁺ reaches
3.4992 × 10⁻⁸ at the time of 335 with a maximum [temperature
difference](all-318/profiles.csv) of 0.000236 K. Only He⁺ and
He²⁺ trigger the [exception](all-318/ions.csv). Call counts include
repeated tests and discarded attempts before the residual cap check.
They cannot be interpreted as counts of changed solves or shells.

The two [cost](he-331/cost.csv) [records](all-318/cost.csv) give
301 and 338 seconds of stepping after warmup on one thread each.
Peak process memory including compilation reached 6.82 and 6.29 GB.
Cumulative allocations differ from peak memory. The test does not
demonstrate faster convergence. The changes to hot chemistry require
rechecking the later collapse and the timestep and mesh errors.
Neither replay establishes the flagship lineage.

## Solver implementation and restart

The candidate solver at `7dafa1ed` on `science-line-secant`
consolidates the two weak-row checks and permits the production
direction for every chemical species. H₂ iteration remains Picard
by default. A cold restart using this code loaded the original 318
checkpoint without a warmup or a process-local change to the solver.
All 17 complete accepted states through 335 exactly equalled the
all-species trial. The [step log](native/sequence.csv) and radiation
budgets match after accounting for the missing warmup target and
one extra transfer in place of a cache hit at 319. The [timings](native/cost.csv)
include cold compilation. Each subsequent trajectory starts with the
unchanged saved state, including the controller.

Smoke, workflow (63 checks), solver (12,613 checks) and a two-step
12-shell Eulerian run passed. The 42 additional solver checks exercise
the predicted and post-GMRES masks in both directions for all six
species. Production passed 395 of 399. The four [existing failures](../../../../recovery/projection/decreases/README.md)
and directional derivative measurements match the parent `a52939eb`
after removing elapsed times and the printed random seed. The
production tolerances are unchanged.

The [time sampling study](../schedule/README.md) continues from the
verified native state at the time of 335.

## Reproduce

Continue with the [same environment](../README.md) and a fresh
output directory for each trial. Use the original Run 60 solver.
The script checks the source digest before changing the active-set
method in its own process. It writes separate checkpoints. The
independent checks verify the anchor, each clock and timestep proposal,
rejection counters, energy arithmetic and all shell rate samples.

```bash
for spec in he-331-347 all-318-335
do
  IFS=- read -r arm start stop <<< "$spec"
  dest="$OUT/$arm-$start"
  ref="$p/release/$arm-$start"
  "${j[@]}" scripts/cloud_ion_release.jl "$TABLES" "$Z" "$pin" "$dest" "$start" "$stop" "$arm"
  last=$(tail -1 "$dest/sequence.csv" | cut -d, -f1)
  "${j[@]}" scripts/cloud_helium.jl "$TABLES" "$Z" "$pin" "$dest/raw.csv" "$start" "$last" "$dest"
  python3 -B test/check_ion_release.py "$Z" "$d" "$dest" "$dest/raw.csv" "$start" "$stop" "$arm" "$dest/checked"
  for key in work profiles history ions
  do
    cmp "$dest/checked/$key.csv" "$ref/$key.csv"
  done
  for key in sequence radiation
  do
    cmp "$dest/$key.csv" "$ref/$key.csv"
  done
done
```

For the implementation check, set S to the candidate solver checkout
and retain the all-species output above. The Julia replay compares
every state, including history, before writing the corresponding log
entry. The Python check independently compares logs and budgets.

```bash
dest="$OUT/all-318"
n="$OUT/native-318"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$S" \
  scripts/cloud_ion_release.jl "$TABLES" "$Z" "$pin" "$n" 318 335 native "$dest"
python3 -B test/check_ion_release.py "$Z" "$d" "$dest" "$dest/raw.csv" \
  318 335 all "$OUT/native-check" "$n"
cmp "$n/sequence.csv" "$p/release/native/sequence.csv"
```
