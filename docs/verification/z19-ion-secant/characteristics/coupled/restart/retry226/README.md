# What limited step 226?

The [estimator trace](errors.csv) records the largest normalized
time error in each family. The central density error reached
1.200077587 on a 5,836,636.45 s proposal. It exceeded the 1.2
acceptance limit. The largest radiation energy error was 0.15524
in IR group 1, shell 64. The largest composition error was 0.03489
for H₂ at the centre. No LW error controlled the retry.

The shorter [accepted step](steps.csv) took 4,085,645.52 s.
Central density again controlled the estimate, now 0.513286.
The trace identifies the immediate reason for rejection. It cannot
separate indirect contributions to compression from the equation
of state, reaction rates, or radiation.

The replay checks the parent at 225 against a restart from 224.
The accepted step record, [two stages](stages.csv), profiles,
decoded native checkpoint datasets and angular history agree with
the uninterrupted reference leg. The opaque embedded HDF5 file
differs bytewise, so the two outer file hashes differ. Compare
decoded datasets. The [cold restart](restart.csv) performed
20 H₂ line transfers and no reuses, compared with [19 transfers
and one reuse](reference.csv) for the original calculation.
The driver constructs a fresh line workspace when resuming.

## Reproduction

Use the [step 220 setup](../through220/README.md#reproduction).
Set `LEG` to the original output folder with steps 224–226 and
their profiles and checkpoint bundles. This command observes
the pinned estimator at both durations without changing its return
value. Face indices start at the origin for velocity and convection.
Other indices are one-based shell numbers.

```bash
d="$r/retry226"
o="$OUT/error226"
"${j[@]}" -L scripts/stream_error_observer.jl scripts/cloud_stream_observe.jl \
    "${inputs[@]}" "$LEG" "$o" 225 226
for name in steps stages errors restart parent-stages; do
    cmp "$d/$name.csv" "$o/$name.csv"
done
h5diff -q "$LEG/step-226.h5" "$o/step-226.h5"
h5diff -q --exclude-path /native "$LEG/checkpoint-226/stream.h5" "$o/checkpoint-226/stream.h5"
h5dump -d /native -b -o "$OUT/ref.h5" "$LEG/checkpoint-226/stream.h5" >/dev/null
h5dump -d /native -b -o "$OUT/replay.h5" "$o/checkpoint-226/stream.h5" >/dev/null
h5diff -q "$OUT/ref.h5" "$OUT/replay.h5"
```
