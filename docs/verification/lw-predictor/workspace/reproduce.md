# Reproducing the dense IR workspace comparison

Run in the verification checkout. Use the original solver S at
`7dafa1ed`, Julia 1.12.6, the pinned manifest, HDF5 utilities
and Python 3.12 with assertions enabled. Use the
[Run 66 environment](../reproduce.md) for `TABLES`, `Y`, `pin`,
`OUT/schedule.csv` and the single-threaded Julia command array `j`.
Each integration uses a separate process. Keep output paths fresh.

## Verify published results

```bash
set -euo pipefail
d=docs/verification/lw-predictor/workspace
mkdir "$OUT/raw"
tar -xJf "$d/runs.tar.xz" -C "$OUT/raw"
bash test/verify_ir_workspace.sh "$S" "$OUT/raw" "$OUT/checked"
diff -r "$d/checked" "$OUT/checked"
```

The comparison checks the difference in work counts against the
workspace counters, compares stages including the rejected attempt,
validates the two checkpoint contracts and compares every HDF5
dataset. Julia independently checks decoded states and replays the
rays from the saved history, including the restart at 257. It also
tests that changing any physical input invalidates an entry.

## Integrate again

```bash
export PYTHONPATH=test:scripts
base=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early260/leg
obs=(-L scripts/mixed_energy_observer.jl -L scripts/observe_hot_stages.jl scripts/observed/ir_mixed_trial.jl)
inputs=("$TABLES" "$Y" "$pin" "$OUT/schedule.csv")
reuse=(-L scripts/mixed_ir_workspace.jl)
a="$OUT/new"
mkdir "$a"
"${j[@]}" "${obs[@]}" "${inputs[@]}" "$base/checkpoint-256" 259 "$a/reference"
"${j[@]}" "${reuse[@]}" "${obs[@]}" "${inputs[@]}" "$base/checkpoint-256" 259 "$a/reuse"
"${j[@]}" "${reuse[@]}" "${obs[@]}" "${inputs[@]}" "$a/reuse/checkpoint-257" 259 "$a/resumed"
"${j[@]}" -L test/time_ir_workspace.jl "${obs[@]}" "${inputs[@]}" "$base/checkpoint-256" 259 "$a/timed"
bash test/verify_ir_workspace.sh "$S" "$a" "$OUT/fresh-checks"
```

The timed driver executes an extra transport on every hit for the
equality check. Use its per-call timings only. Raw integration times,
allocations, peak memory and HDF5 container hashes can differ across
runs. The comparator checks each checkpoint digest before opening
the embedded gas state.

## Require rejection of a mismatched revision

This test changes only the workspace method digest on a private copy,
rebuilds the outer checksum and checks the decoded contract before
launching the integration. It should fail before an output directory
is created.

```bash
python3 -B test/stale_ir_workspace.py "$a/reuse" "$a/stale"
if "${j[@]}" "${reuse[@]}" "${obs[@]}" "${inputs[@]}" "$a/stale/checkpoint-257" 258 "$a/rejected" >"$a/stale.log" 2>&1
then
    exit 1
fi
grep -F 'Different mixed IR workspace' "$a/stale.log"
test ! -e "$a/rejected"
```
