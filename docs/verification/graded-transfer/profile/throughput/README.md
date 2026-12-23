# Run 106 throughput and Run 109 continuation

The 101-shell test compares 471c4992 with 3e6290b1. The 2048-entry
metal cache and the exact H₂ sweep changes are bundled here. The capacity
column identifies the variant. This comparison cannot separate their effects.

For each of the four fresh processes in A B B A order, use the original
Manifest and tables, one Julia thread and one BLAS thread. Prime the project
cache before running. Use the audit checkout for scripts.

```sh
julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 scripts/graded_profile.jl "$tables" "$run106" "$out" 1176
python3 -B scripts/graded_cache.py "$a1" "$b1" "$b2" "$a2" > benchmark.csv
```

All eight replays matched the saved state and work counts. Mean warm wall
time fell from 35.07 to 22.00 s while allocations stayed at 395,712,304
bytes. The replay starts with an empty transfer cache. Each row includes
the initial transfer. These are single-step numbers.

Run 109 starts at Run 106 checkpoint 1176. From a clean B checkout use
`bin/titan branch "$run106" --out "$run109" --existing-cache --h2-tables "$tables" --every 1 --snap 1 --steps 3 --until 3.15576e14 --wall 1800`.
Repeat the Julia command on Run 109 at 1178 to obtain the work ledger
in restart.csv. Cold and warm replay both match. Exclude step 1281
from throughput estimates because the worker was suspended for profiling.

```sh
python3 -B scripts/cloud_prefix.py "$run109" 1183 "$record" --parent "$run106" --solver-pair docs/verification/graded-transfer/profile/throughput/pair.json --extend
```

Use a fresh record directory. Repeat without `--extend` to verify the
existing record. The pair binds the two original provenance files and names the only
permitted source changes. This check verifies the archived files, inputs
and shared checkpoint. It does not imply that subsequent states equal a
separate continuation with A. The default check requires identical solvers.

See [later throughput windows](windows.md) for timing, allocation and mass measurements on Runs 107–109.
