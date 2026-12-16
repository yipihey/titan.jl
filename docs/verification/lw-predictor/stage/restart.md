# Keeping the weak-field allowance across checkpoints

The [new integrations](integrated/README.md) also check two nonlinear
steps from a warm cloud restart against the uninterrupted trajectory.

[Experimental driver](../../../../scripts/lw_budget_restart.jl) for the
native warm cloud only. The [prediction tests](README.md) are unchanged.
The input is either the original reference or an integrated checkpoint
from this driver. The chemical sum and the 100 individual shell energy
sums are published in the same checksummed file as the material and
angular state. A process boundary never creates a new allowance.

The reader requires the original reference checkpoint, a separately
supplied input digest and a matching solver, setup and method contract.
The stored step, shell count and finite bounds must agree with the
requested parent and current configuration. Restore the counters only
after verifying the native state and reconstructing the angular history.
Missing budgets fail closed. No budget is inferred from an older run.
The stop step can change. Use one process per leg. Local solve labels
start over in each new output directory.

## Test on recorded predictions

Replay 28 decisions from steps 200–202 of [the archive](live.tar.gz).
Start from step 199. Compare a single process with three independent
processes loading the preceding checkpoint. The [cumulative results](budget.csv)
agree exactly, including every shell and both clock words. The final
chemical dose is 5.73553 × 10⁻¹¹. Shell 36 has the largest energy sum
at 1.34785 × 10⁻⁸. Each limit is 10⁻⁶. These are absolute accumulated
estimates of skipped changes, not estimates of the total physical dose.

The [Julia replay](../../../../test/test_lw_budget_restart.jl) checks
that a proposed increment equal to the entire allowance passes with
empty counters and fails on an already charged shell. It also tests
invalid lengths, steps, negative values, overspends and nonfinite data.
The [independent comparison](../../../../test/check_lw_budget_restart.py)
sums the original logs and checks the decoded native arrays, angular
digest, source slabs, bath and contract at each clock. All six outputs
match the original physical data. The three single-process bundles
grew by 2,420–2,452 bytes each including metadata.

The test replays recorded predictions and re-encodes accepted states.
It does not integrate a new physical step or demonstrate equality of
an uninterrupted and restarted nonlinear solve. Test bundles carry an
offline marker. The integration driver rejected the replay of 200
with an incompatible stream contract before creating an output
directory. This method
has no coverage for mixed transport, illumination from a star or an
unresolved flash. It remains an opt-in experiment.

## Reproduce

Use the [single-thread setup](../reproduce.md) with LW at `436ed0f4`.
Run the original stage checks first. Use fresh output directories.

```bash
bash test/verify_lw_stage.sh "$LW" "$OUT/verified"
bash test/verify_lw_budget_restart.sh "$LW" "${inputs[@]}" "$OUT/budget"
```

The single-process replay passed 223 assertions and the split
replays passed 225. To check the expected rejection independently
use the integrated command below with the replay directory
`$OUT/budget/start` in place of leg1 as the input to leg2, including
the checksum lookup. Require an incompatible stream contract and no
leg2 output directory.

For a new integrated experiment, the command form is

```bash
origin="$r/through200/checkpoint-199"
sha=29991aa17f8c98eafa421bc21e0d72b45bae635536b65f90809e5704ead8bd26
"${lj[@]}" -L scripts/lw_budget_restart.jl scripts/cloud_lw_native.jl \
    "${inputs[@]}" "$r/through200" "$OUT/leg1" 200 200 "$origin" "$sha"
sha=$(cat "$OUT/leg1/checkpoint-200/sha256")
"${lj[@]}" -L scripts/lw_budget_restart.jl scripts/cloud_lw_native.jl \
    "${inputs[@]}" "$OUT/leg1" "$OUT/leg2" 201 202 "$origin" "$sha"
```

Preserve the first leg's checksum separately at publication if the
continuation will happen later. Never pass a replay output as leg1.
