# Checkpointed chemistry controller

The experimental [solver revision 0ec8a1a7](https://github.com/yipihey/titan.jl/commit/0ec8a1a7)
reproduced all 99 offline core states exactly, with fresh processes
after steps 956 and 958. The parent was Run 110 step 954. The new
configuration records a factor of four and all other settings match.
The error ledger now includes this factor in the chemistry weight.
Use one Julia thread and one BLAS thread. Both trajectories reached
136594465467000 s with zero residual on the compensated clock.

| Limiting family on accepted steps | Run 110 | Experimental |
| --- | ---: | ---: |
| Chemistry | 112 | 20 |
| Temperature | 7 | 38 |
| Density | 14 | 34 |
| Velocity | 5 | 7 |
| Total | 138 | 99 |

Counts use accepted entries in step_errors.csv after 954 through the
target (1092 or 1053). The change removes 28.3% of steps on this
interval. It leaves most steps controlled by thermal and hydrodynamic
variables. The [longer trial](million/README.md) used the offline
implementation. Exact agreement here tests the implementation and
restart path, not accuracy across all collapse regimes.

## Reproduction

Start in the audit checkout. Use the original [core replay](README.md)
directory as core, the isolated solver worktree as dev, a verified
Run 110 step 954 parent directory as pin, the same verified H₂ tables
and a fresh absolute output path as managed. Use Julia 1.12.6 with
the matching environment and package image.

```sh
verify="$PWD/docs/verification/graded-transfer/options/cloud209/branch/front/chemistry-clock/verify_controller.jl"
cd "$dev"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
run_trial() {
    bin/titan "$@" --existing-cache --h2-tables "$tables" --every 1 --snap 1 --until 136594465467000
}
run_trial branch "$pin" --out "$managed" --chemistry-rtol-factor 4 --steps 2 --wall 3600
run_trial resume "$managed" --steps 2 --wall 3600
run_trial resume "$managed" --steps 150 --wall 14400
julia --startup-file=no --project=. --compiled-modules=existing "$verify" "$managed" "$core" 1053
```

The workflow, smoke, solver (12,778 checks) and production (518 checks)
tiers passed, as did a two-step 12-zone Eulerian run. No production
default changed.

From the audit checkout, compare the managed ledger with the original
run, using a fresh directory for out. The audit checks matched initial
states and clocks, the factor-only config difference, and both H₂
stage contributions to every accepted energy entry.

```sh
d=docs/verification/graded-transfer/options/cloud209/branch/front/chemistry-clock
PYTHONPATH=scripts python3 -B "$d/later/audit.py" "$run110" "$managed" 954 1092 1053 "$out"
cmp "$d/core/state.csv" "$out/state.csv"
```
