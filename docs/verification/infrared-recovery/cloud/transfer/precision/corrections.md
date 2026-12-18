# What remains after the gas balance passes?

[Per-step budgets](probes.csv) · [Stage records](probes.tar.xz) ·
[Original precision trials](matched.md)

The late interval from Run 98 checkpoint 706 is 368.59643787184564 s.
The [precision experiment](matched.md) showed large absolute radiation
residuals on the two finer schedules despite small changes in the gas
state. At the end of each stage we tried one more local correction on
a copy. Both probes reproduce every accepted state in memory and the
complete sequence and budget tables from the original trial.

## Two proposal rules on identical states

When gas and radiation have separate rows, Titan skips the local
radiation update if the gas row already passes. This avoids disturbing
a good gas solution when fixing a different shell. The first probe
uses this rule unchanged. The second also proposes corrections in
those passing shells. Both preserve the actual choice of combined or
separate equations, the active set and the remaining correction budget.

For a group with volume V, shell mass m, energy opacity κ and stage
weight θ, the proposal divides the negative group residual by
V/Δt + θmcκ. That derivative holds the remaining coefficients and
transport fixed. The solver then recomputes the full residual with
the same H₂ field and checks the gas balance, the sum of absolute
radiation residuals, overall Newton merit and convection admissibility.

| Steps | Original (erg) | Usual rule (erg) | Include passing shells (erg) | Stages passing, usual | Stages passing, expanded |
|---:|---:|---:|---:|---:|---:|
| 1 | 2.415e34 | 2.953e33 | 2.731e33 | 2/2 | 2/2 |
| 2 | 2.972e37 | 2.972e37 | 6.337e33 | 4/4 | 4/4 |
| 4 | 1.167e38 | 1.167e38 | 2.205e34 | 4/8 | 8/8 |

The table integrates absolute residuals with the actual stage weights.
If a proposal fails, the table retains the original value. The four
unused proposals on the last row all had zero change. The checker
reconstructs the original absolute sum and the worst shell's numerator
exactly from the raw rows. It also requires identical original rows
and identical shifts on the combined shells between probes.

More than 99.99% of the initial absolute residual on each schedule
is in shells 1–14. The four-step sum for LW alone drops from 5.170e35
to 1.014e25 erg with expanded eligibility. All groups remain active.
The original total over shells 31–33 is just 1.294e23 erg on that
schedule. A small energy residual there does not establish that the
IR flux is temporally resolved.

These are independent proposals at frozen stages. No trial in this
table changes the next stage's inputs or reruns line transfer.
The numbers measure attainable local residual reduction. They do
not imply the same improvement in conservation or physical accuracy.

## Reproduction

Use the environment from the [matched tests](matched.md), verification
checkout `3d59f185` and solver `1796675b`. The probe pins both solver
source files by SHA-256 and instruments only the current Julia process.
The archive omits duplicate checkpoints and timing files.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cloud/transfer/precision
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/controls.tar.xz" -C "$w" cloud
tar -xJf "$p/replays.tar.xz" -C "$w" late
tar -xJf "$p/probes.tar.xz" -C "$w"
python3 -B test/check_group_recovery.py "$w" "$w/probes.csv"
cmp "$p/probes.csv" "$w/probes.csv"
```

To repeat the numerical probes, use the precompiled H project and
Run 98 LIT tables with the same one-thread environment.

```bash
u=$(mktemp -d)
cp -R "$w/late" "$u/"
flags=(--project="$H" --startup-file=no --compiled-modules=existing -t1)
julia "${flags[@]}" test/probe_group_recovery.jl "$LIT" "$w/cloud" "$u/late" "$u/probe"
julia "${flags[@]}" test/probe_group_recovery.jl --all-shells "$LIT" "$w/cloud" "$u/late" "$u/allprobe"
python3 -B test/check_group_recovery.py "$u" "$u/probes.csv"
cmp "$p/probes.csv" "$u/probes.csv"
```
