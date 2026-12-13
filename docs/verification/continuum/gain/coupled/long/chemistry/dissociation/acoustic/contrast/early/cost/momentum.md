# Momentum at the first interior face

For a dynamic spherical cloud the refinement driver's `--convection`
diagnostics include momentum.csv. Each accepted step has a midpoint
and an endpoint row, sampled outside the timed solve. The first face
is at the outer edge of zone 1. Masses are in g, speeds in cm/s and
accelerations in cm/s², positive outwards. The dual mass is half the
sum of the two neighbouring gas masses. Each stage records the old,
new and evaluation masses separately. The BDF2 old state is the
extrapolated conservative history, not the beginning of the step.

## What the residual measures

For stage duration h and evaluation mass M, let p denote the product
of dual mass and velocity. The diagnostic records all five signed
accelerations from the momentum equation. At a solver stage the
reported excess is

    excess_accel = sum(a) − (p_new − p_old) / (M h).

A profile evaluates the same equation with no time increment. Only
in that case can the diagnostic net be interpreted directly as the
total acceleration. The line source enters the energy equation and
does not appear in this momentum equation.

The independent check combines stage forces with weights 1/√2 and
1 − 1/√2. It divides by the final dual mass to compare against
the [step mean](README.md) inferred from consecutive checkpoints.
It reports the measured discrepancy, the similarly weighted residual
and the difference between the two. Only the consistency of the
arithmetic is checked against floating-point roundoff. A small
accounting error is possible even for a large physical residual.

## Checks on fixed states

At each first-law checkpoint from 280 through 303, use the same state
for all three arguments. This exercises the extraction of the two
stage rows independently of the nonlinear solve. At all 24 checkpoints
the five individual accelerations in both rows match the archived
profile after Float32 rounding. New dual masses and velocities agree
with the checkpoint reconstruction. The BDF2 old velocity differs by
one Float64 spacing at 292, 297, 299, 302 and 303. Multiplying by dual
mass and dividing back to recover velocity explains all five differences.
The check uses the actual order of operations.

Use the original 341bbab project ADIABAT, the verified TRIAL from
the [acoustic comparison](README.md) and an empty OUT directory.
Run the commands from the checkout containing this document. The
fixed-state test does not advance a solution.

```sh
set -e
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$ADIABAT" -e '
include("scripts/refine_cloud_step.jl")
function probe(dir, out)
    _,cfg,bc = Experiment.restore(dir)
    for k in 280:303
        st,c = load_checkpoint(joinpath(dir,"ck",@sprintf("ck_%09d.h5",k)))
        @assert c==cfg && st.step==k
        L = Experiment.check_layout(st,cfg)
        b = convection_budget(st,st,st,cfg,bc,L,st.dt)
        for row in (b.tr, b.endpt)
            Experiment.append_row(out,(;step=k,row...))
        end
    end
end
probe(ARGS...)' "$TRIAL" "$OUT/fixed.csv"
PYTHONPATH=scripts:test python3 -B - "$OUT/fixed.csv" "$TRIAL" <<'PY'
from check_cloud_momentum import records, balance, snapshot, dual_mass, FORCES
from pathlib import Path
import struct, sys
file, run = map(Path, sys.argv[1:])
rows = records(file)
solver = {int(r["step"]):r for r in records(run/"solver.csv")}
assert len(rows) == 48
for i, row in enumerate(rows):
    k = 280+i//2
    assert int(row.pop("step")) == k
    terms = {key:float(x) for key,x in row.items()}
    if i%2:
        balance(first, terms, float(solver[k]["dt_s"]))
    else:
        first = terms
    s = snapshot(run,k)
    for key in FORCES:
        assert struct.pack("<f",terms[key]) == struct.pack("<f",s.frame["mom_"+key][0])
    assert terms["old_g"] == terms["new_g"] == dual_mass(s.state)
    assert terms["new_u"] == s.state["u"][1]
PY
python3 -B -m unittest test/test_cloud_momentum.py
```

## Evolving stages

Use the same numerical runtime as the simulation, including Julia
1.12.6 and one BLAS thread. TABLES points to the original line data.
Each replay must reproduce the full accepted checkpoint exactly.
The fixed-state results above cannot substitute for this test.

```sh
set -e
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$ADIABAT" -e '
include("scripts/refine_cloud_step.jl")
tables = Experiment.H2Inputs.load(ARGS[1])
for k in (282,283,281)
    refine_cloud_step(tables, ARGS[2], joinpath(ARGS[3],string(k)), k, [1]; convection=true)
end' "$TABLES" "$TRIAL" "$OUT"
python3 -B test/check_cloud_momentum.py "$TRIAL" "$OUT/281" "$OUT/282" "$OUT/283" > "$OUT/balance.csv"
```
