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
in that case does the diagnostic net give the instantaneous momentum
rate divided by the dual mass. For a fixed face, subtract u (dM/dt) / M
to obtain the [velocity derivative](radiation/cloud/combined/core/).
The line source enters the energy equation and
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

## What happens at steps 281–283

The [three local replays](momentum/resolution.csv) reproduced all
three checkpoints exactly, including the retries at 281. The
[stage records](momentum/momentum.csv) expose two separate effects.
The force reverses within the step at 281 and 282. The first stage
also leaves a significant residual at 281.

| Step | First stage | End | Mean force | Momentum change | Force minus change |
|---:|---:|---:|---:|---:|---:|
| 281 | +4.64236e−7 | −3.49714e−7 | +2.26542e−7 | +2.23736e−7 | +2.80592e−9 |
| 282 | +4.91979e−7 | −3.92268e−9 | +3.47653e−7 | +3.47653e−7 | −4.30441e−15 |
| 283 | +6.33845e−7 | +3.49335e−7 | +5.52437e−7 | +5.52437e−7 | +2.07271e−14 |

All values are in cm s⁻². Each stage uses its own evaluation mass.
The [integrated quantities](momentum/balance.csv) use the final
dual mass. The excess at 281 is 1.254% of the measured change.
Its first-stage residual is +3.960e−9 cm s⁻² and its endpoint residual
is −4.446e−14 cm s⁻². The weighted sum explains the discrepancy to
1.1e−22 cm s⁻² or better in all three rows. This tests the arithmetic
independently of whether the nonlinear error is acceptable.

Over step 281 the discrepancy corresponds to 0.00467 cm/s. This
is only 7.58e−9 of the [central sound speed](acoustics.csv), while
the actual change of momentum per final mass is 0.373 cm/s. The
Newton velocity scale uses at least the face sound speed. The
momentum residual is normalized by a row maximum of the scaled
Jacobian. Neither scale directly tests error relative to the small
net momentum change. The stage data alone do not identify the
active convergence test. No tolerance was adjusted.

The [H₂ budget](momentum/transport.csv) also shows a larger
abundance closure error at 281, 6.29e−11 versus less than 4e−19
at 282 and 283. Each step used one interval. The [solver
records](momentum/substeps.csv) include compilation and pauses for
other tests. Use the original history for performance.

To rebuild the combined records after the commands above, run

```sh
for k in 281 282 283
do
  python3 -B test/check_cloud_convection.py "$OUT/$k" --run "$TRIAL" > "$OUT/$k/transport.csv"
done
for name in momentum substeps resolution convection transport
do
  awk 'FNR>1 || NR==1' "$OUT/281/$name.csv" "$OUT/282/$name.csv" "$OUT/283/$name.csv" > "$OUT/$name.csv"
done
(cd "$OUT" && shasum -a 256 281/bins-1.h5 282/bins-1.h5 283/bins-1.h5) > "$OUT/bins.sha256"
```

## Isolate nonlinear convergence

The first stage is an Eulerian solve from the initial state at
γ times the accepted duration. Test it directly, without rerunning
earlier rejected proposals. Start at the original nonlinear tolerance
and tighten by two successive decades to test sensitivity. Keep the
H₂ coupling criterion, physics, mesh and timestep fixed. These are
local diagnostics. The standalone solve does not advance the cloud.

```sh
set -e
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$ADIABAT" \
  scripts/cloud_midpoint.jl "$TABLES" "$TRIAL" "$HERE/../adiabat/prefix.sha256" \
  "$PROBE" 281 1e-7 1e-8
python3 -B - "$HERE/momentum/momentum.csv" "$PROBE/momentum.csv" <<'PY'
import csv, sys
ref,trial = (next(csv.DictReader(open(p))) for p in sys.argv[1:])
assert ref["point"] == "midpoint" and trial["tol"] == "1.0e-6"
assert ref["step"] == trial["step"] == "281"
for key in list(ref)[list(ref).index("old_g"):]:
    assert ref[key] == trial[key], key
PY
```

HERE contains this file and PROBE must be a new directory. Only use
the isolated solve to interpret the original after this comparison
passes. The saved row scale is the maximum from the last Jacobian
assembly. Reuse can make its evaluation state differ from the final
iterate. The normalized value divides the absolute residual in dyn
by this scale. The velocity row carries unit weight. The returned
nonlinear norm covers all rows. Failed trials appear in solves.csv
only.

### Fixed-duration result at 281

At the original tolerance, all 11 original first-face measurements
match the [isolated solve](momentum/isolated.csv) exactly, including
the signed residual. The Jacobian scale is 1.64121e16 dyn. The raw
momentum residual has magnitude 5.01464e5 dyn. After normalization it
is 3.05546e−11. The returned norm over all rows is 9.67008e−8,
over 3,000 times larger. The face that showed a 1.25% momentum
discrepancy did not set that norm.

| Newton tolerance | Converged | Iterations | Cauchy steps | GMRES iterations | Returned norm |
|---:|:---:|---:|---:|---:|---:|
| 1e−6 | yes | 3 | 1 | 76 | 9.670083764e−8 |
| 1e−7 | no | 25 | 23 | 831 | 9.670083765e−8 |
| 1e−8 | no | 25 | 23 | 831 | 9.670083765e−8 |

Both [tighter solves](momentum/solves.csv) exhausted the same
iteration budget with a final dimensionless correction of 2.50e−16.
Neither produced an accepted stage. Their identical iteration counts
and residuals give no estimate of the error in a converged tighter
solution. Tightening the global tolerance alone fails this fixed-time
test. Keep the original settings for the control.

The diagnostic also records the largest scaled row for each equation
in merit.csv. The initial column group uses the last Newton iteration's
starting residual and cached merit factors. The trial group uses the
last trial residual with weights from the returned state. These can
represent different iterates, particularly when a line search fails.
Compare each maximum with the returned norm before assigning a limiting
equation. The comparison never changes a solver decision.

## Which equation limits the last iteration?

The [recorded maxima](momentum/merit.csv) identify shell 1, species
2 (H₂) at the returned trial in all three solves. The 1e−6 case
starts the last iteration with radiation group 2 at 1.29215e−7.
That row drops to 8.50388e−8 and the H₂ equation stays at
9.67008e−8. Both tighter solves have the H₂ row at the same maximum
to nine significant digits, at both the beginning and the trial
of the final iteration. This row is unmasked. The tighter solves
take many Cauchy steps. The rescue path can require a residual
below half the nominal tolerance, so a norm below 1e−7 alone
does not establish convergence at 1e−7.

For the accepted stage we can reconstruct this equation directly
from the [full replay](momentum/convection.csv). The conserved
quantity is gas mass times the fraction of hydrogen nuclei in
molecules. Its derivative is −45.3900 g/s. Advection, mixing and
chemistry supply −2.44713, +6,964.40511 and −7,007.35331 g/s.
The residual is +0.00534465 g/s, 0.0118% of the derivative. This is
a tracer budget in gas mass units. With the TR-BDF2 quadrature weight
the first-stage residual contributes 6,294.10186 g of the measured
6,294.10187 g [step discrepancy](momentum/transport.csv). This
identifies the equation left out of balance. It does not establish
the cause of the stagnation or the accuracy of the chemical rates.

The extended probe reproduced the original iteration counts, norms
and isolated momentum table byte for byte. Run after the probe above
using the original fixed volume to infer the first-stage mass.

```sh
cmp "$HERE/momentum/solves.csv" "$PROBE/solves.csv"
cmp "$HERE/momentum/isolated.csv" "$PROBE/momentum.csv"
cmp "$HERE/momentum/merit.csv" "$PROBE/merit.csv"
python3 -B - "$HERE/momentum" <<'PY'
import csv, math, sys
from pathlib import Path
def rows(name):
    with (Path(sys.argv[1]) / (name+".csv")).open() as f:
        return list(csv.DictReader(f))
r = {key:float(value) for key,value in rows("convection")[0].items()}
assert r["step"] == 281
m = r["initial_g"]
ms = m*(r["stage_rho"]/r["initial_rho"])
h = (2-math.sqrt(2))*r["dt_used"]
rate = (ms*r["stage_x"]-m*r["initial_x"])/h
R = rate-r["tr_in_g_s"]*r["tr_face_x"]-r["tr_mix_g_s"]-r["tr_chem_g_s"]
for tol in ("1.0e-6","1.0e-7","1.0e-8"):
    peak = max((q for q in rows("merit") if q["tol"]==tol and q["point"]=="trial"),
               key=lambda q:float(q["normalized"]))
    assert (peak["block"],peak["field"],peak["masked"]) == ("1","chem_2","false")
    assert peak["normalized"] == peak["trueres"]
    if tol=="1.0e-6":
        assert R == float(peak["residual"])
print(rate,R,R*r["dt_used"]/math.sqrt(2),rows("transport")[0]["tracer_gap_g"])
PY
```
