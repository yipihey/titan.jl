# The inner three shells during the remapping wave

This is an early diagnostic of the red dotted ABN02 reconstruction.
[Run 55](transient.md#continuation) advances the exact Run 54 state with
the same solver and enabled physics. The times below start at the red
profile. The [continuation record](continued/prefix.sha256) covers the
shared step 27 and the next 20 steps. It ends at 23,751 yr. The
[original instability](../../red/density/settling/README.md) became
large much later, so this interval cannot establish long-term stability.

## Infall and outward motion coexist

In the [joined history](continued/core.csv), the fastest sampled
outward face moves at 21.25 m/s at 13,676 yr. The largest outward
shell Mach number inside the original plateau is 0.01242, at the
same time. Throughout these samples, velocity at the fixed plateau
edge (0.00906715 pc) remains negative and all positive shell-mean
velocities occur inside it. Interior gas mass grows from 0.08542 to
0.10991 M☉. The wave is retained. The [grid comparison](../../red/density/space/wave/README.md)
shows why precise amplitudes and phases need further resolution checks.

At the last sample shell 190 carries 5.954% of positive H₂ line
losses. The largest share over all samples is 6.451% at initialization.
These figures exclude heating. They cannot establish energy closure.
The maximum reported turbulent to gas pressure ratio over the history
is 4.26 × 10⁻¹¹. Low pressure alone says little about convective heat
transport in the tiny inner shells.

## Is shell 2 separating from its neighbours?

Measure both differences directly from the checkpoint. The maximum
absolute T₁ − T₂ is 1.63 × 10⁻¹⁰ K and the maximum absolute T₃ − T₂
is 2.48 × 10⁻¹⁰ K. The largest relative jump in group 1 energy
density across either adjacent face is 4.17 × 10⁻¹⁵. These very small
differences are numerical measurements. No sign is imposed on them.

For context the [older run](continued/control49.csv) samples different
times. The rows on either side of the new endpoint are shown without
interpolation. Several solver changes separate these runs.

| Run, step | Years | T₁ − T₂ (K) | T₃ − T₂ (K) | (E₃ − E₂) / E₂ in IR | Power from 2 to 3 (erg/s) |
|---|---:|---:|---:|---:|---:|
| 49, 45 | 22,710 | +4.07e−7 | +7.06e−7 | −8.22e−6 | +37.6 |
| 55, 47 | 23,751 | −7.28e−11 | +4.30e−11 | +3.77e−15 | unresolved |
| 49, 46 | 24,921 | +9.10e−7 | +1.55e−6 | −1.06e−5 | +70.4 |

Power is convective luminosity inferred from both adjacent shell
means and their heating rates. Each estimate is the mean luminosity
plus or minus half the shell mass times its specific heating. Require
overlap of their Float32 export error intervals and retain the estimate
with the smaller bound. No sample of the new history resolves the sign
at this face. At step 47 the bound is 5.36 × 10⁻¹² erg/s. An unresolved
power must not be interpreted as zero.

## Cost and validation

The [20 additional steps](continued/solver.csv) use 63 H₂ transfers
and 1,197.6 s in the driver including compilation. The sole Newton
retry at step 34 takes the step total to 444.3 s and 3,143 of the
4,226 GMRES iterations. See the [separate retry study](descent.md)
for the cause and an exact replay. The [archived energy ledger](continued/conservation.csv)
reports a cumulative signed imbalance of −8.29e38 erg against
1.532e45 erg escaped in H₂ over steps 28–47. It retains the
[isotropic pressure approximation](transient.md#boundary-work-and-restart).

For solver 0757d84e the smoke and workflow tests passed and all
12,309 solver checks passed. The production suite passed 396 checks
and failed three derivative checks. The initial-cloud group 1 energy
error was 1.58e−6 (limit 1e−6), and group 4 flux error was 1.14e−4
(limit 1e−4). The ionization-front temperature test gave best and
adjacent-pair errors 6.29e−9 and 1.41e−8 (limits 2e−9 and 1e−8).
Keep the original limits. These failures remain open.

## Replay with angular pressure work

Solver 2d6d39ff uses the same outward pressure power as the radiation
equations, summed over groups, outer face minus inner face. The area at
the origin vanishes. With H₂ transfer the accepted balance already visits
the residual at each stage and now carries this scalar too. Without the
line balance, a moving boundary needs an extra residual evaluation per
stage to recover the angular closure. A stationary boundary does no
pressure work. This correction changes reporting only.

Steps 1, 3, 26 and 27 of Run 54 each reproduced the entire accepted
state exactly. The reconstructed pressure powers agree exactly with
both accepted stages. Central radiation rows and per-group projections
match the archived files byte for byte. Changes in stored energy, source
integrals and held and escaped H₂ energy match the original ledger.
The [new ledger](continued/corrected.csv) is separate from the run.
At step 27 the imbalance goes from −1.568e38 to −1.897e38 erg.

The [rounding check](continued/pressure.csv) compares two estimates.
Integrating the pressure differences group by group predicts −3.294797e37
erg at step 27. Subtracting the two reported works gives −3.294678e37
erg. Each stage sums pressure powers near −2.04e39 erg/s before
cancellation against the outer radiation flux. At steps 1 and 3 the
correction is too small to affect this sum. At step 26 the discrepancy
reaches 6,302 spacings of the much smaller net work. Repeating the actual
order of both pressure sums before differencing predicts all four
changes within 0.64 spacings of net work. This measures rounding in the
diagnostic. It does not bound the underlying solution error.

For this check set PRESSURE to a clean checkout of
2d6d39ffdedc48251cac880140915b44064a535e with the Run 54 manifest.
Use the same single-thread environment, TABLES and PARENT as for the
original replay. Use the analysis checkout for the Python comparison.

```sh
set -eu
base=docs/verification/continuum/angular
out=$(mktemp -d)
julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$PRESSURE" \
  "$PRESSURE/scripts/replay_cloud_radiation.jl" --until 1.7134386404043484e11 \
  "$TABLES" "$PARENT" "$base/transient/prefix.sha256" "$out/check" 1 3 26 27
cmp "$out/check/radiation.csv" "$base/transient/radiation.csv"
cmp "$out/check/work.csv" "$base/transient/work.csv"
cmp "$out/check/conservation.csv" "$base/continued/corrected.csv"
python3 -B scripts/cloud_boundary_work.py --ledger "$base/transient" "$out/check" > "$out/check.csv"
cmp "$out/check.csv" "$base/continued/pressure.csv"
```

## Following infrared radiation through the restart

The [angular test](continued/ir/audit.csv) extends through step 62
(76,132 yr). It starts at the original bath. There is no radiation
reset at step 27. The two initial conditions at the join must agree
in every saved field. The SHA-256 identifier now covers both prefix
manifests in order. Apart from this new identifier, the first 27
accepted rows of the audit and every corresponding row of the
[storage test](continued/ir/storage.csv) match the parent study byte
for byte.

At each of the 12,400 shell endpoints the group 1 line source equals
the HD plus atomic contribution. There is no second explicit H₂
line contribution in that term. This check cannot establish accuracy
of the opacities or populations. Use B for the bath energy density.
At step 62 the shell 2 excess in the offline calculation is
3.0000032e−7 B and the HD contribution is 2.9998002e−7 B. The
evolved moment differs from the offline value by −7.37e−13 B and
from the stored angular mean by −7.36e−13 B. Across all shells the
largest absolute storage discrepancy is 3.14e−11 B in shell 14 at
step 58. This has grown since the [parent interval](transient.md).

In 20 of 35 added steps the absolute difference between shell 2 and
the offline calculation exceeds the shift on jointly refining that
calculation in space and time. The largest such absolute difference
is 7.40e−13 B. This offline sweep uses endpoint matter and omits gas
motion. Its refinement does not measure convergence of the coupled run.

Use the original Run 54 solver and run_solver function from the
[comparison procedure](transient.md#reproduce-the-comparison). Set
PARENT and CHILD as below. The original run directories stay separate.
The prefix check validates the parent provenance and solver as well
as comparing the checkpoint with h5diff.

```sh
set -eu
base=docs/verification/continuum/angular
out=$(mktemp -d)
pin="$base/transient/prefix.sha256"
python3 -B scripts/cloud_prefix.py "$PARENT" 27 "$base/transient"
python3 -B scripts/cloud_prefix.py "$CHILD" 62 "$out/record" --parent "$PARENT" --extend
childpin="$out/record/prefix.sha256"
cmp "$childpin" "$base/continued/ir/prefix.sha256"
run_solver -O0 scripts/cloud_angular_storage.jl "$CHILD" "$childpin" 62 "$PARENT" "$pin" > "$out/storage.csv"
run_solver -O0 scripts/cloud_ir_medium.jl "$TABLES" "$CHILD" "$childpin" "$out/gas" 62 "$PARENT" "$pin"
run_solver -O2 scripts/cloud_ir_history.jl "$out/gas/medium.csv" "$out/replay"
python3 -B scripts/cloud_ir_audit.py "$out/replay" "$out/record" \
  --parent "$base/transient" --storage "$out/storage.csv" > "$out/audit.csv"
cmp "$out/storage.csv" "$base/continued/ir/storage.csv"
cmp "$out/audit.csv" "$base/continued/ir/audit.csv"
```

## Reproduce the wave history

Use the [run instructions](transient.md#reproduce-the-comparison)
and the original archives to verify file hashes. Set PARENT to Run 54,
CHILD to Run 55 and OLD to Run 49. Use the analysis checkout. The
parent check compares the state including angular history and controller.
The child record begins at step 27 and includes solver work from step 28.
The combined measurement counts step 27 once.

```sh
set -eu
out=$(mktemp -d)
record=docs/verification/continuum/angular/continued
python3 -B scripts/cloud_prefix.py "$CHILD" 47 "$record" --parent "$PARENT"
python3 -B scripts/red_reversal.py "$PARENT" 47 --core --continuation "$CHILD" > "$out/core.csv"
python3 -B scripts/red_reversal.py "$OLD" 76 --core > "$out/control49.csv"
cmp "$out/core.csv" "$record/core.csv"
cmp "$out/control49.csv" "$record/control49.csv"
```
