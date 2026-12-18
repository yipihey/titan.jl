# A first central reversal in the diagnostic collapse

The [molecular ion test](ions/README.md) finds that the trace H₂⁺
assumption breaks down. Restoring particle accounting offline changes
the sign of the instantaneous velocity rate at the first face. This
limits the physical interpretation of the [timestep study](turn/README.md).

The [adaptive continuation](leg/steps.csv) restarts at 278 and repeats
[279](equality-279.csv) and [280](equality-280.csv) with matching
decoded states, clock and angular history. It uses the same solver
and tolerances as the [previous leg](../early280/README.md). It
also supplies the reference at the [thermal trial's final time](../early280/hot/README.md#comparing-equal-elapsed-time).
These checkpoints are for numerical analysis. They extend beyond
the published replay and the validated domain of the shielding fit.

## What controls the steps

The [LW exposure and energy check](dose/README.md) compares direct
chemical sensitivity with gas energy, timestep refinement and a strong
incident perturbation.

The [full-step audit](weak.csv) from 235 through 292 has 70 distinct
completed estimates. Excluding LW from both the individual bands
and the redundant maximum changes none of them. The peak LW score
is 3.66 × 10⁻⁷ against 1.2. Pure relative precision on LW would
reject at least 42 of 58 accepted steps. The saved shell is the
one maximizing the actual score, so the alternative count is a
lower bound. The last twelve steps have no retries. H₂ in shell 14
sets ten steps and temperature there sets two. Its [H₂ fraction](checked/collapse.csv)
falls from 0.410 to 0.188 between 288 and 292.

The [first-stage audit](checked/lw-midpoints.csv) covers all 15
attempts in this leg. It includes the retry at 280 before a full
estimate existed. Group 3 has zero positive remainder in all shells.
Group 5 still contributes 0.00243 at 284, below the 0.005 limit.
The [per-stage check](checked/guard.csv) uses the actual converged
rows. Neither audit measures Newton cost.

In [endpoint tests](probe/response.csv) over 281–292, scaling LW
energies and fluxes by 1 ± 0.005 changes the direct chemical
exposure by at most 2.62 × 10⁻⁸. The exposure is the absolute
rate difference times the last step divided by molecular number
density, with material and shielding held fixed. Using the prior
field gives at most 6.43 × 10⁻⁷. These are local sensitivities
within the current model. They do not bound accumulated error.

At 292 even replacing just the central LW energy with its thermal
value changes [stored energy](probe/central.csv) by 5.77 × 10⁻¹⁹
of ρ cₛ². The step spans 4.09 × 10¹⁷ absorption times, giving a
[frozen heating response](probe/thermal.csv) of 0.236 on that
scale. This product is a conditioning diagnostic. The coupled
gas and radiation relax during the step. Keep their exchange
implicit. Any approximate LW solve must control the errors of the
remaining corrections in molecular abundance, energy and momentum,
retain transport and flux constraints and recover the full solution
when illumination becomes important.

## Force check and limits

The [first eleven faces](support/faces.csv) change from inward to
outward motion between 291 and 292. Face 12 still moves inward at
1.25 km s⁻¹. The [first face](support/summary.csv) changes from
−445 to +1082 cm s⁻¹. At 292 pressure acceleration is 1.01145
times the magnitude of gravity. The instantaneous velocity rate is
+0.5884 cm s⁻². Its two-endpoint mean is +0.6138 versus +0.6146
from the velocity difference over the step. All 1,386 interior
face budgets were checked. The inward homologous transport estimate
is left blank after reversal because the upwind stencil changes.
The signed density timescale is negative for expansion.

The central density decreases from 0.088340 to 0.088238 g cm⁻³
and temperature from 51,895 to 51,864 K. Time and space refinement
are needed to test the reversal. These data do not demonstrate
a settled protostar. The inner 13 shells at 292 exceed the
[shielding fit's temperature range](range/coverage.csv) with up to
0.0349 of hydrogen nuclei in H₂. The direct LW molecular energy
exchange is still missing. Gas and continuum terms of roughly
7.73 × 10³⁸ erg nearly cancel in the [combined energy budget](checked/closure.csv).
The small remainder cannot validate individual energy exchanges.

Steps 281–292 advance 44,179.52 s in 308.63 s of [warmed timers](leg/cost.csv)
with 9.41 GB cumulative allocations and 6.61 GB peak process RSS
including startup. One thread performed [4,713 sweeps](leg/work.csv)
in 1,571 transport calls. The [angular history](checked/history.csv)
ends with 920,546 pieces in 398 slabs.

## Reproduction

The leg and the two step refinements in `turn` use the same
[compressed stage tables](../early280/hot/README.md#reproduction)
as the earlier trials. The commands below read them directly.

Use the [previous setup](../early280/README.md#reproduction)
including the creation of `$OUT/to262`. Use the same single-thread
command, inputs and fresh output paths. Rerun the integration in
a separate directory. Use archived HDF5 files for container hashes.

```bash
v="$p/early280/leg"
d="$p/early292"
z="$d/leg"
base="$v/checkpoint-278"
a="$OUT/series292"
b="$OUT/verify292"
"${j[@]}" -L scripts/mixed_energy_observer.jl -L scripts/observe_hot_stages.jl \
    scripts/observed/ir_mixed_trial.jl "${inputs[@]}" "$base" 292 "$OUT/repeat292"
for n in 279 280
do
    python3 -B test/check_ir_restart.py "$v" "$z" "$n" "$OUT/equality-$n.csv"
    cmp "$d/equality-$n.csv" "$OUT/equality-$n.csv"
done
python3 -B scripts/stream_series.py "$OUT/to262" "$v" "$p/early264/leg/checkpoint-262" 278 "$OUT/to278"
python3 -B scripts/stream_series.py "$OUT/to278" "$z" "$base" 292 "$a"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$a" 200 292 "$b"
python3 -B test/check_ir_restart.py --errors "$z" 292 "$b/errors.csv"
python3 -B test/check_stream_closure.py --mixed "$a" "$z" "$b/closure.csv" --shells "$b/shells.csv"
python3 -B test/check_ir_stiff_exchange.py "$a" "$b" "$b/stiff.csv"
python3 -B test/check_ir_integrated.py "$z" "$b" "$v" "$b/integral.csv"
"${j[@]}" test/check_ir_mixed_history.jl "$r/through200" "$a" 200 292 "$b/history.csv"
python3 -B test/check_hot_stages.py "$v" "$z" "$b" "$b/lw-midpoints.csv"
python3 -B test/verification_csv.py "$d/checked" "$b"
python3 -B test/check_lw_control.py --study "$OUT/weak292.csv" \
    "$p/early254/leg" "$p/early260/leg" "$p/early264/leg" "$v" "$z"
cmp "$d/weak.csv" "$OUT/weak292.csv"
python3 -B test/check_lw_control.py 200 "$z" "$OUT/range292"
diff -r "$d/range" "$OUT/range292"
"${j[@]}" test/check_lw_exchange.jl "${inputs[@]}" "$a" "$OUT/probe292" 200 279 292 "$OUT/range292/coverage.csv"
diff -r "$d/probe" "$OUT/probe292"
"${j[@]}" scripts/mixed_support.jl "${inputs[@]}" "$z" "$OUT/support292" 200 279 292
python3 -B test/check_mixed_support.py 200 "$z" "$OUT/support292" "$Y/boundary.toml" "$OUT/support292/summary.csv"
diff -r "$d/support" "$OUT/support292"
```
