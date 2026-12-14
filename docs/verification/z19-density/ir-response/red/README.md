# The pressure impulse at the red startup peak

Run 55 continues the [red dotted initialization](../../../red/startup/README.md)
from step 27. The fastest outward face in the first 15,000 yr
is 119 at step 39, 0.002237 pc from the centre. Follow this **fixed
face** from steps 36 to 41, including the return to infall.
The five independent single-step replays all recovered their
original accepted endpoints, including the radiation history.

The [momentum budget](impulse.csv) uses the actual TR-BDF2 stages,
outward positive. The table converts each impulse into m/s by
dividing by the final dual mass. Pressure includes material and
turbulent pressure. Gravity includes the static halo. Direct
radiation force and artificial viscosity are separate. The mass
correction is the initial velocity times the decrease of dual mass
divided by final dual mass. It is needed because the grid is Eulerian.

| Step | Final velocity | Change | Pressure | Gravity | Advection | Viscosity | Mass correction |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 37 | −13.84 | +22.25 | +23.03 | −0.86 | −0.57 | +0.001 | +0.66 |
| 38 | +8.82 | +22.66 | +23.36 | −0.71 | −0.05 | −0.012 | +0.06 |
| 39 | +21.25 | +12.43 | +13.33 | −0.85 | −0.13 | 0 | +0.07 |
| 40 | +5.53 | −15.72 | −14.51 | −1.25 | −0.27 | 0 | +0.30 |
| 41 | −25.37 | −30.90 | −29.30 | −1.20 | −0.32 | −0.005 | −0.07 |

Direct radiation contributes less than 9e−14 m/s per step.
The largest absolute stage residual integrated over a single step
is below 1.7e−12 m/s. The change of pressure gradient drives both
the initial reversal from −36.09 m/s and the subsequent return
to infall. This is a local force decomposition. It does not isolate
the earlier causes of the pressure gradient, which can include
remapping, compression, chemistry and radiative losses.

**The convective heat flow has the troubling sign even during
startup.** Every nonzero transfer across this face (9 of 10
stages) points toward hotter gas. The peak velocity snapshot alone
misses the nonzero transfer at the preceding midpoint. Nevertheless,
the net convective heat in either neighboring shell is at most
2.42e−5 of its thermal scale in any one step. For comparison,
in [Run 58 step 69](../../nested199/pulse/enthalpy/exchange.csv),
shell 139 loses 1.269e40 erg to convection, **20.51%** of the
same scale (6.186e40 erg for 7.194e30 g at 104.24 K).
The steps have different durations and initial conditions.
The comparison measures the size of the exchange during each
accepted interval and does not compare rates. The pressure impulse
gives no reason to impose a floor on Γ₁ or damp the velocity.
For comparisons between histories, preserve every accepted sample
and use the same physical time window.

For `impulse.csv`, the velocity columns are cm/s, mass is g,
duration is s and the remaining physical terms are cm/s². The
last row integrates all five momentum changes and divides by
the final dual mass and total duration. Summing the individually
normalized contributions would use a different mass at each step.
`absolute_residual` uses the absolute values before combining the
stages. `accounting_error` is the difference between the reconstructed
and measured velocity change per second, including that signed
solver residual and the mass correction.

In [the heat table](heat.csv), `tr` denotes the midpoint of
the trapezoidal substep and `end` the final BDF state. Powers are
erg/s and the signed energy crossing the face uses the two
TR-BDF2 weights, 1/√2 and 1 − 1/√2. The [shell table](shells.csv)
uses energy through **both** bounding faces, positive into the
shell. Its reference scale is initial shell mass times k_B T / m_H.
This reference scale omits the composition dependence of the EOS.

The first timed solve including compilation took 361.6 s and
allocated 32.96 GB cumulatively. The following four took 21.0–23.5 s
each and allocated 0.42–0.55 GB per step. These are cumulative
allocations and do not measure peak memory. The step durations
cover about 3,800 yr in total.

## How to reproduce the impulse

Use the [IR study environment](../README.md) from the verification
worktree. `PARENT` is Run 54 and `RED` is Run 55. The Julia solver
and both clouds are at `0757d84e`. Only the original simulation
directories are read. The intermediate TR states have no accepted
clock. Never continue a calculation from them.

```bash
"${j[@]}" --project="$RED_SOLVER" -e 'include("scripts/refine_cloud_step.jl")
include("scripts/verified_cloud.jl")
lit,root,pin,out=ARGS
verify_cloud_inputs(root,pin,36:41)
tables=replay_tables(lit,root)
mkdir(out)
for step in 37:41
    refine_cloud_step(tables,root,joinpath(out,string(step)),step,[1];
                      shells=true,momentum_face=119,save_stage=true)
end
verify_cloud_inputs(root,pin,36:41)' "$TABLES" "$RED" "$redpin" "$OUT/stages"
python3 -B test/check_red_impulse.py "$PARENT" "$RED" "$redpin" "$OUT/stages" "$OUT/budget" 37 41
cmp "$OUT/budget/impulse.csv" "$q/red/impulse.csv"
cmp "$OUT/budget/heat.csv" "$q/red/heat.csv"
cmp "$OUT/budget/shells.csv" "$q/red/shells.csv"
PYTHONPATH=scripts python3 -B - "$FINE" "$f/enthalpy/exchange.csv" <<'PY'
import csv, sys
from pathlib import Path
from cloud_enthalpy import snapshot, M_H, K_BOLTZ
s = snapshot(Path(sys.argv[1]),68)
with open(sys.argv[2]) as stream:
    row, = (r for r in csv.DictReader(stream)
            if (r["step"],r["shell"],r["bins"])==("69","139","1"))
scale = s.mass[138]*s.state["T"][138]*K_BOLTZ/M_H
print(scale,float(row["net_convection_erg"])/scale)
PY
```

The Julia replay requires equality with all saved state fields
at the end of every step. The [independent audit](../../../../../test/check_red_impulse.py)
checks the parent join at 27, the checkpoint hashes, the two-part
clock and mass and velocity at each interval boundary. It checks
the momentum and heat decompositions at the accepted stages and
the stored endpoint values to Float32 precision.
