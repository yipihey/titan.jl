# Net cooling despite a heating endpoint

In [the donor cloud](../) the largest absolute change in log density
at step 222 occurs in shell 4. Its outer radius is 4.3493e9 cm.
The solver accepted 4.190116324657544e9 s in one TR-BDF2 step.
Evaluating the convective enthalpy flux at the final state alone
gives the opposite sign from the integrated transfer. Temporal
refinement confirms net cooling but still changes its magnitude
by 7.0% on the last doubling.

| Steps | Heat in shell 4 (erg) | Endpoint estimate (erg) | Final T in shell 4 (K) | Largest relative temperature difference from previous row |
|---:|---:|---:|---:|---:|
| 1 | −8.8311e20 | +5.2140e20 | 168.1571 | — |
| 2 | −8.3518e20 | −4.1655e20 | 168.2980 | 0.773% |
| 4 | −7.7795e20 | −7.7624e20 | 168.4746 | 0.295% |
| 8 | −7.2349e20 | −7.7481e20 | 168.6434 | 0.100% |

Each experiment starts at the same checkpoint 221, with the same
boundary, initial H₂ populations, controller and line tables.
The one-step solve reproduced checkpoint 222 exactly. All subdivisions
reached the same stored time without retries. The [substeps](substeps.csv)
record their actual durations. The original duration differs by 0.001294 s
from the difference of the two stored times, which have spacing 0.015625 s.
The independent calculation uses the duration of each accepted step.

## Meaning of the measurement

Both stages record the inner and outer convective luminosities in erg/s,
positive outwards. Subtract the outer power from the inner power for
each shell. Multiply by the accepted duration and weight the first
stage by 1/√2 and the second by 1−1/√2. The [transport table](transport.csv)
sums over the physical interval. Gross transfer sums the absolute
stage contributions. The endpoint estimate uses the final power of
each substep over that entire substep. Other terms in the energy
equation include compression, advection, radiation and turbulent
energy exchange. These fluxes alone cannot explain the temperature
change.

The [shell records](shells.csv) cover 1,500 shell intervals. Every
shared face has the same power in both neighbours, with zero boundary
flux. The Python check verifies the two-stage integral with independently
expressed weights, connects the shell states across each subdivision,
and compares the final profiles with HDF5. The original 100 endpoint
heating rates reproduce the saved Float32 explorer fields. At the
original endpoint shell 4 gains 0.06445 erg g⁻¹ s⁻¹. Integrated over
the step, the mean rate per gram of final mass is −0.10917 erg g⁻¹ s⁻¹.

The one-step cooling magnitude exceeds the eight-step value by 22.1%.
The [largest gas temperature differences](resolution.csv) shrink
but the heat differences do not yet exhibit a stable convergence order.
No level is taken as the physical solution. The [costs](cost.csv)
include a cold 359 s first solve. The other three levels took 27.6,
49.7 and 72.0 solver seconds. Allocation counts include temporary
storage and compilation. Diagnostic reconstruction is outside the
timed solves. The [hashes](outputs.sha256) identify the local output
files used in this check.

## Repeat

Use the original donor RUN, solver checkout SOLVER at 2596df8, H₂
TABLES, Julia 1.12.6, h5dump and Python 3.12. HERE is this directory.
Run from the analysis checkout. OUT must be new.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_GC_THREADS=1
python3 -B scripts/cloud_prefix.py --at-least "$RUN" 222 "$HERE/../donor"
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project="$SOLVER" \
  scripts/refine_cloud_step.jl "$TABLES" "$RUN" "$OUT" 222 1 2 4 8 --shells
python3 -B scripts/refinement_heat.py "$RUN" "$OUT" > "$OUT/transport.csv"
python3 -B scripts/refinement_cost.py "$RUN" "$OUT" > "$OUT/cost.csv"
for file in resolution convection momentum shells transport
do
  cmp "$HERE/$file.csv" "$OUT/$file.csv"
done
```

Keep these replays separate from the continuously advancing run.
