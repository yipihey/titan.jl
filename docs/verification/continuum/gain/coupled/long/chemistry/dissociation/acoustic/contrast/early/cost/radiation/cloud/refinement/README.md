# Net cooling despite a heating endpoint

In [the donor cloud](../) the largest absolute change in log density
at step 222 occurs in shell 4. Its outer radius is 4.3493e9 cm.
The solver accepted 4.190116324657544e9 s in one TR-BDF2 step.
Evaluating the convective enthalpy flux at the final state alone
gives the opposite sign from the integrated transfer. Temporal
refinement confirms net cooling but still changes its magnitude
by 7.0% from four to eight steps and 2.68% from 16 to 32 steps.

| Steps | Heat in shell 4 (erg) | Endpoint estimate (erg) | Final T in shell 4 (K) | Largest relative temperature difference from previous row |
|---:|---:|---:|---:|---:|
| 1 | −8.8311e20 | +5.2140e20 | 168.1571 | — |
| 2 | −8.3518e20 | −4.1655e20 | 168.2980 | 0.773% |
| 4 | −7.7795e20 | −7.7624e20 | 168.4746 | 0.295% |
| 8 | −7.2349e20 | −7.7481e20 | 168.6434 | 0.100% |
| 16 | −6.8934e20 | −7.2635e20 | 168.7494 | 0.0629% |
| 32 | −6.7089e20 | −6.9186e20 | 168.8068 | 0.0340% |

Each experiment starts at the same checkpoint 221, with the same
boundary, initial H₂ populations, controller and line tables.
The one-step solve reproduced checkpoint 222 exactly. All subdivisions
reached the same stored time without retries. The [first replay](substeps.csv)
and [second replay](fine/substeps.csv) record their actual durations. The original duration differs by 0.001294 s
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

## Which face carries the heat?

The [face integrals](fine/faces.csv) give each of the 100 shells at
six resolutions. The two measurements of each shared face agree.
At 32 steps, 7.17e18 erg enters shell 4 at its inner face and
6.78e20 erg leaves at its outer face. The one-step values are
3.20e20 and 1.20e21 erg respectively. Both terms change substantially.
Their difference hides some of this sensitivity. The one-step cooling
magnitude is 31.6% larger than at 32 steps.

The time dependence differs between neighbouring faces. At 32 steps
the second half accounts for 88.26% of the outward energy through
face 4 (the outer face of shell 4) and 42.07% through face 5. At
16 steps the respective fractions are 88.08% and 42.52%. These
fractions use signed integrals. Each half ends on a bin boundary.
The one-step row leaves the second half blank.

At both [8 to 16](fine/8-16.csv) and [16 to 32](fine/16-32.csv)
the largest fractional temperature and density changes occur in
shell 4. Both changes fall below 0.034% on the last doubling. The
smaller change in temperature compared with the heat integral
shows why checking the final thermal profile alone would miss
a transport error. These are differences between numerical solutions.
They do not bound the error relative to a continuum solution.

The second replay repeated the one-step calculation, then used
16 and 32 steps. The 16-step row in its [resolution table](fine/resolution.csv)
therefore compares against one step. The table above compares adjacent
levels across the two experiments. The [warm solves](fine/cost.csv)
took 135.0 and 217.7 seconds for 16 and 32 steps. The [checksums](fine/outputs.sha256)
identify local artifacts. The two one-step HDF5 files have different
byte hashes, yet h5diff found no differences in their contents or
against the original checkpoint.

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

For the finer levels use a fresh FINE directory. Use h5diff without
a tolerance. Compare the physical results independently of timing
and HDF5 file metadata.

```sh
set -e
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project="$SOLVER" \
  scripts/refine_cloud_step.jl "$TABLES" "$RUN" "$FINE" 222 1 16 32 --shells
h5diff "$OUT/bins-1.h5" "$FINE/bins-1.h5"
h5diff "$RUN/ck/ck_000000222.h5" "$FINE/bins-1.h5"
python3 -B scripts/refinement_heat.py "$RUN" "$FINE" > "$FINE/transport.csv"
python3 -B scripts/refinement_cost.py "$RUN" "$FINE" > "$FINE/cost.csv"
python3 -B scripts/refinement_faces.py "$RUN" "$OUT" "$FINE" > "$FINE/faces.csv"
python3 -B scripts/compare_cloud_states.py "$OUT/bins-8.h5" "$FINE/bins-16.h5" > "$FINE/8-16.csv"
python3 -B scripts/compare_cloud_states.py "$FINE/bins-16.h5" "$FINE/bins-32.h5" > "$FINE/16-32.csv"
for file in resolution faces 8-16 16-32
do
  cmp "$HERE/fine/$file.csv" "$FINE/$file.csv"
done
prefix="$HERE/../donor/prefix.sha256"
bin/titan explore "$RUN" --heat-replay "$RUN" "$prefix" "$OUT" --heat-replay "$RUN" "$prefix" "$FINE"
```

In another shell, set URL to the printed address including its trailing
slash. These tests require Playwright and Chromium. Use a saved run
for the simulated version conflicts so real updates cannot intervene.

```sh
node test/explorer_heat.cjs "${URL}?run=run1" "$HERE/fine/faces.csv"
node test/explorer_conflict.cjs "${URL}?run=run1"
```

The phone and desktop checks each compared 8,400 exported values
in 600 rows. The public viewer also reproduced 279 saved profiles
and the associated H₂ and solver histories through step 278.
