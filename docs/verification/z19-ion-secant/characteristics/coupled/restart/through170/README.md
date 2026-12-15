# Run 66 through step 170

The [previous leg](../through160/README.md) ended at checkpoint
160. A fresh process reproduced that step from 159 before reading
the original 160. It compared the step record, state, both stages,
angular digest and source slabs. The [observer](energy) recorded
the signed residuals throughout this leg. No experimental predictor
contributed a state.

## Collapse and three-body formation

The latest [ten steps](leg/steps.csv) advanced 309.37 years to
4.351359 Myr. At the [last endpoint](checked.csv), the central
density was 3.758 × 10⁻¹⁴ g cm⁻³ and the temperature was 801.34 K.
The fraction of hydrogen nuclei in H₂ grew from 0.130 at 160 to
0.239 at 170. The low Mach number mass is a diagnostic of the
flow. No protostar has been identified.

At step 170 the [central net neutral three-body rate](chemistry/centre.csv)
was 0.14831 molecules cm⁻³ s⁻¹ out of 0.14838 net over all
channels. The code reconstructs the forward contribution from H,
H₂ and He using the native abundances and temperature. The net
neutral value agrees with this forward estimate to the precision
of the exported rates here. This checks a cold limit where the
reverse rate is small. It cannot validate detailed balance near
dissociation. The alternate H collider rate in the table is for
sensitivity analysis only.

Multiplying the net neutral rate by the H₂ dissociation energy gives
[28.32 erg g⁻¹ s⁻¹](chemistry/power.csv) at the centre, compared
with 31.07 erg g⁻¹ s⁻¹ in net H₂ line loss. Over the sphere, the
ratio is 0.406. This compares instantaneous terms. Binding energy
already enters the equation of state. The volume integral of the
exported line luminosity divergence reproduced the new endpoint
transfer to within 1.51 × 10⁻⁸ relative on all ten steps.

Step 167 was the largest [chemical increment](chemistry/integrated.csv).
The duration times the magnitude of the net reaction rate divided
by the instantaneous molecular density reached 0.1515 in shell 55
and 0.1367 at the centre. This estimates local reaction exposure.
Advection and changes in the rates during the step also affect the
abundance. The solver's embedded estimate at 167 was 0.245 of
its tolerance. The two numbers measure different quantities.

In a [time refinement test](refinement/README.md), halving this
step changed the H₂ nuclei fraction by up to 0.000126. A second
halving reduced that difference to 0.0000313.

## Radiation and energy

The [signed stage audit](energy/closure.csv) resolves the held gas
residual, fresh H₂ transfer and continuum residual. After replacing
the lab energy estimate with the actual IR boundary flux, the sum
of absolute step defects divided by H₂ escape is 3.28 × 10⁻⁹
during this leg. The largest absolute unexplained remainder divided
by step escape is 1.47 × 10⁻¹¹. Across all 170 steps the first
ratio is 8.06 × 10⁻⁷. The maximum sampled IR depth at step 170
was 1.39 × 10⁻⁷. The optically thick regime remains untested here.

Of [14,401 thin LW faces](lw/summary.csv), the original 20
violations of the necessary flux bound remain. The new leg added
667 faces and no violations. There were [three more first-face
sign disagreements](lw/history.csv) at 162, 164 and 166. At 170
the measured luminosity was +2.88 erg s⁻¹ and the angular solution
required +13.30 erg s⁻¹. Use `?run=run66&view=lw-centre` for this
test and `?run=run66&view=lw-chemistry` for the largest local share
of absolute net H₂ channel rates contributed by LW.

The [independent solver comparison at 168](partition/README.md)
separates the effect of the LW predictor from the change in the
accepted duration. It retains all coupled checks.

The [adaptive LW trial](interval/README.md) covers this entire
309.37-year interval in seven steps. It verifies a separate
restart, reports the effect of the held field on direct H₂ loss,
and compares the resulting profiles at the same two-word clock.

An [independent replay on all ten original durations](schedule/README.md)
used 82.3% fewer GMRES iterations in the retained stages. The
maximum H₂ fraction difference over all shells and steps was
4.77 × 10⁻¹³. The three LW first-face sign discrepancies vanished.

## Work and storage

[Accepted attempts](leg/steps.csv) used 600 Newton iterations.
All attempts used 26,660 GMRES iterations and 32,414 IR calls.
Of those GMRES iterations, 19,507 belong to the [retained
stages](leg/stages.csv). The other 7,153 occurred on steps 161,
168 and 170 with a Newton retry at each. There were no time-error
retries. The [restart records](leg/restart.csv) show 119 H₂
transfers and nine reuses.

[Step timers](leg/cost.csv) totalled 2,469 s on one thread. Peak
process RSS was 6.71 GB. The 171-frame [replay](view) uses
2,758,905 compressed profile bytes for 9,918,000 bytes of Float32
data. All ten native restart bundles from this leg are preserved.
Only the [last bundle](checkpoint-170/sha256) is needed to resume
from 170 with the pinned driver and the original inputs.

## Reproduction

To check the saved results in one command from the repository root,
use Python 3.11 or later, Julia with the HDF5 dependency installed,
and the HDF5 command-line utilities on the search path.

```bash
python3 -B test/check_stream_archive.py docs/verification/z19-ion-secant/characteristics/coupled/restart/through170
```

The check unpacks the history into a temporary directory and verifies
the explorer profiles, step clocks, retries, native checkpoints on
this leg, gas and radiation residuals, and chemical exports. It
does not rerun the simulation. To keep intermediate files or repeat
the calculation follow the detailed commands below.

Use the [previous setup](../through160/README.md#reproduction),
including its pinned solver, tables, schedule and single-thread
settings. For the stored archive use an empty output directory.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
v="$r/through170"
prior="$r/through160"
older="$r/through150"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$v/cloud.h5" "$OUT/read170"
"${j[@]}" scripts/pack_ir_coupled.jl boundary "$v/cloud.h5" "$OUT/boundary170.csv"
cmp "$v/boundary.csv" "$OUT/boundary170.csv"
cp "$v/history/"*.csv "$OUT/read170/"
python3 -B test/check_stream_frames.py "$OUT/read170" "$v/view" "$v/lw" "$OUT/summary170.csv"
cmp "$OUT/summary170.csv" "$v/lw/summary.csv"
python3 -B test/check_stream_continuation.py "$OUT/read170" "$v/checked.csv" \
    "$v/lw/faces.csv.gz" "$OUT/cont170"
cmp "$OUT/cont170/history.csv" "$v/lw/history.csv"
cmp "$OUT/cont170/recovery.csv" "$v/recovery.csv"
python3 -B test/check_stream_chemistry.py "$v" "$v" "$OUT/chemistry170"
diff -r "$v/chemistry" "$OUT/chemistry170"
```

To repeat the solve, first regenerate the previous native series
and trace directories. The packed analysis archive lacks the full
set of restart bundles. File metadata, timings and throughput can
vary. Keep the existing leg and the new output separate.

```bash
leg="$OUT/leg170"
series="$OUT/through170"
"${j[@]}" -L scripts/stream_energy_observer.jl scripts/cloud_stream_observe.jl "${inputs[@]}" "$OUT/through160" "$leg" 160 170
for table in steps parent-stages stages; do cmp "$leg/$table.csv" "$v/leg/$table.csv"; done
python3 -B scripts/stream_series.py "$OUT/through160" "$leg" \
    "$OUT/through160/checkpoint-160" 170 "$series"
"${j[@]}" test/check_stream_history.jl "$Y" "$pin" "$OUT/schedule.csv" "$OUT/bundles170.csv" \
    "$leg/checkpoint-161" "$leg/checkpoint-170"
cmp "$v/bundles.csv" "$OUT/bundles170.csv"
"${j[@]}" scripts/cloud_stream_frames.jl "${inputs[@]}" "$series" "$OUT/frames170" 170
cmp "$v/checked.csv" "$OUT/frames170/checked.csv"
"${j[@]}" scripts/pack_ir_coupled.jl pack "$series" "$OUT/series170.h5" ray "$pin" 170
h5diff -q "$v/cloud.h5" "$OUT/series170.h5"
"${j[@]}" scripts/stream_lw.jl "${inputs[@]}" "$series" "$OUT/lw170"
"${j[@]}" scripts/pack_ir_coupled.jl boundary "$OUT/series170.h5" "$OUT/rerun-boundary170.csv"
python3 -B test/check_stream_closure.py "$series" "$leg" "$OUT/closure170.csv" \
    --export="$OUT/powers170.json"
cmp "$v/energy/closure.csv" "$OUT/closure170.csv"
python3 -B scripts/pack_stream_frames.py --boundary="$OUT/rerun-boundary170.csv" --lw="$OUT/lw170" \
    --energy="$prior/energy/verified.json" --energy="$OUT/powers170.json" \
    --recorded="$older/leg/parent-stages.csv" --recorded="$older/leg/stages.csv" \
    --recorded="$prior/leg/stages.csv" --recorded="$leg/stages.csv" \
    "$series" "$OUT/frames170" "$OUT/view170" "$z" "$OUT/pair120" "$OUT/newton114" \
    "$OUT/weak" "$OUT/late" "$OUT/newton133"
python3 -B test/check_stream_frames.py "$series" "$OUT/view170" "$OUT/lw170" "$OUT/lw170.csv"
cmp "$v/lw/summary.csv" "$OUT/lw170.csv"
```

With the packed view open at `$URL`, the browser test exercises a
375-pixel mobile viewport and a desktop viewport. It checks every
step, the pinned interval, CSV downloads, missing data and live
progress when the server has a newer checkpoint.

```bash
node test/explorer_ir_stream.cjs "$URL" "$v/checked.csv" "$z/fixed/check/work.csv" \
    "$OUT/pair120/stages.csv" "$OUT/newton114/stages.csv" "$OUT/weak/stages.csv" \
    "$OUT/late/stages.csv" "$OUT/newton133/stages.csv" \
    "$older/leg/parent-stages.csv" "$older/leg/stages.csv" \
    "$prior/leg/stages.csv" "$v/leg/stages.csv" \
    --boundary="$v/boundary.csv" --centre="$v/lw/history.csv" \
    --energy="$prior/energy/verified.json" --energy="$v/energy/verified.json" --rates="$v/lw/summary.csv"
```
