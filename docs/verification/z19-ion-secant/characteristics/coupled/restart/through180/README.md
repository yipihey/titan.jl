# Run 66 through step 180

## Collapse, chemistry and cooling

After an additional [237.70 years](leg/steps.csv), the
[central density](checked.csv) is 9.756 × 10⁻¹⁴ g cm⁻³ and the
central temperature is 903.96 K at 4.351597 Myr. The fraction
of hydrogen nuclei bound in H₂ rose from 0.239 at 170 to 0.448
at 180. The maximum sampled IR depth at 180 was 2.42 × 10⁻⁷.
This remains an early cloud calculation. The thin IR experiment
has yet to demonstrate the optically thick regime.

At the last endpoint the [net neutral three-body rate](chemistry/centre.csv)
was 0.9070 molecules cm⁻³ s⁻¹ at the centre, out of a net total
of 0.9073. The instantaneous [binding power estimate](chemistry/power.csv)
of 66.70 erg g⁻¹ s⁻¹ is 93.6% of the central H₂ line loss of
71.30 erg g⁻¹ s⁻¹. Over the sphere this ratio reached 59.4%.
This compares two terms at one time. Binding is already included
in the equation of state. Adding a separate source would count it twice.

The largest [chemical exposure](chemistry/integrated.csv) of the
ten steps occurred at 180 in shell 55. The step duration times the
net H₂ production rate divided by the molecular density was 0.126
there and 0.100 at the centre. The embedded time error estimate
was 0.322 of tolerance. Advection and changing rates also affect
the abundance over a step. The [previous refinement study](../through170/refinement/README.md)
shows that the embedded estimate alone cannot establish convergence.
On [refining step 180](refinement/README.md), successive halvings
reduced the maximum H₂ fraction difference by a factor of 3.97
and the temperature difference by 2.25.

In the explorer, `?run=run66&view=chem-step&step=180` opens the
maximum over shells with finite ratios. The history selector and
CSV export also give the one-based shell number and count of
available ratios. At all ten endpoints the maximum was in shell 55
among 100 shells. The browser test checks these against the
native density and composition, allowing for profile rounding.
Use `?run=run66&view=binding&step=180` for the centre's binding
power relative to positive line cooling.

## LW and energy checks

At 180 the peak [LW share of absolute H₂ channel rates](lw/summary.csv)
was 7.88 × 10⁻⁷ in shell 100 and the central share was
1.14 × 10⁻¹⁸. None of the 641 additional thin faces exceeded
the necessary flux bound. The full history still has 20 such
violations. At the first nonzero face, the flux and the angularly
required value had opposite signs at [177](lw/history.csv).
At 180 the two luminosities were 10.02 and 10.33 erg s⁻¹.

In a separate [response test](response/README.md) on step 171,
the outermost shell responded most strongly to a brighter LW
field. The test keeps the reference trajectory unchanged. There
is no stellar source in this part of the trajectory.

Reusing the [angular response](preconditioner/README.md) in the
joint preconditioner reduced the trial's 340 GMRES iterations
to 76 on step 171. The decoded solution and both stages matched
the partition control exactly.

An independent [adaptive trial](interval/README.md) held LW
moments only in the predictor. Over the same 237.70 years the
linear work fell from 22,520 to 4,129 iterations. The largest
final H₂ fraction difference was 9.40 × 10⁻⁵. This trial includes
the effects of changing the time grid.

With the [angular preconditioner over the same interval](preconditioner/interval/README.md)
the work fell to 938 iterations. After excluding the first step
to remove compilation, step timers improved by a factor of 3.38
over Run 66. All nine saved trial states and stages matched the
partition control exactly. These are separate experiments.

The [energy audit](energy/closure.csv) gives 1.64 × 10⁻⁸ for the
sum of absolute step defects divided by H₂ escape after correcting
for the measured IR boundary flux. The maximum unexplained
remainder divided by step escape was 1.03 × 10⁻¹¹. Across all
180 steps the first ratio was 8.02 × 10⁻⁷. The integrated line
luminosity divergence reproduced the endpoint transfer to within
1.33 × 10⁻⁸ relative over the ten new steps.

## Work and restart

The [restart driver](leg/parent-stages.csv) reproduced 170 from
169, including the native state, both stage datasets, angular
digest and radiation source history. It continued from the
original 170. All [ten new native bundles](bundles.csv) are
preserved. The bundle table records independent reads of the
first and last. The compact [explorer view](view) has 181 frames
and uses 2,923,632 compressed profile bytes for 10,498,000 raw bytes.

The [accepted attempts](leg/stages.csv) used 638 Newton iterations
and 20,641 GMRES iterations. The only Newton retry at step 172
added 1,879 GMRES iterations. There were no error retries.
Over all attempts there were 27,035 IR calls, 121 H₂ transfers
and nine reuses. [Step timers](leg/cost.csv) totalled 2,016.27 s
after warmup on one thread with peak process RSS of 7.07 GB.
The [last checkpoint](checkpoint-180/sha256) carries 174 source
slabs. Replaying the parent before resuming also needs 179.

## Reproduction

From the repository root, verify the stored archive with Python
3.11 or newer, Julia with HDF5 installed and the HDF5 command-line
utilities. This unpacks the profiles, checks the leg and parent
solver records against explorer scalars, checks the endpoint
checkpoint digests and rebuilds nine tables and exports.

```bash
python3 -B test/check_stream_archive.py docs/verification/z19-ion-secant/characteristics/coupled/restart/through180
```

To repeat just this calculation use the [pinned environment and
input setup](../through170/README.md#reproduction). The observed
driver needs only the last two original restart bundles and a
reference for the final step of the previous leg. The command below
uses the original step 170 table and stage data extracted from the
packed archive. Only the native checkpoints contain restart states.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
v="$r/through180"
prior="$r/through170"
seed="$OUT/seed180"
leg="$OUT/leg180"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$prior/cloud.h5" "$seed"
cp -R "$prior"/checkpoint-{169,170} "$seed/"
"${j[@]}" -L scripts/stream_energy_observer.jl scripts/cloud_stream_observe.jl \
    "${inputs[@]}" "$seed" "$leg" 170 180
for table in steps parent-stages stages; do cmp "$leg/$table.csv" "$v/leg/$table.csv"; done
"${j[@]}" test/check_stream_history.jl "$Y" "$pin" "$OUT/schedule.csv" "$OUT/bundles180.csv" \
    "$leg/checkpoint-171" "$leg/checkpoint-180"
cmp "$v/bundles.csv" "$OUT/bundles180.csv"
```

The full history and explorer rebuild also need the earlier native
series and trace directories from the previous setup. Keep all
leg directories separate. For fresh runs, file metadata, checkpoint
hashes and timings can vary. Regenerate the energy exports on the
same native bundles used to build the view.

```bash
series="$OUT/through180"
python3 -B scripts/stream_series.py "$OUT/through170" "$leg" \
    "$OUT/through170/checkpoint-170" 180 "$series"
"${j[@]}" scripts/cloud_stream_frames.jl "${inputs[@]}" "$series" "$OUT/frames180" 180
cmp "$v/checked.csv" "$OUT/frames180/checked.csv"
"${j[@]}" scripts/pack_ir_coupled.jl pack "$series" "$OUT/series180.h5" ray "$pin" 180
h5diff -q "$v/cloud.h5" "$OUT/series180.h5"
"${j[@]}" scripts/stream_lw.jl "${inputs[@]}" "$series" "$OUT/lw180"
"${j[@]}" scripts/pack_ir_coupled.jl boundary "$OUT/series180.h5" "$OUT/boundary180.csv"
python3 -B test/check_stream_closure.py "$series" "$leg" "$OUT/closure180.csv" \
    --export="$OUT/powers180.json"
cmp "$v/energy/closure.csv" "$OUT/closure180.csv"
python3 -B scripts/pack_stream_frames.py --boundary="$OUT/boundary180.csv" --lw="$OUT/lw180" \
    --energy="$OUT/powers160.json" --energy="$OUT/powers170.json" --energy="$OUT/powers180.json" \
    --recorded="$r/through150/leg/parent-stages.csv" --recorded="$r/through150/leg/stages.csv" \
    --recorded="$r/through160/leg/stages.csv" --recorded="$prior/leg/stages.csv" \
    --recorded="$leg/stages.csv" "$series" "$OUT/frames180" "$OUT/view180" "$z" \
    "$OUT/pair120" "$OUT/newton114" "$OUT/weak" "$OUT/late" "$OUT/newton133"
python3 -B test/check_stream_frames.py "$series" "$OUT/view180" "$OUT/lw180" "$OUT/lw180.csv"
cmp "$v/lw/summary.csv" "$OUT/lw180.csv"
```

With the saved view open at `$URL`, check mobile and desktop
replay and CSV exports using the same recorded stage sources.

```bash
node test/explorer_ir_stream.cjs "$URL" "$v/checked.csv" "$z/fixed/check/work.csv" \
    "$OUT/pair120/stages.csv" "$OUT/newton114/stages.csv" "$OUT/weak/stages.csv" \
    "$OUT/late/stages.csv" "$OUT/newton133/stages.csv" \
    "$r/through150/leg/parent-stages.csv" "$r/through150/leg/stages.csv" \
    "$r/through160/leg/stages.csv" "$prior/leg/stages.csv" "$v/leg/stages.csv" \
    --boundary="$v/boundary.csv" --centre="$v/lw/history.csv" \
    --energy="$r/through160/energy/verified.json" --energy="$prior/energy/verified.json" \
    --energy="$v/energy/verified.json" --rates="$v/lw/summary.csv" \
    --chemistry="$v/chemistry/integrated.csv"
```
