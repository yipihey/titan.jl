# Run 66 through step 190

## Molecular formation and energy

In the 188.44 years since [step 180](../through180/README.md)
the [central density](checked.csv) rose to 5.515 × 10⁻¹³ g cm⁻³
and temperature to 1,094.67 K. At 4.351786 Myr the fraction
of hydrogen nuclei in H₂ is 0.7906 at the centre, up from
0.4483. The maximum sampled IR depth is 8.21 × 10⁻⁷.
This is still an optically thin IR cloud calculation.

The [central production rate](chemistry/centre.csv) reached
8.841 H₂ molecules cm⁻³ s⁻¹. Neutral three-body reactions
contributed 8.837. At 190 all shells have positive net chemical
production. The [largest chemical exposure](chemistry/integrated.csv)
over these ten steps was 0.09995 in shell 55 at step 188.
At step 190 it was 0.08054 in shell 54 and 0.04403 at the
centre. This is the step duration times the endpoint net rate
divided by the molecular density. It omits advection and rate
variation within the step.

The [binding power estimate](chemistry/power.csv) at 190 is
114.97 erg g⁻¹ s⁻¹ versus 127.50 in central line cooling.
Their ratio peaked at 93.73% at 182 and fell to 90.17% at 190.
Over the entire cloud the ratio rose from 59.4% at 180 to
75.1% at 190. These instantaneous rates compare two terms
in the energy budget. The equation of state already includes
binding energy. The line luminosity divergence matches the
endpoint escape power to within 1.15 × 10⁻⁸ relative over the
ten steps.

The [sum of absolute energy defects](energy/closure.csv)
after correcting for IR boundary transport divided by H₂ escape
is 7.42 × 10⁻⁸ for these steps and 7.95 × 10⁻⁷ over the full
history. The maximum unexplained remainder in this leg was
8.05 × 10⁻¹² of the step escape.

## Radiation and solver costs

At step 190 the [LW share of absolute H₂ channel rates](lw/summary.csv)
was 8.49 × 10⁻¹⁹ at the centre and at most 7.88 × 10⁻⁷ in shell
100. The first nonzero face carried 74.484340 erg s⁻¹ compared
with 74.484335 from [angular closure](lw/history.csv).
None of the 603 additional thin faces violated the necessary
flux bound. Over all 190 steps, 20 of 15,645 tested faces still
exceed that bound and 39 first-face signs disagree with the
angular solution. There were no new sign disagreements.

The [reference solver](leg/stages.csv) used 689 Newton and
21,779 GMRES iterations in accepted attempts. Step 181 added
2,747 GMRES iterations for a rejected attempt. There were no
error retries. The 29,527 IR evaluations, 169 H₂ transfers
and nine transfer reuses are included in [step timers](leg/cost.csv)
totalling 2,222.77 s after warmup with 7.08 GB peak process RSS.
An [independent LW experiment](retry/README.md) reached the
clock of step 182 in one step. Its state has never entered Run 66.

## Restart and explorer

A fresh process first repeated step 180 from 179 and matched
the native state, both stages, radiation history and angular
digest. The leg started from the original checkpoint 180.
All ten new native bundles are preserved, including the
[194 source slabs at 190](checkpoint-190/sha256). Separate
[reads](bundles.csv) checked the first and last. Reproduction
of the last step also needs 189.

The [viewer](view) has 191 frames. The compressed binary profiles
occupy 3,091,307 bytes for 11,078,000 uncompressed bytes.
Use `?run=run66&view=chem-step&step=188` for the largest local
chemical timestep ratio or `?run=run66&view=binding&step=190`
for the central power ratio.

## Reproduction

From the repository root, verify the stored archive with Python
3.11 or newer, Julia with HDF5 installed and the HDF5 command-line
utilities. This unpacks the profiles, checks the leg and parent
solver records against explorer scalars, checks the endpoint
checkpoint digests and rebuilds nine tables and exports.

```bash
python3 -B test/check_stream_archive.py docs/verification/z19-ion-secant/characteristics/coupled/restart/through190
```

To repeat just this calculation use the [pinned environment and
input setup](../through180/README.md#reproduction). The observed
driver needs only the last two original restart bundles and a
reference for the final step of the previous leg. The command below
uses the original step 180 table and stage data extracted from the
packed archive. Only the native checkpoints contain restart states.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
v="$r/through190"
prior="$r/through180"
seed="$OUT/seed190"
leg="$OUT/leg190"
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$prior/cloud.h5" "$seed"
cp -R "$prior"/checkpoint-{179,180} "$seed/"
"${j[@]}" -L scripts/stream_energy_observer.jl scripts/cloud_stream_observe.jl \
    "${inputs[@]}" "$seed" "$leg" 180 190
for table in steps parent-stages stages; do cmp "$leg/$table.csv" "$v/leg/$table.csv"; done
"${j[@]}" test/check_stream_history.jl "$Y" "$pin" "$OUT/schedule.csv" "$OUT/bundles190.csv" \
    "$leg/checkpoint-181" "$leg/checkpoint-190"
cmp "$v/bundles.csv" "$OUT/bundles190.csv"
```

The full history and explorer rebuild also need the earlier native
series and trace directories from the previous setup. Keep all
leg directories separate. For fresh runs, file metadata, checkpoint
hashes and timings can vary. Regenerate the energy exports on the
same native bundles used to build the view.

```bash
series="$OUT/through190"
python3 -B scripts/stream_series.py "$OUT/through180" "$leg" \
    "$OUT/through180/checkpoint-180" 190 "$series"
"${j[@]}" scripts/cloud_stream_frames.jl "${inputs[@]}" "$series" "$OUT/frames190" 190
cmp "$v/checked.csv" "$OUT/frames190/checked.csv"
"${j[@]}" scripts/pack_ir_coupled.jl pack "$series" "$OUT/series190.h5" ray "$pin" 190
h5diff -q "$v/cloud.h5" "$OUT/series190.h5"
"${j[@]}" scripts/stream_lw.jl "${inputs[@]}" "$series" "$OUT/lw190"
"${j[@]}" scripts/pack_ir_coupled.jl boundary "$OUT/series190.h5" "$OUT/boundary190.csv"
python3 -B test/check_stream_closure.py "$series" "$leg" "$OUT/closure190.csv" \
    --export="$OUT/powers190.json"
cmp "$v/energy/closure.csv" "$OUT/closure190.csv"
python3 -B scripts/pack_stream_frames.py --boundary="$OUT/boundary190.csv" --lw="$OUT/lw190" \
    --energy="$OUT/powers160.json" --energy="$OUT/powers170.json" --energy="$OUT/powers180.json" --energy="$OUT/powers190.json" \
    --recorded="$r/through150/leg/parent-stages.csv" --recorded="$r/through150/leg/stages.csv" \
    --recorded="$r/through160/leg/stages.csv" --recorded="$r/through170/leg/stages.csv" --recorded="$prior/leg/stages.csv" \
    --recorded="$leg/stages.csv" "$series" "$OUT/frames190" "$OUT/view190" "$z" \
    "$OUT/pair120" "$OUT/newton114" "$OUT/weak" "$OUT/late" "$OUT/newton133"
python3 -B test/check_stream_frames.py "$series" "$OUT/view190" "$OUT/lw190" "$OUT/lw190.csv"
cmp "$v/lw/summary.csv" "$OUT/lw190.csv"
```

With the saved view open at `$URL`, check mobile and desktop
replay and CSV exports using the same recorded stage sources.

```bash
node test/explorer_ir_stream.cjs "$URL" "$v/checked.csv" "$z/fixed/check/work.csv" \
    "$OUT/pair120/stages.csv" "$OUT/newton114/stages.csv" "$OUT/weak/stages.csv" \
    "$OUT/late/stages.csv" "$OUT/newton133/stages.csv" \
    "$r/through150/leg/parent-stages.csv" "$r/through150/leg/stages.csv" \
    "$r/through160/leg/stages.csv" "$r/through170/leg/stages.csv" "$prior/leg/stages.csv" "$v/leg/stages.csv" \
    --boundary="$v/boundary.csv" --centre="$v/lw/history.csv" \
    --energy="$r/through160/energy/verified.json" --energy="$r/through170/energy/verified.json" --energy="$prior/energy/verified.json" \
    --energy="$v/energy/verified.json" --rates="$v/lw/summary.csv" \
    --chemistry="$v/chemistry/integrated.csv"
```
