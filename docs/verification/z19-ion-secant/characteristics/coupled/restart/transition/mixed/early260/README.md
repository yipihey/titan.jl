# When LW matters to the gas before it matters to H₂

The [Run 67 branch](../early254/README.md) was independently
resumed at step 252. Steps [253](equality-253.csv) and
[254](equality-254.csv) reproduce the decoded states, angular
histories, profiles, solver work and controller. The [next six
steps](leg/steps.csv) cover 254,427 s in 141.45 s of solver
timers with one thread. [Peak RSS](leg/cost.csv) including
compilation was 6.50 GB. The final [restart](leg/restart.csv)
uses 525,307 bytes. The [history replay](checked/history.csv)
matches all 715,638 retained angular pieces. The [centre at
260](checked/states.csv) has T = 7651.72 K, ρ = 5.691 × 10⁻⁴
g cm⁻³ and 18.76% of hydrogen nuclei in molecules. This is an
experimental continuation. The [Run 67 replay](pair-view/snapshot.json)
covers steps 201–260.

## Timestep and nonlinear accuracy

The [error trace](checked/errors.csv) shows that density limits
the accepted steps through 258. The first attempt at 258 fails
on H₂ abundance in shell 6, which also controls 259 and 260.
The largest LW time error score is 1.463 × 10⁻⁹ against 1.2.
The solver already weights radiation curvature by its importance
and offsets the logarithm by 5% of the local total radiation energy.
The [solver at the pinned revision](../../../through210/native/README.md)
uses a separate weak-group weight for Newton. Lowering the
timestep weight further would leave every recorded decision
unchanged. These results say little about Newton cost on their own.

The [controlled response](response.csv) compares the saved field
with three alternatives on copies of each endpoint. Replace the
group 3 energy and flux by their preceding values, or multiply
both by 1 ± 0.005. The latter preserves the flux factor and uses
the configured relative timestep tolerance as a perturbation
amplitude only. Recompute native sources with density, temperature,
composition and grid fixed, then require the unperturbed evaluation
to repeat exactly. Use the [same source definitions](../through240/README.md#lw-exchange-with-the-gas)
and the unperturbed sound speed throughout.

| Step | Peak change in direct H₂ exposure with previous field | Peak Δt ∑₍g₎ abs(δQ_g) / cₛ² with previous field | Same energy ratio with +0.5% |
|---|---:|---:|---:|
| 254 | 4.41 × 10⁻¹⁶ | 7.54 × 10⁻⁹ | 4.70 × 10⁻¹¹ |
| 258 | 9.31 × 10⁻¹⁴ | 6.15 × 10⁻⁵ | 4.01 × 10⁻⁷ |
| 259 | 1.03 × 10⁻¹² | 4.09 × 10⁻³ | 2.32 × 10⁻⁵ |
| 260 | 4.71 × 10⁻¹² | 8.77 × 10⁻² | 5.17 × 10⁻⁴ |

At 260 the previous field changes the normalized central
absorption term by −0.08758. The other five groups together
contribute 7.22 × 10⁻⁵ in absolute magnitude. The largest
normalized momentum response is 2.66 × 10⁻¹³ or less. The
chemical response for ±0.5% peaks at 2.78 × 10⁻¹⁴. The three
chemical differences agree with the [independent forward
products](checked/lw.csv) to 5 × 10⁻¹⁴ relative or better
over the eight steps. These are estimates using fixed endpoint
rates. They exclude subsequent changes to chemistry, transport
and the coupled material state. They cannot predict a temperature
error or establish an acceptance tolerance.

The original diagnostic stopped at 260 on an exact sound speed
comparison. Atomic populations depend on group energies. Their
unbounding pressure enters the non-LTE equation of state in
`AtomSolve.jl` and `Residuals.jl`. At fixed material inputs the
[pressure changed](native/pressure.csv) by one Float64 spacing in
six shells, and the speed by one spacing in two. Each evaluation
now checks cₛ = √(5P / 3ρ) using the solver's operation order.
The earlier [exposure and exchange](native/exchange.csv) rows
through 254 still reproduce exactly.

The central [unshielded rate times duration](checked/shielding.csv)
has reached 143,530. The outward column factor is 3.80 × 10⁻¹⁷
and the local band energy is 0.99999937 of the thermal integral.
The [open shielding and photon accounting questions](../through254/README.md#does-the-chemistry-have-a-matching-photon-term)
make this a test of the current equations. Small direct chemical
changes cannot justify freezing the LW field. Use a cheaper
predictor only if measured work falls, then check the full coupled
residuals and flux constraints. Any future inexact solve should
bound the remaining correction projected onto species, heat and
momentum, including the implicit response in stiff material.

## Stiff IR exchange

In [stage one at 260](checked/stiff.csv), shell 4 has true
absorption depth 2.96 × 10¹³ over the interval. A normalized
mean error of 1.85 × 10⁻⁹ produces an IR residual of 54,944
times the local angular energy. The [separate IR and gas
rows](checked/shells.csv.xz) contribute +1.31514 × 10³⁴ and
−1.31510 × 10³⁴ erg. The IR row is 2.33 × 10⁻⁴ of the local
hydrogen nuclei count times kT. The combined gas and six
continuum ratio is −2.73 × 10⁻¹⁵ there. Across all eight
steps the [remaining global imbalance](checked/closure.csv)
stays below 9.60 × 10⁻⁹ of escaped H₂ energy. This cancellation
leaves the accuracy of individual exchanges unresolved. The
[time refinement starting at 230](../through254/README.md#halving-every-step-from-230)
also shows substantial evolution errors in the other branch.
The [integral replay](integral/README.md) checks an equivalent
form of the coupled IR equation at the final step. It substantially
changes the scale of the residual while leaving the material
solution almost unchanged. It costs additional linear work.

## Local timestep refinement from 252

The [half-step sequence](half/steps.csv) starts from the same
verified parent as this leg. It retains all angular corrections
already present at 252 and uses the original solver throughout.
All 16 steps pass the independent [angular replay](half-check/history.csv).
The two words of the time match at all eight coarse endpoints.
The [profile comparison](half-check/compared/profiles.csv) at
260 gives 7615.19 K and 0.19177 in the refined central shell.
The coarse temperature is 0.480% higher and the fraction of H
nuclei in H₂ is 2.17% lower. Density at the centre is 0.185%
lower, with a maximum absolute relative density difference of
0.438% in shell 14. The [LW group difference](half-check/lw.csv)
reaches 9.02% of the refined peak energy.

The [density comparison](half-check/phase.csv) reports coarse
minus refined T and H₂ fraction at the lower of the two central
densities at each shared clock. It interpolates only between
saved points that bracket the target and omits unbracketed
samples. The lag is refined minus coarse time of arrival. The
default interpolation is linear in log density. The sensitivity
is the larger absolute change from using density or its inverse
square root instead. This tests interpolation choices and does
not estimate the full uncertainty. At 260 the refined solution
reaches the coarse central density about 147 s earlier. The
temperature difference is +40.82 K at that density versus
+36.53 K at the same clock. The H₂ difference is −0.00442
versus −0.00416. This part of the error persists after accounting
for the timing offset. The earlier [longer test](../through254/README.md#halving-every-step-from-230)
has a much larger timing component.

## Three resolutions

The [32 quarter steps](quarter/steps.csv) also reproduced all
eight physical clocks. The [observed orders](refinement/order.csv)
use the ratio of successive maximum absolute differences, with
the quarter solution in both denominators for relative errors.
The largest difference can move between shells. These are local
tests over the last eight steps with a common inherited state.

| Field at 260 | Full to half | Half to quarter | Order |
|---|---:|---:|---:|
| Density | 0.438% | 0.0958% | 2.19 |
| Temperature | 0.480% | 0.107% | 2.17 |
| Hydrogen nuclei fraction in H₂ | 2.16% | 0.509% | 2.08 |
| Velocity | 1444 cm s⁻¹ | 362 cm s⁻¹ | 2.00 |
| IR angular energy | 0.711% | 0.158% | 2.17 |

The [central LW comparison](refinement/thermal.csv) uses each
solution's own temperature to integrate the Planck function over
the group. The central temperatures are 7651.72, 7615.19 and
7607.05 K. The corresponding LW energies at the final time are
within 6.6 × 10⁻⁷ of their respective thermal values. The full
to half LW difference is 9.19% of the quarter peak, and the half
to quarter difference is 1.95%. The different denominator explains
the 9.02% quoted above. Subtracting the two thermal predictions
accounts for each of these differences to within 3.6 × 10⁻⁸ of
the quarter peak. This explains the sensitivity of a weak band
on the high-energy tail of the spectrum to timestep error in T.
It does not test the transport of incident stellar light.

The [matched timers](refinement/timing.csv) exclude the first
two coarse intervals for all three runs, leaving 254,427 s of
collapse with zero measured compilation inside those timers.
The 6, 12 and 24 steps took 141, 212 and 411 s, respectively.
Peak process RSS including startup was 6.50, 7.11 and 7.45 GB.
The full sequence had one time error retry in this window.
H₂ transfer counts were 36, 60 and 120. The small differences
in escaping line energy coexist with much larger local abundance
differences. The [angular budget](refinement/radiation.csv)
also loses precision when subtracting gross IR emission and
extinction at large depths. Use the measured endpoint differences
for the convergence test.

## Reproduction

Use the [parent environment](../README.md#reproduction). The
first command repeats the solver leg. Use the saved leg for
container hash comparisons. Truncate the parent at the restart
point before appending the new leg. No state is interpolated.

```bash
v="$p/early254"
q="$p/early260"
"${j[@]}" -L scripts/mixed_energy_observer.jl scripts/ir_mixed_trial.jl \
    "${inputs[@]}" "$v/leg/checkpoint-252" 260 "$OUT/repeat260"
for n in 253 254
do
    python3 -B test/check_ir_restart.py "$v/leg" "$q/leg" "$n" "$OUT/equality-$n.csv"
    cmp "$q/equality-$n.csv" "$OUT/equality-$n.csv"
done
a="$OUT/series260"
b="$OUT/verify260"
python3 -B scripts/stream_series.py "$p/from200" "$v/leg" "$p/from200/checkpoint-234" 252 "$OUT/to252"
python3 -B scripts/stream_series.py "$OUT/to252" "$q/leg" "$v/leg/checkpoint-252" 260 "$a"
python3 -B test/check_ir_mixed_trial.py "$LEG" "$a" 200 260 "$b"
python3 -B test/check_ir_restart.py --errors "$q/leg" 260 "$b/errors.csv"
python3 -B test/check_stream_closure.py --mixed "$a" "$q/leg" "$b/closure.csv" --shells "$b/shells.csv"
python3 -B test/check_ir_stiff_exchange.py "$a" "$b" "$b/stiff.csv"
python3 -B test/check_mixed_lw.py "$a" "$b/lw.csv"
"${j[@]}" test/check_ir_mixed_history.jl "$r/through200" "$a" 200 260 "$b/history.csv"
"${j[@]}" scripts/stream_lw_exposure.jl "${inputs[@]}" "$a" "$OUT/native260" 201 260 "$r/through200"
diff -r "$q/native" "$OUT/native260"
python3 -B test/check_lw_shielding.py "$a" "$OUT/native260" "$b/shielding.csv"
python3 -B test/verification_csv.py "$q/checked" "$b"
"${j[@]}" test/check_lw_exchange.jl "${inputs[@]}" "$a" "$OUT/response260" 200 253 260
cmp "$q/response.csv" "$OUT/response260/response.csv"
```

For the refinement, retain the same solver, parent, observer and
reference steps. Set `parts=2` and `name=half`. Run the integration
in a new directory. Verify the archived leg for matching hashes.

```bash
parts=2
name=half
stop=$((252+8*parts))
d="$q/$name"
h="$OUT/$name-check"
"${j[@]}" -L scripts/ir_refine_restart.jl -L scripts/mixed_energy_observer.jl \
    scripts/ir_mixed_trial.jl "$q/leg/steps.csv" "$parts" "${inputs[@]}" \
    "$v/leg/checkpoint-252" "$stop" "$OUT/$name"
python3 -B test/check_ir_mixed_trial.py "$v/leg" "$d" 252 "$stop" "$h" "$q/leg" "$parts" 200
python3 -B test/check_ir_restart.py --errors "$d" "$stop" "$h/errors.csv"
python3 -B test/check_stream_closure.py --mixed "$d" "$d" "$h/closure.csv" --shells "$h/shells.csv"
python3 -B test/check_ir_stiff_exchange.py "$d" "$h" "$h/stiff.csv"
python3 -B test/check_ir_integrated.py "$d" "$h" "$v/leg" "$h/integral.csv"
python3 -B test/check_mixed_lw.py "$q/leg" "$d" "$parts" 200 "$v/leg" "$h/lw.csv"
python3 -B test/compare_ir_trials.py "$q/leg" "$d" "$parts" 8 "$h/compared"
python3 -B test/compare_ir_phase.py "$q/checked/states.csv" "$h/states.csv" "$parts" "$h/phase.csv"
"${j[@]}" test/check_ir_mixed_history.jl "$v/leg" "$d" 252 "$stop" "$h/history.csv"
python3 -B test/verification_csv.py "$q/$name-check" "$h"
```

Repeat with `parts=4` and `name=quarter`. Then compare all three
archived trajectories.

```bash
t="$OUT/refinement"
python3 -B test/compare_ir_trials.py "$q/leg" "$q/half" 2 8 "$t" "$q/quarter"
python3 -B test/compare_ir_trials.py --refinement-work "$q/leg" "$q/half" "$q/quarter" 2 "$t/timing.csv"
python3 -B test/compare_ir_phase.py "$q/half-check/states.csv" "$q/quarter-check/states.csv" 2 "$t/fine-phase.csv"
python3 -B test/check_lw_temperature.py 200 "$v/leg" "$q/leg" "$q/half" "$q/quarter" "$t/thermal.csv"
diff -r "$q/refinement" "$t"
```

## Run 67 in the explorer

The [60 frames](frames.csv) retain every earlier radial profile.
Steps 253 and 254 use the new replay's timers. Steps 201, 235
and 253 include compilation. The [initial binary profiles](view/snapshot.json)
compress from 3,432,000 to 979,365 bytes. Both browser sizes (375 and 1280 px)
reproduced all 60 clocks and 26 accepted error scores, including
the overlapping restart. Run 66 still contains steps 0–230.

Compare the histories of LW heating, impulse and direct H₂ exposure
for the previous field. Their peaks can occur in different zones.
The ±0.5% test shows the larger heating response of the two signs
for steps 253–260. Earlier entries are blank. The density and H₂
error scores appear only when that variable controls the accepted
attempt. These measurements do not change any solver decisions.

Use the joined `a`, `v` and `q` from the first reproduction block.

```bash
"${j[@]}" scripts/cloud_mixed_frames.jl "${inputs[@]}" "$r/through200" \
    "$a" "$OUT/frames260" 200 260
cmp "$q/frames.csv" "$OUT/frames260/checked.csv"
python3 -B test/build_mixed_replay.py --prefix-audit "$v" "$a" "$OUT/frames260" "$q" "$OUT/view260"
diff -r "$q/view" "$OUT/view260"
bin/titan explore --first-run 66 "$r/through230/view" "$q/view"
# In a second terminal, use the printed loopback URL including its trailing slash.
NODE_PATH=$(npm root -g) node test/explorer_mixed.cjs "${URL}?run=run67" "$q" "$v"
```

### Shielding and chemical relaxation

The [extended replay](pair-view/snapshot.json) adds outward H₂
column and neutral relaxation time profiles. Its profile payload
is 999,671 compressed bytes for 3,480,000 decoded bytes. The
[source table](competition/pairs.csv.xz) covers all 6,000 shell
samples. The last 800 agree exactly with the [independent restart
audit](../early264/competition/README.md). That report defines the
frozen-coefficient perturbation and explains its limitations.

In the [time histories](competition/summary.csv), compare the
number of shells above the slab comparison column, central
unshielded LW loss divided by neutral collisional loss, and the
central fractional response of H₂ in this local test. Do not
interpret the latter as the time evolution of the saved state.
The phone and desktop checks verify all histories and the first
and last radial exports against the native table.

```bash
"${j[@]}" test/check_lw_competition.jl "${inputs[@]}" "$a" "$OUT/pairs260" 200 201 260
python3 -B test/check_lw_competition.py 200 "$a" "$OUT/pairs260/pairs.csv" "$OUT/pairs260/summary.csv"
python3 -B test/verification_csv.py "$q/competition" "$OUT/pairs260"
python3 -B test/build_mixed_replay.py --competition "$OUT/pairs260" --prefix-audit "$v" \
    "$a" "$OUT/frames260" "$q" "$OUT/pair-view"
diff -r "$q/pair-view" "$OUT/pair-view"
bin/titan explore --first-run 66 "$r/through230/view" "$q/pair-view"
# Use the new loopback URL in the second terminal.
NODE_PATH=$(npm root -g) node test/explorer_mixed.cjs "${URL}?run=run67" "$q" "$v" "$q/competition"
```

### Fixed-radius velocity

The [phone replay](force-view/snapshot.json) adds the mass correction
and instantaneous velocity rate to the above profiles. The two new
fields add 24,891 compressed bytes across 60 frames. The
[momentum audit](../early264/support/README.md) supplies the native
values before Float32 rounding. Only 201–260 appear here. The build
compares the six existing momentum fields at every interior face,
checks the decoded overlap of the two restarts and leaves the
exterior boundary blank. Browser checks on phone and desktop compare
the first and last CSV exports against the native face table.

Build both joined series from archived checkpoints, then run

```bash
f="$p/early264/support"
python3 -B test/build_mixed_replay.py --support "$f" "$OUT/series264" "$Y/boundary.toml" \
    --competition "$q/competition" --prefix-audit "$p/early254" \
    "$OUT/series260" "$OUT/frames260" "$p/early260" "$OUT/force-view"
diff -r "$q/force-view" "$OUT/force-view"
bin/titan explore --first-run 66 "$r/through230/view" "$q/force-view"
# Use the new loopback URL in the second terminal.
NODE_PATH=$(npm root -g) node test/explorer_mixed.cjs "${URL}?run=run67" "$q" "$p/early254" "$q/competition" "$f"
```
