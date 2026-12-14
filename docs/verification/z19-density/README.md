# Run 57 from the original z = 19 cloud

This is a fresh solution from step 0 with solver `900a318f` on
`science-density-update`. The first comparison stops at 1,370.415 yr.
The calculation continues from its own step 23 checkpoint. It has no
state from the red cloud or any of the solver replays.

**Current endpoint** — The [verified checkpoint at step 328](surface/later/README.md)
ends the wall budget. The protostar criterion stays on for 92 samples.
The [stage audit](surface/later/trace/README.md) separates a
positive midpoint constraint at 260 from stiff exchange at 312
and 328. The individual radiation equations still have large residuals.
This is a diagnostic result and does not establish stellar evolution.
The [zero-update test](rounding/README.md) checks the original solver
and a separate numerical correction on all 329 archived states.
The [infrared reconstruction trials](surface/later/trace/window/angular/reconstruction/README.md)
reduce the timestep dependence of the group 1 flux. The large
group 5 midpoint residual persists.

Two numerical trials start independently at checkpoint 259. The
[midpoint check](surface/later/trace/window/midpoint/README.md)
reduces the constrained group 5 error. The [gravity work experiment](surface/later/trace/window/midpoint/gravity/README.md)
then tests a discrete binding energy correction. The archived
solution predates both changes.

[Run 58](nested199/README.md) repeats the startup with twice as many
shells outside the central sphere and the same physical pressure-fit
boundary. Its 35 saved clocks match the 100-shell reference through
109,662 yr. The integrated escaping H₂ energy differs by 0.252%
and the central temperature by 0.97 K.
During the [later pulse](nested199/pulse/README.md) a separate
[clock-matched replay](nested199/pulse/matched/README.md) gives
a 16.24 K difference even with the final intervals halved.
The [infrared response test](ir-response/README.md) compares the two
cloud resolutions, a shorter replay and the red startup. Run 58 is
interrupted at step 106 with a 0.374 K shell. Its solution fails the
dilute convection check.
The [comparison with 54c5d2d](branch-response/README.md) separates
the buoyancy pressure, heat flux and time available for chemistry
on those same histories. All tests use saved states.
The [turbulent energy budget](eddy-exchange/README.md) separates
convective heat transport from mechanical exchange with the gas
at both solver stages and tests an allocation reduction.

The [first red-density crossing](crossing/README.md) occurs between
3.726 and 3.807 Myr. Near 0.01 solar masses the gas is about 150 K
colder than the red curve. Steps 71 and 72 also have a nonzero
origin velocity even though the radius stays exactly zero.
The [boundary replay](boundary/README.md) recovers exactly zero on
those steps. The [work comparison](origin/README.md) finds increased
linear iterations by 4.345 Myr.
The [inner mass trial](inner-mass/README.md) also keeps the
prescribed mass exactly zero on steps 71–74 without moving any
positive-radius mass relative to its paired control.

The [HD cooling comparison](hd/README.md) reproduces all 70 states
through step 69. Removing only HD radiation in a separate sensitivity
run changes the startup speeds very little but delays the red density
crossing by about 1.7 Myr. The inner temperature then exceeds the red
curve. Run 57 retains HD. Its central gas rates through step 70 can
be inspected in the explorer with `?run=run57&view=cooling`.

The [step 124 fallback and refinement](fallback/README.md) include
the original gas, solver, force and energy history through step 144.
The refined replays reduce escaping H₂ energy by 0.172% over the
single step. Profiling steps 129 and 130 finds that Jacobian-vector
products account for the largest share of the sampled work.

The [next 16 steps and paired performance trial](thermo/README.md)
follow the rise to 39.16% of central hydrogen nuclei in molecules.
An independent three-step comparison checks the effect of sharing
the gas pressure and energy derivatives with convection.

The [molecular core](molecular/README.md) reaches half of the
central H nuclei in H₂ between steps 162 and 163. The explorer
view `?run=run57&view=molecular` follows its enclosed gas mass.
By step 164 the depth along the central diameter reaches unity
or higher in 22 lines at systemic velocity.

The [gravity and energy audit](iteration/README.md) checks 17,028
interior face accelerations and follows the central molecular
fraction to 85.66% at step 171.
The separate [H₂ predictor](iteration/README.md#predicting-the-held-line-field)
reduces transfers from 33 to 20 in a replay at step 170.

At step 178 [49 lines](opaque/README.md) are optically thick along
the central diameter at systemic velocity. Increasing the number
of rays changes the escaping power more than doubling the frequency
sampling. The continuous run still uses the original transfer.

The [six-step predictor experiment](sequence/README.md) reaches
the same clocks through 181 at both tested tolerances. The
[independent IR audit](ray-balance/README.md) finds a larger
scalar versus angular discrepancy at 141. Subdividing that interval
reduces the discrepancy in the affected shell.

[Central H₂ destruction](destruction/README.md) starts between
185 and 186 during the molecular phase. By step 192 the cloud
is gaining H₂ overall while its central 44 shells are losing it.
The [HD reaction cycle](hd-cycle/README.md) fails an equilibrium
consistency check by a factor of 3.20 at step 201.
The [neutral pool calculation](pool/README.md) allows H₂ and HD
to respond together. At step 215 two ways to restore rate balance
give quite different HD abundances.

The [first candidate protostar](surface/README.md) appears at step
237. It survives two local timestep refinements. The same audit
finds a sign ambiguity in the instantaneous chemical rate at step
239 due to floating-point cancellation.

The [step 156 time refinement](ref156/README.md) compares gas
motion, tracer transport and escaping H₂ energy over the same
physical interval with one, three and four accepted steps.

Treat this as a numerical experiment. The [previous cloud](../z19-wide/README.md)
has a later radiation momentum problem. A candidate protostar flag is
insufficient to establish stable formation. The HD detailed balance
discrepancy and the three failing production derivative checks remain
open. No calculation described here establishes stellar death.

## What changed

Keep the blue ABN02 cloud, static halo, 20,000 solar masses of gas in
100 shells, initial pressure fit, velocity profile, H₂ lines, CIA,
convection and six radiation groups. Keep the first shell from zero
to 0.03 solar radii. The outer temperature falls beyond the virial
peak. The [initial force and mass audit](startup/initial.csv) agrees
byte for byte with Run 56. The [state comparison](startup/start.csv)
gives zero differences for 49 reported fields including the molecular
populations, with the added IR remainder initially zero. The stored
angular history agrees separately by h5diff.

The solver includes [intensity-weighted transport](../z19-wide/surface/weighted/README.md),
[compensated scalar IR energy](../z19-wide/surface/increments/README.md),
[two-part gas storage](../z19-wide/surface/gas-increments/README.md)
and [density rounding](../z19-wide/surface/density-update/README.md).
The comparison below measures these changes together. The individual
replays and benchmarks describe their separate effects.

## Early comparison

[Both histories](startup/paired.csv) use the same 23 accepted durations
and exact two-part clocks. No timestep was rejected. The velocity
maximum was already positive at initialization on face 82 at 0.830 pc.
It decreased from 0.208971 to 0.208346 km/s. This is the earlier blue
curve. The [later red cloud](../red/startup/README.md) starts with
inward gas throughout.

| Measurement | Run 56 | Run 57 |
|---|---:|---:|
| Final central T (K) | 174.808646 | 174.808646 |
| Peak absolute temperature difference between shells 1 and 2 (K) | 1.614e−10 | 4.741e−11 |
| Integrated escaping H₂ energy (erg) | 3.3313054e43 | 3.3313054e43 |
| Signed imbalance (erg) | −9.948e38 | +2.919e35 |
| Sum of absolute step imbalances (erg) | 3.429e39 | 4.284e35 |
| Sum of absolute radiation row errors (erg) | 5.463e39 | 1.874e35 |
| Accepted Newton iterations | 177 | 177 |
| GMRES iterations | 285 | 277 |
| Timed solves after step 1 (s) | 99.27 | 89.97 |

The [profile differences](startup/end.csv) peak at 2.95e−10 K in
temperature, 1.70e−12 in fractional density and 1.25e−7 cm/s in
velocity. The sum of absolute step imbalances is smaller by a factor
of about 8,000. This measures consistency of the energy accounting
over a short interval. The [escape versus held line discrepancy](startup/lines.csv)
is nearly unchanged. Neither result tests transport in the later
opaque core. The first timed solve took 272.6 s including compilation.
[Cost data](startup/cost.csv) exclude time spent initializing the
process and writing snapshots. These are single runs on a shared host.

## Reproduction

Use Julia 1.12.6 and the original environment. Limit Julia, GC and
numerical libraries to one thread. Use the same optimized Julia
launcher as in the [Run 56 procedure](../z19-wide/README.md).
Set SOLVER to the Run 57 checkout, TABLES to the verified v1 literature
root and OLD to the archived Run 56 directory. Use a fresh output path.
The [archive digest](startup/archive.sha256) identifies the local
step 23 archive in `titan-line-checks`. It includes the source,
configuration, solver history, explorer export and all 24 checkpoints.

```sh
RUN="$work/z19-density-update"
"$SOLVER/bin/titan" run z19 --cloud-msun 20000 --nz 100 --rtol 0.005 \
  --compatible-gravity-work --h2-tables "$TABLES" --cia --transient-ir \
  --support-msun 72.48364088190752 --every 1 --snap 1 --steps 128 --wall 2400 \
  --until 43247019539.667015 --out "$RUN"
```

From the verification checkout check the original archive before
continuing. File digests, timings and live sampling times belong to
the original session. A new run should keep its own records.

```sh
d=docs/verification/z19-density/startup
python3 -B scripts/cloud_prefix.py "$RUN" 23 "$d"
python3 -B scripts/abn02_initial.py "$RUN" | cmp - "$d/initial.csv"
python3 -B scripts/red_reversal.py "$RUN" 23 --core --z19 | cmp - "$d/core.csv"
python3 -B scripts/cloud_line_budget.py "$d" | cmp - "$d/lines.csv"
python3 -B scripts/cloud_cost.py "$d" 0 1 23 | cmp - "$d/cost.csv"
h5diff "$OLD/ck/ck_000000000.h5" "$RUN/ck/ck_000000000.h5" /state/ir_history
for spec in 000000000:start 000000023:end
do
  file="ck/ck_${spec%:*}.h5"
  python3 -B scripts/compare_cloud_states.py "$OLD/$file" "$RUN/$file" | cmp - "$d/${spec#*:}.csv"
done
python3 -B test/check_cloud_startup.py docs/verification/z19-wide/first "$d" | cmp - "$d/paired.csv"
"$SOLVER/bin/titan" resume "$RUN" --h2-tables "$TABLES" --every 1 --snap 1 \
  --steps 1024 --wall 14400 --until 2.840184e14
```

## Live observation

Use `?run=run57` on the existing read-only explorer. The
[mobile test](../../../test/explorer_cloud_live.cjs) takes the viewer
URL including the run query and the local managed directory as arguments.
It watches two automatic updates without requesting a manual refresh.
The [public route check](startup/live.jsonl) on a 375 × 812 viewport
saw steps 0, 7 and 14. It checked the provenance hash, current frame,
133 radial fields, central temperature and dt against diagnostics.
The archive and source files are outside the explorer data routes.

## Restart from step 23

The same browser test [followed the restart](continuation/live.jsonl)
through steps 23, 27 and 34. A separate [public data check](continuation/public.json)
compared all 36 frames through step 35 with the local solver records,
including 1,915,200 profile bytes. Both checks use the same source
digest. The [new checkpoint digests](continuation/prefix.sha256)
start at step 24. The first 24 checkpoint files and original histories
through step 23 retained every byte. This establishes continuity of
the saved history. An independent uninterrupted control would be
needed to measure the effect of restarting at this particular step.

At step 34, 109,662.36 yr from the blue output, the largest
[temperature difference](continuation/end.csv) between Runs 56 and 57
is 5.86e−10 K. The [eleven resumed steps](continuation/paired.csv)
share every two-part clock. Over this interval the sum of absolute
step imbalances fell from 4.731e39 to 2.442e38 erg, a factor of 19.4.
Escaping H₂ energy was 2.6435e45 erg in each. The larger startup
improvement cannot be extrapolated. The controller begins choosing
slightly different durations at step 36.

The first [resumed solve](continuation/cost.csv) took 320.57 s
including compilation. The next ten took 43.06 s in total. There
were no rejected steps through step 34.

To verify the archived records, set OUT to a fresh directory. Use
the same RUN and OLD paths as above. Live checks require the running
service. The version and length of the response will change as the
calculation advances.

```sh
d=docs/verification/z19-density
b=docs/verification/z19-wide
python3 -B scripts/cloud_prefix.py "$RUN" 34 "$OUT" --extend
python3 -B scripts/red_reversal.py "$RUN" 34 --core --z19 > "$OUT/core.csv"
python3 -B scripts/cloud_line_budget.py "$OUT" > "$OUT/lines.csv"
for f in solver diagnostics conservation radiation_budget h2_stages lines core
do
  (cat "$d/startup/$f.csv"; tail -n +2 "$d/continuation/$f.csv") | cmp - "$OUT/$f.csv"
done
cat "$d/startup/prefix.sha256" "$d/continuation/prefix.sha256" | cmp - "$OUT/prefix.sha256"
python3 -B scripts/cloud_cost.py "$OUT" 23 24 34 | cmp - "$d/continuation/cost.csv"
python3 -B test/check_cloud_startup.py "$b/first" "$d/startup" "$b/crossing" "$d/continuation" | cmp - "$d/continuation/paired.csv"
file=ck/ck_000000034.h5
python3 -B scripts/compare_cloud_states.py "$OLD/$file" "$RUN/$file" | cmp - "$d/continuation/end.csv"
python3 -B scripts/explorer/verify.py "$BASE" run57 "$RUN"
node test/explorer_cloud_live.cjs "${BASE}?run=run57" "$RUN"
```
