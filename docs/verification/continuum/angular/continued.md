# The inner three shells during the remapping wave

This is an early diagnostic of the red dotted ABN02 reconstruction.
[Run 55](transient.md#continuation) advances the exact Run 54 state with
the same solver and enabled physics. The times below start at the red
profile. The [continuation record](continued/prefix.sha256) covers the
shared step 27 and the next 51 steps. It ends at 220,560 yr, beyond
the [original shell 2 anomaly](../../red/density/settling/README.md).
The measured split has not returned. This remains a reconstruction
starting nine million years after the z = 19 output.

## First wall-time stop

The [six following steps](continued/late/solver.csv) reached 230,116.59
yr before the [wall limit](continued/late/status.toml). The
[checkpoint](continued/late/latest.toml) records the exact state digest
and runtime. The stop has no physical significance. At step 84 central
density is 1.5894e−16 g/cm³ and temperature is 559.458 K. In the
[inner shells](continued/late/core.csv) T₁ − T₂ is +3.94e−11 K and
T₃ − T₂ is −9.89e−12 K. Every noncentral face remains inward in these
six outputs. The largest positive H₂ cooling share at step 84 is
5.844% in shell 138. The [energy history](continued/late/lines.csv)
brings cumulative escaped H₂ energy since the red start to 3.237e46
erg, with +1.597e43 erg imbalance in the original ledger (0.0493%).

The 57 steps of Run 55 consumed 3,356 s in the driver including
compilation. They took 15,409 GMRES iterations and 217 line transfers,
including four Newton retries and one error retry. Cost rises sharply.
The last six steps advanced 9,557 yr in 757 s. All 58 continuation
frames (6,171,200 profile bytes) and their published diagnostics matched
the local run through the phone link. Frame 1 is the parent checkpoint.
Use the checkpoint-based temperature differences in this report for
sub-Float32 changes.

Before requesting a resume with the same solver, we checked the parent
and all continuation checkpoints, then compared each archived file to
the stopped run by SHA-256. The [archive digest](continued/late/archive.sha256)
identifies the exact pre-resume copy. Extract it to a separate directory
to reproduce step 84. Its top-level directory is `red-time-late`.

Run 55 resumed in place from step 84. To repeat that operation, use
a writable **copy** of the extracted run for CHILD, the
[original environment and solver](transient.md#reproduce-the-comparison)
and the Julia wrapper in `$out/bin`. Keep the archive unchanged. The
wall limit applies to this invocation and can end at a different step.

```sh
PATH="$out/bin:$PATH" "$SOLVER/bin/titan" resume "$CHILD" --h2-tables "$TABLES" \
  --every 1 --snap 1 --steps 192 --wall 3600 --until 7.642091454769531e12
```

## Three-body chemistry at the centre

In the [central rate history](continued/resumed/central.csv) the
neutral channel first exceeds the H⁻ channel at accepted step 79.
It includes three-body formation with neutral colliders minus reverse
dissociation. These instantaneous rates exclude transport. The
crossing lies between saved states. A reaction becoming the largest
source does not mean that the gas is already molecular.

| Step | Age (yr) | H nuclei (cm⁻³) | H⁻ channel | Neutral channel | Neutral / net |
|---:|---:|---:|---:|---:|---:|
| 78 | 220,560 | 3.493e7 | 5.126e−9 | 4.706e−9 | 47.79% |
| 79 | 222,949 | 4.057e7 | 6.671e−9 | 7.184e−9 | 51.78% |
| 86 | 230,654 | 7.503e7 | 1.981e−8 | 4.102e−8 | 67.36% |
| 90 | 231,070 | 7.821e7 | 2.133e−8 | 4.615e−8 | 68.32% |

The two channel columns give molecules cm⁻³ s⁻¹. At step 86, with the nuclear
abundances, the central hydrogen nuclei density is ρ(Yₚ + 2Yᴅ)/m_H.
The explorer's log₁₀(ρ/m_H) crosses 8 at step 86. That is a different
quantity. Only 0.2953% of the central hydrogen nuclei are in H₂.
At this step the [volume integral](continued/resumed/integrated.csv)
gives 4.805e42 molecules/s from the neutral channel out of 2.679e43
molecules/s net across the cloud (17.94%). The ratio of the accepted
step to the instantaneous chemical timescale for H₂ is at most
0.00311 over the 200 shells at this endpoint.

The local forward sum computed independently from the checkpoint
agrees with the exported net neutral rate to 2.9e−8 relative here.
The forward comparison using the alternative rate already implemented
in [the offline diagnostic](../../../../scripts/cloud_chemistry.py)
gives 3.088e−9 molecules cm⁻³ s⁻¹, about 13 times smaller. This
is a rate sensitivity at the same gas state. No rates were changed in
the simulation. The inferred crossing time is model dependent.

The [first two steps after the restart](continued/resumed/solver.csv)
both required Newton retries, with 2,196 and 1,438 GMRES iterations.
At step 86 the [core record](continued/resumed/core.csv) gives
564.084 K and 1.6742e−16 g/cm³. The first and third temperatures
differ from the second by −6.23e−11 and +1.81e−11 K respectively.
The largest share of positive cooling is 5.88% in shell 138.

Step 87 required another retry. Steps 88 through 90 had none. At
step 90 the temperature reached 567.772 K and density reached
1.7451e−16 g/cm³. The two central differences remained below
2e−11 K in magnitude. The largest cooling share was 5.90%. Neutral
reactions accounted for 18.65% of net production over the cloud.
All 64 Run 55 explorer frames through this point matched the solver
exports. The age is elapsed time from the red start.

Rebuild these tables using the [parent and child](#reproduce-the-wave-history)
through step 90, counting the shared state once. The step 84 archive
does not include this extension. To check hashes use the original files.

```sh
set -eu
record=docs/verification/continuum/angular/continued
out=$(mktemp -d)
python3 -B scripts/cloud_prefix.py "$CHILD" 90 "$out/check" --parent "$PARENT" --extend
cat "$record/prefix.sha256" "$record/late/prefix.sha256" "$record/resumed/prefix.sha256" \
  | cmp - "$out/check/prefix.sha256"
python3 -B scripts/cloud_chemistry.py "$PARENT" 1 27 > "$out/central.csv"
python3 -B scripts/cloud_chemistry.py "$CHILD" 28 90 > "$out/child.csv"
tail -n +2 "$out/child.csv" >> "$out/central.csv"
python3 -B scripts/cloud_chemistry.py "$CHILD" 28 90 --zone integrated > "$out/integrated.csv"
cmp "$out/central.csv" "$record/resumed/central.csv"
cmp "$out/integrated.csv" "$record/resumed/integrated.csv"
```

## Explorer comparison

The small outgoing wave subsides in the saved red trajectory. Its peak
outward shell Mach number inside the plateau was 0.01242 at step 39.
Every noncentral face moves inward at all 35 saved steps from 59
through 93. Over those steps each neighbour of shell 2 stays within
6.24e−11 K of it. This checks a specific symptom of the earlier
instability. It cannot exclude excursions between saved states.

Step 93 takes [two Newton retries](continued/formation/solver.csv),
3,249 GMRES iterations and 381 s to advance 78.4 yr. At that step
the [peak positive cooling share](continued/formation/core.csv)
is 5.920% in shell 138. The [signed energy imbalance](continued/formation/lines.csv)
is −4.21e−6 times the step’s escaped H₂ line energy. At 231,584 yr
after the red start the central temperature is 572.47 K and the
H nuclei density is 8.246e7 cm⁻³. The [stellar flag](continued/formation/diagnostics.csv)
is still false. The 3.32 M☉ subsonic region does not identify a star.

Neutral three-body production less its reverse accounts for 69.53%
of [central net H₂ formation](continued/formation/central.csv)
and 19.60% of [net formation over the cloud](continued/formation/integrated.csv).
The explorer divides signed integrals over spherical volumes. On a
375 × 812 phone viewport through the public route, steps 28–93 gave
maximum relative net rate error 2.82e−7 and maximum absolute ratio
error 3.66e−8. On [Run 56](../../z19-wide/README.md) steps 1–23
the corresponding errors were 7.99e−7 and 1.84e−15 or less.
The offline calculation uses checkpoint radii and independent summation
with the same exported local rate mantissas. This tests geometry, data
selection and display precision. It cannot validate the reaction law.

The independent cooling test uses the original parent for the initial
grid and verifies the child checkpoint at the join. For seven frames
spanning the outward wave, the chemical crossover and retries, all
1,400 signed shell powers, positive fractions and peak selections
agreed within their export precision. The largest relative shell
power difference was 1.66e−5. The hover regression measured zero
layout shift for 69 charts on all three radial axes at widths of
375, 760, 1064 and 1300 CSS pixels.

Reproduce the comparison with a served run and Playwright. Use the
full interval starting with the first new step so the test sees the
first crossing. The additional [digests](continued/formation/prefix.sha256)
extend the step 90 record.

```sh
set -eu
record=docs/verification/continuum/angular/continued
out=$(mktemp -d)
python3 -B scripts/cloud_prefix.py "$CHILD" 93 "$out/check" --parent "$PARENT" --extend
cat "$record/prefix.sha256" "$record/late/prefix.sha256" "$record/resumed/prefix.sha256" \
  "$record/formation/prefix.sha256" | cmp - "$out/check/prefix.sha256"
python3 -B scripts/red_reversal.py "$PARENT" 93 --core --continuation "$CHILD" > "$out/check/core.csv"
python3 -B scripts/cloud_line_budget.py "$record/../transient" "$out/check" > "$out/check/lines.csv"
python3 -B scripts/cloud_chemistry.py "$CHILD" 28 93 > "$out/check/central.csv"
python3 -B scripts/cloud_chemistry.py "$CHILD" 28 93 --zone integrated > "$out/check/integrated.csv"
for file in "$record"/formation/*.csv
do
  awk -F, 'NR==1 || $1+0>=91' "$out/check/${file##*/}" | cmp - "$file"
done
node test/explorer_formation.cjs "$CHILD_URL" "$out/check/central.csv" "$out/check/integrated.csv"
python3 -B test/check_cloud_shell.py --profiles "$CHILD" 39 57 59 78 79 86 93 \
  --parent "$PARENT" > "$out/profiles.csv"
node test/explorer_cooling.cjs "$CHILD_URL" "$out/profiles.csv"
node test/explorer_hover.cjs "${CHILD_URL}&view=h2-formation"
python3 -B scripts/cloud_chemistry.py "$Z19" 1 23 > "$out/central.csv"
python3 -B scripts/cloud_chemistry.py "$Z19" 1 23 --zone integrated > "$out/integrated.csv"
node test/explorer_formation.cjs "$Z19_URL" "$out/central.csv" "$out/integrated.csv"
```

## Timing the continuation

Use absolute step numbers with the [cost script](../../../../scripts/cloud_cost.py).
Its first profile is the shared checkpoint, step 27 for this child.
The [intervals](continued/cost/cost.csv) sum the accepted durations,
check both components of each clock and exclude the work of the parent.
Times include compilation and every attempt made to reach the accepted
endpoint. Resumption at step 84 required a fresh Julia process.

| Accepted steps | Simulated years | Driver seconds | GMRES iterations | H₂ transfers | Steps with retries |
|---|---:|---:|---:|---:|---:|
| 28–78 | 215,130 | 2,599 | 10,292 | 187 | 3 |
| 79–84 | 9,557 | 757 | 5,117 | 30 | 2 |
| 85–96 | 1,668 | 2,108 | 13,128 | 55 | 5 |

The five steps with retries in the last interval used 1,671 s.
This includes the successful attempts. The [step 96 status](continued/cost/status96.toml)
reports 13.69 GB allocated during that step and 6.61 GB peak process
resident memory since resumption. Allocation is cumulative and includes
reused memory. A physical endpoint cannot be inferred from slow progress.

At step 96 (231,784 yr), the [inner temperatures](continued/cost/core.csv)
are 574.35 K with T₁ − T₂ = 2.58e−11 K and T₃ − T₂ = 7.05e−12 K.
Every noncentral face still moves inward. Shell 138 carries 5.926% of
positive H₂ cooling. The [energy imbalance](continued/cost/lines.csv)
is −1.10e−5 times the escaped line energy for this step. At central
nH = 8.423e7 cm⁻³ the neutral three-body channel supplies 70.00% of
[central](continued/cost/central.csv) and 19.98% of
[cloud](continued/cost/integrated.csv) net H₂ production.

Rebuild from the parent and child in a fresh output directory. The
combined digest record verifies the first 70 child checkpoints. The
cost comparison applies to the original timings only.

```sh
set -eu
record=docs/verification/continuum/angular/continued
out=$(mktemp -d)
python3 -B scripts/cloud_prefix.py "$CHILD" 96 "$out/check" --parent "$PARENT" --extend
cat "$record/prefix.sha256" "$record/late/prefix.sha256" "$record/resumed/prefix.sha256" \
  "$record/formation/prefix.sha256" "$record/cost/prefix.sha256" | cmp - "$out/check/prefix.sha256"
python3 -B scripts/cloud_cost.py "$out/check" 27 78 84 96 | cmp - "$record/cost/cost.csv"
python3 -B scripts/red_reversal.py "$PARENT" 96 --core --continuation "$CHILD" > "$out/check/core.csv"
python3 -B scripts/cloud_line_budget.py "$record/../transient" "$out/check" > "$out/check/lines.csv"
python3 -B scripts/cloud_chemistry.py "$CHILD" 94 96 > "$out/check/central.csv"
python3 -B scripts/cloud_chemistry.py "$CHILD" 94 96 --zone integrated > "$out/check/integrated.csv"
for file in core lines central integrated
do
  awk -F, 'NR==1 || $1+0>=94' "$out/check/$file.csv" | cmp - "$record/cost/$file.csv"
done
```

## Second wall-time stop

The [red calculation](continued/stop112/status.toml) reached step 112,
233,068 yr from its own initial condition. The [archive](continued/stop112/archive.sha256)
contains the original continuation from the parent. The wall budget
expired before the requested output time. No stellar surface has been
identified. The [last 16 steps](continued/stop112/cost.csv) advanced
1,284 yr in 1,522 s, with 11,299 linear iterations, 62 H₂ transfers
and 18 reuses. The two steps with retries consumed 633 s.

All noncentral faces move inward at each of the 54 saved states from
59 to 112. The [first and third temperatures](continued/stop112/core.csv)
remain within 1.67e−10 K of the second over that interval. At step 112
the central temperature is 586.94 K, and shell 137 carries 5.96% of
the positive H₂ cooling. The earlier outward motion did not develop
into a persistent central temperature split over these samples.
The [central](continued/stop112/central.csv) and
[volume-integrated](continued/stop112/integrated.csv) fractions of net
H₂ formation from neutral three-body reactions are 73.1% and 22.7%.

Use the previous shell variables, with the step 112 archive as CHILD.
The timing comparison needs the original machine records.

```sh
stop="$record/stop112"
python3 -B scripts/cloud_prefix.py "$CHILD" 112 "$out/end" --parent "$PARENT" --extend
cat "$out/check/prefix.sha256" "$stop/prefix.sha256" | cmp - "$out/end/prefix.sha256"
python3 -B scripts/cloud_cost.py "$out/end" 27 84 85 96 112 | cmp - "$stop/cost.csv"
python3 -B scripts/red_reversal.py "$PARENT" 112 --core --continuation "$CHILD" > "$out/end/core.csv"
python3 -B scripts/cloud_line_budget.py "$record/../transient" "$out/end" > "$out/end/lines.csv"
for file in solver diagnostics conservation h2_stages radiation_budget core lines
do
  awk -F, 'NR==1 || $1+0>=97' "$out/end/$file.csv" | cmp - "$stop/$file.csv"
done
python3 -B scripts/cloud_chemistry.py "$CHILD" 97 112 | cmp - "$stop/central.csv"
python3 -B scripts/cloud_chemistry.py "$CHILD" 97 112 --zone integrated | cmp - "$stop/integrated.csv"
```

## Refining the interval with the largest relative imbalance

For an independent time resolution check, restart at step 72 for each
row and advance 345,723,940,769.56445 s. The [seven substeps](continued/refine/substeps.csv)
were accepted without retries. All three endpoints match both parts
of the original time. Replaying the full step reproduced the saved
state exactly including angular and controller history. The refined
states are separate experiments and never enter the continuation.

| Equal steps | Central T (K) | Escaped H₂ energy (erg) | Signed imbalance (erg) | Imbalance / escaped |
|---:|---:|---:|---:|---:|
| 1 | 422.68526 | 2.129929e45 | +3.26312e42 | 0.15320% |
| 2 | 422.94296 | 2.127145e45 | +7.94719e41 | 0.03736% |
| 4 | 423.05174 | 2.126451e45 | +1.95002e41 | 0.00917% |

The [interval energy imbalance](continued/refine/resolution.csv) falls
by factors of 4.11 and 4.08, consistent with second-order convergence
on this interval with the original pressure ledger. Escaped energy
decreases by 0.131% and 0.0327%. Central temperature differences
shrink more slowly, from 0.258 to 0.109 K. The maximum fractional
density change falls from 2.13e−4 to 1.64e−4, but the maximum absolute
change grows from [2.21e−21 g/cm³ in shell 140](continued/refine/fields-2.csv)
to [5.27e−21 g/cm³ in shell 1](continued/refine/fields-4.csv). These
tests do not establish convergence of the full trajectory or spatial
resolution of the remapping wave.

Use the verification checkout for the scripts, Julia 1.12.6 with the
Run 55 manifest, and set SOLVER to the checkout of
`0757d84eff4e53f2986aaeebe3f0e2b902129bc6`. CHILD points to the
extracted run and TABLES to the same H₂ tables as in the
[original calculation](transient.md#reproduce-the-comparison).
Timings and allocations in the substep record depend on compilation.

```sh
set -eu
out=$(mktemp -d)
record=docs/verification/continuum/angular/continued
julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$SOLVER" \
  scripts/refine_cloud_step.jl "$TABLES" "$CHILD" "$out/ref73" 73 1 2 4
cmp "$out/ref73/resolution.csv" "$record/refine/resolution.csv"
for n in 2 4; do
  python3 -B scripts/compare_cloud_states.py "$out/ref73/bins-$((n/2)).h5" \
    "$out/ref73/bins-$n.h5" > "$out/fields-$n.csv"
  cmp "$out/fields-$n.csv" "$record/refine/fields-$n.csv"
done
```

## Past the earlier temperature split

The new trajectory brackets Run 49 step 76 in both age and central
density. Each row below uses a saved state. No interpolation is used.
The two calculations differ in more than one numerical choice.

| Run and step | Years | Central density (g/cm³) | T₁ (K) | T₁ − T₂ (K) | T₃ − T₂ (K) | (E₃ − E₂) / E₂ in IR |
|---|---:|---:|---:|---:|---:|---:|
| 55, 77 | 218,170 | 6.798e−17 | 484.483 | +2.14e−11 | +3.01e−12 | +6.54e−15 |
| 49, 76 | 219,138 | 7.177e−17 | 489.224 | +0.129 | +0.298 | −0.0126 |
| 55, 78 | 220,560 | 7.794e−17 | 496.438 | +1.50e−11 | +2.96e−12 | +9.91e−15 |

The fixed plateau edge briefly moves outward at steps 57 and 58
(+3.92 and +1.39 m/s). All noncentral faces move inward at every
saved step from 59 through 78. Sampling cannot exclude a short wave
between outputs. At step 78, mass inside the plateau is 3.106 M☉,
shell 141 carries 5.474% of positive H₂ cooling and the convective
power from shell 2 to 3 is −4.77e−11 erg/s with a Float32 export
bound of 5.36e−12 erg/s. The older positive power at step 76 was
5.48e8 erg/s. There is no evidence here that suppressing the early
wave is necessary or that the convection law is generally accurate.

The [stage audit](continued/lines.csv) rebuilds held and escaped H₂
energy from accepted powers with the solver's quadrature. Both match
at every step. Across the full 78 steps, escaped energy is 2.865e46
erg. The original ledger gives a signed imbalance of +1.479e43 erg,
or +0.0516% of that energy. The sum of absolute imbalances is 0.0518%.
The largest positive fraction at a single step is 0.153% at step 73.
That step has 3.26e42 erg imbalance, 1.39e35 erg held minus escaped
line energy and 5.06e38 erg summed absolute continuum residual. Neither
of the latter two diagnostics explains the imbalance. Closure remains
open. The ledger used for this table predates the pressure correction.

Steps 28–78 used 2,599 driver seconds, 10,292 GMRES iterations, 187
line transfers, two Newton retries and one error retry. Step 75
allocated 6.62 GB cumulatively over its attempts. The process peak
resident memory by then was 6.49 GB including compilation. Allocations
measure churn and can exceed peak resident memory.

## Early comparison through step 47 (23,751 yr)

In the [joined history](continued/core.csv), the fastest sampled
outward face moves at 21.25 m/s at 13,676 yr. The largest outward
shell Mach number inside the original plateau is 0.01242, at the
same time. Throughout these samples, velocity at the fixed plateau
edge (0.00906715 pc) remains negative and all positive shell-mean
velocities occur inside it. Interior gas mass grows from 0.08542 to
0.10991 M☉. The wave is retained. The [grid comparison](../../red/density/space/wave/README.md)
shows why precise amplitudes and phases need further resolution checks.

At step 47 shell 190 carries 5.954% of positive H₂ line
losses. The largest share over all samples is 6.451% at initialization.
These figures exclude heating. They cannot establish energy closure.
The maximum reported turbulent to gas pressure ratio over the history
is 4.26 × 10⁻¹¹. Low pressure alone says little about convective heat
transport in the tiny inner shells.

### Is shell 2 separating from its neighbours?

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

### Cost and validation

The [first 20 additional steps](continued/solver.csv) use 63 H₂ transfers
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
Keep the original limits. These failures remain open. A separate
[derivative audit](../../production-slopes/README.md) isolates the
pressure work and angular flux contributions on the same probes.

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

## Combined solver check

The [descent change](descent.md) and angular pressure ledger together
reproduced the full accepted Run 55 states at steps 33, 34 and 74 with
fresh workspaces. The [pressure check](continued/retry/check.csv)
gives −9.059e38 erg correction to the step 74 imbalance of +2.457e42
erg. This accounts for only 0.037% of that discrepancy. Compare stored
energy differences, sources and both H₂ energies exactly before comparing
the pressure correction. Keep the checks separate from the trajectory.

Use solver 6bb989bcb042146bcce9dcf988691628e89d4d52 and the Run 55
manifest. Set SOLVER to that checkout, TABLES to the verified input
directory and CHILD to Run 55. Run from the analysis checkout.

```sh
set -eu
record=docs/verification/continuum/angular/continued
out=$(mktemp -d)
julia --startup-file=no --compiled-modules=existing -t1 -O2 --project="$SOLVER" \
  "$SOLVER/scripts/replay_cloud_radiation.jl" --until 7.642091454769531e12 \
  "$TABLES" "$CHILD" "$record/prefix.sha256" "$out/replay" 33 34 74
python3 -B scripts/cloud_boundary_work.py --ledger "$record" "$out/replay" > "$out/check.csv"
cmp "$out/check.csv" "$record/retry/check.csv"
```

The optional H₂ backward Euler test on the pressure branch initially
passed 18 checks and failed its temperature and escaping luminosity
comparisons. Its reference was a [historical diagnostic](../../h2/material/README.md)
from 5790700. That calculation evaluates the temperature at the shell
midpoint mass with a minimum at the first plotted point (252.918 K).
The current initialization holds the red core at its edge value
(254.138 K). Commit 65c59a61 retains the original CSV and repeats the
diagnostic Newton solve from the current initial state with its own
line workspace and transfer calls. It checks the first stage against
the driver at the same Newton tolerance. This exercises orchestration,
not the underlying accuracy of the shared microphysics. All 22 checks
passed with the single-thread environment at both optimization levels.

```sh
julia --startup-file=no --compiled-modules=existing -t1 -O0 --project=. test/test_h2_stages.jl "$TABLES"
julia --startup-file=no --compiled-modules=existing -t1 -O2 --project=. test/test_h2_stages.jl "$TABLES"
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
python3 -B scripts/cloud_prefix.py "$CHILD" 78 "$record" --parent "$PARENT"
python3 -B scripts/red_reversal.py "$PARENT" 78 --core --continuation "$CHILD" > "$out/core.csv"
python3 -B scripts/cloud_line_budget.py "$record/../transient" "$record" > "$out/lines.csv"
cmp "$out/lines.csv" "$record/lines.csv"
python3 -B scripts/red_reversal.py "$OLD" 76 --core > "$out/control49.csv"
cmp "$out/core.csv" "$record/core.csv"
cmp "$out/control49.csv" "$record/control49.csv"
```

Files under `continued/late` contain only the extension at the first
wall-time stop. Rebuild the record from the original files and compare
the ordered digests and the complete line budget.

```sh
python3 -B scripts/cloud_prefix.py "$CHILD" 84 "$out/stop" --parent "$PARENT" --extend
cat "$record/prefix.sha256" "$record/late/prefix.sha256" > "$out/expected.sha256"
cmp "$out/expected.sha256" "$out/stop/prefix.sha256"
python3 -B scripts/cloud_line_budget.py "$record/../transient" "$out/stop" > "$out/complete.csv"
tail -n +2 "$record/late/lines.csv" >> "$out/lines.csv"
cmp "$out/lines.csv" "$out/complete.csv"
```
