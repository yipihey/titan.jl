# Reducing the cost of weak Lyman–Werner radiation

The [Run 98 matched clocks](../infrared-recovery/cloud/transfer/grid/README.md)
show five steps limited by H₂ abundance and two by IR energy. The
largest LW time error was 2.11 × 10⁻⁸ against a limit of 1.2.
Removing the LW term at fixed fields clears none of the 24 failed
[gas checks](../infrared-recovery/cloud/transfer/README.md).
The [Run 97 comparison](../infrared-recovery/cloud/retry/README.md)
also identifies the risks of relying on the shielding fit alone.

The [early accretion tests](control/accretion/README.md) measure both
molecular loss and gas heating. In the [later IR cycle](../infrared-recovery/cycle/README.md)
the LW band leaves all 23 timestep estimates unchanged when omitted
from the maximum at fixed stages. Retain the coupled LW solve.

In the [Run 97 timing comparison and Run 96 retry cycle](control/collapse/history/hot/cycle/README.md)
weaker LW weights took 191 linear iterations versus 190 originally.
Molecular line sweeps consumed 62% of the warmed Run 97 replay.
Infrared energy in shell 32 caused the Run 96 rejection at step 819.
An independent heating check shows why weak photodissociation alone
cannot justify holding the LW field fixed.

The [matched 572-second experiment](../infrared-recovery/README.md)
traces the error to the angular field in shell 32 and tests an
opt-in infrared correction. At the same time the correction took
32 GMRES iterations versus 730 in the control. Fluxes still differ
by 3.44% of the control peak. Keep full LW coupling.

At [Run 96 step 674](control/collapse/history/hot/retry/span/README.md)
IR energy in shell 32 caused all four time-error rejections. The largest
LW error was 5.86e-9 against a limit of 1.2. In a separate replay from
633 to the time of 645, conditional IR recovery saved 71% of the linear
iterations. IR flux convergence remains unresolved.

At [Run 96 step 634](control/collapse/history/hot/retry/README.md)
the LW rows led 105 of the 117 discarded linear iterations. The gas
energy test still failed in all 25 calls after removing the LW term
at fixed fields. An offline IR correction triggered by the existing
gas check cut 206 linear iterations to 49 over the same physical
interval. Further refinement exposed IR flux sensitivity near face
32. Keep production accuracy unchanged pending refinement.

Across [eleven matched Run 96 steps](control/collapse/history/hot/README.md)
lower LW weights saved 12 of 1,431 linear iterations and no Newton updates
or H₂ transfers. The hottest controller checks at 10,115 and 13,070 K
were limited by H₂ abundance. Even weak forward photodissociation can
coexist with strong gas heating sensitivity. Keep full coupling.

Across [eight matched Run 96 probes](control/collapse/history/dense/README.md)
lower LW weights inside GMRES saved two of 1,146 linear iterations.
Keep the normal convergence checks. Central density set the time
estimate even at the 2,000 K crossing.

Across [470 consecutive Run 96 steps](control/collapse/history/README.md)
the sum of peak shielded exposures was 2.45 × 10⁻⁸ per molecule under
endpoint interpolation. The largest single step contributed 3.96 × 10⁻¹⁰.

At [Run 96 steps 312 and 328](control/collapse/README.md) central
density determined both timestep estimates. Reducing all 203 LW
weights inside GMRES left the totals unchanged at 298 linear
iterations and 66 Newton corrections. Keep the current accuracy
settings in this regime.

In [seven exact replays of Runs 93, 94 and 96](control/README.md),
density and infrared radiation set all ten completed timestep estimates.
LW led 55 of 151 Newton updates but never exceeded the ordinary update
tolerance alone. Holding the previous field has very little impact on
cold gas and a large effect on hot core energy exchange at fixed gas state.

At the [Run 95 HD transition](../z19-wide/three-body/hd-cycle/join/intersection/lw.md)
the unshielded exposure summed over 29 accepted steps was 3.11 × 10⁻⁸
under endpoint interpolation. The largest endpoint LW Newton weight
was below 0.0003. The report derives the intermediate radiation
energy required to set the timestep and gives a replayable screen.

At [Run 93 step 426](protostar/README.md) a one part per million
field change strongly affects heating despite weak shielded
photodissociation. The rejected attempt spent 103 linear iterations
on repeated gas energy checks. The existing exchange and gas correction
changes reach the next two steps' final time in 29 linear iterations
with the original tolerances. The report also checks radiation errors.

At [Run 93 step 245](../pressure-precision/growth/acceleration/dissociation/newton/spacing/fallback/README.md)
LW ranked first at 397 of 474 linear iterations. It never failed
the Newton stopping test alone. Removing its contribution at fixed
fields clears none of the 100 failed gas checks. The [envelope
experiments](../cloud-envelope/README.md) test changes in conservation
arithmetic with the original radiation tolerances.

On [Run 93 steps 148–186](../pressure-precision/growth/acceleration/dissociation/README.md)
unshielded exposure exceeds 10⁻⁶ at 169. A one part per million
field perturbation exceeds the heating tolerance by step 186.

Across [33 saved profiles](../pressure-precision/growth/acceleration/stages/history/window/exposure/README.md)
the largest frozen net LW effect is 8.79 × 10⁻¹⁴ of local H₂ per
step. The [six-step replay](../pressure-precision/growth/acceleration/stages/history/window/README.md)
saves 500 linear iterations while retaining full LW checks.

On [Run 93 step 126](../pressure-precision/growth/acceleration/stages/history/README.md)
the normalized timestep error from LW is 1.67 × 10⁻¹³. Central density
sets the maximum at 0.578. Using three previous H₂ fields reduces the
gas solves from 24 to 16 while increasing the signed energy imbalance
in magnitude. The line predictor remains an offline test.

In [four moving-grid tests](../primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh/work/wave/reconstruction/motion/late/README.md)
LW led 1,304 of 6,684 accepted-attempt corrections through the
200,000 s bracket. It never failed alone, including in retries.
Keep the ordinary stopping test on this evidence.

On Run 92, [thermal sensitivity](../pressure-precision/exchange/surface/README.md)
becomes important by step 192 even with little shielded dissociation.
The [hot-core retry trace](../pressure-precision/exchange/surface/heat/retries/README.md)
finds 81 failed gas checks in three steps. Suppressing the LW
residual alone in the diagnostic clears none. A [coupled radiation
correction](../pressure-precision/exchange/surface/heat/closure/README.md)
cuts retained linear iterations from 272 to 133 in a matched-time
experiment with the original tolerances.
The [adaptive replay and refinement](../pressure-precision/exchange/surface/heat/closure/adaptive/refined/README.md)
test the speed and accuracy of the correction over the next 41
original steps. Both trials eliminate all 13 stage rejections.

The [central pressure precision audit](../pressure-precision/README.md)
compares three 101-shell solver histories. At three million years the
first-face pressure force is unresolved, while pressure moments through
face 31 agree to 0.002% of the gravitational moment.

Use the [physical effects](origin/chemistry/span/native/collapse/thermal/dissociation/matched/density/README.md)
of an LW error to judge whether it matters. Avoid insisting on high
relative accuracy in a nearly empty band solely for the purpose of
advancing the gas. In [30 cold stages](origin/chemistry/span/native/collapse/thermal/dissociation/matched/density/stages/README.md)
the accepted LW profiles were sensitive to the stopping criterion.
Solving the endpoint transport equations on copies reduced the final
four versus eight step difference from 43.8% to 0.00463% of peak.
The first stage often resisted a positive correction.

[Runs 89–91](origin/chemistry/span/native/collapse/thermal/dissociation/matched/density/managed/README.md)
start at z = 19 with the angular correction and reach three million years
in 65 steps. Warm steps cost 22.8% more in this early interval.
In a separate [cold collapse test](origin/chemistry/span/native/collapse/thermal/dissociation/matched/density/cold77/README.md)
time refinement improves the gas and H₂ results while the very weak
LW profile remains unresolved.

[Delaying the angular calculation](origin/chemistry/span/native/collapse/thermal/dissociation/matched/density/delayed/README.md)
saved 2.2% across seven checkpoint pairs and no time on the four
harder cases. It remains an offline test.

In [later Run 88 replays](origin/chemistry/span/native/collapse/thermal/dissociation/matched/density/later/README.md)
the corrected solver accepted the full step 151 proposal. Run 88
rejected twice and advanced one quarter as far. The
[time refinement study](origin/chemistry/span/native/collapse/thermal/dissociation/matched/density/refined/README.md)
found about fourfold smaller differences in temperature, density,
H₂ fraction and escaped H₂ energy on the final halving.

The [integrated solver](origin/chemistry/span/native/collapse/thermal/dissociation/matched/density/integrated/README.md)
reproduces the prototype's iteration counts, gas temperature, chemistry
and H₂ stage records on three selected steps. Warm steps took 9.65–10.03 s.
The largest LW energy difference between implementations was 1.98e-11
of peak. The new option defaults to off.

The [angular response experiment](origin/chemistry/span/native/collapse/thermal/dissociation/matched/density/angles/README.md)
retains native convergence criteria. Reusing the angular correction
with the local matrix cut linear iterations from 3,406 to 79 across
three accepted attempts. All six additional LW stage checks passed.

The [Run 88 stopping experiment](origin/chemistry/span/native/collapse/thermal/dissociation/matched/density/weak/README.md)
reduced linear iterations from 820 to 159 at step 109, but increased
peak LW energy twentyfold. A second test matching the original state
saved no work. Both experiments remain offline.

The [Run 88 retry study](origin/chemistry/span/native/collapse/thermal/dissociation/matched/density/retry/README.md)
finds costly stalls in LW flux and infrared energy. Shortening failed
attempts saved 42.6% of linear iterations across three selected steps
with unchanged checkpoint values. The experiment retains every acceptance
test. The timestep estimator was already insensitive to weak LW energy.

The [hot Run 84 endpoints](origin/chemistry/span/native/collapse/thermal/dissociation/matched/density/README.md)
show why an H₂-only test is unsafe. A one-part-per-million perturbation
in the band can affect gas heating even when the direct dissociation
rate is negligible. Keep the coupled gas and radiation tests active.

The [native Eulerian cloud through one million years](origin/chemistry/span/native/README.md)
includes two grids and a verified continuation. LW never determined the
maximum in 88 timestep estimates or exceeded the ordinary Newton update
tolerance alone in 680 corrections. Both time error retries came from density.
Keep the native tolerances unchanged for these runs.

The [100,000-year cloud test](origin/chemistry/span/README.md) uses
outward LW sweeps to improve the joint solver's starting guess. On
the same 28-step interval, full corrections fell from 637 to 204 with
the final physical checks unchanged. This is an experiment in the
moving component solver.

The [z = 19 startup](origin/README.md) exposes an LW bottleneck in
the dilute cloud. At matched duration the existing guarded energy
test cut corrections from 31 to 15, or from 46 to 25 in two half
steps. It remains experimental. The denser trials below probe a
different regime.

The [four remaps of the moving cloud](../primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh/work/wave/reconstruction/motion/README.md)
expose separate counts for the largest LW error and the cases where
only LW failed. The explorer includes both accepted attempts and retries.

In [two completed 115-shell histories](../primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh/density/endpoint/README.md),
LW led 872 of 4,278 Newton corrections and never failed alone.
The H₂ discrepancy in shell 22 exceeds the direct photodissociation
there by more than six orders of magnitude.

The [adaptive reuse experiment](../primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/reuse/README.md)
keeps the full residual test. Rebuilding the matrix when group
energies move too far preserved the response to a strong LW pulse.
Two timings of four paired cases saved 6.1% and 8.6% of elapsed
time and about 19% of allocation.

The [grid study](../primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/mesh/README.md)
adds 1,008 Newton corrections across three refined histories through
the first step past 100,000 s. LW led 264 times and was never the only
failing equation. The group below LW led all 127 final corrections.

The [adaptive cloud study](../primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/clock/README.md)
found zero opportunities to stop on LW alone in 6,011 corrections.
The band immediately below LW led 894 of 898 final corrections.
Reusing the matrix factorization while refreshing the full radiation
field saved 8–10% of elapsed time in two sets of nine paired step
experiments with H₂ line transfer. This remains an offline test.

In [three fresh trials from 260](../primordial-cell/stages/transport/lines/moving/turn/approach/paired/crossing/refined/README.md),
LW was largest before 956 of 2,638 Newton corrections in accepted
steps. It was never the only remaining failed ordinary residual.
All three temporal resolutions pass verification through 303, with
substantial sensitivity to the resolution of compression and heating.

The [moving-shell audit](../primordial-cell/stages/transport/lines/moving/turn/approach/paired/README.md)
found one candidate for a shorter solve in 3,679 Newton corrections
on accepted substeps. Direct photodissociation in the shell with the
largest molecular discrepancy through clock 278 accounts for at most
1.17 × 10⁻¹³ of hydrogen nuclei from the 260 start. Reusing an
[exactly repeated H₂ transfer](../primordial-cell/stages/transport/lines/moving/turn/approach/README.md)
saved 28% of the hot trial's mean elapsed time while preserving the
full LW checks.

In the [hot cloud comparison](../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/turn/mass/README.md)
the LW score never controls a step. Shell 14 loses 26.6% of its
H₂ with very little modeled direct LW destruction. Continuum
absorption still makes it unsafe to freeze this band.

The [92-step exposure study](limits/README.md) separates the onset
of the conservative exposure veto from sensitivity to gas energy.
It finds that even very small shielded dissociation can coincide
with strong thermal coupling.

The [local chemistry comparison](cell-lag/README.md) tests 5,800
pairs of current and lagged fields. Within the shielding temperature
range the peak absolute H₂ fraction change was 5.54 × 10⁻¹⁴.
A separate bright pulse removed 5.56% of the H₂ relative to the
lagged solution. Check for rising illumination before saving work.

The [eleven-step cloud comparison](stage/lines/span/control/README.md)
measures a reduction from 540 to 474 LW block solves over the nine
warmed intervals. The two trajectories agreed at all eleven clocks
to within 5.67 × 10⁻¹⁵ in H₂ fraction. A separate attempt to relax
the timestep work ceiling led to a rejection and larger differences
from a half-step calculation. Keep the original controller.

**Keep the existing timestep test.** Across [70 completed estimates](../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/README.md#what-controls-the-steps)
omitting LW would leave every maximum unchanged. Limit work in the
intermediate prediction with a [chemical and energy budget](stage/README.md).
The [restart test](stage/restart.md) checks both counters across processes.
The [fresh integrations](stage/integrated/README.md) reproduce both
accepted steps after a restart with one additional H₂ line transfer.
The [allowance test](stage/README.md#sensitivity-to-the-allowances)
shows that tenfold tighter physical limits would keep all 37 early
stops and all four bright vetoes in the recorded predictions.

**Recommendation.** Keep [exact infrared reuse](reuse.md) available
for the native LW predictor. Its three warmed steps took 12.4% less
time and every checkpoint matched the control in the four-step test.
In the [denser cloud with the ordinary solver](workspace/README.md),
35% fewer infrared calls did not produce a measured speedup. Keep
this optimization optional.

A weak field can have a large relative correction with little effect
on the gas. In a separate Run 66 experiment, ending some intermediate
predictions early changed the H₂ fraction by at most 1.23 × 10⁻¹⁵
over three early cloud steps. All joint
Newton solves and final verifications used the original tolerances.
The strong pulse retained every iteration and reproduced the full
material and angular state. Keep this an opt-in experiment. The data
do not establish a safe setting for stellar illumination.

The [illumination history test](onset/README.md) finds that faint
physical endpoints can conceal a flash. The current and proposed
iterates in the prediction test sample a single stage. They cannot
bound a changing source throughout a step. Require a bound on
illumination over the interval or resolve the source before using
any shortcut in a time-dependent problem.

Spatial sampling matters once the source becomes bright. In the
[local illumination test](columns/README.md), integrating shielding
through the shell changes the H₂ loss from 5.69% to 6.37%.

The [energy and chemistry test](exchange/README.md) then lets
H₂ deplete the added field. At the proposed exposure limit this
changes H₂ by 0.686 parts per million relative to the original
field. The bright pulse removes 6.368%. The archived corrections
also show why a chemical tolerance alone cannot guarantee energy
accuracy. Include a separate limit on energy removed from LW.
The [live stage check](stage/README.md) preserved all 37 shortened
predictions and all four bright vetoes. The largest cumulative
estimate was 1.35 × 10⁻⁸ of the hydrogen thermal scale.

## Effect on work and accuracy

The [warm trial](warm-checks/cost.csv) evolves from the original step
199 bundle, retaining the adaptive controller. All three steps matched
both clock words and the step durations of the
[unmodified predictor](../z19-ion-secant/characteristics/coupled/restart/through210/native/README.md).
The first step includes compilation. Steps 201–202 cover 230,921,687 s.

| Work over 201–202 | Original predictor | Guarded predictor |
|---|---:|---:|
| Local linear solves, including checks | 156 | 137 |
| Newton iterations | 159 | 159 |
| GMRES iterations | 609 | 570 |
| Infrared transport calls | 3,234 | 3,005 |
| H₂ transfer calls | 48 | 48 |
| Cumulative allocation (GB) | 13.93 | 13.29 |
| Elapsed time (s) | 295.19 | 280.31 |

These two timers include diagnostics and reported zero compilation.
The original times are archived measurements on the same shared
machine. The 5.04% difference is one observation. The work counts
are a stronger basis for choosing a method. Peak process RSS including
startup was 6.82 and 6.72 GB. The difference in summed escaping H₂
energy was 3.8 × 10⁻¹⁴ of the original or less.

The [mixed trial](mixed-checks/cost.csv) restarted at 230. A fresh
control reproduced all four steps of the
[original experiment](../z19-ion-secant/characteristics/coupled/restart/transition/mixed/lw-trial/README.md).
At 231 the two predictions reached exactly the same physical time.
Local solves fell from 27 to 25 and infrared calls from 753 to 743,
but GMRES iterations rose from 281 to 286. Both timers include
compilation. At 232 the low clock words differ by 2.36 × 10⁻⁷ s.
Retain separate work records through 234. Do not compare those
later profiles or claim a mixed regime timing improvement.

In the [strong pulse](pulse-checks/cost.csv) injected at step 170,
all four otherwise eligible predictions were vetoed by exposure.
The first joint verification again required a second pass. Both
versions used 30 Newton iterations, 202 GMRES iterations and 44
local linear solves including that first failed verification. All
[accepted arrays](pulse-checks/profiles.csv) and the angular history
matched exactly. This synthetic problem uses the full duration.
The shorter pulse in the [earlier screen](../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/dose/stopping/README.md)
was not integrated again.

| Maximum difference over shells and matched clocks | [200–202](warm-checks/profiles.csv) | [231](mixed-checks/profiles.csv) |
|---|---:|---:|
| Temperature (K) | 1.65 × 10⁻¹⁰ | 3.50 × 10⁻¹¹ |
| H₂ fraction of H nuclei | 1.22 × 10⁻¹⁵ | 2.00 × 10⁻¹⁵ |
| Individual stored H₂ population | 6.82 × 10⁻¹⁴ | 5.02 × 10⁻¹⁵ |
| Direct LW destruction rate (s⁻¹) | 2.09 × 10⁻³⁶ | 7.05 × 10⁻³⁸ |
| LW energy density / reference peak | 8.39 × 10⁻¹³ | 1.30 × 10⁻¹³ |
| LW flux / reference peak magnitude | 2.61 × 10⁻¹³ | 3.40 × 10⁻¹² |

Reconstruct the shielding column, thermal width and forward destruction
rate independently at each accepted endpoint. Profiles use maximum
absolute differences and absolute reference peaks at the same time.
The endpoint rates do not measure integrated fluence. Replaying the
[early](warm-rays/band.csv), [mixed](mixed-rays/band.csv) and
[pulse](pulse-rays/band.csv) endpoints gave no flux-bound violations
in 345 thin-face samples. The independent [mixed ray replay](mixed-checks/history.csv)
also recovered all four angular digests.

## Stopping rule

The [implementation](../../../scripts/lw_predictor_guard.jl) runs only
in the original fixed-grid experiment with reflecting centre, 54.5 K
outer radiation bath, prescribed velocity boundaries and the original
band edges. The analytic attenuation factor is at most one. Let C
convert group energy density to the unshielded dissociation rate,
using the configured bandwidth. In this case C is 5,697.04 cm³ erg⁻¹
s⁻¹. For each first-pass prediction after the material solve, use the
full proposed physical step Δt, recovered from the TR or BDF stage
coefficient. E is the current band energy and E′ the proposed update.

1. Keep the usual early exit when already converged. Otherwise require
   positive E′ and enforce the usual scaled energy, flux, thin closure
   and flux-bound checks. Consider replacing only the relative update
   check. Retain the complete check for initialization, repeated passes
   and after every joint solve.
2. Test both Δt C max(E,E′) and Δt C max |E′−E|. The first must be
   below the H₂ coupling tolerance. Add the second to the cumulative
   sum of previously skipped corrections and require that sum also
   stay within the tolerance. Use the same 10⁻⁶ scale as in the
   diagnostic. Veto the shortcut outside 10–10,000 K.
3. Re-evaluate the coupled residual at the trial field including
   its flux correction. Check the trial thin-face gap and flux bound.
   For each shell sum absolute changes in absorption, emission and
   line energy separately across groups. Multiply by Δt and divide
   by the smaller squared sound speed before and after the correction.
   Use the solver acoustic scale cₛ² = (5/3) P/ρ. For each interior
   face, compare the per-group acceleration χ_mom F/c, sum absolute
   changes, multiply by Δt and divide by the smallest adjacent sound
   speed over both states.
4. Also check the change in the complete energy and momentum rows,
   scaled by Δt divided by shell mass times cₛ² or face mass times
   cₛ respectively. Face mass is half the sum of the two neighbouring
   shell masses. All four changes must meet the configured 10⁻⁶
   Newton scale. If any test fails, continue the ordinary prediction.
   Otherwise pass the current iterate to the full solver. No flux or
   energy is projected into an accepted state.

| Measured quantity | [Early](warm-checks/effects.csv) | [Mixed](mixed-checks/effects.csv) |
|---|---:|---:|
| Shortened predictions | 28 | 9 |
| Sum of direct correction doses | 5.74 × 10⁻¹¹ | 2.65 × 10⁻¹² |
| Largest scaled energy exchange change | 9.91 × 10⁻²¹ | 1.36 × 10⁻²¹ |
| Largest scaled impulse | 1.19 × 10⁻²⁴ | 2.81 × 10⁻²⁶ |

The sum counts intermediate estimates, including repeated material
solves. It is a conservative screen for fixed gas and a single
direct process, not a bound on the coupled evolution. The complete
gas energy row difference rounded to zero in these samples. The
separate exchange test still resolved nonzero changes. For a future
restart of this experiment the accumulated prediction budget would
need to be serialized or a new budget justified. These bundles are
for replay, not continuation of the flagship.

The [pulse veto](pulse-checks/effects.csv) protects a bright field
even if its remaining correction is very small. It cannot establish
accuracy at the onset of a sustained internal source. Internal
illumination, changing columns, the existing H⁻ cross-section cutoff
and the [missing direct molecular energy exchange](../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/README.md)
remain material limitations. Do not weaken the full-step controller
or use an old-field threshold alone.

[Reproduction instructions and data](reproduce.md)
