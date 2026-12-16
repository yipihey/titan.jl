# Radiation work across the moving compression region

The [longer four-part trial](crossing/README.md) measures how viscous
heating changes across the passage and finds an independent precision
limit after 293 in the outer cloud. It records seven failures and tests
the next algebraic form of the work on the same inputs.

[Compare the histories](results/replay.html) · [All accepted steps](results/steps.csv) ·
[Front diagnostics](results/front.csv) · [Refinement](results/comparison.csv) ·
[Velocity budgets](results/budget.csv) · [Individual impulses](results/impulses.csv) ·
[Correction counts](results/cost.csv) · [LW limits](results/limits.csv) ·
[H₂ photodissociation](results/dissociation.csv) ·
[Gas energy by shell](results/heating.csv) ·
[Process measurements](runtime.csv) · [Raw trials and checkpoints](trials.tar.xz)

All 351 accepted substeps across five integrations pass the independent
balance tests. The largest scaled errors are 9.98 × 10⁻⁹ in radiation
energy, 9.78 × 10⁻⁹ in gas energy, 1.64 × 10⁻¹⁵ in momentum and
4.37 × 10⁻¹⁶ in the radiation flux equation. H₂ line closure reaches
2.16 × 10⁻¹³ or better. The direction of motion near the centre still
depends on the timestep. These experiments establish equation accuracy
for this discretization only.

## Can a weaker Lyman–Werner test save work?

Keep the final LW check at 10⁻⁸. In accepted steps LW had the largest
residual before 1,549 of 3,679 Newton corrections. Only once did the
other ordinary equations and the force residual already pass. This
was shell 36 in the second line pass of the first half interval from
255, in the run starting at 254. The LW residual was 1.00155 × 10⁻⁸.
One correction remained. Even removing the LW energy check entirely
would identify the same single candidate in these recorded iterates.
The tighter inventory constraint and the local energy and chemistry
budgets could still disqualify it. A changed solver can also follow a
different path through the iterations.

The three rejected attempts each took 64 corrections before a retry
with two half steps. Their smallest recorded non-LW errors including
the force equation were 0.902, 0.718 and 0.876. The limits table
includes each rejected attempt's final observation at the iteration
limit. The correction table counts only accepted attempts.

The [guarded LW comparison](../../../README.md) tests actual solves
with a 10⁻⁶ allowance. These new trials all use strict checks and
prescribed clocks. They cannot measure the adaptive controller's
response. For [intermediate predictions](../../../../../../../../lw-predictor/stage/README.md),
bound both accumulated dissociation and energy errors per shell and
veto the shortcut for rising illumination.

### How much H₂ does LW destroy?

From the 260 start through 278, shell 21 has the largest H₂ discrepancy
at the final clock. Direct LW destruction is tiny there at all three
resolutions. All entries below refer to fractions of hydrogen nuclei.
Total variation adds the absolute changes in the H₂ fraction between
successive accepted states.

| Parts | Total variation | Forward LW loss | Loss with averaged shielding |
|---:|---:|---:|---:|
| 1 | 0.42665 | 1.17 × 10⁻¹³ | 1.62 × 10⁻¹³ |
| 2 | 0.44175 | 9.42 × 10⁻¹⁴ | 1.33 × 10⁻¹³ |
| 4 | 0.47258 | 1.17 × 10⁻¹³ | 1.61 × 10⁻¹³ |

For each accepted substep, sum the H₂ column from the outer boundary
through the current shell using its new radius and abundance. With
Titan's band coefficient C_LW and shielding function f, the implicit
forward contribution to the magnitude of the loss is

    exposure = Δt C_LW E_LW f(N_H₂,T)
    forward  = exposure × 2 n_H₂ / n_H,tot

All inputs are evaluated at the end of that substep. In the table
file, each row sums from the selected start through the given last
clock. The two reporting periods overlap. The `cool` column counts
only endpoints at 10–10,000 K. The largest cumulative cool loss
across all shells and trials is 4.93 × 10⁻¹¹ or less. Including hotter
states gives a maximum of 6.10 × 10⁻⁶ in shell 19 of the 254 two-part
trial through 303. Values at high temperatures extrapolate the model.

The `averaged` column integrates the same shielding law across the
shell at fixed temperature and radiation density. This sensitivity
check changes the cumulative loss by at most 1.75 × 10⁻⁶ in absolute
fraction over these histories. Neither estimate includes the reverse
reaction, changes to the field or indirect gas heating. These values
cannot bound the response of the coupled system to removing LW.

### Which terms explain the sensitivity in shell 21?

The [gas energy budget](results/heating.csv) separates storage from
the contributions to it. Positive contributions add specific energy
to the gas. All entries are in erg/g from 260 through 278.

| Parts | Change in gas energy | Pressure work | Artificial viscosity | LW group |
|---:|---:|---:|---:|---:|
| 1 | 1.0343 × 10¹² | 9.657 × 10¹¹ | 6.866 × 10¹⁰ | −0.45 |
| 2 | 1.0711 × 10¹² | 9.562 × 10¹¹ | 1.148 × 10¹¹ | −0.84 |
| 4 | 1.1479 × 10¹² | 9.503 × 10¹¹ | 1.977 × 10¹¹ | −2.00 |

Halving the timestep from two to four parts adds 7.686 × 10¹⁰ erg/g
to stored energy here. Viscous heating increases by 8.284 × 10¹⁰ erg/g
while pressure work decreases by 5.982 × 10⁹ erg/g. The final interval
from 277 to 278 supplies about 65% of the four-part viscous heat.
The shock can reach this mass at different times in the three solutions.
Test its timing, width and integrated heating over the entire passage
under time and mesh refinement before changing any viscosity coefficient.

Use the actual pressure work −(P_old + P_new) Δ(1/ρ)/2 and divide
viscous work by shell mass. The `line` column uses the signed H₂
luminosity difference applied to the gas solve. Each continuum group
contributes −(ΔE + div)/ρ_new, including the low part of the IR energy
and the moving volume correction in `div`. This measures the net energy
assigned by the discrete joint balance. Directly subtracting gross
emission and absorption can lose precision. `group3` denotes LW.
The `error` column accumulates signed storage minus contributions.
The solver tests the error on each substep relative to the local
thermal scale. Small terms in this table can lie below that accuracy.

## Why the original group 6 check failed

The [earlier trials](../README.md) exposed loss of precision between a
bright shell and a dark neighbour. The mechanical work from a shared
pressure and the work transferred to the moving gas can nearly cancel.
The small remainder matters to the dark shell's radiation balance. This
test uses the existing six groups, chemistry, gravity and H₂ transfer.
The same solver revision evolves each cloud. The pressure, gas force,
flux and convergence targets are unchanged.

On interior faces where the existing angular tie weight is exactly zero,
let L and R denote the two group pressures including their spherical
factors. Write A for swept area, v for face speed, m and M for the
left and right masses, C for the speed of light and B for the background
pressure correction. Let I and I₀ denote the current and old inertia
coefficients in the flux solve. The first moment gives

    J = I₀ F₀/C − I F/C
    (m+M) χ F/(2C) = A (L − R) + J

The shared pressure work is W = A v [(M L + m R)/(m+M) + B].
The terms entering the left and right energy divergences are

    +W + m v χ F/(2C) = v [ A (L+B) + m J/(m+M)]
    −W + M v χ F/(2C) = v [−A (R+B) + M J/(m+M)]

The solver evaluates the right sides, retaining transient flux storage.
Their sum is the radiative power transferred to the velocity degree of
freedom at that face, to roundoff. A blended or tied face uses the actual
flux and the shared pressure directly because its momentum equation
contains an angular constraint. The imposed outer velocity has no evolved
half-cell momentum. This reduction applies only where the solver
eliminates flux through the first moment. A Newton iterate with independent
flux unknowns need not satisfy that identity.

The 256-bit unit reference forms W and the force separately for either
direction of motion, unequal shell masses and either side brighter by
30 decades. The cloud checker solves the original opaque momentum
equation again using 50 decimal digits, with recorded closure and opacity,
and sums the original large terms before rounding. It also checks the
reported flux, pressure, force and divergence. Both the solver's
divergence and the independent reconstruction must satisfy the unchanged
10⁻⁸ group energy tolerance. The check on the gross face terms remains
16 times Float64 epsilon.

### Reading the error columns

* `stored` uses the divergence recorded by Julia. `rebuilt` uses the
  independent face calculation. `group` is the larger over all shells
  and bands. `roundoff` measures their maximum divergence difference
  divided by the same equation scale.
* `rounded` uses separately rounded pressure work and force inputs
  from the CSV. This was the previous independent diagnostic. Even
  summing these fields at 50 digits cannot restore bits already lost.
  This diagnostic exceeds 10⁻⁸ on three substeps, reaching 1.130 × 10⁻⁸.
  The largest scaled difference between the stored divergence and
  the independent calculation is 1.90 × 10⁻¹⁶. Use the saved divergence for a
  balance or reconstruct the face from the momentum equation.
* `front.csv` includes the original first failed state in each affected
  trial. Re-evaluating the four earlier trials with the new independent
  check gives the following record. The original 260 start with one
  part per interval passes through 303. The previous report used the
  rounded fields and its validity limits are superseded here.

| Earlier start | Parts | First failed substep | Shell | Group 6 error |
|---|---:|---|---:|---:|
| 254 | 1 | 275 → 276 | 23 | 1.244 × 10⁻⁸ |
| 254 | 2 | 273 → 274, second half | 23 | 1.655 × 10⁻⁸ |
| 260 | 2 | 272 → 273, first half | 21 | 1.024 × 10⁻⁸ |

The corresponding residuals after the change, in table order, are
2.99 × 10⁻¹⁵, 3.91 × 10⁻¹⁶ and 4.12 × 10⁻¹⁶. The later failure
in the 260 two-part run's first half after 273 drops to 6.84 × 10⁻¹⁷.
These comparisons follow matching shells and times in independent
integrations.

## Physical time and force balance

The experiments start from the original Run 69 states with zero H⁻
and H₂⁺, and evolve the 100 shells from the origin. Each subsequent
archived step supplies only the target clock. The four-part run from
260 covers the difficult interval through 278. The other runs go to
303. These experiments use backward Euler for chemistry and continuum
exchange with centred mechanical work. Local residuals measure how
well the discrete equations were solved. Temporal truncation error
requires separate refinement checks.

At checkpoint 278 the original 260 start gives these results. The
compared mass is 3.36027 × 10²⁷ g. It lies between faces 7 and 8.
Radius assumes constant shell density and velocity interpolates in
radius. The central temperature refers to the first gas shell.

| Nominal parts | Central T (K) | Velocity at marked mass (m/s) | Face 8 velocity (m/s) |
|---:|---:|---:|---:|
| 1 | 46,573 | −121.26 | −137.35 |
| 2 | 56,941 | −0.52 | −0.91 |
| 4 | 60,080 | +41.95 | +47.04 |

Going from two to four parts, the pressure contribution at face 8
increases by 3.500 km/s. Gravity contributes an additional −3.450 km/s.
Viscosity contributes about −2.22 m/s and the radiation force changes
the speed by less than 0.001 m/s. This separates direct momentum terms.
The influence of radiation and chemistry through the gas pressure is
included in the pressure term. The sign of the motion remains unresolved.

The largest absolute difference in H₂ fraction at this clock occurs
in shell 21. It grows from 0.0151 for one versus two parts to 0.0308
for two versus four. The largest single-step absolute change in log
density through this clock is 0.514, 0.325 and 0.185 respectively in
shells 19 or 20. A finer calculation should resolve this compression
and measure the phase and width of the molecular transition. These
data do not establish when a hydrostatic core forms.

At 303, 534,506.07 s after 254 and 280,078.95 s after 260, the
velocity at that same mass still depends on start and resolution.
Positive velocity points outward. Compare central temperatures within
each start because the two central shell masses differ.

| Start | Nominal parts | Central T (K) | Velocity (m/s) |
|---:|---:|---:|---:|
| 254 | 1 | 57,743 | +159.90 |
| 254 | 2 | 56,595 | +55.35 |
| 260 | 1 | 59,660 | −0.60 |
| 260 | 2 | 56,172 | −80.04 |

The four-part run covers 216,891.39 s from 260. The five processes used
425–710 CPU seconds each including compilation and output, with peak
resident memory of 1.60–1.72 GB. The timing table reports user and
system CPU seconds separately. The independent restart from 272
reproduced the rejection, both accepted halves and the checkpoint
byte for byte.

The step table reports cgs units. `n` is the left clock. `i/N` is the
fraction of the interval completed after any retries. `parts` is the
nominal subdivision. `seconds` is relative to 292. The `change_` columns
use maxima over shells of absolute log changes in density and temperature
and absolute changes in hydrogen nucleus fractions for H₂ and H₂⁺.
The comparison table reports maximum absolute differences at identical
clocks except for radius, gas pressure and LW energy, which use fractional
differences relative to the finer member. The budget sums impulses per
unit mass in cm/s from 260. The explorer converts to m/s.

## Reproduce

Use the [same inputs and environment](../README.md). The first command
rechecks the previous archive and builds the new tables and replay in
a fresh directory. The optional numerical rebuild uses the original
Julia driver files from verification revision `8d28171f`, the solver
from `a7876962` and the pinned manifest. It reruns each trial separately
and compares the raw files. The independent continuation starts at
checkpoint 272 of the 260 one-part run. Compare the failed attempt,
both half steps and the cold checkpoint including its state hash.

```bash
bash test/verify_ion_paired.sh "$OUT/check"
node test/ion_paired_view.cjs "$OUT/check/results"
python3 -B test/test_explorer_server.py
bash test/verify_ion_paired.sh "$OUT/rebuild" "$IV" "$TABLES"
```

The browser test uses Playwright with Chromium. The explorer server
publishes the immutable page at the relative path `paired.html` only
when `paired_sha256` matches the file. The archive and checkpoint
directories remain private. The replay contains the step and budget
tables, with separate downloads for each.
