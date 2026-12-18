# Which radiation band slows the adaptive collapse calculation?

The [complete four-grid comparison](mesh/density/endpoint/fine/README.md)
separates the largest residual from the reason a Newton update
was shortened, including an offline test of the He²⁺ update.

The [continuous reuse test](reuse/README.md) checks the same 0.20
controller with fewer matrix builds. A bright LW pulse exposed a
slowdown that the original dark cloud had missed.

The [spatial study](mesh/README.md) repeats the LW check on 115 and
145 shells, including separate tests of the initial reconstruction.
The first time bracket shows appreciable sensitivity to the grid.

[Summary](results/summary.csv) · [Newton corrections by shell](results/ranking.csv) ·
[Physical histories](results/steps.csv) · [Endpoint comparison](results/comparison.csv) ·
[Heating and photodissociation](results/heating.csv) · [Cost](runtime.csv)

**Keep the final LW convergence test at 10⁻⁸.** In 895 accepted
steps there were 6,011 Newton corrections. LW had the largest error
before 1,416 of them. At every one at least one other ordinary equation
or the force balance still failed. Waiving the LW residual would have
saved zero corrections on this recorded path. A different iteration
path could change this result. The stronger prospect is reusing the
linear factorization when only radiation remains unconverged.

## Refining the moving cloud in physical time

All three runs reached 280,078.95 s from checkpoint 260 with zero
rejections. The two finer runs agree on inward motion at the marked
mass, but differ by 4.65 m/s. A central reversal remains unresolved.
The next comparison should refine the mass grid in the compression
region and bracket the front at common enclosed masses and times.

| Change limit | Steps | Pressure largest | Work largest | Corrections | LW largest | Central T (K) | Marked velocity (m/s) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.20 | 127 | 79 | 48 | 996 | 265 | 54,763 | +15.18 |
| 0.10 | 256 | 162 | 94 | 1,804 | 407 | 54,124 | −9.44 |
| 0.05 | 512 | 328 | 184 | 3,211 | 744 | 54,021 | −14.09 |

Measured changes shrink under refinement. The largest pressure
discrepancy was in shell 21 and the largest H₂ difference in shell 22
for both pairs. The [older two- versus four-part comparison](../README.md)
gave 47.4% and 0.0312 for those two quantities. The adaptive trials
use more steps and distribute them differently. These comparisons
cannot isolate the effect of placement at fixed cost.

| Change limits | Pressure difference | Absolute H₂ fraction difference | Largest temperature difference | Largest face velocity difference |
|---|---:|---:|---:|---:|
| 0.20 vs 0.10 | 7.76% | 0.005329 | 638 K | 98.1 m/s |
| 0.10 vs 0.05 | 1.78% | 0.001295 | 103 K | 37.4 m/s |

At the finest resolution, shell 21 acquired 4.188 × 10¹² erg/g
from artificial viscosity and 4.205 × 10¹² erg/g from pressure work.
The middle and fine runs bracket half the recorded viscous heating at
239,212–239,855 s and 239,076–239,397 s respectively. These intervals
overlap. Shell 22 has a total variation in H₂ abundance above 0.51
in each trial, while direct LW destruction there is below 2.74 × 10⁻¹⁴.
The front's sensitivity to time resolution warrants attention before
using small chemical differences to interpret the trajectory.

The maximum cumulative direct LW loss in any shell was below
4.11 × 10⁻⁶ of hydrogen nuclei. Counting only endpoints in the
10–10,000 K shielding range gives less than 2.68 × 10⁻¹¹. In that
range even the finest run reaches a gross absorption of 18.83 times
the shell thermal scale in one step while the absolute net LW
transfer stays below 4.29 × 10⁻¹¹ of the initial PV per step. Large
emission and absorption can balance. The small net result gives
no assurance that lagging either would be safe. For weak illumination
see the independent [guarded predictor tests](../../../../../../../../../../../lw-predictor/README.md).

## Verification and cost

Across all shells and accepted states, the peak normalized gas energy
error was below 7.12 × 10⁻⁹, radiation energy below 9.99 × 10⁻⁹,
momentum below 1.58 × 10⁻¹⁵, radiation flux below 4.58 × 10⁻¹⁶ and
H₂ line closure below 2.25 × 10⁻¹³. The largest discrepancy between
the independently reconstructed and recorded radiation divergence
was below 1.98 × 10⁻¹⁶ of the radiation balance scale. The maximum
whole-cloud energy ledger defect was 6.34 × 10⁻¹³ of the initial
thermal scale per step or less. With the sum of absolute energy
increments as denominator it reached 1.80 × 10⁻⁶. These are
discretized balance checks. A fresh process starting at coarse
step 123 reproduced all files of steps 124–127 byte for byte.

The finest trial advanced 102.7 physical seconds per elapsed second.
Its process took 2,727 s including compilation and output. Peak
resident memory across these trials was less than 1.64 GB per Julia
process. The three histories and cold repeat occupy 364 MB raw and
100 MB compressed in decimal units. The explorer profiles use 14.44 MB.
The [process log](runtime.csv) gives both the output log creation-to-last-write
span and the operating system timer. The latter reports implausibly short
elapsed times for the first two simultaneous processes compared with
their CPU times and log spans. Use the log spans of 766, 1,456 and
2,727 s as approximate elapsed times. Separate Julia package compilation
for the managed CLI has a much larger memory footprint and is excluded.

## Where Newton spends time

Radiation group 2, between 0.7551 and 11.2 eV, led 3,057 corrections
including 894 of 898 final corrections across nonempty line passes. Its upper edge is the lower edge
of LW. The Jacobian differentiates opacities and neighbouring fluxes
but holds the angular factors fixed. The nonlinear residual updates
those factors at every trial.

The [response experiment](response.csv) replays steps 42, 100 and
123 at each resolution. The samples use the same step numbers and
therefore cover different physical times. All are internal to the
coarsest history. They include the region approaching compression
and the interval close to its endpoint. These are selected examples.
Every unit Newton update in the first H₂ pass must match the recorded
score, other equations' maximum, force, limiting row and zone, central
temperature and first velocity. Re-evaluate just the residual with
the previous angular factors, keeping the new state, geometry,
opacities, column calculation and normalization. Of 66 corrections,
36 were followed by a failing group 2 maximum. In all 36 cases that
group's residual with the old factors was at most 3.26 × 10⁻⁹,
below 0.082% of its value with refreshed angles. A check with stale
angles would hide the remaining error. Keep refreshing them.

### Reusing a factorization

The [first-pass test](chord.csv) uses a modified Newton or chord
iteration. Once all 11 material equations and the force equation meet
the ordinary 10⁻⁸ test, build the full tangent and reuse its sparse
factorization with new right hand sides while those tests still pass.
The new residual uses fresh angles, opacities and momentum, and retains
the tighter 64-epsilon inventory check on acceptance. The logarithmic
helium equation keeps its original row scaling. No LW allowance is used.
There is no empirical stiffness threshold or maximum age for the matrix.
The trial requires descent or convergence for every full update.
It aborts if this fails.

| Measured scope | Control time | Reuse time | Time reduction | Allocation reduction |
|---|---:|---:|---:|---:|
| [First material and radiation pass](chord_perf.csv) | 25.70 s | 18.60 s | 27.6% | 28.0% |
| [Step including H₂ feedback](feedback_perf.csv) | 92.32 s | 83.07 s | 10.0% | 29.5% |

Each row sums 18 warmed pairs over the nine starting states, once
in each order. Both runs had 66 first-pass Newton corrections across
the nine distinct samples. Matrix builds dropped from 66 to 46.
Allocation counts are cumulative Julia bytes. The first comparison
uses the same diagnostic driver with and without reuse and checks the
ordinary solver's final raw residuals. The full-step comparison uses
the ordinary solver as the control. It includes H₂ line transfer and
all feedback passes, excluding output, startup and checkpoint I/O.
It tests matrix reuse only on the first pass. All subsequent passes
use the existing solver.

All nine [full control steps](feedback.csv) reproduced the archived
state and held line powers. Both execution orders gave identical
numerical comparisons. The new trial matched the number of line
passes, measured step change, temperature, pressure, density, velocity,
H₂ nucleus fraction and line powers. Maximum relative continuum energy
difference was 2.69 × 10⁻¹³ or less. Species differences normalized to
the number of hydrogen nuclei were below 5.45 × 10⁻²⁸. Every pair
was faster with reuse on this machine. A separate run from the pinned
solver archive reproduced all three diagnostic tables byte for byte.
The [first-pass repeat](chord_repeat.csv) saved 27.6% in elapsed time
and the [full-step repeat](feedback_repeat.csv) saved 8.3%. The two
full-step measurements both saved 29.5% in allocations.
The original clock series use the original numerical solver.
The [follow-up](reuse/README.md) tests a continuous evolution with
automatic fallback to the fresh tangent, a separate strong illumination
trial and cold restart.

## What the experiment measures

These are three independent 100-shell Lagrangian calculations starting
at Run 69 checkpoint 260. Time is in seconds after that state. The only
information used from the later trajectory is the requested duration
of 280078.94998916204 s, chosen to match the [previous
comparison](../README.md). The gas retains its mass, the origin stays
fixed, and the outer face keeps its imposed velocity. This uses
self-gravity, the prescribed dark halo, pressure, tensor artificial
viscosity, finite hydrogen inventories, six continuum groups and
iterated H₂ lines. H₂ line luminosity differences exchange energy
directly with the gas, independently of the infrared continuum group.

The restart imports zero H⁻ and H₂⁺ at the start of each trial.
The gas then evolves both species. The experiment omits the production
convection and turbulence equations, uses first-order implicit
chemistry and radiation, and has no spatial refinement. This is a
component test. The seed, equation of state, initial transient and
illumination history all limit its physical interpretation. It does
not establish the formation of a star or a trajectory from redshift 19.

### Choosing a step

1. Compute the instantaneous maximum over shells of absolute pressure
   work rate plus dissipative heating rate, divided by the old pressure
   times volume. Use the same viscous traction as the momentum equation.
2. Take the larger of that rate and the last accepted maximum change
   per second. Propose the limit divided by this rate and by √2, capped
   by the remaining duration. The safety factor lies halfway in log
   space between the full allowance and its bisection. Zero rate leaves
   just the remaining duration.
3. Solve and check the maximum of the absolute log changes in pressure,
   density and temperature and the sum of absolute pressure work and
   viscous heat divided by the original PV. The work term uses actual
   finite-volume motion. Expansion and dissipation cannot cancel.
   Bisect on a failed descent or an excess change. Keep failed attempts
   separate. Only accepted states update the compensated time and rate.

The limits 0.2, 0.1 and 0.05 form a refinement experiment. The
earlier four-part calculation reached about 0.19 in work and 0.27
in log pressure change. The limits measure state changes. They do
not estimate truncation error or directly protect against a chemical
or radiation transient with small pressure response. All final
balances retain the ordinary 10⁻⁸ target, independent inventory
and line checks, and the [previous radiation reconstruction](../README.md).
Independent arithmetic uses 64 machine epsilons for the predictor,
which recomputes spherical volumes, stresses and face products, and
8 for the accepted change using the saved work. The selected shell
and criterion must match exactly.

### Reading the data

- [Steps](results/steps.csv) lists accepted records. Step numbers begin
  at one. The driver index `n` counts completed steps before the solve.
  Positive velocities point out. For the marker at 3.3602668371598 ×
  10²⁷ g, assume uniform shell density to locate the radius and linearly
  interpolate the two bounding velocities. The marker has no dynamical role.
- [Shell budgets](results/heating.csv) reports cumulative signed energy
  gains in erg/g. Positive `line` heats the gas. `group3` is the LW
  contribution derived from storage and transport. The three heating
  quantiles bracket when 10%, 50% and 90% of the viscous heat deposited
  during the recorded interval has accumulated. Empty bounds indicate
  zero deposition. No within-step interpolation is used.
- H₂ and H₂⁺ abundances are fractions of hydrogen nuclei. `forward`
  sums direct modeled LW losses with endpoint shielding. `cool` restricts
  those increments to final temperatures of 10–10,000 K. `averaged`
  substitutes a shell-averaged shielding factor offline. `variation`
  sums absolute changes in H₂. None of these measures net chemical
  response to disabling the group.
- `lw_step_pv` and `lw_sum_pv` are the maximum and sum over time of
  absolute net group 3 energy transfer in units of the shell's initial
  PV for each step. `lw_cool_pv` requires both temperatures within
  10–10,000 K and is blank when no step qualifies. `absorption_cool`
  measures gross group absorption divided by the initial number of
  H nuclei times kT. `exposure_cool` uses the larger of the two
  unshielded endpoint rates times the duration. Both use the same
  two-temperature selection. These diagnostics have different denominators.
- [Differences](results/comparison.csv) gives the largest endpoint
  discrepancy among all shells and its location. Relative differences
  use the finer value as denominator. Remaining units are cgs.
  [Ranking](results/ranking.csv) counts leading residuals at each
  Newton correction and at the last correction of each nonempty
  line pass. Rows 12–17 are radiation groups 1–6. `lw_alone` tests
  whether all other ordinary equations and momentum already pass.
  It is a necessary condition for shortening the recorded solve by
  changing only the LW acceptance threshold.

## Reproduce

Use the [paired environment](../../../README.md#reproduce), the
solver repository `$IV`, and the H₂ and CIA table directory
`$TABLES` matching the SHA-256 values in the seed. From the verification
tree the first command checks the saved files, reconstructs all step
decisions and balances, checks the cold continuation, and regenerates
the measurements and binary explorer data. The second serves these data
on their own. The optional last command also repeats the numerical
experiments serially with the pinned Julia sources.

```bash
bash test/verify_ion_clock.sh "$OUT/check"
bin/titan explore --cloud-clock "$OUT/check/view"
bash test/verify_ion_clock.sh "$OUT/rebuild" "$IV" "$TABLES"
```

Solver revision `4a8c9a74` and driver `c47648a9` use Julia 1.12.6 on
Apple silicon, optimization level 1, one thread per process and one
BLAS thread. Reproducing checkpoint bytes requires matching the runtime
signature. The rebuild uses verification revision `ec79dabb`, which
adds the three diagnostics to the unchanged Julia driver. Each checkpoint pins the seed, boundary, 80 solver and
environment files and 33 driver files. Compare the two Float64 clock
words, last accepted change rate, mass grid, state, radiation, line
power and all other saved outputs. The viewer files use little-endian
Float64 values and contain only the verified diagnostic fields.

Raw records and saved states are in [0.2](level1.tar.xz),
[0.1](level2.tar.xz), [0.05](level3.tar.xz) and
[restart](restart.tar.xz). The [checksums](archive.sha256) identify
the raw archives and the measured diagnostic and performance records.

### Lossless storage

The three level archives group files by table name and then by step
number. This puts similar decimal records close together for XZ.
The standard tar extraction commands still work. Compared with
`b9539d19`, the three archives together fell from 99,558,804 to
85,179,324 bytes. All 9,851 files matched byte for byte. The clock
audit above reproduced the saved summaries and profile hashes at
127, 256 and 512 steps, including the separate restart comparison.

To apply the same
packing to a future step archive, run from the verification checkout
with Python 3.11 or later and choose a new output path.

```bash
python3 -B scripts/repack_steps.py "$OUT/source.tar.xz" "$OUT/packed.tar.xz"
```

The command uses one compression thread and temporary disk space for
one uncompressed tar. It verifies the paths, file types, modes, sizes
and SHA-256 digests of the extracted contents without parsing numbers.
It rejects duplicate paths, links and sparse files. Keep the smaller
verified archive and record its new archive checksum. The compressed
byte stream can vary with the encoder version.

To get the verification scripts without downloading every archive,
use a sparse checkout. A full clone retains the previous copies.
Select additional data directories when needed. Some optional solver
rebuilds use historical commits and require fetching more history.

```bash
git clone --depth 1 --filter=blob:none --sparse --single-branch \
    --branch science-red-verification \
    https://github.com/yipihey/titan.jl.git titan-verification
git -C titan-verification sparse-checkout set scripts test
```
