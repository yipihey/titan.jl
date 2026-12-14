# Wide z = 19 control with time-dependent infrared transport

Run 56 starts from the blue curves in [ABN02 Figure 2](../z19.md).
The [complete archive and replay checks](surface/stop/README.md)
cover 366 states through the wall time limit at 4.355 Myr.
**Treat this trajectory as a diagnostic.** The [surface and force
audit](surface/README.md) finds an infrared transport error in
opaque gas near the first protostar flag. The [neutral HD cycle](three-body/hd-cycle/README.md)
also fails detailed balance. [Three coupled intervals](three-body/hd-cycle/coupled/README.md)
show small changes in temperature under one isolated rate change.
The accumulated error in collapse time and composition is unknown.
There is no state transfer to or from the [red experiment](../continuum/angular/continued.md).
The red curve samples a later cloud with inward gas velocities. Here
the initial outward flow is in the source data. In particular, the
maximum sampled outward speed is 0.209 km/s **at initialization**.

## What entered the calculation

The [face audit](initial.csv) checks the mass profiles, static halo,
velocities, temperature, species, radiation bath and boundary. The grid
starts at zero with first positive radius 0.03 R☉. Gas mass is 20,000 M☉
within 86.908 pc, enclosing 463,445 M☉ of static dark matter. This
extent includes gas outside the temperature peak, with a maximum
sampled temperature of 1,001 K in shell 96 and 750 K in shell 100.
The original [22.55 pc domain](../z19.md) missed this decline.
The gas mass curve itself extends to 39,815 M☉. The chosen reservoir
retains the last plotted H₂ fraction beyond 11,194 M☉, velocity beyond
19,667 M☉ and temperature beyond 19,987 M☉. Continued inflow at fixed
conditions and the 54.5 K bath are assumptions.

The inner pressure reconstruction retains the signed velocity, T and
H₂ profiles as functions of mass and includes gas and halo gravity.
It is applied once. No nonthermal pressure is inferred from the
three-dimensional averages. The calculation includes convection,
explicit coupled H₂ lines, collision-induced absorption, compatible
gravity work and time-dependent group 1 transport. Unlike Run 55,
the boundary work in the energy audit uses the angular pressure.

## Separating two sources of sensitivity

The fit ends at the first face enclosing the mass at maximum outward
speed (72.48364 M☉, or 0.84104 pc in panel B). At 100 shells this
is face 83 at 1.07517 pc. The [first survey](grid.csv) repeats that
selection on nested meshes. The [second survey](same.csv) fixes the
original physical face and verifies both its radius and mass exactly
at every resolution. Each refinement halves the logarithmic spacing
outside the first sphere. These are initial states only.

| Shells | First enclosing mass (M☉) | Fitted pressure / gravity | Same face, pressure / gravity | Same face, central density (g/cm³) |
|---:|---:|---:|---:|---:|
| 100 | 126.80 | 0.73423 | 0.73423 | 3.4081e−21 |
| 199 | 94.69 | 0.77774 | 0.76957 | 3.4225e−21 |
| 397 | 81.67 | 0.81992 | 0.80018 | 3.4965e−21 |
| 793 | 75.84 | 0.85820 | 0.81406 | 3.5363e−21 |

The fit solves for a common fraction of each gravitational pressure
drop subject to the prescribed enclosed mass. Both the shell weights
and the exterior pressure sample depend on resolution even at a fixed
face. The inferred pressure fraction changes by 0.080 with the face
fixed and by 0.124 when reselecting the face. A single coarse trajectory
does not establish the physical collapse time.

The initial [measured pressure moment](first/core.csv) divided by the
gravity magnitude is 0.73423119. Ten innermost faces give identical
pressures on either side at machine precision. No initial interior
face has inward gas pressure acceleration. Pointwise force balance at
the centre remains unresolved. In the history, core quantities use
the **initial** fit radius. For the velocity diagnostic, split each
current shell mass equally between its faces and sum half that mass
times the squared change of velocity since initialization. This
includes the inner half of the dual cell at the fit edge. It measures
all velocity changes there, including real motion.

## First comparison at 1,370.42 years

The [23 accepted steps](first/solver.csv) reached 43,247,019,539.667015 s
with zero low part, the same time as Run 40. The domain, discretization
and transport differ. This comparison cannot attribute changes to any
one of those differences. All 24 checkpoints passed the [prefix
checks](first/prefix.sha256) and the phone explorer matched every
published diagnostic and all 1,276,800 profile bytes.

The [core history](first/core.csv) records a maximum absolute speed
change of 68.82 cm/s at face 81, including both inward and outward
changes. The support moment falls from 0.73423 to 0.73243. The enclosed
gas mass at the fit radius decreases by 0.06946 M☉. Central temperature
reaches 174.809 K. The two adjacent temperature differences across
the first three shells remain below 1.8e−10 K in magnitude. Shell 95
supplies 15.69% of the positive H₂ cooling at the endpoint. The
outer reservoir is coarsely sampled. These results only test startup.

The [stage reconstruction](first/lines.csv) recovers 3.3313e43 erg
of escaped H₂ energy. The held energy minus escape is −6.45e31 erg.
The total energy imbalance is −9.95e38 erg, or −0.00299% of the
escaped energy. The sum of absolute imbalances is 3.43e39 erg.
The two measures of error have different meanings. Matching the
line powers does not establish closure of the full energy budget.

There were 69 line transfers, 285 GMRES iterations and no rejected
steps. The step driver took 395.36 s, of which 296.09 s were spent
on the first step including compilation. Subsequent steps averaged
4.51 s. [Peak resident memory](first/status.toml) was 6.60 GB
including compilation, still high for 100 shells.

## Reaching the initial density of the red calculation

Run 56 resumed from the verified step 23 checkpoint. The [new hashes](crossing/prefix.sha256)
cover steps 24–72. The original prefix, including diagnostics and the
stage ledger, remained byte-identical. All times in this section start at
the blue profile. This is a 100-zone test with a fixed halo and imposed
inflow. Convergence in time and space remains open.

| Step | Age (Myr) | Central density (g cm⁻³) | Central temperature (K) | Δt / central free-fall time |
|---|---:|---:|---:|---:|
| 35 | 0.1644 | 3.582e−21 | 173.14 | 0.049 |
| 36 | 0.2221 | 3.504e−21 | 167.80 | 0.051 |
| 68 | 3.7258 | 1.339e−18 | 100.87 | 1.492 |
| 69 | 3.8074 | 2.129e−18 | 101.29 | 1.789 |
| 72 | 4.0276 | 8.860e−18 | 108.13 | 3.008 |

The [central density](crossing/core.csv) declines between steps 35
and 36. By step 38 the mass inside the original pressure fit is
8.68 M☉ below its initial value. By step 45 the region has regained
that mass. The central and third shell temperatures stay within
2.87e−10 K of the second through step 72. No shell supplies more
than 15.70% of the positive H₂ line cooling over steps 0–72.

The first [peak-density bracket](crossing/peak.csv) for the
[red initial central density](../continuum/angular/continued/core.csv)
of 1.85161e−18 g cm⁻³ is steps 68–69. The central density crosses
within the same interval. The maximum moves from shell 8 to 9,
exceeding the central value by less than two parts in 10¹¹ in both
outputs. The centre is about 101 K compared with 254 K in the red
initialization. The [panel comparison](crossing/abn.csv) uses step
69 at its own time, 5.19 Myr before the nominal 9 Myr interval to
the red profile. Matching one density does not establish the same
thermodynamic history, velocity field or elapsed time.

The [free-fall reference](crossing/acoustics.csv) is √(3π / 32Gρ)
at the accepted central gas density. It omits pressure and halo forces.
The timestep spans 1.67 free-fall times evaluated at the bracket
density. The [local Jeans length](crossing/resolved.csv) at step 69
is at least 20.49 radial widths where measurable, with the minimum in
shell 77. The pressure moment through that shell is 1.002 times
the magnitude of gravity. The net moment including transport is
−0.0367 times that magnitude. Close balance can slow evolution.
Neither this force ratio nor the local length comparison establishes
that a large implicit step resolves the trajectory.

### Molecular rates and energy

The [net neutral three-body rate](crossing/central.csv) first exceeds
positive H⁻ production between steps 70 and 71 at central hydrogen
nuclei densities of 1.54e6 and 2.51e6 cm⁻³. At step 72 it accounts
for 74.55% of central net production and only 0.212% of the
[volume-integrated net rate](crossing/integrated.csv). The central
H₂ fraction is still 0.001552. A dominant production channel does
not indicate a fully molecular core. At the same step the maximum
Δt / local H₂ chemical time is 0.02935. This ratio concerns the
net molecular rate and cannot validate thermal relaxation or the
individual forward and reverse reactions.

At each of the 7,200 shell endpoints through step 72 the infrared
line term is exactly the sum of HD and atomic emission with their
corresponding absorption. Explicit H₂ line loss enters the gas row
separately. This checks the accounting in this configuration. It
does not validate the collision rates or spectral approximation.

The [infrared measurements](ir/balance.csv) give `hd_source` in
erg cm⁻³ s⁻¹ and `hd1` as the fraction of deuterium nuclei in HD.
Divide the source by the [central gas density](ir/central.csv)
and compare with minus `line` at the same step. Positive losses
cool the gas. The gas term `exchange` already includes HD.

| Step | D in HD | HD loss (erg g⁻¹ s⁻¹) | H₂ loss (erg g⁻¹ s⁻¹) | Compression (erg g⁻¹ s⁻¹) |
|---:|---:|---:|---:|---:|
| 68 | 6.96% | 0.0011472 | 0.000013941 | 0.0011662 |
| 69 | 7.30% | 0.0012221 | 0.000014453 | 0.0012753 |

Thus HD cooling nearly balances the compression term in the central
shell at the density crossing. These instantaneous rates cannot
establish the integrated cause of the temperature difference from
the red profile. Fractionation, the HD cooling function and timestep
sensitivity deserve independent checks.

Over steps 1–72 the [stage reconstruction](crossing/lines.csv)
including the [first segment](first/lines.csv) gives 2.93943e47 erg
escaped in H₂, with held minus escaped energy +7.60e39 erg. Signed
total energy imbalance is +1.64e43 erg, 0.00560% of the escape.
The sum of absolute imbalances is 2.31e43 erg. The [driver](crossing/cost.csv)
took 352.5 s for step 24 including compilation, then 254.1 s
for the next 48 steps with 1,122 GMRES iterations, 144 line transfers
and no retries. The public explorer matched the first 81 published
frames. On steps 24–72 the maximum relative error of the browser
cloud net rate was 7.95e−7 against checkpoint radii.

## Is the HD abundance consistent with chemical exchange?

The [offline comparison](ir/exchange.csv) freezes H, H⁺, H₂ and
temperature in shell 1 at each saved state. The first model includes
charge exchange and ionic fractionation. Its per-particle rates
in s⁻¹ are a and b for D ⇌ D⁺, and c and d for D⁺ ⇌ HD, forward
and reverse respectively. Equilibrium weights for D, D⁺ and HD
are bd, ad and ac. The two decay rates have sum a+b+c+d and
product bd+ad+ac. The reported times are their reciprocals.
The second calculation adds e and f for D ⇌ HD via neutral
collisions and solves for a stationary distribution. Pairwise
balance need not hold around this cycle.

| Step | T (K) | Simulated HD/D total | Ion pairs only | With neutral pair |
|---:|---:|---:|---:|---:|
| 0 | 174.82 | 0.000010 | 0.009128 | 0.009128 |
| 36 | 167.80 | 0.010986 | 0.011403 | 0.011402 |
| 69 | 101.29 | 0.073004 | 0.078129 | 0.078129 |
| 72 | 108.13 | 0.069969 | 0.063219 | 0.063212 |
| 90 | 471.60 | 0.009467 | 0.016417 | 0.009467 |

Initialization prescribes an HD seed nearly three orders of
magnitude below this stationary estimate. The initial slow exchange
time is about 3,050 yr. This is a separate potential sensitivity
from mechanical remapping. At step 69 the slow mode takes 166,350 yr
and the accepted interval spans 0.49 of that time. By step 90 the
ionic and neutral contributions to the HD fraction derivative are
+6.62e−13 and −6.47e−13 s⁻¹. Their cancellation makes a single
formation channel a poor proxy for the net rate.

This diagnostic reuses Titan's rate coefficients. It omits changes
in the hydrogen bath, transport, other ionization and recombination,
the H⁻ channel, three-body reactions and photodissociation.
Agreement tests the expected partition in this reduced system only.
No initial abundances or solver rates were adjusted. The HD LTE
and low-density cooling tests use [Coppola et al., Table 1](https://academic.oup.com/view-large/17316599)
and [Grackle's HDlow_rate](https://github.com/grackle-project/grackle/blob/main/src/clib/rate_functions.c).

After verifying the step 90 prefix in the origin check below, run
the exchange test and regenerate the data with the archived solver.

```sh
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" test/hd_balance.jl
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" test/check_hd_exchange.jl
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/cloud_hd_exchange.jl "$RUN" "$check/data/prefix.sha256" "$check/exchange.csv" 90
cmp "$check/exchange.csv" "$record/ir/exchange.csv"
```

### Probing fractionation in the explorer

Append `?run=run56&view=hd` to the explorer base URL for this run
ordering. The history opens on the central HD fractionation factor
`xHD / xH2`. Here xHD is the fraction of all D nuclei in HD and xH2
is the fraction of all H nuclei in H₂. The factor rises from
0.0100 initially to 49.31 at step 69 and declines to 1.109 at
step 90. This dimensionless factor is distinct from the ratio of
the two cooling rates. Use the history selector to inspect the raw
D fraction in HD or to follow the zone of maximum density. The
radial plot and profile CSV give the factor in every shell. Missing
HD data and zero H₂ leave a gap. The log plot omits zero values.

The 375 × 812 browser check compared 1,000 shell samples in Run 56
and 1,200 in Run 55 against the verified checkpoints, including
both parts of each time. Maximum relative errors in the ratio
were 9.92e−8 and 9.27e−8 respectively, within rounding of the two
input fractions to Float32. The peak is the first maximum at
stored log-density precision. Run 55 step 39 exercises a peak in
zone 117, away from the centre.

For replay set BASE to the served root including the trailing slash.
Adjust the run names if serving the archives in a different order.
Use the step 104 pin below and the [step 112 red pin](../continuum/angular/continued.md#second-wall-time-stop)
as RED_PIN. The test uses Playwright and Chromium.

```sh
python3 -B test/check_cloud_hd.py "$RUN" "$check/later/prefix.sha256" \
  0 23 35 36 68 69 72 74 90 104 > "$check/z19.csv"
python3 -B test/check_cloud_hd.py "$CHILD" "$RED_PIN" 27 39 59 78 93 112 > "$check/red.csv"
node test/explorer_hd.cjs "${BASE}?run=run56&view=hd" "$check/z19.csv"
node test/explorer_hd.cjs "${BASE}?run=run55&view=hd" "$check/red.csv"
```

## Timestep checks on the remapping wave and density crossing

Each check starts at its own preceding checkpoint. One unsplit
step reproduces the entire saved state exactly. Subsequent replays
divide that same interval into 2, 4 or 8 parts. Both components
of the final time match. No substep is taken from a different
trajectory. These are local error checks on the 100-shell mesh.

| Step | Substeps | Central T (K) | First face u (cm/s) | Connected outward faces | Escaped H₂ (erg) |
|---:|---:|---:|---:|---:|---:|
| 36 | 1 | 167.8012 | +2.21066e−5 | 85 | 1.439064e45 |
| 36 | 2 | 167.4609 | +2.22757e−5 | 85 | 1.438995e45 |
| 36 | 4 | 167.3948 | +2.07794e−5 | 85 | 1.438978e45 |
| 36 | 8 | 167.3995 | +2.03264e−5 | 85 | 1.438974e45 |
| 69 | 1 | 101.2923 | −1.30684e−4 | 0 | 1.012064e46 |
| 69 | 2 | 101.5412 | −1.30413e−4 | 0 | 1.011968e46 |
| 69 | 4 | 101.6103 | −1.30530e−4 | 0 | 1.011944e46 |
| 69 | 8 | 101.6307 | −1.30581e−4 | 0 | 1.011938e46 |
| 74 | 1 | 120.0291 | −1.64696e−4 | 0 | 9.451096e45 |
| 74 | 2 | 120.1310 | −1.64200e−4 | 0 | 9.446964e45 |
| 74 | 4 | 120.1835 | −1.64135e−4 | 0 | 9.445955e45 |
| 74 | 8 | 120.1998 | −1.63910e−4 | 0 | 9.445706e45 |

At step 35 the first positive-radius face moved inward at
6.17e−6 cm/s. The [reversal](ref36/centre.csv) persists at all
four resolutions. Count only successive positive velocities from
that first face, excluding the origin. The first speed decreases
by 8.05% between the coarsest and finest endpoints. Its changes
are nonmonotonic. The [temperature changes](ref36/resolution.csv)
also change sign. The origin remains stationary and neither
neighbour of shell 2 differs from it by more than 1.8e−10 K.
At [face 82](ref36/momentum-audit.csv) the finest replay slows
an existing outward flow from 9,130 to 3,818 cm/s. Gravity exceeds
the outward pressure acceleration over this interval.

At the [density crossing](ref69/resolution.csv), subdivision raises
central T by 0.3384 K and density by 0.204%. The last doubling
changes T by 0.0204 K. The [central motion](ref69/centre.csv)
remains inward. The [face 77 momentum budget](ref69/momentum-audit.csv)
has mean gravitational and pressure accelerations of −3.44983e−8
and +3.44118e−8 cm/s² with eight substeps. The advective contribution
is −1.53926e−9 cm/s². Include the change in dual mass to obtain the
mean velocity derivative of −8.99e−10 cm/s². The energy imbalance
drops from 1.57e42 to 2.36e40 erg. The single interval cannot
explain the temperature gap to the red input or bound accumulated
error in the collapse time.

Step 74 spans 4.12 central free-fall times evaluated at its final
density. The [eight-part replay](ref74/resolution.csv) increases
central density by 0.298% and T by 0.171 K relative to the unsplit
step. Central H₂ fraction decreases by 0.327% and escaped energy by
0.057%. The energy imbalance falls from 5.13e42 to 7.37e40 erg.
The [face 75 momentum check](ref74/momentum-audit.csv) again finds
that advection exceeds the difference between gravity and pressure.
The [central audit](ref74/centre.csv) retains the original solver's
tiny nonzero origin velocities in the two- and eight-part replays.
The [eight substeps](ref74/cost.csv) took 69 s. This comparison
supports checking the physical changes over a step alongside any
free-fall time ratio. No timestep limit was changed.

The [step 36](ref36/cost.csv) and [step 69](ref69/cost.csv) costs
include cold compilation at one substep. At eight substeps the
measured solves took 37 and 52 seconds respectively. Allocations
are cumulative bytes. The machine also ran other jobs.

Use the archived solver and the verified Run 56 inputs described below.

```sh
trial=$(mktemp -d)
for step in 36 69 74
do
  face=82
  if [ "$step" = 69 ]
  then
    face=77
  elif [ "$step" = 74 ]
  then
    face=75
  fi
  dest="$trial/ref$step"
  julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
    scripts/refine_cloud_step.jl "$TABLES" "$RUN" "$dest" "$step" 1 2 4 8 \
    --momentum-face="$face" --shells
  python3 -B scripts/refinement_cost.py "$RUN" "$dest" > "$dest/cost.csv"
  python3 -B scripts/refinement_mass.py "$RUN" "$dest" --centre > "$dest/centre.csv"
  python3 -B scripts/refinement_heat.py "$RUN" "$dest" > "$dest/heat.csv"
  python3 -B test/check_cloud_momentum.py --intervals "$RUN" "$dest" > "$dest/momentum-audit.csv"
  for file in centre resolution momentum-audit
  do
    cmp "$dest/$file.csv" "$record/ref$step/$file.csv"
  done
done
```

## Origin and remapping

The [later history](origin/core.csv) reaches 4.34539 Myr at step 90.
Over steps 73–90 both immediate neighbours stay within 2.50e−9 K
of shell 2. The largest share of positive H₂ cooling carried by
any one shell in these frames is 10.39%. At step 90 it is 10.19%
in shell 68. [Neutral three-body formation](origin/central.csv)
accounts for 98.97% of the central net H₂ rate and 48.77% of the
[signed cloud integral](origin/integrated.csv). The H₂ fraction
by hydrogen nuclei at the centre is only 0.00853. The maximum
[step duration](origin/acoustics.csv) is 4.12 central free-fall
times in this interval. These coarse results need refinement.

Radius zero is exact in all 91 saved states. The first nonzero
velocity at the origin occurs at step 78. The maximum magnitude is
1.03e−28 cm/s at step 89. This violates the boundary condition,
even though the velocity is negligible compared with the first
positive-radius velocity. Separate these two faces when testing a
startup wave. The pressure and gravity imbalance can accelerate
the first interior face. The origin has a prescribed velocity.

Run 56 uses the original solver throughout. Revision `ec6e51d6`
restricts a trial direction when a prescribed velocity already
satisfies its equation exactly. The velocity residual is linear
with unit derivative, so its exact Newton increment is zero.
No velocity threshold is needed. The change leaves displaced guesses
free to correct themselves and preserves unconstrained faces.

Use the same RUN and record as below, from the analysis checkout.
The explicit reporting option preserves the stored velocities in
all sums and reports the violation. The default check still fails
on the first nonzero centre.

```sh
check=$(mktemp -d)
python3 -B scripts/cloud_prefix.py "$RUN" 90 "$check/data" --extend
cat "$record/first/prefix.sha256" "$record/crossing/prefix.sha256" \
  "$record/origin/prefix.sha256" | cmp - "$check/data/prefix.sha256"
python3 -B scripts/red_reversal.py "$RUN" 90 --core --z19 --report-origin > "$check/data/core.csv"
python3 -B scripts/cloud_line_budget.py "$check/data" > "$check/data/lines.csv"
for file in solver lines core
do
  awk -F, 'NR==1 || $1+0>=73' "$check/data/$file.csv" | cmp - "$record/origin/$file.csv"
done
python3 -B scripts/cloud_chemistry.py "$RUN" 73 90 | cmp - "$record/origin/central.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 73 90 --zone integrated | cmp - "$record/origin/integrated.csv"
python3 -B scripts/cloud_acoustics.py "$RUN" 73 90 | cmp - "$record/origin/acoustics.csv"
```

The [boundary trial](origin/trial78.txt) starts with the original
step 77 checkpoint. The trial removes the 8.45e−37 cm/s drift at
step 78. Every other field of the simulated state matches exactly,
including all velocities at positive radius, molecular populations,
radiation history and controller state. Both solves used 20 Newton
iterations and 217 GMRES iterations. This tests one interval only.
The trial wrote no checkpoint. Use the analysis project at
`e84d25f3` for this check, with the original numerical environment.

```sh
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project=. \
  scripts/cloud_origin_trial.jl "$TABLES" "$RUN" "$check/data/prefix.sha256" 78 \
  | cmp - "$record/origin/trial78.txt"
```

The [fixed-origin replay of step 74](ref74/fixed-centre.csv) uses
ec6e51d6 with the same subdivisions and face 75 as above. Repeat
the refinement commands with that solver in a fresh directory.
Compare the resulting bins files against their original counterparts
with `scripts/compare_cloud_states.py`. The only reported changes
are the first velocity for two and eight subdivisions, from
−3.5911e−111 and −2.6588e−310 cm/s to exact zero. Both resolution
and momentum audit tables reproduce byte for byte.

## Through 4.352 Myr

The [original trajectory](collapse/core.csv) reaches step 104 at
4,352,018 yr. Central T is 612.72 K and the hydrogen nuclei density
is 1.651e9 cm⁻³. Shell 64 carries 10.32% of the positive H₂ cooling.
The [central molecular fraction](collapse/central.csv) is 2.92% by
hydrogen nuclei. Net neutral three-body formation accounts for
99.75% of central and 88.95% of [integrated](collapse/integrated.csv)
net formation. This is still a collapsing cloud.

The [14 additional steps](collapse/cost.csv) advance 6,625 yr in
879 s with 16,221 linear iterations. Five steps with retries account
for 509 s. At [step 103](collapse/solver.csv) the solver takes 120 s
and 2,416 GMRES iterations to advance 131 yr. A simultaneous process
sample on 13 December at 14:48:10 PST recorded 5,822,880 KiB RSS for
the calculation, 6,269,440 KiB for the boundary replay, 6,304,384 KiB
for the Eulerian check and 6,423,184 KiB for the refinement worker.
These single samples include the Julia runtime and shared pages.
They cannot determine peak memory or live solver storage. The
Run 56 directory occupied 39 MiB at step 104.

The [following ten steps](three-body/cost.csv) add 671 yr in 657 s.
At step 114 the [central gas](three-body/central.csv) reaches
644.01 K and 2.580e9 hydrogen nuclei per cm³, with 4.358% of those
nuclei in H₂. Neutral three-body reactions account for 99.83% of
central and 93.40% of [volume-integrated](three-body/integrated.csv)
net H₂ formation. Across these ten outputs, the two innermost
temperature differences stay below 1.42e−9 K in magnitude. The
largest single positive cooling share is 10.32%.
See the [step profiles](three-body/profile/README.md) for the cost
of retrying the earlier step 103.

At [step 135](three-body/release/README.md), 7.17% of central
hydrogen nuclei are molecular. The ground-state binding power of
net neutral three-body formation reaches 77.3% of central H₂
line losses and 13.5% of losses integrated over the cloud. This
is an energy scale already included in the equation of state.

At [step 144](three-body/opacity/README.md), two H₂ lines first
exceed optical depth one along the diameter at their rest frequencies.
At step 146 the strongest has depth 2.30. The 63-level populations
and raw transition data give the same depths as the line solver's
coefficients to roundoff.

Between [steps 151 and 152](three-body/molecular/README.md) the
central molecular fraction crosses 50% of hydrogen nuclei.
By step 154, 23 H₂ lines have diameter depths exceeding one.
The [step 156 replay](three-body/cost156/README.md) measures
the cost of 30 line transfers and 4,232 GMRES iterations.
By [step 161](three-body/thick/README.md) the central fraction
reaches 88.70%. Increasing angular and frequency resolution at
fixed gas state lowers escaping power by 0.312%.
The [parcel comparison](three-body/parcels/README.md) tests the
chemical and radiation response in the envelope, including the
Γ₁ floor from 54c5d2d. The [deepest line](three-body/trapping/README.md)
changes at step 163. Central chemistry first turns toward net
[H₂ destruction](three-body/destruction/README.md) between steps
173 and 174 in this molecular phase. The [solver experiment](three-body/iteration/README.md)
uses separate one-step replays.
By [step 186](three-body/dissociation/README.md) central dissociation
absorbs more energy than the H₂ lines remove. At [step 191](three-body/hd-cycle/README.md)
three-body H₂ production resumes at the centre while the total
chemical change in H₂ is still negative.

Rebuild with the previous shell variables. The original trajectory
retains all 27 recorded nonzero origin velocities through step 114.

```sh
python3 -B scripts/cloud_prefix.py "$RUN" 104 "$check/later" --extend
cat "$check/data/prefix.sha256" "$record/collapse/prefix.sha256" | cmp - "$check/later/prefix.sha256"
python3 -B scripts/cloud_cost.py "$check/later" 0 23 24 90 104 | cmp - "$record/collapse/cost.csv"
python3 -B scripts/red_reversal.py "$RUN" 104 --core --z19 --report-origin > "$check/later/core.csv"
python3 -B scripts/cloud_line_budget.py "$check/later" > "$check/later/lines.csv"
python3 -B scripts/cloud_prefix.py "$RUN" 114 "$check/next" --extend
cat "$check/later/prefix.sha256" "$record/three-body/prefix.sha256" | cmp - "$check/next/prefix.sha256"
python3 -B scripts/cloud_cost.py "$check/next" 0 23 24 90 104 114 | cmp - "$record/three-body/cost.csv"
python3 -B scripts/red_reversal.py "$RUN" 114 --core --z19 --report-origin > "$check/next/core.csv"
python3 -B scripts/cloud_line_budget.py "$check/next" > "$check/next/lines.csv"
for file in solver lines core
do
  awk -F, 'NR==1 || $1+0>=105' "$check/next/$file.csv" | cmp - "$record/three-body/$file.csv"
done
python3 -B scripts/cloud_chemistry.py "$RUN" 105 114 | cmp - "$record/three-body/central.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 105 114 --zone integrated | cmp - "$record/three-body/integrated.csv"
for file in solver lines core
do
  awk -F, 'NR==1 || $1+0>=91' "$check/later/$file.csv" | cmp - "$record/collapse/$file.csv"
done
python3 -B scripts/cloud_chemistry.py "$RUN" 91 104 | cmp - "$record/collapse/central.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 91 104 --zone integrated | cmp - "$record/collapse/integrated.csv"
```

## Reproduction

Use solver `6bb989bcb042146bcce9dcf988691628e89d4d52`, Julia 1.12.6,
the [single-thread environment](../continuum/angular/coupled.md#reproduction)
and verified v1 line and CIA tables. Run the diagnostics from the analysis
checkout. The time target matches the early supported-cloud comparison.

```sh
set -eu
work=$(mktemp -d)
RUN="$work/z19-time-wide"
PATH="$out/bin:$PATH" "$SOLVER/bin/titan" run z19 --cloud-msun 20000 --nz 100 \
  --rtol 0.005 --compatible-gravity-work --h2-tables "$TABLES" --cia --transient-ir \
  --support-msun 72.48364088190752 --every 1 --snap 1 --steps 128 --wall 2400 \
  --until 43247019539.667015 --out "$RUN"
record=docs/verification/z19-wide
for kind in grid same; do
  flag=
  if [ "$kind" = same ]; then flag=--same-face; fi
  julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
    scripts/z19_support_grid.jl $flag > "$work/$kind.csv"
  cmp "$work/$kind.csv" "$record/$kind.csv"
done
python3 -B scripts/abn02_initial.py "$RUN" > "$work/initial.csv"
python3 -B scripts/red_reversal.py "$RUN" 23 --core --z19 > "$work/core.csv"
cmp "$work/initial.csv" "$record/initial.csv"
cmp "$work/core.csv" "$record/first/core.csv"
python3 -B scripts/cloud_prefix.py "$RUN" 23 "$work/check" --extend
python3 -B scripts/cloud_line_budget.py "$work/check" > "$work/lines.csv"
cmp "$work/lines.csv" "$record/first/lines.csv"
```

For exact file hashes use the [archived run](first/archive.sha256)
in a separate directory. Set RUN to the extracted `z19-time-wide`.
Verify the original prefix before continuing a writable copy. The
next target is the age of the red profile, nine Myr from initialization.
It is a comparison time with no assumption that the cloud reaches it.

```sh
python3 -B scripts/cloud_prefix.py "$RUN" 23 "$record/first"
PATH="$out/bin:$PATH" "$SOLVER/bin/titan" resume "$RUN" --h2-tables "$TABLES" \
  --every 1 --snap 1 --steps 1024 --wall 14400 --until 2.840184e14
```

Verify the resumed run through step 72. The cost rows describe the
original machine. Exact file digests require the original run. For
the published peak table use the original directory name.

```sh
set -eu
record=docs/verification/z19-wide
audit=$(mktemp -d)/history
python3 -B scripts/cloud_prefix.py "$RUN" 72 "$audit" --extend
cat "$record/first/prefix.sha256" "$record/crossing/prefix.sha256" | cmp - "$audit/prefix.sha256"
python3 -B scripts/red_reversal.py "$RUN" 72 --core --z19 > "$audit/core.csv"
python3 -B scripts/cloud_line_budget.py "$audit" > "$audit/lines.csv"
for file in solver diagnostics conservation radiation_budget h2_stages lines core
do
  awk -F, 'NR==1 || $1+0>=24' "$audit/$file.csv" | cmp - "$record/crossing/$file.csv"
done
python3 -B scripts/cloud_cost.py "$audit" 0 23 24 72 > "$audit/cost.csv"
python3 -B scripts/cloud_acoustics.py "$RUN" 24 72 > "$audit/acoustics.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 24 72 > "$audit/central.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 24 72 --zone integrated > "$audit/integrated.csv"
python3 -B scripts/cloud_resolution.py "$RUN" 35 36 68 69 72 > "$audit/resolved.csv"
python3 -B scripts/cloud_density.py "$RUN" --shell 77 --density 1.8516069328435103e-18 > "$audit/peak.csv"
python3 -B scripts/abn02_compare.py "$RUN" 69 red --summary > "$audit/abn.csv"
for file in cost acoustics central integrated resolved peak abn
do
  cmp "$audit/$file.csv" "$record/crossing/$file.csv"
done
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/cloud_ir_medium.jl "$TABLES" "$RUN" "$audit/prefix.sha256" "$audit/ir" 72
awk -F, 'NR==1 || $3==1' "$audit/ir/energy.csv" | cmp - "$record/ir/central.csv"
python3 -B scripts/cloud_ir_balance.py "$RUN" "$audit/prefix.sha256" \
  "$audit/ir/medium.csv" 72 | cmp - "$record/ir/balance.csv"
```
