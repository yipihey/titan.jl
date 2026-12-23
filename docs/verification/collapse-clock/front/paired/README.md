# What sets the timestep as the molecular transition expands?

These are diagnostic histories from Run 106 (101 shells, 471c4992)
and Run 107 (137 shells, c345dfc6). The second grid splits interior
cells. The two solutions have different collapse epochs. Compare elapsed
times between crossings of common radii, never equal step numbers.
The time experiments below use the archived physics on each grid.

## Which shell controls the step?

Steps 661–857 cover an early retreat on the coarse grid followed by
outward motion. At each accepted endpoint find the largest outward
difference between adjacent cell means of xH₂. Face j is the outer
edge of shell j. The sonic marker follows the [surface diagnostic](../../formation/README.md)
beyond the inner slow dense region, including candidates beyond the
usual six-face search. It uses the smaller adjacent sound speed.
Both markers are discrete and may move without a resolved shock.

| Accepted steps or events | 101 shells | 137 shells |
|---|---:|---:|
| H₂ controls the curvature estimate | 151/197 | 131/197 |
| Controlling H₂ shell ends at largest jump | 127/151 | 130/131 |
| Controlling H₂ shell ends at sonic marker | 116/151 | 53/131 |
| Minimum timestep in this window (s) | 211.52 | 197.47 |
| Step and controlling shell at minimum | 752, 16 | 733, 31 |

At all other H₂ peaks the controlling shell ends one face from the
largest jump. The fine grid often places that shell one face outside
the sonic marker. See the [coarse](coarse/track.csv) and [fine](fine/track.csv)
histories. Radius, velocity and the adjacent temperatures and fractions
refer to the largest jump. For velocity peaks, shell is the shell
ending at the recorded Julia face, so subtract one from its index.

## Elapsed seconds between changes in the reported face

For successive endpoints a and b sum accepted durations a+1 through b.
Use the last outward crossing following the early retreat. Quoted
times identify the first sampled endpoint on each face. There is no
substep interpolation. Radii are in solar units.

| Marker and interval | Coarse steps | Seconds | Fine steps | Seconds |
|---|---:|---:|---:|---:|
| Sonic 0.863 → 1.117 | 689 → 740 | 22,806 | 702 → 773 | 22,910 |
| Sonic 1.117 → 1.446 | 740 → 794 | 24,390 | 773 → 853 | 39,798 |
| H₂ jump 1.117 → 1.446 | 730 → 786 | 23,784 | 752 → 834 | 31,201 |

The first reported sonic passage agrees within 0.5%. The next takes 63%
longer on the fine grid. The molecular marker also takes 31% longer.
**The 63% difference does not measure travel between common physical
radii.** When the reported face advances by one, the preceding face has
become subsonic. At the start of the second interval this happens at
0.863 on the coarse grid and 0.982 on the fine grid. At the end it
happens at 1.117 and 1.271 respectively. See the fixed-face test below.

The second sonic passage takes 54 versus 80 accepted steps, with zero
rejections on both grids. The [coarse work](coarse/work.csv) totals
578 Newton iterations, 2,128 GMRES iterations and 270 H₂ transfers.
The [fine work](fine/work.csv) totals 846, 3,778 and 400. Both use ten
to eleven Newton iterations on average and five transfers per step.
Reducing retry cost alone would save nothing on this passage.
The histories exclude wall times because some workers yielded their
core to offline tests.

## Compare the same physical faces and volumes

At 0.862703 and 1.117048 solar radii record inward face speed minus
the smaller adjacent sound speed in cm/s. Time each downward zero crossing.
Separately measure the mass-weighted fraction of H nuclei bound in H₂ in
the common shell just outside each face. Each coarse shell contains two
fine shells. Hydrogen mass fraction is fixed. Levels 0.3, 0.2 and 0.1
span the decline sampled in both shells on both grids and test sensitivity
to the chosen marker. They impose no criterion on the solver.

| Marker | Coarse duration (s) | Fine duration (s) | Difference |
|---|---:|---:|---:|
| Local sonic transition | 24,590 | 26,177 | +6.5% |
| xH₂ falls below 0.3 | 22,956 | 28,442 | +23.9% |
| xH₂ falls below 0.2 | 23,882 | 28,489 | +19.3% |
| xH₂ falls below 0.1 | 24,891 | 31,908 | +28.2% |

Interpolate linearly in elapsed seconds between consecutive samples
bracketing each unique crossing. The [bounds](crossings.csv) allow each
crossing anywhere in its sampling interval. They remain disjoint between
grids for every marker. They cover sampling uncertainty only. The sonic
criterion still uses local cell means. Neither test establishes a shock
speed or separates the effects of advection, chemistry and prior history.
The molecular timing remains sensitive to spatial resolution even after
matching volumes. [Coarse](coarse/samples.csv) and [fine](fine/samples.csv)
clocks start at their own step 661. Face indices in both files refer to
the coarse grid.

## Does the sonic marker trace a resolved accretion shock?

The [compression and shear test](compression/README.md) follows the
velocity gradients independently of sound speed and composition.

The [moving-frame measurements](frame.csv) test the two common
sonic crossings above. The marker moves outward at a mean 7.20 km/s
on the coarse grid and 6.76 km/s on the finer grid. Evaluate the gas
on each side at the interpolated crossing time. For the nearest
single shell on each side and the mean marker speed the results are

| Grid | Radius (R☉) | Inner Mach | Outer Mach | Inner / outer mass flux |
|---|---:|---:|---:|---:|
| 101 | 0.8627 | 0.862 | 2.321 | 2.37 |
| 137 | 0.8627 | 0.909 | 1.987 | 1.38 |
| 101 | 1.1170 | 0.772 | 2.359 | 1.74 |
| 137 | 1.1170 | 0.899 | 2.070 | 1.36 |

The mean speed gives a transition from supersonic to subsonic
inflow. That interpretation is sensitive to the spatial stencil.
Using the local exterior slope instead gives inner Mach 1.12 and
1.09 at the smaller radius on the two grids. Even the mass flux
comparison changes when the sampling volumes match. At 0.8627 R☉,
averaging over two fine shells per side raises the fine ratio from
1.38 to 1.94. The jump speed that would equalize these fluxes
differs from the measured mean speed. This compares finite shells
in a strongly stratified, evolving flow. The sonic marker may also
move relative to the compression front. These tests do not establish
a resolved shock, its speed or an entropy jump.

For marker velocity V and outward gas speed u, the reported inward
Mach number is (V−u)/c and the inward flux per area is ρ(V−u).
The corresponding mass-matching speed is
(ρᵢuᵢ−ρₒuₒ)/(ρᵢ−ρₒ). Shell speeds average the two face velocities.
Average ρ, ρu and ρc in volume and interpolate each in time before
taking ratios. Width counts native shells on each side. Radii are
solar, velocities in cm/s, densities in g/cm³ and fluxes in g/cm²/s.
Step is the right endpoint and weight is its interpolation fraction.
Slow and fast bracket the mean speed using the sampling intervals.
Inside and outside use −∂ₜS/∂ᵣS at the crossing, where S is inward
face speed minus the smaller adjacent sound speed. Approximate the
time derivative from the two bracketing endpoints and the radial
derivative from the indicated neighboring face. These are sensitivity
tests and do not bound the physical shock speed.

Separately, storage is the change in enclosed shell mass per second
between the two outputs over the fixed region from lo to hi.
The two outward mdot columns use the solver's graded density flux at
those boundaries averaged over the endpoints. All three are in g/s.
Mass defect is (storage + outer − inner) divided by the sum of absolute
rates. Its magnitude is below 5.45e−5 for all ten sampled volumes.
This is a continuity check with approximate time quadrature. It
does not require equality of the two moving-frame flux estimates.
Exclude Run 107 step 992 from timing because its CPU slot was used
to regenerate both sets of profiles.

Use the two 661–857 profile directories from the paired analysis.

```sh
base=docs/verification/collapse-clock/front/paired
python3 -B scripts/graded_front_frame.py "$base" "$coarse" "$fine" "$new_csv"
cmp "$new_csv" "$base/frame.csv"
python3 -B -m unittest discover -s test -p test_graded_front_frame.py
```

## Local refinement at 1.117 solar radii

Select the shortest accepted H₂ step in each shell ending at this radius.
Start from its own preceding checkpoint and integrate once, twice and
four times to exactly the same two-part clock. Compare differences
at the shell that controlled the original step. The normalized difference
is the absolute change in log(xH₂ + 0.05) times weight / rtol.
The curvature column uses both TR-BDF2 stage slopes. A difference between
two numerical endpoints measures something distinct from curvature.
Neither gives an absolute bound on the accumulated integration error.

| Grid and step | dt (s) | Curvature | 1 vs 2 | 2 vs 4 |
|---|---:|---:|---:|---:|
| [101, 752](coarse/comparison.csv) | 211.52 | 0.7466 | 0.001959 | 0.000764 |
| [137, 773](fine/comparison.csv) | 200.82 | 0.7445 | 0.001320 | 0.000592 |

Over all shells, maximum absolute H₂ differences fell from 6.36e−7
to 3.29e−7 on [101 shells](coarse/resolution.csv) and from 2.43e−7
to 8.27e−8 on [137 shells](fine/resolution.csv). The controlling shell
alone understates the maximum difference. Do not interpret the
instantaneous chemistry columns in front.csv as accurate signed
rates in the presence of [large cancellations](../README.md).

## Does a larger timestep help at this radius?

From [checkpoint 748](interval/inputs.csv) schedule a common output
halfway through step 755, 1,392.196056 s later. The control reproduced
checkpoints 749–754 exactly. Change only dterr_rtol by factors of four
because a smooth quadratic trajectory has curvature proportional to dt².
Retain the original starting proposal, growth limits, Newton and transfer
tolerances, chemistry and transport. All three paths reached the same clock.

| Tolerance | Steps | Newton | GMRES | Transfers | Max absolute ΔxH₂ | Max relative ΔT |
|---|---:|---:|---:|---:|---:|---:|
| 0.00125 | 5 | 55 | 211 | 26 | 1.34e−6 | 1.53e−6 |
| 0.0003125 | 7 | 76 | 289 | 36 | reference | reference |
| 0.000078125 | 14 | 129 | 471 | 77 | 4.11e−7 | 1.88e−6 |

[Steps](interval/steps.csv) count Newton iterations on accepted attempts
and GMRES and transfers across attempts. The largest accepted line
closure metric was 1.94e−11 or less. Compilation consumed 65.56 s on
the first call. Subtracting that reported time gives roughly 159 s
for the control versus 124 s for the loose trial. Use the 28% reduction
in transfer count for planning pending repeated warm timings.

[Endpoint differences](interval/differences.csv) are trial minus control,
relative to control for density and temperature, in cm/s for outer face
u and w, and absolute fraction units for H₂. Species reports the largest
absolute change over chemical components. Comparing loose directly with
tight gives peak differences of 5.29e−6 in density and 3.20e−6 in
temperature in control units, and 9.26e−7 in xH₂. Both trials move
xH₂ in the same direction in shell 17. The nonmonotonic changes
preclude an order estimate. This short comparison does not justify a
global tolerance change.

## Full passage on 101 shells

Start at [checkpoint 739](passage/inputs.csv) and stop halfway through
archived step 796. The control reproduced all 56 intervening checkpoints
and their energy ledger entries exactly. The trials cover the same
25,896.144604 s, including the control's sonic transition at both common
faces. Only the control has stored intermediate surface profiles.
The trial counts do not establish equal crossing times.

| dterr_rtol | Steps | Newton | GMRES | H₂ transfers | Wall less compilation (s) |
|---|---:|---:|---:|---:|---:|
| 0.00125 | 30 | 330 | 1,280 | 151 | 702 |
| 0.0003125 | 57 | 607 | 2,240 | 286 | 1,331 |
| 0.000078125 | 112 | 1,137 | 4,069 | 567 | 2,606 |

The loose trial saved 47.2% of transfers and ran about 1.90 times as
fast in [this single sequence](passage/steps.csv). Wall times exclude
80.10 s of reported compilation from the control. All paths escaped
5.34228e40 erg in H₂ lines to the precision shown. Escaping power
alone is a poor check of interior accuracy.

In the [profiles](passage/differences.csv), the largest loose-to-tight
density and temperature differences were 0.0622% and 0.0206% of the
control, both in shell 13. Both fields moved in opposite directions
relative to control, with loose differences about four times the tight
differences there. The largest absolute H₂ fraction difference was
9.67e−5 in shell 17. The largest velocity difference was 429 cm/s.

### Energy accounting

Normalize the [ledger summaries](passage/summary.csv) by total H₂ escape
to compare against the same energy scale. Drift sums signed residuals
ΔE + outward work − sources. Unsigned sums their magnitudes. Coupling
sums absolute differences between held and escaping line energies per
step. The latter can still hide cancellations within a step.

| Trial | Drift | Unsigned | Coupling |
|---|---:|---:|---:|
| Loose | 1.62e−5 | 1.88e−5 | 1.14e−10 |
| Control | 2.45e−5 | 2.73e−5 | 3.03e−11 |
| Tight | 5.85e−5 | 6.59e−5 | 8.22e−12 |

The tight trial improves line closure but increases accumulated ledger
drift. The net held-versus-escaped difference is too small to account
for it. The drift has a consistent sign in aggregate. Check the per-step
gas and radiation residuals and cancellation in the ledger before
attributing this to time integration. The reduction in work warrants a
matched replay on the next grid with intermediate markers. Production
settings remain unchanged.

## Independent check on 137 shells

Start both paths at [checkpoint 700](fine-passage/inputs.csv). Use the
[archived prefix](fine-passage/prefix.csv) through 835, reproduce step
836 exactly from 835, then integrate to a common scheduled output
halfway through archived step 837. The loose trial runs continuously
from 700 with dterr_rtol = 0.00125. Control markers through 836 match
the original surface extraction exactly. Compare [work and energy](fine-passage/summary.csv)
over 49,810.608 seconds. Exclude wall times because archived workers
yielded their cores during some steps.

| Path | Steps | Newton | GMRES | Transfers | Signed drift / H₂ escape |
|---|---:|---:|---:|---:|---:|
| Control | 137 | 1,477 | 6,442 | 699 | 3.17e−5 |
| Loose | 72 | 790 | 3,717 | 385 | 1.58e−5 |

The trial uses 45% fewer transfers. Peak absolute [endpoint differences](fine-passage/differences.csv)
were 0.0549% in density, 0.0266% in temperature, 2.84e−5 in xH₂
and 0.0158 km/s in radial velocity. The relative differences use the
control as denominator. For the [common markers](fine-passage/markers.csv)
the elapsed times from the first to second crossing are as follows.

| Marker | Control (s) | Loose (s) |
|---|---:|---:|
| Sonic | 26,176.8 | 26,177.0 |
| xH₂ = 0.3 | 28,441.5 | 28,444.0 |
| xH₂ = 0.2 | 28,489.1 | 28,487.8 |
| xH₂ = 0.1 | 31,908.3 | 31,915.5 |

All four [sampling brackets](fine-passage/crossings.csv) overlap. The
interpolated differences are unresolved. The change in timestep control
alone does not explain the much larger differences between grids during
this passage. Both paths share the entire history through 700, so this
does not test the effects of changing timesteps during cloud collapse.

## Reproduction

Use the archived Julia project for each run with one thread, its verified
line tables and original checkpoint directory. Use a new output directory
for each job. Run these commands from the audit checkout.

```sh
julia --project="$project" -t1 scripts/graded_surface.jl "$tables" "$run" "$surface" 661 857
awk -F, 'NR==1||($1>=661&&$1<=857&&$6=="true")' "$run/step_errors.csv" > step_errors.csv
awk -F, 'NR==1||($1>=661&&$1<=857)' "$run/solver.csv" | cut -d, -f1,3,6-7,9-10,12 > work.csv
python3 -B scripts/graded_front.py "$surface" step_errors.csv > track.csv
julia --project="$project" -t1 scripts/graded_front.jl "$tables" "$run" "$out" "$step" "$lo" "$hi"
python3 -B scripts/graded_front.py --compare "$out" step_errors.csv > comparison.csv
```

Use step, lo and hi of 752, 12 and 18 for Run 106 and 773, 23 and 36
for Run 107. The interval experiment uses Run 106 only.

To regenerate the fixed-face comparison in a fresh directory, place
each work.csv in the corresponding coarse or fine subdirectory.

```sh
python3 -B scripts/graded_crossing.py "$directory" "$coarse_surface" "$fine_surface"
julia --project="$project" -t1 scripts/graded_line_interval.jl "$tables" "$run" "$interval" 748 curvature 7
julia --project="$project" -t1 scripts/graded_line_interval.jl "$tables" "$run" "$passage" 739 curvature 57
python3 -B scripts/graded_interval.py "$passage" "$run" > "$passage/summary.csv"
python3 -B -m unittest discover -s test -p 'test_graded_passage.py'
```

Use Run 107 and its archived project for the finer test.

```sh
julia --project="$project" -t1 scripts/graded_line_interval.jl "$tables" "$run" "$fine" 700 passage 137
python3 -B scripts/graded_passage.py "$fine" "$run"
```
