# One nested refinement during ABN02 collapse

The offline 104-zone run preserves the outer faces of the 209-zone Run 108.
At step 350, subdivide the first 35 logarithmic shells into quarters, keeping
the central sphere and origin fixed. Only face locations come from the fine
initial mesh. All fluid and radiation data for the trial come from the coarse
run. Continue on the resulting fixed mesh. The 60-zone moving mesh remains
unverified. These tests do not modify the production trajectory.

## Stage and clock comparisons

At 136594465053000 s, the [trial](molecular/state.csv) is 10.72% denser
and 119.74 K hotter at the center than Run 108. Comparing at the same
evolutionary stage gives a different picture. The first crossings of
log10(central gas density / 1.6735575e-24 g) from 12.5 through 20 in
quarter decades differ by at most 2.79e-9 initial central free-fall times
in the interpolated estimates. This density proxy in cm⁻³ counts mass in
hydrogen units, including helium mass. The [time brackets](density.csv)
use accepted steps and can straddle zero. The estimated lead at 20 is
2.77e-10 free-fall times. Its sign is unresolved by the brackets.

Maximum absolute differences over the [radial profiles](profiles.csv)
at log density 20 depend on the interpolation.

| Field | Log density interpolation | Linear density interpolation |
|---|---:|---:|
| Density (g cm⁻³) | 3.95e-9 | 6.90e-9 |
| Temperature (K) | 0.0580 | 0.145 |
| Face velocity (cm s⁻¹) | 15.6 | 34.7 |
| H₂ fraction | 1.56e-5 | 3.27e-5 |

The main comparison uses log central density as the coordinate, interpolates
local density logarithmically and other quantities linearly. The alternative
uses linear density for both. The sensitivity is comparable to the observed
differences. Neither estimate resolves a precise spatial error. Profiles
share identical faces. Indices are one-based and step spans measure the
change during the bracketing step at the location of maximum difference.
Relative sup divides by the reference profile peak and is blank for zero
peaks. Near-zero turbulence can produce large ratios even at absolute
differences of 1.1e-14 cm/s. Across all 31 crossings the IR energy and flux
departures reach 0.155% and 0.170% of their respective reference peaks.
This first comparison ends during molecular dissociation.

## Density trigger and subsequent accretion shock

The [event table](events.csv) compares the first positive samples in
two subsequent intervals. Time differences are trial minus reference,
divided by the common initial central free-fall time (3.59835e13 s).
Bounds use the accepted states immediately before and at detection.
Consecutive counts stop at each interval boundary.

* The [formation flag](formation/surfaces.csv) first appears at steps
  629 and 641. Both cross 0.01 g/cm³ with a contiguous slow inner region.
  The six faces outside the selected surface reach Mach 0.398 and 0.399
  in infall. Neither has a detected shock. At the same density threshold
  the peak [temperature difference](formation/profiles.csv) is 1.01 K,
  compared with 2968 K at the [same clock](formation/state.csv).
* The [shock detector](shock/surfaces.csv) first returns a finite radius
  at steps 698 and 711. The trial leads by 2.71e-10 initial free-fall
  times (9735 s), bracketed between 2.50e-10 and 2.92e-10. This lead
  matters locally. It is about 17% of the reference time between the
  density flag and shock. Both select the same face at 0.711 solar radii
  with maximum nearby inward Mach numbers of 3.83 and 3.84. The enclosed
  mass at the adjacent stellar surface is 0.002611 and 0.002616 solar
  masses. Both detections persist through the comparison interval.

The radius agreement is limited by the common grid. A finite shock radius
here means the solver's sonic and velocity-jump tests passed. Establishing
hydrostatic balance and shock convergence requires separate force and
resolution checks. Both new intervals reproduced their last step exactly
after reloading the penultimate checkpoint.

## Is the slow core supported?

[Endpoint forces](forces/profiles.csv) come from the original solver's
Explorer diagnostic, with exact H₂ population replay. Face j is the
outer edge of zone j−1. The face at the origin and the outer boundary
have separate equations and are omitted. Radius is in cm, dual mass in g,
velocity in cm/s and force per unit mass in cm/s², positive outward.

[Core sums](forces/support.csv) cover all interior faces from face 2
through the last contiguous face with Mach below 0.1. This region changes
between detections. Multiply each acceleration by the mean mass of the
two adjacent cells and normalize its sum by the summed magnitude of the
gravitational force. Pressure includes turbulent pressure. Support adds
radiation. Imbalance sums the absolute local difference from gravity
before normalization.

| Event | Run | Support / gravity magnitude | Advection | Net momentum rate | Inward faces slowing |
|---|---|---:|---:|---:|---:|
| Density flag | Reference | 1.00383 | −0.20666 | −0.20283 | 0/37 |
| Density flag | Refined | 1.00446 | −0.20462 | −0.20015 | 0/36 |
| Shock | Reference | 1.03144 | −0.01514 | +0.01563 | 45/45 |
| Shock | Refined | 1.03138 | −0.01477 | +0.01595 | 45/45 |

Near cancellation of pressure and gravity alone misses ongoing momentum
transport. At the density flag every sampled face is moving inward faster.
At shock detection infall is slowing throughout the sampled core. The
gas still moves inward. Neither snapshot establishes static equilibrium.

For an independent time check, support.py reconstructs dual mass M from
density and shell volumes. It differentiates M, u and M u separately at
the middle of three accepted samples using a quadratic through their
actual times. The conservative momentum rate includes both M du/dt and
u dM/dt. The separate estimates need not sum exactly under discrete
differentiation. The mass-weighted sum of absolute discrepancies between
the momentum rate and the solver RHS is at most 6.4e-5 of the gravity
normalization. Assembly error compares the five signed instantaneous
terms with the net RHS and stays below 8e-17. This consistency check
does not determine the spatial discretization error.

## Conservation and restart

The raw remap copies cell quantities and splits angular ray volumes.
The balanced version accounts for changes in local ray energy and
mechanical energy when recovering the temperature from the EOS. At step
350 the signed sum of the energy defects falls in magnitude from 1.23e34
to 2.17e25 erg. The local IR discrepancy falls from 6.87e-5 to 2.47e-16.
The momentum diagnostic measures twice the change of mass-weighted mean
radial velocity in cm/s. The 270 and 350 splits accept the full proposed
step. The 400 split accepts only 17.4%. Each follow interval replays its
last step from a saved checkpoint with a fresh workspace and requires exact
state equality. Output time caps affect the next proposed step.

## Reproduction

Use Julia 1.12.6 with one Julia and BLAS thread. From this repository
set SRC to the solver checkout at 682e39d6, LIT to the verified H₂ tables,
SMALL to the nested 104-zone experiment, Q to Run 108 and OUT to an empty
directory. The input checkpoints and literature tables are external.

```sh
d=docs/verification/graded-transfer/options/cloud209/branch/front/mesh60/refine
run_refinement() { julia --startup-file=no --project="$SRC" "$d/$1.jl" "$LIT" "$SMALL" "${@:2}"; }
run_refinement audit "$Q" "$OUT/raw" 270 350 400 435 500
run_refinement audit "$Q" "$OUT/balanced" 270 350 400 435 500 --balance
for grid in raw balanced; do run_refinement advance "$OUT/$grid" 270 350 400; done
previous=balanced
for interval in first core molecular formation shock; do
  run_refinement follow "$Q" "$OUT/$previous" "$OUT/$interval" "$interval"
  step=$(awk -F, '$1=="restart"{print $2}' "$OUT/$interval/steps.csv")
  python3 scripts/compare_cloud_states.py "$OUT/$interval/control.h5" \
    "$OUT/$interval/step-$step.h5" > "$OUT/$interval/state.csv"
  previous=$interval
done
for interval in formation shock; do
  if [ "$interval" = formation ]; then start=571; else start=631; fi
  julia --startup-file=no --project="$SRC" "$d/formation.jl" "$Q" "$OUT/$interval" "$LIT" "$start" > "$OUT/$interval/surfaces.csv"
done
export PYTHONPATH=scripts
mkdir -p "$OUT/forces"
julia --startup-file=no --project="$SRC" "$d/forces.jl" "$LIT" "$Q" "$OUT/formation" "$OUT/shock" "$OUT/forces/profiles.csv"
python3 "$d/support.py" "$OUT/forces/support.csv" "$OUT/forces/profiles.csv" "$Q" "$OUT/formation" "$OUT/shock"
python3 "$d/events.py" "$OUT/events.csv" "$Q" "$OUT"/{formation,shock}/surfaces.csv
python3 "$d/density.py" "$OUT/formation/density.csv" "$Q" "$OUT"/{balanced,first,core,molecular,formation}
python3 "$d/profiles.py" "$OUT/formation/profiles.csv" "$OUT/formation/density.csv" "$Q" "$OUT"/{balanced,first,core,molecular,formation}
python3 "$d/density.py" "$OUT/density.csv" "$Q" "$OUT"/{balanced,first,core,molecular}
python3 "$d/profiles.py" "$OUT/profiles.csv" "$OUT/density.csv" "$Q" "$OUT"/{balanced,first,core,molecular}
```
