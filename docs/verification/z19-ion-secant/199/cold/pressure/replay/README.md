# Why Run 65 loses heat from shell 138

Two choices in the convection calculation have different effects.
The pressure gradient sets the sign of buoyant driving at face 138.
The LTE radiation terms in the parcel response make the resulting
heat flux enormous. Removing both terms exposes a third issue.
The gas response assumes periodic chemical adjustment over much
longer times than this cloud has evolved.

These are offline limits on the [199-shell calculation](../../README.md).
Keep all four out of the flagship lineage. No smoothing, floor,
new parcel equation or change of timestep tolerance enters the test.

## Separate the effects before the state changes

Start at checkpoint 82. Face 138 is the outer edge of shell 138.
It separates 58.48 K gas from 167.48 K gas with a turbulent speed
of 11.737 cm/s. Keep this state fixed and compute [three adjacent
faces](fixed.csv) under four assumptions.

* **Control** uses the archived solver. The ambient pressure includes
  the radial stress of the evolved field. The parcel uses equilibrium
  radiation at the gas temperature.
* **Response** drops the explicit equilibrium radiation terms in the
  parcel derivatives and turnover scale height. This changes the heat
  capacity, expansion coefficient, adiabatic exponent and sound speed.
* **Ambient** uses gas pressure for the face gradient and scale height.
* **Both** applies the two changes together.

All cases retain the radiation groups in the gas microphysics,
momentum and energy equations. The coupled replays also keep H₂ line
transfer, chemistry and time-dependent convection active.

| Case | Δ ln P | Γ₁ | Mean cₚ (erg g⁻¹ K⁻¹) | Buoyancy excess | Outward power (erg/s) |
|---|---:|---:|---:|---:|---:|
| Control | 0.001254 | 1.3334 | 1.248 × 10¹⁸ | +6.144 × 10⁻⁶ | +3.474 × 10³⁰ |
| Response | 0.001254 | 0.7002 | 1.330 × 10⁸ | +0.6141 | +4.716 × 10²⁴ |
| Ambient | 1.133389 | 1.3334 | 1.248 × 10¹⁸ | −5.782 × 10⁻⁵ | −3.269 × 10³¹ |
| Both | 1.133389 | 0.7002 | 1.330 × 10⁸ | −11.681 | −7.363 × 10²⁶ |

The buoyancy numerator is Δ ln ρ − Δ ln P / Γ₁, with outward
differences and Δ ln ρ = 0.081241. The [nearly constant radiation
stress](../pair.csv) dilutes the fractional pressure gradient.
The heat flux also depends on cₚ and on the difference between
buoyancy excess and the loss term. For Response the latter is 0.536.
Using only the ratio of heat capacities would overestimate the
reduction in power. The large contrast implied by Both also puts a
linear perturbation interpretation in doubt. An outward flux into
hotter gas alone cannot establish an instability.

At the [four strongest faces](dense.csv) selected separately at
Run 63 steps 464, 468, 477 and 519, the largest absolute fractional
change in power across the three alternatives is 0.000116 or less.
These are fixed dense snapshots. They cannot validate a stellar model.

## Let the coupled equations evolve

Limit the first proposal to the archived accepted duration of
902,556,447.4732727 s. Repeat independently with an additional stop
at the exact halfway time. Each run starts from checkpoint 82 with
a cold cache. All [completed comparisons](summary.csv) agree in
both clock components. The one-bin control reproduces every HDF5
state field exactly. Its cap skips the original oversized attempt,
so its rejection history differs.

| Case | Bins | Steps | Stage / error retries | GMRES | Final T₁₃₈ (K) | Convective heat in 138 (erg) |
|---|---:|---:|---:|---:|---:|---:|
| Control | 1 | 1 | 0 / 0 | 35 | 51.61022 | −3.40792 × 10³⁹ |
| Control | 2 | 2 | 0 / 0 | 49 | 51.61507 | −3.40558 × 10³⁹ |
| Response | 1 | 1 | 0 / 0 | 31 | 58.73331 | −2.22090 × 10³⁴ |
| Response | 2 | 2 | 0 / 0 | 44 | 58.73334 | −2.21817 × 10³⁴ |
| Ambient | 1 | 5 | 0 / 2 | 192 | 93.67073 | +1.66999 × 10⁴⁰ |
| Ambient | 2 | 6 | 0 / 1 | 174 | 93.66149 | +1.66955 × 10⁴⁰ |

Heat is integrated inner power minus outer power. In Response
the larger loss is through the inner face, where cₚ is negative.
The outer face still exports heat at every stage. The absolute
whole-grid energy imbalance can exceed this small local exchange.
The sum of absolute stored thermal row contributions for shell 138,
weighted by the two TR-BDF2 durations, is at most 1.43 × 10⁻⁶ of
its absolute net convective heat in the completed tests. This checks
algebraic residuals only. The two time schedules give a separate
sensitivity measure. Neither establishes spatial convergence.

**Both did not finish.** The [six accepted steps](prefix.csv)
cover 339,868,912.25 s, with eight stage retries and 451 GMRES
iterations. [Partial values](partial.csv) exclude work on the
interrupted seventh step. The diagnostic budget was 16 accepted
steps per resolution, eight times the finest bin count. This
bounds cost only. Even with uninterrupted 1.5× growth from the
next proposal of 4,230,733 s, the remaining ten steps could cover
at most 479,469,341 of the 562,687,535 s left. We stopped this
private process. No inference about the precise retry mechanism
follows from those counters.

The [stage powers](stages.csv) use the old/TR mean and the BDF
endpoint, weighted by 1/√2 and 1 − 1/√2. A fresh process using
the original solver [reconstructs](faces.csv) the temperatures,
speed and face power exactly at all 46 evaluations, including the
partial run. In these files pressures are dyn cm⁻², frequencies
s⁻¹, lengths cm, local acceleration cm s⁻², speeds cm/s and
temperatures K. The column `tau` uses the transport opacity in
the convection block over a mixing length. It is not an independent
test of photon thermalization.

## How long does chemistry have to adjust?

At checkpoint 82 the gas-only [periodic response](capacity.csv)
gives negative in-phase cₚ in **197 of 199 shells**. Only 138 and
139 have positive values. Holding composition fixed gives positive
cₚ everywhere. In all 199 cases the explicit species contribution
to the isobaric enthalpy derivative is negative and the remaining
terms sum to a positive value. The largest relative discrepancy
against a direct 256-bit complex isobaric solve is 6.84 × 10⁻¹³.
This checks the linear algebra. These signed derivatives describe
a forced reacting system and are not equilibrium heat capacities.

The maximum product of angular frequency and elapsed simulation
time is 0.000805. In 57 shells ω is exactly zero and the static
limit gives chemistry unlimited time. As an independent diagnostic,
use the [finite chemical response](../../../../../z19-density/branch-response/README.md)
with zero equilibrium radiation weight. Prescribe unit logarithmic
temperature forcing at fixed pressure as either a constant offset
or a ramp from zero. The independent compression test uses the
first law and the same forcing histories for logarithmic density.
Start each perturbation with unchanged abundances at step 69 and
carry its chemical response forward on the recorded background
through 83. The window covers the observed approach to the bath
and its crossing, 3.7554 × 10¹⁰ s in total.

Across the four shells 137–140 and 14 endpoints, 28 of 56
[periodic](periodic.csv) values are negative. All 112
[finite responses](history.csv) are positive, between 1.67607
and 1.67669 × 10⁸ erg g⁻¹ K⁻¹. At step 82 in shell 137, cₚ changes
from −4.972 × 10⁹ to +1.676 × 10⁸ and Γ₁ from 0.652 to 1.667.
The largest change in cₚ from 8 to 16 midpoint subdivisions per
recorded interval is 2.15 × 10⁻⁹ relative to the larger absolute
value of the frozen and finest responses. Each `toN` field
compares N/2 and N subdivisions on this scale.

The assumed duration of chemical adjustment matters even without
the LTE radiation term. This test follows fixed shells with
prescribed forcing. The background changes, perturbations do not
advect between shells, and a parcel may carry earlier chemical
memory. The result cannot select a replacement turnover frequency,
supply a closure for moving gas, or justify clipping cₚ. Keep
any such changes in offline studies.

## Reproduction

Use the [Run 65 prefix through 129](../../decline/hd/grid/README.md#reproduction)
and [Run 63 prefix through 759](../../../../newton/infrared/cliff/README.md#reproduction)
with their original environments. FINE and Y are their run directories.
S is the solver checkout at `7dafa1ed41e8c15c987782523e3d5d6bf12e268e`.
Run from the verification checkout with Git object `54c5d2d` available
to the shared history diagnostic. The pressure substitutions use
process-local methods and require the exact archived ZoneResponse
source hash. Use a fresh directory O. The commands run sequentially.

```bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1 JULIA_CPU_THREADS=1 JULIA_NUM_GC_THREADS=1
p=docs/verification/z19-ion-secant/199/cold/pressure/replay
f="$OUT/fine-stop/prefix.sha256"
b="$OUT/through759/prefix.sha256"
echo "979fe9661c3ca078c0974326b6c2893f1d0170cf1403440cb41de9ffde3f2e6a  $f" | shasum -a 256 -c -
echo "98cf2670f7b3752f0ebed47fe8bb9f3707dfd3769187b42e23a634bc4add3510  $b" | shasum -a 256 -c -
O="$OUT/pressure-replay"
mkdir "$O"
j=(julia --startup-file=no --compiled-modules=existing -t1 --project="$S")
for arm in control response ambient; do
  "${j[@]}" -O2 scripts/cloud_pressure_replay.jl "$TABLES" "$FINE" "$f" "$O/$arm" "$arm" 83 138 16 1 2
done
# Reproduce only the accepted prefix of the interrupted trial.
if "${j[@]}" -O2 scripts/cloud_pressure_replay.jl "$TABLES" "$FINE" "$f" "$O/both" both 83 138 6 1 2 >"$O/both.log" 2>&1
then
  exit 1
fi
grep -F 'Sensitivity work limit reached before the reference clock' "$O/both.log"
inspect=scripts/cloud_pressure_stages.jl
"${j[@]}" -O0 "$inspect" --prefix=both,6 "$TABLES" "$FINE" "$f" "$O" "$O/faces.csv"
"${j[@]}" -O0 "$inspect" --faces=137,138,139 "$TABLES" "$FINE" "$f" "$O/fixed.csv" 82 83
"${j[@]}" -O0 "$inspect" --capacity "$TABLES" "$FINE" "$f" "$O/capacity.csv" 82
"${j[@]}" -O0 "$inspect" --fixed "$TABLES" "$Y" "$b" "$O/dense.csv" 464 468 477 519
"${j[@]}" -O0 -e '
include("scripts/branch_capacity.jl")
forced_history(ARGS...,137:140,69:83;material=true)
' "$TABLES" "$FINE" "$f" "$O/history"
python3 -B test/check_pressure_replay.py "$FINE" "$f" "$O" "$O/checked"
for file in "$O"/*.csv "$O/history/periodic.csv" "$O/checked"/*.csv; do
  cmp "$file" "$p/$(basename "$file")"
done
"${j[@]}" -O0 test/test_branch_capacity.jl
"${j[@]}" -O0 test/test_cloud_refinement_cap.jl
(cd test && python3 -B -m unittest test_cloud_prefix test_collapse_window test_refinement_faces test_refined_balance test_refinement_mass)
```
