# Temperature response of the inner cloud

An inward heat flux at an interface need not amplify a temperature
difference. To test this, hold the [pilot](../../../../README.md)
at each accepted state and transfer a small amount of gas energy
from shell 2 to shell 1. Measure how the flux would change. Both
shells participate and their combined energy is unchanged to first
order. This diagnostic reads checkpoints and does not evolve them.

## The first face changes from damping to amplification

The [pilot measurements](pilot/six/thermal.csv) give inward flux on
the first face at every sample. The response to a small energy
exchange through this face reverses sign between steps 348 and 349.
The radiative loss in the parcel contrast then contributes more
positive feedback than the buoyancy term can offset. At step 350
the two contributions are +0.02687 and −0.02059 s⁻¹ respectively.
The sum is positive for both sizes of the temperature perturbation.

| Step | T₁ (K) | First face alone (s⁻¹) | Convection in six shells (s⁻¹) | Gas in six shells (s⁻¹) |
|---:|---:|---:|---:|---:|
| 310 | 2,804 | −3.219e−4 | −4.477e−6 | −4.477e−6 |
| 341 | 5,103 | −3.262e−3 | −3.34e−6 | +4.22e−7 |
| 348 | 6,705 | −7.705e−4 | +1.195e−5 | −1.699e−5 |
| 349 | 6,960 | +3.156e−3 | +2.029e−3 | +1.299e−3 |
| 350 | 7,101 | +6.274e−3 | +3.683e−3 | +2.551e−3 |
| 373 | 10,140 | +14.505 | +14.541 | +14.479 |
| 377 | 10,458 | +1.121 | +1.111 | +0.01631 |

The six-shell gas rate first turns positive at step 341 and is
negative again at step 344. Its inverse at 341 is about 2.4 million
seconds, far longer than the time remaining in the recorded run.
At step 350 the corresponding time is 392 s, shorter than the
central sound crossing of 2,343 s. The accepted step is only 1.75 s.
Only 6.97 s of accepted steps remain after step 350. The background
evolves rapidly. A local growth rate alone cannot explain the finite
heating between snapshots.

### Sensitivity to the region and perturbation size

The [twelve-shell check](pilot/twelve/thermal.csv) keeps the same
mesh and perturbs twice as many temperatures. At steps 349 and 350
the gas growth rates agree with the six-shell values within 1e−13
relative. The slowest damping rates are much more sensitive to the
region. At 348 the gas rate changes from −1.699e−5 to −2.738e−7 s⁻¹.
The extra shells can introduce slower modes. This check says nothing
about convergence under spatial refinement.

Extending the [twelve-shell window](pilot/early/thermal.csv) back
to step 338 moves the first positive gas rate in this window to
step 340. At that step the rate is +2.27e−7 s⁻¹ in twelve shells
and −1.02e−6 s⁻¹ in six. By 342 the rates are +8.12e−6 and
+8.10e−6 s⁻¹. Both are negative by step 344. All first-face
derivatives agree exactly between the two regions at both
perturbation sizes. The [comparison](comparison.txt) shows why
the first weak positive gas rate is a poor marker of onset.

Halving h over the 68 six-shell samples changes pair_rate by at most
0.00223% and gas_rate by at most 0.0157%, using the larger magnitude
as denominator. The unperturbed first-face fluxes all match the
[earlier replay](../balance.csv) exactly. The energy calculation
reproduced all 408 rows of [the gas audit](../energy.csv) byte for
byte. All 52 checks on two linear thermal reservoirs passed.

### A different response at step 373

The largest gas rate is 14.479 s⁻¹, with a local timescale of
0.0691 s. Its product with the accepted step is 0.450. The gas
rates immediately before and after are 0.372 and 0.349 s⁻¹.
At step 373 the contribution from the temperature dependence of
the driving term is +13.583 s⁻¹ and the loss term adds +0.922 s⁻¹.
Here the second shell at 349.79 K dominates the pair response.
Its contribution to pair_rate is +12.819 s⁻¹, compared with
−0.178 and −0.286 s⁻¹ on the adjacent snapshots.

The [second shell's in-phase parcel Γ₁](../adiabat.csv) is 3.169,
−0.418 and 0.410 at those three steps. The direct first-law
calculation also gives a negative real part at step 373 (−0.381).
The buoyancy calculation divides by a mean of the two real Γ₁
values. These samples warrant checking the complex response before
interpreting the spike. They do not establish a singularity or
physical instability. There is no speed or flux cap in this probe.

The [pressure-forced calculation](phase/README.md) identifies two
poles in the conversion from pressure to density on a controlled
temperature scan. It tests a correction against an independent
simultaneous solve of the parcel perturbations. The strong inward
flux persists on the last pilot snapshot.

### First-law parcel response

The [first-law replay](parcel/six/thermal.csv) on 341bbab changes
the sign of 27 of 68 first-face fluxes. All 68 match the
[independent replay](../adiabat_trial.csv) exactly. At step 341
the six-shell gas rate is now −1.82e−7 s⁻¹. It is positive on
steps 342 and 343 and negative again at 344. The first face
still changes from damping to amplification between 348 and 349.
At 350 the gas rate is +0.002858 s⁻¹ in both the six-shell and
[twelve-shell](parcel/twelve/thermal.csv) calculations. Across
the six-shell samples, halving h changes the pair rate by at most
0.00143% and the gas rate by at most 0.0110%. See the
[perturbation and region checks](checks.txt).

The five-step overlap with the pressure experiment isolates the
contribution from carrying the complex response through division.
These are the largest real parts of gas eigenvalues in s⁻¹ on
identical pilot states with six perturbed temperatures.

| Step | Pilot | First law | First law and complex division |
|---:|---:|---:|---:|
| 371 | 0.08451 | 0.09535 | 0.09563 |
| 372 | 0.37187 | 0.71196 | 0.79274 |
| 373 | 14.479 | 9.766 | 8.764 |
| 374 | 0.34924 | 0.31222 | 0.31069 |
| 375 | 0.04009 | 0.03844 | 0.03840 |

At 373 the first-law correction reduces this rate by 32.6%.
Complex division reduces it by a further 10.3% relative to the
first-law value. At 372 both changes increase the rate. The
[pressure scan](phase/README.md) explains why the sensitivity
depends on the state. The remaining local maximum at 373
requires a separate explanation.

### Interface opacity

With the [interface opacity trial](../README.md#experimental-solver-replay)
at a2b2b48, the [six-shell replay](opacity/six/thermal.csv) first
gives inward flux at step 348. At 350 it gives −573.02 erg cm⁻² s⁻¹
and the pair response is still damping at −0.02254 s⁻¹. The pair
rate is positive on steps 371–375 and negative again at 376. The
gas rate first becomes positive at 372 and peaks at 13.680 s⁻¹
at 373. Halving the temperature increment changes this peak by
0.00237% or less. The [twelve-shell check](opacity/twelve/thermal.csv)
also gives damping at 350, with a much slower gas rate than in
six shells. These are the same pilot states, independent of the
new simulation with the opacity change.

## What the rates measure

Let Eᵢ denote the gas internal energy of shell i in erg, L the
outward convective luminosity in erg/s at the first interior face,
and Lᵢ its derivative with respect to Eᵢ. For a perturbation
(+q, −q) the linearized first-shell gain due to this face is

    dq/dt = (L₂ − L₁) q.

The inner and outer columns give −L₁ and L₂. Their sum is pair_rate
in s⁻¹. A positive value amplifies this redistribution locally.
A negative value damps it. The separate drive_rate and loss_rate
columns include their signs in the exported heat flux. In particular,
a positive loss_rate can amplify the perturbation. Flux itself is
in erg cm⁻² s⁻¹, positive outward. The capacities are dEᵢ/dTᵢ in
erg/K for the whole shell.

The other rates use more shells. At each endpoint differentiate the
following powers with respect to gas energy in each of the inner n
shells, holding the exterior state fixed. Report the largest real
part among the eigenvalues of each n by n matrix in s⁻¹.

* conv_rate uses the convective luminosity entering each shell
  minus the luminosity leaving it, including exchange with shell n+1.
* gas_rate uses the gas residual with the mass-change term removed,
  m de/dt = d(me)/dt − e dm/dt. Here e is specific gas energy.
* other_rate uses the difference of those two matrices, formed before
  computing the eigenvalues. These rates cannot be summed to decompose
  the total eigenvalue.

Perturb each shell temperature by ±h times its value. Divide the
difference of powers by the shell mass times the difference of
specific energies evaluated by the equation of state. The two
fractional changes, 2⁻¹² and 2⁻¹³, allow a check on truncation and
roundoff in differencing quantities that can nearly cancel.
Use the smaller perturbation for the reported rates.

The gas density, geometry, composition, bulk and turbulent speeds,
radiation fields and H₂ line losses stay fixed. Opacities, parcel
properties and the other temperature-dependent coefficients in
the residual are recomputed. The line loss has zero derivative by
construction in this diagnostic. The crossing time uses the radius
and gas sound speed of the first shell. The rates characterize
instantaneous thermal feedback on a fixed background. Neither
these derivatives nor their inverses are estimates of the full
coupled cloud's stability or physical lifetime.

## Reproduction

Use the scripts and checks alongside this report, Julia 1.12.6
and Python 3.11+. Set RUN to
the pilot directory, HERE to this directory and OUT to a fresh
path. Set PILOT, OPACITY and PARCEL to instantiated solver trees
601792e, a2b2b48 and 341bbab respectively. All three read the same
pilot states. Neither trial is a continuation of the pilot.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_THREADS=1
mkdir "$OUT"
manifest="$HERE/../../../../prefix.sha256"
for name in pilot opacity parcel; do
  case "$name" in
    pilot) project="$PILOT" ;;
    opacity) project="$OPACITY" ;;
    parcel) project="$PARCEL" ;;
  esac
  mkdir "$OUT/$name"
  julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$project" -e '
    include("test/test_cloud_thermal.jl")
    root,manifest,out=ARGS
    basename(out)=="pilot" && energy_history(root,joinpath(out,"baseline"),310,377,6)
    thermal_history(root,manifest,joinpath(out,"six"),310,377,6)
    thermal_history(root,manifest,joinpath(out,"twelve"),345,350,12)
  ' "$RUN" "$manifest" "$OUT/$name"
done
cmp "$OUT/pilot/baseline/energy.csv" "$HERE/../energy.csv"
python3 -B test/check_cloud_thermal.py "$HERE/.." "$OUT" > "$OUT/checks.txt"
cmp "$OUT/checks.txt" "$HERE/checks.txt"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$PILOT" \
  scripts/cloud_thermal.jl "$RUN" "$manifest" "$OUT/pilot/early" 338 344 12
cmp "$OUT/pilot/early/thermal.csv" "$HERE/pilot/early/thermal.csv"
cp -R "$HERE/phase" "$OUT/phase"
python3 -B test/check_cloud_thermal.py --compare "$OUT" > "$OUT/comparison.txt"
cmp "$OUT/comparison.txt" "$HERE/comparison.txt"
```
