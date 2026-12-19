# Refining just the central sphere

Run 35 starts at z = 19 using solver
`27876c932f8ebe55bf026d5211cbd70b1239db6a`. Run 34 is the
[100-shell control](../). The new mesh divides the innermost
0.03 solar radii into four equal radial widths. It keeps the
99 exterior shells fixed. This isolates sensitivity to the central
mesh where the [earlier trial](../../donor/stop/) developed strong
inward heat transport. The second mesh alone cannot establish a
convergence order.

The launch record matched all 86 source hashes in the clean checkout.
The [radial grid audit](grid/) checks the origin and independently
integrates shell densities through the end of both runs.
Both runs use the same configuration, boundary data and Julia manifest.
All 100 positive face radii and the [outer gas, radiation and
composition fields](initial.csv) match at initialization. Recomputing
the line transfer changed 120 of 6,237 outer H₂ level populations.
The largest absolute change was 1.32e−23. The public Explorer served
the same 51,088 bytes as the initial local profile.

## First step

At 2,000,000 s the first shared face is at 2.0871e9 cm. The saved
[gravity accelerations](pair1/forces.csv) agree at −2.7254e−17 cm/s².
Pressure acceleration is −2.51e−15 cm/s² in the control and zero
on the refined grid. The control pressure jump is only −6.46e−27
dyn/cm². Subtraction of nearly equal pressures makes a relative
comparison of accelerations unreliable here. The [outer density and
temperature](outer1.csv) differ by at most 2.14e−13 fractionally.
The [mass-weighted central temperatures](pair1/regions.csv) differ
by about 3e−11 K. Compare the same sphere by summing the four
inner shells, including for [H₂ rates](pair1/lines.csv) and
[convective power](pair1/powers.csv).

## Pressure resolution through step 20

At 13297026920.318604 s, [outer](outer20.csv) density and temperature
differences remain below 4.61e−12 fractionally. Inside the shared
sphere the [molecular inventory](pair20/lines.csv) is 5.07e−11
lower fractionally on the finer grid. The [pressure acceleration](pair20/forces.csv)
in the control is now outward at +2.51e−15 cm/s². On the finer grid
it is again zero. Gravity agrees at −2.7254e−17 cm/s².

At a face of radius r the pressure drop required to offset gravity
alone is |g| times the mean of the two adjacent shell masses divided
by 4πr². This is a scale for comparison. The gas need not be static.
The two meshes assign different masses to the same face.

| At step 20 | [Control](base.csv) | [Refined](fine.csv) |
|---|---:|---:|
| Left gas plus turbulent pressure (dyn/cm²) | 4.165e−11 | 4.165e−11 |
| Float64 spacing there (dyn/cm²) | 6.462e−27 | 6.462e−27 |
| Drop to offset gravity (dyn/cm²) | 7.020e−29 | 5.599e−29 |
| Spacing divided by required drop | 92.05 | 115.42 |
| Zero jumps in first 20 endpoints | 3 | 6 |

The two independently rounded absolute pressures cannot represent
that balance. A more precise subtraction after rounding cannot recover
the missing difference. Across both sets of 20 endpoints the replayed
pressures reproduce every exported pressure acceleration at Float32
precision. The measured jumps range from −4 to +4 pressure increments.
The maximum [continuum residual](history/radiation_budget.csv) divided by
shell radiation energy is 5.85e−16. Neither the residual nor the early
agreement in bulk fields establishes accuracy of the central force.
These measurements do not establish a cause for the earlier thermal
runaway. No clamp or change to the evolution equations was applied.

## Shared time at step 242

Both runs reached 136853835481474.06 s. The two central cells occupy
different volumes. The innermost [refined temperature](history/diagnostics.csv)
is 1886.15 K, compared with [1147.20 K in the control](../history/diagnostics.csv).
To compare equivalent regions, sum over the central sphere of radius
2.0871e9 cm. The [mass-weighted temperatures](pair242/regions.csv)
then differ by just 0.61%. Other differences remain large.

| Quantity at this radius | Control | Four inner cells |
|---|---:|---:|
| Enclosed mass (g) | 4.1390e13 | 4.3508e13 |
| Mass-weighted temperature (K) | 1147.20 | 1140.20 |
| [H₂ inventory](pair242/lines.csv) (molecules) | 8.8084e34 | 9.5390e34 |
| [H₂ line loss](pair242/powers.csv) (erg/s) | 4.7478e14 | 5.4115e14 |
| Net convective heating (erg/s) | 4.8031e14 | 5.4591e14 |
| [Gravity at the face](pair242/forces.csv) (cm/s²) | −6.3420e−13 | −6.6666e−13 |
| Pressure acceleration (cm/s²) | +7.0032e−13 | +9.5862e−13 |
| Net momentum rate / dual mass (cm/s²) | −3.2970e−14 | +1.9753e−13 |

Positive values point outward. The net includes viscosity, momentum
transport and radiation. The momentum rate has opposite signs on the
two meshes. The radial velocity is inward on both. At this instant
the convective heating exceeds
the line loss by 1.16% and 0.88% respectively. Those two terms alone
do not determine the thermal evolution.

The [exterior density](outer242.csv) differs by up to 4.15% using
the control as denominator. The final accepted durations were 1.586e10
and 9.233e8 s. The two adaptive histories confound time and space
errors. The [last-step refinement](stages/) probes local sensitivity to
the time integration. It cannot bound errors accumulated earlier in
the collapse. No protostar is identified.
The public Explorer returned all 243 profiles through this step,
matching 12,414,384 bytes of local radial data.

## Mass transport changes the interpretation

The velocity derivative at the shared radius points outward on both
meshes at the saved endpoint. Define M as half the sum of the two
adjacent shell masses. At fixed radius the product rule gives

    ∂u/∂t = ∂(Mu)/∂t / M − (u/M) ∂M/∂t.

The first term is the Explorer field `mom_net`. The second uses both
continuity rows, checked against the corresponding mass fluxes.
Gas flows inward and M increases on both meshes. The mass correction
therefore points outward. In the control it exceeds the first term
in magnitude. The fixed-radius derivative also differs from the
acceleration following a moving gas element.

| At step 242 | [Control](velocity-base.csv) | [Four cells](velocity-fine.csv) |
|---|---:|---:|
| Dual mass M (g) | 4.661e13 | 4.024e13 |
| ∂M/∂t (g/s) | +419.4 | +382.5 |
| −(u/M) ∂M/∂t (cm/s²) | +4.728e−14 | +5.250e−14 |
| Instantaneous ∂u/∂t (cm/s²) | +1.431e−14 | +2.500e−13 |
| With separate pressure differences (cm/s²) | +6.323e−15 | +2.473e−13 |
| Mean Δu/Δt over the accepted step (cm/s²) | −2.691e−14 | −6.257e−14 |

Use the last two velocities in each file and the corresponding accepted
duration for the final row. These intervals end at the same time but
start at different times. An instantaneous endpoint derivative cannot
explain the finite change by itself. The separate pressure calculation
subtracts adjacent gas pressures and adjacent turbulent pressures before
adding the differences. It leaves each pressure component unchanged.
It tests the final additions only and leaves the simulated state intact.

Through step 242, a single pressure spacing equalled or exceeded the
drop needed to oppose gravity at 173 [control](base.csv) and 178
[refined](fine.csv) endpoints. The last such steps were 195 and 197.
There were 43 and 39 exact zero differences. At step 242 the measured
drops span 44 and 52 spacings. One spacing then corresponds to 2.51%
and 2.77% of gravity respectively. Earlier errors in the pressure
components and the accumulated trajectories remain unbounded by this
last-operation test.

## Central heating after the common time

Both continuations transport heat inward across the first face while
the central shell is already hotter than its neighbour. Compare the
first saved central temperature crossings on the [control](heat-base.csv)
and [refined mesh](heat-fine.csv). Each pair brackets the same temperature
threshold at **different physical times**. A 1000 K sampling interval
separates the rapid changes for inspection. It imposes no constraint
on the solver. Neither run has identified a protostar in this interval.

| Threshold (K) | Grid | Step | Centre / next shell (K) | Convective heating (erg/s) | H₂ loss (erg/s) | F / (w U) |
|---:|---|---:|---:|---:|---:|---:|
| 3000 | Control | 269 | 3043 / 2353 | 1.92e15 | 2.77e14 | −0.00298 |
| 3000 | Refined | 259 | 3077 / 2127 | 6.57e12 | 2.27e12 | −0.000619 |
| 4000 | Control | 282 | 4082 / 2648 | 3.83e19 | 2.97e12 | −61.1 |
| 4000 | Refined | 272 | 4048 / 2327 | 5.86e16 | 5.99e10 | −5.35 |
| 5000 | Control | 289 | 5104 / 2762 | 3.85e21 | 6.64e11 | −6371 |
| 5000 | Refined | 280 | 5054 / 2511 | 1.70e19 | 1.66e10 | −1556 |
| 6000 | Control | 293 | 6174 / 2385 | 7.59e22 | 6.63e11 | −123008 |
| 6000 | Refined | 285 | 6076 / 2486 | 4.98e20 | 1.77e10 | −42236 |
| 7000 | Control | 298 | 7171 / 1905 | 5.80e23 | 8.69e11 | −929613 |
| 7000 | Refined | 288 | 7019 / 2430 | 3.75e21 | 2.03e10 | −296851 |

F is the outward convective enthalpy flux, w the turbulent speed
and U the mean of ρ k_B T / m_H in the two cells. The ratio compares
the enthalpy density implied by F/w with a gas thermal scale. U is
neither the full material enthalpy density nor a limit on convection.
The first face lies at 2.0871e9 cm in the control and 5.21775e8 cm
on the refined grid. At the original radius, face four of the
refined grid, the 5000 K reading gives −31.1 and total heating of
7.12e18 erg/s. Refining the centre changes both the rate and its
spatial distribution. The very large implied contrasts on both grids
motivate testing the assumptions behind the convection model.

The script checks the two estimates of face luminosity against
their export rounding bounds. The table uses integrated shell
heating and line loss from the saved snapshot. In the CSV,
`exchange_erg_s` sums the snapshot turbulent energy exchange with
gas inside the selected radius. It excludes the time increment.
None of these terms alone closes the energy equation. The recorded
values are instantaneous. The common threshold series ends at 7000 K.

## Checking the parcel response

The [control](contrast-base.csv) and [refined](contrast-fine.csv)
tables pair the first-face Explorer measurements with full precision
replay from step 242. Across all interior faces, 5841 control and
4998 refined powers agreed within their export rounding bounds.
The largest errors were 0.4872 and 0.4575 times the bound. For
2797 and 2232 of those samples respectively the turbulent speed
was nonpositive or the exported power was indistinguishable from zero.
Those samples have no resolved F/w.

The [linearized density deficit](../../../../../../) D equals
δ θ, where θ is the fractional temperature perturbation of the
parcel and δ is the thermal expansion coefficient at constant pressure.
This is a different dimensionless quantity from F/(w U). At the first
face, D first falls below −1 in this window at step 290 on the
control and 286 on the refined grid. By the 7000 K crossings it
is −26.67 and −3.47 respectively. In both cases the linear correction
exceeds the reference density in magnitude even though |θ| remains
below 0.002. The parcel expansion is outside its small perturbation
regime. Agreement between the two implementations of the power
diagnostic cannot validate the physical approximation.

## Which term heats the centre?

The sign test differs from the [outer donor and receiver](../../buoyancy/drivers/detachment/evolution/).
At the first interior face, the driving contribution to the parcel
temperature contrast is **positive** in all 59 [original](expansion-base.csv)
and 49 [refined](expansion-fine.csv) samples. Yet the final contrast θ
is **negative** in every sample. The eddy radiative loss exceeds the
drive. With positive w and c_P this gives inward heat transfer from
shell 2 to the hotter central shell. This loss term affects the sign
of convective transport. It is distinct from the explicit radiative
transfer through the face.

| Grid, step | Central T (K) | Driving contrast | Loss contrast | Net θ | Inner radiation share of c_P |
|---|---:|---:|---:|---:|---:|
| Original 282 | 4082 | 6.3162e−4 | 6.3623e−4 | −4.6145e−6 | 96.97% |
| Refined 272 | 4048 | 2.2021e−4 | 2.2027e−4 | −6.4652e−8 | 98.82% |
| Original 298 | 7171 | 2.9308e−4 | 1.7546e−3 | −1.4615e−3 | 99.99% |
| Refined 288 | 7019 | 6.3988e−5 | 1.3998e−4 | −7.5994e−5 | 99.96% |

Use the replayed θ directly to avoid subtracting two nearly equal
rounded components. The driving contrast is α_MLT times the first
cell's saved cv_sup because the origin value is zero and the profile
averages the two faces. Loss contrast is drive minus θ. Independent
validation here concerns the sign and algebra of the flux. The loss
is inferred, with no independent opacity estimate.

The equilibrium photon terms in the coupled c_P account for at least
99.44% of the face mean in both samples taken together. The shares
use the same direct and expansion terms as the outer donor analysis.
Here the receiving side is the inner shell. Δh and c_P fractions
agree at fixed θ. This decomposition cannot predict the flux after
changing thermodynamics. In particular the loss coefficient includes
1/c_P and cancels c_P in that part of the flux. The inner and outer
cases test different limits of the same prescription.

The check compares the face expansion coefficient to the mean of
two Float32 values within one relative spacing. Reconstructing the
net flux from the replayed θ uses 16 Float64 epsilons for reordering
the short product. The archived face flux is also checked against
the two neighboring shell powers in the original replay.

## Reproduction

Use the [cloud environment](../../) and the [parent checks](../)
with a clean solver checkout and new output directories. Before the
cloud launch, all 207 smoke checks, seven supervisor checks and the
two-step Eulerian run passed. Use the same tables as the control.

```sh
bin/titan run z19 --nz 103 --core-cells 4 --rtol 0.005 \
  --compatible-gravity-work --h2-tables "$TABLES" --every 1 --snap 1 \
  --steps 512 --until 136853835481474.06 --wall 14400 --out "$FINE"
```

After the common time, run the following from the corresponding
original solver checkout for each RUN. The archived comparison
uses only the first 300 and 290 accepted steps respectively.

```sh
bin/titan resume "$RUN" --h2-tables "$TABLES" --every 1 --snap 1 --steps 128 --wall 10800
```

From the analysis checkout, set BASE to Run 34, FINE to Run 35,
HERE to this directory and OUT to a fresh path. Checkpoints and
profiles remain in their original directories.

```sh
set -e
mkdir "$OUT"
for file in Manifest.toml config.toml boundary.toml
do
  cmp "$BASE/$file" "$FINE/$file"
done
python3 -B scripts/compare_cloud_states.py --split-core \
  "$BASE/ck/ck_000000000.h5" "$FINE/ck/ck_000000000.h5" > "$OUT/initial.csv"
cmp "$HERE/initial.csv" "$OUT/initial.csv"
for n in 1 20 242
do
  tag=$(printf '%09d' "$n")
  python3 -B scripts/compare_cloud_states.py --split-core \
    "$BASE/ck/ck_$tag.h5" "$FINE/ck/ck_$tag.h5" > "$OUT/outer$n.csv"
  cmp "$HERE/outer$n.csv" "$OUT/outer$n.csv"
  python3 -B scripts/compare_line_profiles.py "$BASE" "$n" "$FINE" "$n" \
    --nested --report "$OUT/pair$n"
  diff -r "$HERE/pair$n" "$OUT/pair$n"
done
python3 -B scripts/cloud_prefix.py --at-least "$BASE" 300 "$HERE/../history"
python3 -B scripts/cloud_prefix.py --at-least "$FINE" 290 "$HERE/history"
python3 -B scripts/cloud_enthalpy.py "$BASE" 0 300 1 --temperature 3000 4000 5000 6000 7000 > "$OUT/heat-base.csv"
python3 -B scripts/cloud_enthalpy.py "$FINE" 0 290 4 --temperature 3000 4000 5000 6000 7000 > "$OUT/heat-fine.csv"
cmp "$HERE/heat-base.csv" "$OUT/heat-base.csv"
cmp "$HERE/heat-fine.csv" "$OUT/heat-fine.csv"
```

For the pressure check, use the clean 27876c9 solver as SOLVER for both
meshes. The only source changes from the control concern initialization
and command-line options. The endpoint replay reads existing states
without advancing them. It checks the saved accelerations, gas heating
and Mach numbers before exporting the full precision pressures.

```sh
julia --compiled-modules=existing -O0 -t1 --startup-file=no --project="$SOLVER" -e '
include("scripts/cloud_energy.jl")
for (root,out,shells) in ((ARGS[1],ARGS[2],2),(ARGS[3],ARGS[4],5))
    energy_history(root,out,1,242,shells)
end' "$BASE" "$OUT/base" "$FINE" "$OUT/fine"
python3 -B scripts/pressure_spacing.py "$BASE" "$OUT/base/energy.csv" 1 > "$OUT/base.csv"
python3 -B scripts/pressure_spacing.py "$FINE" "$OUT/fine/energy.csv" 4 > "$OUT/fine.csv"
cmp "$HERE/base.csv" "$OUT/base.csv"
cmp "$HERE/fine.csv" "$OUT/fine.csv"
```

For the instantaneous velocity budgets, check each checkpoint against
its archived digest before evaluating the residual. Compare the three
replayed momentum fields with the stored Float32 fields at every step.

```sh
julia --compiled-modules=existing -O0 -t1 --startup-file=no --project="$SOLVER" -e '
include("scripts/cloud_velocity.jl")
for (run,manifest,out,face) in ((ARGS[1],ARGS[2],ARGS[3],1),(ARGS[4],ARGS[5],ARGS[6],4))
    velocity_history(run,manifest,out,220:242,face)
end' "$BASE" "$HERE/../history/prefix.sha256" "$OUT/speed-base" \
     "$FINE" "$HERE/history/prefix.sha256" "$OUT/speed-fine"
for side in base fine
do
  run="$BASE"
  if [ "$side" = fine ]; then run="$FINE"; fi
  cmp "$HERE/velocity-$side.csv" "$OUT/speed-$side/velocity.csv"
  python3 -B test/check_cloud_momentum.py --velocity "$run" "$OUT/speed-$side/velocity.csv"
done
```

To check every interior face against the original convection model,
replay the saved endpoints under the same solver and compare each
face power with its Explorer reconstruction. Store the first face
for the parcel comparison.

```sh
for side in base fine
do
  run="$BASE"
  manifest="$HERE/../history/prefix.sha256"
  last=300
  if [ "$side" = fine ]; then
    run="$FINE"
    manifest="$HERE/history/prefix.sha256"
    last=290
  fi
  dest="$OUT/contrast-$side"
  julia --compiled-modules=existing -O0 -t1 --startup-file=no --project="$SOLVER" \
    scripts/cloud_contrast.jl "$run" "$manifest" "$dest" 242 "$last"
  python3 -B test/check_cloud_enthalpy.py "$run" "$dest/contrast.csv" "$last" 1 \
    --first 242 > "$dest/verified.csv"
  cmp "$HERE/contrast-$side.csv" "$dest/verified.csv"
  python3 -B test/check_cloud_expansion.py "$run" "$dest/verified.csv" \
    | cmp - "$HERE/expansion-$side.csv"
done
```
