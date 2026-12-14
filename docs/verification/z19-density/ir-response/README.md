# Does infrared radiation move into equilibrium with the gas?

**In the dilute cloud, the angular solution responds very weakly.**
This is already true before the cold shell develops. At the red
startup peak the equilibrium IR enthalpy response in shell 119
would exceed the material response by a factor of 2,073. A spherical
transport probe gives 3.09e−9 times the material response. At the
dense centre of Run 57, the two IR predictions agree to about
0.101% at step 230. The IR group then represents only 9.4% of the
Planck temperature derivative. This test cannot establish LTE in
the other five groups.

The [convection comparison](../branch-response/README.md) tests
the optical-depth weight used by the other solver branch on
these histories, including the effect on the pressure gradient.

![Positive IR responses in seven fixed states, with a logarithmic horizontal scale](compare.png)

The figure compares separate experiments. Each pair of markers
belongs to one shell at the same time. The **ratio** below is
the response of IR energy density plus radial radiation pressure
divided by the response of gas enthalpy density, per unit change of
ln T at fixed density and abundances. The equilibrium column
assumes an isotropic Planck spectrum at the gas temperature.

| History | Step | Shell | T (K) | Transport ratio | Equilibrium ratio |
|---|---:|---:|---:|---:|---:|
| [Red startup](red/analysis.csv) | 39 | 119 | 261 | 3.09e−9 | 2,073 |
| [Run 58](fine/analysis.csv) | 34 | 139 | 173 | 6.06e−9 | 357,550 |
| Run 58 | 93 | 139 | 217 | 1.045e−8 | 669,112 |
| Run 58 | 93 | 138 | 5.14 | −5.67e−6 | 9.76 |
| [Shorter replay](short/analysis.csv) | 115 | 113 | 614 | 6.46e−10 | 1.001e7 |
| Shorter replay | 115 | 114 | 11.53 | −1.67e−8 | 96.2 |
| [Run 57](dense/analysis.csv) | 180 | 1 | 1,374 | 2.06e−11 | 0.0773 |
| Run 57 | 220 | 1 | 2,945 | 5.55e−7 | 1.53e−6 |
| Run 57 | 230 | 1 | 4,211 | 6.352e−8 | 6.358e−8 |

## Two different problems

The [red dotted comparison](../../red/startup/README.md) begins at
a later ABN02 output. Peak outward motion is 21.25 m/s in Run 55
at step 39. The outward convective heat flux on its fastest face,
119, vanishes at that snapshot. A discrepancy in the assumed
parcel response alone does not identify the driver of a velocity
oscillation. See the [stage measurements](red/README.md).

The [cold shell](../nested199/pulse/enthalpy/cold/README.md) is a
separate failure in the z = 19 calculation. At step 93 the flux
through face 138 is +7.268e−5 erg cm⁻² s⁻¹ from 5.14 to 217.10 K.
The [shorter timestep schedule](../nested199/pulse/matched/longer/cold/README.md)
also develops a cold shell at another location and age. The
Γ₁ floor in `54c5d2d` does not reverse either effect in these
fixed states. A signed heat flux by itself cannot diagnose
instability in a stratified fluid.

The [Run 58 decomposition](fine/parts.csv) attributes nearly all
the positive response in 139 at 93 to HD. In 138 the negative
derivative comes mainly from the atomic bound-bound source.
The [replay](short/parts.csv) shows the same distinction in shells
113 and 114. These are derivatives of a forced radiation solution.
A negative value does not imply negative material heat capacity.
The local temperature perturbation, fixed composition and fixed
background differ from a moving parcel at nearly constant pressure.
The test offers no calibrated prescription for Γ₁, heat capacity,
buoyancy or a threshold for switching transport. The coupled
solver and initial conditions are unchanged.

## Measurement and uncertainty

* [Rebuild the group](../../../../scripts/cloud_ir_response.jl)
  from a verified checkpoint using its solver, registered tables,
  initial angular history and 54.5 K bath. The IR upper edge is
  0.7551 eV. Resolved H₂ line cooling remains in the separate
  nonlocal calculation. The local molecular contribution to this
  group is HD. We perturb neither the H₂ populations nor the
  nonlocal line transfer. This test isolates the IR group and
  cannot certify the complete photon budget.
* Change just one shell temperature by ±2⁻¹² and repeat at ±2⁻¹³.
  Recompute extinction and emissivity including absorption of the
  bath. Keep velocities, chemical populations, material density,
  evolved group energies and fluxes fixed in this coefficient pass.
  Use the saved step duration as a **probe horizon**, with a single
  backward Euler formal sweep. The probe starts from the endpoint
  and does not reproduce a TR-BDF2 step.
* [Differentiate the sweep](../../../../scripts/ir_shell_response.jl)
  along these coefficient slopes. The incident perturbation is
  zero. The previous excess intensities enter the derivative with
  respect to extinction. For each shell j, column j of B is the
  vector of shell means from unit isotropic emission per cm in j
  with zero history. For coherent isotropic scattering solve
  (I − B diag(ρσ)) δE = direct. Reintegrate the scattered field
  and add its radial pressure moment. Only the scattering return
  is implicit. This dense matrix is for offline checks only.
* In each `response.csv`, `h` is the fractional probe size.
  `gas` and `pg` are derivatives of ρe + p and p. `energy`,
  `pressure` and `direct` give the local IR energy, radial pressure
  and energy before scattering return. All five are in erg cm⁻³.
  `dchi` is in cm⁻¹ and `dq` in erg cm⁻⁴. Each `medium.csv`
  includes the group fraction `weight` of the Planck derivative,
  `eq` = 4 a T⁴ weight, shell extinction depth and the distance
  light travels in shell widths. The equilibrium numerator is
  4 eq / 3. `parts.csv` gives component ratios for the smaller
  probe and repeats the total with the horizon halved and doubled.
* A second test injects a unit equilibrium energy perturbation
  through the absorptive coefficient alone at frozen opacity.
  `unit_E`, `unit_P` and `unit_direct` are dimensionless. At step
  220 of Run 57 the [unit energy responses](dense/medium.csv)
  are 0.363 in shell 1 and 0.936 in shell 16. At 230 they reach
  0.9990 and 0.9999. In the [Run 58 neighbor](fine/medium.csv)
  at 93 the unit response is 4.41e−14.
* The [independent check](../../../../test/check_ir_shell_response.py)
  verifies the clock, mesh, temperature and density from HDF5 and
  integrates the direct thermal response along a chord in both
  directions. All 109 direct values agree within 1e−12 relative
  on the solver quadrature. The allowance includes roundoff in
  different path sums and subtraction in the exponential integral.
  Subdividing impact annuli into 4 and 16 equal areas changes the
  direct response by up to 12.41% at 16, about 6.6% in the dilute
  outer shells. This checks angular sampling only. No convergence
  claim for pressure moments or radial resolution follows.
* The largest normalized scattering residual is below 7.3e−16.
  The largest relative imbalance of injection, storage, absorption
  and escape in the unit probe is below 1.2e−15. The unexplained
  component of the temperature derivative is below 9.4e−13 of
  the signed total. Halving the temperature perturbation changes
  that ratio by up to 0.203% in Run 57 at step 210 and less than
  6e−7 **relative** in the other three data sets. At step 93 in
  shell 139, changing the horizon yields 1.015e−8 to 1.062e−8.
  These sensitivity tests cannot substitute for convergence of a
  coupled calculation. The `analysis.csv` change columns are absolute
  differences in ratios.

## Interrupted Run 58 and replay on a phone

The last verified file is [step 106](fine/prefix.sha256) at
491,003.22945 yr with central temperature 151.8866 K. Shell 138
is at 0.3742 K beside shell 139 at 221.81 K. Treat rates at these
extreme low temperatures as numerical diagnostics only. The last
accepted interval advanced 4.251e6 s in 480.47 wall seconds on one
worker. The process reported peak RSS of 6.59 GB. Both worker and
supervisor disappeared. The log gives no cause. The old status
still says running and the old summary describes step 23. Neither
is authoritative. The original writer lock was left in place.
This run fails the scientific check and is excluded from the
flagship result.

The two [local archives](fine/archives.sha256) in
`/Users/tabel/Projects/titan-line-checks` preserve the 107 checkpoints,
source, inputs, logs within the run and explorer export. Extract
both into a new directory to inspect the saved data. No lock or
live process is recreated. Use a fresh `OUT`. Shell examples assume
Bash and the repository root as working directory.

```bash
d=docs/verification/z19-density
q="$d/ir-response"
FINE="$OUT/recovered"
mkdir "$FINE"
(cd "$ARCHIVES" && shasum -a 256 -c "$OLDPWD/$q/fine/archives.sha256")
for file in run58-step106.tar.gz run58-step106-export.tar.gz
do
  tar -xzf "$ARCHIVES/$file" -C "$FINE"
done
python3 -B scripts/cloud_prefix.py "$FINE" 106 "$OUT/pin" --extend
cmp "$q/fine/prefix.sha256" "$OUT/pin/prefix.sha256"
python3 -B scripts/cloud_enthalpy.py "$FINE" 93 106 138 > "$OUT/face138.csv"
cmp "$q/fine/face138.csv" "$OUT/face138.csv"
```

Use `?run=run58&view=convection&step=93&zone=138&field=parcel_to_cooler`.
The sign is the outward convective flux times the sign of inner
minus outer gas temperature. A negative value means transport toward
hotter gas. Equal stored log temperatures leave a gap, as does the
outer boundary. The [step 93–106 comparison](fine/face138.csv)
uses power reconstructed from adjacent luminosities and heating.
For a local server URL ending in `?run=run58`, Chrome and Playwright
can check the selected zone, CSV download, time track and layout.

```bash
e="$d/nested199/pulse/enthalpy"
node test/explorer_enthalpy.cjs "$URL" "$e/response.csv"
node test/explorer_enthalpy.cjs "$URL&field=parcel_to_cooler" "$e/cold/response.csv"
node test/explorer_enthalpy.cjs "$URL&field=parcel_to_cooler" "$q/fine/face138.csv"
node test/explorer_hover.cjs "$URL"
```

## Repeat the radiation probes

Use Julia 1.12.6, Python 3.11 or later, HDF5 tools, and the registered
`TABLES` in [the Run 57 environment](../surface/later/README.md).
`SOLVER` is `900a318fd088f438446b75e24b9234201407e903` for Run 57
(`RUN`), Run 58 and the [matched trial](../nested199/pulse/matched/longer/cold/README.md)
(`TRIAL` holds `trial-*.h5`). `RED_SOLVER` is
`0757d84eff4e53f2986aaeebe3f0e2b902129bc6` for
[the red child](../../continuum/angular/continued.md) (`RED`).
Use the pinned snapshots with the commands below. The probes also
emit the full opacity table for the independent check. It is
regenerated on demand.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1)
"${j[@]}" --project="$SOLVER" test/test_ir_shell_response.jl
f="$d/nested199/pulse"
trialpin="$f/matched/longer/cold/replay.sha256"
redpin=docs/verification/continuum/angular/continued/prefix.sha256
cat "$d"/{startup,continuation,crossing,origin,fallback,thermo,molecular,iteration,opaque,sequence,destruction,hd-cycle,pool,surface,surface/later}/prefix.sha256 > "$OUT/57.sha256"
probe=(scripts/cloud_ir_response.jl "$TABLES")
"${j[@]}" --project="$SOLVER" "${probe[@]}" "$FINE" "$q/fine/prefix.sha256" "$OUT/fine" 137,138,139 34 49 69 79 80 89 93 97 101 104 105 106
"${j[@]}" --project="$SOLVER" "${probe[@]}" "$RUN" "$OUT/57.sha256" "$OUT/dense" 1,8,16,32 180 210 220 230 240
"${j[@]}" --project="$SOLVER" "${probe[@]}" "$FINE" "$f/pin/prefix.sha256" "$OUT/short" 113,114,115 --replay "$TRIAL" "$trialpin" 92 100 107 108 114 115
"${j[@]}" --project="$RED_SOLVER" "${probe[@]}" "$RED" "$redpin" "$OUT/red" 1,117,118,119,120 27 35 37 38 39 40 41
check=(python3 -B test/check_ir_shell_response.py)
"${check[@]}" "$FINE" "$q/fine/prefix.sha256" "$OUT/fine" "$OUT/fine/analysis.csv"
"${check[@]}" "$RUN" "$OUT/57.sha256" "$OUT/dense" "$OUT/dense/analysis.csv"
"${check[@]}" "$TRIAL" "$trialpin" "$OUT/short" "$OUT/short/analysis.csv" --trial
"${check[@]}" "$RED" "$redpin" "$OUT/red" "$OUT/red/analysis.csv"
for set in fine dense short red
do
  for name in analysis response medium parts
  do
    cmp "$q/$set/$name.csv" "$OUT/$set/$name.csv"
  done
done
python3 -B "$q/compare.py" | rsvg-convert -o "$OUT/compare.png"
```
