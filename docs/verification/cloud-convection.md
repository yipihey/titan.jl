# Can time-dependent convection stay active in the ABN02 cloud?

The current closure fails a dilute-gas test. The strongest evidence
points to how Titan assigns a parcel its enthalpy contrast. Keep the
velocity and transport questions separate. The tests below change
neither production physics nor the initial state of an existing run.
A replacement closure is a research decision.

## What triggers the failure?

The [initialization audit][initial] confirms self-gravity plus a static
dark matter halo from ABN02 Figure 2A. Differencing the enclosed gas
mass from panel B produces a 49.46% density increase across face 83
at 0.352 pc. The instability starts there. The plotted spherical
averages do not determine the missing correlations of density,
velocity and thermal pressure in 3D.

In the [pressure-fit experiment][fit] with convection enabled, changing
only the initial mass distribution and resampling the measured cloud
profiles removes the local instability. At 1370 yr, shells 83 and 84
in Run 40 are at 178.47 and 179.00 K. Run 36, using the same ambient
pressure prescription and the original reconstruction, gives 23 and
4187 K. Suppressing the trigger tests the initial data. It cannot
validate the response to a genuine unstable gradient.

## Is the initial buoyancy force pointing the right way?

The [relative acceleration test][force] gives a restoring force at
the main inversion on both grids. At log face 83, gas pressure
accelerates the cloud inward at 3.80 times the magnitude of gravity.
A lighter parcel under that gradient accelerates inward faster than
its surroundings. Titan's velocity source uses the hydrostatic sign.
Two smaller radii give the opposite response. This test assumes a
pressure-balanced adiabatic displacement. At face 83 even the sound
crossing time between cell centres is 60,142 yr, much longer than
the development of the temperature split.

## What amplifies it?

1. **Parcel expansion.** The [fresh paired-rate run][fresh] reaches
   17.63 and 230.62 K by 931 yr. The receiving shell contributes
   99.992% of the face enthalpy contrast through its equilibrium
   radiation derivative. In the transparent gas, [local radiation
   transport][wave] gives a much smaller response. The actual line
   term heats the cold shell. Convection transfers power in the
   opposite direction and conserves the pair's energy.
2. **Startup.** The linearized parcel density deficit exceeds one
   from the first recorded step. The integrated speed through 931 yr
   corresponds to only 6.55e−7 of the half mixing length used in the
   contrast. This is a measure at a fixed face. The model has no
   resolved trajectory of an individual eddy. A [finite pressure
   test][budget] finds that warming the inner shell by the initial
   contrast requires 115% of its gas pressure under the parcel's
   equilibrium radiation assumption. Accumulating the contrast over
   the measured travel instead keeps both shells below one millionth
   through step 33. This is a sensitivity test on fixed histories.
3. **Chemical response.** Substituting gas thermodynamics alone can
   produce a negative in-phase heat capacity at the very slow
   turnover frequency. [Finite-duration forcing][finite] on the same
   history stays positive for both rate sets. The [cold H⁻ inverse][hm]
   separately explains a spurious molecular source after cooling
   starts. Restoring the historical low-temperature treatment in Run
   41 leaves the convective temperature split intact. In the
   [cold-shell energy balance][binding], most of the later atomic
   radiation loss tracks the decrease in H ionization energy.
   The temperature drop continues to track convective heat loss.
   [Hydrogen rate tests](cold-hydrogen/README.md) show that the
   magnitude of this later radiation loss is highly sensitive to
   the assumed infrared spectrum, even at fixed radiation energy.

## Tests for a proposed modification

* Check the optically thin and trapped limits against the evolved
  radiation response. Include an initially uniform radiation stress.
  Check the force and energy budgets together to avoid counting
  radiation enthalpy twice.
* Start from rest with a small resolved unstable gradient, then
  increase its amplitude. Compare the time to build the contrast,
  its sign and the integrated heat with finite-duration parcel
  calculations. Repeat for stable stratification and a decaying eddy.
* Test frozen, finite-rate and equilibrated chemistry separately.
  Recheck both the original and fitted profiles under spatial and
  temporal refinement. Preserve the stellar interior benchmarks.
  A density switch or a fitted temperature floor cannot establish
  these limits.

## Numerical controls

In the [fitted cloud at 4.345 Myr](continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/initial/pressure/supported/collapse/molecules/README.md), local chemistry
dominates the molecular increase. The central convective heat at
steps 105–147 is less than one millionth of net H₂ line cooling.

The [fitted cloud through 4.337 Myr][collapse] and the [step 99
refinement][refine] test the central heating separately. At [nearly
equal peak density][dense] the original and smooth grids have central
temperature excesses of 575 and 464 K, versus 0.009 K with the fit.
The [first-face replay][wall] finds inward convective transport in
all 108 late samples from two central grids. The parcel radiative
loss exceeds positive driving. In the outer donor case that loss
is negligible. A proposed change needs to cover both limits.

The [Run 36 stall][stall] occurs later in that failed experiment's step
sequence, after the outer split is established. In explorer history,
select **Step imbalance / (|ΔE| + |work| + |sources|)** and inspect
signed energy terms. Confirm any suspected stall with checkpoint
comparisons. None of these trajectories is a verified stellar endpoint.

[force]: continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/drivers/acceleration/README.md
[initial]: continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/initial/README.md
[fit]: continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/initial/pressure/supported/README.md
[fresh]: continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/drivers/detachment/evolution/README.md
[binding]: continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/drivers/detachment/evolution/end128/README.md
[budget]: continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/drivers/detachment/evolution/README.md#can-that-warm-parcel-exist-at-fixed-pressure
[wave]: continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/drivers/wave/README.md
[finite]: continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/drivers/finite/README.md
[hm]: continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/drivers/detachment/README.md
[collapse]: continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/initial/pressure/supported/collapse/README.md
[refine]: continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/initial/pressure/supported/collapse/refinement/README.md
[stall]: continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/stall/README.md
[dense]: continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/initial/pressure/supported/collapse/dense/README.md
[wall]: continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/combined/core/README.md#which-term-heats-the-centre
