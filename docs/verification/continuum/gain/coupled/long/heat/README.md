# Convection and cooling in the contracting gas

In the [spectral pilot](../README.md) at step 262, convective heating in
the innermost shell was 73.05% of H₂ cooling. That shell contained only
2.615e−21 solar masses. The same ratio for the inner 8.83 solar masses
was indistinguishable from zero at the precision of the saved profiles.

## Spatial budget

The [power integrals](heat.csv) use three regions at each of steps
236–262. The half-density region includes shells before the first
drop below half the central gas density, using stored log density.
This selection changes in radius and mass. The powers are instantaneous.
No integral here tracks the energy content of a moving mass.

| Region at 262 | Shells | Positive convective heating (erg/s) | Convective cooling magnitude (erg/s) | Net H₂ loss (erg/s) |
|---|---:|---:|---:|---:|
| Innermost shell | 1 | 1.932e11 | 0 | 2.644e11 |
| Half-density | 69 | 4.744e28 | 4.744e28 | 6.726e32 |
| Whole grid | 100 | 4.569e32 | 4.569e32 | 1.236e34 |

Over all 27 frames the sum of positive convective heating inside the
half-density region was at most 0.02231% of its H₂ cooling. For the
whole grid the corresponding range was 3.70–6.96%. The outer
convective power at the half-density boundary was zero in the saved
data throughout. Heating and cooling largely cancel within the region.
These results leave the effects of local redistribution, turbulent
pressure, species diffusion and gas exchange to be assessed separately.

The [force moments](forces.csv) use the same [interior-face
convention](../slow/README.md). At half density the ratio of outward
pressure to gravity fell from 0.99591 to 0.98715 between steps 236 and
262. At 262 the inward advection and viscosity moments were 0.03456
and 0.00154 times the gravity magnitude. The total was 0.04894 inward.
This is a momentum balance including transport through a fixed grid.
It does not directly give the acceleration of a fluid parcel.

## Cross-checks

Evaluate shell volumes from checkpoint radii and gas masses from
density times volume, following build_old_stage. Integrate cv_heat
against those masses and h2_line_net against volume. At a regular
centre the inner luminosity is zero. To recover the convective power
at the last included face, take the last shell's stored mean luminosity
in erg/s and subtract half of that shell's signed heating power.

Over the 81 regions, the absolute difference between integrated
convective heating and inward boundary power was below 3.12e−8
times the sum of absolute shell powers and absolute boundary power.
Integrated H₂ loss differed from the reported outward line luminosity
by less than 9.71e−8 of the loss. These checks use Float32 outputs of
related quantities. Agreement checks normalization and cancellation.
It does not validate the underlying transport law.

## Reversal in the first shell

Central convective heating is positive at 26 of the 27 snapshots. At
253 the flux is outward and its cooling magnitude is 69.28% of the
local line cooling. The temperature still rises across this step.
[Checkpoint replays](inner.csv) recover the terms of the time-dependent
convection model. At the first interior face the flux is proportional
to the difference between the superadiabaticity and the loss term
2Uw/a, with a positive prefactor for these samples.

| Step | T at centre (K) | w (cm/s) | Superadiabaticity | Difference | Outward flux (erg cm⁻² s⁻¹) |
|---|---:|---:|---:|---:|---:|
| 252 | 462.20 | 15.961 | 0.001051679 | −1.3251e−9 | −1.0740e−9 |
| 253 | 466.88 | 16.003 | 0.001070221 | +1.5413e−9 | +1.3045e−9 |
| 254 | 472.71 | 16.055 | 0.001093886 | −1.5145e−9 | −1.3516e−9 |

At 253 the two terms differ by 1.44 parts per million of the
superadiabaticity. The second interior face also changes sign, while
the third retains inward heat flow. The three snapshots do not
establish time convergence of the sign. The configured Newton tolerance
acts on scaled variables and residuals. It cannot bound this small
difference directly. A refinement should begin at 252 and compare
the flux at exactly the time of 253 before interpreting this reversal.
The [earlier parcel study](../../../../freefall/heating/README.md)
describes an additional source of uncertainty in the loss law.

At 262 the first-face difference was −2.531e−9. For all 396 replay
comparisons, the convective heating calculated by differencing the
face powers agreed numerically with the exported cv_heat at Float32
precision. A byte comparison flagged 64 signed zeros. The explorer
negates outer minus inner power while the replay subtracts outer from
inner. When the two powers are identical, these can produce opposite
signs of zero. No nonzero value differed.

## Reproduction

Use the [pilot](../README.md) for RUN and its solver at 601792e for
SOLVER. Use analysis tools at 6464efa, Python 3.12 with h5dump and
Julia 1.12.6. Use the pinned H₂ tables and a fresh REPLAY directory.
Set the numerical libraries to a single thread.

```sh
python3 -B test/test_cloud_heat.py
python3 -B scripts/cloud_heat.py "$RUN" 236 262 > heat.csv
python3 -B scripts/force_window.py "$RUN" 236 262 > forces.csv
julia --compiled-modules=existing --startup-file=no -t1 -O0 --project="$SOLVER" \
  scripts/cloud_convection.jl "$TABLES" "$REPLAY" "$RUN" 252 253 254 262
awk -F, 'NR == 1 || $2 <= 3' "$REPLAY/convection.csv" > inner.csv
```

The Julia replay checks the saved level populations and the exported
temperature, radiation temperature, density, mass, H₂ abundance and
loss, mean convective luminosity, superadiabaticity, turbulent velocity
and mixing diffusivity. No evolved state is modified.

The [stage-resolved comparison](refine/README.md) found inward
transport at both stages of every refined step. Treat the apparent
outward flux at step 253 as unresolved in the original calculation.
