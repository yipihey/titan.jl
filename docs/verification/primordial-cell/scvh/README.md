# Does the central pressure reversal survive an independent EOS?

**The answer depends on the thermal constraint.** At all 14 clocks,
recomputing pressure at the saved gas energy gives inward acceleration
at the first interior face. Holding temperature fixed gives outward
acceleration. This is an instantaneous force comparison on Run 66
diagnostic states, with the original density, velocities, geometry,
gravity and other force terms. It does not establish a bounce or a
continuation of collapse under a different equation of state.

![Archived versus SCVH acceleration at the first interior face](acceleration.svg)

At step 292 the central density is 0.088238 g cm⁻³. Positive
acceleration points outward. Gravity contributes −51.49 cm s⁻².

| Constraint and pressure calculation | Central T (K) | Pressure (10¹¹ dyn cm⁻²) | First face (cm s⁻²) |
|---|---:|---:|---:|
| Archived | 51,864 | 3.699 | +0.588 |
| Saved T, bilinear | 51,864 | 3.760 | +1.095 |
| Saved T, cubic | 51,864 | 3.754 | +1.810 |
| Saved gas energy, bilinear | 48,856 | 3.473 | −2.042 |
| Saved gas energy, cubic | 48,797 | 3.459 | −1.856 |

The [force decomposition](decomposition.csv) changes gas pressure alone
by adding the face area times the difference of neighbouring pressure
corrections divided by dual mass. Reconstructing the full pressure term
including turbulence gives the same result within rounding. In the
bilinear case the change of pressure law at fixed T adds +0.507 cm s⁻²,
followed by −3.137 cm s⁻² when temperature adjusts to conserve specific
gas energy. At 292 the first 11 faces give inward accelerations at
fixed energy under both interpolations. The stored accelerations there
are all outward. Face 12 is outward in all three cases.

## When the difference appears

The [central history](history.csv) spans steps 235–292. It contains
the archived H₂ fraction of H nuclei, density, temperature, gas energy,
pressure and parent hash. The diagnostic solves for the equilibrium
temperature and pressure at that same density and gas energy.

* At 260 the central temperature is 7,652 K. The table gives 2.08%
  more pressure with bilinear interpolation and 0.72% more with cubic.
* At 265 the two methods disagree on the sign of the small pressure
  difference. From 266 through 292 both are below the stored pressure.
  The gap reaches 6.10% and 6.48% at 292.
* This comparison changes the thermodynamic description and imposes
  equilibrium. It cannot identify the contribution of individual
  species, measure a kinetic timescale or set the step for switching
  the EOS. The original trajectory exceeds the shielding fit range
  by 262. A physical continuation requires a consistent energy,
  composition and pressure evolution before this point.

[At fixed temperature](cells.csv), the two [molecular ion](../spin/README.md)
mixtures and the [dissolution variants](../dissolution/README.md)
were also compared with the same table at each mixture's own T.
At 292 the lower spectrum gives central pressures 8.40% and 5.71%
below the respective bilinear references. These are distinct thermal
states. Pressure agreement alone cannot select a model. See the
[face comparisons](faces.csv) for the 12 interior faces per clock.

## Independent data and numerical checks

Use the interpolated H and He tables of
[Saumon, Chabrier & Van Horn (1995)](https://adsabs.harvard.edu/pdf/1995ApJS...99..713S#page=1)
with the additive specific volumes and mass-weighted energies of
[the archived v1 reader](../../../../archive/julia/SCVH.jl).
Use the local mass fraction X = n_H,tot m_H / ρ, approximately 0.75,
and assign the remaining mass to He. This idealization has no explicit
D or molecular ion inventories. The test uses the
[v1 table provenance](../../../../archive/docs/POPIII_NOTES.md)
from YREC. Both files are external and SHA-256 checked.

The reference for energy is cold H₂ and neutral He, following
[the v1 conversion](../../../../archive/julia/PopIIIEqEOS.jl) and
Titan's current `FreeEnergyEOS.u_offset(X)`. Add
X (13.59843449 + 4.478007/2) eV / m_H to the stored specific gas
energy before comparison. This offset is about 1.137 × 10¹³ erg g⁻¹.
No radiation energy is added. Use the stored atomic excitation in
the original EOS targets. The equilibrium table supplies its own
thermal energy. Radiation, chemistry and other forces are held
outside the inversion. No table is loaded into evolution.

* [Pressure inversion](../../../../test/scvh_core.py) interpolates log
  density in log T and log P and uses bisection to recover pressure.
  Both methods require interior table stencils. No extrapolation or
  clipping is allowed. The cubic uses four nodes per axis.
* [Energy inversion](../../../../test/scvh_energy.py) independently
  solves for log T and log P using analytic derivatives of the two
  interpolants. Each iterate requires positive compressibility and
  isochoric heat capacity. The residual allowance is 32 spacings at
  log energy to cover rounded interpolations and mixtures. At 235
  the first pressure interval has no lower cubic neighbour. That
  entry contains only the bilinear result.
* [Cross-checks](check.txt) used the actual v1 reader for all 910
  fixed-temperature comparisons and checked [182 fixed-energy
  states](energy.csv) and 58 central samples, including 14 overlaps.
  The independent cubic check uses Neville interpolation. The
  10⁻¹² dex test scale is the pressure bracket width of v1.
* In [withheld-node tests](withheld.csv), drop alternate isotherms,
  pressure points, or both. Recover each of 88 known mixture pressures
  on the grid bracketing the hot samples. With both spacings doubled,
  median absolute errors are 1.00% and 0.356% and maxima are 7.25%
  and 3.14% respectively. These measure interpolation on a coarser
  grid. Neither method supplies an error bound at native resolution.
  Even small pressure differences matter for the pressure gradient.

The [population and energy comparison](components/README.md) separates
the forces and checks both models against independent pure-hydrogen
Monte Carlo data at the same density and gas energy.

## Reproduce

Use the [Run 66 setup](../../z19-ion-secant/characteristics/coupled/restart/README.md#reproduce-the-solve)
with S at `7dafa1ed`, IV at `a101e4bc` and the original schedule.
The script takes a fresh output directory. It reads authenticated
checkpoints, rechecks 5,800 gas samples and verifies the figures and
tables byte for byte. Steps 279–280 have different restart metadata
in the two overlapping legs. The reconstructed thermodynamic values
must be identical.

```bash
bash test/verify_scvh_core.sh "$S" "$IV" "$TABLES" "$Y" "$pin" "$schedule" "$OUT/scvh"
```
