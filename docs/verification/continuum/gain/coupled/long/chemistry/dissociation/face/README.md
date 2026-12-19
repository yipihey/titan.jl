# Why the first convective flux points inward

At step 324 the first and second gas temperatures were 3,614.91
and 2,504.88 K. The gas pressures agreed to 2.6e−8 in relative
terms. The [first interior face](face.csv) carried heat inward,
into the hotter zone, despite positive superadiabaticity. The
radiative loss term in the convective flux slightly exceeded the
driving term. This occurred at all ten sampled endpoints.

| Step | Velocity (cm/s) | Net outward flux (erg cm⁻² s⁻¹) | Central heating (erg g⁻¹ s⁻¹) | Δw to zero flux (cm/s) |
|---|---:|---:|---:|---:|
| 310 | 22.4062 | −3.9893e−5 | 28.92 | −0.0000650 |
| 320 | 22.6757 | −1.3767e−3 | 1,064 | −0.0008221 |
| 324 | 22.4541 | −1.4298e−2 | 11,824 | −0.0056125 |

## Reconstructing the flux

Both julia/TDC.jl at 6e912d8 and src/convection/TDC.jl at
601792e use the same local flux law. The following reconstruction
uses the v2 normalization. With face averages for density ρ,
temperature T, expansion coefficient δ and heat capacity cₚ,
let α be the mixing length parameter. The effective pressure
scale height H satisfies 1/H = 1/r + ρg/P. The parcel pressure P
uses the mean of gas pressure plus equilibrium radiation pressure
in the two shells. Gravity g uses the checkpoint gas mass plus
the constant-density halo core enclosed by the face.

    a² = α² g δ H / 8
    b = 8 σ T³ τ / [ρ cₚ a² (1 + τ²/3)]
    F = (ρ cₚ T α/2) w (sup − b w)

Here σ is the Stefan–Boltzmann constant and τ is the reported
optical depth across a mixing length. This is the radiative loss
law in the convection block. H₂ line transfer enters the gas
budget separately. The [endpoint replay](convection.csv) supplies
sup and the thermodynamic inputs. This calculation tests the
implementation and units, with no independent estimate of sup.

At 324 the two fluxes were +57.18752 and −57.20182 erg cm⁻² s⁻¹.
The largest difference between the reconstructed and saved sum
over the ten samples was 4.11e−16 of the sum of magnitudes.
The residual flux is much larger than this arithmetic discrepancy.
At fixed coefficients, the positive velocity giving zero flux is
sup/b. The tabulated Δw subtracts the measured velocity from
that root. It is a sensitivity scale, never applied to the state.

## Why the velocity is not at the local steady root

The local tendency is [a²(sup − b w) − w²] / (α H). At step
324 the first term contributes −1.05e−16 cm s⁻² and drag
contributes −1.61e−7 cm s⁻². The [velocity operator](parcels.csv)
also gives +2.32e−7 from turbulent diffusion and −1.70e−7 from
advection. Their combined tendency including drag is −9.92e−8
cm s⁻². Advection had been only −1.67e−8 at step 320. The local
steady velocity at 324, 0.0363 cm/s, omits both transport terms.
The small difference controlling the heat flux has very little
direct influence on the velocity equation at this face.

## Physical limitation

The central equilibrium radiation energy at 324 is 2.68e6 times
the evolved radiation energy. The first face has τ = 5.69e−12.
In the existing parcel response the central heat capacity is
1.12e15 erg g⁻¹ K⁻¹. At fixed turnover frequency, removing just
the explicit equilibrium radiation terms gives 1.68e8. Holding
velocity and the loss law fixed then gives an even larger inward
flux of −1.34e5 erg cm⁻² s⁻¹. See the [earlier frozen response
study](../../../../../../freefall/heating/README.md#frozen-parcel-response-and-velocity-balance)
for limitations of this substitution.

These diagnostics neither validate the use of equilibrium radiation
in this regime nor establish a physical instability. The velocity
and flux balances need a coupled test over the same elapsed interval
with the transport coefficients and spatial resolution varied
separately. The [step 310 test](../refine/README.md) only varies
the timestep. No flux sign, velocity or temperature has been imposed.

## Reproduction

Use the [pilot](../../../README.md) with solver 601792e, analysis
45d71cf, its H₂ tables and a fresh REPLAY. Use one thread including
BLAS. Each of the ten replays checked the saved populations and
ten exported profiles. All 990 interior face fluxes and driving
terms matched the residual evaluation. Retain shells 1, 2 and 40
for the central check and the explorer comparison at the density peak.

```sh
julia --compiled-modules=existing --startup-file=no -O0 -t1 --project="$SOLVER" \
  scripts/cloud_parcels.jl "$TABLES" "$REPLAY" "$RUN" 324 320 310 316 317 318 319 321 322 323
python3 -B scripts/cloud_face.py "$RUN" "$REPLAY" > face.csv
for name in convection parcels; do
  awk -F, 'NR==1 || $2==1 || $2==2 || $2==40' "$REPLAY/$name.csv" > "$name.csv"
done
python3 -B test/test_cloud_face.py
```

The first two velocity terms in face.csv use the reconstructed
coefficients. The advection and diffusion terms use the solver
operator at the saved state. The gaps in local acceleration, heat per
gram and dimensionless loss retain their signs. The flux residual is
normalized by the sum of the two absolute contributions. All samples
are instantaneous and use cgs units.
