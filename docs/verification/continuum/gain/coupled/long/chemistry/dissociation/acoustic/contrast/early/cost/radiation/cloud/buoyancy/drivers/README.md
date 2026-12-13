# Why shell 84 overheats in Run 36

Across face 83, a density inversion drives buoyancy. The parcel response
includes equilibrium radiation at the gas temperature. A small density
perturbation then carries a very large enthalpy difference. The transparent
eddy radiative loss in the model subtracts at most 1.63e−10 of the driving
flux over [69 snapshots](transfer.csv). At the same time the ambient
gradient includes the nearly uniform radiation stress. This leaves an
outward driving term even after the receiving gas becomes much hotter.
These three effects can be separated on the saved states.

The [control without stellar convection](../initial/pressure/) avoids the
large temperature split. No single alternative below has been validated
as a replacement for the time-dependent equations.

## Reconstructing the flux

The [local radiation response](wave/) tests the equilibrium thermal
derivative using the actual group source slopes and two transport
calculations at the same 69 checkpoints.

Use the solver's face values. Let A = Δlnρ − ΔlnP/Γ₁ (outer minus inner),
d the distance between shell centres, δ the expansion coefficient,
ℓ the mixing length, w the turbulent speed, κ the eddy opacity,
τ = κρℓ, g the magnitude of gravity and aᵣ the radiation constant.
Substitution of the buoyancy and loss coefficients into Titan's heat flux
with unit source coefficients gives

    F_drive = ρ T (c_P/δ) w ℓ A / (2 d)
    F_loss  = 8 aᵣ c T⁴ κ ρ w² / [g δ (1 + τ²/3)]
    F_conv  = F_drive − F_loss

The loss expression follows the functional form of the transparent to
opaque interpolation in [Henyey, Vardya and Bodenheimer 1965, equations
34–40](https://articles.adsabs.harvard.edu/pdf/1965ApJ...142..841H#page=6).
Titan adopts the v1 value y = 1/3. The largest τ here is 7.30e−7.
The yτ² term is negligible. The loss is proportional to κ in this limit.
The flux reconstruction agrees with the implementation in all 690 cases
to within 1e−15 of the sum of magnitudes. Units are erg cm⁻² s⁻¹.

| Step | T inner / outer (K) | A | c_P/δ (erg g⁻¹ K⁻¹) | F_conv |
|---|---|---:|---:|---:|
| 1 | 178.5 / 179.1 | 0.4014 | 2.33e13 | 3.35e−8 |
| 20 | 150.1 / 188.2 | 0.4012 | 1.88e13 | 1.62e−4 |
| 50 | 25.2 / 629.8 | 0.3931 | 7.87e14 | 0.0431 |
| 69 | 23.1 / 4187 | 0.3489 | 2.31e17 | 73.29 |

At step one the equilibrium-radiation parcel with frozen composition
gives 3.34851e−8. Freezing chemistry alone changes the flux by 0.016%.
Keeping composition frozen and omitting equilibrium radiation in the
parcel gives 2.41e−13. Holding the full parcel response and replacing
only the background pressure by gas pressure yields 5.97e−9. By step
20 this last substitution reverses the sign. A radiation field spatially
constant in pressure still dilutes the logarithmic gas pressure gradient
when added to both pressures. The gradient choice also changes ℓ.

These are controlled sensitivities at fixed gas state, opacity, radiation
field and w. The modes full and lte_frozen include equilibrium radiation
in the parcel. Gas, gas_dyn and gas_frozen omit that contribution with
the original turnover frequency, a dynamical comparison frequency, and
fixed abundances respectively. All modes retain the actual ambient radiation
in the rate data. Background evolved uses gas plus the transported radial
stress. Material uses only gas pressure.

## Chemical response near rest

The [finite-time replay](finite/) compares periodic forcing with a
temperature offset and a ramp over the measured history.

The [H⁻ inverse rate check](detachment/) identifies a separate cold
chemistry failure after the donor shell has cooled below 32 K.

At step one in shell 84, the background x_H₂ is 0.001059 and the local
chemical rate is +4.51e−17 s⁻¹. The instantaneous abundance timescale
x/|dx/dt| is 0.744 Myr. The solver's 1/ω is 4.75e13 yr. With such a
separation, a stationary, harmonic response evaluated at the turnover
frequency requires justification. Neither time predicts the lifetime
of this state.

The [isobaric solve](chemistry.csv) with explicit radiation removed gives
a negative in-phase c_P of −8.94e9 erg g⁻¹ K⁻¹. The H₂ abundance contribution
alone is −9.08e9, from the energy derivative times the in-phase abundance
response per kelvin. The abundance derivative per unit ln T is +1.010.
This is a local derivative, not a realizable abundance increment. It refers
to the forced response of the evolving network. The frozen-composition gas
heat capacity is positive. The negative in-phase response does not imply
a negative equilibrium gas heat capacity.

The original material-only c_P is negative at 29 of 69 samples for
shell 83 and 61 of 69 for shell 84. The same response at √(g/r) stays
positive in all 138 samples. This is an independent scale from the local
gravitational acceleration. No frequency floor or change to the chemical
rates has been introduced. The 256-bit solves use the original Jacobian.
They check the elimination and the H₂ contribution, not the rate data.

## Does the exchange amplify perturbations?

Perturb each gas temperature separately, recomputing the endpoint EOS,
chemistry derivatives, opacity and convection on each scratch copy.
With donor gas energy E₁ and receiver energy E₂ and outward power L,
a transfer dQ gives dE₁ = −dQ and dE₂ = dQ. The [rate](feedback.csv)
∂L/∂E₂ − ∂L/∂E₁ measures the associated feedback in s⁻¹. Each column
uses the actual difference of internal energies times the fixed shell
mass. Volume, velocities, abundances, radiation and the H₂ field stay
fixed. Only the evolved background is used here.

The full response is positive at steps 21–29 and 31–52, peaking at
2.2924e−10 s⁻¹ (138 yr) at step 50. At step 69 the instantaneous flux
remains large and positive while the derivative is negative. A positive
flux and a growing perturbation are different observables. The partial
derivative is not an eigenvalue of the coupled flow. Halving the fractional
temperature probe from 2⁻¹² to 2⁻¹³ preserves all 345 signs. The [difference
in derivatives](check.csv), normalized by the larger sum of column
magnitudes, stays below 7.64e−6 for the full response and 4.25e−4 overall.

## Reproduce

Use the Run 36 solver at 5f07fbd and the original manifest. From the
analysis checkout with HERE set to this directory, choose a new OUT.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_THREADS=1
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" test/check_cloud_shell.jl
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
    scripts/cloud_drivers.jl "$RUN36" "$HERE/../history/prefix.sha256" "$OUT" 69 83
python3 -B test/check_cloud_drivers.py "$HERE/.." "$OUT" > "$OUT/check.csv"
for f in transfer feedback chemistry check; do cmp "$OUT/$f.csv" "$HERE/$f.csv"; done
```
