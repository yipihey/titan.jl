# Gravity, pressure and buoyancy at the first five faces

The [pilot](../../../../README.md) uses different measures of
distance in the pressure force and the buoyancy calculation.
Changing the latter reverses the direction of 35 of the 68
first-face heat fluxes in a fixed-state calculation. It leaves
the strong inward heat flux on the final snapshot. A separate
[precision test](jump/README.md) isolates a loss of precision in
the gravitational energy equation.

## Two widths in the current equations

Consider an interior face at radius r with area A. Let a and b be
the inner and outer radii of the neighbouring pair, M the mean of
the two shell masses and ρ the mean of their densities. The widths
in [the measurements](widths.csv) are

    dr_cm = (b − a)/2
    dm_cm = M/(Aρ).

Both have units cm. The first is the distance between radial
midpoints. The second makes the pressure drop for hydrostatic
balance with the nodal gravity force equal to ρ g dm_cm. It follows
directly from the momentum row A(P_in − P_out) − Mg. The drop here
uses the gas and turbulent pressures. Radiation, viscosity,
advection and acceleration also enter the full momentum equation.
The pilot gas is moving. No equilibrium is assumed for these data.

At steps 310–377 the ratio dm_cm/dr_cm is 0.547–0.550 on the first
face and 1.106–1.136 on the second. The gravity term alone requires
a pressure drop of only 8.86–36.53 units of Float64 spacing at
the first face. The spacing is the larger of the two local pressure
spacings. This is a measure of precision available for a small
difference. The measured drop can greatly exceed this scale.

## Isolating the width in the heat flux

With the saved coefficients, write D = Δlnρ − ΔlnP/Γ₁ with outward
differences, δ for the expansion coefficient, w for turbulent
speed, κ for opacity, ℓ for mixing length and σ for the Stefan–
Boltzmann constant. Here the parcel pressure includes equilibrium
radiation, as in the pilot. Substituting the velocity scale and
radiative losses into the convective flux cancels the pressure
scale height except through ℓ and the saved parcel response.

    drive = ρ cₚ T w ℓ D / (2 δ width)
    loss  = 32 σ ρ T⁴ κ w² / [g δ (1 + (κρℓ)²/3)]
    flux  = drive − loss

This form exposes why changing only the width rescales the driving
term. It also exposes the explicit inverse gravity in the loss term.
In a regular solution w can also approach zero near the centre.
These expressions do not establish divergent flux at the origin.

| Step | Pilot flux | With mass width |
|---:|---:|---:|
| 310 | −0.00003989 | +11.400 |
| 324 | −0.01430 | +47.178 |
| 345 | −1,036.90 | −181.63 |
| 350 | −8,217.28 | −6,266.80 |
| 377 | −599,515 | −577,275 |

Fluxes are in erg cm⁻² s⁻¹, positive outward. The pilot uses dr_cm.
With dm_cm the flux is first negative at step 345. All 272 samples
on faces 2–5 still carry heat inward. The largest reconstruction
error for the pilot is 6.48e−16 relative to |drive| + |loss|.

At v1 revision 6e912d8, julia/TitanResidFast.jl uses the mass width
in _tdc! with the default nodal gravity. It also uses
ℓ = α / sqrt(1/H² + 1/r²) for H = P/(ρg). Replacing the pilot
length α/(1/H + 1/r) as well changes ℓ by at most 9.11e−15
in relative terms and changes no additional signs. See columns
flux_mass_width and flux_v1_geometry. The test keeps the v2
parcel frequency, pressure, opacity and thermodynamics. Neither
column represents a new trajectory or a full reproduction of v1.

## An independent hydrostatic benchmark

For a uniform sphere without a halo, choose units with ρ = 1 and
4πGρ/3 = 1. Then g = r and P = P₀ − r²/2. For a shell from a to b,
the volume average of r² is 3(b⁵ − a⁵)/[5(b³ − a³)]. Subtract the
two volume-averaged pressures and divide by the gravity force per
area. Unity gives exact balance for this projection. Titan evaluates
the equation of state on shell variables. This controlled test of
the stencil leaves open the separate error from averaging a nonlinear
equation of state.

| Geometry | Midpoint width | Nodal mass width | Binding-energy weight |
|---|---:|---:|---:|
| Uniform radial grid, first face | 1.02857 | 0.77143 | 1 |
| Uniform radial grid, eighth face | 1.0000055 | 0.99482 | 1 |
| Pilot logarithmic spacing, first face | 0.57031 | 1.04870 | 1 |
| Bisected logarithmic spacing, first face | 0.47910 | 1.12527 | 1 |
| Pilot spacing, next shared face | 1.04005 | 0.96170 | 1 |
| Bisected spacing, same shared face | 1.00999 | 0.99012 | 1 |

The logarithmic rows use the pilot's measured ratio of successive
positive radii. The [199-shell comparison](../../../../nested/README.md)
keeps the first radius fixed. As the outer neighbour becomes thin,
the first mass width approaches r/6 and the required width approaches
r/5. The ratio therefore approaches 1.2. Merely adding log intervals
outside a fixed first shell does not converge there.

The [checks](checks.txt) also extend each log grid inward, taking
the smallest number of extra intervals that reduces the first radius
by at least a factor 2 per level relative to the original. At 205,
420 and 861 shells the corresponding first radii in solar units
are 0.0143961, 0.00734412 and 0.00374658. The absolute first-face
acceleration errors in units of gravity at the original first radius
are 0.0601, 0.0399 and 0.0227. Even the first extension exceeds
the original 0.0487. These are analytic mesh tests only.

## Recovered gravity weights

The GFV and GVAR columns are ratios of force to the v2 nodal force.
The v1 experimental GFV weight integrates a constant r²g across
each half shell. The experimental GVAR weight differentiates

    W = −4πG Σ ∫ ρ M(r) r dr

at fixed shell masses with piecewise constant density. V1 keeps
the nodal weight for the external halo under GVAR. The test uses
the closed expressions gvar_in and gvar_out from 6e912d8 and
independently differences the two shell energies with 80 decimal
digits. The maximum difference over 340 samples was 6.67e−16
of the nodal force. In a uniform self-gravitating sphere GVAR
balances the projected pressure drop on all tested grids.

At the pilot's first interior face GFV increases the force by
53–70% and GVAR by 6.7–11.6%. These are sensitivity estimates.
The v1 energy study in docs/POPIII_ENERGY.md §19 reports
significant changes to the collapse, especially at low resolution.
Changing just the force would leave an inconsistent binding energy,
work term and ledger. The pilot used neither weight. The separate solver trial below pairs
GVAR with consistent mass derivatives.

## Reproduction

Use Python 3.11+ with h5dump, the z = 19 pilot RUN, this directory
HERE and a fresh OUT. The script checks the checkpoint and input
digests, then verifies the six shell masses against the same grid
at every step. The assembled pressure accelerations on the first
face agree with the earlier momentum audit. The 64-epsilon bounds
cover roundoff in products, powers and differences on this grid.
They set no tolerance on physical errors.

```sh
set -e
mkdir "$OUT"
python3 -B scripts/cloud_width.py "$RUN" "$HERE/.." > "$OUT/widths.csv"
python3 -B test/check_cloud_width.py "$OUT/widths.csv" "$HERE/../comparison.csv" > "$OUT/checks.txt"
cmp "$OUT/widths.csv" "$HERE/widths.csv"
cmp "$OUT/checks.txt" "$HERE/checks.txt"
```

## Trial in the implicit solver

[Shell gravity and mass transport](shell/README.md) pairs the v1
gas force with both derivatives of the discrete binding energy.
It includes static and moving spheres and a replay of these same
340 face samples. The pilot itself used nodal gravity throughout.
