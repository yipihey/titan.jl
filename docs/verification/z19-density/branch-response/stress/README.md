# Can a uniform radiation field reverse the inferred buoyancy?

**Yes, in the current operator.** A uniform stress contributes
no pressure difference. It can still dominate the denominator of
a logarithmic pressure gradient. At a fixed parcel response this
effect can reverse the sign even in the limit of vanishing zone
spacing. No change to the coupled model was made here.

This test separates two questions in the [branch comparison](../README.md).
Which part of the radiation pressure participates in adiabatic
compression? Which force actually accelerates the gas relative to a
nearby parcel? A fixed external pressure and a trapped photon gas
give different answers. Adding a floor to Γ₁ does not enforce the
transparent limit.

## A test with an exact answer

Let h = Δln ρ, y = Δln T and b be the initial ratio of trapped
radiation pressure to gas pressure. For a monatomic ideal gas and
equilibrium photons the exact entropy change in units of the
specific gas constant is

    Δs/R = 3y/2 − h + 4b [exp(3y − h) − 1].

The [limit tests](../../../../../test/test_stress_limits.jl) solve
this equation at zero entropy change by bracketing the temperature
between the pure-gas and pure-radiation adiabats. Differentiating
along this curve gives

    Γ₁ = [1 + (1+4b)²/(3/2+12b)]/(1+b).

Titan's frozen response agrees for b from 0 to 10⁶, with the
correct signs on either side of the adiabat. Halving a log density
interval tests the finite difference of pressure using the mean
endpoint Γ₁. The 16 machine epsilon allowance covers arithmetic
in the two equivalent derivative expressions. The entropy residual
also scales with pressure ratio and interval size. The subdivision
test requires at least a factor of two reduction up to 32 machine
epsilons of subtraction error. For a smooth index the local cubic
error gives a factor of four in the summed error.

Now take pure gas and add **noninteracting** isotropic radiation
of uniform pressure B. For this test radiation has zero opacity
and no material energy or momentum exchange. It cannot change the
thermal adiabat. In the differential limit the bulk modulus
K = ∂P/∂ln ρ along that adiabat is unchanged. Thus dP/K is invariant
under P → P+B. Using dln(P+B) with Γ₁ defined relative to P
violates this invariance. A derivative defined relative to P+B
would instead have Γ₁ = K/(P+B). This argument specifies a limit.
It does not give a closure at intermediate optical depth.

The test prescribes h < 0 and y = 2h/3 − |h|/4, an outward entropy
decrease. The buoyancy numerator N = h − Δln P / Γ₁ is +0.15 |h|.
Inserting a constant B only in the ambient pressures changes the
limit of N/h from −0.15 to 1 − 1.15/(1+B/P₀). Even B = P₀ reverses
the sign. The test uses |h| from 1/8 through 1/512 and B/P₀ of 1 and
1,000. Its bound follows from the maximum second derivative of
log(B/P₀ + exp(x)), which is 1/4. Passing these tests **reproduces**
the discrepancy in the existing formula.

## How large is the effect on saved states?

Keep the original fixed grid, halo, velocities, opacity, group
energies, composition and reaction derivatives. Apply the same
geometric normalization as in the [solver evaluation](../../../../../scripts/cloud_buoyancy.jl).
B = a (54.5 K)⁴ / 3 = 2.2249271e−8 dyn cm⁻² uses the scale of
the outer radiation bath. In the experiment this **additional**
stress has no flux or energy coupling. The real field can interact
with gas. We never subtract a bath from a saved state.

* In the frozen test compare gas pressure to gas pressure plus B
  using the same material Γ₁ at fixed abundances. The absolute
  pressure offset is the only difference.
* In the native test begin with gas pressure plus evolved radial
  radiation stress and add B to that sum. Keep the solver's actual
  parcel response. Recompute the gradient, scale height, loss
  parameter and heat flux at the recorded speed. The unshifted
  flux must equal the original residual workspace exactly.

| History | Interior samples | Frozen sign changes | Native sign changes | Native flux reversals |
|---|---:|---:|---:|---:|
| [Red](red/summary.csv) | 2,985 | 805 | 19 | 13 |
| [Run 58](fine/summary.csv) | 12,276 | 1,777 | 1 | 1 |
| [Short replay](short/summary.csv) | 16,038 | 5,270 | 1 | 1 |
| [Run 57](dense/summary.csv) | 4,653 | 6 | 0 | 0 |

Classification is positive versus nonpositive N, including faces
at rest. The flux column counts strict reversals at any magnitude,
including tiny signed velocity residuals. The native experiment
already starts with a dominant background stress in much of the
cloud. A small change on adding a second bath does not establish
that the first one belongs in the pressure normalization.

## Pressure and momentum in the cold shell

At [Run 58 face 138](fine/selected.csv) these selected endpoints
bracket the last three pressure reversals. Units are K and ratios to
the magnitude of gravity. The last three columns give N. The
native column has a different chemical and radiation response
from both frozen columns.

| Step | Inner T | Outer T | Pressure / g | Frozen gas | Frozen gas + B | Native |
|---|---:|---:|---:|---:|---:|---:|
| 63 | 159.4 | 149.9 | +18.95 | +0.0486 | +0.0292 | +0.0292 |
| 64 | 146.8 | 146.6 | −23.44 | +0.0182 | +0.0436 | +0.0436 |
| 65 | 134.3 | 140.8 | −54.17 | −0.00557 | +0.0572 | +0.0571 |
| 69 | 101.2 | 87.87 | +20.36 | +0.118 | +0.0835 | +0.0835 |
| 73 | 91.67 | 79.92 | +14.54 | +0.119 | +0.0919 | +0.0919 |
| 74 | 89.22 | 90.04 | −34.53 | +0.0320 | +0.0936 | +0.0936 |
| 75 | 85.58 | 105.96 | −110.6 | −0.0901 | +0.0951 | +0.0950 |
| 93 | 5.14 | 217.1 | −833.5 | −2.209 | +0.0916 | +0.0911 |

The pressure acceleration is inward from 74 through 106.
The gas-only sign changes at 75 and stays negative through 106.
The temperature difference already reverses at 74. This is evidence
of sensitivity during the runaway. It cannot identify the original
trigger or establish stability after a coupled change.

### Does radiation supply a compensating force?

For each interior face use the same dual mass M and area A as in
the gas momentum equation. The pressure acceleration aₚ is
−A Δ(P_gas + P_turb)/M. The radiation acceleration aᵣ is the sum
of χ_g F_g / c over groups with the solver's face momentum opacity
in cm² g⁻¹. Outward is positive. For comparison form a scalar
stress gradient aₛ = −A ΔP_rr/M using the evolved radial photon
stress. This last quantity omits time dependence and spherical
anisotropy. Only aᵣ is the gas momentum source. The two values
must never be added together.

| Step and face | aₚ / g | aᵣ / g | aₛ / g | Linear deficit D |
|---|---:|---:|---:|---:|
| [Red 37, 119](red/selected.csv) | +36.13 | +5.73e−14 | +9.68e−8 | −0.00716 |
| Red 40, 119 | −23.78 | −1.55e−14 | −1.85e−8 | +0.00485 |
| [Run 58 at 93, 138](fine/selected.csv) | −833.5 | +4.85e−11 | +0.0125 | +0.528 |
| [Short 115, 113](short/selected.csv) | +1.73e6 | −3.21e−9 | −0.243 | −2.11 |
| Short 115, 114 | −1.82e5 | −9.98e−9 | +0.150 | +0.132 |
| [Run 57 at 240, 16](dense/selected.csv) | +0.963 | +3.55817e−8 | +3.55817e−8 | +0.00590 |

At the dense control face, the relative difference between aₛ and
aᵣ is 2.57e−9. This agrees with a local diffusion limit at that
sample. The two are very different in the dilute cloud. The
direct photon force is small compared with gravity throughout
these samples. That alone cannot determine the radiation energy
or pressure response of a displaced parcel. The [formal IR
calculation](../../ir-response/README.md) provides a separate
constraint. A large ratio to gravity may reflect weak gravity.

### What to look for in the explorer

Open **Pressure and radiation / |gravity|** in Structure, or
**Linear parcel acceleration scales** in Convection. Select the
outer face of a shell and track it in time. For example, append
`?run=run55&view=convection&step=40&zone=119&field=parcel_pressure_scale`
or `?run=run58&view=forces&step=93&zone=138&field=radiation_support`
to the explorer root.

Let D = −Δρ/ρ be the solver's net linear density deficit, including
eddy losses. For a common pressure force per unit volume and equal
other forces per unit mass, expanding 1/(1−D) gives the first-order
relative acceleration D aₚ. Here aₚ includes turbulent pressure.
The second curve uses D g, with g the magnitude of gravity, as
a hydrostatic reference. In the tested TDC equations the local
velocity source before drag and transport is g D / 4 because
a² = ℓ² g δ/(8 Hₚ) and D = δ ℓ (sup − loss)/(2 Hₚ).
The curves compare physical acceleration scales. Neither is an
additional force on the gas.

On the [red startup](../../ir-response/red/README.md), pressure
reverses after the peak at step 39. At step 40 the two estimates
are −4.60e−10 and +1.94e−11 cm s⁻², even with D only 0.00485.
These are instantaneous endpoint values. The earlier stage
integration shows the convective heat in either adjacent shell
remains small during this reversal. In Run 58 at step 93 the
estimates are −5.80e−7 and +6.96e−10 cm s⁻². D is already 0.528,
so the linear magnitude is unreliable. In the short trial at
step 115 the magnitude of D exceeds two at face 113. These points
remain visible as warnings about the model's regime.

## Checks and reproducibility

Use the same [solver checkouts and data paths](../README.md#reproduce)
as the branch comparison, with a new output directory. The
[shared windows](../histories.jl) cover 205 time samples in four
separate histories. The short trial is independent after step 34.
The script checks each input hash before analysis. No solver state
is written. The archived tables are compared byte for byte.

```bash
ref=docs/verification/z19-density/branch-response
bash "$ref/reproduce.sh" stress
```

The sequential reproduction on this machine took 190.62 s wall
time, 186.69 s user CPU time and a peak resident set of 2,611,331,072
bytes including Julia compilation. Its 24 MiB output includes all
raw zones and faces. Both those raw files and the eight compact
tables matched the first evaluation byte for byte. This is a cost
of analysis, with no physical time advanced.

The [independent check](../../../../../test/check_cloud_stress.py)
reconstructs each pressure acceleration, scale height and buoyancy
numerator. Arithmetic agreement allows eight units in the last
place at unity for the relative area and mass factors and sixteen
units at the sum of the absolute buoyancy terms for the inverse
geometry and logarithms. Computing the pressure difference before
adding the uniform term, using accurate summation and `log1p`,
changes no sign classification. This tests arithmetic on the stored
states, without accounting for spatial or temporal discretization.

For nonzero turbulent speed the checker recovers D from the recorded
heat flux using the mean density, temperature, c_P, δ and speed.
At zero speed the loss term vanishes. The 19,914 managed face
samples reproduce the original Float32 momentum components,
convective flux, density deficit, drive and local buoyancy. The
short trial lacks managed frames. Its face values are recomputed
directly from its pinned checkpoints.

`selected.csv` lists pressure and stress in dyn cm⁻², speeds in
cm s⁻¹, temperatures in K, fluxes in erg cm⁻² s⁻¹, gravity
magnitudes and acceleration scales in cm s⁻². Suffix `_g` denotes
a signed acceleration divided by g. `native`, `shift`, `frozen`
and `frozen_bath` are dimensionless N. `sensitive` flags an
arithmetic sign disagreement. In `summary.csv`, `peak_force` is
the signed aᵣ/g with greatest magnitude and `delta_flux` is the
largest absolute change in flux with its sign retained.

With Chrome, Playwright and `BASE` set to the explorer root URL
including the trailing slash, verify both direct links and the
mobile CSV against the selected columns. The test uses the product
or quotient roundoff bound for the two Float32 inputs.

```bash
node test/explorer_pressure_scales.cjs "${BASE}?run=run55" "$ref/stress/red/selected.csv" 40 119
node test/explorer_pressure_scales.cjs "${BASE}?run=run58" "$ref/stress/fine/selected.csv" 93 138
node test/explorer_pressure_scales.cjs "${BASE}?run=run57" "$ref/stress/dense/selected.csv" 240 16
node test/explorer_hover.cjs "${BASE}?run=run58"
```
