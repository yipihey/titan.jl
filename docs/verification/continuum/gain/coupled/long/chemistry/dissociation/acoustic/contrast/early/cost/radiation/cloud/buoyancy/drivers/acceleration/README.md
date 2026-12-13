# Buoyancy in an accelerating cloud

The largest initial density inversion gives **opposite signs** in
Titan's source and a local adiabatic gas displacement test. The
pressure acceleration at that face is inward. Using a signed force
also exposes weak candidate instabilities at two smaller radii. A
single switch based on the sign of the pressure gradient misses these.

## Which force can separate two parcels?

Take positive radius outward. At the same location a parcel and its
surroundings feel the same gravitational acceleration −g. Suppose they
experience the same gas pressure gradient. Subtract their equations
of motion, holding other forces per unit mass equal. With gas pressure
acceleration aₚ = −(∂P/∂r)/ρ and C = ln(ρ/ρ_parcel), this gives

    a_parcel − a_ambient = aₚ (exp(C) − 1)
    A = Δlnρ − ΔlnP / Γ₁
    C ≈ A ξ / d
    B = aₚ A / d

Here ξ is a small outward displacement, d is the distance between
shell centres and Δ means outer minus inner. The parcel is adiabatic
and in pressure balance. B is the coefficient of ξ in the relative
acceleration, positive for local growth. It is zero in pure free fall
without a pressure gradient, and recovers g A/d in hydrostatic balance.
The finite relative_acc column uses ξ = d and a constant Γ₁ as a sign
check only. Large contrasts invalidate the linear estimate.

The distinction between gravitational and effective acceleration also
arises in [Couch, Warren & O'Connor, equations 15–16](https://arxiv.org/pdf/1902.01340#page=6).
Here we use the instantaneous pressure term in Titan's momentum equation.
This avoids inferring a material derivative from a velocity profile
alone in an unsteady collapse. This local argument neglects shear,
strain, radiative acceleration differences, exchange of heat and
material, self-gravity of the perturbation and nonlocal dynamics.
It does not determine the stability of the 3D cloud.

## Two grids and two chemistry histories

The [initial audit](initial.csv) covers all 99 free faces per grid
using Γ₁ = 5/3 as a monatomic gas control. The six faces with inward
pressure are shown below. The last column is B times d in cm s⁻².

| Grid | Face | Radius (pc) | aₚ/g | A | aₚ A |
|---|---:|---:|---:|---:|---:|
| Log | 78 | 0.103 | −0.092 | −0.00160 | +5.90e−13 |
| Log | 79 | 0.132 | −0.143 | −0.00346 | +2.16e−12 |
| Log | 83 | 0.352 | −3.804 | +0.15860 | −2.45e−9 |
| Smooth | 77 | 0.102 | −0.079 | −0.00127 | +3.97e−13 |
| Smooth | 78 | 0.129 | −0.149 | −0.00332 | +2.14e−12 |
| Smooth | 82 | 0.329 | −2.814 | +0.09819 | −1.12e−9 |

In the [history](history.csv) at log face 83, use aₚ = 4πr²
(P_inner − P_outer) / mean(shell masses). The largest fractional
difference from adding turbulent pressure is 1.24e−8. Use the mean
of the two ρ c_s²/P values for the material test. This gives 5/3 to
rounding here. The independent frozen composition EOS derivative
from [the flux audit](../transfer.csv) gives 1.66650 at the first
sample and the same sign of B at all 69 Run 36 samples. It was only
exported for Run 36. The last column is blank for Run 41.

| Step | Time (yr) | T₈₃ / T₈₄ (K) | B gas (s⁻²) | B using g and Titan's A (s⁻²) |
|---:|---:|---:|---:|---:|
| 1 | 0.063 | 178.49 / 179.13 | −9.14e−27 | +6.08e−27 |
| 20 | 402.3 | 150.13 / 188.17 | −2.13e−27 | +6.08e−27 |
| 21 | 534.0 | 131.10 / 194.26 | +7.73e−27 | +6.07e−27 |

Both runs give the values shown to the displayed precision. The change
of sign comes from A as the temperature split grows. The pressure
force stays inward. At step one the sound crossing time d/c_s is
60,142 yr, and 1/√|B| is 332,000 yr. Thus even the pressure balance
assumption needs a scale and time check. The two histories are samples
from the existing evolution with its [excessive heat flux](../).
The later sign change is conditional on that evolution.

The full contrast uses gas pressure plus evolved radial radiation
stress and the original parcel derivatives. For every step the code
checks the original driving acceleration g ℓ A_full/(8d) against
a² sup/ℓ from the solver. It excludes losses and damping. The four
columns gravity_full through pressure_material separate the force and
contrast choices in s⁻². The original formula for a contains √g and
the loss term divides by a. Direct substitution of signed aₚ there
would be singular or nonreal. Any revision should derive the driving,
loss and heat terms together and test a continuously vanishing force,
both signs of A, small displacements, and the stellar hydrostatic limit.

## Reproduction

Run from the analysis checkout with Python 3.10 or later into a fresh
directory. No checkpoint is edited.

    python3 scripts/cloud_acceleration.py docs/verification/continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy out-acceleration

The script reads the two original initial reconstructions and the
Run 36 and [Run 41](../detachment/evolution/) endpoint exports.
Times, forces per unit mass and lengths use cgs. Step numbers start
at one in history. The two grids differ in spacing at fixed shell
count and do not measure convergence with resolution.
