# Why the central infrared group drains during expansion

Between first-law steps 284 and 340 the radiation energy density in
the lowest group falls from 2.58e−7 to 2.94e−11 erg cm⁻³ in shell 1.
At 340 the adjacent shell still has 5.71e−6 erg cm⁻³ in that group.
The gas moves outwards at 12,110 cm/s. The old pressure work continues
to draw energy from the centre at a rate set mainly by shell 2.

| Step | Stored loss averaged over the step | Old endpoint loss | Old pressure work | Trial endpoint loss |
|---|---:|---:|---:|---:|
| 284 | 7.845e−6 | 1.028e−5 | 8.834e−6 | 2.113e−6 |
| 299 | 9.788e−4 | 1.088e−3 | 1.115e−3 | 5.433e−6 |
| 300 | 1.206e−3 | 1.331e−3 | 1.379e−3 | −1.134e−5 |
| 302 | 1.754e−3 | 1.910e−3 | 2.020e−3 | −6.649e−5 |
| 323 | 6.713e−3 | 6.737e−3 | 7.765e−3 | −1.024e−3 |
| 340 | 6.938e−3 | 6.938e−3 | 8.016e−3 | −1.078e−3 |

All columns after step are in erg cm⁻² s⁻¹ per unit area of the first
interior face. Positive values remove radiation energy from the shell.
The first column of losses uses (E_previous − E) r / (3 Δt). It
includes the entire advance. The [old](base.csv) and [trial](trial.csv)
endpoint values come from the assembled radiation energy residual
with no time increment. Every input state comes from 341bbab. No
trial step is taken here. The trial reverses the sign on 41 of the
57 saved states. Agreement of the old endpoint with the measured
loss improves as the timestep shrinks. At 340 the relative difference
is 0.0101%.

## What changes in 2596df8

At an interior face let L and R be the left and right radiation
pressures transported geometrically to that face using Titan's
sphericality factor q. They are f_left E_left / q and q f_right E_right.
The pressure P₀ used by 341bbab is

    P₀ = (m_right L + m_left R) / (m_left + m_right).

In the diffusion limit this pressure pairs with the discrete radiation
momentum equation. The force work cancels the pressure contribution
from the neighbouring shell. At low optical depth the code replaces
that equation by a flux constraint from the angular sweep. The same
cancellation no longer follows. At step 340 the pair optical depth is
1.90e−12 and the force work is −1.40e−22 erg cm⁻² s⁻¹. The comoving
flux is −1.078e−3 erg cm⁻² s⁻¹. Neither balances the pressure work.

Use the existing flux constraint weight b and the first-order upwind
pressure Pᵤ, equal to L for nonnegative gas velocity u and R otherwise.
The trial computes a single power for the two adjacent energy rows,

    A u [(1 − b) P₀ + b Pᵤ].

The two shells receive opposite contributions. Work uses the absolute
gas velocity. Advection still uses the velocity relative to the grid.
The choice at zero speed gives zero power and the outward one-sided
derivative. No new optical-depth threshold, energy floor or timestep
rule enters. The transition is a spatial discretization choice. Its
accuracy on smooth flows, spatial convergence and behaviour in the
coupled calculation still need to be measured.

## Independent checks

Use the existing grey isothermal sphere with eight equal radial
widths. Hold the comoving flux at zero, set only the first interior
velocity, then subtract the static energy rows. This prescribed
state isolates transport. The donor shell contains a fraction x of
the background energy E. It has either a flat profile or a local
minimum, so the van Leer slope is zero. In the transparent isotropic
limit the outgoing flux divided by u E should be 4x/3. For x = 1e−6
the old result is 0.041668 for expansion and 0.291668 for contraction.
As x tends to zero the spurious terms tend to 1/24 and 7/24 from the
mass ratio 1:7. Both shells balance globally even in this failing test.

The original two-depth comparison failed eight of 48 checks. The
[trial tests](focused.txt) also include the midpoint of the existing
optical-depth ramp, the two upwind derivatives and the tangent at
rest. The 32-spacing allowance covers the arithmetic in forming,
subtracting and normalizing the large static and moving residuals.
It scales with the larger residual or imposed power. The comparison
of the 57 paired replays uses the sum of absolute fluxes and requires
identical inputs and all other terms. Its largest discrepancy in the
reconstructed work or total was 1.09 spacings of that sum.

## Reproduce

Run from the analysis checkout with Python 3.12 and h5dump. ADIABAT
and WORK are absolute paths to 341bbab and 2596df8 with the same
manifest as TRIAL. Use Julia 1.12.6, one thread including BLAS.
HERE is this directory. Use a fresh OUT.

```sh
set -e
mkdir "$OUT"
python3 -B scripts/cloud_prefix.py --at-least "$TRIAL" 340 "$HERE/../../adiabat"
for policy in base trial
do
  project="$ADIABAT"
  if [ "$policy" = trial ]; then project="$WORK"; fi
  julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$project" \
    "$WORK/scripts/cloud_radiation_work.jl" "$TRIAL" 284 340 "$OUT/$policy.csv"
  cmp "$HERE/$policy.csv" "$OUT/$policy.csv"
done
python3 -B test/check_radiation_work.py "$TRIAL" "$OUT/base.csv" "$OUT/trial.csv"
(cd "$WORK" && julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. -e '
using Titan
module TestWork; include("test/test_radiation_work.jl"); end
module TestThin; include("test/test_thin_flux.jl"); end
module TestBath; include("test/test_background_transform.jl"); end')
```
