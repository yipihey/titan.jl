# The startup wave and a growing temperature split near the origin

[Run 49](../README.md) is a separate red start with 200 shells.
Its [history](history.csv) here ends at step 76, 219,138 yr after
the red dotted profile. These data do not demonstrate convergence.
The [time](../time/README.md) and [space](../space/README.md)
comparisons cover much shorter intervals.

## Outward motion subsides in the samples

The [original plateau diagnostic](../matched/README.md) uses a fixed
outer face at 0.00906715 pc. Over the 77 samples the peak outward shell
Mach number inside it is 0.01127 at 14,104 yr. The peak outward face
speed is 0.01936 km/s then. At 53,290 yr the flow briefly extends
outward across that fixed radius. The edge speed is +0.00584 km/s.
Positive shell-mean velocities include 0.1624 M☉ inside and 0.5669 M☉
outside. These are instantaneous masses, not integrated mass fluxes.

All noncentral face velocities are negative at each of steps 56–76.
Late outputs are several thousand years apart and could miss a wave
between samples. The largest share of positive H₂ line cooling taken
by any one shell is 6.4514% at initialization, falling to 5.4355%
in shell 141 at the last sample. The largest share need not decrease
monotonically. Signed cumulative energy imbalance is +9.90 × 10⁴² erg
compared with 2.819 × 10⁴⁶ erg of escaped H₂ energy. This global measure
has little sensitivity to the tiny inner shells.

## The second shell cools relative to its neighbours

At step 76, shells 1, 2 and 3 have temperatures 489.224, 489.095 and
489.393 K. A positive centre-minus-neighbour signal alone would
misidentify which shell is cold. The regular central face at zero
radius has no luminosity. The first sphere has radius 0.03 R☉.
The face from shell 2 to shell 3 is at 0.03407 R☉.

| Step | Years from red | T₃ − T₂ (K) | E₃ / E₂ − 1 in group 1 | Outward convective flux (erg cm⁻² s⁻¹) |
|---:|---:|---:|---:|---:|
| 38 | 14,104 | 3.63 × 10⁻⁸ | −1.89 × 10⁻⁶ | 2.30 × 10⁻²⁰ |
| 55 | 53,290 | 0.000152 | −0.0000615 | 7.28 × 10⁻¹⁷ |
| 69 | 174,903 | 0.0128 | −0.00111 | 2.56 × 10⁻¹⁴ |
| 72 | 194,292 | 0.0322 | −0.00242 | 1.55 × 10⁻¹³ |
| 75 | 213,651 | 0.1620 | −0.00805 | 2.65 × 10⁻¹² |
| 76 | 219,138 | 0.2979 | −0.01262 | 7.76 × 10⁻¹² |

[Endpoint specific energy rates](energy.csv) at step 76, in erg g⁻¹ s⁻¹,
give the following signed differences, shell 3 minus shell 2.

| Term | Difference |
|---|---:|
| Convection | +5.909 × 10⁻⁴ |
| Advection | −2.067 × 10⁻⁴ |
| Pressure work | −1.661 × 10⁻⁴ |
| H₂ line exchange | −1.070 × 10⁻⁴ |
| Continuum exchange | −4.915 × 10⁻⁶ |
| Total including all remaining terms | +1.061 × 10⁻⁴ |

The convective power across this face is +5.476 × 10⁸ erg/s.
Shell 2 loses energy to convection and shell 3 gains it. Other terms
oppose the growth of their difference in specific energy. The line
term uses the original Float32 frame. This is an instantaneous
decomposition of specific internal energy rates, including binding.
It cannot be integrated as a temperature derivative or assigned directly
to a finite TR-BDF2 step.

## Why does this face carry heat outward?

The [replayed faces](faces.csv) use the same buoyancy calculation as
the solver. With differences taken outward, its numerator is
Δln ρ − Δln P / Γ₁. The background P includes gas pressure and the
sum of radial radiation stresses f E. The [split](stress.csv) divides
each pressure increment by the logarithmic mean of total pressure
and by the mean Γ₁. This additive calculation uses log1p to preserve
small increments. The solver itself uses log of the pressure ratio.

At step 76 the density term is −0.000608875. The gas term is within
roundoff of zero. The radiation term is +0.00102619 and the resulting
numerator is +0.000417314. Evaluating the gradient with gas pressure
alone and the original Γ₁ gives a negative sign. This diagnostic sign
difference and positive outward flux occur at every step from 25 to 76.
No component was removed from the simulation.

Both gas pressures are about 2.35190 × 10⁻⁶ dyn/cm². The total pressure
change is −3.89545 × 10⁻⁹ dyn/cm² and the group 1 contribution from
mean f times ΔE alone is −3.89545 × 10⁻⁹ dyn/cm² at the displayed
precision. The saved f values are identical at Float32 precision.
The group extends below 0.7551 eV. Its pair optical depth reconstructed
from the saved log extinction is 2.11 × 10⁻¹⁶, far below the run's
0.1 lower transition. The solver then prescribes the flux from the
angular transfer solution and donor energy. The radiation momentum
gradient is absent from this flux equation. Buoyancy still sees the
gradient in f E. A small residual of the thin flux relation does not
establish that this stress gradient is accurate.

The [power check](power.csv) reconstructs flux from both neighbouring
Explorer cells and bounds Float32 storage error. All 15,124 interior
face samples passed, with the largest discrepancy 0.499 of the bound.
9,731 samples across the full domain have signs unresolved at export
precision. The face of interest at step 76 is resolved. Its turbulent
speed is only 5.10 × 10⁻⁶ cm/s, yet the parcel heat capacity is
5.02 × 10¹² erg g⁻¹ K⁻¹. The equilibrium radiation energy at the gas
temperature exceeds the evolved local radiation energy by a factor of
about 471. Treat the physical validity of this parcel response and the
origin of the infrared gradient as open questions. A decisive check
requires a transport comparison and refinement at the same physical
time. Smoothing the initial state alone has not established a remedy.

## Reproduce

Use the [original checkout and tables](../README.md) for SOLVER,
TABLES and FIT. Run the analysis from this checkout with single-thread
Julia and numerical libraries. The verified prefix pins all 77 states.
The replay checks the full exported convective heating, Mach number,
turbulent exchange and pressure and net acceleration profiles at each
accepted step. It keeps the first seven energy rows and the first six
faces for inspection around the temperature reversal.

```sh
set -eu
p=docs/verification/red/density/settling
python3 -B scripts/cloud_prefix.py "$FIT" 76 "$p/fit"
python3 -B scripts/red_reversal.py "$FIT" 76 --settling | cmp - "$p/history.csv"
out=$(mktemp -d)/result
julia --compiled-modules=existing -O0 -t1 --startup-file=no --project="$SOLVER" -e '
include("scripts/cloud_contrast.jl")
include("scripts/replay_tables.jl")
tables,root,manifest,out=ARGS
replay_tables(tables,root)
contrast_history(root,manifest,out,1,76;pressure=true,ambient=true,shells=7)' \
  "$TABLES" "$FIT" "$p/fit/prefix.sha256" "$out"
cmp "$out/energy.csv" "$p/energy.csv"
awk -F, 'NR==1||$2<=6' "$out/contrast.csv" | cmp - "$p/faces.csv"
python3 -B test/check_cloud_enthalpy.py "$FIT" "$out/contrast.csv" 76 2 | cmp - "$p/power.csv"
python3 -B scripts/red_stress.py "$FIT" "$p/faces.csv" 2 | cmp - "$p/stress.csv"
python3 -B test/test_red_profiles.py
```

[Independent spherical transport](infrared.md) checks the evolved
infrared energy and radial pressure against a stationary ray solution.

## Subsequent temperature maximum

At nine [additional checkpoints](extension.sha256) through 240,207 yr,
the temperature separation rises, then declines. The largest sampled
T₃ − T₂ is 1.033 K at step 80. At step 85 it is 0.0728 K and T₁ − T₂
is −0.0762 K. Every noncentral face is still inward in all nine samples.
The shell 2 infrared energy density at step 85 is 3.69 × 10⁻⁶ erg/cm³,
55.34 times the **incident bath**. This last ratio uses the fixed bath
from the earlier ray evaluation. No new stationary solution is assumed.
The recovery in temperature does not settle the transport issue.

```sh
(cd "$FIT" && shasum -a 256 -c "$OLDPWD/$p/extension.sha256")
python3 -B - "$FIT" <<'PY'
import sys
sys.path.insert(0,"scripts")
from pathlib import Path
from compare_cloud_forces import snapshot
for k in range(77,86):
    snap = snapshot(Path(sys.argv[1]),k)
    state = snap.state
    a,b,c = state["T"][:3]
    print(k,snap.time/31557600,c-b,a-b,state["E_1"][1],max(state["u"][1:]))
PY
```
