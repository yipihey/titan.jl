# How much contrast can an eddy build?

**Offline diagnostic only.** Titan evolves turbulent speed. Its v1 heat
flux assigns an instantaneous contrast. Here the same speeds drive a
parcel calculation with a finite response time. Nothing computed in
this replay is used to advance velocity, energy, composition or the
grid. These tests separate three regimes.

* In the original ABN02 inversion a parcel starting with zero contrast
  can build only a tiny fraction of the assigned contrast in 965 yr.
* In both late central heating experiments there is ample time for
  transport across half a mixing length. The finite response reverses
  the predicted heat flow and, with the original heat capacity, makes
  the linear density response invalid.
* The 15 M☉ stellar onset test is also a startup transient. It cannot
  validate an equilibrium heat flux on its own.

## What was integrated

The [v1 design](../../../archive/docs/POPIII_CONVECTION.md) §D2 and
[implemented equations](../../../src/convection/TDC.jl) give the
following relations at a face with positive gravity. Use the unit
source, drag and heat coefficients of these runs. Here w is the speed,
ℓ the mixing length, δ the expansion coefficient, H the pressure scale
height, S the dimensionless superadiabaticity, and a and U Titan's
velocity scale and loss coefficient. Put B = 2Ua, D = S/H and
θ = ΔT/T. Positive flux is outward.

    a² = ℓ² g δ / (8 H)
    θ_Titan = (ℓ/2) D − 4 B w / (g δ ℓ)
    F = ρ c_P T w θ_Titan
    local dw/dt = g δ θ_Titan / 4 − w²/ℓ

This exposes why moving the loss term between a velocity equation and
a heat flux requires care. At fixed thermodynamic state and ℓ, B
is independent of g. The velocity damping B w/ℓ is finite as g
decreases. The heat subtraction scales as 1/g **at fixed w**. The
actual w, opacity, stratification and ℓ can all vary near the centre.
This identity alone does not establish a singular central solution.

For a local positive steady root, w(w+B) = a² S. At that root
θ_Titan = (ℓ/2) D w/(w+B). The same stationary value follows from
the following test equation for a prescribed speed history.

    dθ/dt = w D − 2(w+B) θ / ℓ

The source is the contrast accumulated per distance times speed.
The replacement rate 2w/ℓ uses the same half mixing length as Titan.
The remaining 2B/ℓ is fixed by the steady identity. That identity
alone does not require this particular time dependence. For comparison
the second replay carries C, the linear density deficit, with source
δ w D and the same decay. Its temperature contrast is C/δ. The two
histories coincide for fixed δ. Neither transports parcel histories
between faces or calculates the response of the velocity to a modified
flux. In particular a simultaneous feedback of this contrast into a
local velocity equation would leave w = θ = 0 at rest, even in an
unstable region. Titan's original source accelerates from rest.
For context the treatment of radiative damping and heat flux also
depends on the convection prescription in
[Jermyn et al. 2023, §3](https://arxiv.org/pdf/2208.03651#page=7).

The replay initializes both contrasts to zero at the first sample.
For a nonzero initial value its contribution is multiplied by
exp(−travel−damping), the `memory` column. The two integrals are
∫2w/ℓ dt and ∫2B/ℓ dt. A bound for the zero-initialized thermal
contrast is max|ℓ D/2| × (1 − exp(−travel)). It follows by setting
radiative decay to zero and using the maximum absolute drive per
crossing. It applies to these interpolated histories with w,B ≥ 0.

## Results

[History](history.csv) lists signed powers in erg/s, integrated
heat in erg and accelerations in cm/s². The `_t` and `_d` suffixes
denote temperature and density evolution. The drive columns are
buoyant acceleration before drag. Each row is a fixed face at an
accepted endpoint. The paths are scale comparisons, not tracked fluid
elements. The central experiments use different end times and are
not a convergence pair at that time.

| Case | Face | Last step | Crossings | Recorded power | Thermal replay | Density replay |
|---|---:|---:|---:|---:|---:|---:|
| [Run 41][outer] | 83 | 128 | 7.04e−7 | +8.83e33 | +7.34e27 | +6.22e27 |
| [Run 34][wall] | 1 | 300 | 839 | −9.51e23 | +4.90e23 | +3.51e22 |
| [Run 35][wall] | 1 | 290 | 1418 | −1.65e22 | +3.38e22 | +2.31e21 |
| [Stellar benchmark](star.csv) | 9 | 10 | 0.0484 | +2.12e44 | +1.05e43 | +1.07e43 |

**Run 41.** At the end the assigned θ is 3.154e−6. The thermal
replay gives 2.622e−12, below the bound of 2.907e−12. The integrated
heat from steps 1–128 falls from 1.058e44 to 4.012e37 erg. At the
first recorded sample 2e6 seconds have elapsed. A pre-existing
contrast would survive almost completely. The zero initial contrast
is an explicit test of startup from a locally identical parcel.

**Central controls.** The first retained step is 242. After the first
interval the original thermal replay retains less than 1e−14 of its
initial contrast on either grid. The shortest turnover times are
unresolved by the saved histories. This is a sensitivity to resolved
changes only. The table counts endpoints where |δθ| > 1, outside
a linear density perturbation. The gas pressure choice changes the
background gradient and scale height together. The frozen case also
holds material composition fixed for the parcel derivative and removes
its explicit equilibrium radiation derivative. Opacity and observed
speed are held at the original values in all cases.

| Inputs | Run 34, 59 samples | Run 35, 49 samples | Peak absolute δθ across grids |
|---|---:|---:|---:|
| [Original 34](base-original.csv), [35](fine-original.csv) | 51 | 39 | 20.14 |
| [Gas pressure 34](base-pressure.csv), [35](fine-pressure.csv) | 16 | 14 | 5.11 |
| [Frozen gas 34](base-frozen.csv), [35](fine-frozen.csv) | 0 | 0 | 0.220 |

The frozen gas controls give outward response powers of 6.70e16 and
2.77e15 erg/s at the last samples. Substituting the same derivatives
in the instantaneous formula at those speeds gives θ of −1.45e10 and
−4.22e10. Both are far outside the linear regime. The experiments
rule out using the gas heat capacity alone as a fix. They do not
establish a correct thermodynamic closure for a partially trapped,
reacting gas.

**Stellar check.** The [shared benchmark](../../../benchmarks/stellar_onset.jl)
is an artificially heated n = 3 polytrope. It is a solver test,
independent of ABN02. All ten advances succeeded. The fastest face at
453.118 s is face 9 with w = 1.177e6 cm/s. The thermal replay gives
4.96% of the instantaneous power there. A stationary comparison only
tests the long-time limit. The [analytic tests](../../../test/test_parcel_history.py)
also cover a stable gradient, zero motion, strong losses, decay of an
initial offset and a changing source with a known solution.

## Reproduction and precision

The [replay](../../../scripts/parcel_history.py) interpolates the source
and decay coefficients linearly in time. It integrates constant
midpoint coefficients by an exponential update on each subdivision.
Powers are integrated by trapezoids over saved endpoints. The
[refinement check](refinement.txt) reports maximum changes divided
by the peak absolute value of each column at the finer resolution.
The final 4× subdivision change is below 5e−6 of peak for all
reported columns. This tests only integration of the interpolation.
It does not resolve missing structure between saved samples.

Set BASE and FINE to the original Run 34 and Run 35 directories.
SOLVER is their clean source at
`27876c932f8ebe55bf026d5211cbd70b1239db6a`. The checkpoint inputs
are verified before and after both fixed-state replays. The retained
[Run 41 face records][outer] and the checked-in CSV files suffice
for the Python analysis. From the analysis checkout use

```sh
set -eu
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
here=docs/verification/parcel-history
cloud=docs/verification/continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud
wall=$cloud/combined/core
out=$(mktemp -d)
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/parcel_backgrounds.jl "$BASE" "$wall/../history/prefix.sha256" "$out/base" 1 242 300 \
  "$FINE" "$wall/history/prefix.sha256" "$out/fine" 1 242 290
for grid in base fine; do
  for mode in original pressure frozen; do
    cmp "$out/$grid/$mode.csv" "$here/$grid-$mode.csv"
  done
done
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. \
  scripts/stellar_parcels.jl "$out/frames" > "$out/star.csv"
cmp "$out/star.csv" "$here/star.csv"
python3 -B scripts/parcel_cases.py "$cloud/buoyancy" "$here" > "$out/history.csv"
cmp "$out/history.csv" "$here/history.csv"
python3 -B -m unittest discover -s test -p test_parcel_history.py
bin/titan explore "$out/frames"
```

In a second terminal, use the displayed URL as VIEW and run
`node test/explorer_parcel.cjs "$VIEW" docs/verification/parcel-history/star.csv --stellar`.
The recorder exports nine face fields to new convection-enabled runs
(36 bytes per zone per frame). The outer boundary has no adjacent
parcel and is unavailable. The net contrast is calculated before
Float32 conversion. The crossing and radiative rates describe the
steady relation above. No offline trajectory replaces a recorded
field. Keep older exports with their original schema and solver.

[outer]: ../continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/drivers/detachment/evolution/end128/README.md
[wall]: ../continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/combined/core/README.md
