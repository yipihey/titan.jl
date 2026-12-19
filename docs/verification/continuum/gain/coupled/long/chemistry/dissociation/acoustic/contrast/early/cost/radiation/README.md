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

The [restart and local balance checks](accepted/) show how this loss
affects the accepted equations at steps 357–359.

The [continuous tests](cloud/) compare fresh z = 19 runs and follow
a transient during collapse.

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

## Confirmed failure of the central infrared energy equation

**Exclude the continuation from step 358 from physical interpretation.**
All four selected complete steps reproduced their saved states exactly.
The [two-stage equations](radiation.csv) and [integrated residuals](balance.csv)
show a loss that exceeds the available infrared energy. Each group
uses the same central shell volume, 3.80819e28 cm³.

| Step | Last mask for group 1 | Integrated residual (erg) | Residual / group loss | Residual / all central radiation at end |
|---|---|---:|---:|---:|
| 357 | off | −0.77 | −2.01e−16 | −1.15e−18 |
| 358 | on | +5.41e14 | 0.1173 | 0.000811 |
| 359 | on | +3.02e15 | 1 | 0.00454 |
| 367 | on | +6.20e16 | 1 | 0.0931 |

The midpoint at 358 still balances. Its endpoint requires an outward
loss of 0.00694419 erg cm⁻² s⁻¹ but exhausting the extrapolated
energy supplies only 0.00416422. At 359 and 367 the stored energy is
1.15 erg in this group throughout both stages. Neither stage provides
any of the loss. The other five groups have mean residual magnitudes
below 3.83e−16 erg cm⁻² s⁻¹ across these checks. The independent
accounting error across all 24 integrated rows is below 1.26e−16 in
the same units.

At step 367 the [global energy statistic](status367.toml) is 3.34e−19.
It compares a different budget on a much larger scale. The infrared
residual alone equals 9.31% of the radiation energy present across all
six groups in shell one. This is a local defect in one accepted step.
It cannot be used to estimate a cumulative deficit over untested steps.

The returned active set contains the group 1 energy row for all three
failed balances. The pressure change in 2596df8 removes the excessive
outward loss on these fixed states. A new time evolution and a check
of the actual stage equations are needed before accepting that change.
The active-set rule and the physical accuracy of the thin-limit
transport are separate questions.

## The last 27 accepted steps

The run [stopped at its step budget](status367.toml) at 4778.61 K
and 1.90314e−15 g cm⁻³ in the first cell. This is a numerical
experiment in early cloud collapse. It has no established stellar
endpoint. The 368 checkpoints have [pinned hashes](../../adiabat/prefix.sha256).

| Step | Accepted Δt (s) | Central E₁ (erg cm⁻³) | Measured loss | Old endpoint loss | Trial endpoint loss |
|---:|---:|---:|---:|---:|---:|
| 357 | 0.010108 | 1.069e−13 | 0.00694415 | 0.00694416 | −0.00107909 |
| 358 | 0.012129 | 3.022e−29 | 0.00612994 | 0.00694419 | −0.00107909 |
| 359 | 0.007956 | 3.022e−29 | 0 | 0.00694420 | −0.00107910 |
| 367 | 0.163127 | 3.022e−29 | 0 | 0.00694520 | −0.00107927 |

Losses use the same sign and area convention as above. On all 27
additional states the [old endpoint loss](late-base.csv) is positive
and the [trial loss](late-trial.csv) negative. The independent
reconstruction agrees within one spacing of the flux scale. At 358
the final E₁ is 1.72714e−18 of the six-group energy. Evaluating the
existing Newton row weight E₁ / max(E₁, 1e−10 ΣE) on this state gives
1.72714e−8, down from unity at 357. This is a diagnostic of the final
state. The nonlinear iterations and their masks cannot be inferred
from it. E₁ remains bitwise unchanged at steps 359–367. Gas
temperature rises by 0.06053 K. The endpoint rates alone cannot
establish the time-integrated energy balance.

Steps 341–367 cover 3.429964693 s in 387.61 solver seconds. At this
epoch the absolute clock spacing is 0.015625 s. Step 359 advanced
0.007956205 s but rounded up to one spacing. For steps 359–367 the
solver durations sum to 0.478242489 s and the stored ages differ by
0.484375 s. Use the accepted durations for physical rates. The
explorer's recent-time axis and pinned interval duration both use
these durations. The interval export also gives the clock difference.

Repeat the commands above with the prefix through 367 and replace
the loop and final Python comparison with the following commands.

```sh
for policy in base trial
do
  project="$ADIABAT"
  if [ "$policy" = trial ]; then project="$WORK"; fi
  julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$project" \
    "$WORK/scripts/cloud_radiation_work.jl" "$TRIAL" 341 367 "$OUT/late-$policy.csv"
  cmp "$HERE/late-$policy.csv" "$OUT/late-$policy.csv"
done
python3 -B test/check_radiation_work.py "$TRIAL" "$OUT/late-base.csv" "$OUT/late-trial.csv"
PYTHONPATH=scripts python3 -B - "$TRIAL" <<'PY'
import math, sys
from pathlib import Path
from cloud_acoustics import fixed_steps
for k, _, t, dt, old, s, f in fixed_steps(Path(sys.argv[1]), 357, 367):
    total = math.fsum(v[0] for key,v in s.items() if key.startswith("E_"))
    e = s["E_1"][0]
    print(k, e, total, e/max(e, 1e-10*max(total, 1e-30)))
PY
```

## Replay the accepted equations

Use the saved solver project and a new REPLAY directory. The Julia
script verifies the input hashes and reproduces the complete checkpoint
for each requested step, including the controller and H₂ populations.
It recomputes the continuum residual before Newton scaling. The only
equation receiving the held spectral H₂ loss is the gas energy row.
The diagnostic uses the same preparation pass as the spectral solver,
with analytic H₂ cooling disabled in both cases.

```sh
set -e
python3 -B -m unittest test/test_cloud_radiation.py
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$ADIABAT" \
  scripts/replay_cloud_radiation.jl "$TABLES" "$TRIAL" "$HERE/../../adiabat/prefix.sha256" \
  "$REPLAY" 357 358 359 367
python3 -B scripts/cloud_radiation.py "$TRIAL" "$REPLAY/radiation.csv" > "$REPLAY/balance.csv"
```

For each group, the storage term uses the signed extrapolated energy
history in the second stage. Its sign is unconstrained even though the
physical energies are nonnegative. The raw residual is the sum of
storage and outward loss per unit face area. Integrate it with
TR-BDF2 weights 1/√2 and 1 − 1/√2. A positive integrated residual
means more energy remains than the recorded losses imply. The
accounting error measures only consistency of this reduction. The
last mask records a workspace bit on return, repeated on both rows.
It does not trace the nonlinear iterations.

## Explorer verification

The [viewer instructions](../../../../../../../../../../../../RUNS.md#central-radiation-balance-from-selected-steps)
describe attaching the stage file. With this run as run30 and the pilot
as run25, the following browser test checks all 24 reductions and 48
stage residuals, missing-step handling, navigation, refresh and switching
to a run without a replay. The desktop and 375-pixel phone layouts passed
on both the local server and the public route. The profile audit also
checked 368 frames and 18,252,800 bytes against the source.

```sh
python3 -B scripts/explorer/verify.py "$URL" run30 "$TRIAL"
node test/explorer_radiation.cjs "${URL}?run=run30" "$HERE/balance.csv" "$HERE/radiation.csv"
```

The [fresh z = 19 trial](first/README.md) retains the first-order
pressure choice in 2596df8. The [spatial refinement](spatial/README.md)
compares it to a separate bounded reconstruction in af78d1e.

## Independent single-step pressure tests

Use this procedure to test the original duration with either donor
(2596df8) or reconstructed face pressure (af78d1e). Steps 300 and
340 sample the growth in pressure work and 357 and 358 bracket the
first identified failure. The last starting state is 357. Each
experiment reads its own original starting checkpoint. A failed
endpoint cannot become the next starting state through this procedure.

Set PROJECT to the candidate checkout and use a fresh ADVANCE
directory for each version. Keep the original numerical runtime
and line tables. With --trial the recorded accepted duration caps the
solver proposal. A shorter accepted step fails the comparison. Use
the recorded duration directly since the absolute clock spacing
reaches 0.015625 s and the duration of step 358 is only 0.012129 s.
The outputs are experimental and must stay separate from the managed run.

```sh
set -e
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$PROJECT" \
  scripts/replay_cloud_radiation.jl --trial "$TABLES" "$TRIAL" "$HERE/../../adiabat/prefix.sha256" \
  "$ADVANCE" 300 340 357 358
python3 -B scripts/cloud_radiation.py --trial "$TRIAL" "$ADVANCE/trial.csv" > "$ADVANCE/balance.csv"
```

The reduction checks both the original and trial endpoint clocks,
configuration, grid and the saved central energy in each trial group.
The original replay path still requires exact state equality and rejects
records carrying the independent trial flag. These tests measure the
local response to a discretization change on a fixed input. Only a
fresh integration can test the resulting trajectory.

The [eight independent advances](advance/README.md) compare all
four durations for both candidates, including the original step 358
infrared failure.
