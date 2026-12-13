# Central H₂ during the flow reversal

The first interior face changes direction during step 289 in the
[donor cloud](../). Its mass flux into shell 1 is +309 g/s at the
first stage evaluation and −1,218 g/s at the final one. At the
endpoint the outflow carries the local abundance, so the instantaneous
advective contribution to the fraction is zero. Over the step,
advection accounts for a gain of 2.61e−5. Using the final rates alone
would underestimate the magnitude of the net loss by about 9%.

| Change in x = 2 n(H₂) / n_H | Step 289 | Step 290 |
|---|---:|---:|
| Advection after dilution | +2.60815e−5 | +1.40026e−7 |
| Mixing | +0.082474607 | +0.037330199 |
| Reactions | −0.082561626 | −0.037361559 |
| Measured change | −6.09372e−5 | −3.12200e−5 |
| Closure | −3.77e−16 | −8.63e−17 |
| Final rate times step duration | −5.54830e−5 | −3.18449e−5 |

See the [unrounded balance](balance.csv), [stage equations](central_h2.csv)
and [endpoint rates](rates.csv). The chemical loss at step 289 is
over 1,350 times the net change. Agreement with the discrete equations
checks the accounting. It does not demonstrate temporal resolution.

## Accounting

Use the actual durations from the solver. The TR-BDF2 midpoint and
endpoint rate weights are 1/√2 and 1 − 1/√2. The midpoint label denotes
the rate in the trapezoidal substep equation. Its stored final state
is at (2 − √2) times the step duration. For the second stage the old
mass and tracer mass are the BDF2 extrapolations. Extrapolating the
fraction itself gives a different result.

Let M₀ and M₁ denote the initial and final shell masses. Let D, A,
L and C denote integrated gas inflow and integrated tracer mass from
advection, mixing and chemistry. Positive signs add mass to the shell.
The conserved tracer is M x. The fraction increments are

    advection = (A − x₀ D) / M₁
    mixing = L / M₁
    chemistry = C / M₁
    closure = [(M₁ x₁ − M₀ x₀ − A − L − C) − x₀ (M₁ − M₀ − D)] / M₁

Compare the last value with the quadrature of the unscaled solver
rows. The check retains any difference between the normalized fraction
at zero Newton update and the fraction stored in the checkpoint. It is
zero here. After the row contributions the largest remaining difference
is 7.01e−18. The eight-ulp check in the script allows roundoff in
reconstructing each equation in grams at the gross term scale. It
does not limit or remove the measured residual.

## What happens next

Between steps 290 and 304 the central temperature rises from 3,119 to
4,156 K as central density falls from 2.140e−15 to 1.625e−15 g cm⁻³.
The [profile series](centre.csv) shows the density maximum in shell 41
at 730 K. At 304 the central convective heating and H₂ line loss are
8.62e5 and 0.0521 erg g⁻¹ s⁻¹ respectively. These are instantaneous
values. The [next fourteen steps after 290](cost.csv) took 953 solver
seconds for 8.25 simulated years. Eleven required retries. The final
duration was 23,828 s. This rapid heating needs a separate test of
convective transport. No protostar was identified.

## Heating faster than sound can cross the shell

The [first interior face](enthalpy.csv) transports heat inward
throughout steps 288–312. The magnitude of flux divided by turbulent
speed rises from 0.605 to 1.369 times the adjacent mean ρ k T / m_H
between steps 297 and 298. By step 312 the ratio is 35,331. This
comparison uses a local gas energy scale to diagnose the implied
enthalpy contrast. It imposes no constraint on the flux.

| Central quantities | Step 308 | Step 312 |
|---|---:|---:|
| Temperature (K) | 4,833 | 5,702 |
| Step duration (s) | 2,345 | 75.55 |
| Sound crossing (s) | 2,840 | 2,614 |
| Δln T per crossing | 0.0645 | 1.370 |
| Pressure acceleration (cm s⁻²) | +7.29 | +73.74 |
| Gravity (cm s⁻²) | −8.37e−13 | −8.04e−13 |
| Outward convective flux (erg cm⁻² s⁻¹) | −25.88 | −405.65 |

At 312 the gas moves outward at 0.373 km/s at this face. The
[momentum terms](acoustics.csv) sum to +62.81 cm s⁻² at the endpoint.
The measured momentum increment per unit time and final dual mass
gives +52.56 cm s⁻² over the step. The central shell is far from
hydrostatic balance. The [earlier face-opacity trial](../../../../../opacity/)
also showed increasing inward heat transport in an expanding centre.
The change to radiation pressure work did not prevent this behavior.
Its physical origin and convergence are unresolved.

## Reproduce

Use [the donor inputs and environment](../) and a clean solver checkout
at 7e39aee24e66eb1038651772cfdaf8ca740ef4a7 for HB. Run from the
analysis checkout. HERE is this directory and OUT must be new. The
test writes only to OUT, including a deliberately incomplete trailing
record in the restart case.

```sh
set -e
python3 -B scripts/cloud_prefix.py --at-least "$DONOR" 312 "$HERE/../donor"
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project="$HB" \
  "$HB/test/check_radiation_budget.jl" "$TABLES" "$DONOR" \
  "$HERE/../donor/prefix.sha256" "$OUT" 289 290
stages="$OUT/continuous/central_h2.csv"
cmp "$stages" "$OUT/split/central_h2.csv"
cmp "$stages" "$HERE/central_h2.csv"
python3 -B scripts/central_h2_budget.py "$DONOR" "$stages" > "$OUT/balance.csv"
python3 -B scripts/cloud_central_h2.py "$DONOR" --profiles 288 304 > "$OUT/rates.csv"
python3 -B scripts/cloud_centre.py "$DONOR" 288 304 > "$OUT/centre.csv"
python3 -B scripts/cloud_enthalpy.py "$DONOR" 288 312 1 > "$OUT/enthalpy.csv"
python3 -B scripts/cloud_acoustics.py "$DONOR" 288 312 > "$OUT/acoustics.csv"
python3 -B scripts/cloud_cost.py "$HERE/../donor" 288 290 304 308 312 > "$OUT/cost.csv"
for name in balance rates centre cost enthalpy acoustics
do
  cmp "$OUT/$name.csv" "$HERE/$name.csv"
done
```

All [15 checks](replay.log) passed. Both replay paths reproduced each
original saved state, including H₂ populations and controller history.
The central tracer, radiation, line stage and conservation records were
byte-identical between paths. Restarting loses one cached transfer,
so step 290 needed ten transfer calculations instead of nine.

For the viewer, use the [central balance instructions](../../../../../../../../../../../../../../RUNS.md)
with the donor run and this stage file. Check the served index and
all profile bytes, then test the displayed values and history export.
URL is the server root and NAME is the run identifier.

```sh
python3 -B scripts/explorer/verify.py "$URL" "$NAME" "$DONOR" --tracer "$stages"
node test/explorer_tracer.cjs "${URL}?run=$NAME" "$HERE/balance.csv" "$stages"
node test/explorer_acoustics.cjs "${URL}?run=$NAME" "$HERE/acoustics.csv"
```
