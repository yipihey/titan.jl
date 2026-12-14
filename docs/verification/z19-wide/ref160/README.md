# Step 160 on a common two-part clock

Run 56 advanced 389,512,041.7079653 s from checkpoint 159.
The unsplit replay recovered the archived endpoint exactly.
Both refined solutions reached the same clock, including the
low word of 0.0005992650985717773 s. All three use the original
line transfer, controller and tolerances. The [field prediction
experiment](../three-body/iteration/README.md) is separate.

| Requested intervals | Accepted | Central ρ (g/cm³) | Central T (K) | Central H₂ fraction | Escaped H₂ (erg) | Imbalance (erg) |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1.037060e−12 | 1160.76885 | 0.865836 | 3.99296e44 | +3.141e40 |
| 2 | 2 | 1.035723e−12 | 1160.46794 | 0.865607 | 3.99191e44 | +6.019e39 |
| 4 | 12 | 1.035278e−12 | 1160.32743 | 0.865532 | 3.99158e44 | −4.606e39 |

Compared with the unsplit endpoint, the [finest result](resolution.csv)
changes central density by −0.172%, central temperature by −0.441 K,
central molecular fraction by −0.000304 and escaped energy by −0.0346%.
The [accepted durations](substeps.csv) vary by more than a factor
of three in the last calculation. Two Newton retries shortened steps.
No convergence order is inferred. This is a local test. It does
not bound the error in collapse time.

## Timing failure and recovery

The [first attempt](overshoot.csv) at the last subdivision rounded
the remaining duration to one Float64 value. The leading time
matched the target but the trailing time overshot by 2⁻²⁸ seconds.
The comparison failed. No checkpoint from that subdivision was used.
The [replay driver](../../../../scripts/refine_cloud_step.jl) now
tests the proposed landing with the solver's own clock arithmetic.
For a free step, if the whole remaining duration fits the proposal
but would miss the two-part target, halve the cap and recalculate
the remainder after acceptance. Require both halves to respect
the minimum timestep. The original requested-output rule is unchanged.

The new replay began again from 159. The one- and two-step rows
matched the previous ones. The last two accepted durations were
16,834,710.442618303 and 16,834,710.4426183 seconds. The
[independent clock audit](cost.csv) found one split and no time
error rejections. The finest calculation took 926 s, 19,139 GMRES
iterations and 40.3 GB cumulatively allocated. The first case
includes compilation.

## Momentum, mass and the centre

At the start, zone 51 is the first shell below half the central
density. Keep its inner face 50 at 6.57462e14 cm throughout the
[momentum check](momentum-audit.csv). The finest replay gives the
following integrated impulses divided by elapsed time and final
dual mass, in cm s⁻². Gravity contributes −9.4209e−5, pressure
+7.3726e−5, radiation +8.30e−16 and advection −5.3936e−5. Viscosity
is zero. Adding the face mass term +3.3007e−5 gives the observed
−4.1412e−5. The sum of absolute stage residuals in the same units
is 8.91e−19.

The [mass audit](centre.csv) finds a 2.48e22 g difference between
boundary inflow and mass gained over the twelve steps, about
2.01e−9 of the net gain. The original subnormal origin speed is
retained. The first interior face moves inward at 0.5105 cm/s.
The first two temperatures differ by 2.40e−9 K and all
[stage-integrated convective heat terms](heat.csv) are zero.

## Reproduce

Use the [step 161 prefix](../three-body/thick/README.md#reproduce).
The solver project is 6bb989bc. Use the verification scripts at
f4eec41a or later. Compare timing and allocation columns separately.
The overshoot record comes from the earlier driver at c46fd8af.

```sh
dest="$check/ref160-clock"
python3 -B scripts/cloud_prefix.py "$RUN" 161 "$check/through-161"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  test/check_refinement_cap.jl
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/refine_cloud_step.jl "$TABLES" "$RUN" "$dest" 160 1 2 4 --momentum-face=50 --shells
python3 -B scripts/cloud_prefix.py "$RUN" 161 "$check/through-161"
python3 -B scripts/refinement_cost.py "$RUN" "$dest" > "$dest/cost.csv"
python3 -B scripts/refinement_mass.py "$RUN" "$dest" --centre > "$dest/centre.csv"
python3 -B scripts/refinement_heat.py "$RUN" "$dest" > "$dest/heat.csv"
python3 -B test/check_cloud_momentum.py --intervals "$RUN" "$dest" > "$dest/momentum-audit.csv"
```
