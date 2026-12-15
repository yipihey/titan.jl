# Why a small gas residual can coexist with a large band error

These are offline tests of the [delayed gas check](../README.md) using
Run 63 code `7dafa1ed`. Trial numbers count the smaller experimental
steps. Trial 99 and comparison trial 100 share a physical time. Neither
is managed step 99 or 100. The [observer](../../../../../../scripts/cloud_lw_rows.jl)
reproduced all nine original trial checkpoints and both gas decision
logs exactly. The [raw rows](lw.csv.gz) include intermediate solves.
The [stage summary](stages.csv) uses the last solve of each stage.

## Two different equations

At the trial 99 endpoint, group 3 (11.2–13.58994 eV) peaks in shell 7.
The [energy equation](peaks.csv) in erg/s has storage +0.78512,
flux divergence +1.92864, net atomic emission −2.73471, continuum
absorption +8.23 × 10⁻¹³, negligible continuum emission and a
remainder +0.00933. The remainder includes advection, work, energy
bin transport and roundoff. The measured residual is −0.01162 erg/s,
or 4.18 × 10⁻²⁰ in local acoustic energy units over the stage.

At outer face 8 the mean optical depth is 2.80 × 10⁻⁶. The fully
thin flux equation requires power A c (H/J) E_upwind with zero bath
dipole. For the recorded E = 3.52 × 10⁻²² erg/cm³ and H/J =
2.116 × 10⁻⁵ this gives **271,481 erg/s**. The measured power is
**4.19 erg/s**. Substituting that target power on its own would
destroy the energy balance.

[Nominal scaling](frozen.csv) explains why this can be hard to see.
The absolute flux gap divided by max(|F|, c E_face) is 4.23 × 10⁻⁵.
Using the flux column scale and row weight from the saved state gives
2.94 × 10⁻¹², far below the 10⁻⁶ Newton tolerance. The column scale
uses a floor of 10⁻¹² of total face energy and the weight reduces the
importance of a group below 10⁻¹⁰ of that total. This is an estimate
using the flux column alone. Other columns may dominate the scaling
and the actual Newton scales may have been frozen earlier.

As a consistency test, solve both equations together for the thin
faces. Freeze the mechanical terms, emission, opacity, angular field,
boundary and partially tied powers. Eliminate upwind donors in flow
order. The energy diagonal before adding outward transport is
V/(θ Δt_stage) + c m κ_E. Recover the new state from the stage
interpolation, retaining signed BDF history. The maximum componentwise
backward error is 3.39 × 10⁻¹⁶. At trial 99 the peak shell falls to
5.97 × 10⁻²⁷ erg/cm³. Across the nine trapezoidal stages all 900
stage averages are nonnegative, yet 135 implied new energies are
negative. The nine BDF endpoints have none. A frozen substitution
cannot safely repair the solution. This test leaves the feasibility
of the full nonlinear system open.

## Does the angular source explain the discrepancy?

The material and group energy equations include net atomic line
exchange. The angular sweep uses continuum and scattering coefficients.
The [fixed-state probe](../../../../../../scripts/cloud_lw_angular.jl)
records the existing atomic rates at the same populations, splitting
spontaneous emission from absorption minus stimulated emission and
accounting for two-photon emission and its reverse separately. It adds
the emission and removal coefficients only to the diagnostic angular
sweep. Bound-free continuum and H₂ line transfer are unchanged.

Labels 1 and 2 are the simultaneous trials. Labels 3–8 are managed
steps 98, 106, 190, 194, 198 and 202. The [original moments](trace.log)
match exactly. Over [800 shells](shells.csv.gz) the [maximum error](checks.csv)
in the rate split relative to gross power is 7.85 × 10⁻¹⁶ or less.
At trial 99 face 78 the angular ratio changes from 0.608 to 0.088.
An [independent ray integral](rays.csv) with constant shell sources
gives 0.615 and 0.087. Doubling from 16 to 32 Gauss nodes per impact
interval changes the reported ratios by at most 3.82 × 10⁻¹³. This
tests angular integration for that reconstruction only.

At face 8 the revised ratio still requires **243,843 erg/s**.
Substituting the revised ratios alone into the frozen test gives four
negative endpoint energies. The missing angular terms deserve a
coupled test but do not explain the large mismatch at the peak.

## Effect on H₂ chemistry

The [managed history](history.csv) checks all 10,500 group energies
at steps 98–202 against the explorer at its stored log precision.
The largest instantaneous unshielded forward coefficient is
1.4641 × 10⁻¹⁶ s⁻¹ (step 139). The maximum absolute net LW channel
rate divided by the sum of absolute net rates across six H₂ channels
is 7.89 × 10⁻⁷ or less (shell 100, step 98), at most 2.70 × 10⁻¹⁵
in shell 1. The channel rates come from the saved explorer profiles.
These are endpoint measurements. They cannot bound integrated error,
the separate reverse rate or later radiative feedback.

## Reproduction

Run the [parent procedure](../README.md) first, including the switch
case. Use the same shell variables and a managed archive through 202.
The pinned checksums cover the managed inputs and checkpoints.

```bash
python3 -B test/check_lw_replay.py
dest="$p/held/lw"
pin="$OUT/through202/prefix.sha256"
python3 -B scripts/cloud_prefix.py "$Y" 202 "$OUT/through202" --extend
cmp "$pin" "$dest/prefix.sha256"
python3 -B scripts/lw_budget.py --history "$Y" "$pin" 98 202 | cmp - "$dest/history.csv"
trial="$OUT/lw/bins-4"
"${j[@]}" scripts/cloud_projection_trial.jl --lw-rows --gas-exit --gas-after=98 --parts=4 \
  "$TABLES" "$Y" "$d/prefix.sha256" "$OUT/lw" --decrease-series 96 100 "$proj/sequence.csv"
python3 -B scripts/compare_projection_window.py "$Y" "$d" "$trial" 96 100 "$OUT/lw/check" \
  --refine "$proj" 4 --held exit --held-after 98 "$series/bins-4"
python3 -B scripts/check_lw_rows.py "$Y" "$OUT/switch/bins-4" "$trial" "$OUT/lw/rows"
cases=("$trial/trial-99.h5" "$series/bins-4/trial-100.h5" 98 106 190 194 198 202)
"${j[@]}" scripts/cloud_lw_angular.jl "$TABLES" "$Y" "$pin" "$OUT/lw/shells.csv" "${cases[@]}"
python3 -B scripts/check_lw_angular.py "$Y" "$pin" "$trial/lw.csv" "$OUT/lw/shells.csv" \
  "$OUT/lw/angular" "${cases[@]}"
gzip -dc "$dest/lw.csv.gz" | cmp - "$trial/lw.csv"
gzip -dc "$dest/shells.csv.gz" | cmp - "$OUT/lw/shells.csv"
for name in peaks stages
do
  cmp "$dest/$name.csv" "$OUT/lw/rows/$name.csv"
done
for name in checks frozen rays
do
  cmp "$dest/$name.csv" "$OUT/lw/angular/$name.csv"
done
```
