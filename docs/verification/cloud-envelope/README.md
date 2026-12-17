# Run 93 envelope conservation and solver work

The [follow-up ray tests](transport/README.md) isolate the timestep
effect at identical accepted times. Reconstructing the initial intensity
within each ray segment reduces the maximum IR flux discrepancy between
schedules by a factor of 113 in the coupled test.

[Fixed times](check/steps.csv) · [Radiation by group](check/spectra.csv) · [Field differences](check/differences.csv) · [Adaptive work](adaptive/check/cost.csv) · [Adaptive balances](adaptive/check/balances.csv) · [Final profiles](adaptive/check/profiles.csv)

The [step 245 fallback](../pressure-precision/growth/acceleration/dissociation/newton/spacing/fallback/README.md)
spent 458 linear iterations on discarded work. LW had the largest
weighted residual frequently, but dropping that component at fixed
fields would have cleared none of the failed gas checks. The
[earlier chemistry and heating probes](../lw-predictor/README.md)
also show why small H₂ destruction alone cannot license inaccurate
LW heating. These experiments keep every radiation group, H₂ transfer,
chemistry, thermal check and solver tolerance. They test conservative
arithmetic in the 101-shell Newtonian Eulerian calculation.

## Why change the arithmetic?

In a uniform passive mixture the isotope residual should equal the
abundance times the continuity residual. Subtracting large mass times
abundance products can lose that property. In a [synthetic tracer
test](check/passive.csv) on the measured stage densities, the old BDF
history changed a constant proton abundance in
608 of 1,515 shell samples by up to two spacings. We compare storage against exact rational
products of the binary64 inputs.

* **factored** uses `m (Y − Yold) / h + out (Yright − Yold) − in (Yleft − Yold) + Yold Rmass`.
  The fluxes here are signed face mass rates. Keep mixing and reactions.
  For the BDF history use `Yg + B (mn / ms) (Yg − Yn)`, where
  `ms = mg + B (mg − mn)`. Apply this to incoming nuclear abundances
  in the boundary ledger too. In the last shell all 19 nuclear
  abundances retain their initial values throughout this replay.
* **fixed** subtracts the constant specific energy
  `C = E0_H Xprim / M_H` from the gas, with negative neutral H energy
  and Xprim = 0.75. Evaluate the difference inside the EOS, restoring the
  dependence on changing nuclear composition, D and the same neutral
  complements used by the original function. Shifting by the instantaneous
  abundance instead would change the response to burning. This path
  bypasses the EOS cache that assumes the original reference.
* **both** applies the two changes together. **direct** is the
  [integrated gas correction](../pressure-precision/growth/acceleration/dissociation/newton/spacing/fallback/half/window/installation/README.md)
  at `5e6046298d7b60e85b9d2466c9f4f2c6ae90726e`. **aligned** restores
  the older selection of combined rows only. Both controls match all 30
  corresponding [archived checkpoints](../pressure-precision/growth/acceleration/dissociation/newton/spacing/fallback/half/window/README.md)
  under h5diff. Timing, allocation and memory can differ.

In the paired control profiles the revised energy reference gives
128 times finer specific energy spacing in the outer two shells.
Pressure and sound speed agree exactly on the sampled states.
Summing absolute discrepancies of gas energy differences against
their directional derivatives over all shells and times gives
4.40 × 10³⁵ erg before the change and 5.55 × 10³³ erg after.
This tests sensitivity to representation. The derivative provides a
local linear approximation.

## Fifteen matched steps over 513.5416 s

All five runs start at step 244, use the same accepted durations
and finish without retries. The first step takes 64.193 s and the
other fourteen take 32.096 s each. All use 76 line transfers.
The table sums absolute values after integrating each step. For
the thermal column sum the signed shell powers, adding radiation
only where the temperature row is separate. Use stage weights
`Δt γ (1+B)` and `Δt C₂`. For the radiation column sum absolute
stage contributions across shells and groups.

| Method | GMRES | Total imbalance, original zero (erg) | Thermal residual (erg) | Radiation residual (erg) |
| --- | ---: | ---: | ---: | ---: |
| aligned | 391 | 4.669e35 | 4.695e35 | 5.169e37 |
| direct | 394 | 3.572e35 | 3.581e35 | 5.719e37 |
| fixed | 378 | 2.733e35 | 3.225e35 | 5.166e37 |
| factored | 354 | 3.431e35 | 3.442e35 | 5.584e37 |
| both | 349 | 5.385e34 | 4.870e33 | 5.695e37 |

The energy convention matters because mass does not close exactly.
We independently sum `V (ρnew − ρold)` and the signed boundary
flux `4πR² ρbc ubc Δt`. All five grids store 4.775 × 10²¹ g
more than the imposed inflow of 1.628 × 10²⁵ g. For the shifted
runs add `C` times each signed mass gap back to its raw imbalance
before taking the absolute value. The raw sum for **both** is only
7.234 × 10³³ erg. Comparing on the original basis gives a 6.63-fold
improvement over **direct**. The separate radiation residual is
still 5.86% of escaped H₂ energy, a scale comparison only. Large
opposing gas and radiation terms can leave a small total.

## Adaptive replay to the step 270 clock

All replays span exactly 1,984.1903892187431 s from the same
checkpoint. The archived parent used 26 steps, 10 retries and
2,442 GMRES iterations including discarded attempts. It started
this window with a backward Euler fallback and three more backward
Euler steps. The zero estimate on the fallback is unavailable.
The two trials used TR-BDF2 throughout without retries. **direct**
took seven steps and 252 GMRES iterations. **both** took four
steps and 221. The corresponding solver times were 226.7 and
230.8 s including first-call compilation. There is no demonstrated
wall-time improvement from combining the two changes.

The comparison clock constrained five steps in **direct** and one
in **both**. A two-word time difference can require multiple
representable durations. The first two durations match. At the
third proposal **direct** asks for 924.37 s and has to split the
remaining 854.40 s, while **both** asks for 831.94 s and leaves
22.46 s. This comparison is sensitive to the chosen end time.
At the endpoint the two solutions differ by up to 0.00926 K
and 3.65 × 10⁻⁷ in H₂ fraction. The peak absolute IR flux
difference is 6.90% of the **direct** peak, at face index 32
in the comparison file.

## Is the IR difference caused by changing arithmetic?

The [targeted control](matched/check/profiles.csv) uses **direct**
arithmetic with the four output clocks of **both**. At the first
two targets its IR flux differs from **both** by at most
4.89 × 10⁻⁶ erg cm⁻² s⁻¹. It rejects the full 831.94 s attempt
and instead takes two 415.97 s steps to reach the third target.
The last step again takes 22.46 s. This costs 324 GMRES iterations
and 220.4 s. Its final IR flux differs from **both** by 0.544%
of the targeted control peak. Comparing **direct** to this control
with identical solver arithmetic gives 6.45% of the **direct** peak.
The schedule alone can therefore produce most of the observed
discrepancy. The rejected attempt prevents complete separation.

In [cost.csv](matched/check/cost.csv) raw imbalance and flux work
use each method's own zero. Compare **original_absolute_erg** in
[balances.csv](matched/check/balances.csv) for a common basis.
The **capped** count measures steps with cap below proposal, including
any that also had retries. Linear counts include discarded work.
Newton counts cover retained solves only.

Keep these experiments separate from the continuous runs. The tests
do not validate a change of energy zero for relativistic gravity,
nuclear burning or other boundaries. Further tests must resolve the
mass gap and quantify the IR history error under time and spatial
refinement. The hot core is also beyond the
[documented shielding temperature range](../pressure-precision/growth/acceleration/dissociation/hot93/README.md).

## Reproduction

Use the [fine replay setup](../pressure-precision/growth/acceleration/dissociation/newton/spacing/fallback/half/window/README.md)
through creation of `s="$work/rebuilt245"`. Use the verification checkout
for the scripts and solver checkout `Y` at the integrated revision above.
Set `LIT` to the same H₂ tables. The [installation notes](../pressure-precision/growth/acceleration/dissociation/newton/spacing/fallback/half/window/installation/README.md)
describe Julia 1.12.6 and the precompiled environment. Use a clean
output directory. Archives include the observer records, replay
checkpoints, pinned parent inputs and ledgers. The unchanged aligned
and direct profiles are shared with the earlier archive. Their exact
agreement was checked before deduplication. All modified checkpoints
are for diagnosis only. Their configuration cannot identify the
process-local method replacements. Never use them for continuation.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
d=docs/verification/cloud-envelope
for dir in "$d" "$d/adaptive" "$d/matched"; do
    (cd "$dir" && shasum -a 256 -c archive.sha256)
    tar -xkf "$dir"/*.tar.xz -C "$work"
done
for m in aligned direct; do
    cp "$s/$m/bins-8/"step-*.h5 "$work/review245/$m/bins-8/"
done
python3 -B test/check_envelope_energy.py "$s" "$work/review245" "$work/energy" --trials fixed factored both
for table in steps spectra passive differences; do
    cmp "$work/energy/$table.csv" "$d/check/$table.csv"
done
python3 -B test/check_envelope_span.py "$work/to270" "$work/span" "$work/match270"
diff -r "$work/span" "$d/matched/check"
python3 -B -m unittest test_envelope_energy test_hot_retries test_thermal_retry test_native_surface_window
jl=(julia --startup-file=no -t1 --compiled-modules=strict --project="$Y")
"${jl[@]}" test/test_factored_isotope.jl
"${jl[@]}" test/neutral_increment.jl "$LIT" "$s" | cmp - "$work/review245/neutral.csv"
```

Repeat the integrations in fresh processes. Use the same checks with
`$new` in place of `$work/review245`, `$a` in place of `$work/to270`
and `$new/match270` in place of `$work/match270`. Expect new wall times
in cost.csv. Each solve uses one thread. The parent job timings can
include pauses to make room for comparison jobs.

```bash
new="$work/new-envelope"
mkdir "$new"
for m in aligned direct; do
    "${jl[@]}" test/envelope_energy.jl "$m" "$LIT" "$s/input" "$new/$m"
done
"${jl[@]}" test/reference_replay.jl "$LIT" "$s/input" "$new/fixed"
for m in factored both; do
    "${jl[@]}" test/factored_isotope.jl "$m" "$LIT" "$s/input" "$new/$m"
done
a="$new/to270"
mkdir "$a"
cp -R "$work/to270/window" "$a/"
for m in direct both; do
    "${jl[@]}" -e '
        include("test/factored_isotope.jl")
        @assert Base.isprecompiled(Base.PkgId(Titan))
        if ARGS[1]=="both"
            define_reference(;install=true)
            install_factored()
        else
            @assert ARGS[1]=="direct"
        end
        Base.invokelatest(refine_window,ARGS[2:end]...,244,270,45,[1];control=false,
                          final_only=true,radiation_budget=true,observe_step=record_gas)
    ' "$m" "$LIT" "$a/window" "$a/$m"
done
"${jl[@]}" -e '
    include("test/factored_isotope.jl")
    @assert Base.isprecompiled(Base.PkgId(Titan))
    lit,root,out,replay=ARGS
    refine_window(lit,root,out,244,248,45,[1];control=false,replay,
                  radiation_budget=true,observe_step=record_gas)
' "$LIT" "$a/window" "$new/match270" "$a/both"
```
