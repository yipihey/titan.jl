# Gas energy during shell 120 dissociation

The [integrals](integrals.csv) cover step 4916 on schedules of 1, 2,
4 and 8 steps. Gas energy here is m(e − e₀), where e₀ is the initial
specific energy of shell 120, common to all substeps. Subtracting
e₀ times the mass row also removes the same reference energy from
advection. Positive terms heat the shell. All integrals are in erg.

The captured held H₂ field reproduces the exact final residual vector
at each TR-BDF2 stage. Subtracting the six radiation rows from the
combined energy row recovers the gas residual. The two stage weights
are (1+B)γ Δt and C₂ Δt. Density and internal-energy storage include
the saved density remainder. Rebuilding the old state from each
stage reproduces the solver's endpoint specific energy exactly. The
weighted storage sum agrees with the direct final product within
6.05e23 erg on a scale of 2.71e39 erg.

| Contribution | Eight steps minus one (erg) |
|---|---:|
| Gas energy increment | −7.64e36 |
| Infrared exchange | −1.07e37 |
| Convection | +1.48e36 |
| Optical exchange | +1.18e36 |
| Viscous heating | +5.02e35 |
| Compression | −4.55e35 |
| Advection | +2.62e35 |
| Explicit H₂ line term | −1.36e32 |

The IR contribution explains the direction and scale of the drift.
It may respond to changing gas conditions. This decomposition does
not isolate the cause. Group contributions combine continuum and
grouped line exchange. The explicit H₂ term is the separately held
line loss. The residual column is measured directly. The rest column
collects unseparated terms by difference, including kinetic and
gravity corrections, nuclear terms and neutrinos. The next comparison
should resolve IR storage, streaming and material exchange separately.

## Reproduction

Use the [refinement study](../README.md) environment and reproduce
its grid directory first. The integration checks both endpoint
abundances and temperatures against that independent tracer replay.

```sh
f="$e/refinement/energy"
julia --project="$QT" --startup-file=no --compiled-modules=existing "$f/stages.jl" "$LIT" "$B" "$OUT/grid/energy" 4
PYTHONPATH=scripts python3 -B "$f/integrate.py" "$OUT/grid/energy"
```

The [infrared face audit](ir/README.md) repeats the test in the next
shell and separates outgoing ray power from the matching correction.
