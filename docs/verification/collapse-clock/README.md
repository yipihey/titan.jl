# Collapse clock during H₂ dissociation

Run 106 continues the [graded 101-shell cloud](../molecular-core/README.md)
on solver 471c4992. This audit covers 75 consecutive steps and two
single-step refinement experiments. The replays do not feed back into
the live run.

The [later surface audit](formation/README.md) checks whether the
protostar criterion at step 574 coincides with a settled core.

## Why the timestep falls

From 400 through 474, the [accepted duration](history.csv) falls by a
factor of 24.1 while the local gas free-fall time √(3π/(32Gρ)) falls
by 22.1. Each step spans 4.23–4.90% of that endpoint time. The controller
uses the curvature of log density at the initial, TR and final states.
The [reconstructed peak](clock.csv) was in shell 1 on 60 steps and
shell 2 on the other 15. Each had unit weight. These timescales explain
why the timestep decreases during this phase. They do not by themselves
establish the absolute collapse rate or justify relaxing time accuracy.

The density in shell 1 exceeds that in shell 2 by at most 1.39e−7
fractionally. Their temperature difference stays below 6.1e−6 K in
magnitude. This checks a single-cell excursion only.

## Temporary return to molecular gas

At fixed temperature, compression favors molecules. Heating favors
dissociation. In an ideal neutral H and H₂ mixture the equilibrium
condition is K(T)/n = 2(1−x)²/x with x the fraction of hydrogen nuclei
in H₂. We calculate K from the RACPPK levels using the independent
partition sum in `cloud_dissociation.py`. We use n = 0.75ρ/m_H and
ignore ionization, HD, nonideal corrections and transport in this
diagnostic. The simulation retains its full network.

The equilibrium estimate and saved abundance reach a local minimum at
448 and a local maximum at 469. While temperature rises from 2118 K
(450) to 2173 K (460), K increases more slowly than n. The signed
change of the molecular fraction follows the change of K/n in the
opposite direction. From 448 to 474 the absolute difference between
the ideal and evolved fractions stays below 2.46e−5. This comparison
explains the trend conditional on the computed temperature and density.
It cannot establish that the thermal history itself is accurate.

## Testing the 2500 K transition

The original controller starts reducing the error weight in some
innermost cells at 2500 K using column, speed and enclosed mass tests.
Those proxies do not demonstrate hydrostatic equilibrium. At step 488
the central temperature crossed this threshold and the peak moved
from shell 1 to 18. The [unweighted central density estimate](budget.csv)
is 0.83576, about 0.82% above the recorded 0.82893. Both are below the
1.2 acceptance limit. The central estimate checks a single term. Other
unweighted fields could also have changed the maximum.

For each step we required an exact restart from the preceding checkpoint
and an identical full state at the original endpoint. We advanced the
same interval again with two and four bins. The [474](474/resolution.csv)
and [488](488/resolution.csv) records compare each solution with the
preceding resolution across all shells. The density and temperature
metrics are relative, the molecular fraction metric absolute.

| Step | Comparison | Max density | Max temperature | Max H₂ fraction |
|---:|---|---:|---:|---:|
| 474 | 2 vs 1 | 4.03e−5 | 5.71e−6 | 3.23e−6 |
| 474 | 4 vs 2 | 1.02e−5 | 1.43e−6 | 8.06e−7 |
| 488 | 2 vs 1 | 4.41e−5 | 5.47e−6 | 3.77e−6 |
| 488 | 4 vs 2 | 1.12e−5 | 1.39e−6 | 9.65e−7 |

The differences shrink by roughly four on halving the duration. This
supports second-order behavior locally. Neither test measures accumulated
trajectory error or validates the weighting rule in later stellar phases.
No accuracy or physics setting changed.

### Central tracer and energy

Integrate the first shell's H₂ mass tracer with weights 1/√2 and
1−1/√2 on the TR and BDF evaluations. Use the solver's graded face
reconstruction and remove the dilution from changing cell mass.
For the original step 488, chemistry contributes −0.003399 and net
advection −0.000153 to the central fraction. Convective mixing and
the convective heat flux vanish on this face. The tracer closure
residual is −5.89e−10 in fraction units. For four bins it grows to
−1.56e−7, about 4.4e−5 of the actual change. The integrated energy
imbalance also grows from 9.98e32 to 8.24e34 erg, about 1.57e−7 of
the escaping H₂ energy in the four-bin case. This warrants a nonlinear
tolerance check before drawing conclusions from smaller differences.

### Reproduction

The Julia driver now preserves two-part clocks for free steps. Step 474
spans 441756.5040448205 s. Subtracting only the rounded epochs gives
441756.5 s. The analysis compares each actual duration, target and
checkpoint with the compensated clock. It also verifies controller
counts. CSV excerpts here retain only the relevant solver and error rows.
The first timed solve includes Julia compilation. Use the live solver
record for wall times.

With Julia 1.12.6 and the original runtime, let SOURCE point to solver
471c4992, F to Run 106 and TABLES to the H₂ data directory. Use an
existing output directory with fresh destinations for the replays.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 scripts/audit_molecular_core.py "$F" 400 474 "$OUT/history.csv"
python3 scripts/collapse_clock.py "$F" "$OUT/history.csv" "$TABLES" > "$OUT/clock.csv"
for k in 488 474; do
  julia --project="$SOURCE" --startup-file=no --compiled-modules=existing \
    scripts/refine_cloud_step.jl "$TABLES" "$F" "$OUT/$k" "$k" 1 2 4 --convection
  python3 scripts/refinement_cost.py "$F" "$OUT/$k" > "$OUT/$k/cost.csv"
done
python3 scripts/graded_timestep.py "$F" "$OUT/474" "$OUT/488" > "$OUT/budget.csv"
julia --project=. test/test_refinement_clock.jl
python3 test/test_collapse_clock.py
python3 test/test_cloud_prefix.py
```

The recorded pair shared one Julia process and table load, with 488
first. Separate invocations include compilation again. Replays use
fresh workspaces at each resolution.

[Paired Newton and H₂ tolerance checks](tolerance/README.md) repeat the step 488 quarter steps to separate the central tracer and global energy residuals.

[The shell energy audit](ledger/README.md) traces the largest gas residuals to the massive outer envelope and tests the precision of the equation of state.
