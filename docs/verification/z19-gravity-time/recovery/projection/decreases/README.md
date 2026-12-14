# Restricting excessive radiation decreases in the fallback solve

This [offline sequence](sequence.csv) reproduces Run 60 step 173
from 172, then advances independently to the same two-part time
as Run 60 step 193. It takes five TR-BDF2 steps with no halving
or backward Euler fallback. The warm-up is excluded throughout.
This comparison covers 69.55 simulated years of one cloud.

| Quantity | Run 60 | [Gas check](../repeats/window/README.md) | Gas check and selective refit |
|---|---:|---:|---:|
| Steps | 20 | 21 | 5 |
| GMRES iterations | 28,633 | 32,160 | 5,940 |
| H₂ transfers | 112 | 229 | 30 |
| Newton retries | 8 | 6 | 0 |
| Wall time in steps (s) | 1,194.22 | 1,503.20 | 252.72 |
| Absolute imbalance in ppm of H₂ escape | 11.07 | 0.123 | 0.314 |
| Escaping H₂ energy (10⁴⁴ erg) | 2.97734 | 2.97631 | 2.97634 |

These [totals](summary.csv) measure both different Newton searches
and different time grids. The ratio of 4.73 in elapsed wall time
is a single sample with one thread per process on a shared machine.
In a [fresh process](control.csv) the one-part control took 260.02 s
and reproduced all five checkpoints under `h5diff`, including the
controller, angular history and level populations. The original and
refitted search records matched exactly, as did the gas checks and
all profile comparisons. This establishes repeatability on this host.
The [cost file](cost.csv) includes a separate warm-up row. Its
peak process RSS includes compilation and trial instrumentation.

## Native solver and restart

The uninstrumented candidate at `c76d4fab` (science-projected-rescue)
started directly from Run 60 step 173. The [five checkpoints](candidate/native/verify.csv)
all matched the offline trial exactly. The [three steps repeated](candidate/restart/verify.csv)
after loading its own step 175 with fresh workspaces all matched again.
The [sequence](candidate/native/sequence.csv) has the same solver
counts and energy terms with one fewer transfer cache hit on the initial
step because the initial field must be recomputed. The cold run took
566.28 s inside the steps with [296.74 s of compilation](candidate/native/cost.csv).
Peak process RSS was 6.82 GB including compilation. This is a controlled
replay, separate from live Run 60.

### Candidate regression checks

At `78fbeaa7` the solver source still matches `c76d4fab`. All 12
checks in `test/test_projected_rescue.jl` passed. The smoke, workflow
and solver suites passed, including 12,584 solver assertions. The
two-step Eulerian run with 12 zones matched the original checkpoint
under `h5diff -q`. Run each suite with `bin/titan test SUITE`, one
Julia thread, single-threaded BLAS, existing compiled modules and -O2.

The production suite passed 395 of 399 checks. The four failures
and the reported directional derivative measurements agree with the
gravity-time control after excluding elapsed times.

| Test in test_production_gates.jl | Measurement | Requirement |
|---|---:|---:|
| 442 · cloud E₁ | 1.583485 × 10⁻⁶ | < 10⁻⁶ |
| 472 · cloud F₄ | 1.100438 × 10⁻⁴ | < 10⁻⁴ |
| 526 · ionization front rows needing a cancellation allowance | 2 | 4–5 |
| 532 · ionization front temperature, convection off, best spacing | 6.513001 × 10⁻⁹ | < 2 × 10⁻⁹ |

The third failure involves fewer rows needing the allowance. There
were no unexplained flagged rows. The other failures still require
independent derivative checks. No threshold was changed. This candidate
remains separate from the H₂ secant experiment and the managed run.

### Rejection control

A [further control](reject/summary.csv) rejected any stage failing
the gas check immediately and kept the original Newton directions.
It needed 34 steps, 42,788 GMRES iterations and 1,877.55 s. Its absolute
energy imbalance fell to 0.0433 ppm of H₂ escape. Its smaller steps and
four backward Euler fallbacks make this a different integration path.
Rejecting stages alone is costly.

Repeat with the variables below, the pinned candidate checkout P
and verification scripts from `3ef0fb27` or later. The source run
must remain on its original revision.

```sh
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$P" \
  scripts/cloud_candidate.jl "$TABLES" "$Z" "$pin" "$trial" "$OUT/candidate" 173 193 175
for step in 174 175 176 177 178
do
  h5diff -q "$trial/trial-$step.h5" "$OUT/candidate/native/trial-$step.h5"
done
python3 -B test/check_projection_window.py
```

## Mechanism and limits

At [six fallback sites](attempts.csv), three ordinary projected
directions passed. At the other three, all 12 damping trials failed.
The [refit](../energy/README.md) selects only radiation decreases
beyond the exact inverse branch of the positivity map. It retains
large positive changes. Refit the original linear model after adding
the offending entries to the penalty, keeping all physical equations.
New entries can violate the condition on each pass. The [observed
counts](restrictions.csv) were 25, 12 and 17 across 5, 3 and 4 passes.
All three refits passed a fresh nonlinear evaluation on the first
trial and repeated it identically. No residual tolerance changed.

The [refits](refits.csv) reduce weighted merit. This does not ensure
that the gas residual falls in the same iteration. At step 175 solve
11 its magnitude increased from 9.78e36 to 1.00e37 erg. Solve 12
closed the stage. All [accepted stages](checked.csv) satisfied the
additional gas test with peak local defect 5.16e−13 rounded up and
zero repeats. Escaping minus held H₂ energy was −9.3411e37 erg and
the total signed imbalance was −9.3378e37 erg.

## Sensitivity at matched time

The [profiles](fields.csv) show a maximum absolute temperature
difference of 0.00851 K and maximum fractional density difference
of 1.355e−4. The H₂ fraction differs by at most 2.944e−5 in absolute
units. The largest absolute group 3 energy difference is 5.201e−24
erg cm⁻³, **1.59% of that group's reference peak**. The largest
[outgoing IR intensity difference](directions.csv) is 1.118e−4 of
the bath in the stored ray units. The small temperature difference
alone cannot establish accuracy. Timestep subdivision, checks at
other stages of collapse and production tests remain necessary.

## Halving the time intervals

The [ten-step run](parts-2/summary.csv) reached all five prescribed
times in 452.22 s with 10,564 GMRES iterations, 50 H₂ transfers and
no retries. Its [largest accepted gas defect](parts-2/checked.csv)
was 1.26 × 10⁻¹³ of the cell acoustic energy. Across the interval the
sum of absolute energy imbalances was 0.293 ppm of escaped line energy.
One of three [projected searches](parts-2/attempts.csv) needed a
[second fit](parts-2/refits.csv). The penalty set grew over two
rounds to include eight radiation entries.

At the [final common time](parts-2/shared.csv), the largest change
in temperature over all shells was 0.001458 K, in shell 2. The maximum
density difference divided by the coarse peak was 7.65 × 10⁻⁶.
The corresponding Lyman–Werner energy ratio was much larger at
0.01576. Its largest absolute change was 5.24 × 10⁻²⁴ erg cm⁻³ in
shell 4. These are differences between two calculations, with no
assumption that the finer grid in time is exact.

The first [midpoint](lw-midpoint.csv) happens to be the exact clock of
native step 175 after two backward Euler steps. One half-step of the
projected TR-BDF2 trial differs there by 93.47% of the reference
Lyman–Werner energy peak. The maximum gap is in zone 1, at
4.0972e−21 erg cm⁻³. The two paths use different integrators.
For the [first full interval](lw-first.csv) compare the two projected
paths alone. The corresponding difference between one step and two
half steps is 0.481% of the one-step peak at that later clock.

For Titan's forward dissociation term the shielding factor is at most
one. Multiplying the larger midpoint energy by the unshielded band
coefficient gives 2.4972e−17 s⁻¹ per molecule as an instantaneous
upper bound. The two half-step path gives 1.6309e−18 s⁻¹ there.
These numbers do not constrain the reverse reaction, changes at
unobserved times or the error of other radiation groups. A large
relative change in this low-energy group should be tracked even when
the forward rate is tiny.

## Quarter-step targets

The [finest trajectory](parts-4/summary.csv) required 38 steps to
reach the 20 prescribed quarter-step times. One rejected Newton solve
at step 182 required halving. The controller also proposed steps short
of later targets. All accepted steps used TR-BDF2. The [actual
sequence](parts-4/sequence.csv) matters for interpreting this comparison.

At the last of the five shared clocks the [half versus quarter
comparison](parts-4/successive.csv) gives a maximum temperature gap
of 0.000197 K and density gap of 2.43 × 10⁻⁶ of the half-step peak.
Both decreased. The Lyman–Werner gap stayed at 1.52% of the half-step
peak. Its energy has no demonstrated relative convergence here.
The smaller gas differences and the reduction in absolute energy
imbalance to 0.147 ppm of line escape do not resolve this uncertainty.

## Reproduce

Use the [parent interval](../README.md) and solver environment. Set
OUT to a workspace containing the verified Run 60 prefix through 193.
Use one thread in Julia and numerical libraries.

```bash
set -eo pipefail
p=docs/verification/z19-gravity-time/recovery/projection/decreases
pin="$OUT/through193/prefix.sha256"
trial="$OUT/decpj"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/cloud_projection_trial.jl "$TABLES" "$Z" "$pin" "$trial" --decrease-window 173 193
python3 -B scripts/compare_projection_window.py "$Z" "$OUT/through193" "$trial" 173 193 "$OUT/dec-report"
for name in sequence material search restrictions decreases decreases.csv.rows radiation
do
  cmp "$trial/$name.csv" "$p/$name.csv"
done
for name in attempts refits checked fields angular directions samples
do
  cmp "$OUT/dec-report/$name.csv" "$p/$name.csv"
done
python3 -B test/check_projection_window.py
python3 -B test/check_energy_probe.py
```

For the time refinement use only the accepted clock sequence from
the trial. Start every path from the same native step 172. The
one-part control must reproduce every coarse checkpoint under
`h5diff`. The finer paths have independent controller histories.
Check each step, retry counter and compensated clock against its
checkpoint. Compare the full radial profiles at all five shared
times in `shared.csv`. The reference comparison in `fields.csv`
always uses Run 60 step 193.

```bash
series="$OUT/dec-series"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/cloud_projection_trial.jl "$TABLES" "$Z" "$pin" "$series" --decrease-series 173 193 "$trial/sequence.csv"
for parts in 1 2 4
do
  extra=()
  if [ "$parts" = 4 ]; then extra=(--intermediate "$series/bins-2"); fi
  python3 -B scripts/compare_projection_window.py "$Z" "$OUT/through193" "$series/bins-$parts" \
    173 193 "$OUT/report-$parts" --refine "$trial" "$parts" "${extra[@]}"
done
for name in search material restrictions decreases decreases.csv.rows radiation
do
  cmp "$series/bins-1/$name.csv" "$p/$name.csv"
done
python3 -B scripts/lw_budget.py --pair "$Z/ck/ck_000000175.h5" "$series/bins-2/trial-174.h5" | cmp - "$p/lw-midpoint.csv"
python3 -B scripts/lw_budget.py --pair "$trial/trial-174.h5" "$series/bins-2/trial-175.h5" | cmp - "$p/lw-first.csv"
```

To isolate the gas acceptance decision, run `--native-retry 173 193`
instead of `--decrease-window 173 193` with a separate output path.
This uses the original Newton and GMRES implementation. Failure of
the gas check after line closure returns a failed stage immediately.
The existing controller can try a fresh endpoint Jacobian, halve the
step or use its usual backward Euler fallback. The admission log
counts rejected stages separately from timestep halvings.
