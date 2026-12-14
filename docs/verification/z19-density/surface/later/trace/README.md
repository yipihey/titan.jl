# A positive radiation group can fail the midpoint equation

Run 57, step 260 has the largest reported [local radiation
ratio](../radiation_budget.csv). Shell 14, group 5 (24.5874 to
54.4178 eV) accounts for 98.9% of the absolute continuum residual
across the entire mesh. The problem occurs during the first
TR-BDF2 stage. It is separate from the H₂ lines and the time-dependent
group 1 IR transfer. The replay changes no physics or archived state.

## Check the residual before interpreting it

The [control and tolerance trials](totals.csv) start separately from
the original checkpoints at 259, 311 and 327. Each ends at the same
two-part clock as its reference. The control reproduces every
checkpoint field. Each trial changes only the local Newton tolerance
and caps the step at the saved duration. At 328 that cap bypasses
one rejected proposal in the original, so the iteration counts are
not a speed comparison.

For each accepted stage we saved the Newton rows at the final
successful solve with the held H₂ field. We compared them to the
zero-increment snapshot used to publish the radiation ledger. All
10,800 energy rows agree exactly (nine intervals, two stages, 100
shells and six groups). A second reconstruction without the held
line term reproduces all 3,600 control continuum rows individually.
This tests where those lines enter the discrete equations. It does
not validate the opacity or rate coefficients.

| Step | Absolute continuum residual at 10⁻⁶ (erg) | At 10⁻⁸ (erg) | Largest fractional T change across shells |
|---:|---:|---:|---:|
| 260 | 1.078e41 | 1.077e41 | 8.31e−14 |
| 312 | 5.194e39 | 4.384e39 | 1.22e−13 |
| 328 | 1.163e40 | 1.159e40 | 1.61e−13 |

In [stages.csv](stages.csv), tr is Newton's maximum weighted residual
over **all** equations. max_merit uses only group energy rows. Each
row contributes its absolute residual divided by its scale and
multiplied by its weight. The iteration refers to the last coupled
solve within that stage. The [peak table](peaks.csv) follows the same
control shell and group at both stages, even when the maximum moves.
Power is in erg s⁻¹, mass in g, energy density in erg cm⁻³, coefficient
in cm³ g⁻¹ s⁻¹ and specific absorption and emission in erg g⁻¹ s⁻¹.

## Why tightening Newton does little here

The TR endpoint in that group is 2.54e−15 erg cm⁻³. The active
set constrains the update. Its weight is 4.50e−7 because the weight
falls with the group's endpoint energy below 10⁻¹⁰ of the zone
total. The weighted contribution is only 9.42e−9. At tolerance
10⁻⁸ the energy becomes 1.00e−20 and the weight becomes 1.78e−12.
The residual power remains 4.06e37 erg s⁻¹.

On this fixed grid, vary just the endpoint energy density E in
storage and absorption, holding transport, emission, work, opacity,
other groups and the gas fixed. For residual power R and stage
duration d the slope is

    S = V/d + θ Δm c κ_E
    E_required = E − R/S
    R_at_zero = R − S E

The midpoint uses θ = 1/2. A positive R_at_zero leaves no nonnegative
solution **with those other terms frozen**. Group 5 starts at
6.72e−8 erg cm⁻³. The midpoint cannot fall below half of this value.
The required endpoint is −5.13e−9 erg cm⁻³. The final BDF stage
has a positive root near 4.71e−9. This local calculation excludes
group 1, which has separate precision and angular history terms.
It does not prove nonexistence of a fully coupled root.

Multiply each power by the same integration weight as in the ledger,
d(1+B) for TR and d for BDF. In the [control comparison](thermal.csv)
we divide the sum of magnitudes by Δm cₛ² at the quadrature point,
the energy scale used by the H₂ coupling check. The largest TR
fraction is **14.0%** at 260. The positive excess at zero alone
accounts for nearly all of it. The largest TR fractions at 312 and
328 are 0.051% and 0.069%. The excess at zero vanishes in those
peak shells. The maximum sum of absolute frozen corrections over
groups 2–6 relative to total stage energy density in a shell is
below 2e−14 in both of the latter controls. Their large dimensional
residuals have a different interpretation in a stiff exchange.

The [energy partition](partition.csv) explains how the global check
can miss a defect in a group. In thermalized shells Titan solves a
combined thermal equation. Undoing the combination at 260 gives
+1.0678544e41 erg in radiation and −1.0678540e41 erg in gas.
The overall imbalance is +6.9955e37 erg, of which +6.9916e37 erg
comes from the temporal gravity term. The separate H₂ escaping
minus held term is +1.0202e32 erg. None of these is a direct
estimate of the error in the temperature or emergent spectrum.

## Shorten the step

The [independent subdivision](ref260/summary.csv) uses the original
solver at the original tolerance. All three integrations cover
3,714.1661 s. The global imbalance continues to decrease. The
absolute continuum residual drops 79-fold with two steps, then
increases by 13% with four. The [central temperatures](ref260/resolution.csv)
show a substantially smaller successive change.

| Steps | Central T (K) | Global imbalance (erg) | Absolute continuum residual (erg) |
|---:|---:|---:|---:|
| 1 | 40099.903 | 6.996e37 | 1.078e41 |
| 2 | 40101.439 | 1.806e37 | 1.371e39 |
| 4 | 40101.828 | 4.631e36 | 1.544e39 |

## Can the stepper detect the problem before accepting a step?

An [offline trial](retry.csv) checks each converged TR midpoint
before accepting the angular history. It sums positive R_at_zero
over non-IR groups in each shell, applies the TR quadrature weight
and divides by Δm cₛ². If any fraction exceeds the configured
time accuracy target of 0.005, the trial uses the existing rollback
and halving path. This compares an integrated excess with a local
thermal scale. The Newton tolerance instead tests a scaled algebraic
residual. Using the time target for this comparison is a hypothesis,
not a derived bound on truncation error.

Each interval starts from its own original checkpoint. We chose the
four largest local ratios, then 312 and 328 for comparison. The
original step duration caps each replay. The first two columns of
[retry.csv](retry.csv) give the reference step and the independent
comparison that matched the retry's full physical state, including
the angular history and H₂ populations. The local columns give the
temperature, outer face velocity and leading group's energy density
for the affected shell at one, two and four manual subdivisions.

| Step | Largest initial fraction | Accepted steps | Absolute continuum residual before → after (erg) |
|---:|---:|---:|---:|
| 252 | 0.265% | 1 | 2.197e39 → unchanged |
| 260 | 14.004% | 2 | 1.078e41 → 1.371e39 |
| 261 | 3.426% | 2 | 2.361e40 → 1.776e39 |
| 262 | 0.261% | 1 | 4.933e39 → unchanged |
| 312 | 8.81e−25% | 1 | 5.194e39 → unchanged |
| 328 | 4.58e−43% | 1 | 1.163e40 → unchanged |

These fractions use only the frozen positive excess. The earlier
thermal comparison uses the gross residual from every group. At
260 the temperature of shell 14 falls by 0.726 K from one step to
two and another 0.175 K from two to four. At 261 the corresponding
changes are −0.359 K and −0.086 K. The four-step absolute residual
is larger than the two-step value in both intervals.

The cost of retrying is material. Including the discarded attempt,
GMRES iterations rose from 64 to 131 at 260 and from 66 to 122 at
261. The [step 261 refinement](ref261/summary.csv) tests the same
region a second time. The solver counts the trial rejections under
Newton failures because the hook reuses that exit. The trial records
the trigger separately in attempts.csv. Eight accepted substeps
is a work limit for this experiment. Reaching it before the target
or falling back to backward Euler invalidates the comparison.

Keep the trial separate from production. The frozen calculation is
local, other terms can respond, and even the smaller positive excesses
require scrutiny. The two retries do not form a continuous solution.
Their endpoints cannot replace archived checkpoints. A production
decision needs a continuous branch, independent time and space
refinement and separate accounting of accuracy rejections.

The [continuous comparison](window/README.md) now follows one retry
trajectory and three controls from checkpoint 259 to the same time.
It reproduces the retry after restart and finds a larger IR flux
difference despite smaller central temperature and density differences.

## Reproduction

Use the [parent instructions](../README.md) for Julia 1.12.6,
solver 900a318f, molecular tables and the verified prefix through
328 in `$p`. The solver hooks require the exact source hashes and
run in separate processes. The trial checkpoint configuration
describes the original model. Never use a trial or stage as a
restart. Use a fresh output directory `$t`.

```bash
f=docs/verification/z19-density/surface/later/trace
for pair in control:1 tenth:0.1 hundredth:0.01
do
  "${j[@]}" scripts/cloud_radiation_trace.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$t/${pair%:*}" "${pair#*:}" 312 260 328
done
for k in 260 312 328
do
  h5diff -q "$RUN/ck/ck_000000$k.h5" "$t/control/$k/bins-1.h5"
done
"${j[@]}" scripts/cloud_ledger_rows.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$t/control" "$t/ledger" 260 312 328
python3 -B scripts/cloud_ledger_balance.py "$t/ledger" "$p" | cmp - "$f/partition.csv"
python3 -B test/check_radiation_trace.py "$t" "$p/radiation_budget.csv" "$t/ledger" "$t/report" 260 312 328
for name in stages totals thermal peaks
do
  cmp "$t/report/$name.csv" "$f/$name.csv"
done
for k in 260 261
do
  "${j[@]}" scripts/refine_cloud_step.jl "$TABLES" "$RUN" "$t/ref$k" "$k" 1 2 4 --radiation
  python3 -B test/check_refined_radiation.py "$t/ref$k" "$p" | cmp - "$f/ref$k/summary.csv"
done
"${j[@]}" scripts/cloud_stage_retry.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$t/retry" 260 261 262 252 312 328
python3 -B test/check_stage_retry.py "$t" "$p" "$RUN" 252 260 261 262 312 328 | cmp - "$f/retry.csv"
node test/explorer_continuum.cjs "${BASE}?run=run57" "$p/radiation_budget.csv"
```

The explorer link parameter `view=continuum` opens the radiation
history at the first saved maximum of the local ratio. The peak
selector also finds the largest mesh gross residual. The phone
and desktop checks compare 2,624 exported quantities per display
to the original solver records and test the zero-energy case.
