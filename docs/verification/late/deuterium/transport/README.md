# Conservation of the isotope flux and Newton acceptance

The [solver implementation and restart checks](solver/README.md)
reproduce the archived stages and measure the cost of the new option.

[Whole intervals](summary.csv) · [Direct Newton measurements](decisions.csv) ·
[Profile differences](profiles.csv) · [Initial states](inputs.csv) ·
[Source data](joint.tar.xz)

**Test the bounded joint reconstruction with the underflow guard alone
before considering production use.** On the historical burning grid
the combination preserves the donor's baryon sum, keeps all 19 isotope
faces within their adjacent cell values, and resolves two large
accepted isotope errors. It costs more linear iterations and does
not establish time convergence.

Every row below advances the same 63,737.661441429984 s with compatible
gravity work. Each runs from the same stored step 2637, without any
state repair. The D column is the signed discrepancy divided by net D
destroyed, expressed as a fraction. The helium-3 column sums absolute
inventory gaps per step. All the trials used the original Newton and
time error thresholds and recorded no rejections.

| Steps | Reconstruction and projection | Peak absolute change in mass fraction | D gap / destroyed | Gross ³He gap (mol) | GMRES |
| ---: | --- | ---: | ---: | ---: | ---: |
| 15 | Original | 3.36e−8 | +0.206 | 1.47e15 | 431 |
| 15 | Bounded separately | 3.03e−8 | −1.15e−7 | 1.25e15 | 440 |
| 15 | Joint, original projection | 5.56e−17 or less | −1.23e−7 | 1.55e21 | 502 |
| 15 | Joint, guard only | 5.56e−17 or less | −1.12e−7 | 1.59e15 | 566 |
| 32 | Original | 3.36e−8 | +0.170 | 2.71e15 | 806 |
| 32 | Bounded separately | 3.03e−8 | −1.44e−7 | 2.49e15 | 802 |
| 32 | Joint, original projection | 5.56e−17 or less | −1.40e−7 | 5.09e17 | 973 |
| 32 | Joint, guard only | 5.56e−17 or less | −1.24e−7 | 3.02e15 | 1,046 |

The corresponding file labels are `gravity` and `finer` for original
transport, `bounded` for independent isotopes, `balanced` and `refined`
for joint transport, and `guard` and `guardfine` for joint transport
with only the underflow projection. The labels distinguish the two
processes for coarse and fine schedules. The column `n` counts targets,
so n = 8 took 15 steps. The [parent](../README.md) describes the
target clocks. All joint runs leave the chemical species and radiation
reconstruction unchanged.

### Limits and performance

Across 32 steps, the joint guard trial required 283 Newton iterations
versus 261 originally. Recorded warm solver time was 132.90 s versus
89.85 s, peak process memory 3.00 versus 2.99 GiB and cumulative
allocations 6.66 versus 3.62 GiB. These are single measurements with
other jobs running. Cumulative allocations include temporary arrays,
and process peaks include compilation. The diagnostic implementation
allocates a new face matrix per residual evaluation. Reuse this
storage in the solver workspace before judging production cost.

Switching the projection in the joint 32-step run moved the endpoint
temperature by less than 5e−8 K everywhere. Going from 16 to 32 steps
with the guard alone changed shell 2 by 89,295 K. Even a nearly
unchanged temperature at a fixed resolution can hide errors in the
composition. The gross proton discrepancy in the guard trial remains
1.32e22 mol over 32 steps. Check this alongside inherited mass drift,
test a refined spatial grid and examine convergence through a longer
burning interval before adopting the changes. The underflow-only
variant also needs tests at depletion and negative BDF histories.

## Why the original solve passed

I instrumented the active set and the actual convergence test for
deuterium in shell 27 on substep 13 of the [15-step replay](../README.md).
All three replays from substep 12 reproduced their respective stored
TR and BDF states exactly with a fresh workspace.

* The original face reconstruction produced a negative D abundance.
  The active set held this unknown fixed in all four Newton iterations
  of both stages. The first-stage residual was +5.8174e19 mol/s.
  Dividing by its Jacobian scale gave 9.4315e−4. Multiplying by the
  abundance weight of 6.2706e−10 gave 5.9141e−13. The maximum allowed
  was 1e−5. Closing the residual by changing storage alone would have
  required removing more D than the cell contained. Simply reducing the timestep tolerance
  cannot make that face physically admissible.
* Both bounded reconstructions kept the D equation active through
  the eight Newton iterations. The unweighted first-stage residual
  divided by its Jacobian scale fell below 8e−19. The first-stage
  integrated error was 1.639e23 mol in the original case. It was
  2.410e7 mol for independent bounded isotopes and 6.284e6 mol for
  the joint reconstruction. The incoming states differ between trials
  because each method operated throughout its own trajectory.

The trace entries labelled `predict` are sampled after GMRES and before
the second active-set check. The entries labelled `solve` are sampled
after the correction is mapped to positive coordinates. The solver
can discard a reused preconditioner and repeat a prediction. The
`accept` rows contain the final residual, updated weight, maximum
weighted residual across all equations and actual acceptance limit.
The [analysis](../../../../../test/check_balanced_faces.py) checks each
accepted row against a fresh assembly on the original saved states.

## Preserving mass carried by the isotopes

With molar abundances Yᵢ and nuclear mass numbers Aᵢ, the quantity
Σ AᵢYᵢ should equal unity. Independent scalar limiting can change this
sum at a face. Renormalizing every cell could conceal pre-existing
drift and would change the solution.

The [joint reconstruction](../../../../../test/balanced_faces.jl)
first computes the bounded donor-to-face change of each isotope.
Sum the positive changes weighted by Aᵢ to get P, and the magnitudes
of the negative changes to get N. Reduce the larger set of changes
by multiplying it by min(P,N)/max(P,N). When either sum is zero use
the donor. Every result lies between the donor and its bounded
scalar face. By construction total gains equal total losses. The
method retains a linear profile with constant total abundance and
preserves a non-unit donor sum if the donor was already inaccurate.
It couples the isotope derivatives. At a switch the implementation
follows the selected branch. It leaves chemistry, reaction rates,
mixing, density flux, gravity and all solver tolerances unchanged.

`increment` is the signed maximum-magnitude difference between the
face sum and the donor sum, evaluated with wide arithmetic. `gross_g`
sums the absolute mass passed across each interior face times this
absolute discrepancy over both stages. Mass can cross several faces.
This quantity measures local transport inconsistency and cannot be
interpreted as a global gain or loss. The `worst_face`, `worst_cell`
and `end_cell` columns compare to unity and include inherited errors.
The initial input already differs by 9.014e−8 in shell 18. The
historical massive-star state differs by 1.760e−6 in shell 20.
The largest discrepancy in ten archived Run 98 samples through step
969 is 6.635e−14. The latter are before appreciable nuclear burning.
These are distinct diagnostic histories.

## Helium-3 and the active set

There is a second failure when the solver couples the face reconstructions.
In the 15-step joint solve, three first-stage rows in shell 32 at
substeps 8, 10 and 11 account for +1.551e21 mol of the +1.552e21 mol
helium-3 discrepancy. The D check alone would miss this.

[Substep 11](helium.csv) tests the projection rule independently.
Both trials start from the **same** saved end of substep 10 with
the joint method and the same proposed timestep. The original replay
reproduces the stored intermediate and final states. The other trial
retains the underflow guard and positivity map, and removes both
applications of the extended active-set rule to nuclear isotopes
above the underflow guard. The mask for radiation and chemical species,
the residual weights, convergence thresholds and all equations stay
unchanged. In particular the test does not relax the error tolerance.

| Shell 32, stage 1 | Original projection | Guard only |
| --- | ---: | ---: |
| Updated helium-3 (mol/g) | 9.462726e−11 | 9.454998e−11 |
| Masked at acceptance | Yes | No |
| Residual (mol/s) | 2.092e17 | 4.101e10 |
| Weighted TR contribution (mol) | 5.892e20 | 1.155e14 |
| Newton iterations, both stages | 8 | 9 |

The original scaled residual of 7.787e−10 was already below the
acceptance limit of 1e−5 before abundance weighting. This differs
from the D case. Even removing that weight would not alone force
an accurate update here. Releasing the projection allows the
nonlinear corrections to move the isotope. Summed across both stages
and all 100 shells, the absolute helium-3 residual falls from
5.893e20 to 2.55e15 mol. The D residual increases slightly from
3.83e16 to 3.88e16 mol. The local replay does not identify which
other simultaneously released isotopes may contribute.

### Scope and units

The [isotope ledger](isotopes.csv) integrates the network at the two
solver quadrature points, subtracts signed production and boundary
inflow from the change in storage, and reports the signed sum and the
sum of absolute whole-step gaps in mol. It uses extended precision
for storage and subtraction. Each stored output field is rounded
to binary64 separately. The gross totals can still cancel residuals
between shells. The raw shell residuals in the active-set checks
instead use the solver's binary64 arithmetic before summation. The
mass discrepancy in the summary is in grams. Nuclear heat and total
energy discrepancies are in erg.

All states in this study are historical verification replays on the
same fixed 100-shell grid. The [parent limitations](../README.md#scope)
apply, including lack of stored H₂ level populations. The original
solver and production inputs are unchanged. These runtime overrides
are absent from saved settings. Keep their files out of production
continuations.

## Reproduce

Start from the verification checkout containing `5fad0361` with the [parent environment](../README.md#reproduction)
including Python 3.12.7 and h5dump. The following Bash block checks the
archived data, reads the archived Run 98 and historical inputs and
rebuilds six tables. The `joint.tar.xz` archive includes both stages
of each new solve, the two single-step replay traces for helium-3,
the extra TR and BDF states for the isolated guard replay, the three
D traces, reaction and gravitational ledgers, and solver cost logs.
The [cross-species tests](../../../../../test/test_balanced_faces.jl)
include automatic derivatives checked against centered differences
away from the branch boundaries. The numerical thresholds in the
tests are floating-point checks only and do not affect the solver.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
a=docs/verification/late/deuterium
l=docs/verification/infrared-recovery/cloud/transfer/precision/ledger
d="$a/transport"
for f in "$a" "$l" "$d"; do (cd "$f" && shasum -a 256 -c inputs.sha256); done
w=$(mktemp -d)
tar -xJf "$a/states.tar.xz" -C "$w"
tar -xJf "$a/budgets.tar.xz" -C "$w"
tar -xJf "$l/run98.tar.xz" -C "$w" sample
tar -xJf "$l/surface969.tar.xz" -C "$w"
tar -xJf "$d/joint.tar.xz" -C "$w"
python3 -B test/check_balanced_faces.py "$w" "$w/analysis"
for table in decisions summary profiles inputs isotopes helium; do cmp "$d/$table.csv" "$w/analysis/$table.csv"; done
```

To regenerate the trials instead, use a **fresh** w directory. Repeat
the preceding block through extraction of `surface969.tar.xz`, stopping
before extracting `joint.tar.xz`. Set D to the clean solver tree at
`dba3c264a4d4c0e5c55654fb2b81c0bcdd3013af`. This sequence uses one Julia
thread and one BLAS thread per process. Solver comparisons assume the
same Julia 1.12.6, Apple silicon and dependency environment. Compilation,
timings and allocations can vary.

```bash
export JULIA_NUM_THREADS=1 JULIA_CPU_THREADS=1 JULIA_NUM_GC_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --project="$D" --startup-file=no -t1 -e 'using Titan'
jl=(julia --project="$D" --startup-file=no --compiled-modules=existing -t1)
"${jl[@]}" test/test_balanced_faces.jl
"${jl[@]}" -e 'using Titan; println(join(Int.(Titan.Composition.AA)," "))' >"$w/masses.txt"
"${jl[@]}" test/trial_burning_inventory.jl balanced deuterium "$w/balanced" 1 2 4 8
"${jl[@]}" test/trial_burning_inventory.jl balanced deuterium "$w/refined" 16 32
"${jl[@]}" test/trial_burning_inventory.jl guard deuterium "$w/guard" 1 2 4 8
"${jl[@]}" test/trial_burning_inventory.jl guard deuterium "$w/guardfine" 16 32
mkdir "$w/wide"
for mode in gravity finer bounded; do
    cp -R "$w/$mode" "$w/wide/"
done
"${jl[@]}" test/check_burning_inventory.jl --species deuterium "$w/wide" gravity finer bounded
for mode in gravity finer bounded; do
    for name in "$mode.csv" "$mode-faces.csv"; do cmp "$w/$name" "$w/wide/$name"; done
    cp "$w/wide/$mode-species.csv" "$w/"
done
"${jl[@]}" test/check_burning_inventory.jl --species deuterium "$w" balanced refined guard guardfine
"${jl[@]}" test/burning_deuterium_rows.jl deuterium "$w/balanced" 8 "$w/balanced-rows.csv"
"${jl[@]}" test/burning_deuterium_rows.jl deuterium "$w/balanced" 8 "$w/helium.csv" 3
for mode in gravity bounded balanced; do
    "${jl[@]}" test/trace_burning_mask.jl "$w" "$mode" "$w/$mode-mask.csv"
done
for mode in helium guard; do
    "${jl[@]}" test/trace_burning_mask.jl "$w" balanced "$w/$mode-mask.csv" "$mode"
done
"${jl[@]}" test/burning_deuterium_rows.jl --guard "$w" "$w/guard-rows.csv"
"${jl[@]}" test/burning_face_sums.jl "$w" "$w/guards.csv" guard guardfine
"${jl[@]}" test/burning_face_sums.jl "$w" "$w/old.csv" gravity finer bounded
"${jl[@]}" test/burning_face_sums.jl "$w" "$w/new.csv" balanced refined
python3 -B test/check_balanced_faces.py "$w" "$w/analysis"
for table in decisions summary profiles inputs isotopes helium; do cmp "$d/$table.csv" "$w/analysis/$table.csv"; done
```
