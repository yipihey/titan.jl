# Coupled atomic line correction through the molecular front

**The correction restores agreement between direct and inferred radiation
exchange in shells 19–21.** On four quarter steps the integrated absolute
radiation residual dropped by a factor of 67 million. The same shell
still limits the timestep. Overall energy conservation at this resolution
changed little. Runtime gains vary with the number of Newton iterations.

[Paired costs and errors](totals.csv) · [Profile changes](changes.csv) ·
[Step limits](limits.csv) · [Refinement](differences.csv) ·
[Shell energies](shells.csv) · [Radiation groups](groups.csv) ·
[Measurements](samples.tar.xz) · [Checksums](checksums.sha256)

## Scope

Each pair starts at Run 102 checkpoint 1651 on the 101-shell mesh.
The control is the [verified original replay](../../../README.md). The
trial uses the same solver revision, inputs, physical interval of
37,718.54034459014 s and tolerances. The control takes the original
full step without a cap. The experimental full step has a cap equal
to that original proposal. On the finer schedules each pair uses the
same subdivisions. Both clock words match at every paired stage.
These short replays are separate from the ongoing simulation.

| Steps | Gross residual, original → trial (erg) | Peak shell ratio, original → trial | Newton | GMRES | H₂ transfers |
|---|---:|---:|---:|---:|---:|
| 1 | 1.174 × 10³⁸ → 1.367 × 10³¹ | 0.135 → 2.53 × 10⁻⁸ | 15 → 10 | 94 → 66 | 6 → 6 |
| 2 | 3.429 × 10³⁸ → 9.335 × 10³⁰ | 0.192 → 1.15 × 10⁻⁸ | 20 → 18 | 126 → 112 | 11 → 11 |
| 4 | 7.847 × 10³⁸ → 1.170 × 10³¹ | 0.314 → 7.66 × 10⁻⁹ | 32 → 32 | 204 → 191 | 21 → 21 |

The gross residual sums absolute group energy residuals over all
shells with TR-BDF2 stage weights. The peak ratio uses each shell's
step integral divided by its final stored radiation energy. Group 3
contributed the most at each trial's peak shell. The entire trial
residual was at most 1.84 × 10⁻¹⁰ of the escaping H₂ energy. This
comparison gives a scale for the discrepancy. Assessing the effect on
photodissociation requires the rate itself.

In shell 20 the original four-step direct gain was −6.564 × 10³⁷ erg.
The trial gave −3.43345 × 10³⁵ erg by both direct exchange and
transport, with signed difference 1.05 × 10²⁷ erg. Shell 19 now cools
and shell 21 heats on all three schedules. Across both stages of all
seven trial steps the largest absolute temperature difference from
control was 1.15 × 10⁻¹⁰ K or less. The maximum difference in hydrogen
fraction bound in H₂ was 3.02 × 10⁻¹⁴. The maximum absolute difference
in *integrated* escaping H₂ energy relative to the corresponding control
was 3.45 × 10⁻¹⁴ or less. The largest temperature differences under
time refinement were 0.081696 and 0.020303 K, both in shell 24.
These results leave the spatial resolution of the front open.

The sum of absolute whole-step energy imbalances on four steps was
1.1954 × 10³⁵ erg in both calculations to five significant figures.
Analytical cancellation between gas and radiation in a combined energy
row explains why a better individual exchange rate need not improve
this separate conservation measure.

## Experimental implementation

The process-local test changes the pinned rate calculation and the
timing of the guarded correction together. It leaves all production
sources and live runs intact.

1. Evaluate direct atomic emission and absorption in groups 1 and 2
   with two-word arithmetic, retaining the original populations and
   physical derivatives. These are the groups isolated by the
   [rounding experiment](../../README.md). No group is removed.
2. Apply the stored direct derivative to the stage energy remainder
   after the population cache lookup. This avoids extra atom solves.
   At fixed populations the single-photon rate is linear. The reverse
   two-photon rate is quadratic. The approximation omits a term
   proportional to the square of the remainder, relative to the reverse
   term by the square of the fractional remainder for positive energy.
   The [direct product experiment](../README.md) includes this square.
   The relative argument requires care at zero or subnormal energy.
3. After the mandatory gas check, attempt one more guarded group
   correction when the existing Newton step check is available. The
   original relative step budget, gas test, full residual merit,
   convection admissibility and H₂ refresh all remain in force.
   All 56 recorded thermal attempts, including mandatory ones, passed.
   There were no rejected timesteps. Control runs did not record
   separate thermal attempt counters.

The two half steps took 67.79 s in the control and 63.43 s in the
trial. Four quarter steps took 115.71 and 117.08 s. Total Julia
allocations on those four steps were 1.207 and 1.214 GB. Whole-process
peak resident memory including compilation was 7.16 and 6.54 GB. The
first step includes roughly 400 seconds of compilation in each process
and brief pauses for verification. The one-thread measurements share a
laptop with other workloads. A general runtime benefit remains unproven.

A fresh Julia process reassembled all seven radiation budgets exactly.
The independent check also compares the paired stage profiles with
energy and density remainders, controller maxima, angular IR boundary,
held H₂ losses, mechanical work and energy storage. These checks cover
the saved segment. The trial changes methods in memory. Its checkpoints
still describe the original solver and require the trial code to resume.
See the [restart and solver comparison](restart/README.md) for the
separate, opt-in implementation. All trial data stay separate from the
continuous track.

## Reproduce

Use the verification checkout and the [control setup](../../../README.md#reproduce)
to obtain the original `$w/r102`, `$w/trial`, solver B and `$LIT`.
Keep the one-thread environment and the original Julia optimization level.
Choose fresh directories for every trial.

```sh
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/controller/refinement/exchange/precision/coupled
(cd "$d" && shasum -a 256 -c checksums.sha256)
julia --project="$B" --startup-file=no --compiled-modules=existing -t1 \
  test/formation_line_trial.jl "$LIT" "$w/r102" "$w/coupled" 1652
julia --project="$B" --startup-file=no --compiled-modules=existing -t1 \
  test/measure_formation_line_trial.jl "$LIT" "$w/r102" "$w/coupled" "$w/measured" "$w/trial"
PYTHONPATH=scripts:test python3 -B test/check_formation_line_trial.py \
  "$w/r102" "$w/trial" "$w/coupled" "$w/measured" "$w/comparison"
for f in changes differences groups limits shells; do cmp "$d/$f.csv" "$w/comparison/$f.csv"; done
```

Timing and memory columns in totals.csv vary across runs. For an
archive-only check extract samples.tar.xz and the matching local
states.tar.xz into the control work directory in place of the two
Julia commands. The latter has SHA-256
`b86e48a241e9e0cc620abbba9da70c520977b69de09d7b6f655eecf03972b7cc`.
This keeps the 14 intermediate HDF5 files out of Git. The control
and experimental archives both use the name states.tar.xz in their
own directories. Verify each against its respective checksum.
