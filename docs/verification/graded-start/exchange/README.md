# Independent equilibrium and sensitivity checks for HD

## Reference using bound molecular levels

For the dilute, ideal gas equilibrium of D + H₂ ⇌ HD + H, define
Q = n(HD)n(H) / [n(D)n(H₂)]. The translational factor is
[(m_HD m_H)/(m_D m_H₂)]^(3/2). The atomic electronic degeneracies
cancel in the ground-state approximation. The atomic nuclear spin
factor g_H/g_D is 2/3 when the molecular partition functions include
nuclear spin weights. Multiply those factors by Z_HD/Z_H₂ and by
exp[(D₀_HD − D₀_H₂)/(k_B T)]. We use Titan's atomic masses,
neglect the molecular binding mass defect, and hold the Titan
dissociation energies fixed to isolate the partition factors.

The five pairs of bound-state sums are from Tables 6 and 7 of
[Zúñiga et al. (2021)](https://pmc.ncbi.nlm.nih.gov/articles/PMC8543445/),
columns present-bl. The [2024 correction](https://doi.org/10.1021/acs.jpca.4c04212)
fixes rotational multiplicities in the equations and leaves numerical
results unchanged. These are equilibrium sums with thermal spin
populations. Quasi-bound levels, nonideal free energy, departures
from LTE and radiation are outside this reference. The table is a
diagnostic at five temperatures, never a high-temperature extrapolation.

The [comparison](partition.csv) evaluates the same abundance ratio four
ways. The three-body column uses the shared partition factor currently
in Titan and assumes inactive density guards. The neutral column uses
k54/k55. The charged column eliminates D⁺ and H⁺ between charge exchange
and molecular exchange to give (k50/k51)(k52/k53). Compatibility of
all three paths is a separate requirement from agreement with the
dilute reference. See the [closed-cycle analysis](../cycle.md).

At 2,000 K the reference gives 2.173, compared with 1.231 for
three-body balance, 3.920 for neutral exchange and 1.942 for the
charged pair. In particular, forcing neutral exchange to match the
existing three-body ratio would still underestimate this reference
by 43%. A rate-only substitution is inadequate as a physical repair.

The [state sum, free-energy and cooling checks](spectrum.md) extend
this comparison to the gas energy and the early Run 106 trajectory.

## Initial perturbation

The [closed neutral calculation](stationary.md) instead compares
stationary compositions and relaxation times at identical temperature
and conserved inventories. It tests whether the molecular recovery
requires the circulating current.

The [fixed-bath calculation](clock.csv) isolates the reaction
D + H₂ ⇌ HD + H at the beginning of each interval. Holding H and H₂
fixed, with other reactions absent, f = n(HD)/(n(D)+n(HD)) obeys
df/dt = a(1−f) − bf, with a = k54 n(H₂) and b = k55 n(H).
The equilibrium fraction is a/(a+b) and relaxation time is 1/(a+b).
The trial replaces k55 as described below. The table records the
centre and the shell of largest absolute change in equilibrium
fraction, once each. H and H2 are number densities in cm⁻³.
ratio is the archived step duration divided by the trial relaxation
time. This is a timescale of an isolated reaction, not a timestep
bound for the coupled implicit solver.

At the centre before step 530, f = 0.83165 and the original isolated
target is 0.83174. Changing the coefficient moves the target to
0.53793 with a relaxation time of 8.54e−9 s. An instantaneous switch
therefore imposes a large perturbation on a very short clock.

For the trial bath, mid and final solve the two TR-BDF2 stages
analytically and exact is the exponential solution at the endpoint.
The min_ columns repeat this calculation at Titan's minimum timestep.
For z = Δt/(trial relaxation time), the trapezoidal stage multiplies
the deviation from equilibrium by (1−γz/2)/(1+γz/2), where γ = 2−√2.
This factor approaches −1 while the exact deviation decays to zero.
At step 599 in shell 19 the unconstrained intermediate value is
−0.0728 even at the minimum timestep. The exact endpoint is positive
at 0.2903. These are analytic results for the isolated reaction.
They do not imply a negative abundance in an accepted solver state.

## Isolated reverse-rate experiment

Each trial starts from an unmodified Run 106 checkpoint. For this
process only, the neutral HD + H reverse coefficient is k54 divided
by the three-body ratio. The D⁺ reaction, atomic guards, forward fit,
EOS, time controller and solver tolerances remain as archived.
This tests removing a single inconsistency in the neutral cycle.
The charged cycle remains unconstrained. An abrupt rate change can
cause rapid initial equilibration, so these trials cannot predict
the cost or state of a cloud evolved from the beginning with new rates.
No trial is a restart for the continuous calculation.

In the [attempt records](attempts.csv), all three reverse-rate trials
failed at dt_min = 10⁻⁴ s. They advanced no physical time. The dt_used
column is the solver return value and on these failures records the
last attempted duration. Only advanced_s credits a successful step.

All unchanged controls reproduced the corresponding archived state
exactly, with zero rejections. Their Newton and GMRES counts matched
the original solver history. Each fresh workspace performed one extra
transfer compared with the live process, which recorded one reuse of
the previous endpoint field per step. Times include first-call costs.
Reproduction checks use the two checkpoint hashes, not elapsed time.
For resource accounting, exclude step 281 of the separate 137-shell
run from wall-time benchmarks. It includes the scheduling pauses while
the second core was assigned to these experiments.

| Step | Archived Δt (s) | Trial Newton rejections | Trial error rejections | Trial GMRES iterations | Trial H₂ transfers |
| --- | ---: | ---: | ---: | ---: | ---: |
| 438 | 2,063,283 | 0 | 16 | 746 | 82 |
| 530 | 45,274 | 0 | 14 | 366 | 66 |
| 599 | 3,045 | 1 | 12 | 584 | 72 |

The GMRES and transfer counters accumulate across attempts. niters
describes the terminal solve. Most rejections came from the time
accuracy test after nonlinear convergence. The trials did not record
the controlling variable on each rejection, so the fixed-bath check
does not identify that variable. No thermal or efficiency comparison
at equal physical time can be made from the failed steps. A future
comparison should evolve each consistent prescription from a common
early state before exchange becomes stiff, with the full chemistry
and controller active.

Use the same 471c4992 solver and inputs as the [ledger check](../../collapse-clock/ledger/README.md).
Run each variant as a separate process and use new output directories.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --startup-file=no --project="$SOURCE" --compiled-modules=existing \
  scripts/hd_partition_check.jl > "$OUT/partition.csv"
julia --startup-file=no --project="$SOURCE" --compiled-modules=existing \
  scripts/hd_exchange_clock.jl "$TABLES" "$F" "$OUT/clock.csv" 530 599 438
for label in reverse control; do
  julia --startup-file=no --project="$SOURCE" --compiled-modules=existing \
    scripts/graded_cycle_replay.jl "$label" "$TABLES" "$F" "$OUT/$label" 530 599 438
done
python3 -B scripts/graded_cycle_replay.py "$OUT/control" "$OUT/reverse" \
  --attempts > "$OUT/attempts.csv"
python3 -B test/test_graded_cycle.py
```

If the trial reached one or more archived endpoints, compare with
`python3 -B scripts/graded_cycle_replay.py "$OUT/control" "$OUT/reverse"`.
The script excludes unmatched intervals and rejects an empty comparison.
The control must reproduce the full archived state. For a matched
pair the output gives the largest absolute difference in each field
and the first shell attaining it. Relative changes use the control
denominator. Index zero indicates a scalar. Positive changes mean
the trial exceeds the control. The first solve includes compilation.
The allocation counter measures cumulative bytes allocated during
advance_step!, not peak resident memory.
