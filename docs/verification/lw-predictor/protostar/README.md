# Can weaker LW tolerances remove a protostellar retry?

The [stage and refinement study](exchange/README.md) tests the same
diagonal update in all shells, including a separate test for IR. It
checks the angular moments and distinguishes residual size from
the remaining precision of the energy density.

[Chemistry and heating](thermal.csv) · [Newton solves](solves.csv) · [Gas tests](gas.csv) · [Timestep terms](errors.csv) · [Matched times](check/times.csv) · [Profiles](check/profiles.csv) · [Group budgets](check/groups.csv) · [Replay archive](lw426.tar.xz)

## What to control

Keep the current timestep and gas tolerances. Relative accuracy in a
weak UV band is useful insofar as it limits errors in molecular abundance,
gas energy, force and transported radiation. A safe experiment would
first compare a cheaper predicted field against a corrected field on
the **same** stage. Check the reaction change integrated over the
stage against the H₂ abundance scale, the change in heating times stage
duration against the shell acoustic energy, and the impulse change
against the local sound speed. Retain the separate gas, positivity,
transport and total energy checks. Keep the full solve if the estimates
are unavailable or exceed the remaining error budget. Validate accumulated
exposure and escaping flux against refined histories including UV onset.
There is no new threshold or age switch in this test.

At the [cold step 126](../../pressure-precision/growth/acceleration/stages/history/README.md)
the LW timestep term was already negligible. Here the radiation is
chemically weak under the current shielding model and thermally stiff.

## Perturbing Run 93 steps 411–426

On the 101-shell trajectory use each saved endpoint for its own step
duration Δt. The Julia probe changes group 3 energy and flux together
at fixed gas, preserving the reduced flux. The independent Python
check reconstructs the outward inclusive H₂ column, shielding and
photodissociation coefficient. These instantaneous exposures are
neither integrated dissociation fractions nor numerical error estimates.

* The largest shielded forward rate per molecule times Δt was
  1.766 × 10⁻⁸ in shell 10 at step 425. Every snapshot has 15 shells
  outside the documented 10–10,000 K shielding range. Within range
  the maximum was 2.390 × 10⁻¹⁶. The peak unshielded exposure reached
  4.854 × 10⁸. The shielding geometry for internally generated photons
  remains an open physical question.
* A relative perturbation of 10⁻⁶ at step 425 changes the sum of
  absolute group heating differences times Δt divided by cₛ² by
  7.865 in shell 1, with cₛ² = (5/3) P/ρ. Doubling the field
  identifies continuum absorption as the dominant contribution.
  The small perturbation gives a maximum impulse change of
  6.315 × 10⁻¹⁷ in adjacent sound-speed units. A frozen response
  omits material relaxation and gives no required tolerance by itself.

## Original solver at step 426

The traced replay reproduces the input and output HDF5 datasets,
solver decisions, work counts, line, radiation and conservation records.
The accepted normalized timestep estimate peaks at 0.09154 in IR
(shell 32). LW peaks at 7.575 × 10⁻¹² in shell 15. The larger
proposal never reached that estimator.

| Stage | Newton calls | GMRES iterations | LW row largest at input | Failed gas tests |
|---|---:|---:|---:|---:|
| Rejected trapezoid | 25 | 103 | 98 | 25 |
| Accepted trapezoid | 6 | 24 | 16 | 4 |
| Accepted BDF | 2 | 16 | 0 | 0 |

All 33 Newton calls converged. LW never exceeded the update or
weighted residual tolerance alone. The largest input row does not
explain the conditioning of the linear system. Of the 29 failed gas
checks, 25 have evaluated correction profiles and four have only
the original failed profile. The four remaining calls passed without
a correction. The trace cannot distinguish the early exits of the
correction. All 150 failing shell samples use the gas equation directly.
Removing the LW equation residual at fixed fields changes none of those
decisions. This diagnostic leaves physical LW exchange in the gas row.
The sum of gas and all radiation residuals on these samples is at most
1.21 × 10⁻⁹ of the gas tolerance. Checking only the sum would miss
the partition error.

## Same elapsed time with the existing solver changes

Start both experiments from checkpoint 425 with unchanged configuration,
tables, tolerances and physics. The candidate includes compensated
continuum exchange and extends the existing diagonal correction to
separate gas rows failing the same energy test. The free proposal
targets the two-word clock at 427. The split experiment also targets
the intermediate clock at 426. These are offline diagnostics.

| Over 88.6884018882 s | Original | Candidate split | Candidate free |
|---|---:|---:|---:|
| Accepted steps | 2 | 2 | 1 |
| Rejected attempts | 1 | 0 | 0 |
| Linear iterations including retries | 190 | 52 | 29 |
| H₂ transfers | 10 | 11 | 6 |
| Max final absolute ΔT (K) | — | 6.58 × 10⁻¹¹ | 2.88 × 10⁻⁵ |
| Max final absolute H₂ fraction change | — | 5.22 × 10⁻¹⁵ | 8.47 × 10⁻⁹ |
| Max LW energy difference / original peak | — | 5.07 × 10⁻¹⁵ | 1.28 × 10⁻⁹ |
| Max IR flux difference / original peak | — | 6.01 × 10⁻¹⁵ | 0.0111 |
| Worst shell radiation residual / stored radiation | 24.74 | 28.54 | 58.48 |

The split run starts with a cap at 44.3442 s. The original paid 103
iterations for the rejected proposal before reaching this duration.
Comparing just the two retained attempts gives 87 versus 52 iterations.
The free replay is the test of whether the candidate can take the
original proposal. Cold compilation and differing transfer counts
preclude a wall-time speedup claim from these short runs.

The IR discrepancy at physical face 31 follows the change in step size
here. The radiation metric sums absolute duration-weighted residuals
over both stages and all groups in each shell, divided by the total
stored radiation energy there. It is a measure of equation closure,
not an estimate of fractional state error. The largest value in the
free trial occurs in shell 9 with group 4 contributing most. Its
increase and the IR schedule sensitivity warrant refinement before
adopting the larger steps. None of these results calls for reducing
the precision of LW.

## Reproduction

Run from the verification checkout with Python 3.11+, HDF5 tools
and a fresh `work` directory. The archive contains two overlapping
slices from Run 93 with pinned digests, the original trace, endpoint
probes and the two replays. The original trace requires just the shell
count in status.toml. The archived solver source fragments authenticate
the observer hooks. None of these directories is a continuation target.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
d=docs/verification/lw-predictor/protostar
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/lw426.tar.xz" -C "$work"
s="$work/late"
python3 -B -m unittest test_thermal_retry
python3 -B test/check_native_lw_competition.py "$s" "$work/probe" --report-extrapolation | cmp - "$d/thermal.csv"
python3 -B test/check_native_retry_work.py --newton "$s" "$work/trace" | cmp - "$d/solves.csv"
python3 -B test/check_lw_gas_retry.py "$s" "$work/trace" | cmp - "$d/gas.csv"
cmp "$work/trace/errors.csv" "$d/errors.csv"
python3 -B test/check_lw_retry_window.py "$work" "$work/check"
diff -r "$work/check" "$d/check"
```

To regenerate with Julia 1.12.6, set `J` to the original solver
`5cca66b4375fc5eb9ce5d0da346754240602c9fc`, `X` to
`5e6046298d7b60e85b9d2466c9f4f2c6ae90726e` and `LIT` to the
verified molecular tables. Use the archived manifest and precompile
both projects first. Compare the regenerated records with the same
checks above. Wall time and allocation counts can vary.

```bash
fresh="$work/fresh"
mkdir "$fresh"
cp -R "$work/pair" "$work/late" "$fresh/"
j=(julia --startup-file=no -t1 --compiled-modules=existing --project="$J")
"${j[@]}" -O1 test/native_lw_competition.jl "$LIT" "$s" "$s/pin/prefix.sha256" "$fresh/probe" 411 426
"${j[@]}" test/thermal_retry_trace.jl "$s" "$LIT" "$fresh/trace" 426
for name in candidate split; do
    julia --startup-file=no -t1 --compiled-modules=strict --project="$X" -e '
        include("test/native_surface_window.jl")
        lit,root,out,name=ARGS
        refine_window(lit,root,out,425,427,45,[1];control=false,final_only=(name=="candidate"),radiation_budget=true)
    ' "$LIT" "$work/pair" "$fresh/$name" "$name"
done
python3 -B test/check_native_lw_competition.py "$s" "$fresh/probe" --report-extrapolation | cmp - "$d/thermal.csv"
python3 -B test/check_native_retry_work.py --newton "$s" "$fresh/trace" | cmp - "$d/solves.csv"
python3 -B test/check_lw_gas_retry.py "$s" "$fresh/trace" | cmp - "$d/gas.csv"
cmp "$fresh/trace/errors.csv" "$d/errors.csv"
python3 -B test/check_lw_retry_window.py "$fresh" "$fresh/check"
diff -r "$fresh/check" "$d/check"
```
