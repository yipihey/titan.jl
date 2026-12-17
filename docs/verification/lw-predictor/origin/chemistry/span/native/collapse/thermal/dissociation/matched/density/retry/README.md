# Run 88 and the cost of weak LW radiation

[Work per solve at step 108](returns.csv) · [Three replays](results.csv) · [Checkpoints and traces](retry.tar.xz)

## Which error matters?

Keep the native time estimator. It measures curvature in the log of
each group energy plus a common offset. Here the offset is 5% of
the local total radiation energy. The LW group is already far below
the dominant contribution. This test covers energy, not a separate
time estimate for flux.

| Step | Maximum LW time error | Largest time error | Shell and variable | Unshielded LW rate × dt |
| --- | ---: | ---: | --- | ---: |
| 108 | 5.72e-13 | 0.003459 | 5, density | 2.87e-10 |
| 109 | 1.67e-13 | 0.003557 | 7, density | 2.96e-10 |
| 114 | 6.41e-13 | 0.002155 | 30, density | 2.76e-10 |

The errors include the controller weights and division by its relative
tolerance of 0.005. The last column uses the maximum forward destruction
rate at the accepted endpoint with shielding set to unity, multiplied
by the accepted duration. This bounds the instantaneous direct rate
times dt at that state only. It cannot exclude an earlier pulse, energy
exchange or momentum transfer. See the [hot gas response](../README.md)
before changing any convergence criterion.

At 108, the group 3 energy or flux had the largest weighted residual
entering linear solves accounting for 3,921 of 5,359 GMRES iterations.
In 76 of 148 committed corrections only the LW update exceeded the
ordinary 1e-6 update tolerance. Neither count diagnoses matrix
conditioning or proves that a correction could be skipped.

Two rejected attempts consumed 3,824 iterations including their
midpoint solves. Each failed endpoint solve used 25 Newton iterations
with 23 Cauchy fallbacks. The first stalled in infrared energy in
shell 62 at about 1.016e-6. The second stalled in LW flux in shell 16
at 6.778e-7. Both exceeded the fallback residual cap of 5e-7.
At step 114 the corresponding rows were infrared energy in shell 61
and LW flux in shell 10.

## Shortening failed attempts

The experiment changes only the running replay process. Keep all
ordinary acceptance, convection, H₂, gas and time tests. After a failed
Newton search and a Cauchy fallback, the solver rebuilds the matrix.
Require two consecutive fallbacks with update sizes at or below the
existing Newton tolerance. For each, measure the positive decrease in
maximum weighted residual from the start of that iteration to its
committed trial, using the solver's own scales. If both endpoints
exceed the fallback cap, multiply the larger decrease by the remaining
iteration count. When that product is smaller than the remaining gap,
return failure and use the native retry path.

The screened version inspects only steps where the original convergence
code already measures this maximum. The broader version also measures
it on small fallbacks that fail the aggregate residual test. It preserves
the original test for accepting a solve. The difference matters on the
first failure at 108, where the aggregate norm was 3.42e-6 and the
screen was 2e-6.

| Step | Original GMRES | Screened | Broader | Accepted attempt alone | Rejections |
| --- | ---: | ---: | ---: | ---: | ---: |
| 108 | 5,359 | 4,267 | 3,133 | 1,535 | 2 |
| 109 | 820 | 820 | 820 | 820 | 0 |
| 114 | 4,458 | 2,151 | 2,151 | 1,051 | 2 |
| Total | 10,637 | 7,238 | 6,104 | 3,406 | 4 |

All six trials matched the original initial and final HDF5 datasets
and attributes, clocks, time error maxima, H₂ stage records, conservation
and radiation tables. At 108 the trace also matches every committed
correction up to each early exit and every time estimator peak. The
control trace used a snapshot taken earlier than the combined suite,
with the same inputs and checkpoint. The archived status supplies only
the zone count to a step replay.

This is a selected sample with two expensive steps and a neighboring
control. The 42.6% reduction measures linear iterations. Single timings
include compilation and unrelated machine load. The extrapolation
can miss later recovery, change the step sequence or cost extra retries.
Test it in observation mode over longer histories including successful
recoveries and bright radiation before any production change. Neither
this test nor matching a saved solution addresses the separate
[gas convergence issue](../checked/README.md).

## Reproduce

Use the [parent environment](../README.md) with one numerical thread,
a new temporary directory and M at f3655f905a305c94740e5b13b1698f3f278908e5.
Set d to the parent report directory. The Python audit needs h5diff.
The Julia probes also use the archived source from the matched run.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
here="$d/retry"
root=$(mktemp -d)
(cd "$here" && shasum -a 256 -c archive.sha256)
tar -xf "$here/retry.tar.xz" -C "$root"
r="$root/retry"
python3 -B test/check_stalled_retry.py "$r" | cmp - "$here/results.csv"
python3 -B test/check_native_retry_work.py --newton "$r/suite" "$r/trace" | cmp - "$here/returns.csv"

(cd "$d/.." && shasum -a 256 -c archive.sha256)
tar -xf "$d/../matched.tar.xz" -C "$root" matched/z71/source
cp -R "$root/matched/z71/source" "$r/suite/source"
out=$(mktemp -d)
ln -s "$r/suite" "$out/suite"
cp "$r/suite.sha256" "$out/"
j=(julia --startup-file=no -t1 --compiled-modules=existing --project="$M")
"${j[@]}" test/native_retry_trace.jl --newton "$r/suite" "$LIT" "$out/trace" 108
"${j[@]}" test/native_stalled_retry.jl --screened "$r/suite" "$LIT" "$out/candidate" 108 109 114
"${j[@]}" test/native_stalled_retry.jl "$r/suite" "$LIT" "$out/unfiltered" 108 109 114
python3 -B test/check_stalled_retry.py "$out" > "$out/results.csv"
cut -d, -f1-19 "$out/results.csv" | cmp - <(cut -d, -f1-19 "$here/results.csv")
```
