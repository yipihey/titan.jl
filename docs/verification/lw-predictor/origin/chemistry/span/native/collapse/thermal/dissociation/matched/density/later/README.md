# Can the original time proposal be accepted?

The [time refinement study](../refined/README.md) checks the full
proposal against two, four and eight equal steps.

[Results](results.csv) · [Inputs, checkpoints and outputs](later.tar.xz) · [Solver integration](../integrated/README.md)

The first experiment selected steps 108, 109 and 114. This check takes
two different expensive steps much later in Run 88, on the same 101-shell
grid. Each test starts independently from the original checkpoint with
the original step controller. It enables `solver.precond_lw` in the
integrated solver at fe3be015, which also includes the gas energy check.
No initial state array, opacity, source term or tolerance changes.

## Same physical interval

Cap the first proposal at the original accepted duration. The endpoint
comparisons use both parts of the time and every shell. The GMRES counts
in this table exclude work on rejected proposals.

| Step | GMRES original → new | Newton original → new | Max temperature gap (K) | Max absolute H₂ fraction gap | Max LW energy gap / original peak |
| --- | ---: | ---: | ---: | ---: | ---: |
| 150 | 1,566 → 34 | 51 → 12 | 9.29e-11 | 6.94e-16 | 0.944% |
| 151 | 1,194 → 32 | 39 → 11 | 6.57e-11 | 1.53e-16 | 0.238% |

The maximum relative density gap is below 1e-13. The step error
estimates agree within 2.3e-12. These comparisons measure sensitivity
to the solver change. They cannot establish radiation accuracy.

## Same proposed duration

Allow the controller to advance from the saved proposal without a cap.
At 150 the repeated solve matches the entire capped endpoint HDF5 file
under h5diff. This warm step took 10.66 s compared with 65.24 s for the
original. The first integrated call took 318.18 s including compilation.

At 151 the original solver rejected twice, spending 4,422 linear
iterations on those attempts. The integrated solver accepted the full
proposal immediately. The two endpoints now differ in time. The last
four columns of the results table are deliberately blank for this case.

| Step 151 | Run 88 | New solver |
| --- | ---: | ---: |
| Accepted duration (s) | 606,359,110 | 2,425,436,441 |
| Total GMRES iterations | 5,616 | 50 |
| H₂ transfers | 15 | 9 |
| Step time (s) | 233.10 | 18.80 |
| Normalized time error estimate | 0.00503 | 0.0871 |

The change in accepted duration follows from the solver. No controller
setting was relaxed. Machine load, compilation and rejected attempts
make these timings specific to these tests. These are diagnostic
replays outside the continuous cloud calculation.

In results.csv, accepted and newton count only successful attempts.
Coupling is the largest recorded H₂ relative or thermal mismatch over
the two accepted stages. Imbalance is the absolute ratio of the global
energy residual to the boundary flux work. LW exposure is the peak
endpoint forward rate evaluated with unit shielding times the interval.
Even the full proposal gives only 2.25e-9. This endpoint diagnostic
cannot exclude an earlier pulse, weak net chemistry in stiff equilibrium,
or a significant heating error. See the [hot gas sensitivity](../README.md).

## Reproduce

Use the [integration environment](../integrated/README.md) and set d
to the parent directory of this report. Use a fresh root for extraction.

```bash
here="$d/later"
(cd "$here" && shasum -a 256 -c archive.sha256)
tar -xf "$here/later.tar.xz" -C "$root"
src="$root/later/source151"
(cd "$src" && shasum -a 256 -c ../source151.sha256)
audit=(python3 -B test/check_later_cloud_steps.py "$src")
"${audit[@]}" "$root/later/runs" | cmp - "$here/results.csv"

work=$(mktemp -d)
julia --startup-file=no -t1 --compiled-modules=existing --project="$W" \
    test/angle_cloud_step.jl "$src" "$LIT" "$work/runs" 150 151 free-151 free-150
"${audit[@]}" "$work/runs"
```

The source directory contains the selected Run 88 records and their
provenance. Use the pinned Git revisions for source code. New wall times
will differ.
