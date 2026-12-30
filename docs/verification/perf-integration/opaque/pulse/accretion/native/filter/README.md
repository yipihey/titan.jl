# Step growth during the shell 124 heating pulse

Research branch science-cloud209-filter at 42fe42a0 isolates the curvature
input of the upstream 82ab0736 H211b filter on top of the 9dabf9be screened
solver. The nonlinear contraction input is set to zero for this experiment.
It replaces the iteration-count growth rules and updates the existing
controller history. The step acceptance tests, physical caps, line solver
and rejection retries remain unchanged. This tests only the growth policy.
The contraction estimator and other upstream solver changes remain untested
here.

Both paths start at the [same step 5703](../README.md) with the same first
proposal and reach the same two-part clock after 161000 s. Each uses
one CPU alongside Run 110. Relative differences use the 31-step temporal
reference. The runs took place separately and host load varied.

| [Path](comparison.csv) | Steps | Accuracy retries | H₂ transfers | GMRES | Solver s | H₂ in shell 124 | Optical flux at face 125 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Screened baseline | 8 | 7 | 67 | 1180 | 795 | −0.335% | −0.100% |
| Filter (pulse) | 8 | 4 | 52 | 900 | 622 | −0.358% | −0.107% |
| Hold after retry | 8 | 3 | 47 | 821 | 581 | −0.497% | −0.151% |
| Fourfold tighter tolerance | 12 | 1 | 53 | 799 | 611 | −0.146% | −0.043% |

The filter saves 21.8% of the measured solver time versus the baseline.
On [steps 5704–5711](solver.csv) every other first proposal still fails
the [temperature curvature test](step_errors.csv). This leaves less
reason to adopt it than its speedup alone would suggest. The tighter
control was more accurate and had comparable cost here. The short test
does not establish the best policy across a full shock crossing.

## Reproduction

Use the [native setup](../README.md), including the previously generated
controls in OUT, and run these commands from the 42fe42a0 checkout with
82ab0736 in its Git history. The standalone tests compare the simplified
proposal to the pinned upstream formula for 960 combinations of error,
history, step ratio and retry flags.

    julia --project=. --startup-file=no test/test_filter_replay.jl
    bin/titan branch "$PARENT" --h2-opaque-core --out "$OUT/pulse" --existing-cache --h2-tables "$LIT" --every 1 --snap 1 --steps 60 --until 136594583828000 --wall 4500

Regenerate the comparison in the analysis checkout using the stored
screened control, refinement trials and hold replay.

    PYTHONPATH=scripts python3 -B docs/verification/perf-integration/opaque/pulse/accretion/native/refine.py "$OUT" "$OUT/comparison.csv" --hold --trial "$OUT/pulse"
