# Run 110 optical transport and timestep control

Group 2 (0.7551 to 11.2 eV) controls 100 of the 200 accepted steps
3542–3741. The [controlling shells](peaks.csv) span zones 162–169.
Outward optical depths are 0.000148–0.001171, Eddington factors
0.99686–0.99874 and band luminosities 14.0–26.3 solar luminosities.
This band carries substantial outward luminosity here. The Lyman–Werner
band is group 3.

At step 3741 the accepted 8915.55 s interval is comparable to the
10840 s light crossing of shell 162 and its 8578 s residence estimate
(volume times group energy density divided by outward face power).
This shell carries 25.89 of 98.46 solar luminosities in group 2.
The signed score is −0.92739. Linear evolution in energy would give
−0.01017 from the logarithm alone. The departure at the TR stage
contributes −0.91723. The score measures curvature, not endpoint error.

[Equal-time refinement](refinement.csv) from checkpoint 3740 reproduces
the archived state in one step. Halving once and again changes shell 162
energy by 2.69e-7 and 7.23e-8 in relative magnitude. The corresponding
outer face flux changes are 3.04e-7 and 8.51e-8. The maximum absolute
temperature differences across all zones are 0.00608 and 0.00151 K.
The changes decrease by roughly four under halving. A single interval
cannot bound long-term transport error or establish spatial convergence.
No tolerance changed.

The Explorer values for optical depth, Eddington factor and luminosity
come from Float32 frames. The script checks the logged energy against each
selected frame and the step 3741 band luminosity against both checkpoint
face fluxes. E is in erg/cm³, luminosity in solar units and clock in s.
Energy share uses the recorded controller offset of 5% of total energy.
Delta columns compare each refinement against the preceding row.
Wall and allocation totals include first-use compilation.

## Reproduction

Use the Run 110 directory B, verified literature directory LIT, solver
checkout QT at f441d875, Julia 1.12.6 and new output directories OUT and
REPORT. Run from the audit checkout.

```sh
export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --startup-file=no --compiled-modules=existing --project="$QT" \
  scripts/refine_cloud_step.jl "$LIT" "$B" "$OUT" 3741 1 2 4
mkdir "$REPORT"
d=docs/verification/graded-transfer/options/cloud209/branch/front/streaming
PYTHONPATH=scripts python3 -B "$d/streaming.py" "$B" "$OUT" "$REPORT"
python3 -B scripts/refinement_cost.py "$B" "$OUT" > "$REPORT/cost.csv"
```
