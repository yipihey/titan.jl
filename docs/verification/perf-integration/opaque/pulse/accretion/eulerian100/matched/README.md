# Coupled IR flux matching in the cold precursor

The experimental solver on science-ir-match at 513e1db7 transfers the
entire remaining difference between the blended lab flux and angular
power to the outgoing hemisphere. The original solver assigned a fraction
of that difference a second time. Both retain the moment equation, angular
storage correction, gravity work and H₂ coupling. Fully tied faces still
use the angular constraint. The [fixed-gas tests](../frozen/README.md)
motivate this experiment.

## Results and scope

Both trajectories start at step 7200 of the screened calculation
9dabf9be. HDF5 state, controller and metadata compare equal. Configuration
and boundary files match byte for byte. The starting state already has
shell 133 at 14.99 K and contains angular history from fractional matching.
These are diagnostic continuations, separate from Run 110.

| [Work and energy](budget.csv) | Fractional | Full |
|---|---:|---:|
| Elapsed seconds | 61143.318 | 61142.826 |
| Accepted steps | 48 | 53 |
| Accuracy retries | 13 | 5 |
| Newton retries | 0 | 0 |
| H₂ transfers | 213 | 190 |
| Minimum step (s) | 2.522 | 2.567 |
| Sum of absolute energy defects / sum of absolute flux work | 8.34e−6 | 1.07e−5 |

The experimental solver rejected the first proposal five times and
then recovered without further retries. The original solver took its
first small step much later, at 7215, and retried again at 7243 and
7245. See [original checks](base_errors.csv) and [trial checks](full_errors.csv).
The starting pulse persists. No second cascade appeared in the trial
before its target. Fewer transfers and more accepted steps do not
establish a wall speedup. Several original steps included long process
pauses. Exclude step 7250 of the screened archive from later timing
comparisons as well. Run 110 continued throughout.

The [target](endpoint.csv) at 136594683331331 s is bracketed by
original steps 7247 and 7248. The latter is 0.492 s later. No temporal
interpolation is used. At the target shell 129 is 4642.0 K versus
4652.9 K in both bracketing samples, with IR optical depth 1.202
versus 1.231. Shell 133 still cools to 5.225 K versus 5.194 K.
The surface masses agree within 1.2e−8 solar masses. This does not
resolve the cold precursor or validate either shock structure.
Reported relative energy imbalance stays below 2.3e−20 in both
histories. The defect relative to flux work increases by 29%.
The signed difference between held and escaped H₂ energy is about
−1.29e−7 of escaped energy in the trial. The [profiles](profiles.csv)
use the conventions of the [gravity trial](../interval/README.md)
and add group 1 energy density in shell 130 and incoming IR luminosity
at shells 130 and 132. The analysis cross-checks Explorer frames for
each accepted step against the checkpoints and solver clocks.

## Restart and timestep refinement

The target checkpoint at 7253 reloaded exactly. A fresh process
starting at 7251 also reproduced the complete /state at 7252 exactly,
including the angular histories. We subdivided that same 5398.326 s
step into one, two and four equal parts and followed each with the
same [2.52225 s probe](probe.csv). Each partition reached identical
two-part clocks before and after the probe. None retried. Changes in
shell 131 IR energy density ranged from −5.08e−8 to −4.94e−8 erg/cm³
(about −3e−7 relative). The large positive response seen in the
[original short-step test](../precursor/angular_split.csv) did not recur.
That earlier test used a different starting state and is not an
identical-state control.

Across all shells, the [peak absolute differences](refinement.csv)
before the probe decreased from 0.000450 to 0.000216 K and from
1.73e−7 to 1.24e−7 erg/cm³ in group 1. Both maxima are in shell 129.
The largest fractional temperature difference increased from 9.75e−7
to 5.20e−6. This is a local sensitivity test, not a convergence-order
claim. The [step records](probe_steps.csv) include compilation in the
first timing. All [checks](probe_errors.csv) used the original tolerances.

Keep this branch experimental. Test an earlier start before the
partial tie forms, differentiability across full tie, spatial refinement
and the local energy budget before considering integration.

## Reproduction

Use one Julia thread, one GC thread and one BLAS thread. In a fresh
513e1db7 checkout M, copy docs/verification/abn02-manifest.toml to
Manifest.toml. S is the 9dabf9be screened archive and LIT the verified
tables. D is the parent of this folder in science-perf-integration.
Use new paths for RUN, PROBE and OUT. The local archives retain the
checkpoints. Source and tabular diagnostics are versioned.

    cd "$M"
    julia --startup-file=no --gcthreads=1 --project=. --compiled-modules=existing -e 'include("test/test_matched_ir.jl"); include("test/test_transient_ir.jl")'
    julia --startup-file=no --gcthreads=1 --project=. --compiled-modules=existing scripts/research/match_interval.jl "$S" "$LIT" "$RUN"
    julia --startup-file=no --gcthreads=1 --project=. --compiled-modules=existing "$D/onset.jl" --matched "$RUN" "$LIT" "$PROBE" 1 2 4

From the analysis checkout run

    PYTHONPATH=scripts python3 -B "$D/match_interval.py" "$S" "$RUN" "$PROBE" "$OUT"

The focused Julia tests passed 664 assertions, including a moving-gas
derivative check and both signs of flux correction at three partial
ties. The final checkpoint SHA-256 was
e6f1ded7212def21335453bacca3e5f1d184a99e0e221dcb10cafea83bcf2eaf.

[The next recurrence](recurrence/README.md) compares another 2397 seconds. The [continuous matching trial](continuous/README.md) tests the transparent transition and measures linear solver cost.
