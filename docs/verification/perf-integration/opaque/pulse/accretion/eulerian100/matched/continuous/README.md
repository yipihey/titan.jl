# IR matching across the transparent limit

The [coupled experiment](../README.md) at 513e1db7 transfers the whole
flux discrepancy to outgoing rays except at a fully tied face. There
the solved discrepancy must be zero. During Newton iteration a trial
flux can still disagree with the sweep. For example, with stationary
material and a trial excess π/4 in power divided by c, the applied
increment jumps from zero to π/4 when the optical depth rises just
above the lower transition. This discontinuity is in the off-solution
residual. It has not been identified as the source of the physical
run's repeated pulses.

The science-ir-continuous experiment at a5bf81ea removes the branch.
Its tests supply the analytic transmitted flux at each downstream face
and probe the correction and derivative at both ends of the transition
and just inside and outside each end. Both signs of partial-tie
increments, angular energy balance and coupled restarts are included.
The two Julia test files passed 678 assertions.

## Accuracy and cost

Start both codes from the identical 209-zone checkpoint at step 7251
of the preceding trial. Compare one 5398.326 s step and two half steps,
each followed by the same 2.52225 s probe. [All four pairs](fields.csv)
have identical two-part clocks. The largest temperature difference
was 1.90e−10 K or less. For each shell the [angular comparison](angular.csv)
sums the absolute differences of both directions with half-chord volume
weights and divides by the local reference IR energy density. Its
maximum across the four pairs is 2.16e−13. The angular means in both
calculations differ from stored scalar energies by at most 1.38e−11
relative. The shared offset includes the independent geometric quadrature
and rounding in the reconstruction.

We repeated just the two half steps and probe in separate single-thread
processes with counters. The [original](binary_cost.csv) and
[continuous](continuous_cost.csv) endpoints each reproduced their own
saved /state twice, before and after the short probe.

| Second half step | 513e1db7 | a5bf81ea |
|---|---:|---:|
| Newton iterations | 9 | 9 |
| H₂ transfers | 4 | 4 |
| GMRES iterations, midpoint + endpoint | 26 + 21 | 122 + 122 |
| Cumulative allocated MB | 694 | 1739 |
| Wall seconds | 105.35 | 152.48 |
| GC seconds | 0.032 | 0.078 |

The first half step includes compilation, with 54 versus 246 GMRES
iterations. The short probe uses 11 in both versions. The second half
step has zero reported compilation in both. These timings are individual
measurements on a shared laptop. The GMRES counts show a large linear
solver penalty despite similar accepted states. Keep a5bf81ea isolated.

In an [isolated kernel measurement](kernels.csv) the two versions took
about 0.29 and 0.31 ms for a real-valued flux correction. Both allocated
9200 bytes. A [trial optimization](hoist.patch) reused the donor within
the pressure iteration and skipped unused sphericality factors at
saturation. It preserved the outputs exactly on these inputs but saved
under 0.5% in both medians. It is excluded from the solver branch.
The kernel test measures neither differentiated residuals nor whole-step cost.

## Reproduction

Use the [parent environment](../README.md). M and N are clean 513e1db7
and a5bf81ea checkouts respectively, RUN is the saved 7253 archive and
D contains onset.jl. Choose new directories for the outputs.

    (cd "$N" && julia --startup-file=no --gcthreads=1 --project=. --compiled-modules=existing -e 'include("test/test_matched_ir.jl"); include("test/test_transient_ir.jl")')
    julia --startup-file=no --gcthreads=1 --project="$N" --compiled-modules=existing "$D/onset.jl" --matched "$RUN" "$LIT" "$NEW" 1 2
    PYTHONPATH=scripts python3 -B "$D/continuous.py" "$PROBE" "$NEW" "$OUT"
    julia --startup-file=no --gcthreads=1 --project="$M" --compiled-modules=existing "$D/onset.jl" --matched "$RUN" "$LIT" "$A1" 2
    julia --startup-file=no --gcthreads=1 --project="$N" --compiled-modules=existing "$D/onset.jl" --matched "$RUN" "$LIT" "$A2" 2

The cost CSVs are steps.csv from A1 and A2. For each of n2-2.h5 and
n2-3.h5 use h5diff -q on /state between PROBE and A1 and between NEW
and A2. For the optional kernel test make an independent copy ALT of
N and apply the diagnostic patch there. Use S from the parent experiment.

    (cd "$ALT" && git apply --unidiff-zero "$D/matched/continuous/hoist.patch")
    julia --startup-file=no --gcthreads=1 --project="$ALT" --compiled-modules=existing "$D/match_cost.jl" "$S" "$LIT" "$M/src/hydro/IRPower.jl" "$N/src/hydro/IRPower.jl"

Exclude steps 7253 and 7254 of the original screened trajectory from
timing comparisons because that worker yielded a core during these tests.
