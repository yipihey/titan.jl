# Selective radiation weighting during the short pulse

The [one-line experimental change](../radiation_weight.patch) divides
the normalized radiation energy curvature by four for every group and
shell. This matches the radiation component of the earlier global
fourfold tolerance test while retaining the nominal material checks.
There is no change to the radiation equations, H₂ closure, gas error
weights, or production defaults. The three paths start from Run 110
step 5300 with the same proposed step and screened molecular transfer.
The archived reference uses full transfer. See the [pulse setup](../../README.md).

All reach 136594561701500 s with a zero low clock word, advancing
142438.111099 s (3.96e-9 initial free-fall times). The selective final
step repeated exactly on fresh reload. These are independent replays.
The selective policy is in the patched source and is **not encoded
in the checkpoint config**. Use the same source for replay.

| Measurement | Screened control | Radiation only | Global ×4 |
|---|---:|---:|---:|
| Accepted steps | 30 | 15 | 13 |
| Newton / error retries | 0 / 1 | 0 / 0 | 0 / 0 |
| H₂ transfers | 126 | 61 | 53 |
| GMRES iterations | 1727 | 1027 | 904 |
| Solver seconds | 1396 | 1006 | 678 |
| Compilation within steps (s) | 80 | 343 | 75 |
| Solver seconds after first step | 1257 | 611 | 548 |
| Cumulative allocations after first step (GB) | 20.44 | 10.89 | 9.32 |
| Maximum H₂ coupling error | 1.79e−9 | 3.19e−9 | 5.34e−9 |

The [budget](budget.csv) excludes the restart check, checkpoint I/O
and compilation outside the step calls. The full solver time ratio is
1.39. Excluding the identical 12154.74 s first duration from both paths
gives 2.06. This removes first-call compilation from both samples.
Host loads and compilation caches differed. Including the cold first
step, cumulative allocations increased from 31.49 to 50.30 GB. These
are cumulative bytes, not resident memory. The sum of absolute step
energy defects divided by the sum of absolute H₂ escape energies is
1.76e−6 versus 3.22e−6 for the control. This normalization only
compares ledger defects with one physical energy scale.

At the [first common clock](initial_step.csv) the two screened
calculations differ slightly despite equal duration. Maximum temperature
and H₂ fraction differences are 1.82e−12 K and 2.42e−18. Peak-normalized
IR and optical flux differences are below 1.01e−14. Their origin is
unresolved. The error estimator acts after the solve and cannot directly
explain an initial state difference. At the [endpoint](end_step.csv)
the largest temperature difference is 0.211 K in shell 122 and the
largest H₂ fraction difference is 1.025e−6 in shell 123.

### Pulse shape and timing

Maximum absolute luminosity differences as percentages of each control
peak, using the union of accepted clocks and piecewise linear interpolation.
The luminosity is 4πr² times group flux at the outer face of the named
shell in solar luminosities. The integrated differences use trapezoids.

| Field | Radiation only | Global ×4 | Radiation only, integrated difference |
|---|---:|---:|---:|
| Optical 125 | 0.255% | 0.393% | +0.0095% |
| Optical 162 | 0.180% | 0.317% | −0.0315% |
| IR 125 | 0.294% | 0.451% | +0.0432% |
| IR 162 | 0.636% | 0.717% | +0.0836% |

[Optical](screened_errors.csv) and [IR](extra_errors.csv) errors
include interpolation. Evaluating only at the selective accepted
clocks gives 0.062% for optical 162 but still 0.636% for IR 162.
At the endpoint IR 162 differs by −0.842 solar luminosities, about
−2.08% of the contemporaneous control. Peak normalization alone
understates that local difference. The maximum interpolated shell 122
temperature difference is 3.30 K. Shell 123 differs by at most 0.008 K.

For each [timing comparison](phase.csv), use the midpoint between
the screened control's initial and final values as a common threshold.
The selective optical crossing occurs 8.75 s earlier at shell 125 and
10.52 s earlier at shell 162 by linear interpolation. The bracketing
intervals overlap by thousands of seconds. Neither shift is resolved.
The lower and upper columns bound the shift from sampled brackets
assuming one crossing, without assuming a linear shape inside a step.

Retain nominal weights for production. A longer comparison through
shock motion and the later cold precursor needs to check accumulated
phase and local flux errors before adopting this change.

### Reproduce

Use the integration checkout at c189c90c with these analysis files,
the exact f441d875 checkout QT and its Manifest.toml, the Run 110
directory B, and molecular tables LIT. Use Julia 1.12.6. OUT is a fresh
directory containing the earlier reference, opaque and loose pulse
outputs from the [original procedure](../../README.md). Use a separate
solver copy. The opaque argument selects transfer, not the error weight.

    export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
    v=docs/verification/perf-integration/opaque/pulse/accretion
    mkdir "$OUT/solver" "$OUT/results"
    git -C "$QT" archive f441d875 -- Project.toml data src scripts | tar -xf - -C "$OUT/solver"
    cp "$QT/Manifest.toml" "$OUT/solver/"
    patch -d "$OUT/solver" -p1 < "$v/radiation_weight.patch"
    julia --startup-file=no --gcthreads=1 --project="$OUT/solver" --compiled-modules=existing "$v/../replay.jl" "$LIT" "$B" "$OUT/quarter" opaque
    PYTHONPATH=scripts python3 -B "$v/radiation_weight.py" "$B" "$OUT" "$OUT/results"
    PYTHONPATH=scripts python3 -B -m unittest discover -s "$v" -p 'test_*.py'

Manifest SHA-256 is 00d00cb87ef634a7a500005b76792f62019a8056eb6aaf99eff20e27114d8878.
[Input digests](quarter/inputs.csv) and [selective checkpoint
digests](quarter/curves.csv) identify the samples. The full output
curves include the previously published controls. Only the new rows
are duplicated here. Exclude Run 113 step 66 from timing as its worker
yielded a core to this calculation.

### Longer follow-up protocol

Keep the short pulse outputs separate. To test the same patch over
both shock crossings use the solver copy above and the integration
driver at e7d05892. LONG should be a fresh directory. Use the same
thread limits and inputs.

    julia --startup-file=no --gcthreads=1 --project="$OUT/solver" --compiled-modules=existing "$v/replay.jl" "$LIT" "$B" "$LONG/quarter" opaque

This starts at Run 110 step 5200 and ends at 136594571930000 s.
Use the unscheduled opaque control in the [long interval](../README.md)
for equal output schedules. Compare crossing brackets, local H₂ and
temperature histories and both IR and optical luminosities. The
single-crossing assumption in the short pulse timing analysis must
be checked separately for each transition. No long selective run
result is reported here.
