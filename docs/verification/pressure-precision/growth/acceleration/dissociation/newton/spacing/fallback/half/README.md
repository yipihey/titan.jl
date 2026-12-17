# Shortening the step can change the energy equation

[Inputs and replays](short245.tar.xz) · [Unchanged correction](half245.csv) · [Extended correction](direct245.csv) · [Neighbor probes](response.csv) · [Adaptive work](comparison/steps.csv) · [Matched profiles](comparison/profiles.csv)

## Replaying step 245 without instrumentation

At the [parent proposal](../README.md) of 513.541605 s, the solver
with compensated exchange passed smoke, workflow, solver and production
tests and the two-step Eulerian check. The initial direct comparison
against the traced step failed exact equality. Independent processes
using the regular run driver and the solver directly then produced
**identical HDF5 dataset and attribute values** at the endpoint, including
both clock words. We use the uninstrumented managed run as the reference.

The traced run agreed on all work counts, line and energy ledgers and
gas fields. Its HDF5 datasets differed at 17 radiation energy entries,
37 flux entries and 60 low words of IR energy. The largest changes
including the low words were 5.20 × 10⁻²³ erg cm⁻³ and 1.74 × 10⁻¹⁸
erg cm⁻² s⁻¹, rounded up. The instrumentation recompiles Julia methods
in the observer process. The operation responsible for the difference
has not been isolated. A trace should never supply a continuation
checkpoint without a separate replay check.

## Why a smaller proposal costs more

Start all trials at Run 93 step 244 in the integrated exchange solver X.
Cap the first proposed step at 256.770802 s. The solver rejects it and
then rejects a step of 128.385401 s before accepting 64.192701 s. The
83 calls to Newton all converge. The gas check requests 79 corrections.
One returns before a new profile is evaluated. Of the remaining 78,
only two pass. Missing checks have empty columns, including four
calls that required no correction.

At high estimated thermal stiffness Titan solves a total thermal
energy equation together with individual group equations. Otherwise
it uses the gas energy equation directly. The estimate in
`compute_scales` depends on the stage duration, so shortening the step
can move a shell between formulations. The gas check applies in both
cases, while the diagonal correction acts only on combined rows.

All 279 failed shell checks after correction are in the separate gas
rows, shells 1–12. The largest gas residual is 4.91 times tolerance.
Adding the six radiation residuals back to each failed gas residual
gives at most 1.42 × 10⁻⁹ times the gas tolerance. Cancellation between
the equations masks an error in the partition of the energy. There
are no updates for which only LW fails the Newton checks.

For calls 4, 5, 15, 26, 40, 59 and 75, take all 26 failing shell
samples. Re-evaluate their post-correction residuals exactly and
perturb one group energy at a time to each adjacent binary64 number.
Compare the gas change to −θ m c κ ΔE at fixed coefficients, in units
of the existing tolerance times shell acoustic energy divided by the
stage duration. The largest absolute response is 0.2791 for group 2,
0.1807 for group 4 and 0.000593 for LW, rounded up. The probes are
diagnostics on copies. They do not select accepted states.

## Extend the existing correction to failed gas rows

The offline trial changes only the selection of shells in the same
diagonal Newton correction of groups 2–6. Include separate gas rows
only when their residual fails the existing gas check. The correction
keeps the limits on the Newton update, masks, positivity, group
residual improvement, gas closure, final merit and convection.
The IR group and its history stay untouched by the correction.
The mode switch and all tolerances are unchanged.

| Work to reach 256.770802 s | Original selection | Extended selection |
| --- | ---: | ---: |
| Accepted steps | 4 | 1 |
| Retries | 2 | 0 |
| GMRES iterations | 493 | 35 |
| Retained Newton iterations | 48 | 9 |

The extended trial lands at the same two-word clock as step 248 of
the two-bin comparison. Against those four smaller steps the maximum
temperature difference is 0.000359 K and the largest H₂ fraction
difference is 2.99 × 10⁻⁸, rounded up. The maximum change in IR flux
is **1.74% of the reference peak**, at face 34. The extended trial's
maximum integrated group energy residual relative to stored shell
radiation is 31.7 in shell 9, group 4. The gas checks and total
balance alone cannot establish transport accuracy.

In the longer 513.541605 s comparison the original selection takes
1, 7 and 8 steps for 1, 2 and 4 requested intervals. In the last two
cases the first four accepted physical states agree exactly. This
is an adaptive comparison. No convergence order follows from the
requested subdivisions.

The [full comparison](window/README.md) extends both methods to eight
requested intervals, with checks at every shared target time.

## Reproduce

Follow the [parent setup](../README.md), restoring both fallback245
and candidate245. Use X at `2054d8d70e367c8b9e58eea68afe8d6aa780eb51`,
the original manifest and tables, and single-thread numerical libraries.
The archive contains no Julia serialization files. For fresh probes
deserialize only trial data generated locally with the same build.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/pressure-precision/growth/acceleration/dissociation/newton/spacing/fallback/half
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/short245.tar.xz" -C "$work"
s="$work/short245"
r="$work/fallback245/original"
python3 -B test/check_direct_gas.py "$r" "$s/half245" | cmp - "$d/half245.csv"
python3 -B test/check_direct_gas.py --direct "$r" "$s/direct245" | cmp - "$d/direct245.csv"
python3 -B test/check_direct_gas.py "$r" "$s/half245" --probes "$s/probes.csv" | cmp - "$d/response.csv"
python3 -B test/check_exchange_refinement.py "$work/fallback245" "$work/candidate245" "$s" \
    "$work/check" --counts 1 2 4
diff -r "$work/check" "$d/comparison"
h5diff -q "$s/half245/ck/ck_000000245.h5" "$s/aligned/bins-2/step-245.h5"
for i in 245 246 247 248; do
    h5diff -q "$s/aligned/bins-2/step-$i.h5" "$s/aligned/bins-4/step-$i.h5" /state
done
jl=(julia --startup-file=no -t1 --compiled-modules=existing --project="$X")
fresh="$work/fresh245"
mkdir "$fresh"
"${jl[@]}" -e 'include("test/native_cloud_lw.jl"); replay(ARGS...,"step","245")' \
    "$r" "$LIT" "$fresh/managed"
"${jl[@]}" -e 'include("test/native_surface_window.jl")
    refine_window(ARGS...,244,245,45,[1,2,4];control=false)' "$LIT" "$s/input" "$fresh/aligned"
"${jl[@]}" test/thermal_retry_trace.jl --store-trials "$r" "$LIT" "$fresh/half245" 245 256.77080236190454
"${jl[@]}" test/thermal_retry_trace.jl --direct "$r" "$LIT" "$fresh/direct245" 245 256.77080236190454
"${jl[@]}" -O1 test/thermal_neighbors.jl "$LIT" "$fresh/half245" "$fresh/probes.csv" 4 5 15 26 40 59 75
python3 -B test/check_exchange_refinement.py "$work/fallback245" "$work/candidate245" "$fresh" \
    "$work/again" --counts 1 2 4
diff -r "$work/again" "$d/comparison"
```
