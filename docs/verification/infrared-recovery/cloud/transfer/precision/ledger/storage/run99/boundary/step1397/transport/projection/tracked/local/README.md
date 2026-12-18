# Can a shell decide locally how much infrared correction to carry?

A purely local multiplier cannot provide both exact steady recovery
and immediate release in these tests. There is a counterexample even
if the solver changes how it combines the two shell optical depths.
These are prescribed angular experiments with Run 99 material from
step 1396. The running transport and matter solvers are unchanged.

[Flux comparisons](comparison.csv) · [Checksums](inputs.sha256) ·
[Earlier timing and release tests](../README.md)

## The unchanged shell

Consider shell 33 and a stationary projected angular history. Its
momentum optical depth is 0.13578. Titan normally uses the arithmetic
mean of the two neighboring depths at an interface. A depth at or
below 0.1 puts the face entirely under ray transport. With both
neighbors at or below 0.03211, shell 33 can stay exactly as it was
while both adjacent faces switch entirely to rays.

For each face convention, construct its stationary history from the
same prescribed emission, extinction and comoving fluxes. Apply the
usual outgoing gain and shell correction. Compare two separate
experiments beginning from that same history.

1. With no changes, removing the known correction from the sweep and
   restoring its implicit contribution in the shell mean gives the
   steady face flux. Leaving shell 33's correction in the sweep while
   removing every other one changes the prediction at face 33.
2. Lower the opacity outside shell 33 until every face uses the direct
   angular solution. Preserve the source function by reducing emission
   in proportion. In shell 33 keep all coefficients, history and the
   saved correction unchanged. Removing its correction now changes
   the answer relative to direct propagation.

A shell-only rule sees identical inputs in these two cases at the
same stage length. In one it must undo the stored projection and in
the other it must let that same intensity propagate. The comparison
concerns the present mean-based reconstruction. It does not exclude
a method that stores additional directional information or changes
how the interface correction enters the history.

## Results and limits

At h = c θ Δt equal to 1/16 of shell 32's width, the changes in
predicted laboratory flux at face 33 are in erg cm⁻² s⁻¹. The opacity
cap in the second column of measurements uses the largest tested value.
Rows compare treatments within the same choice of face equation.

| Face equation | Release only 33 at equilibrium | Withhold 33 after clearing |
|---|---:|---:|
| [Original](original/equilibrium.csv) | −77,237 | [+77,237](original/isolate.csv) |
| [Harmonic](harmonic/equilibrium.csv) | −227,454 | [+227,454](harmonic/isolate.csv) |

The harmonic experiment combines neighboring **moment weights** using
their harmonic mean. It agrees with the original on a uniform grid of
equal shell depths. A zero weight on either side gives zero. This is
a numerical test of requiring both shells to contribute. The angular
steady flux itself differs between conventions.

The local rule uses the same symmetric fit as the earlier face test,
with the single shell's moment weight in place of the pair of face
coefficients. With the original face convention, shell 34 carries
a nonzero correction despite having zero local moment weight.
The harmonic experiment eliminates this particular [mismatch](harmonic/weights.csv)
and preserves the stationary test to roundoff. Both local variants
give zero response at output precision in the deepest single-stage
[opacity timing tests](original/signals.csv). Neither passes the
unchanged shell 33 test. Its measured error persists at all three
tested stage lengths and all four exterior opacity scales.

The [additional release cases](original/transparent.csv) use the actual
1396 history. When all shell depths are at most 0.1 or only shell 34
stays unchanged, all intensity words match direct propagation.
[Harmonic results](harmonic/transparent.csv) use the same input.
The local weight uses the complement of the computed ray weight
to preserve a coefficient that has rounded to zero exactly. The
verification script checks the ramp independently and uses one
spacing per contributing half chord for roundoff comparisons.

These experiments reject this local retention prescription.
Further work should test the interface correction and its propagation
together. Tightening tolerances cannot resolve the incompatible limits.

## Reproduction

Use Julia 1.12.6 with N at 0db9254212b418d7c7093a24365c0016fb078801
and LIT as in the [state recovery test](../README.md#reproduction).
The saved seed is bound to the original 1396 checkpoint. Each
alternative uses a separate Julia process.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1397/transport/projection/tracked
g="$p/local"
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
(cd "$g" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/tracked.tar.xz" -C "$w" source seed
python3 -B test/check_ir_local.py "$w/source" "$g" "$w/check.csv"
cmp "$w/check.csv" "$g/comparison.csv"
```

Continue in the same shell to regenerate the measurements.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
for name in original harmonic; do
    policy=native
    if [[ "$name" == harmonic ]]; then policy=series; fi
    julia --project="$N" --startup-file=no --compiled-modules=existing -O1 -t1 test/check_ir_reference.jl "$LIT" "$w/source" "$w/$name" "$w/seed/projection-1396.h5" "$policy"
    for x in "$w/$name/"*.csv; do cmp "$x" "$g/$name/${x##*/}"; done
done
```
