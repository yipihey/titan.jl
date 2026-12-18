# Replaying the infrared intensity in Titan

A solver checkout at `04b1589e` contains the characteristic transport
kernel. The new reader also requires
`10d16bfc`. The solver that generated the coupled histories
is still `436ed0f4` with the experiment drivers in this repository.
These replays check the transport at prescribed inputs. The gas
integrator in the new checkout still defaults to the old transport.

## What a trial needs

The nonlinear solve requests terminal and interval energies, pressures
and face powers. Downstream cells need the full incident face profile.
Only an accepted stage needs a terminal angular profile to illuminate
the next stage. A trial can discard the terminal pieces as soon as
their contributions to the integrals have been accumulated.
The full and reduced calculations use the same prepared incident
history, including the original reduction of old strips that cannot
reach a face. This test isolates removal of terminal storage.

[Replaying the complete histories](../span/README.md) from the
step 199 checkpoint tests a separate calculation. Start from the
recorded source slabs and reconstruct the initial angular digest.
Advance with the original incident field at each interval. Require
exact agreement with terminal and interval energy, interval pressure,
face powers and all angular digests. For each compacted input also
require identical trial and complete moments including terminal
pressure. A compressed trial is never the input to the next stage.

## Timing at the midpoint of step 202

Use the step 201 checkpoint of the two-direction branch. The saved
first interval has 100 cells. The prepared incident field contains
80,249 pieces and the complete sweep retains 90,228 terminal pieces.
With Float64, omitting the terminal profile avoids 2,968,096 bytes
of active data. With one derivative per intensity the same arrays
would hold 4,411,744 bytes. These figures count the terminal pieces
and their index. The incident field, alternating face buffers and
shared gas arrays are still required.

| Transport | Primal, complete | Primal, trial | One derivative, complete | One derivative, trial |
|---|---:|---:|---:|---:|
| [Full series](baseline.csv), ms | 7.66 | 7.39 | 18.46 | 18.22 |
| [Short series and uniform loop](short.csv), ms | 6.54 | 6.38 | 11.31 | 11.05 |

Times are medians of eight batches per case after compilation, each
divided by ten sweeps. Alternate the full and trial order within each
pair. The two revisions were timed separately on a shared machine.
Each process used one Julia thread and one BLAS thread. The faster
version allocated zero bytes during all timed batches, down from
9,600 per sweep. Both versions reuse the large buffers after warmup.
Most of the speed change came from the second revision.

The [earlier optical depth study](../../../../z19-ion-secant/characteristics/coupled/restart/through160/short-sweep/README.md)
explains the five-term evaluation at optical depths up to 2⁻¹⁶. The upper bounds
on the discarded polynomial term and its first derivative are
8.62 × 10⁻²⁸ and 2.83 × 10⁻²². A new unit test checks the branch and
its adjacent Float64 values against the full series and BigFloat
evaluation. Different rounding on other inputs is still possible.
No attenuation, emission, group energy or timestep is cut off.

## Directional intensity

The new reader replays the original streaming and mixed bundles.
[These samples](fields.csv) include 230, 234, 260 and 292. Step 234 belongs to the mixed leg from 230. Steps 260 and 292
belong to the earlier branch from 200. The reader checks their
individual shifts during reconstruction. They do not form a single
physical lineage with the two-direction predictor trials.

The [independent check](export.csv) decodes the half-chord means
directly from the HDF5 bytes using h5dump. Integrate the exported
profile in shells 1, 14, 28 and 100 for each sample. Compare every
direction to the stored mean and sum all contributions with their
projected areas. Across 92,002 pieces, the largest shell difference divided by the sum of
absolute terms is 9.80 × 10⁻¹⁶. These are numerical checks of the
data representation. The [molecular ion limitations](../../../../primordial-cell/README.md)
apply to interpretation of the hot core.

## Reproduction

Use the [pinned environment](../../../reproduce.md). In the following
commands the current directory is the verification checkout. Use the
new solver checkout as DIRECTIONS. Start with an empty OUT.

```bash
d=docs/verification/lw-predictor/stage/lines
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=test:scripts
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$DIRECTIONS")
"${j[@]}" "$DIRECTIONS/test/test_characteristics.jl"
"${j[@]}" "$DIRECTIONS/test/test_stream_replay.jl"
"${j[@]}" test/check_stream_export.jl "$OUT/export"
python3 -B test/check_stream_export.py "$OUT/export" "$OUT/export.csv"
cmp "$d/rays/fields.csv" "$OUT/export/fields.csv"
cmp "$d/rays/export.csv" "$OUT/export.csv"
tar -xJf "$d/pair.tar.xz" -C "$OUT" d2
"${j[@]}" test/bench_typed_rays.jl "$OUT/d2" 201 "$OUT/short.csv"
```

Repeat only the benchmark using solver `e2cfaff6` and a different
CSV path for the original timing. The [sweep comparison](../../../../../../test/check_typed_rays.jl)
runs with the [paired verification](../span/README.md#reproduction).
