# Rebuilding a finite interval of infrared transport

**The restart matched all 19,176 face powers exactly.** The premature
signal at shell 91 in the [profile compression test](../README.md)
disappears when we retain all strips that can reach a face. On the
late replay the reconstructed field starts with 554,582 profile pieces
instead of 4,241,965. The price is 10.4 seconds to reconstruct the
interval before using it. This experiment restarts the prescribed
radiation calculation only. No gas, chemistry or coupled checkpoint
was changed.

[Restart results](restarted-audit.csv) · [Direct replay](fast-audit.csv) ·
[Without pruning during reconstruction](trial-audit.csv) ·
[Derivative comparison](derivatives.csv) · [Raw records](rays.tar.xz) ·
[Checksums](inputs.sha256)

## Which parts of a ray can be combined?

Consider time T on a fixed mesh. Choose a future interval of duration
H/c and measure distance from the downstream end of each directed
segment. Follow all the characteristics within distance H in full
detail. A perturbation farther away cannot reach that face within
this interval. A change in any upstream shell must still travel
through its own downstream face before entering the next one.

For a spatially uniform extinction χ and signed source q over a
time slab of length h = c Δt, a surviving part of the profile changes
from D to

    exp(−χh) D + q h w(χh),    w(x) = (1 − exp(−x))/x,    w(0) = 1.

This map and its time integral are affine in D. A group of pieces
that all remain in the segment can be replaced by their length-weighted
mean for the shell energy and the angular pressure quadrature. Keep
the entire piece crossing the cut. No angular contribution is combined
with another ray. This argument depends on uniform coefficients in the
shell and the existing pressure quadrature. It would not justify moving
an unresolved feature into a face flux.

Rebuild the past of one annulus at a time from the same initial zero
excess, incident CMB and ordered h, χ, q arrays. Each reconstruction
uses the original moment projection for propagation along the ray.
At an earlier replay time t, the cut can be placed at H + c(T − t).
This permits pruning during reconstruction. A second test keeps the
complete history until T and only then applies the cut. The input
contains no previous angular state. At the restart boundary only
the profiles are available. Unreconstructed diagnostic arrays are
marked unavailable with NaN.

The window tracks the remaining distance as an exact sum of the
binary64 lengths and rounds cuts upward. Exceeding the available
distance is an error before any state change. Reconstruct a longer
window from the accepted coefficient history if needed. The window
must never force shorter physical timesteps. All horizon choices here
are the summed lengths of the specified evaluation intervals. Future
coefficients are excluded from the reconstruction.

## Tests on the Run 100 history

Use the [141 samples](../../README.md) and the same piecewise constant
midpoint coefficients for each comparison, with one or four substeps
per sampled interval. The uncompressed reference retains every
characteristic boundary. Inputs are held fixed for all variants.
On the four-substep schedule, the outgoing flux at 1021 agrees with
the independent [matched integral](../slabs.csv) at
1.29836982430643 × 10⁻⁸ erg cm⁻² s⁻¹. The corresponding one-substep
value is 1.27625039415935 × 10⁻⁸. This difference still reflects
source sampling.

| Interval | Substeps per sample | Original pieces at restart | Restored pieces | Peak retained during replay |
|---|---:|---:|---:|---:|
| 360–1021 | 1 | 543,465 | 511,636 | 1,178,988 |
| 360–364 | 4 | 2,154,994 | 933,542 | 955,677 |
| 576–1021 | 4 | 4,241,965 | 554,582 | 1,131,478 |

The two four-substep windows also run with signed emission suppressed
in the first 90 shells from step 360. The complete calculation with
every boundary retained agrees exactly with the unperturbed calculation
on all faces outside the causal region at all tested times. Every
restored flux agrees with its corresponding complete calculation.
The code compares face power divided by c directly, including the zero
centre. Small differences in shell means arise from grouping sums.
For energy and pressure, both final and time averaged, the maximum
difference divided by the bath energy density plus the magnitude of
the reference excess is below 9.7 × 10⁻¹⁹. The check allows one
binary64 spacing at unity on this scale.

The fine schedule has 504 preceding slabs at step 576. Their HDF5
record, including geometry and identification, occupies 543,753 bytes.
The full profile values at the restart require 129.5 MiB, the restored
ones 16.9 MiB. At the end the new profile occupies 34.5 MiB. These
counts use 32 bytes per piece and exclude indices, scratch, memory
held for future allocations and runtime libraries. The complete
process including compilation reached about 1.88 GiB in the unrestricted
reference. The fresh restart process peaked near 1.1 GiB. The long
one-substep case saves little profile storage because the interval
covers most of the relevant flight lengths.

On one core, retaining all pieces during the step 576 reconstruction
took 15.41 s. Pruning reduced that to 10.49 s. Reading the saved
coefficient history in a new process and then rebuilding the rays
gave 10.40 s for the rebuild alone. Subsequent transport took 0.89 s
for the 56 slabs, compared to 3.23 s with an unrestricted field
already in memory. Repeated rebuilding could cost more than keeping
that field. Storage still grows with the number of slabs and newly
formed pieces. No bound on a full stellar history follows from this
test.

## Derivatives and remaining work

At the first substep after 360 and 576, differentiate the prepared
sweep in two independent directions. Scale all extinctions together
in one and all signed emissions in the other. The face powers and
both derivatives are byte-identical. The largest normalized shell
response difference is below 6 × 10⁻¹⁹. The prepared solver still
needs exactly the same number of exposed pieces in either case,
392,752 after step 360 and 148,072 after step 576.
There is no demonstrated reduction in Newton cost. Preparation and
trial timings are single samples.

These tests isolate the continuum operator. Coupled verification
still needs the accepted stage coefficients, pressure work, the
response of the medium including scattering, gas balance and a full
restart comparison. In particular the prescribed material archive
is not a substitute for an accepted stellar checkpoint.

## Reproduction

Use the [parent environment](../README.md#reproduction). First verify
the saved arrays with Python. Each binary output interval contains
102 face powers divided by c, then 101 terminal energies, time means,
terminal pressures and mean pressures, in that order. Each quantity
uses native little-endian binary64, with the isotropic bath subtracted
for the moments. Positive power points outward. The energy and pressure
arrays are in erg cm⁻³. The input files include separate past and
future records. Their names encode the substep count, shutoff flag
and restart step. Timing columns are in seconds and allocation and RSS
columns in bytes.

```bash
set -eo pipefail
d=docs/verification/accretion-cost/ionization/angular/delay/memory/window
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/rays.tar.xz" -C "$w"
tar -xJf "$d/../../../angles.tar.xz" -C "$w" medium.csv
xz -dc "$d/../../history.csv.xz" > "$w/history.csv"
export PYTHONPATH=test:scripts
for folder in trial restarted; do
    python3 -B test/check_ir_causal.py "$w" "$w/full" "$w/$folder" "$w/$folder-audit.csv"
    cmp "$w/$folder-audit.csv" "$d/$folder-audit.csv"
done
```

Continue in the same shell for a fresh process restart from the
archived past, followed by a separate derivative check. Timing and
allocation measurements may differ.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
j=(julia --project="$H" --compiled-modules=existing --startup-file=no -t1 -O1)
"${j[@]}" test/test_ir_window.jl
"${j[@]}" test/ir_causal_restart.jl resume "$w/journal" "$w/fresh"
python3 -B test/check_ir_causal.py "$w" "$w/full" "$w/fresh" "$w/fresh.csv"
for file in "$w/restarted/"*.bin; do cmp "$file" "$w/fresh/${file##*/}"; done
"${j[@]}" test/ir_causal_response.jl "$w/journal" "$w/derivatives.csv"
for folder in "$d" "$w"; do
    cut -d, -f1-4,8-10 "$folder/derivatives.csv" > "$w/$(basename "$folder").txt"
done
cmp "$w/window.txt" "$w/$(basename "$w").txt"
```

To rebuild all reference arrays and the HDF5 records from the
source history, continue with the following commands.

```bash
"${j[@]}" test/ir_causal_reference.jl "$w/history.csv" "$w/reference"
"${j[@]}" test/ir_causal_window.jl "$w/history.csv" "$w/unpruned" --unpruned
"${j[@]}" test/ir_causal_window.jl "$w/history.csv" "$w/fast"
"${j[@]}" test/ir_causal_restart.jl archive "$w/history.csv" "$w/inputs"
"${j[@]}" test/ir_causal_restart.jl resume "$w/inputs" "$w/regenerated"
for variant in unpruned fast regenerated; do
    python3 -B test/check_ir_causal.py "$w" "$w/reference" "$w/$variant" "$w/$variant.csv"
done
compare_arrays() {
    local file
    for file in "$1/"*.bin; do cmp "$file" "$2/${file##*/}"; done
}
compare_arrays "$w/full" "$w/reference"
compare_arrays "$w/trial" "$w/unpruned"
compare_arrays "$w/restarted" "$w/fast"
compare_arrays "$w/fast" "$w/regenerated"
```

The shared strip selection routine also serves the earlier
[Run 66 test](../../../../../../z19-ion-secant/characteristics/coupled/restart/through160/short-sweep/README.md).
Its 160 history rows were byte-identical after the refactor.

```bash
v=docs/verification/z19-ion-secant/characteristics/coupled/restart/through160
"${j[@]}" scripts/pack_ir_coupled.jl unpack "$v/cloud.h5" "$w/read160"
"${j[@]}" test/bench_ir_thin.jl "$w/read160" "$w/bench" 160 1 73 133 151 160
cmp "$w/bench/history.csv" "$v/short-sweep/history.csv"
```
