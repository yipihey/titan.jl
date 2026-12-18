# Direct CMB sensitivity at step 1250

At the peak of the [IR discrepancy](../README.md), face 33,
the direct response to removing the incident background in a stationary
calculation is +289.77 erg cm⁻² s⁻¹. The net flux is 6.19330 × 10⁸
in the same units. This fractional change of **4.68 × 10⁻⁷** is small
beside the effects of angular and spatial resolution.

[Illumination](illumination.csv) · [Angular integral](reference.csv) ·
[Uniform sphere](uniform.csv) · [Resolution study](static_errors.csv) ·
[Interior faces](transition.csv) · [Stationary data](medium.tar.xz) ·
[Checksums](inputs.sha256)

## What the experiment isolates

Freeze the emission, scattering source, extinction and geometry of
Run 100 at the common initial state of the [time refinement](../../README.md).
Repeat the [earlier angular test](../../../../angular/README.md)
on the same 101 shells at this later epoch. The reference integrates
the stationary transfer equation along rays with angular quadrature
split at shell tangencies. Orders 64 and 128 agree at face 33 within
3 × 10⁻⁷ erg cm⁻² s⁻¹. Separating illumination from fixed material
emission checks linearity before rounding. The response omits any
change of the material and any reprocessing caused by the changed
boundary.

At the outer edge, illumination alone contributes −2.66564 × 10⁻⁶
and the fixed sources +3.44597 × 10⁻⁶ erg cm⁻² s⁻¹. The resulting
stationary net flux of 7.80328 × 10⁻⁷ must be distinguished from
the [time-dependent endpoint](../../../../../background/README.md)
at the same step. Stationarity removes the finite time for photons
to reach the cloud boundary.

## Where resolution matters

Signed errors at face 33 relative to the order 128 stationary ray
integral are in percent. Subdivide shells 26 through 36 while retaining
their original material coefficients. Rings are per projected annulus.

| Subshells | Rings | Direct rays | Original closure | Two-sided closure |
|---:|---:|---:|---:|---:|
| 1 | 1 | +1.201 | +1.334 | +1.488 |
| 1 | 16 | +0.00693 | +0.1418 | +0.3064 |
| 8 | 16 | +0.000366 | +0.000407 | +0.00118 |

The apparent agreement at face 33 on the finest mesh is local. At
face 30, increasing angular resolution alone leaves an error near
−10.8% for the original moment treatment. With radial subdivision
as well, that error is +0.044% for the original and +0.236% for the
two-sided treatment. Both moment methods retain the separate momentum
opacity and slab resistance. The reference solves the stationary
ray equation. The comparison includes the differences in equations
and cannot rank the time-dependent methods by itself.

## Reproduction

Use the [parent environment](../README.md#reproduction). The checks
below match the stored material to the original checkpoint, verify
the analytic sphere integrals and check each of 60 stationary cases.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction/fixed/interface/static
w=$(mktemp -d)
for p in "$d" "$d/../../.."; do (cd "$p" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$d/../../../trial.tar.xz" -C "$w"
tar -xJf "$d/medium.tar.xz" -C "$w"
python3 -B - "$w/span" "$w/static" "$w/report" <<'PY'
from pathlib import Path
import sys
from check_static_ir import benchmark
from cloud_prefix import pinned_provenance
from cloud_spectrum import checkpoint
from compare_cloud_states import read
root, data, out = map(Path, sys.argv[1:])
pinned_provenance(root, root/"pin/prefix.sha256", [1250])
_, _, s = read(checkpoint(root,1250),precise=True)
out.mkdir()
benchmark(data,s,out)
PY
for f in "$w/report/"*.csv; do cmp "$f" "$d/${f##*/}"; done
```

Set H to `d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb` and LIT to the
original v1 table directory. Use Julia 1.12.6.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
j=(julia --project="$H" --startup-file=no --compiled-modules=existing -t1 -O1)
"${j[@]}" test/ir_static_material.jl "$LIT" "$w/span" "$w/medium.csv" 1250
"${j[@]}" test/ir_static_closure.jl "$w/medium.csv" "$w/span/config.toml" \
    "$w/static.csv" 1,2,4,8 1,2,4,8,16
for f in medium static; do cmp "$w/$f.csv" "$w/static/$f.csv"; done
```
