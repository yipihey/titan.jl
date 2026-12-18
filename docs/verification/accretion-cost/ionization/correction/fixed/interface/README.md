# The IR flux discrepancy persists later in accretion

At Run 100 step 1250, changing how the two sides of an interior
face exchange IR power reduces the maximum change in mean flux
under timestep refinement by a factor of about 2040. Yet the two
transport methods disagree by **0.125%** at face 33 on the finer
schedule. This repeats the pattern seen [earlier in accretion](../../../interface/README.md).
It is evidence of sensitivity to the transport discretization.
The [stationary reference](static/README.md) separates angular and
radial sensitivity from direct illumination. An independent reference
for the evolving flux is still needed.

[Flux differences](flux.csv) · [Profiles](profiles.csv) ·
[Work and energy](effort.csv) · [Gas and bands](bands.csv) ·
[Local radiation residuals](local.csv) · [Control](control.csv) ·
[Additional states](interface.tar.xz) · [Checksums](inputs.sha256)

## What was held fixed

Repeat both subdivision schedules in the [parent comparison](../README.md)
with its atomic correction and the original 54.5 K illumination, gas
equations, IR angular history, line tolerance and initial state. The
experimental correction lets the flux adjustment at a face propagate
into both adjacent shells along the corresponding directions. The
production treatment and the experiment use the same signed contrast
above the CMB. The method change is local to the verification process.
These experimental checkpoints do not encode the replacement of the
two IR methods. Keep them separate from managed restarts.

## Sensitivity to step size

For each method, halve each accepted interval of the four-step schedule.
Compare the maximum absolute change across faces, divided by peak
magnitude on the finer schedule. Here the mean uses the two stages of
each step with their integration weights across 10806.77 s. Flux is
the gas-frame IR moment in erg cm⁻² s⁻¹. This is a test of interior
transport and excludes the velocity terms needed to interpret the
[escaping signal](../../../../background/README.md).

| Method | Change in mean | Relative | Change at endpoint | Relative |
|---|---:|---:|---:|---:|
| Original | 52879 at face 33 | 8.42 × 10⁻⁵ | 86818 at face 33 | 1.38 × 10⁻⁴ |
| Two-sided | 25.93 at face 25 | 4.13 × 10⁻⁸ | 205.91 at face 38 | 3.28 × 10⁻⁷ |

Compare the methods on identical clocks instead. The mean flux
difference at face 33 is 839529 on the coarser schedule and 786636
on the finer one. The largest temperature difference at the fine
endpoint is 0.000318 K, in shell 32. A change in method at the
starting checkpoint can itself excite a transient. The experiment
does not establish a converged flux at other radii, other times or
a different spatial resolution.

## Solver consequences

On the first 540 s interval, the error estimate falls from 0.14930
to 0.002868. The [line closure experiment](../closure/README.md)
left this estimate essentially unchanged. The two-sided method also
raises the **first** 2161 s estimate from 0.02128 to 0.18548. This
is the peak on the new schedule. All steps are below the acceptance
limit and none are rejected. A smaller estimate in one part of the
trajectory does not imply faster evolution.

The finest schedule still takes 60 Newton iterations and 37 H₂
transfers. Linear work rises from 270 to 321 GMRES iterations. The
sum of absolute energy imbalances relative to escaped line energy
rises from 8.45 to 8.67 parts per million. The line energy mismatch
remains 9.72 × 10³² erg. Keep the two-sided method experimental.

## Reproduction

Use the [parent environment](../README.md#reproduction) with Python
3.12 and HDF5 tools. The original refined solutions come from the
parent. Verification checks both clock words at every substep and
the restarted half-step sequence with h5diff. The comparison uses
the gas-frame IR moment at every face and both TR-BDF2 stages. The
stage records also reproduce the gas and radiation budget checks.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction/fixed/interface
w=$(mktemp -d)
for p in "$d" "$d/.." "$d/../.."; do (cd "$p" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$d/../../trial.tar.xz" -C "$w"
tar -xJf "$d/../extras.tar.xz" -C "$w"
tar -xJf "$d/interface.tar.xz" -C "$w"
python3 -B test/check_adaptive_exchange.py "$w" "$w/report" --matched --parts 4 --interface "$w/face"
for f in bands control effort flux local profiles; do cmp "$d/$f.csv" "$w/report/$f.csv"; done
```

For a new calculation use A at `3f74452f5b3b64490e2eb09995f4763f9692da43`
and LIT with the original v1 tables. Both refinements start at the
same checkpoint with fresh workspaces. They share compiled code.
The directories for the second and fourth subdivisions are siblings
of the directory containing the adaptive schedule.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
mkdir -p "$w/new/adaptive"
cp "$w/native/sequence.csv" "$w/new/adaptive/"
julia --project="$A" --startup-file=no --compiled-modules=existing -t1 \
    test/precision_defect.jl --exchange --native --interface --refine \
    "$LIT" "$w/span" "$w/new/parts-2" 1250 1254 2 "$w/new/parts-4" 4
python3 -B test/check_adaptive_exchange.py "$w" "$w/check" --matched --parts 4 --interface "$w/new"
for f in bands control flux local profiles; do cmp "$d/$f.csv" "$w/check/$f.csv"; done
```
