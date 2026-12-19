# Does Lyman–Werner line precision matter at shock passage?

Yes for the local balance of the radiation equations. The measured
cost in iterations was unchanged. At matched physical times the
fluid and chemistry changed very little over this interval. This
test covers 245594.90333677173 s of Run 104 at step 1948, with no
ionizing star yet. It does not establish late-time accuracy.

## Coupled replay

Using the [same 101 shells and initial checkpoint](../README.md),
we repeated the two time refinements with the largest local errors.
The only numerical change was to extend compensated atomic powers
and their stage remainders from groups 1–2 to 1–3. The third group
spans 11.2 to 13.58993546844375 eV. The H₂ transfer, kinetics, step
controller and all tolerances were retained. Each experiment starts
from the unchanged step 1947 state. Neither experiment continues the
live trajectory.

| Substeps | Atomic groups with extra precision | Peak local residual | Gross LW residual (erg) | Gross all groups (erg) | Sum of absolute energy imbalances (erg) |
|---:|---|---:|---:|---:|---:|
| 2 | 1–2 | 9.579e−4 | 4.876e36 | 4.877e36 | 2.644e34 |
| 2 | 1–3 | 2.353e−9 | 5.078e28 | 3.914e31 | 2.640e34 |
| 8 | 1–2 | 4.264e−4 | 2.449e36 | 2.449e36 | 2.869e35 |
| 8 | 1–3 | 7.139e−10 | 5.793e28 | 3.954e31 | 2.870e35 |

The gross residual integrates absolute stage powers with the TR-BDF2
weights. The peak takes the largest ratio of this quantity in one
shell and one substep to that shell's final radiation energy. Group 2
now contributes the largest term at every peak. Signed radiation
residuals across the interval change from +4.720e36 to +1.128e31 erg
and from +1.066e36 to −3.301e30 erg respectively.

The global energy ledger independently subtracts the integrated
sources from the change in stored energy plus flux work. Its absolute
imbalance divided by the interval flux work is 4.65e−8 and 5.06e−7
in the new replays. Its increase on subdivision needs a separate
error analysis. In thick shells the combined energy equation cancels
internal exchange, so a better individual group balance need not
improve total energy closure.

Across the 20 matched stages, maximum absolute changes were
3.5e−10 K in temperature, 7.9e−9 cm/s in gas speed and 8.9e−15 in
molecular fraction (rounded up). Newton iterations, GMRES iterations
and H₂ transfers were 22, 160 and 11 for both two-step runs and 64,
398 and 41 for both eight-step runs. There were no rejections.
First-call compilation and process-local method replacement make
the wall times unsuitable for comparing speed.

## Why both changes matter

We sampled [the same 30 native stages](../lw.csv) at their original
group 3 peaks, holding gas and other groups fixed. When the radiation
occupation is close to detailed balance, evaluating the upward and
downward rates separately can lose their difference. The compensated
calculation retains the products through subtraction. The rate cache
uses the high word of the stage energy. After the lookup the derivative
of the power with respect to E, at fixed populations, multiplies the
stage remainder. This includes rounding of the midpoint itself.

In the first TR stage of the two-substep control, shell 21 has
T = 59457.72 K. We replayed 14 H I and 25 He II lines at the recorded
populations and thermal factors. Evaluating their products and sum
with 90 decimal digits gives 16766.91972518135 erg cm⁻³ s⁻¹. Errors
in the same units were

| Arithmetic | Signed error |
|---|---:|
| Original group 3 | −3.571e−4 |
| Compensated products at the rounded stage energy | −9.433e−4 |
| Compensated products plus the stage remainder | −2.315e−12 |

Compensating only the products can make the error worse. The check
uses the same microscopic coefficients and populations. It isolates
arithmetic and cannot validate the rates themselves.

Re-evaluating old checkpoints with new arithmetic can increase their
residuals before solving. For the 30 individual probes, use the
diagonal at fixed transport and populations, V/h + θmcκ − θV dΛ/dE.
The required shift was at most 0.031 of one Float64 spacing. On scratch
copies the residual after that correction was at most 2.52e−8 of the
new starting magnitude. Applying only the storage and continuum
slope left as much as 0.00726. We never write these corrections into
an accepted checkpoint.

## Files and reproduction

[Totals](totals.csv) and [steps](steps.csv) use cgs, seconds and the
solar units indicated by column names. [Changes](changes.csv) gives
absolute maxima over shells or faces at both stages. Relative columns
divide by the maximum absolute native field on that stage. Zeros in
the reference norm leave the relative column empty. Energy and
density differences include both stored words.

[Atomic inputs](atoms.csv), [fixed states](fixed.csv) and
[response](response.csv) give the stage and shell, populations' input
densities, energy density in erg/cm³, power density in erg/cm³/s,
derivative in s⁻¹, slopes in cm³/s and equation residuals in erg/s.
[Lines](lines.csv) and [product errors](products.csv) cover the
single shell 21 comparison. Atom numbers 1 and 3 denote H I and
He II. Raw and direct errors refer to the two-word energy. The
rounded error uses the rounded energy as its reference.

Use the original Run 104 solver `fd831f992e68da368b9c986de41b22e928c1544f`
in D. Follow the [parent commands](../README.md) through creation
of w/input and w/held or extract the verified parent archive there.
Use the same single-thread settings, Julia 1.12.6 and Python 3.12.
The trial changes two methods only in a fresh Julia process after
checking both source file hashes. Its checkpoint configuration alone
does not encode the change. Keep this directory separate from live runs.

```sh
set -eu
export PYTHONPATH=test:scripts
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_GC_THREADS=1
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/photosphere/transport/lw
(cd "$d" && shasum -a 256 -c checksums.sha256)
cmp "$w/input/pin/prefix.sha256" "$d/../inputs.sha256"
julia --startup-file=no --compiled-modules=existing --project="$D" -O2 -t1 \
  test/lw_compensation.jl "$LIT" "$w/input" "$w/full" 2 8
python3 -B test/check_lw_compensation.py "$w/input" "$w/held" "$w/full" "$w/measure" 2 8
julia --startup-file=no --compiled-modules=existing --project="$D" -O2 -t1 \
  test/lw_fixed_lines.jl "$LIT" "$w/input" "$w/held" "$d/../lw.csv" "$w/frozen"
python3 -B test/check_lw_fixed.py "$d/../lw.csv" "$w/frozen" "$w/check"
for f in "$w"/measure/*.csv "$w"/frozen/*.csv "$w"/check/*.csv; do
  cmp "$f" "$d/$(basename "$f")"
done
```

The local supplement `lw-1948.tar.xz` contains full, frozen, measure,
check and both logs. SHA-256 is
`a659d2bb8d896c273f0e391e466ee0a7a53c377d91937fd368c1bea3741f7efb`.
Both Python analyses reproduced the tables byte for byte after extraction.
For this check extract the parent archive first and choose fresh output
directories in place of measure and check.
