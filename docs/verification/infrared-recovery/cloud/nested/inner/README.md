# A nested core from z = 19

[Run 100](../../../../accretion-cost/README.md) has 101 shells. Run 101
starts independently with 137. Both begin at the origin and include the
same static dark matter halo and 20,000 M☉ of gas. Run 101 is a spatial
resolution experiment. No state is transferred from one run to the other.

The [molecular collapse comparison](collapse/README.md) follows both
grids through the 10¹² cm⁻³ primordial hydrogen milestone and checks
whether differences at equal ages survive changes in interpolation.

[Clocks](clocks.csv) · [Work](work.csv) · [Force moments](shared.csv) · [Common faces](motion.csv) ·
[Shell integrals](shells.csv) · [Regions](regions.csv) · [Totals](totals.csv) ·
[Checkpoints and profiles](inner.tar.xz) · [Checksums](inputs.sha256)

## Why these shells?

[Stationary transfer tests](../../../../accretion-cost/ionization/angular/README.md)
found a large flux discrepancy around face 30 of the accreting cloud.
Time errors peaked in ionizing gas near shell 19. Divide the first
sphere in half radially and the first 35 logarithmic shells in half
in log radius. This covers both the central shock and the original
transfer test region, shells 26–36. Keep the outer 65 shells intact.
That preserves the original mesh at the [cold shell](../pulse/README.md)
that compromised the 202-shell calculation. The dilute convection
problem on that finer exterior remains open.

Every original face radius and initial velocity matches exactly.
The original first positive radius is now the second positive radius.
The last bisected shell ends at 1.36367 × 10¹³ cm. After independent
fits the common support radius is 1.075166 pc enclosing 126.799602 M☉.
The pressure moment divided by the magnitude of the gravity moment is
0.734231 on both meshes. The initial central densities differ by
1.28 × 10⁻¹² fractionally. The original configuration, boundary and
manifest are byte identical.

## First 25 steps

All 26 stored clocks including initialization agree in both words.
Both integrations advance 1.0100067 × 10¹¹ s (3,200.5 years).
Run 101 reaches step 26 earlier by 0.068283 s. We stop the direct
comparisons at step 25. The early work totals through step 12 overlap
the full 25-step interval and should never be added to it. The
comparison sums children within the original shell boundaries before
computing temperature or abundance averages. Each frame is checked
against the checkpoint, gravity and the integrated H₂ luminosity.

| Observable | Run 100 | Run 101 |
|---|---:|---:|
| Central temperature at step 25 (K) | 174.77596865714 | 174.77596865719 |
| Integrated escaping H₂ energy (erg) | 7.78020426532954 × 10⁴³ | 7.78020426532822 × 10⁴³ |
| Signed energy imbalance (erg) | 3.24 × 10³³ | 7.34 × 10³⁴ |
| Accepted Newton iterations | 193 | 193 |
| GMRES iterations | 278 | 258 |
| H₂ transfers | 75 | 75 |
| Rejected attempts | 0 | 0 |
| First step wall time (s) | 82.34 | 343.17 |
| Median wall time, steps 2–25 (s) | 5.91 | 9.98 |

The largest difference in velocity change is 1.12 × 10⁻⁷ cm s⁻¹
at the outer face of original shell 39 on step 15, three shells
beyond the join. It is 0.0623% of the local change on Run 100. The
largest change inside the fitted cloud is −161.71 cm s⁻¹ on both grids.
Face labels in motion.csv count the shells interior to the face.
The origin is omitted. The transfer report numbers the origin as face 1.

The inner 36 shells account for only 4.40 × 10⁻¹⁸ of the net H₂
luminosity at this time. The integrated escape difference is much
smaller than either energy imbalance. The small differences measure
startup consistency only. Rates in the shell tables come from Float32
profiles. The integrated energy comes from the solver's conservation
history. Later comparisons must bracket the same physical age once the
step sequences diverge, and check accretion and radiation across
shared spheres when the transition enters these shells.

## Does the finer core reproduce the cold shell?

The [temperature and IR history](cmb.csv) covers initialization and
100 accepted endpoints through 1.141 Myr. No shell has a gas temperature
below 54.5 K or IR energy below the initial bath. The minimum temperature
is 152.27 K at step 70. At 263,857 and 276,879 years, bracketing the
failed 202-shell run's last age, the minima are 156.50 and 156.26 K.
These are samples at accepted endpoints. The unchanged coarse exterior
does not resolve the convection problem on the finer exterior.

## Scope of the comparison

The two revisions differ in three tracked runtime inputs, the launcher,
experiment command and ABN02 initializer. The audit checks the exact
pair of revisions, paths, launch settings, thread count and shared
input files. All evolution equations are unchanged. The original
[full-grid check](../README.md) continues to require the same revision
for its two starts.

Both runs requested existing compiled modules. The Run 100 process had
a Titan native package image loaded. Run 101 compiled locally while the
workflow test was building a new package image. The compiler appeared
in all 80 main-thread samples during a one-second observation in the
first step. Run 101 reported a 6.74 GB process peak at step 2. The
first step includes compilation but excludes initialization. Timing
differences include machine load and compilation environment.
[Package loading can affect exact replay](../../../../accretion-cost/README.md#replay-environment).
These two runs alone cannot separate roundoff from the grid change.
As a control, a separate 101-shell start on the new revision with its
package image loaded reproduced all 26 original Run 100 checkpoints
through step 25 exactly under `h5diff`. This tests the unrefined path.
The managed restart test also reproduced a two-step 12-shell trajectory
with three logarithmic shells bisected, including its frames and ledgers.
The sustained 137-shell calculation has yet to pass a restart comparison.

## Reproduction

Use Bash and Python 3.12 with HDF5 command line tools in the verification
checkout. The parent archive supplies the previous 202-shell test.
This archive contains both starts, checkpoints and binary frames through
step 26. These slices support analysis only. Keep the original managed
directories for restart.

The longer CMB table records the hash of each original checkpoint.
To verify it from the managed Run 101 directory after step 100,
set RUN101 to that directory and use the environment of the first
block below. Only steps 0–26 are bundled.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/inner
w=$(mktemp -d)
for k in "$d" "$d/.."; do (cd "$k" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$d/../start.tar.xz" -C "$w"
tar -xJf "$d/inner.tar.xz" -C "$w"
python3 -B test/check_inner_start.py "$w/cloud101" "$w/cloud137" "$w/result"
for x in "$w/result/"*.csv; do cmp "$x" "$d/${x##*/}"; done
python3 -B test/check_supported_grid.py "$w/start/cloud101" 12 "$w/start/matched202" 12 "$w/full" --history
for k in shared shells totals; do cmp "$d/../$k.csv" "$w/full/$k.csv"; done
```

```bash
set -eo pipefail
python3 -B test/check_cmb_history.py "$RUN101" 100 "$w/checkcmb.csv"
cmp "$w/checkcmb.csv" "$d/cmb.csv"
```

For a new 137-shell trajectory use solver
`ed0646adb224b9fc80e050593ab8b1f83b91307b` in its own checkout Z,
the [same environment and v1 inputs LIT](../README.md#reproduction)
and Julia 1.12.6. This command includes the operational step and
wall limits of Run 101.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1
zz=$(mktemp -d)
(
cd "$Z"
bin/titan run z19 --cloud-msun 20000 --nz 137 --core-cells 2 --bisect-log 35 \
    --inner-rsun 0.02316917068133499 --rtol 0.0003125 --compatible-gravity-work \
    --cia --matched-ir --support-msun 72.48364088190752 --h2-iteration secant \
    --precond-lw --correct-thermal-groups --existing-cache --h2-tables "$LIT" \
    --out "$zz/cloud137" --every 1 --snap 1 --steps 1200 --wall 57600 \
    --until 3.15576e14 --h2-spectrum racppk --reconstruct-ir \
    --compensated-density --compensated-exchange
)
for file in "$w/cloud137/ck/"*.h5; do
    h5diff -q "$file" "$zz/cloud137/ck/${file##*/}"
done
```

To repeat the default-grid check after building the package image,
use the same Z checkout and the original 101-shell arguments. From the
verification checkout with `w` from the first block and a fresh control
directory, run

```bash
set -eo pipefail
work=$(mktemp -d)
(
  cd "$Z"
  bin/titan run z19 --cloud-msun 20000 --nz 101 --core-cells 1 \
      --inner-rsun 0.02316917068133499 --rtol 0.0003125 --compatible-gravity-work \
      --cia --matched-ir --support-msun 72.48364088190752 --h2-iteration secant \
      --precond-lw --correct-thermal-groups --existing-cache --h2-tables "$LIT" \
      --out "$work/control" --every 1 --snap 1 --steps 25 --wall 1200 \
      --until 3.15576e14 --h2-spectrum racppk --reconstruct-ir \
      --compensated-density --compensated-exchange
)
python3 -B test/check_inner_start.py "$w/cloud101" "$w/cloud137" "$work/check" --control "$work/control"
```
