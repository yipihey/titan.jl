# Does correcting the stored IR field send a signal too soon?

Three experimental corrections preserve a prescribed steady field and
release the old intensity into vacuum. **All three introduce an early
response to changes in emission.** A test that records the correction
actually applied avoids much of this error. It still leaves spatial
transport error. In a separate direct-ray benchmark subdividing just
the affected paths resolves most of that error with 13–17% more
segments. No change to the running solver follows from these trials.

[Experimental checkpoints and probes](projection.tar.xz) ·
[Input and result checksums](inputs.sha256) ·
[Earlier equilibrium and pulse tests](../README.md)

The [coupled chord refinement test](chords/README.md) checks both
initial history choices and the memory cost of the finer paths. The
time-averaged flux at face 33 remains sensitive to the step size.

The [accepted projection experiment](tracked/README.md) recovers
the actual correction by replaying the preceding step. It compares
two rules for carrying that correction forward and checks both early
signals and release into a transparent medium.

## Direct spatial test

Use the medium at Run 99 step 1396, a 54.5 K incident bath, and the
stationary solution of the angular equation on each grid. Hold all
coefficients fixed except for doubling the excess emissivity in one
shell. Compare the flux at face 33 against a simultaneous unchanged
control. The prescribed change lasts one eighth of the shortest
possible transit time, 5.964 s for shell 34 and 8.163 s for shell 30.
The exact change at the observer is zero. The implicit equations
can still transmit a small numerical signal. These tests have no
moment constraint, pressure feedback or rescaling.

The [measured changes](spatial.csv) at 32 TR-BDF2 steps are in
erg cm⁻² s⁻¹. Positive flux points outward. Segment counts are per
direction. The count gives the size of angular history, not total RSS.

| Refinement | Shell 34 | Segments | Shell 30 | Segments |
|---|---:|---:|---:|---:|
| Original | −2,699,932 | 5,151 | +2,082,470 | 5,151 |
| 8× angular only | −2,719,623 | 41,208 | +2,071,270 | 41,208 |
| 8× radial and angular locally | −7.03 | 7,503 | +0.000323 | 8,385 |
| 8× chord history locally | −6.73 | 5,844 | +0.000329 | 6,033 |
| 16× chord history locally | −0.0000184 | 6,636 | 0 at output precision | 7,041 |

The radial split inserts spherical faces and impact annuli between
shells 32–34 or 30–33 inclusive. The chord split keeps every original
ray, impact area, turn and shell length. Each affected half chord gets
equal path pieces within its original shell. Their intermediate
vertices are not spherical faces. Use powers only on original faces.
The pure angular comparison divides every impact annulus uniformly
in tangent half-height. Every subcell inherits the parent coefficients.
The original grid is reproduced identically at one subdivision in all
three cases. The counts and split factors are experimental. This test
does not select a resolution for the cloud, and it does not test the
accuracy of the signal after arrival.

## How the three reconstructions work

All keep the complete scaled ray history. Just before the transient
sweep, subtract a candidate stationary excess with shell mean d.
The existing shell projection uses the divergence of the difference
between formal and target powers, accounting for the gain already
propagated from the inner face. Subtracting d from the old mean
reduces the storage input by d/h where h = c θ Δt. Restore exactly
d/(1 + h χ) in the correction to the new mean for extinction χ.
Check the balance independently using the original and final
intensities, both stored words, and the actual laboratory powers.

* **Reference** computes the steady field for the instantaneous
  material and moment targets across the entire grid. It divides the
  unpropagated power mismatch per unit volume and c by χ. In a fully
  tied region this mismatch vanishes. A nonzero mismatch at zero
  extinction makes the steady reference singular.
* **Adjacent** infers the fraction b of each total stored intensity
  due to the projection. Along a half chord of depth x, the steady
  exit changes by −exp(−x) M b / w, for total mean M and
  w = (1 − exp(−x))/x. Thus the net power difference Δ at each face
  depends linearly on the two adjacent fractions. In shell k solve
  χ V J b = Δ_outer − weight_inner Δ_inner, where J is the total
  saved angular mean, V is volume and Δ uses power divided by c.
  The inner weight is the existing thin-flux weight after the gain.
  Set Δ to zero on fully tied faces. This gives a tridiagonal solve.
  It still couples the shells within the transition.
* **Prior** estimates the adjacent fractions once from the physical
  state before each step. Both stages use these fractions on their
  respective histories. The trial retains the fraction of the old
  extinction still present, min(1, χ_new/χ_old), taking zero for
  vacuum. This experimental rule releases all radiation when the
  material disappears and never adds a past correction when opacity
  rises. It has a derivative kink at equal extinctions. It has not
  been validated for partial transparency or extrapolated histories.

All methods are process-local probes. The source and compilation
settings are pinned in the reproduction steps. Invalid estimates can
halt a probe. They do not silently revert to a different method.

## Which tests distinguish them?

In the [steady test](steady.csv) all three preserve face 33 to
roundoff across eight durations. In the abrupt vacuum test all
return identical powers and histories to the ordinary unprojected
vacuum sweep at three durations. This checks the release mechanism
alone. The vacuum sweep still has [spatial error](../README.md).

For the [one-stage tests](signals.csv), depth is the source-to-face
gap divided by the implicit length h. A change in shell 40 at depth
128 gives a spurious +35,811 in the global reference. The adjacent
and prior estimates give zero at output precision. Moving the source
to shell 34 exposes a −3,326,631 error in the adjacent method. The
prior estimate still gives zero. All trials use the same fixed gas
and prescribe the comoving flux where the angular constraint is
incomplete. The measured quantity is the predicted lab-frame flux
before replacing it by the prescribed value.

The [repeated tests](front.csv) keep the source on. For two full
steps shorten the **total** time to 1/2048 of the gap crossing. From
shell 34, the original method changes the flux by −7,308. Inferring
the projection from the previous state gives −3,332,440. Reusing
the actual previous endpoint projection fraction gives −7,634.
From shell 30 the respective values are +0.623, +1,195,940 and
+0.723. Inference merely delays the spurious response. Tracking
the known correction avoids the large error introduced by inference
but leaves a measurable early signal. This last test starts from a
synthetic stationary history with known projection, holding the
fraction fixed within each step. An old managed checkpoint does not
contain that fraction. A restartable implementation would need to
save and verify it. These prescribed tests do not authorize deriving
it by patching old checkpoints.

## Coupled replay

The [previous second-pass solver](../../comparison/README.md) is the
control. Each replay uses the full coupled equations and the unchanged
checkpoint at 1396. Every run reached the same clock 8262.454572 s
later. Each two-step trial reproduced the complete endpoint after
restarting from its own halfway checkpoint with a fresh workspace.
No trial needed a rejected timestep. The table gives the maximum
absolute difference between time-averaged comoving IR flux profiles
over all faces. These fluxes exclude pressure work and advection.

| Method | One to two steps | Two to four steps | Peak face at last comparison | Four-step GMRES | Sum of absolute energy imbalances (erg) |
|---|---:|---:|---:|---:|---:|
| [Control](control/peak.csv) | 25,152 | 44,609 | 33 | 153 | 1.24 × 10³⁵ |
| [Reference](reference/peak.csv) | 217 | 232 | 34 | 181 | 9.69 × 10³⁴ |
| [Adjacent](adjacent/peak.csv) | 217 | 64.9 | 35 | 162 | 1.42 × 10³⁵ |
| [Prior](prior/peak.csv) | 506 | 452 | 35 | 168 | 9.81 × 10³⁴ |

The [gas differences](differences.csv) from the control at each
partition stay below 4.16 × 10⁻⁵ K and 2.31 × 10⁻⁸ in the hydrogen
fraction in H₂. The [flux differences](flux.csv) between methods are
much larger than the differences under refinement for the experimental
methods. The [timing](work.csv) excludes in-step compilation from
net_s. Four steps took 105–114 s on a shared machine with one worker
and one BLAS thread per trial. The three reconstructions each required
more linear iterations than the control over four steps. None is a
verified speedup. The large improvement in timestep agreement does
not establish transport accuracy in light of the source tests above.

## Reproduction

Use Bash, Python with assertions, Julia 1.12.6 and the
[same inputs and solver](../../comparison/README.md#reproduction).
Use N at 0db9254212b418d7c7093a24365c0016fb078801 and set LIT to the
table directory. Trial HDF5 files do not encode the process-local
method. Never resume a managed calculation from this archive.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
f=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1397
g="$f/transport/projection"
w=$(mktemp -d)
for d in "$f" "$f/comparison" "$f/transport" "$g"; do (cd "$d" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$f/surge.tar.xz" -C "$w"
tar -xJf "$f/comparison/trials.tar.xz" -C "$w"
tar -xJf "$g/projection.tar.xz" -C "$w"
python3 -B test/check_ir_reference.py "$w/surge" "$w/candidate" "$f/transport" "$w" "$w/check"
for x in "$w/check/"*.csv "$w/check/"*/*.csv; do cmp "$x" "$g/${x#"$w/check/"}"; done
```

To regenerate the measurements in fresh Julia processes, continue
in the same shell. Timings and peak memory are machine dependent.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
b=(julia --project="$N" --startup-file=no --compiled-modules=existing -t1)
r="$w/recompute"
mkdir "$r"
"${b[@]}" -O1 test/check_ir_reference.jl "$LIT" "$w/surge" "$r/probes"
for x in "$r/probes/"*.csv; do cmp "$x" "$w/probes/${x##*/}"; done
for name in reference adjacent prior; do
    "${b[@]}" test/precision_defect.jl --observe "--ir-$name" --single "$LIT" "$w/surge" "$r/$name" 1397 1 2 4
    for x in "$r/$name/"*/*.h5; do h5diff -q "$x" "$w/${x#"$r/"}"; done
    for x in "$r/$name/"*/{sequence,stage,radiation}.csv; do cmp "$x" "$w/${x#"$r/"}"; done
done
```
