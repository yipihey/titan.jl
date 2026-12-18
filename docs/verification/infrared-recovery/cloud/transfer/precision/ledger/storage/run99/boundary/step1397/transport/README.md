# How a shell energy correction changes infrared transport

The [follow-up tests](projection/README.md) compare three attempts
to preserve equilibrium, test early responses to localized emission
and isolate spatial errors in angular direction and along each ray.

The [earlier coupled comparison](../comparison/README.md) found an
increasing IR difference on refinement. Two finer replays confirm it.
An isolated test shows how the shell energy correction feeds back into
the angular history. A trial that keeps the correction in local storage
alone **fails a transparent pulse test**. No change to a managed run
or the physical model follows from these diagnostics.

[Trial archive](length.tar.xz) · [Flux profiles](flux.csv) ·
[Gas and radiation changes](profiles.csv) · [Work](work.csv) ·
[Correction counts](corrections.csv)

## Does the difference persist?

Each trial covers 8262.454572 s from Run 99 checkpoint 1396. All use
the second continuum correction at unchanged tolerances. Each of
the new runs used one Julia thread and one BLAS thread. The sixteen
substeps required 548 GMRES iterations and 81 H₂ transfers with no
rejections. The timed steps took 457 s including 76 s compilation.
Peak process RSS reached 3.29 GB. The second correction never ran
at four or more subdivisions because the first sufficed.

The [peak difference](peak.csv) in time-averaged gas-frame IR flux
is at face 33 in every pair. Divide by the maximum absolute mean on
the finer grid. The [stage samples](stages.csv) use TR-BDF2 quadrature
and the [half intervals](halves.csv) use exact common target clocks.
Flux is in erg cm⁻² s⁻¹ throughout. Neither pressure work nor
advection enters this gas-frame comparison.

| Substeps | Relative change | First half change | Second half change |
|---|---:|---:|---:|
| 1 to 2 | 0.00400% | unavailable | unavailable |
| 2 to 4 | 0.00709% | 44,996 | 44,222 |
| 4 to 8 | 0.01130% | 71,802 | 70,370 |
| 8 to 16 | 0.01501% | 95,463 | 93,324 |

The early response to the checkpoint cannot explain the second half
by itself. Between eight and sixteen subdivisions the largest endpoint
changes are 6.14 × 10⁻⁵ K in temperature, 2.60 × 10⁻⁸ in the fraction
of hydrogen nuclei in H₂ and 1.87 × 10⁻⁵ erg cm⁻³ in IR energy density.
These differences do not bound the error over a long calculation.

## Where does the timestep enter?

Freeze the [medium](medium.csv), scattering and work sources, and
interior comoving moments at 1396. The angular weight at face 33
is 0.98720. At fully tied faces use the formal ray power as the
laboratory power. At other faces recover the laboratory target from
the saved comoving flux and recomputed pressure work. Compare the
formal prediction **before** replacing it with this target. This is
a prescribed transport test. Neither gas nor moment equations are
solved again.

The [responses](response.csv) each cover a single step of the indicated
duration. The steady direct field comes from independent high precision
chord integrals. For matching and rescaling use the stationary limit
of the corresponding operator, with time depth across the diameter
at most one binary64 relative spacing. For each starting field compare
the first implicit stage to its own stationary flux.

* Direct rays and rays with outgoing gains alone preserve their steady
  solutions. At fully tied faces the largest changes are below
  5.1 × 10⁻¹⁶ of the corresponding peak.
* Applying the shell rescaling to the stored angular means changes
  the next prediction even with fixed gas. At face 33, the first
  stage changes by +29,705 for a full step and +394,006 for a
  sixteenth. Starting with the actual checkpoint gives +30,117 and
  +398,163. These lab-frame predictions isolate a mechanism. They
  are not quantitative estimates of the coupled error.
* In the [one-shell tests](influence.csv), undoing just shell 32's
  rescaling in the synthetic steady history changes the sixteenth-step
  discrepancy from +394,006 to −88,394. The correction is 0.218% of
  that shell's corrected energy density. The neighboring shells partly
  offset it. Individual responses need not add linearly.

The correction changes the stored half-chord means. The next formal
sweep uses those means to reconstruct incident radiation under the
prescribed emissivity. A scalar change to a mean can therefore become
a directional contribution at the following stage.

## Why a local store fails

Use the same outgoing gains. Keep the difference d between the scalar
and angular energy densities outside the ray history. For stage length
h in cm and extinction χ in cm⁻¹ the trial uses

    d_new = (d_old + h D) / (1 + h χ)

D is the outer minus inner difference of (formal minus target power)
after subtracting the gain already propagated into the shell, divided
by c and shell volume. The [independent balance](scalar.csv) uses
total storage, target power divergence, emission and extinction.
The largest residual divided by the sum of absolute terms is below
7 × 10⁻¹⁶. The steady flux is preserved. Starting at d = 0, the
analytic solution after one extinction time in shell 32 is
d_steady (1 − exp(−1)). The observed order from 16 to 32 steps
is 2.004. This verifies the prescribed scalar equation only.

In a transparent region with no mismatch D and no extinction this
equation keeps d forever. To test escape, place the same positive
excess as an isotropic pulse in shell 32 on a uniform CMB background
or store it all in d. Turn off material terms in this vacuum benchmark.
Every photon must leave the sphere inside face 33 within 2r/c =
323.650 s. No excess enters. The exact remaining fraction is zero.

| Radial and impact subdivisions | Ray fraction at 128 steps | Separate scalar |
|---|---:|---:|
| 1 | 0.08439 | 1 |
| 2 | 0.05817 | 1 |
| 4 | 0.03435 | 1 |

The [pulse tests](release.csv) refine the first 32 shells and their
impact annuli together. The coarse time partitions include negative
TR or endpoint intensities. Those trials would fail the usual solver
positivity check. No clipping or retries are used here. At 128 steps
all three grids pass positivity. Time refinement alone does not resolve
the pulse on the original mesh. This discontinuous vacuum benchmark
does not measure the error of the cloud flux directly.

A replacement must transport the correction, preserve the stationary
limit, and pass both conservation and pulse tests before a coupled
trial. Neither deleting the correction nor leaving it in a local
reservoir meets these requirements.

## Reproduction

Use the [same solver and inputs](../comparison/README.md#reproduction)
with Python assertions enabled and Bash. Extract into an empty workspace.
These are experimental states. Keep them separate from managed runs.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
f=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/step1397
g="$f/transport"
w=$(mktemp -d)
for dir in "$f" "$f/comparison" "$g"; do (cd "$dir" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$f/surge.tar.xz" -C "$w"
tar -xJf "$f/comparison/trials.tar.xz" -C "$w"
tar -xJf "$g/length.tar.xz" -C "$w"
ln -s "$w/finer/8" "$w/candidate/8"
ln -s "$w/finest/16" "$w/candidate/16"
python3 -B test/check_precision_ir_length.py "$w/surge" "$w/candidate" "$w/final" "$w/check"
for x in "$w/check/"*.csv "$w/final/medium.csv"; do cmp "$x" "$g/${x##*/}"; done
```

To recompute the new data with Julia 1.12.6 use the same shell.
N is the solver at 0db9254212b418d7c7093a24365c0016fb078801.
Timing and peak RSS depend on compilation and other work.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
b=(julia --project="$N" --startup-file=no --compiled-modules=existing -t1)
"${b[@]}" -O1 test/precision_ir_length.jl "$LIT" "$w/surge" "$w/control"
for x in "$w/control/"*.csv; do cmp "$x" "$w/final/${x##*/}"; done
for p in 8 16; do
    "${b[@]}" test/precision_defect.jl --observe --single "$LIT" "$w/surge" "$w/new$p" 1397 "$p"
    for x in "$w/new$p/$p/"*.h5; do h5diff -q "$x" "$w/candidate/$p/${x##*/}"; done
    for name in sequence stage radiation; do
        cmp "$w/new$p/$p/$name.csv" "$w/candidate/$p/$name.csv"
    done
done
```
