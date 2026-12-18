# An adaptive replay of 2.65 days of accretion

Starting from Run 100 step 1250 and landing on the two-word clock of
step 1292, the atomic correction took 15 steps and 826 GMRES iterations.
The original trajectory used 42 steps and 5409 iterations. Both retain
the incoming CMB, time-dependent infrared transfer and the same six
radiation groups. No tolerances changed. The [shorter comparison](../fixed/README.md)
separates the solver change from the effect of timestep selection.
The two runs here follow their own adaptive schedules.

[Work and energy](effort.csv) · [Trial costs](trial.csv) ·
[Control iterations](control.csv) · [Profiles](profiles.csv) ·
[Fixed radii](rates.csv) · [Lyman–Werner](lw.csv) ·
[Gas and bands](bands.csv) · [Local residuals](local.csv) ·
[Input and trial checkpoints](replay.tar.xz) · [Checksums](inputs.sha256)

## What changed

| Over 228664.230787 s | Run 100 | Trial |
|---|---:|---:|
| Rejections by Newton / time estimate | 13 / 0 | 0 / 0 |
| Newton iterations in accepted attempts | 635 | 154 |
| H₂ transfers / reuses | 224 / 50 | 76 / 14 |
| Peak time estimate | 0.2823 | 0.6605 |
| Gross continuum residual (erg) | 2.11 × 10³⁹ | 5.86 × 10³⁸ |
| Signed continuum residual (erg) | +3.40 × 10³⁶ | −4.55 × 10³⁷ |
| Sum of absolute energy imbalances / H₂ escape | 2.74 × 10⁻⁶ | 9.21 × 10⁻⁷ |
| Sum of absolute differences of emitted and held H₂ energy (erg) | 4.60 × 10³¹ | 3.19 × 10³² |

The control recorded 3244 linear iterations in accepted stages, plus
2165 outside them. The trial accepted 60 of 63 local corrections.
The final two steps were constrained by the target clock. The first
trial step pays for a fresh line workspace. The two solvers spent
2558 and 873 s in recorded steps. The trial includes 401 s of compilation,
43.2 GB of cumulative allocations and a process peak of 7.22 GB.
These costs include instrumentation and different compilation histories.
Use the iteration counts to compare work. No steady production runtime
or memory reduction has been established.

Maximum endpoint differences were 0.2033 K in shell 21, 42.9 cm/s
at face 20 and 1.404 × 10⁻⁵ in the fraction of hydrogen nuclei in H₂
in shell 22. The maximum infrared flux difference at face 33 was
5.31 × 10⁻⁵ of the reference maximum. The measured mass gain inside
face 21 (2.18442 × 10¹¹ cm) gives 0.1140480 and 0.1140494 M☉/yr,
respectively. The whole cloud gains just 3.64616 × 10⁻⁶ M☉ during
the interval. At fixed radius, integrate density including its
compensated remainder from the origin, subtract the initial mass,
and divide by elapsed time. This accounts for redistribution of
existing gas. The total gain agrees with the prescribed mass inflow
to a relative difference below 1.1 × 10⁻¹⁴ on both paths.

## Limits of the improvement

Both runs emit 4.51352 × 10⁴¹ erg in H₂ lines. The larger mismatch
with the energy used by the gas in the trial is about 7.1 × 10⁻¹⁰ of
this total. The maximum accepted gas residual in the trial reaches
0.968 of tolerance. The peak local gross radiation residual divided
by stored group energy is 1.222 in the original at step 1280 and
0.738 in the trial at trial step 1254. Both peak in shell 17 in
group 2 (0.7551–11.2 eV). This ratio measures the size of residuals
before cancellation relative to local storage. It does not directly
measure an error in gas temperature or total radiated energy. The
signed continuum residual grows in magnitude even as the absolute
sum decreases. These findings and the [refinement test](../fixed/README.md)
leave radiation accuracy open.

The LW calculation uses the [fixed endpoint response](../../../../../../test/check_lw_limits.py).
Multiply the direct shielded loss rate per molecule by the accepted
step duration and the local H₂ fraction. This estimates the first-order
effect of a 100% LW energy error with gas and columns fixed. The maximum
trial value is 5.70 × 10⁻⁶ including the hot extrapolation. In the
10–10000 K range it is 3.26 × 10⁻¹². These are per-step sensitivities.
They omit feedback and cannot rule out intermediate peaks. No band was
disabled or downweighted. The control and trial step numbers refer to
different physical times after the initial state.

## Reproduction

Use the [parent environment](../README.md#reproduction). The archive
includes the managed interval and the trial's own checkpoints.
The analysis checks the exact clocks, proposals, rejections, positivity,
gas residuals and budgets. Standard Python assertions must be enabled.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction/interval
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/replay.tar.xz" -C "$w"
python3 -B test/check_atomic_interval.py "$w/span" "$w/native" "$w/report"
for f in "$w/report/"*.csv; do cmp "$f" "$d/${f##*/}"; done
```

To recompute, set A to `3f74452f5b3b64490e2eb09995f4763f9692da43`
and LIT to the original v1 table directory. Machine costs vary.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
julia --project="$A" --startup-file=no --compiled-modules=existing -t1 \
    test/precision_defect.jl --exchange --native --adaptive \
    "$LIT" "$w/span" "$w/repeat" 1250 1292
python3 -B test/check_atomic_interval.py "$w/span" "$w/repeat" "$w/check"
for f in bands control local lw profiles rates; do cmp "$d/$f.csv" "$w/check/$f.csv"; done
for k in {1251..1265}; do
    h5diff -q "$w/native/trial-$k.h5" "$w/repeat/trial-$k.h5"
done
```
