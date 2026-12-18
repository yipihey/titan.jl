# The expensive accretion retry after Run 100 step 1250

**The atomic correction avoided both Newton retries.** Over
10,806.772213 s of physical time it reduced GMRES iterations from
707 to 89. The largest endpoint temperature difference was 0.0167 K.
This comparison uses separate solves starting at a single verified
checkpoint. It tests the [same correction](../retry/exchange/atomic/solver/README.md)
as the earlier experiment at step 1143. The live solver was unchanged.

The [fixed-clock comparison](fixed/README.md) isolates the correction
from the effect of longer steps. It also checks the restart and
shows why the low energy error here needs further refinement tests.
The [longer replay](interval/README.md) extends the same comparison to
2.65 days and checks accretion, radiation and H₂ sensitivity.
The [managed trial at step 1454](managed/README.md) tests the atomic
response together with the optimized line solver and checkpoint writer.

[Control and discarded work](control.csv) · [Totals](effort.csv) ·
[Accepted gas checks](bands.csv) · [Local radiation residuals](local.csv) ·
[Final states](profiles.csv) · [IR flux](flux.csv) ·
[Inputs, schedules and checkpoints](trial.tar.xz) · [Checksums](inputs.sha256)

## Isolating a difficult step

Step 1251 cost 552 GMRES iterations. We chose this interval to study a failure.
It cannot establish the average cost of accretion. We used the next
four accepted steps as the reference interval so that the original
8,645.417770 s proposal fits without clipping. Only the common endpoint
constrains the adaptive calculations. The controller, gas checks,
H₂ transfer, boundary and acceptance tolerances are unchanged.

The fresh baseline workspace reproduced **all four checkpoints**
including the radiation history and the controller under h5diff. The
first step ran one extra H₂ transfer in place of one cache hit. The
total request count was unchanged. The saved stage counts attribute
35 of the first step's 552 linear iterations to its accepted H₂ stages.
The other 517 fall outside those stages. This count includes rejected
attempts and would include a discarded stage retry in the accepted
attempt. The original solver
accepted 6 of 86 local corrections on that step. Repeating the coupled
solve can be expensive when a local correction fails the gas check.

The candidate includes the fixed-population atomic line derivative
in its local thermal correction. It accepted the original proposal
with four successful local corrections, 10 Newton iterations and 51
linear iterations. The second step was limited by the comparison clock.
Its next proposed interval therefore depends on the chosen endpoint.

| Quantity over the full interval | Baseline | Candidate |
|---|---:|---:|
| Accepted steps | 4 | 2 |
| Newton iterations in accepted attempts | 40 | 18 |
| GMRES iterations including retries | 707 | 89 |
| H₂ transfers in fresh workspace | 25 | 11 |
| Successful local corrections / calls | 18 / 105 | 8 / 8 |
| Peak time error estimate | 0.0640 | 0.3311 |
| Largest gas residual / tolerance | 0.810 | 0.371 |
| Integrated signed radiation residual (erg) | 2.92 × 10³⁷ | −4.91 × 10³⁶ |
| Gross radiation residual (erg) | 1.51 × 10³⁸ | 3.35 × 10³⁷ |
| Sum of absolute energy imbalances / H₂ escape | 6.57 × 10⁻⁶ | 5.36 × 10⁻⁷ |
| Sum of absolute escaped minus held H₂ energy (erg) | 2.28 × 10²⁹ | 1.50 × 10³⁰ |

Both trajectories emitted 2.13305 × 10⁴⁰ erg in H₂ lines. The larger
candidate discrepancy between escaped and held energy amounts to
7.04 × 10⁻¹¹ of this energy. The gas check reconstructs both accepted
stages per step. It does not diagnose individual rejected stages.
Each radiation budget is reconstructed independently from the stage
equations. Local residuals remain appreciable compared with the energy
stored in individual groups. The peak local gross ratio falls from
0.561 to 0.309, both in the 0.7551–11.2 eV group. The post columns
in the local and band reports describe an extra continuum correction
on a copy of each accepted stage.

At equal final time the maximum local fractional changes were
8.08 × 10⁻⁷ for temperature and 1.32 × 10⁻⁶ for density. The largest
absolute change in the fraction of H nuclei in H₂ was 1.52 × 10⁻⁶
in shell 22. The largest difference in the mean gas-frame infrared
flux was 3.62 × 10⁴ erg cm⁻² s⁻¹ at interior face 33, 5.76 × 10⁻⁵ of
the peak. [That face](../angular/README.md) remains sensitive to the
radiation discretization. This comparison changes the accepted time
sequence as well as the correction. It cannot separate these effects.

The baseline spent 374.15 s inside the integrator including 76.75 s
of compilation. The candidate spent 463.85 s including 404.85 s of
compilation. Subtracting the reported compilation times gives about
297 and 59 s. This is a cost estimate from one interval with different
package image environments. The 3.28 and 6.57 GB peak resident sizes
also include compilation. A longer run with warmed code and further
time refinement is needed to establish the performance and accuracy.

## Reproduction

Use Python 3.12 and HDF5 command line tools in the verification checkout.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/trial.tar.xz" -C "$w"
python3 -B test/check_adaptive_exchange.py "$w" "$w/report"
for f in control effort bands local flux profiles; do cmp "$d/$f.csv" "$w/report/$f.csv"; done
```

To repeat the integrations, set H, A and LIT as for the
[earlier trial](../retry/exchange/atomic/solver/README.md#reproduction).
Use Julia 1.12.6, H at `d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb`
and A at `3f74452f5b3b64490e2eb09995f4763f9692da43`. Timings,
allocations and resident sizes vary between processes. The control
must reproduce its checkpoints. An environment that changes the
control requires a separate investigation.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
mkdir "$w/repeat"
cp -R "$w/span" "$w/repeat/span"
replay_trial() {
    julia --project="$1" --startup-file=no --compiled-modules=existing -t1 \
        test/precision_defect.jl --exchange --native --adaptive \
        "$LIT" "$w/repeat/span" "$w/repeat/$2" 1250 1254
}
replay_trial "$H" baseline
replay_trial "$A" native
python3 -B test/check_adaptive_exchange.py "$w/repeat" "$w/rechecked"
for f in control bands local flux profiles; do cmp "$d/$f.csv" "$w/rechecked/$f.csv"; done
```

To extract the original comparison interval from the managed Run 100
directory, use a fresh destination outside the run.

```bash
python3 -B scripts/cloud_slice.py "$RUN100" 1250 1254 "$w/original"
diff -qr "$w/original" "$w/span"
```
