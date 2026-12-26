# Transport of nearly constant species at step 769

**Keep this as a trial.** Solver 1992128a branches from f441d875.
The [same cloud](../README.md) advanced 140.87089174686056 s
from checkpoint 768 in one free step or two equal steps. All paths
ended at the same two-part clock. No accepted state was repaired.

| Steps | Changed values, control → trial | Signed imbalance, control → trial (erg) | GMRES, control → trial |
|---|---:|---:|---:|
| 1 | 18 → 0 | +3.698e34 → −2.746e33 | 53 → 50 |
| 2 | 13 → 0 | −4.421e34 → −5.192e34 | 85 → 84 |

[Counts](changes.csv) compare each endpoint to checkpoint 768 for
the p, d and He-4 nuclear abundances in shells 200–209 (30 entries).
The other columns compare trial and control over the **whole grid**.
They give maximum relative differences for temperature and stored
high-word density, and maximum absolute differences for the chemical
fractions. The total escaped H₂ energy differed by at most 1.7e−14
in relative terms. [Substeps](substeps.csv) had identical Newton counts
to the [control](../substeps.csv). The timing samples have different
compilation histories and cannot establish a speedup.

## Arithmetic

The original mass equation retains a density remainder. Its tracer rows
instead subtract rounded products of mass and fraction. For old fraction
q₀ and current fraction q, expand the conservative transport row as

    q₀ R_mass + m (q − q₀)/dt + F_out (q_out − q₀) − F_in (q_in − q₀)

Here F is the signed mass flux. This retains the full mass residual
during Newton iteration and uses the current rounded mass only on the
change in fraction. Mixing and reaction terms stay unchanged. For the
TR stage g and initial stage n, expand the BDF history around q_g as

    q* = q_g + B m_n (q_g − q_n) / m*

These identities preserve constant fractions in the transport arithmetic.
Only runs with compensated density use them. There is no renormalization.
The [integrated ledger](resolution.csv) still worsens by 17% in absolute
magnitude for two half-steps. Exact endpoint agreement of these tracers
cannot by itself establish energy convergence or long-term accuracy.

### Remaining temperature sensitivity

Two half-steps minus one full step change the signed imbalance by
−4.917e34 erg. [Storage in shells 200–209](storage.csv) changes by
−4.964e34 erg. Of the −4.946e34 erg gas specific-energy contribution
in these shells, the [temperature differential](outer.csv) predicts
−4.528e34 erg (92%). Nuclear composition contributes zero and the
other EOS inputs together predict +2.593e30 erg. Shell 208 alone
contributes −3.653e34 erg to the temperature differential for a
−5.662e−11 K change. The tangent is a local estimate. See the
[separate frozen equation test](../../README.md#can-a-nearby-temperature-close-the-gas-equation)
for the effect of finite energy spacing at earlier steps.
Exclude Run 107 steps 1180 and 1182 from timings for these checks.

## Reproduce

Use the [control replay](../README.md) in `$out`, its pinned inputs
and Julia 1.12.6. Set `$tr` to a fresh checkout of 1992128a with the
same Manifest.toml as the control, and `$trial` to an unused path.
Run from the audit checkout. The [reference hashes](trial.csv) identify
the original free trial and its input. Compare HDF5 contents across
replays since file metadata can differ.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
julia --project="$tr" --startup-file=no -t1 scripts/graded_tracers.jl "$LIT" "$B" "$trial"
h5diff -q "$trial/trial.h5" "$trial/769/bins-1.h5"
python3 -B scripts/graded_tracers.py "$B" "$out" "$trial/769" | cmp - "$d/tracers/changes.csv"
julia --project="$tr" --startup-file=no --compiled-modules=existing -t1 scripts/graded_front_storage.jl "$LIT" "$B" "$trial/769" "$trial/terms" "$trial/trial.h5"
python3 -B scripts/graded_front_storage.py --trial "$trial/terms/increments.csv" | cmp - "$d/tracers/storage.csv"
cmp "$trial/terms/outer.csv" "$d/tracers/outer.csv"
python3 -B -m unittest test.test_graded_front_error
```

In the trial checkout, `julia --project=. test/test_density_storage.jl`
passed 78 checks. The smoke, workflow, solver (12,778 checks) and
production (518 checks) tiers of `bin/titan test` passed, as did a
12-zone two-step Eulerian run. These general checks complement the
compensated-density replay. Run 107 lent its core during step 1179.
Exclude that step from timing comparisons.
