# Specializing excess transport in an opaque continuum

The [trial patch](trial.patch) inlines a reduced version of the signed
excess calculation when both transmissions round to zero and the added
line depth a is positive and finite. As in the [attenuation study](../attenuation/README.md),
the transmission change is negative zero and the path-mean change is
−a/(a+c) times the continuum weight, preserving operation order.
The second mean weight uses the original comparison because a+c can
round to c. Both source orderings remain necessary. The general path
still handles gain, zero depth and nonfinite line depth.

Two alternating [warm pairs](timings.csv) per checkpoint include the
population solve and diagnostics. The external module is the candidate
(`base_s`), the project is the control (`trial_s`). All [nine fields](fields.csv)
matched bit for bit on warmup and both pairs, including continuum energy
and luminosity. Iteration statistics and measured warm allocation bytes
agreed. The population check also used the archived state.

| Run and step | Control s | Specialized s | Change |
|---|---:|---:|---:|
| 106 / 705 | 1.8921 | 1.8926 | +0.03% |
| 106 / 166 | 0.9894 | 1.0680 | +7.95% |
| 108 / 600 | 12.5642 | 12.2027 | −2.88% |

The finer dense case improved in both pairs. The early result is sensitive
to a single slow measurement. Two pairs on a shared machine cannot establish
a general advantage. Duplicating the source and cancellation logic would
add maintenance risk. Keep the existing kernel. No coupled step used this
change. Exclude Run 107 step 1020 from timing analysis because the offline
worker borrowed its CPU slot for 290 s.

Use checkout 523a59d0 with the original Manifest and Julia 1.12.6. Set
F and Q to the two run directories, LIT to the table root and OUT to a
fresh directory. The patch applies only inside the external module.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
git archive HEAD src/kinetics | tar -xf - -C "$OUT"
patch="$PWD/docs/verification/graded-transfer/profile/opaque/excess/trial.patch"
(cd "$OUT" && git apply --unidiff-zero "$patch")
julia --project=. --startup-file=no --compiled-modules=existing -t1 scripts/compare_h2_sweeps.jl "$OUT" "$LIT" "$OUT/pairs" 2 "$F" 705 "$F" 166 "$Q" 600
```
