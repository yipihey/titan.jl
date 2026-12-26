# Can tighter Newton convergence recover the net H₂ source?

**No consistent improvement appeared at step 706.** Run 106 spans a
steep chemical transition here. The [time refinement](../README.md)
showed small changes in the endpoint and large changes in the raw net
source. These tests leave the live calculation and its chemistry intact.

## Equal physical time

The [uncapped control](work.csv) reproduces the saved state including
the rejection. All trials start at the same [checkpoint](inputs.csv).
The remaining three cap the proposal at the original accepted 411.763 s.
That duration is known retrospectively. The cap measures retry cost and
does not provide a predictive timestep controller.

| Newton tolerance | Accepted Newton iterations | GMRES iterations including retries | H₂ transfers | Wall s |
|---|---:|---:|---:|---:|
| 1e−6 with rejection | 11 | 80 | 12 | 129.44 including 79.40 compilation |
| 1e−6 capped | 11 | 41 | 6 | 23.49 |
| 1e−7 capped | 13 | 59 | 6 | 25.99 |
| 1e−8 capped | 13 | 59 | 6 | 26.11 |

The uncapped replay starts with an empty transfer cache. Only the last
three calls are warm. These are single measurements on a shared host.
The two tighter settings gave identical [recorded shell results](balance.csv).
In shells 12–19 the maximum absolute xH₂ shift from the original was
4.22e−15. Yet the original shell 15 gap of +0.007009 became −0.003974
and the shell 14 gap grew from +0.05233 to +0.06462. Reducing the
global tolerance is expensive and cannot guarantee a useful net source.

The solver normalizes residuals using Jacobian row scales. A small
scaled residual in a fast reaction can coexist with a large residual
in fraction units. The column `gap` subtracts the integrated chemical
contribution from the one inferred using abundance and transport.
Independently, integrate the two unscaled H₂ continuity residuals
with their stage weights, divide by final shell mass and subtract
x₀ times the relative mass residual. The two evaluations agree to
2.2e−16 over all 32 rows. In shell 15 the TR stage contributes
+0.006311 and the BDF stage +0.000698 in the original replay.

## Arithmetic at fixed inputs

The [channel comparison](rates.csv) uses eight shells at six endpoints.
Let a be the guarded atomic H density, b the H₂ density, l the natural
logarithm of the dissociation constant in cgs and K = exp(l).
The neutral three-body and electron terms sum to

    (a² − K b) (u + v/K)

where u is the neutral collider coefficient and v the electron density
times the electron dissociation coefficient. The scale 2/nH converts
molecules cm⁻³ s⁻¹ to fraction per second using total hydrogen nuclei.
The archived implementation evaluates the neutral reverse density with
exp(l + log(b)) and the electron term using exp(−l/2). The trial uses
one common departure, retaining the product error of a² with fused
multiply-add. The trial only covers positive, normal intermediates.

At fixed Float64 inputs, `err_s` and `shared_err_s` subtract a 256-bit
reference for this pair of channels. A separate 90-digit Decimal test
reconstructs both errors. Absolute error decreased in 47 of 48 samples.
The median trial/original absolute error ratio was 0.0119. At step 775
shell 13 it increased by a factor of 2.07. The step 706 production
channel values also match the saved [endpoint probes](../sensitivity.csv).

Reevaluating the equilibrium routine with BigFloat inputs shifted l by
at most 1.60 Float64 spacings. The resulting rate shift exceeded the
shared formula's error in all 48 samples. This measures sensitivity to
the upstream calculation, with the same model and tabulated constants.
It provides no independent physical validation of the EOS. At step 706
shell 15 the original and shared arithmetic errors multiplied by the
interval were +8.77e−4 and +5.61e−6. Changing l to the wider result
shifted the reference by +0.00272 on the same scale. These extrapolated
endpoint sensitivities cannot be added to the two-stage balance.

The arithmetic trial excludes the ion, H⁻, deuterium and photon rates.
It does not change the abundances, radiation feedback, temperature,
automatic differentiation or stiffness. A production reformulation
needs tests through the full range of density and temperature including
limits where the common product overflows or underflows. Keep using
the integrated balance alongside raw rates for interpretation.

## Reproduce

Use solver 471c4992 in SRC, the original run F and verified tables LIT.
Run serially from the audit checkout with an empty OUT.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --project="$SRC" --startup-file=no --compiled-modules=existing scripts/front_tolerance.jl "$LIT" "$F" "$OUT/trial"
julia --project="$SRC" --startup-file=no --compiled-modules=existing scripts/front_roundoff.jl "$LIT" "$F" "$OUT/rates.csv" 701 705 706 734 775 800
python3 -B test/test_front_precision.py
```
