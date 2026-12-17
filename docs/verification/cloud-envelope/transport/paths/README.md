# Which ray information matters for IR flux?

[Flux errors and storage](check/results.csv) · [Analytic averages](check/mean.csv) · [Raw profiles](irpaths270.tar.xz)

The [parent test](../README.md) fixes gas, extinction χ, signed source q
(including scattering and work), incident CMB and angles at the common
101-shell step 246 state. Here we vary resolution along each path over
the same 854.3988588263632 s. There is no gas feedback or moment matching.
Each of the five direct or three matched durations is divided into
`bins` equal steps. The origin has zero flux. Errors below are maximum
absolute differences over the 101 positive-radius faces in erg cm⁻² s⁻¹.
The streaming columns restrict the maximum to faces with nonzero
angular weight, including blended faces, without multiplying by that
weight. Deep inside, the angular flux is only a diagnostic.

## Analytic control and spatial refinement

For a segment of length L, let the initial excess intensity R obey
R′ = B − χR along the ray. For a constant mean M use B = χM. For
the shaped profile use the parent's limited source and incident value.
Until the incoming boundary reaches the exit at elapsed light distance L,
the outgoing signal is R(L) + (q − B) v(s), where
v(s) = (1 − exp(−χs))/χ. Through distance l ≤ L its integral is
l R(L) + (q − B) (l − v(l))/χ. In vacuum use v(s) = s and l²/2
for the integrated coefficient. Beyond L, add q v(L) over the remaining
duration and integrate the attenuated upstream signal, following the
ray through its turn. Decimal calculations at 64 and 80 digits give
the same rounded mean reference.

Split each directed segment into p equal lengths, initialize with exact
profile subaverages and use the original TR-BDF2 segment update with
compensated histories. The unsplit control reproduces all 1,212 parent
endpoint fluxes exactly. Compare each profile with its own analytic
solution. For the shaped profile on the direct schedule with 32 bins
(160 steps) the peak moves as the spatial resolution increases.

| p | Endpoint error | Face | Signed error at 39 | Mean flux error |
|---:|---:|---:|---:|---:|
| 1 | 219488 | 39 | −219488 | 133921 |
| 2 | 201592 | 37 | −148760 | 70876 |
| 4 | 179211 | 37 | −83024 | 39093 |
| 8 | 141267 | 37 | −33598 | 22454 |
| 16 | 146031 | 38 | −7490 | 11336 |
| 32 | 133480 | 38 | −124 | 4986 |

The mean error falls about 27-fold. The peak endpoint error falls only
39% and increases at one refinement. Tracking face 39 alone would
overstate convergence.

## Retaining a time history

The existing characteristics solver with moment projection starts
from the constant profile. It returns a time average. The table uses
64 bins on the direct schedule (320 steps). The change column compares
each compressed calculation to unrestricted history at identical times.

| Pieces allowed per segment | Final pieces | Mean flux error | Streaming error | Change |
|---:|---:|---:|---:|---:|
| Unrestricted | 3306942 | 275.24 | 11.56 | 0 |
| 64 | 632904 | 271.29 | 9.88 | 5.40 |
| 32 | 317646 | 231.87 | 23.11 | 263.64 |
| 16 | 161087 | 4686.79 | 607.79 | 4962.03 |

At 32 pieces some errors cancel. At 64 the retained payload falls
from 105.82 to 20.25 MB (32 bytes per piece), saving 80.9%. For the
matched schedule the change at 64 is 1.33. The tests check for at most
10,302 K retained pieces and 10,302 (K + 1) before reduction at capacity K.
These figures exclude buffers, spare allocation and solver memory.
A small shell balance defect (below 2 × 10⁻¹⁵ relative to the sum of
term magnitudes) coexists with large flux errors.

An alternative merges adjacent intervals while their cumulative
integrated absolute change fits a fraction of the original L¹ excess
intensity. There is no bath floor. We try the timestep and Newton
tolerances as comparison scales, √ε and zero. Even an exact union
can change a later projection. In the one-shell test with unit extinction
and initial intensity, zero source and no incident light, two identical
halves merge exactly. The computed mean through light distance 1.5 then
changes from (1 − exp(−1.5))/1.5 = 0.51791323 to 0.51799163.
Also checking the endpoint interpolation error using a bound on
width² max|F″|/8 for the attenuated signal preserves this cut.

At 10⁻⁶ the added curvature check reduces the direct 64-bin mean
error from 1100 to 613 with 99,604 pieces. Even at zero allowance
the change from unrestricted history is 123 direct and 286 matched.
The local rule cannot certify future flux through other segments.
The 64-piece result is a useful control for coupled tests. This single
fixed material window does not establish a production limit.

## Reproduction

Use the [parent setup](../README.md) with its extracted `work`,
solver project `Y` and molecular tables `LIT`. From the verification
checkout run the independent checks in a fresh output directory.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
d=docs/verification/cloud-envelope/transport/paths
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/irpaths270.tar.xz" -C "$work"
python3 -B test/check_ir_paths.py "$work" "$work/irpaths270" "$work/check-paths"
diff -r "$work/check-paths" "$d/check"
```

Regenerate the raw data with Julia 1.12.6 and the compiled parent project.

```bash
jl=(julia -O1 --startup-file=no -t1 --compiled-modules=strict --project="$Y")
"${jl[@]}" test/test_ir_paths.jl
"${jl[@]}" test/test_ir_path_merging.jl
for item in resolution characteristics merging; do
    "${jl[@]}" "test/ir_path_$item.jl" "$LIT" "$work" "$work/$item"
done
cmp "$work/resolution/flux.csv" "$work/irpaths270/flux.csv"
cmp "$work/characteristics/transport.csv" "$work/irpaths270/transport.csv"
cmp "$work/merging/merging.csv" "$work/irpaths270/merging.csv"
```
