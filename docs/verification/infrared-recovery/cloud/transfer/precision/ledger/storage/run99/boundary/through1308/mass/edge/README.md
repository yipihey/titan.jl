# Net escape at the 0.01 solar mass crossing

Replaying step 1328 of [Run 99](../README.md) from 1327 reproduces the
saved endpoint exactly. [All six groups](bands99.csv) carry outward net
flux. The incoming 54.5 K background accounts for almost all of the
IR energy density at the outer edge. Through steps 1308–1328 the
[minimum gas temperature](bath.csv) exceeds 262 K and the signed
angle-averaged IR excess is positive in every zone. Neither a gas
temperature floor nor a lower bound on that energy density would activate
at these endpoints.

| Outer face at step 1328 | Flux in erg cm⁻² s⁻¹ |
|---|---:|
| IR incoming magnitude | 500.26226573 |
| IR comoving | +0.026231726730 |
| IR advection | −0.019673784095 |
| IR pressure work | −0.006557928032 |
| IR net in the cloud frame | +1.460303857 × 10⁻⁸ |
| Lyman–Werner incoming | 0 in Float64 |
| Lyman–Werner net | +5.435580754 × 10⁻¹⁶ |

The [moment calculation](flux99.csv) and [independent angular sum](annuli.csv)
differ by 3.26 × 10⁻¹⁹ erg cm⁻² s⁻¹ at the endpoint. The gas is
falling inward at 2.94748 km s⁻¹. Most of its apparent IR flux is the
motion through the background. The outward excess is only 2.92 × 10⁻¹¹
of the incident IR flux. The gas-frame value alone overestimates the
net by a factor of 1.80 million. The first candidate surface appeared
17.54 days earlier. A radial light crossing takes 283.46 years. The
outer boundary cannot yet measure the newly formed source directly.
This calculation checks the boundary balance, independent of whether the
interior transport resolves light propagation accurately. The H₂ lines
use a separate steady calculation.

Keep the incident hemisphere, transport signed departures and recover the
total for matter coupling. The [cool sphere](../../../../../../README.md#can-a-uniform-floor-replace-the-incident-field)
demonstrates why clipping can inject energy. The [earlier failed gas
check](../../README.md) identifies the dominant residual in that retry.

## Which error controls step 1328?

The [native timestep estimator](errors.csv) reports 0.3080662423,
identical to the managed value. Gas temperature in shell 20 gives the
maximum. It rises from 11,515 to 11,674 K in 7429.48 s. The largest
IR term is 0.001004 in shell 51. The largest Lyman–Werner term is
1.307 × 10⁻⁶ in shell 20. All six outer-shell radiation contributions
are zero at the precision of the estimator. This result concerns
the step controller. It cannot establish how much linear solver work
is required to obtain an accepted state.

The estimator uses log energies with a shared additive scale of 5%
of total radiation energy, not the fractional change in each tiny
departure from the background. The Newton correction test separately
scales weak groups against 10⁻¹⁰ of total energy. These scales affect
error weighting only. Neither sets a minimum physical radiation field.
The replay records the native maxima separately for each radiation
band and retains a second copy of each band term at the outer shell.
It reproduces the uninstrumented flux and annulus tables byte for byte.

## Reproduction

Run the [parent archive check](../README.md#reproduction) first.
Use T and LIT from the [earlier boundary replay](../../README.md#reproduction).
The original inputs include the Run 98 clock history for the flag.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
d=docs/verification/infrared-recovery/cloud/transfer/precision/ledger
g="$d/storage/run99/boundary/through1308/mass"
w=$(mktemp -d)
tar -xJf "$g/states.tar.xz" -C "$w"
tar -xOf "$d/run98.tar.xz" sample/clocks.csv >"$w/flag.csv"
julia --project="$T" --startup-file=no --compiled-modules=existing -t1 \
    test/precision_boundary_error.jl "$LIT" "$w/mass" "$w/edge" 1328
python3 -B test/check_precision_surface.py "$w/mass" "$w/flag.csv" "$w/edge" "$w/edge/bath.csv" 1308
for f in "$g/edge/"*.csv; do cmp "$f" "$w/edge/${f##*/}"; done
```
