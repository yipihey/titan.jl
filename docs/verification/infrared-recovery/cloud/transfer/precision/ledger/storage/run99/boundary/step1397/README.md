# What cost 34 Newton iterations at Run 99 step 1397?

The [matched solver comparisons](comparison/README.md) test the
second continuum correction, timestep refinement, restart and the
effect of isotope and gas energy arithmetic on conservation.
The [infrared refinement study](transport/README.md) follows the
flux difference through sixteen substeps and tests the angular
history against steady radiation and an escaping pulse.

Two isolated replays of the 8262.455 s interval from checkpoint 1396
reproduced the entire saved endpoint. One observed Newton and the
gas energy test. The other measured the time error and recovered the
outgoing radiation by ray and by moments. Neither altered the running
calculation. [Inputs](surge.tar.xz) · [Step](sequence.csv) · [Work](breakdown.csv)

## The time error and the next timestep

The [largest normalized error](errors.csv) is 0.561015 against a limit
of 1.2. The fraction of hydrogen nuclei in H₂ in shell 21 falls from
0.164256 to 0.155601. This component sets the maximum. The temperature
term in the same shell is 0.16123. The largest IR term is 0.000633 in
shell 53. The LW term peaks at 1.04 × 10⁻⁶ in shell 20. The outer
radiation energy terms all evaluate to zero at estimator precision.

The [next proposal](sequence.csv) is 6196.841 s. The iteration count
in the first stage limits its factor to 0.75. In the existing controller,
26 iterations give 16/26, below the lower limit of 0.75 on the growth
cap at this error. The step had no rejection. The estimator maximum
and the reason for reducing the next step are distinct.

## Why the solver repeated work

[Newton returns](returns.csv) · [Weighted residuals](residuals.csv) ·
[Gas checks](closures.csv) · [Replay cost](cost.csv)

| Stage | Newton calls | Newton iterations | GMRES | First corrections failing the gas check |
|---|---:|---:|---:|---:|
| Intermediate | 21 | 26 | 147 | 19 |
| Endpoint | 4 | 8 | 38 | 2 |

All 25 inner solves converged. Each was followed by an independent
gas test with the current H₂ transfer held fixed. Before local
correction, the gas residual exceeded the allowance in every call.
On calls 1–19 the first correction left a worst shell between 17
and 19 at 1.397–3.186 times the allowance. Trying the correction
without IR also failed in each case. The next two calls passed on
their first correction. Endpoint calls 22 and 23 failed with either
correction and calls 24 and 25 passed on the first. The four passes
allowed fresh H₂ evaluations. Two initial fields also enter the count.
The managed step used five transfers and one cache reuse. The replay
used six transfers with an initially empty cache.

At the peak of each failed first correction, the absolute group 2
energy residual divided by the absolute gas residual spans
0.9717–1.0012. This band covers 0.7551–11.2 eV. The corresponding LW
ratio never exceeds 1.44 × 10⁻⁷. Signed terms can cancel. The largest
weighted outer IR and LW residuals before a line search are below
6.11 × 10⁻¹⁸ and 1.94 × 10⁻²⁰. These checks point to the interior
gas and continuum correction. The [previous second-pass tests](../correction/README.md)
addressed similar failures at steps 1197 and 1241. This step uses
the original solver throughout. The observer replay took 163.7 s
including 77.8 s compilation and peaked at 3.24 GB process RSS.
The managed run logged 79.9 s.

## What leaves the outer surface?

[Band fluxes](bands99.csv) · [Frame conversion](flux99.csv) ·
[Rays](annuli.csv) · [Two cloud profiles](bath.csv)

All six continuum groups have positive net outward flux. With the
incident 54.5 K bath, incoming IR flux has magnitude 500.2623
erg cm⁻² s⁻¹. The outward excess after frame conversion is
1.46038935 × 10⁻⁸ erg cm⁻² s⁻¹. The independent ray sum agrees to
within 2.0 × 10⁻¹⁸ at the endpoint. Outer gas is falling inward at
2.94748 km s⁻¹. Its comoving IR flux is 0.02623 erg cm⁻² s⁻¹.

Only 22.51 days have elapsed since the surface flag. A radial light
crossing takes 283.46 years. The current outer flux cannot be interpreted
as photons already received from the newly formed central source.
See the [separate static boundary sensitivity test](../through1308/mass/ions/finite/transport/README.md)
for a perturbation of the incoming field.

## Reproduction

Use the [same solver and environment](../README.md#reproduction).
The two checkpoints and histories are a slice of Run 99, an experimental
[numerical branch](../../../../retry/span/branch/README.md) at step 1059.
They are sufficient to reproduce this step. The earlier history is not
duplicated here.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/transfer/precision/ledger
f="$d/storage/run99/boundary/step1397"
w=$(mktemp -d)
(cd "$f" && shasum -a 256 -c inputs.sha256)
tar -xJf "$f/surge.tar.xz" -C "$w"
tar -xOf "$d/run98.tar.xz" sample/clocks.csv >"$w/flag.csv"
python3 -B test/check_precision_surface.py "$w/surge" "$w/flag.csv" "$f" "$w/bath.csv" 1396
python3 -B test/check_precision_newton.py --accepted "$w/surge" "$f" "$w/breakdown.csv"
for file in bath.csv breakdown.csv; do cmp "$w/$file" "$f/$file"; done
```

To regenerate both traces in separate Julia processes in the same shell, run

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
jl=(julia --project="$T" --startup-file=no --compiled-modules=existing -t1)
"${jl[@]}" test/precision_newton.jl "$LIT" "$w/surge" "$w/trace" 1397
"${jl[@]}" test/precision_boundary_error.jl "$LIT" "$w/surge" "$w/edge" 1397
for x in "$w/trace/"{sequence,residuals,returns,closures}.csv "$w/edge/"*.csv; do
    cmp "$x" "$f/${x##*/}"
done
```
