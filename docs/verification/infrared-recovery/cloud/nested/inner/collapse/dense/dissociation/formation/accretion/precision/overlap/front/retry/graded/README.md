# Replaying the hydrogen inventory failure

Changing only the chemical advection formula keeps free hydrogen
positive in all 101 shells at all 54 inspected stages. Both replays
reach the original four output times with TR-BDF2. Neither needs
a retry or a backward Euler step. This is a local diagnostic from
the saved Run 104 state at 2332. The [preceding flux errors](../README.md)
still require a fresh collapse calculation.

## Matched physical times

The n1 run targets the original output times. The n2 run also targets
each half interval. Both permit the ordinary solver to take smaller
steps. Clocks match in both stored parts. The step numbers in the
[comparison](comparison.csv) refer to the control. Values are for
shell 32, with differences defined as n2 minus n1. The molecular
fraction is the fraction of hydrogen nuclei in H₂. The HD variable is
the fraction of deuterium in HD. The right face is the incoming H₂
fraction at face 33 at the endpoint.

| Control step | n1 free H (ppm) | n2 free H (ppm) | ΔT (K) |
|---|---:|---:|---:|
| 2333 | 21.57355 | 21.57052 | +0.000263 |
| 2334 | 38.28813 | 38.27866 | +0.000581 |
| 2335 | 53.25539 | 53.17368 | +0.002293 |
| 2336 | 62.61076 | 62.56863 | +0.001721 |

Free H subtracts H⁺, H₂ and the hydrogen bound in HD. The largest
difference is 0.0817 ppm of total hydrogen or 0.154% of the n2 free
inventory at 2335. At the original failure time the n1 incoming H₂
fraction is 0.9998551. Applying the old interpolation to that same
stage gives 1.0000564. The shell 32 residual is reconstructed from
storage minus advection, mixing and chemistry in g s⁻¹ and matched
exactly to the solver row. The largest absolute residual times stage
duration divided by the new shell mass is 2.50 × 10⁻¹² or less.

## Work and conservation

| [Measure](work.csv) | n1 | n2 |
|---|---:|---:|
| Steps | 9 | 18 |
| Newton iterations on accepted attempts | 74 | 148 |
| GMRES iterations | 354 | 660 |
| H₂ transfers | 46 | 91 |
| Minimum free H over stages (ppm) | 13.40 | 7.19 |
| Sum of absolute energy imbalances / sum of absolute flux work | 5.41 × 10⁻⁷ | 5.35 × 10⁻⁷ |
| Peak gross radiation residual / shell radiation energy | 0.00200 | 0.000414 |

The radiation metric sums absolute stage contributions across groups
before dividing by the stored radiation energy of that shell, then
takes the maximum over shells and steps. Its decrease warrants
continued monitoring. The two escaped H₂ energies agree to 3.1 × 10⁻¹⁰
relative across this short window. The gas ledger and radiation metric
measure different errors and use different denominators.

The initial step is capped at 68,876.69 s in n1 and 34,438.35 s in n2.
The original proposal was 275,506.78 s. At the first common time the
control used 491 GMRES iterations including failures, n1 used 47 and
n2 used 97. These counts by themselves cannot establish a speedup.
A cap can also leave a short remainder, for example 5,166 s after
41,326 s in n2. This changes controller history. The realized steps
are not uniformly nested, so these comparisons provide no formal
convergence order. The local test leaves mass, energy and isotope
reconstruction unchanged. See the [separate material test](../material/README.md).

## Reproduction

Use Julia 1.12.6 and the [verified 2332–2336 input](../README.md)
in "$w/input", plus the same tables and thread settings. Set C to the
chemistry-only checkout at 026f13c0e2b0707ff7746e0527060259cde346d9
and d to this report directory. Use a clean output path.

```sh
export PYTHONPATH=test:scripts
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3 -B -m unittest test_graded_retry
python3 -B test/check_graded_retry.py "$d/raw" "$d/raw" "$w/rebuilt-graded"
for f in work comparison; do cmp "$w/rebuilt-graded/$f.csv" "$d/$f.csv"; done
xz -dc "$d/raw/diagnostics.csv.xz" | cmp - "$w/input/pin/diagnostics.csv"
julia --project="$C" --compiled-modules=existing --startup-file=no -t1 -O2 \
  test/graded_retry.jl "$LIT" "$w/input" "$w/graded" 2332 2336 32 1 2
for k in n1 n2; do
  for f in audit sequence radiation; do
    xz -dc "$d/raw/$k/$f.csv.xz" | cmp - "$w/graded/$k/$f.csv"
  done
done
```

The archived cost records include JIT compilation. The fresh process
starts with n1, and n2 reuses compiled methods. Timings, allocations
and peak process memory are machine dependent. The compressed tables
preserve the original CSV bytes. Trial checkpoints remain separate
from managed simulation output.
