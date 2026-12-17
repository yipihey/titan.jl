# Time sensitivity of the corrected solve

[Every adaptive output time](result.csv) · [Endpoint compared with Run 92](end.csv) · [Proposals](proposals.csv) · [Refined data](half.tar.xz)

Start from Run 92 step 204 again. Subdivide all nine intervals
of the [adaptive replay](../README.md) at half duration. The only
inputs from that replay are clocks and step durations. Allow the
controller to select shorter steps. The nine intervals require
2, 2, 4, 6, 8, 7, 2, 2 and 2 steps. The longest refined step is
1,597 s. The varying subdivisions preclude an order estimate
based on a uniform factor of two.

The verifier uses the smaller of the proposal and the comparison
cap when checking reachability. At refined step 224 the cap alone
would overshoot the clock by 1.14e-13 s from rounding the remaining
distance. The proposal is 1,157.54 s, well below the 2,800.95 s cap.
The accepted steps hit every two-part clock exactly.

## Checks over 31,016.264 seconds

| Measure | Original | Adaptive trial | Refined trial |
| --- | ---: | ---: | ---: |
| Accepted steps | 41 | 9 | 35 |
| Rejections | 13 | 0 | 0 |
| Gas solves in accepted stages | 418 | 38 | 140 |
| Newton iterations in accepted attempts | 632 | 104 | 332 |
| GMRES iterations including retries | 4231 | 413 | 1262 |
| H₂ transfers | 211 | 46 | 176 |
| Warm seconds over last 29,252 s | 1127.70 | 154.84 | 593.88 |

The warm comparisons start at the exact time of original step 206.
The refined timing gives a factor of 1.90 in this interval. The
different step counts and machine load also affect these timings.
All 75 proposed corrections in the refined trial pass the guards.
The maximum H₂ defect is 9.75e-10. The sum of absolute energy
imbalances is 1.12e36 erg, compared with 1.15e36 in the original.
All three schedules give 5.88159581e40 erg of escaping H₂ energy.

## Differences from original step 245

| Maximum over endpoint profile | Adaptive | Refined |
| --- | ---: | ---: |
| Temperature (K) | 2.236 | 0.02898 |
| Density, relative per shell | 7.75e-4 | 1.41e-6 |
| xH₂, absolute | 1.95e-4 | 1.54e-6 |
| LW energy / original peak | 2.40e-4 | 9.93e-6 |
| LW flux / original peak | 7.29e-4 | 5.85e-6 |

The first three refined durations match Run 92 exactly. Over those
three clocks the largest temperature difference is 1.31e-10 K or
less. All three endpoints choose surface face 15 and candidate
shock face 16. The large-step differences decrease under refinement.
The reference is another finite-step solution on the same mesh.
These comparisons do not bound spatial errors, establish a physical
shock model or resolve the extrapolation of the shielding function.
Retain the correction as an experiment until its performance across
regimes and the desired time accuracy are established.

## Reproduce

Restore the [adaptive archive](../README.md) and its inputs. Julia
uses the trial step numbers 204–213 for the target clocks. The
independent check uses the original interval 204–245 and verifies
the adaptive replay before comparing the refined data.

```bash
t=docs/verification/pressure-precision/exchange/surface/heat/closure/adaptive/refined
(cd "$t" && shasum -a 256 -c archive.sha256)
tar -xf "$t/half.tar.xz" -C "$work"
julia --startup-file=no -t1 --compiled-modules=existing --project="$C" \
    test/trial_hot_closure.jl --halve "$LIT" "$r" "$work/new-half" 204 213 "$z"
for h in "$work/half" "$work/new-half"; do
    python3 -B test/check_hot_closure.py "$r" "$h" 204 245 --halve "$z" | cmp - "$t/result.csv"
    python3 -B test/check_hot_closure.py "$r" "$h" 204 245 --halve "$z" --proposals | cmp - "$t/proposals.csv"
    python3 -B scripts/compare_cloud_states.py "$r/ck/ck_000000245.h5" "$h/bins-2/step-239.h5" | cmp - "$t/end.csv"
done
```
