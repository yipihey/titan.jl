# Exact zero transmission in H₂ excess transport

The diagnostic sweep computes the change in transmission and its
path mean for an additional positive depth d. When the supplied Float64
transmission e = exp(−x) has already rounded to zero, x exceeds unity.
For finite positive d the existing weights q(d) and w(d) are finite
with q(d) positive. The products e d w(d) and −e (d q(d)) then vanish.
Keep the negative zero in the second product and evaluate the remaining
mean change as −d/(x+d) times q(x), in that order. This skips evaluating
the weights of d. No new optical-depth cutoff is introduced. The path
mean remains finite. The tests cover the subnormal boundary and overflow
of the sum of two finite depths.

## Timings

Three [alternating pairs](timings.csv) per checkpoint after warmup,
one CPU on the shared laptop. All convergence statistics, populations
and [nine fields](fields.csv) matched bit for bit. Medians are seconds
per full line transfer including the diagnostic sweep.

| Run / step | Reference | Change applied |
|---|---:|---:|
| 106 / 166 | 0.947 | 0.947 |
| 106 / 705 | 1.915 | 1.886 |
| 107 / 995 | 4.995 | 4.712 |
| 108 / 583 | 12.616 | 12.174 |

The [baseline](base.csv) and [candidate](candidate.csv) processes used
the same project at aae10932. Only the attenuation helper changed.
Both cold and warm advances reproduced the complete saved endpoint of
Run 108 step 583 by Julia isequal. Both warm calls advanced 6345.445 s
using 12 Newton and 51 GMRES iterations and allocated 777,094,224
Julia bytes. Wall time fell from 90.44 to 87.83 s in this pair.
Transfer accounted for 9668 of 11457 and 9304 of 11129 profiler samples
under advance_step!, respectively. The replay starts with no cached
line solution and uses six transfers. Live steps typically use five.
Neither a total trajectory speedup nor a timing confidence interval
can be inferred from this pair. Exclude Run 107 step 997 from timing
because that worker yielded its CPU slot to the tests.

## Reproduce

Set qfast to the trusted reference checkout at aae10932, OUT to an
empty directory, and LIT, F, J, Q to the table and managed run roots.
Use the original one-thread numerical library settings.

```sh
export OPENBLAS_NUM_THREADS=1
julia --project=. --startup-file=no --compiled-modules=existing -t1 test/test_h2_transfer.jl
julia --project=. --startup-file=no --compiled-modules=existing -t1 scripts/compare_h2_sweeps.jl "$qfast" "$LIT" "$OUT/pairs" 3 "$F" 166 "$F" 705 "$J" 995 "$Q" 583
for version in base candidate; do
  julia --project="$qfast" --startup-file=no --compiled-modules=existing -t1 -e '
    include("scripts/graded_profile.jl")
    if popfirst!(ARGS)=="candidate"
        code = read("src/kinetics/H2Formal.jl",String)
        i = first(findfirst("@inline function _attenuation_change",code))
        j = first(findnext("# w(t)-w(c)",code,i))
        Base.include_string(Titan.H2Lines,code[i:prevind(code,j)],"H2Formal.jl")
    end
    Base.invokelatest(profile_step,ARGS...)
  ' "$version" "$LIT" "$Q" "$OUT/$version" 583
done
```
