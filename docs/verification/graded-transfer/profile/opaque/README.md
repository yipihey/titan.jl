# H₂ transfer through opaque profiles

A [per-bin rounding trial](rounded/README.md) found a small dense
improvement and an early regression. It remains an offline patch.

The [excess attenuation test](attenuation/README.md) measures a further
shortcut when the reference transmission already rounded to zero.

At positive optical depth t ≥ 746, exp(−t) rounds to zero in Float64.
The cutoff is the ceiling of 1075 ln 2, beyond which the result lies
below half the smallest positive subnormal. At these depths expm1(−t)
rounds to −1. Preserve q = 1/t and w = (1−q)/t, including both divisions.
Zero transmission still leaves a finite path mean and emitted intensity.

For each transition the sampled path factor ranges from zero to the
profile peak times the path length. Multiplication by signed opacity
followed by addition of continuum depth is monotone in this factor.
Check both endpoints using the same arithmetic as the frequency loop.
An inverted line can bring an otherwise opaque continuum below the
threshold. In that case use the existing variable-depth evaluation.
The excess calculation retains its full signed line opacity. No change
to the continuum budget, frequency or ray grid, or convergence criteria.

## Transfer from LTE

[Four alternating pairs per checkpoint](timings.csv) after warmup,
one CPU. Times include the population iterations and final diagnostic
sweep. Each call matched the reference statistics and all nine
[fields](fields.csv) bit for bit, including the continuum energy exchange
and luminosity. Populations also matched the saved state.

| Run and step | Before (s) | After (s) | Wall time change |
|---|---:|---:|---:|
| 106 / 166 | 0.869 | 0.872 | +0.3% |
| 106 / 438 | 1.304 | 1.320 | +1.2% |
| 106 / 705 | 2.017 | 1.657 | −17.8% |
| 107 / 772 | 5.696 | 4.385 | −23.0% |

The early cases show no demonstrated speedup. Four pairs measure local
performance with scheduling and temperature variation. These timings
cannot predict total wall time through stellar evolution.
The first timed candidate call at step 166 allocated 216,784 extra bytes.
The cause was not isolated. All other paired allocation counts matched.

## Full coupled replay

Run 107 step 772 advanced 201.20955 s with 11 Newton iterations, 53 GMRES
iterations and six transfers from an empty cache. In execution order the
warm calls took [53.62](control.csv), [38.58](candidate.csv),
[38.58](candidate2.csv) and [48.31](control2.csv) seconds.
Mean elapsed time fell from 50.96 to 38.58 s (24.3%). Each warm
call allocated 578,294,896 bytes cumulatively, with zero measured
compilation. Both cold and warm calls reproduced the full checkpoint
by Julia isequal in each process. The two controls differ by over five
seconds. The timing uncertainty matters even though the direction of
the improvement was consistent. The continuous run reuses one
transfer and remains on its archived solver.

## Reproduce

Use the [profile setup](../README.md) with Run 106 in F, Run 107 in J,
verified literature tables in LIT and a fresh OUT. From the audit root
in zsh, prepare the reference line module at e72657ce.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p "$OUT/base"
git archive e72657ce src/kinetics | tar -xf - -C "$OUT/base"
julia --project=. --startup-file=no --compiled-modules=existing -t1 test/test_h2_transfer.jl
nice -n 10 julia --project=. --startup-file=no --compiled-modules=existing -t1 scripts/compare_h2_sweeps.jl "$OUT/base" "$LIT" "$OUT/pairs" 4 "$F" 166 "$F" 438 "$F" 705 "$J" 772
```

For coupled replay use the same archived project with 2048 cache entries
as in the cache comparison. In each fresh Julia process load just the
changed weight and sweep methods into the archived module. This avoids
rebuilding its full package image and keeps the other solver code fixed.
The first experiment ran the line tests in the candidate processes before
profiling. Both implementations warm up with one complete step and verify
the saved state before and after profiling. Never load these overrides in
a live simulation.

```sh
for variant in control candidate candidate2 control2; do
    source_root="$PWD"
    case "$variant" in control*) source_root="$OUT/base" ;; esac
    nice -n 10 julia --project="$OUT/cache" --startup-file=no --compiled-modules=existing -t1 -e '
    include("scripts/graded_profile.jl")
    root = popfirst!(ARGS)
    candidate = root == pwd()
    marker = candidate ? "@inline _opaque_profile" : "@inline function _bins!"
    for (file,first,last) in (("H2Lines.jl","@inline function _thin_weights","@inline function _segment"),
                              ("H2Formal.jl",marker,"# A bin outside every profile"))
        text = read(joinpath(root,"src","kinetics",file),String)
        a = findfirst(first,text).start
        b = findnext(last,text,a).start
        Base.include_string(Titan.H2Lines,text[a:prevind(text,b)],file)
    end
    using Test, Titan.H2Lines
    candidate && include("test/line_excess.jl")
    Base.invokelatest(profile_step,ARGS...)
    ' "$source_root" "$LIT" "$J" "$OUT/$variant" 772
done
```
