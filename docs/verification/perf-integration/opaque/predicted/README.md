# Predicted H₂ fields and a radiation restart transient

## Transfer work

On archived f441d875 with the [screened transfer adapter](../adapter.jl),
the [baseline](baseline/work.csv) and [upstream experiment](upstream/work.csv)
each needed five formal transfers per independently loaded checkpoint,
including the uncached first transfer. The four measured steps were 4916,
5301, 5423 and 5325. Each process first warmed on 5325 and reproduced that
state exactly on its final call.

This isolates two related lines of f9823f8d. Always start endpoint ALI
from canonical populations, and allow a predicted gas solve to pass
if its fresh sweep satisfies the same relative and thermal closure tests.
All four predictions still needed a second endpoint gas solve. Newton
and Krylov counts were unchanged. This gives no reason to change policy
here. The experiment does not test Anderson acceleration or warm field
reuse. The states files compare each replay to the original full-transfer
endpoint. Timings include variable machine load.

## Why the science checkout took a much smaller step

The identical Run 110 checkpoint 5324 read into science revision 949ee0c7
gave a large transient. Each row below was run with screening both on
and off. The two settings agreed on accepted time and rejection counts.

| Radiation rule on science checkout | Accepted seconds | Accuracy retries | Nonlinear retries |
|---|---:|---:|---:|
| [Current](retries/results.csv) | 0.38986 | 6 | 0 |
| [Bypass absorbing-front correction](slab/results.csv) | 0.38986 | 6 | 0 |
| [Archived interface mean only](stepno/results.csv) | 3974.45 | 0 | 0 |
| [Archived mean and flux tie](stepyes/results.csv) | 3974.45 | 0 | 0 |

The first rejected proposal had normalized optical energy curvature
59.04 in shell 155 against a limit of 1.2. The [retry history](retries/errors.csv)
then shifts the maximum to the IR and optical groups near the star.
In the [zero-update comparison](frozen.csv) the optical momentum
residual at the outer face of shell 122 goes from +6.59e20 to −5.03e26
in solver units. Restoring the archived mean returns it to +6.59e20.
The state inputs are identical. The residual measures imbalance with
the specified operator, not the physical flux.

Both configurations say `slab_flux = true`. The archive blends a
mass-weighted arithmetic mean with a logarithmic mean using half-zone
depth τ and weight τ/(1+τ). The science code uses the geometric mean
at τ ≥ 0.5, with a different thin transition. This test restores the
whole archived function, so it cannot separate the mean from the blend.
The timestep difference is a cross-version startup effect. Neither
a steady-state speedup nor the physical superiority of a particular
mean follows from this result. Compare independently evolved solutions
at increasing spatial resolution before changing the closure.

## Reproduction

Use the [pulse environment](../pulse/README.md) with one Julia thread
and one BLAS thread. QT must point to archived f441d875. Use a fresh
output directory. All method substitutions are process-local.

    p="$o/predicted"
    export QT
    run_probe() {
        project=$1
        shift
        julia --project="$project" --startup-file=no --compiled-modules=existing "$@"
    }
    for label in baseline upstream; do
        run_probe "$QT" "$p/compare.jl" "$LIT" "$B" "$OUT/$label" "$label" 5325 4916 5301 5423 5325
    done
    for name in retries slab; do
        run_probe . "$p/$name.jl" "$LIT" "$B" "$OUT/$name"
    done
    run_probe "$QT" "$p/frozen.jl" "$LIT" "$B" "$OUT/archive.csv"
    run_probe . "$p/frozen.jl" "$LIT" "$B" "$OUT/science.csv"
    for m in no yes; do
        PAIR=$m PROBE=frozen run_probe . "$p/mean.jl" "$LIT" "$B" "$OUT/mean$m.csv"
        PAIR=$m PROBE=retries run_probe . "$p/mean.jl" "$LIT" "$B" "$OUT/step$m"
    done
    python3 "$p/check.py" "$OUT" "$OUT/frozen.csv"
    python3 "$p/check.py"

The last command verifies the committed records. For the fresh outputs,
copy check.py into OUT and run it there as well.

The [planar interface benchmarks](slab/README.md) compare both means with analytic smooth and discontinuous profiles at increasing resolution.
