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

## First Newton iteration exit

The [isolated replay](first/probe.jl) adds the f9823f8d first-iteration
exit to f441d875 with the same screened transfer as the baseline. It
preserves the archived reporting of actual correction size and the
archived thermal correction handoff. It leaves rescue steps alone.
Only a full first update with a small correction and both residual
checks below the upstream cap can take this additional exit.

On four independently loaded Run 110 steps, the rule fired three times.
[Newton work](first/work.csv) stayed at 39 iterations and 20 transfers
in total. GMRES dropped from 259 to 252, all on step 5301. The four
wall times summed to 203 s versus 184 s previously, on separate runs
under variable load. There is no demonstrated throughput improvement.
The accepted clocks matched, both stages passed the existing line
closure checks and the maximum relative temperature difference from
the archived endpoints was 3.14e-14 or less. These are local tests.
Retain the simpler default.

Run from the repository root with the environment above. The original
probe used the baseline label, renamed first in the saved CSVs.
The shared driver now accepts first directly.

    run_probe "$QT" "$p/first/probe.jl" "$LIT" "$B" "$OUT/first" first 5325 4916 5301 5423 5325

## Location of the timestep error peaks

[Detector audit](shock/measure.jl) applies the 7871c52a detection
function to successive accepted checkpoints of Run 110, steps 1620
through 5432 inclusive. These steps span the first crossings of
0.01 and 0.25 solar masses at the stellar surface. This is a diagnostic
of the recorded maximum, without recomputing a different trajectory.
Offset zero is the last hot shell selected by the detector. The
upstream pair comprises offsets zero and one.

| Recorded maximum | In pair | Outside pair | No pair |
|---|---:|---:|---:|
| H₂ abundance | 574 | 1183 | 0 |
| H⁺ abundance | 318 | 0 | 0 |
| Temperature | 211 | 90 | 0 |
| Optical energy | 0 | 1342 | 70 |
| IR energy | 0 | 14 | 0 |
| Velocity | 0 | 11 | 0 |

Of 3813 maxima, 1103 fall in the pair. For a 0.02 timestep tolerance
the shock branch gives temperature and radiation weight 0.08 and
chemical weight 0.03 before other factors. Separate ionization-front
branches take precedence. Even eliminating the reported maximum can
expose a nearly equal runner-up. This count cannot predict a speedup.

The [offsets](shock/offsets.csv) separate two problems. 1181 H₂ peaks
occur one shell beyond the pair. Optical peaks with a detected shock
are 39–66 shells beyond the last hot cell. Investigate the line and
radiation response separately before changing the error metric.

The other run saves only every 25th checkpoint. [Frozen spatial
tests](shock/frozen.csv) on all 12 available outputs in that interval
give a candidate pair each time. Both temperature arguments come from
the same state, so these are proxies only. No previous-step temperature
or actual winning error term is inferred from these data.

    mkdir "$OUT/shock"
    run_probe "$QT" "$p/shock/measure.jl" "$B" "$OTHER" "$OUT/shock"

OTHER is the eulerian_abn02_death_nz100 directory. The local Git
store must contain 7871c52a. In peaks.csv, pair_hit is -1 for no pair,
0 for outside and 1 for inside. Velocity is face-based and excluded
from the cell offsets. Run the checks below on the saved results.

    python3 "$p/check.py"
