# Can a better angular estimate prevent the LW stall?

The [step 73 replay](retry/README.md) recovered the failed
proposal described below using the original source and compared
it to two and four steps over the same interval.

It rescues two restricted solves in a controlled test at 67. It
cannot by itself make the original equations give a positive
trapezoidal endpoint at 93. With the original angular source,
the [incoming Newton check](../README.md) passes six consecutive
adaptive steps before the next proposal fails. These are separate
research branches from the native Run 66 checkpoint at 66. The
archived Run 66 solution is unchanged.

## Isolating the starting estimate

The [predictor](../../../../../../../../../../../../scripts/lw_formal_guess.jl)
reads the spherical sweep's unnormalized moments. It verifies that
the angular ratios and surface factor agree exactly with the pinned
sweep. It starts the restricted Newton solve with E = 4πJ/c and
F = 4πH. The time derivative, boundary conditions and material
exchange are unchanged. A steady estimate can still be a poor
approximation to a time-dependent solution.

In the [fixed-material test](paired.csv), steps 67 and 93 each have
a trapezoidal (TR) and a backward differentiation (BDF) stage.
The [shifted TR coordinate](../../README.md) allows an offline check
of a signed endpoint. No signed state enters the coupled trials.
For BDF the starting field for the sweep comes from the recorded TR
stage. All tests use the original 10⁻⁶ correction and residual
limits and the existing eight-update diagnostic budget.

* With the experimental [source matched to the energy equation](../../README.md#angular-source-consistency),
  both step 67 [control](control/result.csv) solves use all eight
  updates without resolving the equations. With the same split
  angular derivative, the predictor reduces the initial normalized
  directions from 6.96 × 10²¹ and 2.51 × 10²³ to 2.29 and 0.215.
  The solves converge after five and three updates respectively.
* Across the six cases where both starts converge, the maximum
  endpoint energy difference divided by the peak absolute control
  energy is 3.19 × 10⁻⁷. The [original source](original/result.csv)
  still gives −1.86 × 10⁻²³ erg cm⁻³ in shell 1 at the TR endpoint
  of step 93. The [experimental source](matched/result.csv)
  has positive endpoints in all four tests. Its applicability as
  an angular closure remains open.

## Coupled tests

The [original-source branch](path/steps.csv) uses the ordinary
material state for TR and the TR estimate for BDF. The
[experimental branch](predict/steps.csv) changes both the source
and the estimate, starting each restricted solve from the angular
moments after the ordinary material solve. It uses unshifted
energies. The recorded `gas_change` in these predicted blocks
is measured from the predicted state. The two coupled branches
cannot isolate either change on its own. Only step 67 is compared
to the reference at an exactly matched clock.

| Accepted interval | Material Newton | GMRES | Restricted updates | IR calls |
|---|---:|---:|---:|---:|
| Original source, 67–72 | 62 | 234 | 29 | 1193 |
| Experimental source and predictor, 67–69 | 66 | 451 | 16 | 1158 |

The [22 incoming checks](checks.csv) include four from an independent
restart. Every measured full-system direction is below 2.12 × 10⁻⁷
and the largest normalized thin flux defect after rechecking is
2.24 × 10⁻⁸ or less. Neither experiment exercises the fallback
after a failed incoming check. H₂ transfers, the time controller
and the full residual check remain active.

The original branch advances 1.52548 × 10¹³ s. At step 73,
[the first restricted direction](path/block.csv) would move
shell 59 from 1.30 × 10⁻³³ to −8.26 × 10⁻²⁶ erg cm⁻³.
The diagnostic stops before applying that direction and writes
no checkpoint at 73. This is a failed full update. It does not
establish that the equations have no positive solution.

## Cost and repeatability

At the common step 67 clock, Run 66 used eight material Newton
iterations and 21 GMRES iterations. The [original-source check](checked/matched.csv)
used 10 and 25, with a maximum relative temperature change of
2.92 × 10⁻¹³. The [experimental source](alt/matched.csv) used 19
and 116, with a maximum relative temperature change of 2.97 × 10⁻¹².
The LW fields themselves differ appreciably. Agreement in temperature
does not validate the angular source.

The [original branch](path/cost.csv) took 14.7–21.7 seconds per
accepted step after the first, with 0.47–0.70 GB allocated per step
and 6.61 GB peak process RSS. The [experimental branch](predict/cost.csv)
took 25.2–31.5 seconds per subsequent step and peaked at 6.80 GB.
Allocation totals include temporary memory. The first step in each
process included over 390 seconds of compilation. These timings
include diagnostic work and concurrent machine use. Neither branch
demonstrates a production speedup.

The [native restart after 67](replay/restart.csv) reproduced
the [uninterrupted](path/restart.csv) states at 68 and 69,
including both clock words, the saved profiles, the decoded
material checkpoint and the angular history. The first resumed
step made four H₂ transfers where the uninterrupted step made
three and reused one. The [verifier](../../../../../../../../../../../../test/check_stream_lw_path.jl)
also recomputes the radiation history from the seed and checks
the source and method digests for each branch.

## Reproduction

Use the [parent setup](../../README.md#reproduction), including
the pinned `j` array, `inputs`, `series` with native checkpoints
66 and 67, and `m`. Run each command in its own process with
one Julia and one BLAS thread. Check the archive first.

```bash
set -eo pipefail
w="$m/incoming/window"
verify_window() {
    local data="$1" out="$2"
    mkdir "$out"
    python3 -B test/check_lw_guess.py "$data" "$m" "$out/paired.csv"
    python3 -B test/check_lw_window.py "$data" "$out/checks.csv"
    "${j[@]}" test/check_stream_lw_path.jl "${inputs[@]}" "$series" "$data/path" "$out/checked" original "$data/replay"
    "${j[@]}" test/check_stream_lw_path.jl "${inputs[@]}" "$series" "$data/predict" "$out/alt" matched
    for name in paired.csv checks.csv checked alt; do
        diff -r "$w/$name" "$out/$name"
    done
}
verify_window "$w" "$OUT/verify-window"
```

For a fresh run generate the local `trace` and `args` as in
the parent setup. Only deserialize your own locally generated
stage files. The control computes the identical initial sweep
but leaves the starting point unchanged. Its duplicate guess
table is omitted from the archive.

```bash
v="$OUT/window"
mkdir "$v"
for s in original matched; do
    "${j[@]}" scripts/lw_probe_guess.jl "${args[@]}" "$v/$s" "$s" 67 93
done
"${j[@]}" scripts/lw_probe_guess.jl "${args[@]}" "$v/control" matched 67 93 --control
cmp "$v/control/guess.csv" "$v/matched/guess.csv"
driver=(scripts/cloud_lw_window.jl "${inputs[@]}")
if "${j[@]}" "${driver[@]}" "$series" "$v/path" 67 73 branch >"$v/path.log" 2>&1; then
    echo 'Expected the recorded failure at 73' >&2
    exit 1
fi
grep -Fx -f "$w/path/reason.txt" "$v/path.log"
"${j[@]}" "${driver[@]}" "$v/path" "$v/replay" 68 69 resume
"${j[@]}" scripts/cloud_lw_predict.jl "${inputs[@]}" "$series" "$v/predict" 67 69
verify_window "$v" "$OUT/recheck-window"
```

The archived restart used `follow`, which waits up to 30 minutes
for the writer to publish the checkpoint bundle by atomic rename.
This is a wall-clock limit on waiting for the file. The sequential
`resume` command reads the same bundle without waiting. Both
check the full contract before continuing. Timing, memory usage
and HDF5 metadata may vary.
