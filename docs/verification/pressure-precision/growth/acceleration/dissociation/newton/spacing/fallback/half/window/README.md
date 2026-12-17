# Do the savings survive time refinement?

[Archive](finer245.tar.xz) · [Original selection](check/aligned-steps.csv) · [Extended selection](check/direct-steps.csv) · [Paired profiles](check/paired.csv) · [Original refinement](check/aligned-profiles.csv) · [Extended refinement](check/direct-profiles.csv)

The [separate gas check](../README.md) avoids three retries across
the two intermediate grids. On the finest grid both methods already
take all steps without a retry and cost nearly the same. Both integrate
the same 513.5416047238091 s of Run 93 from step 244 on 101 shells.
These are checkpoint experiments. Neither changes the ongoing run.

The [integrated solver replay](installation/README.md) checks all 25
checkpoints and separates the continuum energy residuals by group.
The [outer envelope tests](../../../../../../../../../cloud-envelope/README.md)
isolate the isotope balance and the choice of gas energy zero.

## Work

For each requested number of time intervals align the ends of those
intervals exactly. The solver may subdivide them again. Work includes
discarded trials for GMRES and reported solver time. Newton counts are
for retained attempts only. Times are sums of individual step timers
in one process per selection. Each one-interval case includes cold
compilation. The other rows use warm code. These are single timings,
with concurrent jobs and no attempt to resolve small timing differences.

| Intervals | Selection | Steps | Retries | GMRES | Newton | H₂ transfers | Seconds | Absolute imbalance / boundary work |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | Original | 1 | 0 | 44 | 11 | 6 | 99.8 | 2.32 × 10⁻⁵ |
| 1 | Extended | 1 | 0 | 44 | 11 | 6 | 102.1 | 2.32 × 10⁻⁵ |
| 2 | Original | 7 | 2 | 711 | 113 | 40 | 264.5 | 1.72 × 10⁻⁴ |
| 2 | Extended | 2 | 0 | 61 | 18 | 11 | 47.3 | 2.77 × 10⁻⁵ |
| 4 | Original | 8 | 1 | 404 | 92 | 41 | 207.0 | 1.71 × 10⁻⁴ |
| 4 | Extended | 7 | 0 | 187 | 57 | 36 | 153.9 | 8.96 × 10⁻⁵ |
| 8 | Original | 15 | 0 | 391 | 123 | 76 | 311.7 | 4.09 × 10⁻⁴ |
| 8 | Extended | 15 | 0 | 394 | 120 | 76 | 304.5 | 3.13 × 10⁻⁴ |

The last column sums the absolute energy imbalances of accepted
steps before dividing by the sum of boundary work. The growth of
this measure under subdivision warrants investigation. Its behavior
cannot establish the order of the time integrator.

## What changes at the same time?

The one-step HDF5 datasets and attributes agree exactly. For eight
intervals the two runs take the same 15 physical step durations.
At the eight target clocks the temperature changes by at most
2.61 × 10⁻¹⁰ K, the H₂ fraction by 2.35 × 10⁻¹⁴ and the LW energy
density by 1.72 × 10⁻¹⁴ of its reference peak. The maximum IR flux
difference is 2.45 × 10⁻¹⁴ of the peak absolute reference flux.
These bounds round up. The two records differ at floating point
precision and the intermediate iterations differ too.

For two and four intervals the selections take different steps.
The largest temperature difference over the shared targets is
0.000696 K and the largest H₂ fraction difference is 5.44 × 10⁻⁸,
rounded up. IR flux differs by as much as 1.74% of the reference
peak at the first half step. Across refinements within the extended
selection the final IR flux differences are 0.38%, 1.68% and 0.91%
of the respective coarser peak. The last two grids differ appreciably
even though the two selections agree closely on a common fine grid.
This test supports the numerical correction for failed gas checks.
It leaves the [IR history problem](../../../infrared/README.md) open.
No LW weighting, acceptance tolerance or physical coefficient changed.

## What accounts for the fine-grid energy difference?

The [component audit](energy.csv) uses the extended minus the original
selection at all 15 common accepted clocks of the eight-interval run.
The final difference of the signed cumulative energy imbalances is
−2.762 × 10³⁵ erg. Integrated boundary work differs by only
+1.065 × 10²⁶ erg. Stored internal energy differs by −2.762 × 10³⁵ erg
and kinetic energy by +9.226 × 10³⁰ erg. The remaining terms are smaller.
This comparison uses signed residuals. It does not attribute the
sum of absolute imbalances in the table above.

The largest individual gas-energy change always occurs in shell 100
or 101 at equal density. It spans just two to six floating point
spacings of specific internal energy multiplied by shell mass.
At the endpoint those two shells account for 47.7% of the signed
stored energy difference. The outermost shell alone contributes
−6.88 × 10³⁴ erg from four spacings.

For a separate estimate, differentiate the solver's gas energy in
the direction of the measured differences in density, temperature,
abundances, radiation and shielding columns. Use the volume of each
fixed shell and sum over shells. The endpoint estimate from the
original state is −2.672 × 10³⁵ erg. Reversing the direction at the
extended state and changing the sign gives the same result to the
reported precision. This accounts for 96.7% of the total difference
without subtracting the two large internal energies. Summing the
ledger more precisely cannot remove the sensitivity of the state.
This check does not identify which part of the nonlinear solve first
introduces the discrepancy or establish the exact gas energy.

## Reproduction

Use the [parent setup](../README.md) and its solver X at
`2054d8d70e367c8b9e58eea68afe8d6aa780eb51`. Restore `short245`,
`fallback245` and `candidate245`. Use the original H₂ tables, manifest,
one Julia thread and one BLAS thread. The pinned step 245 supplies
only the target clock for the refinements. All integrations start
from step 244 and run without intermediate restarts.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/pressure-precision/growth/acceleration/dissociation/newton/spacing/fallback/half/window
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/finer245.tar.xz" -C "$work"
s="$work/rebuilt245"
test ! -e "$s"
cp -R "$work/short245" "$s"
cp -R "$work/finer245/direct" "$s/"
cp -R "$work/finer245/bins-8" "$s/aligned/"
python3 -B test/check_exchange_refinement.py "$work/fallback245" "$work/candidate245" "$s" \
    "$work/check-window" --method both
diff -r "$d/check" "$work/check-window"
for f in "$s"/{aligned,direct}/bins-*/steps.csv; do
    awk -F, 'NR>1 {w+=$14} END {print FILENAME,w}' "$f"
done
```

For the component audit set `Y` to the integrated solver checkout at
`5e6046298d7b60e85b9d2466c9f4f2c6ae90726e`. The audit reads archived
states and does not evolve them. Gas products use 256-bit arithmetic
after the equation of state returns a binary64 value. The comparison
to the solver ledger uses its own two-word energy accumulation.

```bash
julia --startup-file=no -t1 --compiled-modules=existing --project="$Y" \
    test/compare_fine_energy.jl "$LIT" "$s" | cmp - "$d/energy.csv"
for m in aligned direct; do
    awk -F, 'NR>1 {e+=$2; w+=$3; b+=$5} END {print e,w,b}' "$s/$m/bins-8/conservation.csv"
done
```

To repeat the solves, use a fresh output directory and the same
`managed`, `input` and `direct245` records. The tests compare the full
step and the first extended half step with their independent checkpoints.

```bash
new="$work/new-window"
mkdir "$new"
cp -R "$s"/{managed,input,direct245} "$new/"
jl=(julia --startup-file=no -t1 --compiled-modules=existing --project="$X")
"${jl[@]}" -e 'include("test/native_surface_window.jl")
    refine_window(ARGS...,244,245,45,[1,2,4,8];control=false)' "$LIT" "$new/input" "$new/aligned"
"${jl[@]}" test/direct_thermal.jl "$LIT" "$new/input" "$new/direct"
python3 -B test/check_exchange_refinement.py "$work/fallback245" "$work/candidate245" "$new" \
    "$work/new-check" --method both
diff -r "$d/check" "$work/new-check"
```
