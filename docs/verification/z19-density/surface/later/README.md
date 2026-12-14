# Run 57 at the wall limit

**The simulation remains diagnostic.** The uninterrupted physical
lineage from the z = 19 cloud ends here at 4,354,542.214604 yr.
[Step 328](status.toml) stopped for the wall budget. The candidate
surface encloses 0.005226 M☉ at 1.4464 R☉. Central density is
0.10210 g cm⁻³, temperature 56,169 K and the fraction of H nuclei
in H₂ is 0.02833. The recorded nuclear luminosity is zero.

The [previous interval](../README.md) and [new observations](surface.csv)
give [92 consecutive flagged samples](episodes.csv), spanning
590,694.77 s or 6.84 days. Every sample has a slow core and a
candidate sonic jump. The median maximum static mismatch in the
slow core is 0.138 times local gravity. The maximum is 0.801 at
step 299. In [Run 56](../../../z19-wide/surface/stop/README.md)
the criterion flickered and the median over positive samples with a
slow core was 7.40. Different trajectories, sampling and durations
prevent attributing the improvement to a single code change.

## What causes the jumps?

The [balance history](balance.csv) reports each maximum both on
the currently selected slow faces and on the previous selection
evaluated at the current time. A peak face is numbered by the shell
it bounds from above. All force terms and the velocity derivative
are in cm s⁻². The signed Mach number uses the inner sound speed.

| Step | Peak face | Previous selection at current time | Current selection | First face |
|---:|---:|---:|---:|---:|
| 264 | 11 | 5.15% | 22.94% | 1.41% |
| 268 | 12 | 13.68% | 50.37% | 1.30% |
| 270 | 12 | 51.19% | 51.19% | 1.14% |
| 299 | 14 | 4.11% | 80.11% | 2.27% |
| 328 | 15 | 51.87% | 51.87% | 0.0054% |

At 270, pressure +399.36 and gravity −264.14 leave a large
outward excess at face 12. Artificial viscosity contributes
−105.47 and radiation only +2.37e−5. The instantaneous fixed-radius
velocity derivative is +27.73. The [momentum audit](ref270/momentum-audit.csv)
uses both momentum and mass evolution. Starting at −1271.92 m/s,
one, two and four steps reach −644.50, −643.38 and −643.12 m/s
at the same clock. Timestep refinement of this interval changes
the endpoint speed by 0.21%. It cannot resolve whether the radial
width of the shock or the artificial viscosity is appropriate.

## A small signed error can conceal large residuals

At step 312, the [refined radiation check](ref312/summary.csv)
sums the actual stage energy residuals over shells, groups and
accepted substeps. The absolute column takes magnitudes before
summation. The entire [step energy ledger](ref312/resolution.csv)
also includes gas, motion and gravity.

| Steps | Central T (K) | Overall imbalance (erg) | Signed radiation (erg) | Absolute radiation (erg) |
|---:|---:|---:|---:|---:|
| 1 | 45071.87 | −1.015e38 | −2.202e39 | 5.194e39 |
| 2 | 45024.72 | −3.007e37 | +2.186e38 | 4.763e39 |
| 4 | 45005.88 | −7.822e36 | −5.643e38 | 7.313e39 |

The signed global error decreases by a factor of 13. The absolute
radiation residual does not converge in this comparison. It is
38%, 35% and 54% of the escaping H₂ energy, used here only as a
reference scale. These are different radiation processes. None of
these percentages measures the error of the H₂ transfer.

In the original interval the largest local ratio is 9288 in shell
2, with group 4 contributing the largest magnitude in that shell.
The ratio divides the sum over groups and stages by total final
radiation energy in the shell. A rapidly exchanging medium can
process much more than it stores. This ratio alone cannot distinguish
loss of precision from inadequate nonlinear convergence.

### How much does one floating-point increment matter?

The [fixed-state check](spacing.csv) recomputes the absorption
coefficient κ_E at each endpoint. In the shell with the largest
relative residual, take the group contributing the largest magnitude.
The linear column gives c κ_E ulp(E) Δm C₂ Δt in erg. C₂ Δt is the
duration multiplying the final TR-BDF2 residual. The up and down
columns also include rounding of the individual absorption products.
The check holds density, opacity, emission and every other variable
fixed. It excludes the separate IR storage and angular update.

At 312, the linear scale is 2.58e35 erg. It exceeds total endpoint
radiation energy in shell 2 by a factor of 187, but amounts to only
2.01% of the 1.286e37 erg gross residual over both stages and all
groups there. Over 73 selected shell and group pairs the median
fraction is 2.45% and the maximum 6.50%. At 260, the largest
recorded local ratio occurs at shell 14 in group 5
and the scale is only 1.25e−16 of that shell's gross residual.

These are sensitivity scales. They cannot attribute the measured
residual to arithmetic or bound the total error. A perturbation of
one group in the saved state excludes changes of opacity, emission,
other groups, thermal coupling and solver weights.

The [Newton stage audit](trace/README.md) finds exact agreement
between the solver and reported continuum rows. At 260 a positive
group cannot satisfy the midpoint equation at fixed transport and
opacity. Two half steps reduce the absolute residual 79-fold.
At 312 and 328 the corresponding local corrections are tiny.

## Where the time goes

The [accepted costs](cost.csv) range from 41 simulated seconds per
solver second in steps 269–279 to 316 in 301–328. The latter 28
steps cover 239,329 s. These are local rates of progress.

An [independent profile](profile/cost.csv) reproduced steps 268–270
exactly. Excluding the warmup, 2353 of 3677 [samples](profile/samples.csv)
include the H₂ transfer solve (64.0%), 666 include a Jacobian product
(18.1%) and 264 include the convection response (7.2%). Counts can
overlap. In [steps 129–130](../../fallback/README.md) line transfer
accounted for 18.4%. Benchmark any acceleration on both regimes and
require agreement in the populations, shell losses and escaping
luminosity.

The resumed process peaked at 6.03 GiB RSS including compilation.
In the separate profile, the state occupied 248,088 bytes, the Newton
workspace 20.76 MB and the line workspace 2.07 MB. The two profiled
steps each allocated 362–379 MB cumulatively. The [verified explorer
response](explorer.json) contained 329 frames and 17,502,800 bytes
of profiles. The phone-sized test compared 99 frames from 230 to
328 with their independently replayed faces and histories.

## Archive and reproduction

The local archive `run57-step328.tar.gz` contains the managed directory
including inputs, solver source, state, checkpoints and exports.
All 460 regular files were compared with the originals. SHA-256 is
`027edfc5705b9cd7ba96bb118a8e0cc75de995eb787fb9c8393af023755e8836`.
The [restart record](latest.toml) identifies the accepted checkpoint.
The [hash suffix](prefix.sha256) extends step 255 through 328.
Keep the external molecular tables identified in the [run guide](../../README.md).
Do not resume from a refinement, a scratch stage or the reverse-product
experiment.

Use the same Julia 1.12.6 environment and solver 900a318f as the
[earlier crossing](../README.md). Use the original RUN, original
TABLES and a fresh OUT. The browser check requires the live service.
The profile counts and timing depend on the host.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
mkdir "$OUT"
d=docs/verification/z19-density
f="$d/surface/later"
p="$OUT/through328"
s="$OUT/surface"
python3 -B scripts/cloud_prefix.py "$RUN" 328 "$p" --extend
cat "$d"/{startup,continuation,crossing,origin,fallback,thermo,molecular,iteration,opaque,sequence,destruction,hd-cycle,pool,surface,surface/later}/prefix.sha256 | cmp - "$p/prefix.sha256"
python3 -B scripts/cloud_line_budget.py "$p" > "$p/lines.csv"
python3 -B scripts/cloud_cost.py "$p" 236 255 268 279 300 328 | cmp - "$f/cost.csv"
for k in solver diagnostics conservation radiation_budget h2_stages lines
do
  awk -F, 'NR==1||$1+0>255' "$p/$k.csv" | cmp - "$f/$k.csv"
done
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER")
"${j[@]}" scripts/cloud_surface.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$s" 230 328 24
python3 -B test/check_cloud_surface.py "$s" "$p/diagnostics.csv" > "$s/changes.csv"
for k in surface changes
do
  awk -F, 'NR==1||$1>255' "$s/$k.csv" | cmp - "$f/$k.csv"
done
python3 -B test/check_cloud_surface.py "$s" "$p/diagnostics.csv" --balance | cmp - "$f/balance.csv"
python3 -B scripts/cloud_surface_episodes.py "$s/surface.csv" | cmp - "$f/episodes.csv"
"${j[@]}" scripts/profile_cloud_steps.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$OUT/profile" 268 270 2.840184e14
r="$OUT/ref270"
"${j[@]}" scripts/refine_cloud_step.jl "$TABLES" "$RUN" "$r" 270 1 2 4 --shells --momentum-face=12
cmp "$r/resolution.csv" "$f/ref270/resolution.csv"
python3 -B test/check_cloud_momentum.py --intervals "$RUN" "$r" | cmp - "$f/ref270/momentum-audit.csv"
python3 -B test/check_cloud_convection.py "$r" --run "$RUN" | cmp - "$f/ref270/transport.csv"
r="$OUT/ref312"
"${j[@]}" scripts/refine_cloud_step.jl "$TABLES" "$RUN" "$r" 312 1 2 4 --radiation
h5diff -q "$RUN/ck/ck_000000312.h5" "$r/bins-1.h5"
python3 -B test/check_refined_radiation.py "$r" "$p" | cmp - "$f/ref312/summary.csv"
"${j[@]}" scripts/cloud_absorption_spacing.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$OUT/spacing.csv" 256 328
python3 -B test/check_absorption_spacing.py "$OUT/spacing.csv" "$p" | cmp - "$f/spacing.csv"
python3 -B scripts/cloud_prefix.py "$RUN" 328 "$p"
node test/explorer_surface.cjs "${BASE}?run=run57" "$s/surface.csv" "$d/surface/check.csv"
```
