# Run 57 crosses the candidate protostar threshold

Step 237 is the first flagged checkpoint. It agrees with the saved
milestone in every field. This is a **candidate**. The calculation
has unresolved chemistry, energy and spatial resolution questions.

The [surface history](surface.csv) uses shell numbers, so face 1
is the outer boundary of the central shell. The slow core ends at
the last consecutive face with speed below 0.1 times the sound speed
of its inner shell. The [surface algorithm](../../../../src/diagnostics/StellarDiagnostics.jl)
uses different velocity and density tests. The [independent check](../../../../test/check_cloud_surface.py)
reconstructs its slow region, sonic jump, chemical criterion and
density fallback from the replayed face data. All 19 consecutive
positive samples through step 255 have a candidate sonic jump. They
[span](episodes.csv) 249,272 s. This measures sampled persistence.
The [subsequent history](later/README.md) extends the check through
the wall limit at 328.

| Step | Central T (K) | H fraction in H₂ | Core face | Surface face | Surface mass (M☉) | Peak static error in core |
|---:|---:|---:|---:|---:|---:|---:|
| 237 | 6,749 | 0.24658 | 10 | 18 | 0.001141 | 3.15% |
| 241 | 11,023 | 0.08415 | 9 | 16 | 0.001013 | 5.64% |
| 255 | 33,254 | 0.04558 | 9 | 13 | 0.001853 | 1.77% |

At step 237 the density is 3.71418e−4 g cm⁻³. The chemical criterion
requires a central H₂ fraction below 0.25 at this density. The
[change to step 238](changes.csv) includes a gain of 0.00013834 M☉
inside face 18 and a decrease of 0.00040748 M☉ due to selecting
face 17. The surface estimator uses mean density two faces outside
the selected surface. At 255 it gives 0.680 M☉/yr while the discrete
mass flux gives 0.460 M☉/yr at that face. Neither is a time average.

## Forces and temporal resolution

The peak static error is the largest magnitude of pressure (including
turbulence) plus radiation plus gravity, divided by local gravity in
magnitude. It excludes advection and viscosity. The [face records](faces.csv)
also include the velocity derivative allowing for the changing mass
at fixed radius. This is a dynamical collapse.

In [Run 56](../../z19-wide/surface/README.md), step 240 at central
density 1.063e−3 g cm⁻³ had a radiation force of +20.04 cm s⁻² at
face 13. Run 57 brackets that density at steps 240 and 241. Its
[group 1 force](groups.csv) is +4.82e−9 and +6.06e−9 cm s⁻² at
the same radius, in close agreement with the respective stationary
pressure gradients. This compares different trajectories and cannot
isolate a single change. The [earlier controlled replays](../../z19-wide/surface/weighted/README.md)
tested the angular update at the same starting state.

Each [crossing replay](ref237/surface.csv) starts at the exact step
236 state and covers the same 39,472.575081 s. Both clock words agree.
All three endpoints select surface 18 and sonic face 19.

| Steps | Central T (K) | H fraction in H₂ | Surface mass (M☉) | Signed energy imbalance (erg) |
|---:|---:|---:|---:|---:|
| 1 | 6748.61 | 0.246577 | 0.001141394 | 1.119e39 |
| 2 | 6739.10 | 0.247788 | 0.001141284 | 2.713e38 |
| 4 | 6736.76 | 0.248085 | 0.001141256 | 6.680e37 |

The [step 215 check](ref215/resolution.csv) also reduces the signed
imbalance by a factor of about sixteen in four steps. On the
[accepted trajectory](lines.csv) the imbalance reaches 6.70% of
escaping H₂ energy at 254. That ratio compares two energy scales
and cannot attribute the error to line transport. At 255 the sum
of absolute radiation residuals exceeds the signed total imbalance.
Temporal refinement of one interval cannot certify this history.

## Two kinds of cancellation

The [channel check](check.csv) finds opposite signs for the sum of
the six rounded channels and the independently exported central
total at steps 230, 233, 235–238 and 241. The explorer history
`centre_h2_sum_ratio` exposes this loss on export. It uses a
compensated sum. At 237 the rounded channels sum to +8.01e15 while
the stored net is −1.53e14 molecules cm⁻³ s⁻¹.

Step 239 shows a different failure. The [original kinetic calculation](cycle.csv)
evaluates the reverse product as exp(log K₂ + log nH₂). The forward
and reverse rates almost cancel. Recomputing only the neutral
three-body pair using 256-bit arithmetic, keeping its Float64 log K₂,
collider factor and densities fixed, changes the central net from
−1.62e14 to +2.46e14 molecules cm⁻³ s⁻¹. An independent 90-digit
decimal check recovers the same rounded result. The [local arithmetic
errors](rounding.csv) at 239 are −4.08e14 with the original expression
and +1.58e13 with direct multiplication by exp(log K₂). The fused
column also compensates the rounding of the forward square.
This test holds every other rate fixed. It neither resolves the
[conflicting equilibrium ratios](../hd-cycle/README.md) nor implies
that the actual H₂ fraction increases between snapshots.
The [direct-product trial](product/README.md) checks all 26 central
states and repeats three complete intervals with the revised arithmetic.

## Reproduce

Use the [Run 57 environment](../README.md) with Julia 1.12.6, the
900a318f project and original tables. Use a fresh OUT and the
verification checkout. Timing and allocation counts can vary.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
mkdir "$OUT"
d=docs/verification/z19-density
f="$d/surface"
p="$OUT/through255"
python3 -B scripts/cloud_prefix.py "$RUN" 255 "$p" --extend
cat "$d"/{startup,continuation,crossing,origin,fallback,thermo,molecular,iteration,opaque,sequence,destruction,hd-cycle,pool,surface}/prefix.sha256 | cmp - "$p/prefix.sha256"
python3 -B scripts/cloud_line_budget.py "$p" > "$p/lines.csv"
for k in solver diagnostics conservation radiation_budget h2_stages lines
do
  awk -F, 'NR==1||$1+0>215' "$p/$k.csv" | cmp - "$f/$k.csv"
done
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER")
s="$OUT/surface"
"${j[@]}" scripts/cloud_surface.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$s" 230 255 24
python3 -B test/check_cloud_surface.py "$s" "$p/diagnostics.csv" | cmp - "$f/changes.csv"
python3 -B scripts/cloud_surface_episodes.py "$s/surface.csv" | cmp - "$f/episodes.csv"
for k in surface faces groups
do
  cmp "$s/$k.csv" "$f/$k.csv"
done
o="$OUT/chem"
"${j[@]}" scripts/cloud_hd_cycle.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$o" 170 241 --rounding
python3 -B scripts/cloud_chemistry.py "$RUN" 170 241 > "$o/central.csv"
python3 -B test/check_hd_cycle.py "$o/cycle.csv" "$o/central.csv"
python3 -B test/check_h2_rounding.py "$o" "$o/central.csv" > "$o/check.csv"
python3 -B scripts/cloud_neutral_pool.py "$o/cycle.csv" > "$o/pool.csv"
for k in cycle rounding central check pool
do
  awk -F, 'NR==1||$1>215' "$o/$k.csv" | cmp - "$f/$k.csv"
done
for k in 215 237
do
  face=1
  if [ "$k" = 237 ]; then face=18; fi
  r="$OUT/ref$k"
  "${j[@]}" scripts/refine_cloud_step.jl "$TABLES" "$RUN" "$r" "$k" 1 2 4 --shells --momentum-face="$face"
  h5diff -q "$RUN/ck/ck_000000$k.h5" "$r/bins-1.h5"
  cmp "$r/resolution.csv" "$f/ref$k/resolution.csv"
  python3 -B scripts/refinement_cost.py "$RUN" "$r" > "$r/cost.csv"
  python3 -B scripts/refinement_mass.py --centre "$RUN" "$r" | cmp - "$f/ref$k/centre.csv"
  python3 -B scripts/refinement_heat.py "$RUN" "$r" | cmp - "$f/ref$k/heat.csv"
  python3 -B test/check_cloud_convection.py "$r" --run "$RUN" | cmp - "$f/ref$k/transport.csv"
  python3 -B test/check_cloud_momentum.py --intervals "$RUN" "$r" | cmp - "$f/ref$k/momentum-audit.csv"
  python3 -B scripts/compare_cloud_states.py "$r/bins-1.h5" "$r/bins-4.h5" | cmp - "$f/ref$k/diff14.csv"
done
"${j[@]}" scripts/cloud_surface_refinement.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$OUT/ref237" "$OUT/crossing.csv" 237 1 2 4
cmp "$OUT/crossing.csv" "$f/ref237/surface.csv"
python3 -B scripts/cloud_prefix.py "$RUN" 255 "$p"
node test/explorer_surface.cjs "${BASE}?run=run57" "$f/surface.csv" "$f/check.csv"
```
