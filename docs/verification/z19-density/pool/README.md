# How much does the H₂ and HD circulation change abundances?

The [preceding comparison](../hd-cycle/README.md) held H and H₂
fixed. Here both molecular abundances can change. In this restricted
system, eliminating the same current two different ways changes the
fraction of neutral deuterium in HD by up to 0.124 at step 215. The
fraction of neutral hydrogen in H₂ changes by less than 0.000005.
Neither intervention has been applied to Run 57.

## Fixed-temperature diagnostic

Use h, x, d, y for number densities of H, H₂, D and HD. Hold the
neutral pools H = h + 2x + y and D = d + y fixed. Titan's
`species_densities` accounts for the hydrogen in y, and the kinetic
source includes reciprocal H₂ and H⁺ exchange. The test keeps only
the following three reversible pairs. It freezes the temperature,
ionic reservoirs, dissociation constants and common collider factor
m at each [saved central state](cycle.csv).

* H₂ formation A = m(h² − K₂ x)
* HD formation B = m(h d − K_HD y)
* Exchange toward HD E = k₅₄ x d − k₅₅ h y

Stationarity requires A = E = −B. It permits nonzero circulation.
For fixed y, A+B = 0 gives a quadratic with one positive h. For
K_HD ≥ K₂/2, h increases with y, so x decreases and A increases.
E decreases while densities stay positive. Thus the physical
root of E−A is unique. The [diagnostic](../../../../scripts/cloud_neutral_pool.py)
bisects in y, with 50-digit decimal arithmetic to reduce cancellation.
The input coefficients are reconstructed from the exported Float64
products, so the extra digits do not improve physical precision.

Detailed balance instead requires A = B = E = 0. Either set
k₅₄/k₅₅ = K₂/K_HD (exchange column), or set K_HD = K₂ k₅₅/k₅₄
(association column). Solve H = h + 2h²/K₂ + D h/(h + K_HD)
independently for these two cases. All deltas in the [results](pool.csv)
are relative to the original stationary solution at that step,
including the saved minus stationary differences. Fractions use
2x/H and y/D, excluding ions.

| Step | Stationary 2x/H | Stationary y/D | Exchange Δy/D | Association Δy/D |
|---:|---:|---:|---:|---:|
| 170 | 0.99984 | 0.99990 | −0.000089 | +8.31e−10 |
| 190 | 0.98154 | 0.98875 | −0.01705 | +1.35e−7 |
| 201 | 0.92520 | 0.96052 | −0.07674 | +5.80e−7 |
| 215 | 0.88468 | 0.94320 | −0.12439 | +1.25e−6 |

The saved H₂ fraction differs from this stationary value by −0.172
at 170 and +1.17e−9 at 215. At 215 the full chemical source still
destroys 6.74e8 H₂ molecules cm⁻³ s⁻¹ amid opposing rates near
1.04e12. Use the separately exported net rate. Summing rounded
channel values loses precision. Neither stationary calculation
predicts the thermal history or chooses the correct inverse rate.
The [EOS and thermal comparison](../../z19-wide/three-body/hd-cycle/coupled/README.md)
gives additional independent constraints.

## Collapse checks

Steps 202–215 advance 43.77 million seconds in 405.16 seconds of
[recorded solver time](solver.csv), with four retries. At 215,
the central temperature is 2539 K and density 1.879e−7 g cm⁻³.
The [first interior face](central-face.csv) is moving inward at
2.60 m/s. Pressure supplies 98.0% of the magnitude of gravity and
radiation supplies 2.37e−6 of it. The [Mach 0.1 core](surface.csv)
shrinks from 28 to 20 interior faces across steps 201–215. None
of these snapshots has a protostar flag. The peak fractional static
force imbalance in that core at 215 is 8.87%. Small velocities alone
cannot establish hydrostatic balance.

The [line reconstruction](check.csv) finds 188 lines with optical
depth above one through the diameter at systemic velocity by step
215, compared with 140 at 201. The largest depth rises from 2652
to 21525. The [overall signed imbalance](lines.csv) at step 215
is 0.0631% of the escaped line energy.

The [transfer replays](refinement.csv) recover the saved populations
at steps 201 and 215. The [centre](shells.csv) changes from net line
cooling to heating between these samples. Shell 53 has the largest
positive line loss at both. At 215, doubling frequency sampling alone
changes the radial loss profile by 1.92e−10 in relative L¹ norm,
while doubling the rays changes it by 0.232%. Quadrupling both reduces
the escaping power by 0.3215%. This measures transport resolution at
the same gas state, with no feedback on the collapse.

## Reproduce

Use the [Run 57 environment](../README.md) with Julia 1.12.6,
solver 900a318f, the original inputs and a fresh OUT.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
mkdir "$OUT"
d=docs/verification/z19-density
f="$d/pool"
p="$OUT/through215"
python3 -B scripts/cloud_prefix.py "$RUN" 215 "$p" --extend
cat "$d"/{startup,continuation,crossing,origin,fallback,thermo,molecular,iteration,opaque,sequence,destruction,hd-cycle,pool}/prefix.sha256 | cmp - "$p/prefix.sha256"
python3 -B scripts/cloud_line_budget.py "$p" > "$p/lines.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 170 215 > "$p/central.csv"
for k in solver diagnostics conservation radiation_budget h2_stages lines central
do
  awk -F, 'NR==1||$1+0>201' "$p/$k.csv" | cmp - "$f/$k.csv"
done
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER")
"${j[@]}" scripts/cloud_hd_cycle.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$OUT/hd" 170 215
c="$OUT/hd/cycle.csv"
python3 -B test/check_hd_cycle.py "$c" "$p/central.csv"
awk -F, 'NR==1||$1>201' "$c" | cmp - "$f/cycle.csv"
python3 -B test/test_cloud_neutral_pool.py
python3 -B scripts/cloud_neutral_pool.py "$c" | cmp - "$f/pool.csv"
"${j[@]}" scripts/line_depths.jl "$TABLES" "$OUT/depth" "$RUN" 0 215
python3 -B scripts/check_line_depths.py "$TABLES" "$RUN" "$p" "$OUT/depth" | awk -F, 'NR==1||$1>192' | cmp - "$f/check.csv"
"${j[@]}" scripts/line_refinement.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$OUT/lines" 201 215
cmp "$OUT/lines/refinement.csv" "$f/refinement.csv"
awk -F, 'NR==1||$4==1||$4==53' "$OUT/lines/profile.csv" | cmp - "$f/shells.csv"
s="$OUT/surface"
"${j[@]}" scripts/cloud_surface.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$s" 201 215 40 --unflagged
python3 -B test/check_cloud_surface.py "$s" "$p/diagnostics.csv" | cmp - "$f/changes.csv"
cmp "$s/surface.csv" "$f/surface.csv"
awk -F, 'NR==1||$3==1' "$s/faces.csv" | cmp - "$f/central-face.csv"
awk -F, 'NR==1||$2==1' "$s/groups.csv" | cmp - "$f/central-groups.csv"
python3 -B scripts/cloud_prefix.py "$RUN" 215 "$p"
```
