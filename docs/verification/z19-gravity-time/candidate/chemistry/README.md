# Sensitivity of the central H₂ rate at the first candidate surface

The [reconstructed reactions](cycle.csv) match the independently
exported [central samples](central.csv) at their stored Float32
precision. Two numerical effects and a physical consistency issue
matter here.

1. Adding the rounded channels reverses the sign of the stored net at
   steps 326, 329 and 332–334. At 332 the neutral three-body pair
   contributes +1.55747 × 10²⁴ molecules cm⁻³ s⁻¹ and the HD exchange
   −1.56304 × 10²⁴. Other reactions bring the solver total to
   −4.15976 × 10¹⁴. The [rounded sum](balance.csv) is +3.23209 × 10¹⁶.
2. Rounding in the kinetic calculation already matters before export.
   The [256-bit calculation](rounding.csv) holds the Float64 densities,
   collider factor and log equilibrium constant fixed. Replacing just
   the neutral pair gives −1.82170 × 10¹⁴ at 332, a 56.2% reduction
   in magnitude. The numerical error in this pair falls from
   −2.33806 × 10¹⁴ to −6.40832 × 10¹¹ with the previously tested
   [direct product](../../../z19-density/surface/product/README.md).
   Across steps 280–334 this replacement by the high precision pair
   preserves every central net sign. It cannot establish the accuracy
   of the remaining reactions or of the evolving solution.
3. The neutral exchange rate ratio at step 332 is 5.069 times the
   value implied by the two association equilibria. Holding the ionic
   reservoirs fixed, the [neutral pool](pool.csv) admits a nonzero
   stationary current of 1.559 × 10²⁴ molecules cm⁻³ s⁻¹. Enforcing
   detailed balance by changing only the exchange ratio shifts the
   stationary fraction of neutral deuterium nuclei in HD by −0.2642.
   Changing the HD association equilibrium instead shifts it by +0.0453.
   These are offline sensitivities. The [cycle analysis](../../../z19-density/hd-cycle/README.md)
   explains the inconsistency. The trajectory uses the original rates.

## Reproduction

Use the [candidate inputs and environment](../README.md). The archive
combines two read-only audits of steps 280–314 and 315–334. One invocation
can reproduce the combined interval. The independent Python checks use
90-digit decimal arithmetic for the pair and 50 digits for the pool.

```bash
p=docs/verification/z19-gravity-time/candidate/chemistry
o="$OUT/cycle"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/cloud_hd_cycle.jl "$TABLES" "$Z" "$d/prefix.sha256" "$o" 280 334 --rounding
python3 -B scripts/cloud_chemistry.py "$Z" 280 334 > "$o/central.csv"
python3 -B test/check_hd_cycle.py "$o/cycle.csv" "$o/central.csv" 280 334
python3 -B test/check_h2_rounding.py "$o" "$o/central.csv" | cmp - "$p/balance.csv"
python3 -B scripts/cloud_neutral_pool.py "$o/cycle.csv" | cmp - "$p/pool.csv"
```
