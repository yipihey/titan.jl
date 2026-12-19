# Tighter radiation weighting on five saved proposals

The [mask experiment](../README.md) retained radiation equations
above the positivity guard. In revision 86dd911 the crossover for
downweighting a weak group was reduced from 1e−10 to eps(Float64)
of total radiation energy, and the corresponding flux scale was
changed consistently. This tests whether resolving a group at the
precision of the sum helps. It does not establish an appropriate
physical tolerance. Neither experimental change is in the primary
solver.

| Proposal | Mask GMRES | Tighter GMRES | Time advanced relative to mask |
|---|---:|---:|---:|
| 200 | 104 | 354 | 1 |
| 148 | 160 | 2,505 | 1/8 |
| 166 | 277 | 2,570 | 1/16 |
| 195 | 209 | 3,983 | 1/16 |
| 115 | 717 | 973 | 1 |

The [trial summaries](summary.csv) include retries in the iterative
linear solve counts. See [attempts](start.csv) and [stage outcomes](finish.csv).
The first wall time includes compilation. Several rejected stages at
148 and 166 reached 25 iterations with a small residual and large
correction. The change is expensive even in the case without a retry.

## Equal clocks

At [200](equal-200.csv), the maximum fractional temperature and density
changes were 1.42e−13 and 4.61e−14. The maximum absolute H₂ fraction
change was 5.21e−18. The peak Lyman–Werner energy density fell from
3.303e−22 to 6.300e−23 erg cm⁻³. The maximum pointwise difference
divided by the original peak was 0.818. Neither the [mask](mask-faces.csv)
nor the [tighter calculation](weight-faces.csv) had interior Lyman–Werner
fluxes above both neighboring cE values at this endpoint. Passing that
check alone cannot certify the group energy.

At [115](equal-115.csv) the corresponding maximum fractional temperature
and density changes were 2.56e−11 and 1.68e−13. The largest pointwise
Lyman–Werner energy difference was 98.7% of the original peak.
The two equal-time pairs both show sensitivity in the weak band.
Across all five cases this change took more GMRES iterations and
never advanced farther. It remains a diagnostic only.

For 148 the new endpoint clock matches the first accepted step in the
[eight-part subdivision](../../../rosseland/replay/refinement/substeps.csv).
The centre temperatures were 430.515655859823 and 430.515655859829 K.
The subdivision used a slightly different step duration before rounding
the time. There is no full state comparison. For 166 and 195 the endpoints also
differ, so a profile difference would mix time evolution with weighting.
The [original control clocks](compare.csv) are included for reference.

In revision 86dd911 run the following with the original checkpoints,
one Julia and BLAS thread and a fresh OUT. The [hashes](trials.sha256)
apply to the five saved states. Use the helpers from e39e211 for
comparisons. MASK is the corresponding output of 1b85847.

```sh
julia -O2 --compiled-modules=existing --project=. --startup-file=no \
  scripts/trace_cloud.jl "$TABLES" "$OUT" "$ORIGINAL" 200 148 166 195 115 --compare
python3 scripts/compare_cloud_states.py "$MASK/trial-200.h5" "$OUT/trial-200.h5"
python3 scripts/radiation_faces.py "$OUT"/trial-{200,148,166,195,115}.h5
```
