# H₂ line optical depths in the 100-cell cloud

For the original a120310 trial, [the time series](depths.csv) covers the
initial state and all 169 accepted endpoints through 4.31243 Myr. Each
row records the checkpoint SHA-256, the line with the largest absolute
systemic depth, the largest upper bound over all 231 lines and the sum of
the spontaneous powers. [Individual lines](lines.csv) are included at
steps 0, 86, 165 and 169.

For each transition we use the saved populations, the simulation's
collider densities and its signed absorption coefficient including
stimulated emission. The static depth is the diameter integral at line
centre with the velocity set to zero. The systemic depth includes both
legs of that ray at zero observer velocity, with the local thermal
Gaussian shifted by the mean face velocity. We keep the analytic tails
beyond the six-width cutoff of the transport calculation. For a bound
on the absolute depth at any frequency and impact parameter, sum each
shell's absolute peak opacity times its longest chord, the tangent to
its inner edge. Different shells can attain these maxima on different
rays. Inversions retain their sign in the two diameter integrals.

The largest single-line bound in 39,270 evaluations is 0.008116. At
step 169 the (1,3) → (0,1) line at 2.12183 μm has static depth 0.002832
and systemic depth 0.002762. Strong trapping by an individual H₂ line
cannot explain the slowdown in this sampled interval. This says nothing
about unresolved structure, continuum depths or future states. The
spontaneous power integrates the emissivity over volume, frequency
and solid angle. It omits absorption and stimulated emission and should
not be used as a net cooling rate.

Run from the project root, using the original table tree and a fresh
output path. The optional test fixture must point at a managed cloud
with the saved populations. The test independently sums upper-level
counts times the Einstein coefficient and photon energy.

```sh
julia --startup-file=no --project=. test/test_line_depths.jl "$TABLES" "$CLOUD"
julia --startup-file=no --project=. scripts/line_depths.jl "$TABLES" "$OUT" "$CLOUD" 0 169
```
