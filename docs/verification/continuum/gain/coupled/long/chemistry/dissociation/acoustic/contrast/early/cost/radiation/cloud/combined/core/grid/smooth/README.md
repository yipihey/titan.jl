# Smooth grid reaches the same clock limitation

Run 37 [stopped](status.toml) at step 340 and 4.330691 Myr.
The [next proposal](latest.toml) was 0.00709888 s. At this epoch
the Float64 spacing is 0.015625 s and the proposed sum rounds to
the previous time. All 341 checkpoints verified against the
[manifest](prefix.sha256). The solver rejected the next step before
modifying the state. This is a numerical stop. The legacy clock in
8e853c3 predates the separate compensated time experiment 017c57b.

During the last five accepted steps, the total of the durations
passed to the integrator was 0.0558641 s. The reported clock
advanced 0.078125 s. These five steps used 58.24 wall seconds,
119 GMRES iterations and 15 line transfers. The [costs](cost.csv)
include cold compilation in step one and brief diagnostic pauses
between steps 289 and 290. Process peak RSS was 6.59 GB including
compilation.

The [central profile](centre.csv) gives a temperature of 13,094 K
at the end. The [density maximum](endpoint.csv) is in shell 37 at
758 K. The central convective heating rate is 9.31e12 erg g⁻¹ s⁻¹.
H₂ lines are heating that shell at 61.9 erg g⁻¹ s⁻¹. Independent
reconstruction of the [first face](power.csv) gives inward power
8.09e26 erg s⁻¹ at turbulent speed 15.06 cm s⁻¹. Its implied
enthalpy density exceeds the two-cell gas thermal scale by
6.26e8 in magnitude. See the [central comparison](../../) for
the definition and limitations of this scale. Smoothing the radial
grid leaves the anomalous heat transfer unresolved.

No unchanged, unbalanced step was found by the
[Run 36 stall diagnostic](../../../../buoyancy/stall/). Neither
the large central temperature nor the tiny final timestep
identifies a physical milestone.

## Reproduction

Set RUN to the original Run 37 directory and HERE to this record.
Run these checks from the analysis checkout.

```sh
set -e
python3 -B scripts/cloud_prefix.py "$RUN" 340 "$HERE"
cmp "$RUN/status.toml" "$HERE/status.toml"
cmp "$RUN/latest.toml" "$HERE/latest.toml"
python3 -B scripts/cloud_cost.py "$HERE" 0 1 243 300 320 335 340 | cmp - "$HERE/cost.csv"
python3 -B scripts/cloud_centre.py "$RUN" 277 340 | cmp - "$HERE/centre.csv"
python3 -B scripts/cloud_density.py "$RUN" --steps 340 --shell 1 | cmp - "$HERE/endpoint.csv"
python3 -B scripts/cloud_enthalpy.py "$RUN" 340 340 1 | cmp - "$HERE/power.csv"
python3 -B scripts/cloud_stall.py "$RUN" 340
```
