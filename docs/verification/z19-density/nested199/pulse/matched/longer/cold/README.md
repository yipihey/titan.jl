# The shorter steps also produce a cold shell

On this separate 199-shell replay, a second sharp temperature contrast
develops closer to the origin than in [Run 58](../../../enthalpy/cold/README.md).
At step 115 the convective flux goes from cold to hot on **both**
faces of shell 114. This occurs at 295,221 yr and 0.00130–0.00148 pc.
The managed history shows the same direction of transport at its
outer face 138 near 491,000 yr and 0.03286 pc. The two histories share
a physical state at step 34. They do not establish a converged age,
location or amplitude. A shorter timestep schedule alone did not
eliminate the failure.

## What the saved profiles show

![Three neighbouring temperatures and signed gas heating in shell 114](replay.png)

The [temperatures and signed rates](shell.csv) track shell 114
throughout. Temperatures are K. Positive convective rates add heat in
erg g⁻¹ s⁻¹. The time origin is the original cloud at z = 19.

| Step | Age (yr) | Shell 113 | Shell 114 | Shell 115 | Convection in 114 |
|---|---:|---:|---:|---:|---:|
| 76 | 294943.55 | 183.06 | 180.18 | 219.22 | −0.397 |
| 92 | 295156.81 | 251.16 | 363.96 | 134.89 | +2.40 |
| 100 | 295207.57 | 480.64 | 187.57 | 110.08 | −28.26 |
| 107 | 295217.97 | 585.35 | 57.06 | 110.96 | −50.61 |
| 108 | 295218.60 | 592.21 | 46.97 | 110.90 | −51.85 |
| 115 | 295220.76 | 614.25 | 11.53 | 110.56 | −55.05 |

At the last step [the two faces](faces.csv) carry −1.3351e−4
and +9.3466e−9 erg cm⁻² s⁻¹, respectively, outward positive.
Multiplying by area and differencing gives [contributions](check.csv)
of −55.044 and −0.00499 erg g⁻¹ s⁻¹ to the shell. The sum of all
other gas terms before H₂ line exchange is +1.958. The rates are
instantaneous and are not stage averages.

The [H₂ line term](lines.csv) switches from cooling to heating
between steps 107 and 108, when the shell crosses 54.5 K. At 115
the gas gains 1.816e−7 erg g⁻¹ s⁻¹ from the lines, about one part
in 303 million of its convective loss. The net gas rate is −53.09
erg g⁻¹ s⁻¹. The explorer reconstruction reproduces every saved
level population exactly at all 81 endpoints. The reported line
heating includes continuum return. Its largest absolute discrepancy
from minus the H₂ luminosity difference divided by shell mass is
4.21e−17 erg g⁻¹ s⁻¹ or less at this shell. This checks the local
line balance and does not establish the accuracy of all IR terms.

## Fixed-state tests

At step 115 the optical depths over the two mixing lengths are
1.05e−10 and 9.70e−11. The mean parcel Γ₁ is 1.119 on each face.
The [direct test of 54c5d2d](floor.csv) applies its smooth Γ₁ floor
separately to each side before forming the mean. Across 16,119 shell
samples the minimum is 0.90453 in shell 114 at step 115. The map
changes no signs of the buoyancy term or heat flux in 16,038 face
samples, 9,209 of which have nonzero heat flux. The largest absolute
change is 4.23e−14 erg cm⁻² s⁻¹ at face 113 and step 115, about
3.17e−10 of its magnitude. This test does not change sound speed or
re-solve the trajectory. The [red startup comparison](../../../../../../red/startup/README.md)
uses an earlier set of runs with different starting states.

Face 113 has speed 0.103
cm/s and mean cₚ of 1.56e21 erg g⁻¹ K⁻¹. Hold the state and speed
fixed and use the following offline comparisons.

* With only the background pressure changed to gas pressure,
  the flux is +1.288e−3 at face 113 and −8.259e−7 at face 114.
  The pressure definition can reverse both fluxes.
* Freezing the parcel composition leaves the inner flux at −1.341e−4.
  Additionally removing equilibrium radiation from the parcel at
  that same evolved background gives −1.124e−10. This isolates the
  large amplification associated with the parcel response. Neither
  test validates a replacement closure or changes either integration.

## Why the replay ends here

This is a prefix of the [shared schedule](../README.md) with 14
complete targets out of 28. Step 115 still targets 15. The 39 steps
after step 76 use 1,593 timed solver seconds, 1,662 GMRES iterations
and 213 line transfers with 24 error rejections. Peak process RSS
through this interval was 6.59 GB including compilation. The final
accepted step advances 0.157 yr at a cost of 107 s. With the cold
shell worsening and the step shrinking, I interrupted the offline
experiment during the next solve. No physical endpoint is inferred.
[Digests](replay.sha256) cover all four output tables and each of the
81 completed checkpoints. Neither managed run reads this replay.

## Reproduce

Use the [parent instructions](../../README.md) and solver `900a318f`.
The new optional step limit exits after writing the requested accepted
checkpoint. It does not change the physical clock targets or cap a
timestep. A separate execution bounded at step 35 reproduced the
original target table, first sequence and radiation records and all
checkpoint datasets and attributes. Use fresh paths. For the original
experiment, verify all files including the measured cost table. For a new execution, regenerate
the file manifest, since cost and HDF5 file metadata can vary. Compare
the numerical tables separately.

```bash
m="$f/matched/longer"
c="$m/cold"
trial="$OUT/replay"
"${j[@]}" scripts/cloud_retry_window.jl "$TABLES" "$FINE" "$f/pin/prefix.sha256" \
  "$trial" 34 41 4 --clock-from "$RUN" "$p/prefix.sha256" --through-step 115
(cd "$trial" && shasum -a 256 targets.csv sequence.csv radiation.csv cost.csv trial-{35..115}.h5) \
  > "$OUT/replay.sha256"
"${j[@]}" scripts/cloud_replay_cold.jl "$TABLES" "$FINE" "$f/pin/prefix.sha256" \
  "$trial" "$OUT/replay.sha256" "$OUT/probe" 35 115 114
python3 -B test/check_replay_cold.py "$FINE" "$f/pin" "$p" "$trial" \
  "$OUT/replay.sha256" "$OUT/probe" "$OUT/check.csv"
cmp "$OUT/check.csv" "$c/check.csv"
for name in shell faces lines floor
do
  cmp "$OUT/probe/$name.csv" "$c/$name.csv"
done
python3 -B "$m/cold_plot.py" > "$OUT/replay.svg"
rsvg-convert "$OUT/replay.svg" > "$OUT/replay.png"
```
