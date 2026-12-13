# Convection after restoring low-temperature detachment

Run 41 evolves the original Run 36 cloud with the [paired rates](../)
from step zero. This is a sensitivity experiment. Neither its initial
inversion nor its convective transport is suitable for a flagship run.
No gas state was repaired. The solver revision is
`b0a6fed648c361d5e8af2ed5c9143129ec2114c0`.

## Timing and direction of heat flow

[Initially](shared.csv) the gas, mesh and radiation moments agree.
Recomputed H₂ level populations differ by at most 4.70e−38 in absolute
value. At [step 19](shared19.csv), 8.863351280212402e9 s, the maximum
temperature difference **between runs** is 1.46e−10 K or less.
Within Run 41 shells 83 and 84 already differ by 20.1 K. Step 20
lands at different times in the two histories. Compare at physical
times only.

At 2.93748982715546e10 s (step 33), the [donor](donor.csv) has
960.1 H nuclei cm⁻³, x(H₂) = 0.001076 and an H⁻ channel source of
8.63e−16 H₂ molecules cm⁻³ s⁻¹. The old runaway molecular source
is absent over this interval. The temperature split keeps growing.

| Shell | Mass (g) | T (K) | Convection | H₂ lines | Net |
|---|---:|---:|---:|---:|---:|
| 83 | 5.966e33 | 17.63 | −1.39777 | +1.86e−7 | −1.43771 |
| 84 | 1.858e34 | 230.62 | +0.44889 | −3.14e−4 | +0.44739 |

[Instantaneous rates](energy.csv) are in erg g⁻¹ s⁻¹ with heating positive.
Net includes other terms, notably −0.04004 in radiation exchange in
shell 83. The mass-weighted convective terms cancel to rounding. Energy
conservation alone cannot detect this problem.

[Face 83](faces.csv) carries 8.33903e33 erg s⁻¹ outward at only
36.28 cm s⁻¹ turbulent speed. Using a common response frequency
at that face gives 8.34337e33 erg s⁻¹, a change of 0.052%.
The linear fractional density deficit is 1.212, outside the regime
where it can represent a positive parcel density. The [parcel
derivatives](response.csv) and the [independent shell check](check.csv)
are retained. Neither a frequency change alone nor the restored
chemistry resolves the [transport failure](../../). This result
does not establish a lower density cutoff or a replacement model.

## How far could convection travel?

The [speed integral](travel.csv) starts at saved step 1. Integrating
the face speed w by trapezoids gives 5.33e11 cm by step 33, only
6.55e−7 of the half mixing length ℓ/2 used in the temperature
contrast. Both runs start with w = 0. Even holding the first recorded
speed through the omitted first 2e6 s would add only 4946 cm.
The face speed is a turbulent velocity scale. This integral compares
scales at one fixed radius and cannot track a material parcel.

The implemented flux is ρ w Δh with Δh = c_P T θ. Here θ is the
fractional parcel temperature contrast including losses. Dividing
out ρ w isolates the heat assigned per transported gram. At step 33
Δh is 5.813e15 erg g⁻¹. A translational enthalpy scale for the gas,
(5/2) times mean gas pressure divided by mean density, is 2.434e10
erg g⁻¹. This comparison excludes radiation, internal excitation and
binding. It is a diagnostic scale, not an energy ceiling.

At step 1 the ratio is already 1.69e5 in [both runs](../../../travel.csv).
The linear density deficit is already 1.217. Turbulent speed builds
slowly while the thermodynamic contrast uses the full mixing length
immediately. A future model needs to justify **both** the radiation
carried with a parcel and how the contrast develops from rest. A
density threshold would leave these two questions unanswered.

Mass and heat columns integrate 4πr²ρw and the actual convective power
by the same trapezoids. They estimate a transport scale and endpoint
quadrature only. They do not measure net advected mass or replace
the integrator's stage weights in an energy audit.

## Reproduce

From the analysis checkout set RUN36 and RUN41 to the run roots,
SOLVER to the Run 41 checkout HERE to this report directory and OUT to a new directory. The
[history](history/) pins checkpoints 0 through 33.

```sh
python3 -B scripts/cloud_prefix.py --at-least "$RUN41" 33 "$HERE/history"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/cloud_shell.jl "$RUN41" "$HERE/history/prefix.sha256" "$OUT" 1 33 84
python3 -B scripts/cloud_chemistry.py "$RUN41" 1 33 --zone 83 > "$OUT/donor.csv"
python3 -B test/check_cloud_shell.py "$RUN41" "$OUT" 1 33 84 > "$OUT/check.csv"
python3 -B test/check_cloud_travel.py
python3 -B scripts/cloud_travel.py "$OUT" 83 | cmp - "$HERE/travel.csv"
python3 -B scripts/cloud_travel.py "$HERE/../../.." 83 | cmp - "$HERE/../../../travel.csv"
for n in 0 1 10 19; do
  ck=$(printf 'ck/ck_%09d.h5' "$n")
  python3 -B scripts/compare_cloud_states.py "$RUN36/$ck" "$RUN41/$ck" > "$OUT/shared${n#0}.csv"
done
```
