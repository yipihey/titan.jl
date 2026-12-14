# Timestep resolution during rapid neutral H₂ formation

[Step 145](../three-body/opacity/README.md) takes the central fraction
of hydrogen nuclei bound in H₂ from 17.16% to 20.81%. Replay from
checkpoint 144, first demanding exact recovery of the original
endpoint and controller, then dividing its 2.918045400706e9 s into
two and four equal intervals. Each calculation reached the same
two-part clock with no retries. All replays use the original equations,
tolerances and 100 shells. The live calculation retains the original step.

| Steps | Central ρ (g/cm³) | Central T (K) | Central H₂ fraction | Escaped H₂ (erg) | Imbalance (erg) |
|---:|---:|---:|---:|---:|---:|
| 1 | 3.154014e−14 | 783.84238 | 0.208114 | 5.21572e44 | +1.186e41 |
| 2 | 3.151300e−14 | 783.85136 | 0.207717 | 5.21063e44 | +2.804e40 |
| 4 | 3.150601e−14 | 783.84496 | 0.207619 | 5.20937e44 | +6.656e39 |

The [absolute change](resolution.csv) in central H₂ fraction
falls from 3.96e−4 to 9.81e−5 on the second doubling. Escaped
energy changes by 5.09e41 erg and then 1.26e41 erg. Both ratios
are consistent with second-order behavior on this interval.
Central temperature changes direction. No order follows for it.
The four-step result differs from the unsplit solution by −0.108%
in central density, −0.238% in central H₂ fraction and −0.122%
in escaped H₂ energy. These differences do not estimate the
accumulated uncertainty in collapse time.

## Momentum and the origin

At both original endpoints shell 57 is the first shell below half
the central density. Evaluate the [momentum balance](momentum-audit.csv)
at face 56, its inner edge at 3.09838e15 cm. Integrate impulses
over the four substeps and divide by the duration and final dual
mass. Gravity gives −1.5171e−5 cm/s², pressure +1.3552e−5,
advection −4.3005e−6 and radiation +1.18e−17. The sum is
−5.9192e−6 cm/s². Including the change of mass at the face adds
+2.6511e−6 cm/s², giving the observed −3.2681e−6 cm/s².
The sum of absolute stage residuals in the same normalization
is 4.8e−20 cm/s².

The [centre audit](centre.csv) retains the original subnormal
velocity at radius zero. In the four-step result the first interior
face moves inward at 0.0581 cm/s. The temperature difference between
shells one and two is 1.45e−10 K. The [four substeps](cost.csv)
took 286 s and 6,441 GMRES iterations. The first row includes
compilation. Allocation counts sum all allocations during the calls.

## Reproduce

Use the same environment and archived solver as the
[earlier replays](../README.md). Start with a fresh output path.
Compare physical columns separately from runtime and allocations.

```sh
dest="$check/ref145"
python3 -B scripts/cloud_prefix.py "$RUN" 145 "$check/through-145" --extend
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/refine_cloud_step.jl "$TABLES" "$RUN" "$dest" 145 1 2 4 --momentum-face=56 --shells
python3 -B scripts/cloud_prefix.py "$RUN" 145 "$check/through-145"
python3 -B scripts/refinement_cost.py "$RUN" "$dest" > "$dest/cost.csv"
python3 -B scripts/refinement_mass.py "$RUN" "$dest" --centre > "$dest/centre.csv"
python3 -B test/check_cloud_momentum.py --intervals "$RUN" "$dest" > "$dest/momentum-audit.csv"
for file in centre resolution momentum-audit
do
  cmp "$dest/$file.csv" "docs/verification/z19-wide/ref145/$file.csv"
done
```
