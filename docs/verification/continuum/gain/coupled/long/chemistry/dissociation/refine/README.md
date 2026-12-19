# Central transport during rapid H₂ dissociation at step 310

The [cloud calculation](../../../README.md) evolved from 2,735.55 to
2,804.23 K at its centre over 28.97 years. The fraction of hydrogen
nuclei in molecules, x, fell from 0.00113274 to 0.00070673.
The reaction time inferred from the final abundance and local net
destruction rate was only 0.1014 yr. That estimate ignores transport.

## Local competition at the endpoint

The [central rate decomposition](terms.csv) gives contributions
to dx/dt of +2.20364e−10 s⁻¹ from mixing, −2.20881e−10 s⁻¹ from
chemistry and +1.28616e−13 s⁻¹ from advection. Mixing alone replaces
99.77% of the local loss at that instant. The [first shell](first.csv)
contains 7.55e13 g. Its gas pressure differs from that in [shell
40](interior.csv), the density maximum, by only 1.56e−5 in relative
terms. Their temperatures differ by a factor of 3.86. Comparing just
these pressures cannot establish hydrostatic balance.

The [mixing comparison](mixing.csv) holds the state fixed. At the
first face the velocity is 22.41 cm/s, below the smoothing scale
of 79.28 cm/s. Using positive velocity directly in the v2 diffusivity
would multiply the central mixing rate by 3.68. At the outer face
of shell 40 the corresponding diffusivity ratio is only 1.00020.
Over shells 1–99, the mass-weighted sum of absolute changes in
mixing divided by the same norm of the chemical rate is 2.72e−7.
See the [definition and v1 comparison](../../../../../../freefall/heating/mixing/README.md).
This instantaneous sensitivity neither justifies the smoothing scale
nor predicts how the flow would adjust to changing it.

## Refining one physical interval

Each replay starts at checkpoint 309 and ends at 136850777041204.64 s.
One uncapped step reproduced checkpoint 310 exactly, including the
controller. The following changes in x use the [same mass and tracer
accounting](../../transport/refine/README.md) as step 291. No replay
replaced any part of the continuous calculation.

| Steps | Advection | Mixing | Chemistry | Measured Δx | Final x | Final T (K) |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | +0.00023964 | +0.20257328 | −0.20323893 | −0.00042601 | 0.00070673 | 2804.23 |
| 2 | +0.00022522 | +0.20268247 | −0.20334076 | −0.00043307 | 0.00069967 | 2805.89 |
| 4 | +0.00021614 | +0.20273080 | −0.20338435 | −0.00043741 | 0.00069533 | 2806.92 |

The [integrals](transport.csv) use the [two source evaluations](convection.csv)
of every accepted step. Mixing offsets 99.67% of the integrated chemical
loss in the original step. Repeated supply and destruction allow both
integrals to exceed the initial fraction. The absolute closure residual
is below 8e−16 in all three trials. From one step to four, the net loss
grew by 2.68% and the final central x fell by 1.61%. From two to four
the latter still fell by 0.62%. The [largest absolute change](fields.csv)
in x from one to four occurred in shell 2, a drop of 4.34e−5 from
0.02869. The peak change in temperature occurred in shell 1.

The [escaped H₂ line energy](resolution.csv) fell by 0.00121% from
one step to four. The absolute energy imbalance fell from 4.57e39
to 7.66e38 erg. The original imbalance exceeds the change in escaped
energy. This comparison establishes neither percent-level local
abundance accuracy nor a convergence order.

## What the controller measures

For step 310 the [normalized curvature](curvature.csv) was 0.140
for central density, 0.152 for temperature and 0.0382 for H₂.
The saved maximum over the entire grid and all variables was 0.706.
The H₂ term uses log(x + 0.05). The offset affects error control only.
Using log(x) at the same three states gives 0.852, still below the
solver's 1.2 acceptance limit. The central column was 4.14e−6 g cm⁻²,
so dense-core weighting did not enter these three terms. The different
normalization alone would not force a retry in this shell. No tolerance
or model was changed.

All [target intervals](substeps.csv) took one accepted step each,
with no rejections or one-tick splits. The two and four step runs
used [1,524 and 2,497 GMRES iterations](cost.csv), respectively.
The first call includes compilation and short pauses for diagnostic
tests. Allocations are cumulative. Endpoint [digests](bins.sha256)
identify the three diagnostic checkpoints.

## Reproduction

Use the [pilot](../../../README.md) at solver 601792e and analysis
7e78388. Keep Julia and BLAS single-threaded. Use the pilot's exact
Julia runtime for the time refinements and fresh directories for
FACE and OUT. The separate endpoint calculation at -O0 checked the
saved populations and exported fields. It supplies the first-face
reference for the independent integral check.

```sh
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/cloud_convection.jl "$TABLES" "$FACE" "$REFERENCE" 310
cp "$FACE/convection.csv" "$FACE/interior.csv"
awk -F, 'NR==1 || $2==1' "$FACE/interior.csv" > "$FACE/first.csv"
python3 -B scripts/cloud_central_h2.py "$REFERENCE" "$FACE/first.csv" > "$FACE/terms.csv"
cut -d, -f1,2,5,22- "$FACE/interior.csv" | \
  python3 -B docs/verification/continuum/freefall/heating/mixing/summarize.py 310 > "$FACE/mixing.csv"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/refine_cloud_step.jl "$TABLES" "$REFERENCE" "$OUT" 310 1 2 4 --convection
python3 -B test/check_cloud_convection.py "$OUT" "$FACE/first.csv" > "$OUT/transport.csv"
python3 -B scripts/refinement_cost.py "$REFERENCE" "$OUT" > "$OUT/cost.csv"
python3 -B scripts/cloud_curvature.py "$REFERENCE" "$OUT" > "$OUT/curvature.csv"
python3 -B scripts/compare_cloud_states.py "$OUT/bins-1.h5" "$OUT/bins-4.h5" > "$OUT/fields.csv"
(cd "$OUT" && shasum -a 256 bins-*.h5) > "$OUT/bins.sha256"
```
