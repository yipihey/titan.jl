# Heat exchange across 0.03739 pc in Run 58

At step 69 (489,936.19 yr) the gas immediately inside face 139
is 87.87 K and the gas immediately outside is 224.84 K. The model
transports heat **outward**. Inspect the saved solution with
`?run=run58&view=convection&step=69&zone=139` in the original
explorer catalog. Face numbers name the shell on the inside.

The [cold shell at step 93](cold/README.md) subsequently reaches
5.14 K one zone inward while H₂ heats the gas.
The [coupled perturbation test](response/README.md) measures whether
a small heat exchange between shells grows over steps 64 and 69.

## What is measured

The [endpoint table](response.csv) covers steps 50 through 83.
Positive flux is outward. The inner and outer convective contributions
are heating rates per unit mass. Positive H₂ line loss cools the gas.
Both rates are in erg g⁻¹ s⁻¹. At step 69 shell 139 has −0.26282 from
convection and a line loss of 3.0784e−6. The ratio of magnitudes is
85,376. This compares two terms in the gas equation. Other faces,
mechanical work, advection, radiation and chemistry can affect the net
temperature change.

Obtain the shared face power independently from each adjacent shell's
mean luminosity and net convective heat. Require consistency within
the rounding errors of the Float32 profiles. Check the replay against
that interval and the native rounded flux and speed. At step 69 the
speed is 6.025 cm s⁻¹ and the flux is 1.3653e−5 erg cm⁻² s⁻¹. The
implied enthalpy contrast F/w is 2.266e−6 erg cm⁻³, or 49,289 times
the mean of ρ k_B T / m_H across both shells. This normalization is a
gas energy scale. It imposes no bound on transport. The explorer
uses the stored flux and speed directly, shows the signed temperature
jump and omits the unpaired surface. The ratio has no value at rest.

The temperature ordering reverses between steps 63 and 64. The flux
reverses only between 71 and 72. A temperature difference alone
cannot determine the direction of buoyancy transport.

## Testing time resolution

Restore checkpoint 68 separately for each [resolution](step69/resolution.csv).
The one-step control reproduces checkpoint 69 including the controller
and angular history. The physical interval is 6.558347321337249e9 s.
All [substeps](step69/substeps.csv) use TR-BDF2 without retries.

| Steps | Inner T (K) | Outer T (K) | Outward energy (erg) | Max relative T change from previous row |
|---:|---:|---:|---:|---:|
| 1 | 87.8670 | 224.8387 | 1.53893e40 | — |
| 2 | 87.7023 | 224.9418 | 1.55018e40 | 0.1874% |
| 4 | 87.6617 | 224.9672 | 1.55296e40 | 0.0463% |

At all 14 [quadrature points](stages.csv) the cooler shell supplies
heat to the hotter one. Use the mean of the start and TR stage for
the first evaluation, then the accepted endpoint. Multiply the powers
by the step duration and weights 1/√2 and 1−1/√2, respectively.
The two finest integrals differ by 0.179%. This tests a single step
from an existing disturbance. The earlier history and spatial error
remain separate questions. The [costs](cost.csv) include compilation
in the first timing. Allocated bytes count cumulative allocation.

The [two-shell budget](exchange.csv) distinguishes energy crossing
the shared face from net convective heat entering each cell. The
shared amount appears on both rows. Count it once. Subtracting a
fresh gas residual without lines from each actual thermal row
recovers the held H₂ loss after separating any combined continuum
equations. Each stage sum over 199 shells agrees with the independently
recorded [held loss](terms.csv) to summation precision. With four steps
the inner shell loses 1.284e40 erg by convection and 2.326e35 erg by
H₂ lines, a ratio of 55,195. The endpoint estimate of 85,376 exceeds
the integrated ratio. Agreement of these ledgers does not test whether
the broadband opacity and explicit lines overlap spectrally.

## Which parts of the response matter?

Keep the state and speed fixed. The [transfer table](drivers/transfer.csv)
separates the thermodynamic response of a displaced parcel from the
ambient pressure difference used to compute its buoyancy. The evolved
background uses material pressure plus the radial radiation stress
Σ f_g E_g. The material comparison uses gas pressure alone, including
in the pressure scale height. All entries below are offline evaluations
of the same step 69, with flux in erg cm⁻² s⁻¹.

| Parcel | Background | Δlnρ − ΔlnP / Γ₁ | Flux |
|---|---|---:|---:|
| Production | Evolved | +0.02334 | +1.3653e−5 |
| Frozen composition with equilibrium radiation | Evolved | +0.02334 | +1.3638e−5 |
| Production | Material | −0.69853 | −4.0200e−4 |
| Frozen composition without equilibrium radiation | Evolved | +0.02356 | −1.3784e−10 |

The ambient pressure choice changes the sign of the drive. Equilibrium
radiation in the parcel strongly amplifies the carried enthalpy.
The mean of aT⁴ at the gas temperatures is 148 times the mean evolved
radiation energy density. The estimated optical depth over the mixing
length is 1.41e−9. The production face averages are c_p = 7.80e18
erg g⁻¹ K⁻¹ and δ = 2.58e5. With chemistry frozen and no equilibrium
radiation these become 1.68e8 and 1.00. The same radiative loss
prescription remains active in the flux comparisons.

Simply dropping the explicit equilibrium radiation terms while retaining
the saved chemical response gives a **negative** outer c_p of −3.88e8
erg g⁻¹ K⁻¹. The [independent isobaric solve](drivers/chemistry.csv)
attributes −5.54e8 to H₂. The response depends strongly on the
frequency. Neither a gas switch nor an arbitrary lower bound follows
from this comparison.

In the production evaluation both Γ₁ values exceed 1.333 at this face.
The smooth Γ₁ adjustment from `54c5d2d` changes its drive by 1.70e−10
in relative terms. Across [all 198 faces and 34 snapshots](limits.csv)
it changes zero drive signs for the production thermodynamics. This
tests the buoyancy term only. It does not assess Newton's active set.

The [local perturbation](drivers/feedback.csv) changes the donor and
receiver thermal energies separately while holding density, composition,
radiation and speed fixed. For the production flux the derivative of
outward power with respect to receiver energy exceeds that for donor
energy by 2.922e−11 s⁻¹ at step 69. Halving the fractional temperature
perturbation from 2⁻¹² to 2⁻¹³ changes this difference by less than
4e−8 fractionally. The positive sign indicates amplification of an
exchange perturbation at fixed background. The reciprocal (1,085 yr)
is not a growth time for the full coupled system.

No production physics was changed. Treat this calculation as a test
of the convection closure in dilute gas.

## Reproduction

Use the [Run 58 inputs](../../README.md) and the unmodified solver at
`900a318f`. Set SOLVER to that project, FINE to the original Run 58,
TABLES to its registered v1 tables and OUT to a fresh directory.
Run these from the verification checkout. The saved TR stages are
intermediate arrays that cannot be used for restart.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER")
e=docs/verification/z19-density/nested199/pulse/enthalpy
pin="$e/pin/prefix.sha256"
python3 -B scripts/cloud_prefix.py "$FINE" 83 "$e/pin"
"${j[@]}" -e 'include("scripts/cloud_drivers.jl");include("scripts/replay_tables.jl")
  lit,root,pin,out=ARGS
  replay_tables(lit,root)
  drivers(root,pin,out,83,139;first=50)' "$TABLES" "$FINE" "$pin" "$OUT/drivers"
"${j[@]}" scripts/cloud_parcel_limits.jl "$TABLES" "$FINE" "$pin" "$OUT/limits" 50 83 --evolved
python3 -B test/check_cloud_face_response.py "$FINE" "$pin" "$OUT/drivers" "$OUT/limits" 139 "$OUT/response.csv"
cmp "$OUT/response.csv" "$e/response.csv"
cmp "$OUT/limits/summary.csv" "$e/limits.csv"
for name in chemistry feedback transfer
do
  cmp "$OUT/drivers/$name.csv" "$e/drivers/$name.csv"
done

"${j[@]}" -e 'include("scripts/refine_cloud_step.jl");include("scripts/verified_cloud.jl")
  lit,root,pin,out=ARGS
  verify_cloud_inputs(root,pin,68,69)
  refine_cloud_step(replay_tables(lit,root),root,out,69,[1,2,4];
                    shells=true,momentum_face=139,save_substeps=true,radiation=true)
  verify_cloud_inputs(root,pin,68,69)' "$TABLES" "$FINE" "$pin" "$OUT/69"
h5diff -q "$FINE/ck/ck_000000069.h5" "$OUT/69/bins-1.h5"
python3 -B scripts/refinement_face.py "$FINE" "$OUT/69" 139 | cmp - "$e/stages.csv"
python3 -B scripts/refinement_cost.py "$FINE" "$OUT/69" > "$OUT/cost.csv"
"${j[@]}" -e 'include("scripts/cloud_refined_balance.jl")
  refined_balance(ARGS...,[69];levels=(1,2,4))' "$TABLES" "$FINE" "$pin" - "$OUT" "$OUT/balance"
python3 -B test/check_refined_face.py "$FINE" "$OUT/69" "$OUT/balance" 139 "$OUT/exchange.csv"
cmp "$OUT/exchange.csv" "$e/exchange.csv"
cmp "$OUT/balance/terms.csv" "$e/terms.csv"
```

Timings and allocation counts can vary. With the local explorer
serving Run 58, set URL to its address including `?run=run58`.
Run `node test/explorer_enthalpy.cjs "$URL" "$e/response.csv"`
and `node test/explorer_hover.cjs "$URL"`. The touch test checks the
displayed radius, the profile export and all 34 independent power
estimates. The hover test measured zero vertical shift across 77
plots at widths of 375, 760, 1064 and 1300 pixels on all three axes.
