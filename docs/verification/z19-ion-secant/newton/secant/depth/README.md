# H₂ trapping and iteration work in Run 63

The [verified history](history.csv) covers 216 snapshots and 231
transitions per snapshot. Positive optical depth is measured along
the full central diameter at systemic line centre, including Doppler
shifts on both legs. The first sampled crossing is at 194. At 193,
the maximum is still 0.981 but the all-ray upper bound has already
reached 1.012. A bound above unity does not establish a thick ray.

| Managed step | Largest diameter depth | Lines ≥ 1 | Largest radial cell depth in that line | Gas solves in two stages |
|---:|---:|---:|---:|---:|
| 190 | 0.799 | 0 | 0.044 | 2 + 4 |
| 194 | 1.117 | 1 | 0.062 | 4 + 4 |
| 198 | 2.565 | 5 | 0.144 | 5 + 5 |
| 202 | 7.597 | 14 | 0.428 | 7 + 7 |
| 214 | 65.817 | 37 | 3.473 | 10 + 10 |
| 215 | 75.669 | 38 | 4.021 | 10 + 12 |

Through 214 the listed maxima are for the 9.665 μm (0,5) → (0,3)
line. At 215 the maximum moves to 6.910 μm (0,7) → (0,5).
The [radial decomposition](shells.csv) keeps each cell once, with
the exterior column starting at its outer face. At 215, 13 cells in
the latter transition have depth above unity. Shell 47 alone gives
4.021, while shell 2 has depth 5.98 × 10⁻⁵ with an exterior depth
of 37.83. The distinction matters for transport across the core.

The line audit compares two calculations from the same archived
populations, one using Titan's opacity routines and the other using
the original Einstein A coefficients. The maximum discrepancy per
spectrum divided by its largest magnitude is below 1.55 × 10⁻¹⁵
for the reported depth and spontaneous power checks. This verifies
the reconstruction. The accuracy of the underlying populations,
wavelength integration and radial mesh still requires refinement.
The [growth in work](../forecast/README.md) coincides with stronger
trapping. The timestep and material response also change. A
[fixed-state refinement](refinement/README.md) separates angular,
frequency and radial effects through step 220.

## Explorer check

On a 375 × 812 touch viewport the public Run 63 viewer reproduced
3,024 depth values in the history export, including the transition
identities. It showed gaps for steps 216–220. The test checks that
the first sampled crossing, touch selection and hover labels agree
with the independent record. The 22 H₂ solver histories passed on
all 221 available frames. Before activation, the same optical depth
test passed for the existing Run 60 attachment (3,626 values).

## Reproduction

Use the [parent environment](../README.md), with Run 63 solver
`7dafa1ed`, and a fresh OUT. The mobile check expects an explorer
serving this attachment and at least one subsequent unverified frame.

```bash
p=docs/verification/z19-ion-secant/newton/secant/depth
d="$OUT/through215"
q="$OUT/lines215"
python3 -B scripts/cloud_prefix.py "$Y" 215 "$d" --extend
cmp "$d/prefix.sha256" "$p/../forecast/through215.sha256"
"${j[@]}" scripts/line_depths.jl "$TABLES" "$q" "$Y" 0 215
python3 -B scripts/check_line_depths.py "$TABLES" "$Y" "$d" "$q" --explorer > "$q/history.csv"
cmp "$q/history.csv" "$p/history.csv"
python3 -B scripts/line_shells.py "$TABLES" "$Y" "$d/prefix.sha256" "$q/history.csv" \
  190 194 198 202 214 215 | cmp - "$p/shells.csv"
node test/explorer_depth.cjs "$URL" run63 "$q/history.csv"
```
