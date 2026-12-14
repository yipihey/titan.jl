# The first H₂ lines with optical depth above one on the central ray

In [Run 56](../../README.md), two lines cross one between steps 143
and 144, on the diameter at the rest frequency of each transition.
The strongest is the 9.665 μm line from (v,J) = (0,5) to (0,3).
The 2.122 μm line from (1,3) to (0,1) also crosses one in that
interval. [Four transitions](transitions.csv) reach one by step 146.
The observed quantity is a signed, two-sided optical depth. The path
from the centre to the surface at line centre has half this depth.
Other directions and frequencies can differ. Continuum opacity is
excluded from these line depths.

| Step | Central T (K) | Largest diameter depth | Lines with τ ≥ 1 | Spontaneous power (erg/s) | Escaping power (erg/s) |
|---:|---:|---:|---:|---:|---:|
| 143 | 744.91 | 0.939 | 0 | 1.5143e35 | 1.4721e35 |
| 144 | 762.54 | 1.259 | 2 | 1.7304e35 | 1.6628e35 |
| 145 | 783.84 | 1.748 | 3 | 2.0376e35 | 1.9224e35 |
| 146 | 803.11 | 2.299 | 4 | 2.3652e35 | 2.1850e35 |

Spontaneous power sums nᵤ Aᵤₗ hν over volumes and lines at the
saved populations. The final column gives the solver's instantaneous
outward luminosity. Their ratio also depends on stimulated emission,
incident radiation and continuum exchange. It cannot measure a
trapping probability for a given transition.

## Independent reconstruction

The [Python check](../../../../../scripts/check_line_depths.py) reads
the ExoMol files directly and uses the same 63 levels as Titan.
For each shell let n be the number density of molecules, p a level
fraction, b the thermal speed √(kT/m_H), u the mean face velocity,
g the level degeneracy and Δr the radial width. Sum over both legs
of the diameter at systemic velocity,

    τ = Σ 2 Δr n Aᵤₗ λ³ [(gᵤ/gₗ) pₗ − pᵤ] exp[−(u/b)²] / (8 π √π b).

The regular centre has zero face velocity. The rate uses the saved
populations including stimulated emission in the opacity. Compare
with the [Julia reconstruction](../../../../../scripts/line_depths.jl)
using the solver's Einstein B coefficients. For each checkpoint take
the maximum absolute difference across all 231 lines divided by the
largest absolute reference value for that quantity. Across the
[147 checkpoints](check.csv) the worst difference is 1.16e−15
for depth and 8.78e−16 for spontaneous luminosity. Both methods
share the populations, input data and Gaussian profile assumption.
This checks the normalization and mapping of levels to lines.
The step number and both clock components identify each sample.

## Does the line quadrature resolve this transition?

At steps 143 and 146 freeze the gas, retain the spectral continuum
and solve for the line populations again. At the production settings,
one equal-area annulus per shell and at least two frequency samples
per narrowest Doppler width, both saved population arrays reproduced
exactly with Julia 1.12.6 at -O2. The first attempt at -O0 failed
this check at 143, so the comparison uses only the original settings.
Each [transfer solution](refinement.csv) took three iterations at
the original population tolerance of 1e−12.

| Change from production to 4 annuli and 8 samples per width | Step 143 | Step 146 |
|---|---:|---:|
| Escaping power | −0.01472% | −0.04145% |
| Sum of absolute changes in shell losses / sum of absolute production losses | 0.01472% | 0.04146% |
| Largest fractional change in a shell loss | 0.06338% | 0.14044% |
| Escaping power change from the intermediate 2 annuli and 4 samples | −0.00342% | −0.00973% |

The [largest fractional changes](profile.csv) occur in shell 55 in
both comparisons. Every shell has positive net loss here. Doubling
only frequency sampling changes total escaping power by less than
5e−15 relative. Angular sampling accounts for most of the difference.
The largest normalized sum of absolute discrepancies between loss
and luminosity differences is 3.88e−13 across all ten solves. This
tests transport conservation separately from quadrature accuracy.
The comparison covers only these frozen states. Repeat as optical
depths rise before considering a change to the production grid.

## Gas and energy

The [step 145 refinement](../../ref145/README.md) follows the first
interval with two lines already above one at its start. Four substeps
reduce the central H₂ fraction by 0.0495 percentage points compared
with the recorded step.

At step 146, [24.36% of the central hydrogen nuclei](central.csv)
are in H₂. The [binding power comparison](binding.csv) reaches
91.14% of positive line loss at the centre and 40.70% for the
whole cloud, using the [same conventions](../release/README.md)
as the previous interval. Steps 136–146 took [982 s](solver.csv)
including one Newton retry, 22,719 GMRES iterations and 89 line
transfers. The [stage ledger](lines.csv) gives +4.45e41 erg
imbalance across these steps, 0.0136% of 3.26e45 erg escaped in
H₂ lines. These diagnostics alone cannot establish convergence.

## Reproduce

Use the [previous prefix](../release/README.md), Julia 1.12.6,
the original solver and single-thread environment. Run from the
analysis checkout with fresh output directories.

```sh
b=docs/verification/z19-wide/three-body/opacity
d="$check/through-146"
s="$check/depth146"
python3 -B scripts/cloud_prefix.py "$RUN" 146 "$d" --extend
cat "$check/through-135/prefix.sha256" "$b/prefix.sha256" | cmp - "$d/prefix.sha256"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$SOLVER" \
  scripts/line_depths.jl "$TABLES" "$s" "$RUN" 0 146
python3 -B test/test_check_line_depths.py
q="$check/quadrature146"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/line_refinement.jl "$TABLES" "$RUN" "$d/prefix.sha256" "$q" 143 146
cmp "$q/refinement.csv" "$b/refinement.csv"
cmp "$q/profile.csv" "$b/profile.csv"
python3 -B scripts/check_line_depths.py "$TABLES" "$RUN" "$d" "$s" | cmp - "$b/check.csv"
awk -F, 'NR==1||($1>=143&&($2==23||$2==146||$2==139||$2==34))' "$s/lines.csv" | cmp - "$b/transitions.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 136 146 --zone binding | cmp - "$b/binding.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 136 146 | cmp - "$b/central.csv"
python3 -B scripts/cloud_line_budget.py "$d" > "$d/lines.csv"
for file in solver lines
do
  awk -F, 'NR==1||$1>=136' "$d/$file.csv" | cmp - "$b/$file.csv"
done
```
