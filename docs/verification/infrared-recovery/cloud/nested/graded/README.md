# Comparing the early molecular cloud at equal central density

The [collapse times and force checks](dynamics/README.md) extend
the comparison to 10¹⁰ cm⁻³ and measure the response of both grids
to smooth contraction and a static pressure gradient.

The [HD and H₂ power comparison](hd/README.md) evaluates the two
gas losses separately, brackets the change in the dominant coolant
and provides a replay for both runs in the Explorer.

[Startup checks](../inner/collapse/dense/dissociation/formation/accretion/precision/overlap/front/retry/material/origin/restart/README.md) ·
[Brackets and interpolation](brackets.csv) · [Earlier mesh comparison](../inner/collapse/README.md)

Runs 100 and 106 start from the same state at z = 19 on the same
101-shell grid. They use the same static halo, 20,000 M☉ gas cloud,
outer boundary and Julia manifest. The offline comparison verifies
the archived source digests, solver revisions, configuration change,
initial state, controller and checkpoint metadata. The newer solver
uses [graded material transport](../inner/collapse/dense/dissociation/formation/accretion/precision/overlap/front/retry/material/README.md)
and compensated atomic lines. The results concern these two runs.
They cannot isolate the effect of a single change or establish which
solution is more accurate.

## Measurements

Select the first saved crossing of each central density using
n_H = 0.75 ρ₁/m_H. Check both bracketing densities in the full
checkpoints and require the milestone file to hash to the second.
The published scalar logn_c omits the factor 0.75. At each crossing
evaluate the sphere bounded by face 36, radius 1.36367 × 10¹³ cm.
The table gives the linear estimates. T is mass weighted. The
molecular fractions are the shares of hydrogen and deuterium
nuclei bound in H₂ and HD, respectively.

| n_H (cm⁻³) | Run | Step | T (K) | H₂ fraction | HD fraction | H₂ gas loss (erg/s) |
|---:|---:|---:|---:|---:|---:|---:|
| 10⁶ | 100 | 167 | 106.27 | 0.001485 | 0.06481 | 4.61 × 10¹⁷ |
| 10⁶ | 106 | 166 | 110.14 | 0.001488 | 0.05864 | 5.75 × 10¹⁷ |
| 10⁷ | 100 | 187 | 140.65 | 0.001749 | 0.03329 | 2.81 × 10¹⁹ |
| 10⁷ | 106 | 187 | 159.50 | 0.001742 | 0.02079 | 5.44 × 10¹⁹ |
| 10⁸ | 100 | 224 | 395.93 | 0.003876 | 0.004163 | 5.98 × 10²² |
| 10⁸ | 106 | 224 | 440.12 | 0.003355 | 0.003672 | 8.00 × 10²² |

At 10⁷ cm⁻³, the saved temperatures on the two sides are
139.05–142.26 K for Run 100 and 156.90–161.14 K for Run 106. No
linear estimate within either bracket can erase this difference.
The newer run has 37.6% less of its deuterium in HD while the H₂
fraction differs by 0.39%. The net H₂ cooling power is 93.7% higher.
The composition measurements do not give the HD cooling rate or
identify the cause of the temperature difference.

At 10⁸ cm⁻³, Run 106 remains warmer by 11.2% with a 13.4% lower
H₂ fraction. Its H₂ cooling power exceeds the older estimate by
33.7%. This time even the crossing ages separate. Run 100 brackets
the crossing between 4,333,299 and 4,334,432 years from initialization.
Run 106 brackets it between 4,309,479 and 4,310,478 years. The
difference of the linear estimates is 23,762 years. Assuming the
crossings lie between the saved endpoints gives an advance of
22,821–24,953 years before accounting for integration and spatial
errors. The 10⁶ and 10⁷ time brackets overlap, so they do not
establish which run crosses first. The differences matter for later
comparisons at equal age.

## Reading the data

The step identifies the later endpoint. The linear row uses the weight
on that endpoint needed to interpolate the mass of the **central cell**
to its target. Apply that same weight to the extensive quantities
for the whole sphere before taking ratios. The central reference
density counts primordial hydrogen. For molecular counts in each
cell use the same number convention as the chemistry diagnostic,
n = ρ(Y_p + 2Y_D)/m_H and n_D = n Y_D/Y_p. Sum n_D and n_D x_HD
over shell volumes separately. Positive velocity points outwards
at the outer face. H₂ gas loss includes the continuum return. The
line power comes independently from the luminosity divergence.
Both are instantaneous in erg/s. They agree to a fractional difference
below 8.2 × 10⁻¹² for these inner sphere samples. Molecular rates are molecules/s.
The interpolation is a diagnostic. It supplies neither a solution
at an exact common age nor an integration error bound.

## Reproduction

Use the two long 101-shell runs through at least their 10⁸ cm⁻³
milestones. See the [initial comparison](../README.md) for Run 100
and the linked startup checks for Run 106. The new run used 2500
as its step limit, 21600 s of wall time and 3.15576 × 10¹⁴ s of
physical time as the upper limits. Use one thread for Julia and
each numerical library. The compressed manifests identify the
local inputs and checkpoints through each final bracket. The
comparison reads each run into a temporary directory with only
the selected checkpoints and Explorer frames.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
g=docs/verification/infrared-recovery/cloud/nested/graded
(cd "$g" && shasum -a 256 -c SHA256SUMS)
w=$(mktemp -d)
python3 -B -m unittest test_inner_density test_common_time
python3 -B test/check_graded_collapse.py "$RUN100" "$RUN106" "$w/check" --through 8
cmp "$g/brackets.csv" "$w/check/brackets.csv"
```
