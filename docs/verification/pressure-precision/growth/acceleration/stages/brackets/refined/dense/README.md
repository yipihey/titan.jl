# A persistent collapse time offset at high density

[Crossing times](phase.csv) · [Profiles and force moments](profiles.csv) · [Checkpoint pairs and binary frames](dense.tar.xz)

These measurements continue the [time refinement comparison](../README.md).
Run 94 is the control with a relative time error target of 0.00125.
Run 95 uses 0.0003125. The runs share the same solver, mesh, boundary
and initial state. The audit checks these inputs and the provenance,
walks each checkpoint sequence from zero, and requires that each
first crossing match its recorded milestone by digest. The table uses
the central hydrogen reference density 0.75 ρ / m_H. Each range uses
the samples immediately before and after the first crossing.

| Hydrogen nuclei cm⁻³ | Run 94 step | Run 95 step | Run 95 delay (yr) |
|---:|---:|---:|---:|
| 10¹⁰ | 158 | 291 | 338.59–445.29 |
| 10¹¹ | 173 | 321 | 371.55–392.69 |
| 10¹² | 194 | 355 | 376.83–382.33 |
| 10¹³ | 213 | 385 | 378.76–380.48 |
| 10¹⁴ | 228 | 413 | 379.30–379.94 |

The intervals are compatible with a nearly constant age offset
across these five decades in density. The offset exceeds the entire
time from 10¹² to 10¹⁴ cm⁻³ in either run, about 45–49 years.
Comparing the gas at a fixed age would therefore mix different phases.
The offset measures a sensitivity to the time integration. Neither
run establishes the true collapse time.

At 10¹⁴ cm⁻³ the central temperatures span 1,751–1,773 and
1,753–1,764 K. The corresponding fractions of hydrogen nuclei in H₂
span 0.9630–0.9664 and 0.9644–0.9661. Inside face 40 at
3.8331 × 10¹³ cm, the mass-weighted temperatures span 1,724–1,742
and 1,726–1,735 K. In each quartet the comparison uses the largest
common sphere interior to the first half-density drop.
The pressure moment supplies 0.835–0.842 and 0.837–0.841 of the inward
gravity moment. The gas is collapsing, so advection also matters.
The gas and halo gravity check finds zero inconsistent faces across
the 20 saved profiles. Overlap of sampled ranges alone cannot
demonstrate convergence in space or time.

## Verification

Run from the verification checkout with Python 3.11+ and HDF5 tools.
Rebuilding requires the original Run 94 and Run 95 directories,
including the milestone files.

```sh
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/pressure-precision/growth/acceleration/stages/brackets/refined/dense
work=$(mktemp -d)
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xJf "$d/dense.tar.xz" -C "$work"
cmp "$work/dense/phase.csv" "$d/phase.csv"
python3 -B test/check_collapse_brackets.py "$work/dense" | cmp - "$d/profiles.csv"
python3 -B test/check_collapse_brackets.py --save "$RUN94" "$RUN95" 14 "$work/rebuilt" 10 | cmp - "$d/profiles.csv"
cmp "$work/rebuilt/phase.csv" "$d/phase.csv"
```
