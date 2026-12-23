# The six-face search at the central H₂ transition

The [dense core comparison](dense/README.md) follows the sonic
crossing and momentum balance after the density flag has turned on.

[Events](events.csv) bracket the changes of the central or full criterion
within steps 560–775 of Run 106, 560–630 of Run 107 and 560–578 of Run 108.
Compare each grid at its own first central threshold crossing. The
central density is at least 10⁻⁴ g/cm³ and less than 25% of hydrogen
nuclei remain in H₂ at these three events. The alternative density
threshold of 10⁻³ g/cm³ has yet to be reached.

| Run | Step | Slow edge (R☉) | Search limit (R☉) | First inward sonic face (R☉) | Faces beyond slow edge | Full flag |
|---|---:|---:|---:|---:|---:|---|
| 106 | 574 | 0.666 | 3.140 | 3.140 | 6 | Met |
| 107 | 576 | 0.666 | 1.446 | 2.759 | 11 | Unmet |
| 108 | 578 | 0.625 | 0.920 | 2.425 | 21 | Unmet |

The logarithmic search width halves on each refinement. The wider
offline scan finds the first inward sonic face beyond the slow region.
Its velocity change over one face interval at the crossing decreases
from 0.178 to 0.087 to 0.044 local sound speeds. These measurements
are consistent with a smooth infall ramp. They do not identify a shock.
An unresolved candidate remains absent from the production shock radius.

Run 107 first met the full criterion at step 611. From step 620 to 621
the slow edge moved in by one face and the sonic face stayed at 33.
The gap grew from six to seven and the flag cleared. At 622 the sonic
face moved in and the flag returned. The event timing depends on mesh
spacing, so a flag transition alone cannot establish formation or loss
of a physical protostar. No solver criterion or archived value changed.

## Reading the records

The two status chips show the central density and H₂ test separately
from the full protostar criterion. Missing or threshold-ambiguous Float32
samples give a dash for the central test. The replay test checks both
chips, the derived and stored scalar values, central density growth per
free-fall time and the candidate radius or gap at all 11 events.

The CSV uses cgs except radii in solar units. Face indices include the
origin as face 1. Logarithms are natural log radius ratios to the slow
edge. Mach, span and local use the smaller adjacent sound speed at the
sonic face. Span starts at the slow edge and local at the preceding
face. Density jump is inner over outer and density rate is the step
change of log central density divided by dt in endpoint free-fall units.

## Reproduction

Use the respective pinned Julia projects 471c4992, c345dfc6 and 682e39d6,
the original tables and new output folders. The last command uses
Playwright and Chrome against a served explorer with these run names.

```sh
julia --project="$srcF" -t1 --startup-file=no scripts/graded_surface.jl "$LIT" "$F" "$f" 560 775
julia --project="$srcJ" -t1 --startup-file=no scripts/graded_surface.jl "$LIT" "$J" "$j" 560 630
julia --project="$srcQ" -t1 --startup-file=no scripts/graded_surface.jl "$LIT" "$Q" "$q" 560 578
python3 -B scripts/graded_surface_events.py "$F" "$f" "$J" "$j" "$Q" "$q" > "$events"
node test/explorer_surface_events.cjs "$url" "$events"
```
