# Two optical maxima around the candidate shock

The [exchange analysis](exchange/README.md) separates atomic and continuum
power at these events and checks the Hα line-centre optical depth.

On the 101-shell Run 104 grid the optical luminosity at the outer face
of shell 46 has two local maxima around each of the transitions at
steps 2016 and 2140. The largest single increase in luminosity across
a shell moves outward by one shell between those maxima. This
pattern is visible in the signed checkpoint fluxes. The radiation
controller often selects a shell much farther out.

| Step | Event | Shock | L at 46 (L☉) | Shell of largest increase | Increase (L☉) | T (K) | Shell optical depth |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1999 | Maximum | 27 | 6.62 | 28 | 4.18 | 4607 | 620 |
| 2016 | Crossing | 28 | 13.56 | 29 | 12.00 | 2464 | 0.68 |
| 2023 | Maximum | 28 | 18.19 | 29 | 16.94 | 2492 | 1.1 |
| 2117 | Maximum | 28 | 13.88 | 29 | 12.73 | 4540 | 296 |
| 2140 | Crossing | 29 | 13.64 | 30 | 10.89 | 2378 | 0.37 |
| 2155 | Maximum | 29 | 30.93 | 30 | 29.94 | 2431 | 1.1 |
| 2257 | Maximum | 29 | 37.75 | 30 | 37.32 | 4513 | 152 |
| 2284 | Crossing | 30 | 16.07 | 31 | 8.62 | 2298 | 0.22 |

The same shell can participate in both regimes. At 2155 shell 30 has
a molecular hydrogen fraction of 0.822. By 2257 it has fallen to
0.00207. The latter maximum precedes the next detected shock crossing
by 14.92 days. At 2280 the outgoing luminosity at face 46 reached a
local minimum of 15.40 L☉ while 26.74 L☉ still passed face 65.
This window ends at the next crossing. It cannot establish a later peak.

The [accepted step counts](periods.csv) show the optical energy
estimate led on 17 of 105, 43 of 124 and 63 of 144 steps with the
diagnosed shock at faces 27, 28 and 29 respectively. Across the whole
window it led on 132 of 422 steps in shells 57–64. Its importance
persists across crossings. The [transport tests](../README.md)
also show a spatial error in the thin region. Before changing
tolerances, compare the two maxima under radial refinement at the
shock and check storage and material exchange with both implicit
stages. An outward flux increase can include radiation released
from storage. These measurements alone cannot distinguish a physical
burst from a feature of the grid.

## Definitions and checks

The [event table](events.csv) includes every strict interior local
extremum of the sampled face 46 luminosity and every change in
diagnosed shock face. The time origin is step 1863. Face indices count
enclosed shells, using the checkpoint radius matching
`R_accretion_shock`. A crossing is the first saved selection of the
next face. These are sampled times with no substep interpolation.

For group 2 use 4πr²F at each face in solar luminosities. Take the
largest signed outer minus inner difference over shells 1–46.
The adjacent differences are `previous` and `following`. Temperature
and the density in Δτ = χρΔr come from that checkpoint. Extinction
χ and the fraction of H nuclei in H₂ use the Float32 explorer frame.
All 19,412 inner shell means round to the corresponding explorer
`L_2` values. The checker matches both words of the saved time and
requires the same grid and configuration throughout.

Run from the verification checkout with Python 3.12, h5dump and a
fresh output directory. Set RUN104 to the original managed run.

```sh
export PYTHONPATH=test:scripts
python3 -B -m unittest test_optical_phase
python3 -B test/check_optical_phase.py "$RUN104" 2284 phase-output
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/optical/phase
(cd phase-output && shasum -a 256 -c "../$d/checksums.sha256")
```
