# Which cells matter before the protostar forms?

Keep the outer grid of Run 108. Dropping the extra 105 central cells
reproduces the cold phase closely. The 100-zone and 60-zone logarithmic
grids in the [original comparison](../README.md) also changed the outer
faces. Their differences appeared much earlier.

## Fixed-grid control

Both nested runs use revision 682e39d6, the same solver configuration,
line iteration, outer boundary and four equal-width shells at the origin.
The 104-zone grid has 100 logarithmic shells. Run 108 splits the first
35 logarithmic shells into quarters. Their outer limit is about 196 solar
radii. Each 104-zone face is exactly present on the 209-zone grid.
The initial cell averages are separately initialized on each mesh.

[First rising crossings](times.csv) use the reference initial gas
free-fall time of 1.14025 Myr. At log₁₀(ρ_c/m_H) = 22, the 104-zone
calculation reaches the same density 1.11e-8 reference units later.
Physical differences during the final local collapse remain important
despite the small shift on the initial clock.

| log₁₀(ρ_c/m_H) | Half-density radius / 196 R☉ on 209 | Central T shift on 104 | Wall hours 209 / 104 |
| ---: | ---: | ---: | ---: |
| 12 | 32.9 | −0.00093% | 6.15 / 1.23 |
| 15 | 1.36 | −0.0037% | 9.77 / 2.08 |
| 22 | 0.00211 | −1.19% | 15.31 / 3.14 |

[Quarter-decade samples](nested.csv) use linear interpolation in log
density. The radius uses the first outward crossing of half the central
density, interpolated in log radius and log density. Contrast is the
density in the last shell inside the refinement region divided by
central density. Temperature differences stay below 0.005% through
15.25 and reach 2.39% at 21. The largest absolute H₂ fraction gap is
0.0114. Wall times sum solver.csv through the upper step of each
bracket, including retries and startup. Runs occurred at different
times with varying system load. The measured factor of 4.88 through
22 is specific to these histories.

The radius comparison motivates testing refinement before the central
plateau contracts into that region. It does not establish a switching
threshold. This is a comparison of two independently evolved fixed
grids. The close central match cannot certify remapping of energy,
momentum, species, gravity or angular radiation history.

## Molecular energy exchange

At log₁₀(ρ_c/m_H) = 8, the [central source terms](comparison.csv) give

| Zones | T (K) | HD per D nucleus | HD loss / compression heating | H₂ loss / compression heating |
| ---: | ---: | ---: | ---: | ---: |
| 209 | 401 | 0.00325 | 0.042 | 0.501 |
| 104 | 401 | 0.00325 | 0.042 | 0.501 |
| 100 | 345 | 0.00377 | 0.046 | 0.455 |
| 60 | 146 | 0.144 | 1.546 | 0.206 |

Compression is −3u₂/r₂ in s⁻¹ in the central sphere. Multiplying by
EOS gas pressure gives pdv in erg cm⁻³ s⁻¹. The HD loss includes IR
absorption, while emission is its gross source. H₂ uses the saved net
line loss including continuum return. Convective heating multiplies
the saved specific rate by density. These are interpolated endpoint
terms, not the full discrete thermal equation. Chemical, advective
and other terms also contribute. The 60-zone solution retains efficient
HD cooling longer and compresses more slowly. This association does
not identify the original cause of the thermal divergence.

The half-density radius is in solar radii. Width fraction uses the
width of the first shell below half density divided by that radius.
Pressure support and net force use the existing dual-mass weighted
moments inside that contour normalized to inward gravity. The source
audit checks saved composition against the original checkpoints.
The two smaller runs use the later solver revision as described in
the parent study. H₂ and HD are separate channels in this configuration.

## Reproduction

Use the one-thread environment in the parent study, absolute paths,
the verified table directory and fresh output paths. Set old to solver
682e39d6 and new to f441d875. Set run209 to Run 108, run104 to a new
directory and runs to the original 60/100 benchmark directory.

```sh
d=docs/verification/graded-transfer/options/cloud209/branch/front/mesh60/thermal
"$old/bin/titan" run z19 --cloud-msun 20000 --nz 104 --core-cells 4 \
  --inner-rsun 0.02316917068133499 --rtol 0.0003125 --compatible-gravity-work \
  --cia --matched-ir --support-msun 72.48364088190752 --h2-iteration secant \
  --precond-lw --correct-thermal-groups --h2-tables "$tables" --out "$run104" \
  --every 1 --snap 1 --steps 270 --wall 14400 --until 3.15576e14 \
  --h2-spectrum racppk --reconstruct-ir --compensated-density \
  --compensated-exchange --compensated-atomic-lines
"$old/bin/titan" resume "$run104" --existing-cache --h2-tables "$tables" \
  --every 1 --snap 1 --steps 450 --wall 14400 --until 143424197350350
mkdir "$out"
for n in 209 104 100 60
do
    case "$n" in
        209) root="$run209"; project="$old" ;;
        104) root="$run104"; project="$old" ;;
        *) root="$runs/cloud$n"; project="$new" ;;
    esac
    julia --startup-file=no --project="$project" --compiled-modules=existing \
      "$d/sources.jl" "$tables" "$root" "$out/rates$n.csv" 105 260
done
export PYTHONPATH=scripts
python3 -B "$d/compare_sources.py" "$out" "$run209" "$run104" "$runs/cloud100" "$runs/cloud60"
python3 -B "$d/nested.py" "$run209" "$run104" 717 "$out/nested.csv"
python3 -B "$d/../collapse.py" "$out/times.csv" "$run209" "$run104"
```
