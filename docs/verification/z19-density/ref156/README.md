# Time resolution of rapid H₂ formation

At the end of Run 57 step 156, [shell 55](zone55.csv) has the
largest ratio of timestep to local net molecular production time
over [steps 145–160](../thermo/integrated.csv), 0.22948. The actual
H₂ fraction in that shell rises from 0.09951 to 0.11526. The rate
ratio uses endpoint chemistry alone and does not predict transport
or the change of rates within the step.

## One interval at three resolutions

Take the same checkpoint at 155 and integrate the same 2.96075326e9
seconds. The single-step result agrees with every stored dataset
and attribute at 156. Require the same two-part endpoint clock in
all three calculations. No replay state enters Run 57.

| Requested bins | Accepted steps | Central T (K) | Central H₂ fraction | Escaped H₂ energy (erg) | Energy imbalance (erg) |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 785.4471 | 0.210492 | 5.33681e44 | 1.26810e41 |
| 2 | 3 | 785.4377 | 0.210005 | 5.33062e44 | 1.82516e40 |
| 4 | 4 | 785.4544 | 0.209958 | 5.32998e44 | 7.53127e39 |

The [two-bin proposal](substeps.csv) needed one Newton retry in
the second bin, giving a half step followed by two quarter steps.
The [four-bin run](cost.csv) took fewer GMRES iterations than the
two-bin run. Neither the nonuniform sequence nor the nonmonotone
central temperature supports a fitted convergence order.

Comparing [one step with four](diff14.csv), escaped energy decreases
by 0.128%. The largest absolute temperature change is 0.06461 K
in shell 56. The maximum density change relative to the original
shell value is 0.116%. The largest absolute change of molecular
fraction is 0.0005331. The [last refinement](diff24.csv) changes
the central fraction by 0.0000461. See the [first refinement](diff12.csv)
and [full endpoint comparison](resolution.csv) for the other fields.

## Force and transport budgets

At the outer face of shell 55, [integrated pressure](momentum-audit.csv)
opposes about 90% of gravity in the finest replay. The accelerations
in units of the final dual mass are +1.20742e−5 and −1.34041e−5 cm/s².
Advection contributes −4.04512e−6 cm/s². The sum with radiation
and viscosity is −5.37506e−6 cm/s². Accounting for the changing
mass gives a velocity change per unit time of −2.79670e−6 cm/s².

For the central cell the [tracer budget](transport.csv) attributes
+0.033245 of the fraction change to chemistry and +0.003892 to
advection including dilution. Mixing is zero. In fact all [shell
heat flux integrals](heat.csv) have zero gross convective heat at
all three resolutions. Convection was enabled. This interval
cannot validate its active response. The [central audit](centre.csv)
finds no connected outward flow at the endpoint. The very small
origin velocity inherited from Run 57 is preserved.

## Reproduce

Use Run 57 at 900a318f with the same tables, dependency manifest,
Julia 1.12.6 and one-thread environment as the [line audit](../molecular/README.md).
Choose a new destination for REPLAY. Execute in science-red-verification.

```bash
set -eo pipefail
d=docs/verification/z19-density
r="$REPLAY"
python3 -B scripts/cloud_chemistry.py "$RUN" 155 156 --zone 55 | cmp - "$d/ref156/zone55.csv"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER" \
  scripts/refine_cloud_step.jl "$TABLES" "$RUN" "$r" 156 1 2 4 --shells --momentum-face=55
h5diff -q "$RUN/ck/ck_000000156.h5" "$r/bins-1.h5"
python3 -B scripts/refinement_cost.py "$RUN" "$r" > "$r/cost.csv"
python3 -B scripts/refinement_mass.py --centre "$RUN" "$r" > "$r/centre.csv"
python3 -B scripts/refinement_heat.py "$RUN" "$r" > "$r/heat.csv"
python3 -B test/check_cloud_convection.py "$r" --run "$RUN" > "$r/transport.csv"
python3 -B test/check_cloud_momentum.py --intervals "$RUN" "$r" > "$r/momentum-audit.csv"
for pair in 12 24 14
do
  python3 -B scripts/compare_cloud_states.py "$r/bins-${pair:0:1}.h5" "$r/bins-${pair:1:1}.h5" > "$r/diff$pair.csv"
done
for k in resolution centre heat transport momentum-audit diff12 diff24 diff14
do
  cmp "$r/$k.csv" "$d/ref156/$k.csv"
done
python3 -B test/test_cloud_prefix.py
```

Cost and substep timing columns include compilation and can vary.
The transport check reads both parts of the clock in substeps.csv.
Independent tests also cover a step shorter than the spacing of the
high component and reject missing or corrupt low components.
