# Three unresolved production derivative comparisons

The production suite on `science-ir-increments` passed 396 of 399
tests. The failed checks in `test/test_production_gates.jl` at lines
442, 472 and 532 have the same [numerical diagnostics](../../momentum/d1.txt)
as the control. D1 uses analytic molecular cooling in the ABN02 fixture.
It exercises a different configuration from the Run 56 trials.

The [directional scan](../../../../../../scripts/cloud_gate_differences.jl)
uses the production fixtures and residual. It compares automatic
differentiation along the original unit direction and a second
direction phase shifted by π/2 with three- and five-point symmetric
differences. Both keep the origin velocity fixed in the cloud.
The [summary](summary.csv) identifies the worst node in each equation
by its best error on the original spacings. Pair is the best maximum
of two adjacent errors at that node. Extended columns use the same node
over a wider set of 22 spacings. The [curves](curves.csv) retain the
derivatives and relative errors there. Extending the scan does not
change any pass criterion.

## Cloud after two accepted steps

Use the D1 smooth perturbations at their original relative amplitude
of 0.001. Change only the indicated field of a copy. Evaluate the
residual and its derivative without advancing the perturbed state.
The table gives the maximum over nodes of the best relative error
on the original three-point grid, with the original direction.

| Perturbed field | Energy group 1 | Flux group 2 | Flux group 4 |
|---|---:|---:|---:|
| None | 1.58e−6 | 3.21e−4 | 1.14e−4 |
| Radiation energies | 5.53e−9 | 8.51e−4 | 8.65e−5 |
| Gas temperature | 1.58e−6 | 1.23e−8 | 2.27e−11 |
| Gas density | 1.58e−6 | 2.68e−8 | 1.38e−10 |

At phase π/2 the group 1 worst error also falls from 1.43e−5 to
8.03e−9 under the radiation perturbation. The flux rows respond
strongly to temperature and density, consistent with the source
limiter sensitivity described in D1. Flux group 2 is below its
existing regression bound for the original direction but reaches
0.0129 in the second direction. An apparently favorable single
direction or spacing cannot certify a derivative near a switch.

### Contribution of the face reconstruction

At the worst energy nodes in each direction, calculate the extra
power carried by the limited face value relative to the upwind cell
mean. Include the advective power and thin radiation pressure work
at both faces, retaining the solver's actual donor signs, optical
depth weights and variable Eddington factors. Take the divergence
and compare its AD minus three-point difference with the corresponding
gap in the whole energy equation. The original residual is unchanged.

The [face comparison](faces.csv) records both gaps in the solver's
energy row units and their difference divided by the absolute full
AD derivative. At spacing 0.001, subtracting this contribution
leaves relative errors of 1.33e−9 at node 62 and 1.36e−8 at node 79,
compared with 2.85e−6 and 1.49e−5 for the full rows. This localizes
the discrepancy to the limited reconstruction at these nodes. It
does not establish a unique derivative on a limiter switch. At
smaller spacings subtraction error also affects the comparison.
No reconstruction or FD threshold has been changed.

## Ionization front with convection disabled

The worst thermal row is node 15. The original five-point minimum
is 6.29e−9 at spacing 0.01, with a best adjacent pair of 1.41e−8.
Both exceed the requirements (2e−9 and 1e−8). The extended scan does
not improve the minimum. At phase π/2 the worst minimum is 5.22e−10
at node 3. The source of the discrepancy in the first direction is
unresolved. These comparisons do not justify changing a tolerance.

## Repeat

Use the increment solver checkout as TRIAL with Julia 1.12.6, one
thread and the [parent replay variables](../README.md#repeat).
These diagnostic scripts load the production fixture builders while
skipping execution of the production test sets. Run the suite
separately with `bin/titan test production` in the solver checkout.

```sh
probe() {
  julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$TRIAL" "$@"
}
probe scripts/cloud_gate_differences.jl "$tmp/gates.csv"
probe scripts/cloud_gate_differences.jl "$tmp/perturbed.csv" --isolate
python3 -B test/check_gate_differences.py "$tmp/gates.csv" "$tmp/perturbed.csv" "$tmp/D1"
probe scripts/cloud_gate_faces.jl "$tmp/D1/faces.csv"
for f in curves faces summary
do
  cmp "$tmp/D1/$f.csv" "$i/derivatives/$f.csv"
done
```
