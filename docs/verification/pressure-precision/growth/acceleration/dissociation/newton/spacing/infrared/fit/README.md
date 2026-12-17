# Does fitting two neighboring means resolve the remaining drift?

[Archived states](fit.tar.xz) · [Solver work](refined.csv) · [Field changes](fields.csv) · [Observed orders](order.csv) · [Face 33](angles.csv) · [Peak face](peak.csv)

Use the [same coupled experiment](../coupled/README.md) and infer the
spatial profile of the previous intensity from two neighboring mean
intensities on each ray. The fit assumes a common time derivative
in the two segments. The bath, opacity, gas and transfer equations,
moment matching and acceptance checks are unchanged. The fit and
one-segment reconstruction both passed the [stationary test](../README.md).

| Maximum absolute IR flux change, erg cm⁻² s⁻¹ | Constant | One segment | Two segments |
| --- | ---: | ---: | ---: |
| 2 to 4 steps | 169998 | 29231 | 29722 |
| 4 to 8 steps | 351679 | 50137 | 51221 |

The two-segment result has nearly the same drift as the one-segment
result. The peak is at face 32 in both reconstructions. At face 33
the inward contribution in shell 33 falls by 1.18 × 10⁻⁶ and then
1.59 × 10⁻⁶ erg cm⁻³. The outgoing contribution falls by 2.04 × 10⁻⁶
and 2.53 × 10⁻⁶ erg cm⁻³. The change on refinement therefore survives
in both directions. The fixed-source check cannot resolve which part
of the time-dependent solution or moment matching is responsible.

All steps used TR-BDF2 with no retries. GMRES work is 118, 194 and
348 iterations. The sum of absolute energy imbalances divided by the
absolute boundary work reaches 9.92 × 10⁻⁶ with eight steps. The
integrated absolute radiation residual reaches 4.86 × 10³⁶ erg.
These results offer no reason to adopt the more complex fit. Neither
reconstruction is installed in the simulation.

## Reproduction

Follow the [one-segment instructions](../coupled/README.md) with
`d` ending in `infrared/fit` and replace `shape` with `fit` in the
archive name, Julia method argument and paths. Keep the same solver
checkout, matched time grids, face selection and verification checks.
The two leading controls in each angle table are unchanged.
