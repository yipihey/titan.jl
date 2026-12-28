# Which opacity average is appropriate at the photosphere?

The [restart study](../README.md) localized a large transient to the
interface rule. Two planar tests isolate that rule. They do not establish
the error of an evolving spherical calculation.

## What the checkpoint resolves

[Run 110 step 5324](face.csv) has a large opacity drop at the outer face
of shell 122. Here χ is the transport opacity in cm²/g. The mass column
is shell mass divided by the shared face area, in g/cm². The operator
uses half the product of column and χ. The radial depth instead uses
ρ χ Δr and enters the spherical streaming switch.

| Band | Inner / outer χ | Inner / outer half depth | Inner / outer radial depth |
|---|---:|---:|---:|
| IR | 0.230 / 6.05e−6 | 325 / 0.00628 | 691 / 0.0118 |
| Optical | 0.216 / 5.90e−5 | 305 / 0.0613 | 650 / 0.115 |

The adjacent shells do not both satisfy the thick diffusion limit.
No subcell opacity profile is determined by these two samples.

## Smooth diffusion

In a stationary planar slab of mass column Σ the flux F and pressure P
obey dP = −(F/c) χ dΣ. At fixed pressure drop the inferred flux divided
by exact flux is the exact integrated depth divided by its numerical
estimate. The [smooth cases](smooth.csv) span a factor of 100 in opacity
across unit normalized column x. We multiply the column by 10⁶ g/cm²
to stay thick even on the finest grid. These are prescribed profiles
with point samples. N counts the intervals between samples.

* Arithmetic averaging is exact for χ = 1 + 99x on equal intervals.
* The logarithmic mean integrates χ = 100ˣ. The archived operator retains
  a small contribution from the arithmetic mean at finite depth.
* Geometric averaging integrates χ = (1 − 0.9x)⁻² exactly. More generally
  the antiderivative of (a + bx)⁻² is −1/[b(a + bx)] for nonzero b.

At N = 512 all three give flux within 0.01% for each profile. At N = 1
the geometric estimate on the linear profile is 5.05 times exact.
No one coarse average resolves all three profiles.

## A sharp source boundary

Use two static half-spaces in pure absorption, unit isotropic source
on the left and zero on the right. Intensities at the face are one
outward and zero inward. Thus F = π in intensity units and F/(cE) = 1/2.
At optical distance t from the face, attenuation of the incoming
contrast along a ray with direction cosine μ is exp(−t/μ).
For t and u the two half-cell depths, the exact dimensionless
pressure drop c(P_left − P_right)/F is D(t)+D(u), where

    D(t) = 2 ∫₀¹ μ² [1 − exp(−t/μ)] dμ = 2 [1/3 − E₄(t)].

Eₙ is the generalized exponential integral. For a full cell average
replace E₄(t) by [1/4 − E₅(2t)]/(2t). The test checks point pressures
by independent hemispheric quadrature and checks the ordering of
averaged and point pressure drops. D(t) approaches 2/3 as t grows.

[Jump cases](jump.csv) keep the discontinuity fixed and divide both
cell columns by N. Columns arithmetic, archive and science give numerical
depths. The two ratios use point and cell-averaged pressures respectively
in the science momentum equation. The final column uses point pressures
and the current streaming weight w. Its ratio is

    [(1−w) (D(t)+D(u)) + w R] / [(1−w) τ_numerical + w].

For IR we supply an ideal exact ray power R = 1. For optical we supply
the exact face flux factor and use Titan's upstream energy, giving
R = 2 − E₂(t). These are isolated face equations with exact inputs,
without a self-consistent update of the cell energies.

| N | IR inferred / exact flux | Optical inferred / exact flux |
|---:|---:|---:|
| 1 | 0.233 | 0.0828 |
| 16 | 3.69 | 1.23 |
| 256 | 48.2 | 15.6 |
| 512 | 1.77 | 22.0 |
| 16384 | 1.00 | 1.08 |

Intermediate refinement can make the discrepancy worse. The geometric
depth becomes small while the upstream cell remains opaque enough to
give little or no weight to streaming. Large ratios would exceed cE
for the prescribed exact face energy. They flag an inconsistent discrete
balance under these inputs. They are not measurements of superluminal
flux in Titan. In particular, the real outer optical shell has a
scattering fraction of 0.574, the mesh is spherical, and radiation is
time-dependent. No production closure or timestep control changed here.

## Reproduce

Run from the science checkout with archived commit f441d875 available
in git. Use the original Run 110 directory B, the verified frozen
opacity rows in the parent directory and a fresh output directory OUT.

    s=docs/verification/perf-integration/opaque/predicted/slab
    mkdir -p "$OUT"
    PYTHONPATH=scripts python3 -B "$s/extract.py" "$B/ck/ck_000005324.h5" > "$OUT/face.csv"
    cmp "$OUT/face.csv" "$s/face.csv"
    julia -t1 --project=. --startup-file=no "$s/benchmark.jl" "$OUT"
    julia -t1 --project=. --startup-file=no test/test_ifront_closure.jl
