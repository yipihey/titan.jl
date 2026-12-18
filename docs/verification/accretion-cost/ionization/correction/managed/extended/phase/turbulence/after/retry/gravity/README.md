# Where gravity work changes the gas energy

At Run 100 step 1632 the surface face contributes **−3,030 L☉** to
gas heating through the compatible gravity correction. The same
diagnostic in the [accelerated replay](../README.md) at the identical
clock differs by only 0.009 L☉. Both solvers have the same mesh and
gravity operator. Their agreement leaves open a large spatial error.

[Seven endpoints](summary.csv) · [Face powers](faces.csv.xz) ·
[Two possible profiles](refinement.csv) · [Julia output](native.tar.xz)

## Energy accounting

Use positive inward acceleration magnitude g, outward velocity u,
outward mass flux F and the dual mass M equal to half the sum of
the two shell masses. The momentum equation does work K = −Mug.
The discrete binding energy releases B = −F ΔΦ where ΔΦ is the
difference between derivatives of the nodal potential energy with
respect to adjacent shell masses. The thermal equation receives
Q = B − K. This term reconciles two discrete powers. It can be
negative even during infall. It is internal to the total energy
budget and does not represent escaping radiation.

| Face | Radius (R☉) | Force K (L☉) | Release B (L☉) | Heat Q (L☉) |
| --- | ---: | ---: | ---: | ---: |
| 21 | 3.140 | 5,033 | 4,139 | −893 |
| 22 | 4.066 | 7,381 | 4,351 | −3,030 |
| 23 | 5.264 | 5,529 | 3,832 | −1,696 |
| 24 | 6.816 | 3,796 | 3,077 | −718 |

Face 22 is the largest contributor at every sampled endpoint.
The net correction over all interior faces at 1632 was −8,891 L☉.
Each face shares its power between the adjacent cells in proportion
to their masses. Shell 21 receives −2,524 L☉ from faces 21 and 22
together. These are instantaneous endpoint evaluations. They exclude
time discretization terms, other gas sources and the energy flowing
across the boundaries. They cannot give an integrated heating error.

## Why does the mismatch peak at the surface?

Let h be the distance between the arithmetic radial cell centres.
For nonzero velocity, B/K factors into

    D = 4πr² ρ_face h / M
    P = ΔΦ / (g h)
    B/K = D P

Here ρ_face is the van Leer density of the donor. At face 22, the
outer density is 0.186 times the inner density. D is 0.60652 and P
is 0.97188. Splitting Q as K(D−1) + KD(P−1) gives −2,904 and
−126 L☉. The first contribution measures the difference between
the mass transported across the face and the mass assigned to
momentum per unit radial distance. The split depends on the chosen
h. The product and Q do not.

For an independent potential estimate, keep the measured force and
flux and integrate gravity inside each uniform-density shell. The
difference of volume-mean potentials equals the inner integral of g
weighted by the fraction of volume below the integration radius plus
the outer integral weighted by the fraction above. Within the static
halo core, g = G(A/r² + C r) in each shell. The two required moments
are the integrals of g and r³g. The constant part of the external
potential cancels. This changes ΔΦ by −0.294% at face 22, giving
Q = −3,043 L☉. A change of potential quadrature alone looks unlikely
to remove the mismatch. This comparison does not define a new
conservative scheme.

## How informative is this grid?

At each of faces 21–24 separately, divide the adjacent cells into
equal logarithmic intervals. Preserve each coarse shell mass, the
enclosed mass and velocity at the tested face. Recompute the donor,
dual mass, force power and nodal energy jump at that face. One case
extends a single density power law through both shells. Equal log
widths imply exponent −ln(ρ_outer/ρ_inner) / ln(r_outer/r_face)
for ρ proportional to radius to the negative exponent. The other
case keeps each shell uniform and places a jump on the shared face.
Both use the original exterior neighbour when the limiter needs it.

| Splits per shell | B/K for smooth slope 6.512 at face 22 | B/K for jump |
| ---: | ---: | ---: |
| 1 | 0.58946 | 0.58946 |
| 2 | 0.87819 | 0.34688 |
| 4 | 0.96832 | 0.33071 |
| 8 | 0.99210 | 0.32221 |
| 64 | 0.99988 | 0.31461 |

On the smooth profile, both density estimates approach the same
value. At the discontinuity the donor approaches the outer density
and the dual density approaches the arithmetic mean, giving limiting
B/K = 0.31352. Both powers per face shrink as h decreases. A finite
ratio error alone cannot establish a finite integrated error.
The original averages admit both cases. No state was evolved in
this test. A coupled spatial comparison needs to measure the shock
width, integrated correction and thermal profile as the front moves.
Keep the conservative correction in place pending that test.

## Reproduce

Use the parent report's pinned solver B and single-thread settings.
The Julia audit checks the actual assembled energy row for all shells.
The Python audit independently checks the flux, power and split and
reconstructs gravity and the nodal jump where both shells lie within
the uniform halo core. The 4 and 8 ulp allowances cover reordered
acceleration and potential arithmetic, respectively, including the
subtraction of the halo offset. Summary powers cover the full domain.
The detailed table ends inside the halo core. Its shell column refers
to the cell immediately inside the named face. All power columns use
L☉. The raw Julia tables use cgs units.

```sh
set -e
export PYTHONPATH=test:scripts
d=docs/verification/accretion-cost/ionization/correction/managed/extended/phase/turbulence/after/retry/gravity
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
(cd "$d/.." && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/../replay.tar.xz" -C "$w"
tar -xJf "$d/native.tar.xz" -C "$w"
python3 -B test/check_accretion_gravity.py "$w" "$w/native" "$w/check"
for f in summary refinement; do cmp "$d/$f.csv" "$w/check/$f.csv"; done
xz -dc "$d/faces.csv.xz" |cmp - "$w/check/faces.csv"
python3 -B test/test_accretion_gravity.py
julia --project="$B" --startup-file=no --compiled-modules=existing -t1 -O0 \
    test/accretion_gravity.jl "$w" "$w/recomputed"
diff -r "$w/native" "$w/recomputed"
```

Solvers B and H reproduced identical raw tables on all seven states.
