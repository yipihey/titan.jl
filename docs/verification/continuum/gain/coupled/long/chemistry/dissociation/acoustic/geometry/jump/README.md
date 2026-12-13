# Precision of gravitational work in the inner halo

The original calculation can lose the small difference between
neighbouring potentials. In the [pilot replay](before.csv) at
step 339 the first-face energy difference was 4.6946771e−4 erg/g.
The independent 256-bit result was 4.9945969e−4 erg/g. The 6.005%
error in this term contributed only +2.05e−10 erg g⁻¹ s⁻¹ to
the specific heating. The [central convective contribution](../../energy.csv)
was +2.29e7 erg g⁻¹ s⁻¹ at this step. This error is too small
to explain the observed heating directly.

## What changed

The [compatible gravity correction](../../../../../../../../../gravity/README.md)
uses the difference between adjacent derivatives of the discrete
binding energy with respect to shell mass. At an interior face r
with neighbouring radii a, b and mean adjacent shell mass M,

    jump = [Φ(b) − Φ(a)]/2 + GM/r.

Φ contains the nodal gas potential −Gm/r and the static halo.
The central gas term is zero at zero radius. The original solver
adds each gas term to an absolute halo potential of order
−8e11 erg/g before subtraction. The [trial](after.csv) at
d958030 evaluates the halo difference directly inside the
constant-density core,

    Φ_h(b) − Φ_h(a) = (2πGρ_h/3) (b − a)(b + a).

It adds the gas terms separately. The core boundary is the
first tabulated radius in the halo model. There is no fitted
cutoff. Stencils extending beyond the core retain the previous
calculation. Other sources of cancellation outside the core
remain untested here. The force, boundary term and energy
definition are unchanged.

## Measurements

All 340 measurements use the same five interior faces over
steps 310–377. Each replay reads the saved enclosed masses
without enforcing exact equality with cumulative gas mass.
The origin's recorded mass has a maximum absolute residual
of 8.96e−14 g or less. It remains in the archive. The discrete
potential omits the central self term in both calculations.

The reference uses 256-bit absolute potentials and the same
Float64 inputs. The [paired checks](checks.txt) compare step,
face, reference, mass flux and gravitational power exactly.
The maximum relative difference from the reference fell from
0.06005 to 1.05e−15 or less. The largest specific heating bias
in the trial is below 1.03e−23 erg g⁻¹ s⁻¹. Each replay also
checks the local correction against the assembled gravity
residual. These are instantaneous terms without integration
or feedback on the state.

* jump and ref are in erg/g. mdot in g/s is the outward mass
  flux using the solver's van Leer reconstruction.
* work = M u g and adv = mdot × jump are in erg/s. Positive g
  denotes inward gravity and positive u denotes outward motion.
  The gravitational force does work at rate −work.
* gap = adv − work is the correction in the energy residual.
  heat = −gap/(2M) is its specific heating contribution to
  each neighbour. bias replaces jump by jump − ref in the
  advected part of this heating. Both are in erg g⁻¹ s⁻¹.

The focused test failed 10 of 24 checks on 607027b and passed
all 24 on d958030. It differentiates the discrete binding energy
by symmetric transfer of mass at 256 bits, checks radius derivatives
by automatic differentiation and changes the halo potential zero.
The tolerance of 32 Float64 epsilons covers the products and
subtractions for these smooth cases. All 336 smoke and 178 gravity
checks passed. The full solver and production checks are separate.

The managed Eulerian check reached step 2 at 5,000,000 s with
the correction enabled. Its central temperature was 252.91830748 K,
the final relative energy imbalance was 2.35e−16 and the peak
process size including compilation was 5.94 GB. The checkpoint
SHA-256 was
`7a95f80800c51a6bc5454e7fe0d7a2bd63e259c45b90fb3d904b672f2c56aef7`.
This small driver check uses the red profile and analytic cooling.
It does not establish convergence of a coupled line-transfer run.

## Reproduction

Use Julia 1.12.6 with one thread, Python 3.11+ and the original
pilot RUN. Set HERE to this directory and OUT to a fresh path.
Use the scripts alongside this report. BASE and TRIAL are
instantiated checkouts at 607027b and d958030.

```sh
set -e
mkdir "$OUT"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_THREADS=1
for name in before after; do
  project="$BASE"
  if [ "$name" = after ]; then project="$TRIAL"; fi
  julia --startup-file=no --compiled-modules=existing -O0 -t1 --project="$project" \
    scripts/cloud_jump.jl "$RUN" "$HERE/../../../../../prefix.sha256" "$OUT/$name.csv"
  cmp "$HERE/$name.csv" "$OUT/$name.csv"
done
python3 -B test/check_cloud_jump.py "$OUT/before.csv" "$OUT/after.csv" > "$OUT/checks.txt"
cmp "$HERE/checks.txt" "$OUT/checks.txt"
```

For the short managed check, use the trial checkout with the same
Julia flags on its launcher path and a fresh CHECK directory.

```sh
bin/titan test smoke
bin/titan test gravity
bin/titan run eulerian --out "$CHECK" --nz 12 --steps 2 --compatible-gravity-work --every 1 --snap 1
bin/titan status "$CHECK"
```
