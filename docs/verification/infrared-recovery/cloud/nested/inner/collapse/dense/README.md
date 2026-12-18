# H₂ destruction on two grids through 10¹⁵ cm⁻³

**At the last matched age both solutions destroy H₂ in the inner sphere.**
The net chemical destruction rates differ by 0.78%. At this point the
neutral three-body channel alone would give the wrong sign. There is
also an unresolved inconsistency in the HD reaction cycle on both meshes.
Agreement under refinement cannot establish that the rates are physical.
The [next four density decades](dissociation/README.md) separate
timing differences from changes in the H₂ destruction rate.

[Matched ages](ages.csv) · [Radial measurements](moments.csv) ·
[Integrated chemistry](cycle.csv) · [Stationary tests](pools.csv) ·
[Work](work.csv) · [Selected inputs](samples.tar.xz) · [Hashes](inputs.sha256)

## Match the physical volume and age

Continue the [early comparison](../README.md) of independent z = 19
starts. The sphere extends from zero to 1.3636700294694158 × 10¹³ cm.
Run 100 has 36 shells inside it and Run 101 has 72. Both have the same
65 shells outside. Select the first Run 100 sample with X ρ_c / m_H
at or above each threshold, with X = 0.75. Interpolate Run 101 to
that age using both clock words. Sum extensive quantities before
forming ratios. In moments.csv shell 0 denotes the sphere, and shells
1–101 are the original grid, including the shell touching the origin.

| Hydrogen threshold (cm⁻³) | Run 100 step | Mean T (K) | H nuclei in H₂ | H₂ chemical source (molecules/s) | Net H₂ line loss (erg/s) |
|---:|---:|---:|---:|---:|---:|
| 10¹³ | 385 | 1499.58 | 0.990224 | +7.121 × 10⁴¹ | 3.945 × 10³¹ |
| 10¹⁴ | 413 | 1759.05 | 0.964909 | −1.357 × 10⁴⁴ | 3.367 × 10³² |
| 10¹⁵ | 440 | 2002.94 | 0.921686 | −2.652 × 10⁴⁵ | 1.662 × 10³³ |

At the 10¹⁵ milestone the first saved central temperatures are 2025.9654
and 2025.9636 K, but Run 101 step 441 is 331,793 s later. The saved
brackets allow either order for the true threshold crossings. At Run
100's age the interpolation weight between 440 and 441 on the refined
mesh is 0.83854. Inside the common sphere the refined mass is 0.263%
higher, the mass-weighted temperature is 0.603 K higher, the H₂
fraction differs by −0.000190 and line cooling is 0.230% higher.
The mass in the first original shell is **1.31% lower** after combining
the two refined shells. Its mass-weighted temperature is 1.29 K lower.
A sphere average hides this local difference.

Using a quadratic with the preceding or following extra step gives
0.82% and 0.82% less H₂ destruction, compared with 0.78% for linear
interpolation. The neutral rate alone changes by 7.13%, 6.59% and
8.66%, respectively. The two fits probe sampling sensitivity. Adaptive
steps differ and two grids cannot determine spatial order or isolate
time integration error.

## What the deuterium cycle does

Rows in cycle.csv integrate local sources in molecules/s. Positive
exchange produces HD and consumes H₂. The ionic component is included
in exchange. The chemistry excludes advection and mixing. At step 440
the neutral three-body reactions produce 6.54 × 10⁴⁴ H₂/s while
exchange consumes 3.32 × 10⁴⁵ H₂/s. HD dissociation almost cancels
that gain of HD, leaving a net HD source of −6.60 × 10⁴⁰/s. A small
HD abundance change can coexist with a large H₂ flux through HD.

The molecular binding diagnostic is 4.478007 eV times the full H₂ source
plus 4.51383 eV times the full HD source, converted to erg/s. It is
−1.903 × 10³⁴ erg/s on Run 100 and −1.888 × 10³⁴ erg/s on the refined
grid. Its magnitude is 11.45 and 11.33 times the respective gas losses
to H₂ lines. This measures energy stored by dissociation. It excludes
ionization, excitation and other work. The equation of state already
includes the binding energies. No power is added to the evolution.

The two neutral association pairs in these solver revisions require
k₅₄/k₅₅ = K₂/K_HD at equilibrium, with K₂ = n(H)²/n(H₂) and
K_HD = n(H)n(D)/n(HD). The fitted exchange ratio divided by the
required ratio ranges from 3.177 to 3.212 at the two final milestone
samples. This is the [previously identified cycle inconsistency](../../../../../../z19-wide/three-body/hd-cycle/README.md)
in the current calculation. A continuous forward coefficient alone
does not enforce the ratio.

Two offline diagnostics separate rates and abundances.

* Hold H, H₂ and the ionic reservoirs fixed. Solve the stationary
  D and HD pair. The neutral current toward HD is 3.322 × 10⁴⁵/s
  at step 440. Enforcing the ratio by adjusting one of the forward,
  reverse or HD dissociation coefficients separately gives signed
  currents between −2.57 × 10⁴⁰ and −8.72 × 10³⁹/s. These tests
  hold the surrounding gas fixed and omit the ionic exchange channel.
* Allow H and H₂ to repartition as well, using the
  [neutral pool calculation](../../../../../../z19-density/pool/README.md).
  At the two milestone samples, balancing exchange changes the
  stationary fraction of neutral D in HD by up to 0.0801 and 0.0810,
  and the neutral H fraction in H₂ by at most 3.08 × 10⁻⁶.
  Balancing HD association instead changes the HD fraction by
  less than 6.3 × 10⁻⁷. The choice of equilibrium constants matters.
  These are maximum absolute changes over shells at fixed temperature
  relative to the native stationary solution. The saved-state columns
  compare the actual trajectory with that same stationary solution.

The live rates remain unchanged. A [coupled replay of step 440](response/README.md)
measures the pressure and acceleration response to closing the neutral
cycle at the existing exchange ratio. The effect of a thermodynamically
consistent network over the full collapse remains open.

## Work and verification

Work spans complete steps after each run's 10¹² crossing through its
own 10¹⁵ crossing. Run 100 took 85 steps and 18,753 GMRES iterations
over 1.5664 × 10⁹ physical seconds. Run 101 took 86 steps and 18,786
iterations over 1.5917 × 10⁹ s. Neither had rejected attempts. Recorded
wall times of 2,911 and 5,586 s include machine load and interruptions.
The signed ledger imbalances were −1.041 × 10³⁸ and −1.072 × 10³⁸
erg over these unequal intervals. They do not bound errors in individual
rates. The shock and accretion phases remain outside this comparison.

The archive holds selected checkpoints, explorer frames, full histories
and checkpoint hashes through steps 440 and 442 plus shell chemistry
from both solvers. At 1,080 shell states the replay checks the neutral,
exchange and net H₂ rates at explorer precision. The independent
elimination of atomic D checks 4,320 stationary solutions. Run 101
step 440 shell 71 exposed cancellation in the independent check of
the modified association current. Decimal arithmetic now carries 50
digits from the same binary64 inputs. The Float32 equality test remains
unchanged.

## Reproduction

Run from the verification checkout with Python 3.11 or later and
h5dump. No running simulation is needed.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
tar -xJf "$d/samples.tar.xz" -C "$w"
python3 -B test/check_inner_collapse.py --after 12 --through 15 "$w/data" "$w/report"
python3 -B test/check_inner_cycle.py "$w/data" "$w" "$w/report"
for f in ages work moments cycle pools; do cmp "$d/$f.csv" "$w/report/$f.csv"; done
```

To regenerate the shell chemistry use Julia 1.12.6 and the
[original environment and tables](../../README.md#reproduction).
Set H and Z to the solver checkouts at d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb
and ed0646adb224b9fc80e050593ab8b1f83b91307b respectively. LIT is
the original table directory. Each slice records the solver revision,
file hashes and environment. Run the driver from the verification checkout.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
for n in 101 137; do
  solver=$H
  if [ "$n" = 137 ]; then solver=$Z; fi
  julia --startup-file=no --project="$solver" --compiled-modules=existing -t1 -O0 \
    test/inner_cycle.jl "$LIT" "$w/data/cloud$n" "$w/new$n.csv"
  cmp "$w/cycle$n.csv" "$w/new$n.csv"
done
```

To recapture the input slices append the original managed directories
to the first Python command and supply fresh output paths.

```bash
python3 -B test/check_inner_collapse.py --after 12 --through 15 \
  "$w/new" "$w/repeat" "$RUN100" "$RUN101"
diff -qr "$w/data" "$w/new"
```
