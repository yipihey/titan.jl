# Does HD exchange approach the right thermal limit?

[Reference data](janaf.csv) · [Ratios](thermal.csv) · [Fixed-temperature exchange](equilibrium.csv) · [Coupled replays](response/response.csv) · [Shell differences](response/profiles.csv) · [Checkpoints](response/trials.tar.xz)

The [continuous Run 96](../README.md) crosses 2,000 K smoothly.
The neutral reaction network still lacks a consistent thermal limit.
Changing just the reverse HD association to remove one reaction cycle
has a small effect over one step. It leaves the largest error in the
neutral exchange equilibrium intact.

## Two checks of the equilibrium ratio

For D + H₂ ⇌ H + HD define Q = n(H)n(HD) / [n(D)n(H₂)]. At ideal
gas equilibrium the standard pressure cancels. Use ΔᵣG° = G°(H)
+ G°(HD) − G°(D) − G°(H₂) from the formation Gibbs energies in the
NIST–JANAF tables for [H](https://janaf.nist.gov/tables/H-001.html),
[HD](https://janaf.nist.gov/tables/D-005.html),
[D](https://janaf.nist.gov/tables/D-001.html) and
[H₂](https://janaf.nist.gov/tables/H-050.html). The columns ending
in G are in kJ mol⁻¹. The logK columns are decimal formation logs.
The two calculations must agree within rounding of the three
nonzero entries, each to 0.0005 kJ mol⁻¹ and 0.0005 dex.

| Source at 2,000 K | Q at equilibrium |
|---|---:|
| JANAF exp(−ΔᵣG°/RT), ΔᵣG° = −12.900 kJ mol⁻¹ | 2.17224 |
| JANAF formation logs, 10^0.337 | 2.17270 |
| Molecular partition functions with thermal spin populations | 2.17325 |
| Run 96 neutral exchange k54/k55 | 3.92009 |
| Simultaneous H₂ and HD three-body equilibrium | 1.23103 |
| Titan thermal EOS convention | 0.79989 |

The [partition functions](https://doi.org/10.1021/acs.jpca.1c06468.s002)
include nuclear spin. The calculation in `scripts/hd_partition.py`
uses Titan binding energies, the translational mass factor
[(mH + mD)/(2 mD)]^(3/2), atomic spin factor 2/3 and the ratio
of HD to H₂ internal sums. The two thermodynamic approaches agree
within 0.15% at the seven sampled temperatures from 1,000 to 2,100 K.
They may share underlying spectroscopy. This comparison tests the
dilute thermal limit. It cannot establish that the collapsing gas is
in LTE or identify which individual rate needs revision.

## How far is the gas from each ratio?

At step 437 the central Q agrees with k54/k55 to 5.33 × 10⁻⁸
relative. To measure the chemical scale only, hold temperature, volume
and other species fixed and advance the isolated exchange by ξ cm⁻³.
Add ξ to H and HD and subtract ξ from D and H₂. Both elements and
the total number of molecules are conserved. The mass-action residual
increases monotonically over the interval with nonnegative densities.
Bisection stops at a zero or adjacent floating-point extents. The
stored states also pass direct product and conservation checks.

Using the partition ratio interpolated via the molecular sums at
2,000.142 K moves the fraction of D in HD from 0.96094 to 0.93169.
The fraction of H in H₂ increases by only 1.48 × 10⁻⁶ because D
is scarce. This is an isolated equilibrium comparison. The following
coupled experiment asks a different question.

## Removing the neutral reaction cycle for one step

Start all trials from the unchanged step 436 checkpoint. Let
K₂ = n(H)²/n(H₂) and K_HD = n(H)n(D)/n(HD) at association equilibrium.
Impose K_HD = K₂ k55/k54 in the collisional reverse term only
(`association`), then also in the H⁻ and LW inverses (`shared`).
The latter retains the split exponential used in the photon term.
Keep direct exchange, forward rates, EOS, energies and all solver
checks fixed. The target is deliberately the existing kinetic ratio,
which is 80% high against JANAF. These are process-local experiments.
The configuration alone cannot reproduce their rates. Never continue
a managed calculation from these trial checkpoints.

Each calculation spans 2,341,100.8241771664 s with one, two or four
equal TR-BDF2 steps. Both words of the final clock agree. The one-step
control reproduces the complete recorded state. Every trial ends with
25 of 101 shells above 2,000 K and no rejections.

| Comparison | Peak absolute ΔT in K | Peak absolute Δx(H₂) | Peak absolute Δx(HD) |
|---|---:|---:|---:|
| Control half steps to quarters | 9.68 × 10⁻⁴ | 1.42 × 10⁻⁷ | 7.60 × 10⁻⁸ |
| Control to association, quarters | 1.94 × 10⁻³ | 1.31 × 10⁻⁷ | 9.10 × 10⁻⁸ |
| Association to shared, quarters | 1.55 × 10⁻¹⁰ | 7.33 × 10⁻¹⁴ | 4.07 × 10⁻¹⁴ |

The association shift in central temperature is +0.001944, +0.001943
and +0.001943 K on the three time grids. The abundance shifts across
the grid are comparable to the control refinement differences. The
extra H⁻ and LW effect is below the resolution of this test. It
combines both channels and floating-point differences. It does not
isolate forward LW photodissociation. The absolute energy imbalance
summed over steps divided by escaped H₂ energy stays below 1.49 × 10⁻⁷.
Compiler time is included in the first trial of each process.
No long-term error or speedup follows from this short experiment.

## Reproduce

Use Python 3.11+, HDF5 command line tools and the verification checkout.
The partition reader verifies the supplementary archive by SHA-256.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/z19-wide/three-body/hd-cycle/join/intersection/results/start/continuous/balance
w=$(mktemp -d)
(cd "$p/.." && grep ' r96.tar.xz$' inputs.sha256 | shasum -a 256 -c -)
(cd "$p/response" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/../r96.tar.xz" -C "$w"
tar -xJf "$p/response/trials.tar.xz" -C "$w"
curl -fLsS https://ndownloader.figshare.com/files/31003666 -o "$w/data.zip"
python3 -B test/check_hd_thermal.py "$p/janaf.csv" "$w/data.zip" "$w/cycle96/cycle.csv" "$w/check"
for f in thermal equilibrium; do cmp "$w/check/$f.csv" "$p/$f.csv"; done
python3 -B test/check_hd_response.py "$w/r96" "$w" "$w/replay"
for f in response profiles; do cmp "$w/replay/$f.csv" "$p/response/$f.csv"; done
python3 -B -m unittest test_hd_thermal
```

Use Julia 1.12.6, X pointing to precompiled solver
`6607545c565d626c57a2536a90d3b4e5048c1388` and LIT to the
original H₂ and CIA inputs as in the [parent report](../README.md).
The driver checks the source digest before replacing a method.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
mkdir "$w/new"
for m in control association shared; do
    julia --startup-file=no -t1 --compiled-modules=existing --project="$X" \
        test/hd_response.jl "$LIT" "$w/r96" "$w/new/$m" "$m"
done
python3 -B test/check_hd_response.py "$w/r96" "$w/new" "$w/new-results"
cmp "$w/new-results/profiles.csv" "$p/response/profiles.csv"
```
