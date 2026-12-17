# A 2,000 K reaction-rate discontinuity stalls Run 95

The [later intersection experiment](intersection/README.md) checks the
underlying rates and thermal balance. A separate [LW screen](intersection/lw.md)
examines photodissociation and solver weights in the original run.

[Decision and work table](compare.csv) · [Checkpoints, ledgers and diagnostic replay](hd450.tar.xz)

Run 95 is a continuous 101-shell z19 calculation with timestep
tolerance 0.0003125 and solver `5cca66b4375fc5eb9ce5d0da346754240602c9fc`.
Its step length shrinks from 83,214 s at 440 to 0.111 s at 451.
The central temperature approaches 2,000 K from below.

Titan's `hd_k54` is the neutral exchange H₂ + D → HD + H.
Both coefficients match [Glover & Abel 2008, Table A1, reaction 37](https://arxiv.org/pdf/0803.1768#page=26).
The polynomial gives 2.49618853 × 10⁻¹¹ cm³/s at 2,000 K and the
right limit of the Arrhenius branch is 2.34624618 × 10⁻¹¹ cm³/s.
The downward jump is 6.007%. This discontinuity is distinct from
the [cycle inconsistency](../README.md).

## A controlled change to the join

Start from the unaltered step 449 checkpoint. The hottest shell is
1,999.999985828 K. On an isolated replay only, multiply the rate above
2,000 K by the ratio of the lower to upper limits, 1.0639073403.
This removes the jump while leaving the slope of log rate versus
inverse temperature on each side unchanged. The change is applied
to the native coefficient used by both residual and derivative
evaluations. The active rate, molecular inputs, starting state, initial
duration, solver settings and physics options in the managed calculation
are untouched.

| Attempt sequence | Proposed s | Accepted s | Retries | Linear iterations | Shells above 2,000 K at end |
|---|---:|---:|---:|---:|---:|
| Original 450 | 14.1780 | 3.54450 | 2 | 71 | 0 |
| Joined 450 | 14.1780 | 14.1780 | 0 | 7 | 10 |
| Original 451 | 3.54450 | 0.110766 | 5 | 1748 | 0 |

All three accepted TR-BDF2. None rejected a completed time error
estimate. The original step 451 spent 583.2 wall seconds, with
1,729 iterations outside the accepted stages. Its final centre is
6.59 × 10⁻¹⁰ K below the join. The joined step 450 reached
2,000.0000408 K with normalized error 0.23634. Compilation time in
the replay is substantial, so the table compares solver work.

This experiment implicates the jump in the failed crossing at 450.
The endpoints have different physical times. It establishes neither
convergence of the abundances nor the validity of multiplying the
rate at high temperatures. The joined run must remain a diagnostic.
A physical revision requires checking the underlying rate data near
the join and the reverse reaction against the independent thermal
limit. No change to LW tolerances was needed to cross in this test.

## Reproduction

Use Python 3.11+ and HDF5 tools in the verification checkout. Set
`work` to a fresh output directory. The archive contains overlapping
slices of the original trajectory. The checker verifies both sets
of digests, the common states, replay input, proposals, compensated
clocks, stage counts and temperatures.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/z19-wide/three-body/hd-cycle/join
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/hd450.tar.xz" -C "$work"
python3 -B test/check_hd_join.py "$work" | cmp - "$d/compare.csv"
```

Use Julia 1.12.6 with the pinned solver project `J`, the archived
manifest and verified molecular tables `LIT`. The method replacement
exists only inside this Julia process. The resulting checkpoints
do not encode the change in their configuration.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
fresh="$work/repeat"
mkdir "$fresh"
cp -R "$work/jump" "$work/limit" "$fresh/"
julia --startup-file=no -t1 --compiled-modules=existing --project="$J" \
    test/hd_join.jl joined "$fresh/jump" "$LIT" "$fresh/joined"
python3 -B test/check_hd_join.py "$fresh" | cmp - "$d/compare.csv"
h5diff -q "$work/joined/ck/ck_000000450.h5" "$fresh/joined/ck/ck_000000450.h5"
```
