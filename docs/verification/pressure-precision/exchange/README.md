# The first molecular maximum and the HD exchange rates

[Run 92](run92.csv) · [Run 88](run88.csv) · [Analysis intervals](intervals.tar.xz) · [Resource samples](memory.csv)

The central fraction of hydrogen nuclei in molecules passes 0.99
between Run 92 steps 137 and 138. The next sample is the largest
in this interval. Both the neutral channel and the sum of the six
chemical channels then turn negative. The gas remains mostly molecular.

| Run | Step | Age (yr) | T (K) | H₂ fraction | Neutral pair | All channels |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 92 | 138 | 4,351,512.84 | 1481.6 | 0.99025 | +95.70 | +95.81 |
| 92 | 139 | 4,351,514.83 | 1507.5 | 0.99105 | +17.62 | +17.77 |
| 92 | 140 | 4,351,516.83 | 1534.1 | 0.99051 | −160.78 | −160.54 |
| 88 | 198 | 4,351,447.66 | 1487.7 | 0.99044 | +85.38 | +85.49 |
| 88 | 199 | 4,351,449.75 | 1514.8 | 0.99098 | −17.85 | −17.69 |
| 88 | 200 | 4,351,451.31 | 1535.6 | 0.99039 | −168.97 | −168.73 |

The last two columns give instantaneous central rates in molecules
cm⁻³ s⁻¹, positive for production. See the full channel records for
[Run 92](center92.csv) and [Run 88](center88.csv). At step 140 in Run
92 the LW term is −5.48e-16 and exchange with HD contributes −0.02246.
The 53 central shells with at least half the hydrogen in molecules
contain 1.781 solar masses. The central neutral reaction consumes
binding energy at 21.9% of the local net line loss while the volume
integral of neutral binding release is still positive at 76.6% of the
integrated net line loss. This energy is already in the EOS.

Ages use Julian years since initialization. The sampled maxima differ
by 65.09 years. The solver versions and step sequences differ. These
are bracketed events in separate calculations, with no interpolation
between runs. In particular the sign of a final rate cannot reconstruct
a change in abundance over a step with changing rates and advection.
Run 88 stopped at its wall time budget after step 211. Neither interval
demonstrates a stellar endpoint.

## Reverse rates and sensitivity

The [Run 92](levels92.csv) and [Run 88](levels88.csv) checks reconstruct
the forward collider terms and the ideal reverse rate using Titan's
258 Dunham levels and an independently evaluated partition sum. Across
37 endpoints the largest discrepancy with the saved neutral net is
below 3.89e-8 of forward plus reverse. The profiles store Float32
mantissas. This checks the implementation in this regime.

At fixed atomic partition function, temperature, neutral inventory
and all other species, recompute with the 302 RACPPK states instead.
Both level lists give the same sign change in each bracket. At step 140
of Run 92 the neutral relaxation time from the local derivative is
3.92e7 s, compared with a timestep of 6.29e7 s. The equilibrium fraction
shifts by −9.55e-6. At step 211 of Run 88 the ratio of step to relaxation
time reaches 738. A 0.294% change in the reverse coefficient gives a
12.3-fold change in the magnitude of the instantaneous net through
cancellation, but the equilibrium fraction shifts by only −7.55e-5.
This diagnostic omits thermal response and transport. It cannot establish
the time integration accuracy of the full solution.

## A remaining inconsistency

The [exchange check for Run 92](exchange92.csv) and [control](exchange88.csv)
use the actual kinetic functions and checkpoint collider densities.
Reconstructing the HD contribution to H₂ reproduces all 37 exported
central values after the same Float32 rounding. The kinetic source and
constants match across the two solver commits.

Titan uses a common prefactor for H₂ and HD dissociation constants.
Their ratio implies that at detailed balance the neutral exchange
coefficient ratio k54/k55 should equal exp[(D_HD − D_H₂)/(k_B T)].
Eliminating the ions gives a second path k50 k52/(k51 k53).
At Run 92 step 140 the two paths exceed the implied value by factors
of 2.39 and 1.58 respectively. This discrepancy is independent of dt.
At Run 88 step 211 the neutral factor reaches 3.05 and the total
exchange sink of 5,381 represents 9.72% of the absolute net H₂
destruction rate. This fraction measures a contribution at a saved
state. It does not quantify the error from the rate inconsistency.
See the [previous cycle tests](../../z19-ion-secant/newton/secant/turnover/chemistry/README.md).
No rates or thermodynamics were changed.

The [stationary HD calculation](pool/README.md) follows Run 92 through
step 151 and measures the current when all three paths share a common
equilibrium ratio at fixed temperature and hydrogen composition.
The [LW response](lw/README.md) tests the sensitivity of dissociation,
heating and force through step 171.
The [accepted stage budget](stages/README.md) separates the six
chemical channels from advection and mixing in steps 138–151.

## Work and memory

Nine sampled Run 92 status records between steps 130 and 141 show
1.62–2.27 GB of cumulative allocations per step and an unchanged
process high water mark of 6.60 GB including Julia compilation. The
largest recorded garbage collection time is 0.098 s or less. These
samples are from live status, matched by both clock components,
duration, Newton, GMRES, transfer counts and step time. The allocation
and peak metrics cannot be reconstructed from a checkpoint alone.
The explorer now separates GMRES per Newton iteration from Newton
iterations per gas solve. Both ratios sum over the retained stages,
excluding any extra endpoint solve. Older data lacking stage totals
leave gaps. Step CSV and interval comparisons were checked in mobile
and desktop layouts, including the handoff duration on a continuation.

## Reproduce

Use the [parent setup](../README.md). Set C to a clean solver at
3895325d735670db142475bf27c3ce3c587420d8 and LIT to the original
table root. Run 88 used f3655f905a305c94740e5b13b1698f3f278908e5.
The shared diagnostic uses the Run 92 code on both sets of inputs.
The slices begin with the [previous](../growth/README.md) step 125
and the [original](../README.md) step 190 respectively. Cumulative
quantities reset to zero at these handoffs. There is no restart marker.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
out=docs/verification/pressure-precision/exchange
levels=docs/verification/continuum/gain/coupled/long/chemistry/dissociation/dunham.csv
(cd "$out" && shasum -a 256 -c archive.sha256)
work=$(mktemp -d)
tar -xf "$out/intervals.tar.xz" -C "$work"
for k in 88 92; do
    run="$work/intervals/run$k"
    (cd "$run" && shasum -a 256 -c pin/prefix.sha256)
    if [[ $k == 88 ]]; then first=191; last=211; else first=126; last=141; fi
    python3 -B scripts/cloud_molecular_history.py "$run" "$run/pin" | cmp - "$out/run$k.csv"
    python3 -B scripts/cloud_chemistry.py "$run" "$first" "$last" | cmp - "$out/center$k.csv"
    python3 -B scripts/cloud_dissociation.py "$LIT" "$levels" "$out/center$k.csv" \
        --solver "$run/pin/solver.csv" --level-response | cmp - "$out/levels$k.csv"
    julia --startup-file=no -t1 --compiled-modules=existing --project="$C" -O1 \
        test/check_cloud_exchange.jl "$run" "$out/center$k.csv" "$work/exchange$k.csv"
    cmp "$work/exchange$k.csv" "$out/exchange$k.csv"
done
python3 -B test/test_cloud_prefix.py
python3 -B test/test_cloud_dissociation.py
```

To repeat the extraction, give each command a new output directory.
The reader checks the parent join and only uses committed checkpoints.

```bash
python3 -B scripts/cloud_slice.py "$R88" 190 211 "$work/repeat88" --parent "$P88"
python3 -B scripts/cloud_slice.py "$R92" 125 141 "$work/repeat92" --parent "$P92"
node test/explorer_steps.cjs "$URL?run=run92&view=steps&step=130" "$R92"
```
