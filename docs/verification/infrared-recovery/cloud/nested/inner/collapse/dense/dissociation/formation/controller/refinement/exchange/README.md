# Atomic line power at the precision limit

**A small change in stored radiation energy can reverse the sign of
the energy residual in an opaque shell.** The discontinuity is in
the atomic contribution to the group equation. This limits what
extra Newton iterations can achieve at fixed gas conditions.

[Paired measurements](boundaries.csv) · [Stage integrals](totals.csv) ·
[Raw data](samples.tar.xz) · [Checksums](checksums.sha256)

## One shell at a time

Use the [14 saved stages around step 1652](../README.md). Titan stores
energy density as the sum of a leading Float64 and a remainder.
Continuum absorption and storage use both. The atomic populations and
rates use the rounded stage energy. There is a boundary halfway between
two adjacent leading values. Evaluate both sides by changing just one
group in one shell. Use the exact halfway value on the side where
rounding permits it and the nearest valid remainder on the other.
All transport and material coefficients are recomputed.

In the second quarter step, BDF2 stage, group 2 in shell 20 has energy
density near 7,661 erg cm⁻³. The two sums differ by 5.05 × 10⁻²⁹ erg cm⁻³.

| Quantity (erg/s) | Lower side | Upper side |
|---|---:|---:|
| Atomic line gain | 2.29108308068 × 10⁴¹ | 2.29108319265 × 10⁴¹ |
| Net direct gain | −1.61715 × 10³³ | +9.57980 × 10³³ |
| Gain inferred from storage, fluxes and work | +3.21002 × 10³¹ | +3.21002 × 10³¹ |
| Radiation residual | −1.64925 × 10³³ | +9.54770 × 10³³ |

The residual jumps by 1.120 × 10³⁴ erg/s. The continuous local slope
predicts 1.13 × 10¹⁸ erg/s for this energy difference. The discrepancy
is a numerical effect. It gives no evidence for a burst of physical
heating or for a change to H₂ cooling.

We sampled all changes by one leading spacing in groups 1 and 2,
shells 19–26, produced by a single local continuum correction. The
residual crossed zero in 7 of 24 IR pairs and 15 of 30 optical pairs.
In group 2 the sum of absolute jumps was 5.757 × 10³⁴ erg/s. Subtracting
the atomic change in each pair left 1.598 × 10²⁶ erg/s in absolute
differences. These counts are conditional on the selected corrections.
They measure neither an incidence over the cloud nor a global error.
The experiment isolates the net atomic response, including any
population change. It cannot attribute the jump to a particular
transition or rule out solutions with different gas conditions.

## Would more local corrections help?

Each trial starts from the accepted stage with its original history.
The held H₂ loss is added back to the gas equation. Only groups 1 and
2 in shells with combined energy equations can change. The first
estimate divides the negative radiation residual by the storage plus
absorption slope. The second includes the direct line derivative at
fixed populations. For two passes, reassemble all rows and repeat the
latter estimate. The diagnostic allows the full relative Newton
budget of 10⁻⁶. The largest cumulative relative change was 1.34 × 10⁻¹⁵.
No trial is propagated into another stage or tested as a full coupled
Newton step.

| Steps | Accepted gross residual (erg) | Continuum once (erg) | With lines once (erg) | With lines twice (erg) | Peak gas error after two |
|---:|---:|---:|---:|---:|---:|
| 1 | 1.174 × 10³⁸ | 3.325 × 10³⁷ | 2.888 × 10³⁷ | 1.629 × 10³⁷ | 2.689 × 10⁻⁷ |
| 2 | 3.429 × 10³⁸ | 2.151 × 10³⁸ | 1.944 × 10³⁸ | 1.642 × 10³⁸ | 1.257 × 10⁻⁶ |
| 4 | 7.847 × 10³⁸ | 1.862 × 10³⁸ | 2.017 × 10³⁸ | 1.569 × 10³⁸ | 8.034 × 10⁻⁷ |

The integral sums absolute residuals in all 101 shells and six groups
with TR-BDF2 time weights. The peak gas error uses the absolute gas
residual times the stage duration divided by shell mass times sound
speed squared. The two-half-step trial fails the 10⁻⁶ gas test on its
last stage even with the smaller radiation integral. Keep the gas
guard. A useful reformulation would carry the energy remainder through
the atomic rates and test population sensitivity and detailed balance
before changing the coupled solver. The live runs retain their original
source, checkpoints and tolerances.

The [two-word line calculation](precision/README.md) tests that change
on all 54 pairs and the original 14 stages. With the direct atomic
response included, one local correction passes the gas check throughout.

## Reproduce

From the verification checkout use the parent test's Python environment.

```sh
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/controller/refinement/exchange
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c checksums.sha256)
tar -xJf "$d/../samples.tar.xz" -C "$w" probe/bands.csv
tar -xJf "$d/samples.tar.xz" -C "$w"
PYTHONPATH=scripts:test python3 -B test/check_formation_exchange.py \
    "$w/probe" "$w/out" "$d/../limits.csv" "$w/check"
for x in totals boundaries; do cmp "$d/$x.csv" "$w/check/$x.csv"; done
```

To regenerate the three input tables use the [parent setup](../README.md#reproduce)
through the Julia replay with its own fresh `w`. Run the command below
before the Python check, skipping extraction of this test's archive.

```sh
julia --project="$B" --startup-file=no --compiled-modules=existing -t1 \
  test/formation_exchange.jl "$LIT" "$w/r102" "$w/trial" "$w/out"
```

The check matches all 672 original band samples, the seven whole-grid
step integrals, the floating-point corrections and both sides of all
54 boundaries. In the paired table `n,i,j,k,g` identify step count,
substep, stage, shell and group. `delta` is the energy density difference.
`continuous` uses the original local slope including lines. `left` and
`right` are residuals. `atomic` gives the line gain difference and
`other` the remaining change. These five powers are in erg/s.
