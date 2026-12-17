# Coupled test with a one-segment radiation history

[Trial checkpoints](shape.tar.xz) · [Solver work](refined.csv) · [Profiles](fields.csv) · [Orders](order.csv) · [Face 33](angles.csv) · [Peak face](peak.csv)

From Run 93 step 194, use the exchange candidate at
`2054d8d70e367c8b9e58eea68afe8d6aa780eb51`. Replace only its IR sweep
in a separate Julia process, with the same single-segment history
as the [prescribed test](../README.md). Keep the boundary bath, lab
power matching, pressure work, angular history update, line coupling,
gas checks and controller. Start each subdivision from the same
checkpoint and land on both original clocks exactly. The original
and full rows in the two angle tables are the unchanged controls.
The other three rows per shell use the new sweep.

## Result

Compare successive endpoint profiles using the maximum absolute
change of IR flux over **all** faces in erg cm⁻² s⁻¹. Physical face
zero is the origin. The field comparison file numbers entries from
one, so subtract one from its flux index.

| Equal steps compared | [Original history](../../nested/fields.csv) | One segment | Face of new peak |
| --- | ---: | ---: | ---: |
| 2 and 4 | 169998 | 29231 | 32 |
| 4 and 8 | 351679 | 50137 | 32 |

At face 33, the original peak, the inward shell 33 energy changes
by −1.15 × 10⁻⁶ then −1.54 × 10⁻⁶ erg cm⁻³. The original changes
were +3.40 × 10⁻⁵ then +6.79 × 10⁻⁵. All directional means at the
shared final time are nonnegative. The largest discrepancies of scalar energy
and the independently integrated angular means at faces 32 and 33
are below 4 × 10⁻¹⁵ relative.

The new flux differences are smaller but **still grow** with temporal
refinement. Meanwhile the maximum changes in temperature, H₂ fraction
and IR energy show orders 1.99, 2.02 and 1.99 over this interval.
None of these estimates establishes flux convergence.

All 14 steps passed without retries. GMRES counts of 109, 204 and 353
compare to 120, 194 and 343 on the same grids with constant history.
Line transfers were unchanged. The maximum LW contribution to the
time error test was 5.26 × 10⁻⁸ rounded up. The eight-step absolute
energy imbalance divided by absolute boundary work was 9.80 × 10⁻⁶.
The sum of absolute integrated radiation residuals was 4.79 × 10³⁶ erg,
above the original 4.41 × 10³⁶. This remains an offline investigation.
The steady solution by itself is insufficient for choosing a method.

## Reproduction

Follow the [exchange setup](../../README.md), including the original
proposed195 and brackets archives, the X candidate and one thread.
Use a new output directory. Repeated wall times will differ.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/pressure-precision/growth/acceleration/dissociation/newton/spacing/infrared/coupled
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/shape.tar.xz" -C "$work"
s="$work/proposed195"
julia --startup-file=no -t1 --compiled-modules=existing --project="$X" \
    test/exchange_ir_window.jl shape "$s/window" "$LIT" "$work/fresh-shape"
for t in "$work/shape" "$work/fresh-shape"; do
    for mode in fields order; do
        python3 -B test/check_exchange_trial.py "$mode" "$s/window" "$t" | cmp - "$d/$mode.csv"
    done
    python3 -B test/check_exchange_trial.py refined "$s/window" "$t" | cut -d, -f1-9,11- | \
        cmp - <(cut -d, -f1-9,11- "$d/refined.csv")
    python3 -B test/check_exchange_history.py --face 33 "$work/brackets/control" "$s" "$t" | cmp - "$d/angles.csv"
    python3 -B test/check_exchange_history.py "$work/brackets/control" "$s" "$t" | cmp - "$d/peak.csv"
done
```
