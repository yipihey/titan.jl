# Retrying during dissociation

[Cost and differences](results.csv) · [Temporal refinement](order.csv) · [Replay archive](retry93.tar.xz)

Start from [Run 93](../README.md) step 154 and use the full two-part
clock at 160 as the endpoint. The original six steps advance
10,886,071.67 s. The control reproduces all seven HDF5 states including
the proposals. Every original attempted step is limited by the central
density in the time estimator. At 156 and 159 the first attempts have
normalized errors 1.27478 and 1.22303 above the 1.2 rejection limit.
Over all four tests the largest LW term in this estimator is 2.85 × 10⁻¹⁵.
This measure does not bound Newton work or radiative heating.

The [timescale predictor](../../README.md) caps the next proposal
after each converged step. The first solve agrees exactly with the
control. The final clock shortens only its last attempt, from 1,244,116
to 1,206,724 s. The other two runs divide every original accepted step
in two and four equal parts. Each reaches every original clock exactly.
All runs use the original tolerances, H₂ transfer and radiation model.

| Case | Steps | Retries | GMRES (discarded) | H₂ transfers | Max ΔT/T | Max Δρ/ρ | Max absolute ΔxH₂ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Original | 6 | 2 | 1,518 (411) | 74 | 0.138% | 1.160% | 0.000800 |
| Predict | 6 | 0 | 1,139 (0) | 54 | 0.126% | 1.090% | 0.000719 |
| Half | 12 | 0 | 1,705 (0) | 92 | 0.026% | 0.222% | 0.000149 |
| Quarter | 24 | 0 | 2,581 (0) | 120 | reference | reference | reference |

Differences are maxima over the final radial profiles against the
quarter calculation. At the last clock the maximum absolute temperature
difference drops from 2.691 K (original versus half) to 0.628 K (half
versus quarter). Taking the base-two logarithm of the ratio gives
observed order 2.10. The corresponding values are 2.08 for density,
2.12 for H₂ and 1.96 for LW energy density. The maximum may move
between shells. Across six clocks and eight fields the orders range
from 1.85 to 2.18. This covers only the evolution **from** step 154
at fixed spatial resolution.

The predictor saves 25% of linear iterations here. It also slightly
increases summed absolute energy imbalance divided by absolute boundary
work from 5.54 × 10⁻⁹ to 7.43 × 10⁻⁹. This ratio reaches 1.03 × 10⁻⁷
with quarter steps. Refinement of state variables does not guarantee
smaller closure defects. In the earlier Run 92 test the predictor
increased temperature error. Keep it experimental. Solver seconds
include compilation on the first case. The one-thread process used
3.27 GB peak resident memory.

## Reproduce

Follow the parent setup for J, LIT, work, Python and single-thread
libraries. The first block checks the archive, the second reruns the
four experiments in an isolated process. Compare timing separately.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
d=docs/verification/pressure-precision/growth/acceleration/dissociation/retries
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xkf "$d/retry93.tar.xz" -C "$work"
a="$work/retry93"
python3 -B test/check_cloud_retry_window.py "$a/source" "$a" 154 160 | cmp - "$d/results.csv"
python3 -B test/check_cloud_retry_window.py --order "$a/source" "$a" 154 160 | cmp - "$d/order.csv"
```

```bash
julia --startup-file=no -t1 --compiled-modules=existing --project="$J" \
    test/cloud_retry_window.jl "$a/source" "$LIT" "$work/replay" 154 160 control predict half quarter
python3 -B test/check_cloud_retry_window.py "$a/source" "$work/replay" 154 160 > "$work/check.csv"
cut -d, -f1-9,11- "$work/check.csv" | cmp - <(cut -d, -f1-9,11- "$d/results.csv")
python3 -B test/check_cloud_retry_window.py --order "$a/source" "$work/replay" 154 160 | cmp - "$d/order.csv"
```
