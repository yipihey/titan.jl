# Work after the surface crossing

[Steps 194–204](before.csv) · [Steps 205–245](results.csv) · [Continuation data](hotter.tar.xz)

The [three-step trace](../retries/README.md) identifies why two
midpoint attempts fail. The public ledgers let us measure a lower
bound across the full interval without instrumenting the live run.
The count uses accepted stages, including all repeated solves inside
them. It excludes the gas solves of discarded attempts.

| Run 92 steps | Gas solves | No H₂ refresh, minimum | Total GMRES | GMRES outside retained stages |
| --- | ---: | ---: | ---: | ---: |
| 194–204 | 154 | 107 | 1799 | 687 |
| 205–245 | 418 | 242 | 4231 | 1684 |

From 204 to 245 the gas advances 31,016 s in 1,181 wall seconds.
There are 211 transfer calculations, 51 cache hits, 13 stage
rejections and zero time accuracy rejections. Integrated absolute
continuum energy residuals are 6.77e37 erg, or 0.115% of the escaping
H₂ energy. In 38 of these 41 steps, group 2 dominates the largest
local budget. At 229, 236 and 243 the largest contribution there
comes from group 4. These measurements describe accepted stages.
They cannot attribute each failed solve to a specific group.

The temperature reaches 20,371 K at 245. The 15 shells outside the
shielding range contain 4.47e-6 of the H₂ inventory. The central
molecular fraction is 0.0472. This interval continues the [same
diagnostic calculation](../README.md), including extrapolation of
the shielding fit.

## Reproduce

Use the [hot interval](../README.md) and its verification environment.

```bash
t=docs/verification/pressure-precision/exchange/surface/heat/work
(cd "$t" && shasum -a 256 -c archive.sha256)
tar -xf "$t/hotter.tar.xz" -C "$work"
cmp "$work/late/ck/ck_000000204.h5" "$work/hotter/ck/ck_000000204.h5"
python3 -B scripts/cloud_hot_core.py "$work/late" --work | cmp - "$t/before.csv"
python3 -B scripts/cloud_hot_core.py "$work/hotter" --work | cmp - "$t/results.csv"
python3 -B test/test_cloud_hot_core.py
```

Regenerate with `python3 -B scripts/cloud_slice.py "$R92" 204 245 "$work/new-hotter" --parent "$P92"`.
