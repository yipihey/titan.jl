# Radiation energy near the candidate surface

[Before the crossing of 10,000 K](prior.csv) · [Hot samples](hot.csv) · [Molecular history](history.csv) · [Pinned states](late.tar.xz)

The [preceding comparison](../README.md) ended at step 193 to stay
within the documented range of Titan's H₂ shielding function. The
solver continues to use that function. The following measurements
describe its numerical trajectory outside that range.

## Shielding

At 193 all 101 gas temperatures are between 10 and 10,000 K. At
194 the innermost gas reaches 11,085 K. Thirteen shells lie outside
the range. By 204 there are fifteen, containing 3.70e-6 of the
cloud's H₂ molecules. Inside the first shell 5.00% of hydrogen
nuclei are still molecular. A small fraction of the cloud inventory
cannot establish the accuracy of the local cooling or heating.

Inventory sums use exact checkpoint fields and spherical shell
volumes. The explorer shows the corresponding count derived from
the Float32 log temperature. Exact log values of 1 or 4 in that
format are ambiguous. The count excludes those and missing values.
The [browser checks](mobile.jsonl) compare 11 counts with the
checkpoints and two exported radial profiles with the temperatures
at each of two screen widths.

## Local and global energy

In every accepted TR-BDF2 step, the solver records radiation energy
row residuals in erg s⁻¹ at both stages. Multiply by the two time
weights and sum magnitudes across stages and groups before any
cancellation. The largest such sum divided by the total radiation
energy stored in that shell at the endpoint first exceeds unity
in this interval at step 192. Group 2 (0.7551–11.2 eV) is the
largest contributor at the peak shell in steps 186–204.

| Step | Shell | Local ratio | Linear spacing / local residual | Linear spacing / stored energy |
| --- | ---: | ---: | ---: | ---: |
| 191 | 2 | 0.266 | 0.650% | 0.00173 |
| 192 | 1 | 1.083 | 0.637% | 0.00690 |
| 193 | 3 | 6.072 | 0.925% | 0.0562 |
| 196 | 4 | 27.81 | 0.922% | 0.257 |
| 203 | 2 | 19.32 | 1.10% | 0.213 |
| 204 | 4 | 14.97 | 1.78% | 0.267 |

[Earlier product measurements](initial.csv) · [Later product measurements](final.csv) · [All groups except IR](spacing.tar.xz)

Linear spacing is the sensitivity of the endpoint absorption term to
one Float64 spacing in the group energy density. It is c κ times
the spacing, shell mass and final quadrature weight. The actual
rounded product can jump or remain unchanged. At 203 going down
one energy value leaves the product unchanged while going up one
value changes the integrated absorption by 3.74e30 erg. One endpoint
spacing is too small to account for the whole recorded residual.
This test cannot isolate effects of rounding in the other terms
or in the first stage. A large integrated residual compared with
instantaneous storage need not imply a large relative error in the
radiation field in stiff gas.

The 11 accepted steps after 193 span 68,004 s. They use 1,799 GMRES
iterations, including 687 outside the retained stage solves, and
69 H₂ transfers. Four Newton and two time error rejections are
recorded. The signed sum of continuum residuals is −3.02e35 erg.
The sum of their magnitudes is 8.86e36 erg, or 6.87e-5 of escaping
H₂ line energy. The sum of absolute global energy imbalances is
3.64e35 erg. The H₂ energy gives a scale only. Neither figure
bounds errors in the selected surface or individual groups.

The [retry trace](retries/README.md) separates individual Newton
convergence from the subsequent gas check. Two complete midpoint
attempts spent their entire budget on that check.
The [longer interval](work/README.md) tracks repeated gas solves
and the distribution of work through step 245.

## Reproduce

Use the [previous archive](../README.md) with its environment and
`$work/surface`. The two copies of checkpoint 193 match byte for byte.

```bash
heat=docs/verification/pressure-precision/exchange/surface/heat
(cd "$heat" && shasum -a 256 -c archive.sha256)
tar -xf "$heat/late.tar.xz" -C "$work"
tar -xf "$heat/spacing.tar.xz" -C "$work"
s="$work/surface"
z="$work/late"
cmp "$s/ck/ck_000000193.h5" "$z/ck/ck_000000193.h5"
python3 -B scripts/cloud_molecular_history.py "$z" "$z/pin" | cmp - "$heat/history.csv"
python3 -B scripts/cloud_hot_core.py "$s" | cmp - "$heat/prior.csv"
python3 -B scripts/cloud_hot_core.py "$z" | cmp - "$heat/hot.csv"
python3 -B test/check_absorption_spacing.py "$work/spacing/crossing.csv" "$s/pin" | cmp - "$heat/initial.csv"
python3 -B test/check_absorption_spacing.py "$work/spacing/late.csv" "$z/pin" | cmp - "$heat/final.csv"
python3 -B test/test_cloud_hot_core.py
```

To repeat the absorption calculations, use fresh output paths.

```bash
for name in crossing late; do
    if [[ $name == crossing ]]; then r="$s"; lo=186; hi=193; else r="$z"; lo=194; hi=204; fi
    julia --startup-file=no -t1 --compiled-modules=existing --project="$C" -O1 \
        scripts/cloud_absorption_spacing.jl "$LIT" "$r" "$r/pin/prefix.sha256" "$work/$name.csv" "$lo" "$hi"
    cmp "$work/$name.csv" "$work/spacing/$name.csv"
done
node test/explorer_lw_range.cjs "$URL?run=run92&view=lw-range&step=194" "$heat/hot.csv"
```

The live explorer test requires Run 92 including steps 193–204
and Playwright with Chrome. Regenerate the slice with
`python3 -B scripts/cloud_slice.py "$R92" 193 204 "$work/new" --parent "$P92"`.
