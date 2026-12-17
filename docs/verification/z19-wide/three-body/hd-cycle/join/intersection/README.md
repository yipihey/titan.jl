# Neutral HD formation at the later intersection

The [matched crossing and refinement](results/README.md) isolate
the rate switch in the Run 95 solver and check restart, conservation,
and the original controller proposal on the experimental branch.

[Rate balance](rates.csv) · [LW analysis](lw.md) · [Original discontinuity](../README.md)

The experimental solver commit `6607545c565d626c57a2536a90d3b4e5048c1388`
branches from `5e6046298d7b60e85b9d2466c9f4f2c6ae90726e`. It retains
the two fits in [Glover & Abel 2008, Table A1](https://arxiv.org/pdf/0803.1768#page=26)
for H₂ + D → HD + H and changes their switch. The two intersections
within the measured interval are near 1,167.48 and 1,862.61 K.
The higher temperature makes the interval of change smaller. Only
1,862.606660650243 < T ≤ 2,000 K changes. The continuous coefficient
has a kink. The logarithmic slope drops from 3.522 to 2.796 and the
derivative at the join uses the polynomial. No physical smoothing
width, rate factor, solver tolerance or age switch is introduced.

## Independent checks

The [NIST shock tube fit](https://kinetics.nist.gov/kinetics/Detail?id=2004MIC%2FSU432-437%3A1)
covers 1,166–2,112 K. The test in `test/test_hd_rate.jl` checks
the high precision intersection and the native coefficient and
derivative on both sides, including adjacent floats. Six tabulated
points test consistency with the rounded experimental fit. These
points are calculated from the same formula.

At 2,000 K the independent quantum result in
[Mielke et al. 2003, Table II](https://doi.org/10.1103/PhysRevLett.91.063201)
is 2.45 × 10⁻¹¹ cm³/s. The original polynomial gives 2.4962 × 10⁻¹¹
(+1.89%) and the Arrhenius fit 2.3462 × 10⁻¹¹ (−4.24%).
The polynomial is closer here. The reported 11% scatter of the
shock tube measurements about the fit in Table I describes experimental
scatter. It cannot serve as a numerical tolerance. The proposed switch
addresses the discontinuity. Its physical superiority remains unproven.

The inverse coefficient is unchanged. Compare the forward/reverse
ratio in the dilute thermal limit with [Zúñiga et al. partition
functions](https://doi.org/10.1021/acs.jpca.1c06468.s002), using the
[existing binding energies and spin weights](../../coupled/README.md).
At 2,000 K the independent ratio is 2.1733, the old ratio 4.1706 and
the revised ratio 3.9201. The revised value remains 80.4% high.
This is a consistency test of the rates. It does not imply an 80%
error in the evolving HD abundance. Keep the experiment separate
from the production lineage.

## Reproduction

Use Julia 1.12.6, Python 3.11+ and HDF5 tools. Run from the verification
checkout. Set X to the experimental solver checkout and LIT to the
same verified H₂ tables as Run 95. The pinned archive includes 30
consecutive complete checkpoints, the input files and the corresponding
slices of the ledgers. Its last time is the comparison target. A
second target extends the replay by the duration of original step 436.

```sh
p=docs/verification/z19-wide/three-body/hd-cycle/join/intersection
export PYTHONPATH=test:scripts
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1
tmp=$(mktemp -d)
(cd "$p" && shasum -a 256 -c steps.sha256)
tar -xJf "$p/steps.tar.xz" -C "$tmp"
curl -fLsS https://ndownloader.figshare.com/files/31003666 -o "$tmp/data.zip"
python3 -B test/hd_join_balance.py "$tmp/data.zip" > "$tmp/rates.csv"
cmp "$p/rates.csv" "$tmp/rates.csv"
julia --startup-file=no --project="$X" -t1 "$X/test/test_hd_rate.jl"
julia --startup-file=no --project="$X" -t1 test/hd_crossing.jl "$LIT" "$tmp/steps" "$tmp/cross"
python3 -B test/check_hd_crossing.py "$tmp/steps" "$tmp/cross" "$tmp/check"
```

Differences against the archived Run 95 also include the experimental
solver's continuum exchange arithmetic and separate gas correction,
and potentially a different timestep history. Attribute the evidence
for a rate discontinuity to the [controlled perturbation](../README.md).
