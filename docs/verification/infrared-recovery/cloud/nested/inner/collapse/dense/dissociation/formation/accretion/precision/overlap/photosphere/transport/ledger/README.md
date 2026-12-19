# Energy balance at the accretion shock

At the same physical time and on the same grid, the sum of absolute
energy imbalances rose as we refined the last two time intervals
in the [step 1948 test](../README.md). Gas and radiation residuals
partly cancel within each shell. Summing them there first localizes
most of the remaining signed imbalance to cold gas far outside the shock.

| Substeps | Signed imbalance (erg) | Gas + radiation in shells 91–101 (erg) | Escaped − held H₂ (erg) | Largest net shell |
|---:|---:|---:|---:|---:|
| 1 | 3.871e34 | 2.089e34 | 1.806e34 | 101 |
| 2 | 2.644e34 | 1.673e34 | 4.690e33 | 100 |
| 4 | 9.751e34 | 8.424e34 | 1.231e33 | 101 |
| 8 | 2.827e35 | 2.664e35 | 3.247e32 | 99 |

The outer region is the last tenth by shell count, rounded up. It
contains 94% of the signed eight-step imbalance. Shells 98–101 alone
contribute 80%. All 88 outer temperatures changed. In 84 samples the
adjacent floating-point temperatures on either side of the accepted
temperature gave the same stored gas energy. The gas has a large
negative energy per gram on the adopted atomic reference. Subtracting
a fixed reference improves the summed energy spacing by a factor of
128 in these shells. Corrections of opposite sign cancel. Recomputing
storage alone changes the signed imbalance by only 0.65% over eight
substeps.

[The partition](partition.csv) integrates the actual accepted stage
rows with TR-BDF2 weights. The sum of gas, radiation, their two storage
corrections, momentum, gravity, line and remainder gives the signed
imbalance. The compatible gravity term already includes the quadratic
time correction. The remainder is unassigned, +2.23e32 erg at eight
substeps. The net and regional columns are subtotals. All energy
quantities are in erg. The spacing columns sum one spacing of specific
energy times shell mass. The tangent spread sums the absolute difference
between endpoint linearizations of the gas energy change.

## Matched experiment

We ran a separate eight-substep trajectory using two algebraic changes
together. The first evaluates gas energy about a constant specific
energy C = −χ_H X_primordial / m_H. It retains C times the continuity
residual during Newton iterations and restores the original energy
for error weighting. The second writes each conservative isotope
equation in differences relative to the old abundance, retaining the
old abundance times the continuity residual. It also evaluates the BDF
history in differences. Neither operation freezes composition. Each
uses the original rates, solver tolerances and inflow.

| Over 245594.90333677173 s | Original | Paired experiment |
|---|---:|---:|
| Absolute imbalance summed over steps, original Float64 evaluator (erg) | 2.869e35 | 1.826e35 |
| Same sum with higher precision gas storage (erg) | 2.846e35 | 3.360e33 |
| Higher precision sum / absolute flux work | 5.017e−7 | 5.924e−9 |
| Peak absolute isotope abundance change from initial | 1.221e−15 | 6.270e−30 |
| Newton iterations / GMRES iterations / H₂ transfers | 64 / 398 / 41 | 64 / 396 / 41 |

The higher precision comparison gives an **84.7-fold** improvement.
We independently reevaluated both trajectories with the original
solver. Its Float64 storage calculation masks much of this difference.
The [summary](summary.csv) distinguishes that evaluation (`native`)
from the solver's own balance restored to the original energy zero
(`original`) and the higher precision check (`wide`). The restoration
adds C times the difference between stored and incoming mass. The
suffix `_abs` sums magnitudes per step. Both relative errors use flux
work in the original convention. Mass is in g.

The gas check recomputes species densities and the equation of state
at 128 and 192 bits, keeping the atomic solution and heavy-ion terms
from the original evaluation. The storage corrections agree at the
reported precision. This is a check of gas storage only. The sensitivity
to replacing isotope abundances with their initial values at fixed
other state amounts to +2.277e35 erg in the original eight substeps.
This includes any physical evolution and is never subtracted from the
balance. The combined experiment cannot assign the improvement to one
change alone.

Across both stages of all eight steps the [maximum differences](maxima.csv)
were 2.62e−10 K in temperature and 1.53e−14 in the H₂ fraction. The
relative column takes the largest ratio of the maximum absolute
difference to that stage's maximum absolute reference value wherever
the denominator is nonzero. The stage and index refer to the absolute
peak. Neither trajectory retried. The paired experiment still has a
local group 3 residual of 4.99e−4. [Compensated line powers](../lw/README.md)
address that separate issue. These tests cover one interval before
significant burning. They do not validate isotope transport across a
burning front, a combined production change or a long continuation.
Keep the experimental checkpoints out of the live sequence.

## Reproduction

Use the [parent procedure](../README.md) and its exact solver checkout
(`D`), H₂ tables (`LIT`), environment, verified input and held stages
(`w`). Each Julia invocation is a separate process. The pinned
experiment installs methods in memory only. The last invocation checks
the accepted states with the original solver.

```sh
p="$d/ledger"
(cd "$p" && shasum -a 256 -c checksums.sha256)
run_ledger_julia() {
    julia --startup-file=no --compiled-modules=existing --project="$D" -O2 -t1 "$@"
}
run_ledger_julia test/shock_ledger.jl "$LIT" "$w/input" "$w/held" "$w/terms" 1 2 4 8
run_ledger_julia test/shock_reference.jl "$LIT" "$w/input" "$w/held" "$w/reference.csv" 1 2 4 8
run_ledger_julia test/shock_storage.jl "$LIT" "$w/input" "$w/held" "$w/wide" 1 2 4 8
run_ledger_julia test/formation_split.jl "$LIT" "$w/input" "$w/paired" 1947 1948 8
run_ledger_julia - "$LIT" "$w/input" "$w" "$w/probe" <<'JL'
include("test/measure_formation_split.jl")
define_reference()
Base.invokelatest(measure_split,ARGS...,["paired"];first_step=1947,last_step=1948,first_outer=91)
JL
python3 -B test/check_shock_ledger.py "$w" "$w/rebuilt"
for file in "$p"/*.csv; do cmp "$file" "$w/rebuilt/$(basename "$file")"; done
```

The local archive `ledger-1948.tar.xz` contains the new stages,
measurements, logs and full analysis, 3,411,636 bytes. SHA-256 is
`fb847b09f7b46ecc1edf7afffa47d063bbc807f0fa742b42599d110ff82a4b1b`.
Extract it alongside `input` and `held` from the parent archive. Run
the Python command above with a fresh output path. All files matched
the originals after extraction and the regenerated analysis matched
byte for byte.
