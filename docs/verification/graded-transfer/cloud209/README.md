# Run 108 H₂ quadrature and transfer cost

## Run provenance and restart

The [checkpoint manifest](through528.sha256) pins the input and all
529 checkpoint files through the wall stop at step 528. The solver
682e39d6 resumed with the same configuration and accepted its stored
48,816.41482072522 s proposal at step 529 without a rejection.
The first post-restart measurement includes process warmup and an
additional transfer. Exclude it from steady-state speed estimates.
The external memory log and phone replay retained every sample from
399 through 529. The saved history prefix was checked again after
resumption. This verifies continuity of the stored record. It does
not test equality against an uninterrupted calculation past 528.

```sh
python3 -B scripts/cloud_prefix.py "$run108" 528 "$fresh_record" --extend
cmp "$fresh_record/prefix.sha256" docs/verification/graded-transfer/cloud209/through528.sha256
python3 -B scripts/cloud_prefix.py "$run108" 528 "$fresh_record"
```

## Frozen snapshots

These are stationary transfer replays at fixed gas state on the original
209 shells. They do not advance the coupled calculation. Run 108 continues
with one angular annulus per shell and two samples per narrowest thermal
width. Project aae10932 reproduced the saved 682e39d6 populations bit for
bit at that setting for all three snapshots. Each ALI solve uses the
same 231 transitions, collision data, velocity field, continuum and
population tolerance (10⁻¹²). The largest absolute energy closure gap
across 27 solves was 5.52 × 10⁻¹⁴.

## Changing angular and frequency sampling

In the table, a denotes annuli per shell and f denotes frequency samples
per narrowest width. Values are the sum of absolute changes in H₂ gas
loss across shells divided by the sum of absolute reference losses.
The reference uses a=4 and f=4. It is the finest tested grid. Spatial
discretization and the error of this reference remain open questions.

The density proxy is ρ_c/m_H. Multiply by X = 0.75 before taking the
logarithm to obtain the log hydrogen nuclei density.

| Step | log₁₀(ρ_c/m_H) (cm⁻³) | a=1 f=2 | a=2 f=1 | Seconds per transfer, respectively |
|---|---:|---:|---:|---:|
| 164 | 6.027 | 5.11e−9 | 2.47e−9 | 4.06 / 3.66 |
| 350 | 12.016 | 3.35e−3 | 9.07e−4 | 6.37 / 7.00 |
| 449 | 15.434 | 3.35e−3 | 1.01e−3 | 9.20 / 9.34 |

Twice the angular sampling helped integrated gas cooling at similar cost.
But frequency coarsening affects the central shell at step 449. At a=1,
the largest fractional gas change relative to f=4 is in shell 1 for both
f=1 (2.99e−4) and f=2 (1.35e−7). The reference loss there is 7.68e19
erg/s. The f=1 escaping luminosity differs by only 5.48e−9 fractionally,
and takes 4.59 seconds. The small integrated change alone cannot justify
a lower resolution for thermal evolution. Keep the production grid
pending coupled refinement and testing in later regimes. Timings are
single measurements, including any first-call compilation.

In shells.csv, gas_loss is the signed H₂ gas loss and continuum is the
signed continuum absorption of line excess, both in erg/s per shell.
loss integrates their volumetric difference. The continuum and escape
terms must both be included to check this transfer balance. This test
alone cannot exclude double counting elsewhere in the radiation solver.

In contrast.csv the reference replaces the named axis with 4 or both
axes with 4. max_shell is the one-based index of the largest absolute
difference. frac_shell maximizes the absolute change divided by the
larger absolute value of the pair (zero for two zeros). sign_changes
counts strict heating to cooling reversals in either direction. No such
reversals occurred here. The full transfer and checkpoint records are
in transfer.csv. To reproduce from the audit checkout with Julia 1.12.6,
use the original Manifest and tables and a fresh output directory.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 scripts/graded_transfer.jl "$tables" "$run108" "$out" --quadrature 164 350 449
python3 -B scripts/graded_quadrature.py "$out" > "$out/contrast.csv"
```

## Two rejected implementation changes

At step 449 the three population sweeps visited more than a billion
bins on wholly thin profiles. bins.csv separates population and final
diagnostic work. The instrumented source records the profile mode,
then classifies total bin depth by the unit rounding bound, the thin
series boundary, and depths 38 and 746. The last two are descriptive
bin edges. Wings see continuum alone and were counted separately.

Both experimental loops retained summation order and matched every bit
in all nine arrays listed in fields.csv and the ALI iteration results.
In four alternating pairs after warmup, computing separate temporary
arrays for the independent terms added 2.4% and 3.7% at steps 399 and
449. Processing two bins per iteration added 17.9% and 12.3%. Neither
change was adopted. In scratch.csv and paired.csv the experiment is
base_s and the unchanged aae10932 solver is trial_s.

For each variant use a new directory and the corresponding patch
(thin488 for scratch, pair489 for paired). All patches are offline only.

```sh
mkdir -p "$variant/src"
cp -R "$solver/src/kinetics" "$variant/src/"
f=src/kinetics/H2Formal.jl
patch -s "$variant/$f" < "$patchfile"
julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 scripts/compare_h2_sweeps.jl "$variant" "$tables" "$results" 4 "$run108" 449 "$run108" 399
```

For modes487 use one measured pair at 449 only and inspect
`Reference.H2Lines.counts .÷ 2` after main in the same process
(the warmup also counts). Exclude Run 107 steps 909–911 from timing
comparisons because that worker yielded its core for these trials.
