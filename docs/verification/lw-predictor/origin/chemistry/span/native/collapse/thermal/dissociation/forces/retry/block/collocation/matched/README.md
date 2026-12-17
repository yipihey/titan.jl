# Independent LW test on Run 84

The [gas energy follow-up](thermal/README.md) traces three premature
Newton exits and repeats the split interval with a shell energy check.

[Energy balances](balances.csv) · [Solution differences](results.csv) · [Archive](run84.tar.xz)

The [100-shell study](../README.md) suggested a positive midpoint
coordinate and a two-moment predictor for the LW band. Repeat the
test on the 86-shell calculation with infrared power matching at
solver revision f3655f905a305c94740e5b13b1698f3f278908e5. This is a
separate experiment beginning at the Run 84 step 104 checkpoint.
No replay state was returned to the live calculation.

## Which checks matter?

The original step failed on the initial proposal and succeeded in
two equal durations of 4,239,082,807.993443 s. Compare both clock
words, including the intermediate checkpoint where available.
All three trials use the same input tables, solver configuration and
initial history. The unchanged criteria include coupled H₂ line
transfer, positivity of physical endpoints, energy and flux balance
in the coupled Newton norm and the timestep estimate.

1. **Full.** The new predictor and midpoint coordinate reach the
   target in one step. The native checks pass. A separate check
   normalizing each LW equation by the sum of absolute derivatives
   in the LW block reports a midpoint flux residual of 4.205 × 10⁻⁶.
   The maximum free-streaming closure defect is 2.103 × 10⁻⁶.
   Both exceed the 10⁻⁶ Newton tolerance. Keep this failed test.
2. **Checked.** When a scaled LW equation or closure fails, or
   the diagnostic correction violates positivity, re-solve the LW
   block to seed a new **coupled** solve with fresh H₂ transfer.
   Require the final diagnostic to pass. The predicate does not
   require a small relative update in a dark field. The first
   re-solve actually increased the flux defect to 0.00363 after
   recoupling. A second re-solve reduced it to 1.698 × 10⁻⁷.
   Such oscillation is a risk when switching between the block
   and coupled systems.
3. **Split.** Use the same checks and both original step sizes.
   Only the midpoint of the second step required recoupling.
   The final molecular fraction moves much closer to the original
   solution, but the first step has a large energy imbalance.

| Case | GMRES | H₂ transfers | LW matrices | Max absolute ΔT (K) | Max absolute Δ molecular fraction |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 3313 | 14 | 0 | 0 | 0 |
| Full, fails additional check | 650 | 5 | 12 | 0.1172 | 5.841 × 10⁻⁵ |
| Checked | 831 | 7 | 36 | 0.0686 | 5.717 × 10⁻⁵ |
| Split | 1133 | 11 | 28 | 0.0234 | 5.775 × 10⁻⁷ |

The maxima compare all 86 shells at the final time. For the split
case the intermediate temperature difference reaches 0.0666 K.
The work totals include retries. The split experiment starts directly
with the accepted timestep, so part of the saving comes from avoiding
the rejected proposal. Step times were 127 s in the running original,
128 s for the failed full trial, 165 s checked and 175 s split.
The latter include cold compilation and extra diagnostic work.
There is no demonstrated wall-clock saving on this second test.
The times are not suitable for ranking steady-state performance.

## Energy closure

Signed errors are measured in erg. Compare them with the work and
flux integrated over each interval, since normalization by the
total stored energy can conceal a dynamically important error.

| Interval | Signed imbalance | Absolute imbalance / absolute flux work |
| --- | ---: | ---: |
| Original 105 | −9.957 × 10³⁶ | 6.17 × 10⁻⁹ |
| Original 106 | −1.646 × 10³⁷ | 1.01 × 10⁻⁸ |
| Full | −4.369 × 10⁴⁰ | 1.35 × 10⁻⁵ |
| Checked | −5.061 × 10³⁷ | 1.56 × 10⁻⁸ |
| Split 105 | −1.727 × 10⁴⁰ | 1.07 × 10⁻⁵ |
| Split 106 | −1.645 × 10³⁷ | 1.01 × 10⁻⁸ |

For the checked step, escaping minus held line energy accounts for
nearly all the signed error. For split 105 the same difference is
only −2.659 × 10³³ erg, and the sum of absolute continuum equation
defects is 1.602 × 10³⁴ erg. The standalone LW test cannot guarantee
a good coupled solution.

## The accepted thermal equations explain the discrepancy

[Shell data](power.csv) · [Stage analysis](gas.csv)

In a fresh process record the actual energy residuals held by the
line solver at both stages. Check that they agree element by element
with a new residual evaluation before the additional LW test. If
a thermalized row includes continuum equations, subtract those rows
first. Weight midpoint residuals by the TR duration times (1+B) and
endpoint residuals by the BDF duration. The column `gas` in the
shell data is this signed energy in erg. The column `ratio` uses
the individual stage duration divided by shell mass times sound speed
squared, matching the thermal scale of the H₂ convergence check.

For split 105 the gas rows contribute −1.72671466 × 10⁴⁰ erg.
After removing signed H₂, continuum and gas defects, the remaining
imbalance is 6.05 × 10³² erg. Shell 45 contributes −2.524 × 10³⁹ erg,
the largest absolute shell discrepancy. The largest relative errors
are in shell 2 at the midpoint and shell 18 at the endpoint, at
6.56 × 10⁻⁵ and 5.56 × 10⁻⁵ respectively. The corresponding maximum
thermal **changes in the line field** are only 3.62 × 10⁻¹¹ and
1.49 × 10⁻¹². Agreement between line transfers and convergence of the
gas equations are separate requirements.

At step 106 the maximum gas residual on this scale is 7.55 × 10⁻¹⁴
or less in both stages. This rapid change makes checking each stage
important. Both independent repeats of the split trial reproduce
its two accepted checkpoints and energy
ledgers. An unchanged global convergence test can admit substantial
local gas residuals when the nonlinear iteration takes a different
path. Test a separate check on the uncombined gas energy equations
at each stage, including the original mesh and a hydrostatic regime.
Do not promote the LW method or loosen a tolerance on the strength
of its iteration counts. The observations do not establish the
behavior under sustained stellar illumination.

## Reproduction

Use the [power matching setup](../../../../../matched/README.md)
for `M`, `LIT`, the single-thread environment and the source archive
with `root/matched/z71`. Use the same Julia 1.12.6 runtime. The
solver tree was identical for Runs 77 and 84. Only that source is
shared. All inputs and state for the comparisons below come from
Run 84. The solver directory stays unchanged.

```sh
set -eo pipefail
export PYTHONPATH=scripts
here=docs/verification/lw-predictor/origin/chemistry/span/native/collapse/thermal/dissociation/forces/retry/block/collocation/matched
(cd "$here" && shasum -a 256 -c archive.sha256)
tmp=$(mktemp -d)
tar -xf "$here/run84.tar.xz" -C "$tmp"
q="$tmp/test105"
(cd "$q/seed" && shasum -a 256 -c ../original.sha256)
python3 -B test/check_native_lw_matched.py "$q" | cmp - "$here/results.csv"
python3 -B test/check_native_lw_matched.py "$q" --balances | cmp - "$here/balances.csv"
python3 -B test/check_native_lw_matched.py "$q" --gas "$here/power.csv" | cmp - "$here/gas.csv"
```

For fresh calculations, run each Julia process separately. The
instrumented replay also requires exact agreement of the raw stage
equations recorded before and after the line refresh.

```sh
out=$(mktemp -d)
cp -R "$q/seed" "$out/seed"
cp "$q/original.sha256" "$out/"
cp -R "$root/matched/z71/source" "$out/seed/source"
j=(julia --startup-file=no --compiled-modules=existing --project="$M" -t1)
"${j[@]}" test/native_lw_matched.jl "$out/seed" "$LIT" "$out/full"
"${j[@]}" test/native_lw_matched.jl --recouple "$out/seed" "$LIT" "$out/checked"
"${j[@]}" test/native_lw_matched.jl --split "$out/seed" "$LIT" "$out/split"
"${j[@]}" test/native_lw_ledger.jl "$out/seed" "$LIT" "$out/ledger"
python3 -B test/check_native_lw_matched.py "$out" | cmp - "$here/results.csv"
python3 -B test/check_native_lw_matched.py "$out" --balances | cmp - "$here/balances.csv"
for i in 105 106; do
    for run in ledger split; do
        h5diff -q "$q/split/ck/ck_000000$i.h5" "$out/$run/ck/ck_000000$i.h5"
    done
done
cmp "$out/ledger/power.csv" "$here/power.csv"
```
