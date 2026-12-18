# Replaying the later Run 98 retries

[Work and ledger](retry.csv) · [Matched states](endpoints.csv) ·
[Group residuals](continuum.csv) · [Direct LW sensitivity](exposure.csv) ·
[Retry archive](retries.tar.xz) · [Correction archive](corrections.tar.xz)

## What reduced the work?

We replayed two independent intervals from Run 98. The first starts at
checkpoint 855 and advances 382.62463594143827 s. The second starts at
858 and advances 344.3621723472944 s. Each starts before a rejected
proposal. The unmodified paths reproduce the four archived endpoints
exactly, including both clocks, controller counts and angular histories.
No results from different paths were joined.

The table sums GMRES iterations including discarded attempts.
Every row ends at the same physical time within each column.
The original controller halves each proposal after a rejection.
The other rows request either the full proposal or a stop at the
halfway clock. Both targets succeed without retries. Thus the comparison
of the original with prescribed halves includes avoided work from
specifying that intermediate time. Only the full proposal tests
whether a method can accept the duration that originally failed.

| Storage and schedule | From 855 | From 858 |
| --- | ---: | ---: |
| Original with retry | 234 | 232 |
| Compensated radiation, full | 50 | 49 |
| Compensated radiation, halves | 68 | 62 |
| Add density remainder, full | 42 | 43 |
| Add density remainder, halves | 65 | 63 |
| Also correct radiation before H₂ refresh, full | 40 | 47 |
| Also correct radiation before H₂ refresh, halves | 63 | 60 |

Keeping small changes in all group energies enables both originally
rejected proposals on its own. The [density option](README.md)
mainly improves mass closure. No tolerances or reactions change.
The comparison uses the original isotope and specific energy arithmetic.
The first control takes 195.35 s including 78.42 s of compilation.
In the second interval the control takes 114.00 s and the compensated
radiation trial takes 29.16 s, with no recorded compilation time in
either. Both start with a fresh line workspace. There are 15 H₂
transfers in the two-step control and six in the full step. A live
process may reuse a previous endpoint. This timing sample covers
selected retries, so it cannot establish the long-term speedup.

At the two prescribed half steps, radiation compensation alone changes
the final temperature relative to the original by at most 5.10e−11 K
and the H₂ fraction by at most 4.45e−15 over both windows. A full
step against the same two halves gives a maximum discrepancy of
0.01546 K and 9.51e−7 in H₂ fraction. All six radiation groups remain
active. The direct LW exposure estimates have the [same shielding
limitations](../../matched.md) as the earlier test. Fifteen shells are
above the fit range and the LW share reaches 14.1% of local radiation
energy. The exposure estimate cannot justify relaxing the LW equations.

## Closure still matters

Temperature agreement can coexist with large residuals in individual
group equations. The peak statistic is the largest across shells of
the integrated absolute group residuals (absolute value before summing
over both stages and all groups), divided by the shell's final total
radiation energy. It measures equation closure on that energy scale.
A value above one does not mean that the actual energy is wrong by
that factor. Stiff exchange can magnify very small field differences.

The first full step with both radiation and density storage has a peak
ratio of 261.17 in shell 4 with group 4 dominant. Repeat the same
experiment with the [extra local correction](../../polish.md) after
the gas check, before evaluating the next line field. Its pressure,
thermal, radiation, Newton and convection checks remain in force.
All 56 extra attempts across the 1, 2 and 4 step cases in the two
intervals are accepted. The peak for this step falls to 0.04338
in shell 15, dominated by group 2. With two steps from 858 the peak
falls from 169.6 to 0.02836 or less. The change in temperature
between corrected and uncorrected solutions at matched step sizes
is at most 3.64e−11 K. See the [first](closure-855/work.csv)
and [second](closure-858/work.csv) correction budgets.

The whole-step energy gap is a separate issue. With two steps
from 858 the sum of absolute imbalances stays near 1.117e35 erg
with or without correction. Using compensated radiation alone for
the same two steps gives 1.385e34 erg. Reducing local radiation
residuals and the mass discrepancy is insufficient to ensure
accurate gas energy increments.

### Time refinement with the correction

The table compares final profiles on each finer grid with the next
coarser grid. Temperature and flux are maximum absolute differences
across all shells or faces. The initial flux at face 32 is about
4.93e8 erg cm⁻² s⁻¹ in both windows.

| Anchor | Steps | ΔT (K) | ΔF₁ (erg cm⁻² s⁻¹) | Face of largest ΔF₁ |
| --- | --- | ---: | ---: | ---: |
| 855 | 1 to 2 | 0.01545 | 94,043 | 33 |
| 855 | 2 to 4 | 0.00406 | 90,495 | 32 |
| 855 | 4 to 8 | 0.00164 | 63,374 | 32 |
| 855 | 8 to 16 | 0.00072 | 22,514 | 31 |
| 858 | 1 to 2 | 0.00992 | 82,584 | 32 |
| 858 | 2 to 4 | 0.00279 | 89,857 | 32 |

The [first face history](closure-855/faces.csv) gives a change at
face 32 of +21,984 with one step and −150,731 with four. The
[second](closure-858/faces.csv) gives +47,386 and −125,055 in the
same units. A few parts in ten thousand of the flux can change the
sign of this derivative. The sign and timescale of inner IR
variability therefore remain open even after improving group closure.

### Resolving the initial flux change

![Changes in outward comoving flux at faces 32 and 33](flux.svg)

The [face histories](fine/faces.csv) from checkpoint 855 show a rapid
drop at face 32 and an increase at face 33. The flux itself stays
outward at both faces. The 8 and 16 step runs finish with changes of
−214,105 and −230,712 erg cm⁻² s⁻¹ at face 32. Their steps last
47.83 and 23.91 s, bracketing the 36.85 s light crossing time of the
shell just outside face 32. The latter is a geometric scale only.
The fine run already shows a drop of 444,810 at its first endpoint.

The [common-time comparisons](fine/profiles.csv) give peak absolute
flux differences across all **shared** endpoints of 94,043, 90,818,
91,377 and 71,313 erg cm⁻² s⁻¹ in order of increasing refinement.
The last peak is at 47.83 s on face 32. The two finest runs agree
more closely at the final clock than during the transient. Their peak
temperature and H₂ fraction differences over all shared endpoints
are 0.000724 K and 5.86e−8 or less. Each run starts with the same
angular history. These tests cannot distinguish a transient inherited
from that history from a physical signal.

All 96 extra corrections on the two finest grids succeeded. The
[sum of absolute step imbalances](fine/work.csv) grows from 1.77e35
to 4.73e35 erg, reaching 6.26e−4 of the escaped line energy. That
normalization gives a scale for the gap. It cannot assign the error
to line transport. The signed gap at 16 steps is +4.29e35 erg.
The group residuals and energy balance need separate convergence
checks before adopting this approach for a continuous run.

## Reproduction

Use the [same environment and solver](README.md#reproduce-the-analysis)
with verification scripts at `498dd5dd` and the archived Run 98 slice
at 852–860. Its provenance covers the
input checkpoints and source excerpts. To regenerate the input from
the original run use `python3 -B scripts/cloud_slice.py RUN98 852 860 DEST`
and copy the `cloud/source` excerpts from the step 706 archive into
`DEST/source`. The checker verifies the hashes against the provenance.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
l=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/density
u=$(mktemp -d)
(cd "$l" && shasum -a 256 -c inputs.sha256)
for name in retries corrections; do tar -xJf "$l/$name.tar.xz" -C "$u"; done
python3 -B test/check_density_retry.py "$u/retry-input" "$u/retries" "$u/check"
for key in retry endpoints continuum exposure; do cmp "$l/$key.csv" "$u/check/$key.csv"; done
for n in 855 858; do
    python3 -B test/check_hot_exchange_grid.py --polish --retry "$n" "$u" "$u/check-$n"
    for key in work radiation exposure profiles faces; do
        cmp "$l/closure-$n/$key.csv" "$u/check-$n/$key.csv"
    done
done
tar -xJf "$l/fine.tar.xz" -C "$u"
python3 -B test/check_hot_exchange_grid.py --polish --retry 855 --fine "$u" "$u/deep"
for key in work radiation exposure profiles faces; do cmp "$l/fine/$key.csv" "$u/deep/$key.csv"; done
python3 -B test/plot_hot_faces.py "$u/deep/faces.csv" | cmp "$l/flux.svg" -
```

For a fresh calculation with D, the one-thread settings, precompiled
image and tables LIT as above, use the following commands. Wall times,
compile times and allocation logs vary. The original two checkpoints
in each control and all absolute time targets are required to match.

```bash
jl=(julia --project="$D" --startup-file=no --compiled-modules=existing -t1)
trial=$(mktemp -d)
cp -R "$u/retry-input" "$trial/"
"${jl[@]}" test/hot_density_retry.jl "$LIT" "$trial/retry-input" "$trial/retries"
python3 -B test/check_density_retry.py "$trial/retry-input" "$trial/retries" "$trial/check"
for n in 855 858; do
    "${jl[@]}" test/trial_hot_polish.jl "$LIT" "$trial/retry-input" "$trial/retries/$n/storage" "$trial/closure-$n"
    python3 -B test/check_hot_exchange_grid.py --polish --retry "$n" "$trial" "$trial/check-$n"
done
for n in 8 16; do
    "${jl[@]}" test/trial_hot_polish.jl "$LIT" "$trial/retry-input" "$trial/retries/855/storage" "$trial/fine-$n" "$n"
done
python3 -B test/check_hot_exchange_grid.py --polish --retry 855 --fine "$trial" "$trial/deep"
```
