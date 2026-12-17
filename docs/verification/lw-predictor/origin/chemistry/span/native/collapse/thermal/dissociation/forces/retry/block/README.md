# LW accuracy on the stalled Run 76 proposal

[Results](summary.csv) · [Archived probes](block.tar.xz) · [Original failure](../README.md)

The [TR-BDF2 experiment](collocation/README.md) tests a positive
midpoint variable and matches the original solver's physical duration
including its rejected attempts in the work comparison.

The first sphere extends from zero to 0.03 solar radii. All trials
start from the same 100-shell state at step 133. These are separate
replays with the original source, opacity tables, dark matter, inflow,
H₂ line coupling and Newton tolerances. The method changes below are
process-local. Nothing here changes the default solver.

## What failed

Capture the first attempt just after the fourth update of the paired
experiment in the parent study. The largest weighted equation residual
outside LW is 1.49 × 10⁻⁷. Freeze the other variables and evaluate the
100 energy and 101 face flux equations of group 3 together, including
the nonlocal response of the angular sweep. This dense diagnostic
would need further work before it could be used in production.

- The maximum entrywise difference between the fast derivative and
  differentiating the full residual, divided by the absolute row sum,
  is 1.26 × 10⁻¹⁶. Freezing angular factors in the derivative raises
  that difference to 0.0706. All three matrices are ill-conditioned.
- The first full Newton direction would give negative central LW energy.
  Starting from the old checkpoint field instead gives four negative
  trial energies. These directions were discarded.
- Use the original ray sweep as a starting estimate for the endpoint
  or for the average field. In the interior, solve for the sum of the
  new and old energy, leaving storage and the physical midpoint
  unchanged. The outer boundary still acts on endpoint energy.
  Both starts resolve the midpoint equations in five or six updates.
  The largest discrepancy in the reconstructed endpoints is
  2.72 × 10⁻²⁹ erg cm⁻³. Both give **negative endpoint energies in
  shells 3, 4, 5 and 8**. At shell 3 the old field is 4.16 × 10⁻²²
  and the reconstructed endpoint is −2.69 × 10⁻²² erg cm⁻³.

These two roots agree within the solver tolerance for the frozen
material state. They do not prove nonexistence of other roots.
Neither endpoint was supplied to an evolution or used as a restart.

## Equal time comparison

Test the existing first-order backward Euler integrator over the full
435,311,632.0822721 s proposal. Each test re-solves the gas, radiation,
convection and chemistry equations together. Use the ray estimate on the
first solve and the last state on subsequent solves to seed the LW
block. Feed its positive solution to ordinary Newton. After the native
Newton and H₂ checks, measure the next LW correction at fixed gas state.

The additional strict test repeats the restricted solve until the
correction and normalized equations pass 10⁻⁶. Any change then requires
a new full Newton solve and H₂ transfer. The ordinary trials only record
the extra check. All accepted cases meet the native criteria and the
additional scaled energy, flux, thin-face closure and flux-bound checks.
Only the strict trial meets the extra update test at every endpoint.

| Substeps | Additional check | GMRES | H₂ transfers | LW matrices | Largest predicted relative LW update |
| ---: | --- | ---: | ---: | ---: | ---: |
| 1 | measure | 652 | 2 | 6 | 0.00106 |
| 2 | measure | 951 | 4 | 10 | 0.0155 |
| 2 | enforce | 1,659 | 34 | 74 | 9.64 × 10⁻⁷ |
| 4 | measure | 2,256 | 8 | 17 | 0.0151 |

The strict one-step trial exhausted the 25 outer iterations. The
shorter retry used the old field and proposed negative energies in
five shells. The research driver stopped there. Its start counter
counts attempts, so a retry does not repeat the first ray estimate.
This is a failed experiment with no accepted step.

The two half-step solutions differ by at most 8.53 × 10⁻⁷ K and
3.85 × 10⁻¹³ in the fraction of H nuclei in molecules. The maximum
change in this fraction on halving the ordinary timestep is 3.62 × 10⁻⁶
and on halving it again is 1.79 × 10⁻⁶. Clocks agree in both words.
The summary uses the four-step endpoint as its difference reference.
The H₂ fraction changes are consistent with first-order time error
locally. There is no equal-time speed comparison with the original
TR-BDF2 calculation, which advanced only 1/32 of the proposal.

For ordinary half steps, summing the largest endpoint unshielded
dissociation rate times duration gives 1.85 × 10⁻¹⁰. Applying the
same calculation to the absolute next LW energy correction gives
2.23 × 10⁻¹². The conversion uses the actual group width in Hz and
unit shielding. These are endpoint estimates. Rapid illumination
changes, long-term drift, heating and momentum require separate checks.
Retain strict coupled convergence. During dark collapse this evidence
argues against making a supplementary relative LW correction the
limiting test. It does not justify a permanent reduction of accuracy
in the illuminated stellar phase.

## Verify

Follow the parent guide through extracting the original step archive.
Keep `d` pointing to its `issue134` directory. Use Python 3.11+ with
HDF5 tools, from the verification checkout.

```sh
set -eo pipefail
export PYTHONPATH=scripts
here=docs/verification/lw-predictor/origin/chemistry/span/native/collapse/thermal/dissociation/forces/retry/block
(cd "$here" && shasum -a 256 -c archive.sha256)
trial=$(mktemp -d)
tar -xf "$here/block.tar.xz" -C "$trial"
python3 -B test/check_native_lw_block.py "$d/seed" "$trial/block" 4 | cmp - "$here/summary.csv"
```

For new replays follow the parent source-copy and runtime instructions.
Use its Bash array `j` and `LIT`. Each invocation runs in a new process.
The cache is local Julia serialization from the immediately preceding
command. It is excluded from the archive.

```sh
repeat=$(mktemp -d)
"${j[@]}" test/native_lw_block.jl "$d/seed" "$LIT" "$repeat/check"
"${j[@]}" test/native_lw_guess.jl "$LIT" "$repeat/check/scratch.jls" "$repeat/guess"
for n in 1 2 4; do
    "${j[@]}" test/native_lw_be.jl "$d/seed" "$LIT" "$repeat/be$n" "$n"
done
"${j[@]}" test/native_lw_be.jl --refine "$d/seed" "$LIT" "$repeat/recouple2" 2
if "${j[@]}" test/native_lw_be.jl --refine "$d/seed" "$LIT" "$repeat/recouple1" 1 \
     > "$repeat/failure.log" 2>&1; then exit 1; fi
grep 'Unresolved initial LW field' "$repeat/failure.log"
python3 -B test/check_native_lw_block.py "$d/seed" "$repeat" 4 | cmp - "$here/summary.csv"
```
