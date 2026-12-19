# What limited the step outside the accretion shock?

In Run 103, H₂ abundance in shell 26 gave the largest timestep
curvature on all five proposals for steps 1790–1792. The shell lay
immediately outside the diagnosed shock, at 11.43–14.80 R☉. Its
temperature at the three accepted endpoints went from 4217 to
4325 K. The shock finder places a boundary at a grid face. The
location of a resolved physical shock within a cell remains uncertain.

| Step | Proposed s | H₂ curvature | Largest outside chemistry | Decision |
|---|---:|---:|---:|---|
| 1790 | 69,279 | 1.346 | 0.830 | retry |
| 1790 | 47,767 | 0.552 | 0.393 | accept |
| 1791 | 57,321 | 1.386 | 0.595 | retry |
| 1791 | 38,954 | 0.587 | 0.275 | accept |
| 1792 | 45,771 | 1.125 | 0.388 | accept |

The other largest term was temperature in the same shell. The
controller targets 1 and accepts through 1.2. These values are
curvatures divided by the configured tolerance 0.0003125.
The check uses log(x + 0.05) for x = 2 n(H₂) / n(H nuclei).
Re-evaluating just the two rejected proposals with an offset of
0.025 gives 0.770 and 1.129. A smaller offset can reduce the
reported curvature because bending of the log coordinate partly
cancels the curvature of x. This sensitivity is a reason to check
the solution with finer steps. We left the estimator unchanged.

## Why can the abundance change so rapidly?

The measured x fell from 0.0533655 to 0.0353465 in 132,493 seconds.
The integrated contributions in abundance units were

| Term | Change |
|---|---:|
| Net local chemistry | −0.53481346 |
| Advection after accounting for the changing shell mass | +0.51808827 |
| Convective mixing | −0.00129457 |
| Nonlinear species residual | +0.00000082 |
| Total | −0.01801895 |

Transport supplied **96.9%** of the amount consumed by net chemistry.
Integrated contributions can exceed the initial inventory as new
material enters. Mixing accounts for about 7.2% of the net decline.
The nonlinear residual is about 0.0045% of the decline. The sum of
absolute remainders in the discrete accounting is below 6 × 10⁻¹⁷.
That check establishes algebraic closure only. The pressure, cooling,
reaction rates and transport still need independent refinement checks.

For each accepted step the audit re-evaluates the actual species
continuity equation at the saved TR and BDF stages. Each equation
advances shell mass times x. The audit subtracts the mass flux
times the abundance at the same stage, retaining the separate mass
residual. It then combines both contributions using the BDF history
of the conserved species. A changed abundance in a fixed Eulerian
shell cannot by itself identify a local reaction rate.

## Reproduce

[All family maxima](errors.csv) · [Controlling terms](winners.csv) ·
[Stage fluxes](chem.csv) · [Abundance balance](balance.csv) ·
[Explorer rows](step_errors.csv)

The estimator trace came from a separate Julia process using the
same package image as Run 103. All three replayed endpoint checkpoints
matched the originals with h5diff. The five rows in step_errors.csv
are derived from this trace. The live run predates native recording.
A separate four-frame packed replay was checked at 375 pixels width,
including the downloaded five-row curvature CSV. Saved TR files are
intermediate stages and cannot be used to continue a calculation.

From the verification checkout, Python 3.11 or later can reproduce
the abundance comparison from the small tables.

```sh
d="docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/curvature"
w=$(mktemp -d)
export PYTHONPATH=scripts:test
(cd "$d" && shasum -a 256 -c checksums.sha256)
python3 -B test/check_shock_h2.py "$d/winners.csv" "$d/chem.csv" "$w/balance.csv"
cmp "$w/balance.csv" "$d/balance.csv"
```

To regenerate the inputs, use Julia 1.12.6, HDF5 command-line tools,
the Run 103 solver checkout at 7c955573 in SOLVER, its existing
package image, the original tables in TABLES and the managed RUN103.

```sh
tar -xJf "$d/../comparison.tar.xz" -C "$w"
export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1
julia --startup-file=no --project="$SOLVER" --compiled-modules=existing -t1 \
    scripts/cloud_error_trace.jl "$TABLES" "$RUN103" "$w/trial/prefix.sha256" \
    "$w/raw" 1790 1791 1792
cmp "$w/raw/errors.csv" "$d/errors.csv"
python3 -B test/check_cloud_error.py "$RUN103" "$w/trial" "$w/raw" > "$w/winners.csv"
cmp "$w/winners.csv" "$d/winners.csv"
python3 -B test/check_cloud_error.py "$RUN103" "$w/trial" "$w/raw" --ledger > "$w/step_errors.csv"
cmp "$w/step_errors.csv" "$d/step_errors.csv"
julia --startup-file=no --project="$SOLVER" --compiled-modules=existing -O2 -t1 \
    test/check_shock_h2.jl "$TABLES" "$RUN103" "$w/trial/prefix.sha256" \
    "$w/raw" "$w/chem.csv" 26 1790 1791 1792
cmp "$w/chem.csv" "$d/chem.csv"
```
