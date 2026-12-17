# Why the molecular fraction turns twice during collapse

[Run 96 centre](core.csv) · [Work and energy](work.csv) · [JANAF inputs](janaf.csv) · [Thermal comparison](thermal.csv) · [Coupled trials](response.csv) · [Shell differences](profiles.csv) · [Replay archive](cases.tar.xz)

The central H₂ fraction follows the competition between compression
and dissociation in steps 439–496. All 57 changes have the sign
predicted by the neutral equilibrium ratio. The bound levels in the
current equation of state introduce a larger uncertainty in the
central temperature than time refinement in a one-step test.

## Continuous record

Step 439 matches the [previous segment](../README.md) by checkpoint,
configuration, boundary and provenance digests. Run 96 uses the 258
Dunham levels throughout. The 57 steps span 44,066,853 s with no
rejections, 707 Newton updates, 6,651 GMRES iterations and 319 formal
line transfers. The sum of absolute energy imbalances divided by
absolute escaped H₂ energy is 1.60 × 10⁻⁷. The live explorer has
been checked against the HDF5 checkpoints through step 517.

Let N = n(H) + 2 n(H₂), the density of hydrogen nuclei available
to this pair. Hold the temperature, other species and the nonideal
chemical potential correction fixed at each saved central state.
The neutral equilibrium constant K = n(H)²/n(H₂) has units cm⁻³.
Solving the quadratic gives n(H) = 2 N / [1 + √(1 + 8 N/K)].
The molecular fraction in the neutral pool depends only on K/N.
For comparison with the solver, x(H₂) below uses all H nuclei
including those in HD and ions as its denominator.

| Step | T in K | N in cm⁻³ | K/N | x(H₂) | Neutral root |
|---:|---:|---:|---:|---:|---:|
| 439 | 2,017.7 | 9.646 × 10¹⁴ | 0.01250 | 0.9239920 | 0.9239927 |
| 449 | 2,095.9 | 2.218 × 10¹⁵ | 0.01437 | 0.9187342 | 0.9187354 |
| 471 | 2,218.8 | 1.370 × 10¹⁶ | 0.00932 | 0.9340114 | 0.9340123 |
| 496 | 2,630.2 | 1.229 × 10¹⁷ | 0.04195 | 0.8652517 | 0.8652538 |

From 449 to 471, N rises 6.18-fold while K rises 4.01-fold.
Compression favors the molecule. From 471 to 496, K rises 40.36-fold
while N rises 8.96-fold. Over all 58 endpoints the largest absolute
departure from the root is 2.14 × 10⁻⁶ or less. The instantaneous
neutral relaxation estimate drops from 866 s to 0.0272 s. It includes
the changing collider density along the neutral reaction, with K held
fixed. This estimate excludes thermal response, transport and the
other reactions. It cannot resolve a transient inside a saved step.

A small departure from equilibrium can still give a large reaction
current. At step 496 the signed neutral rate is +4.8171 × 10¹²
molecules cm⁻³ s⁻¹ and exchange with HD consumes 4.8184 × 10¹².
The total H₂ chemical rate is −1.3229 × 10⁹. The [HD balance
problem](../balance/README.md) remains. Near cancellation makes the
neutral term alone a poor indicator of the sign of the net rate.

## Thermochemical benchmark

Use the NIST–JANAF [H](https://janaf.nist.gov/tables/H-001.html)
and [H₂](https://janaf.nist.gov/tables/H-050.html) tables at
100 K intervals from 1,800 through 5,000 K. H and G in the input
are atomic formation quantities in kJ/mol. Heat capacities are in
J/(mol K). The pressure is 0.1 MPa. For H₂ ⇌ 2H the molecular
formation entries are zero and the atomic coefficient is two.

* K = [p°/(kT)] exp[−2 ΔfG°(H)/(RT)] with p° = 10⁶ dyn/cm².
  Check the exponent independently against twice the atomic formation
  log, allowing for the printed precision of both columns.
* ΔrH° = RT [1 + d ln K / d ln T]. The one converts the number
  density convention to the pressure convention.
* Cp(H₂) = R [5/2 + Var(E)/(kT)²]. The solver supplies the
  temperature derivative of mean excitation. An independent
  Boltzmann sum checks the derivative and both partition functions.

The RACPPK trial uses all 302 bound levels in the pinned ExoMol
file underlying the line data. The transport calculation retains
its selected levels and transitions. Only the thermodynamic spectrum
changes. Both cases retain Titan's ground binding energy and atomic
spin weights. The following are signed differences relative to JANAF.

| T | Spectrum | K | Dissociation enthalpy | Molecular Cp |
|---:|---|---:|---:|---:|
| 2,600 K | Dunham | −0.6174% | −0.08076% | +1.520% |
| 2,600 K | RACPPK | +0.0323% | −0.00142% | −0.0116% |
| 4,000 K | Dunham | −2.001% | −0.3731% | +3.094% |
| 4,000 K | RACPPK | +0.0380% | +0.00624% | −0.1839% |

The largest absolute discrepancies over the 33 samples with RACPPK
are 0.093% in K, 0.045% in dissociation enthalpy and 0.789% in Cp.
These are comparisons in the dilute limit. Dense gas corrections,
line populations and the absolute rate of association require
separate validation.

## Coupled sensitivity at step 496

Each process loads the same intact checkpoint 495 and covers
197,567.80679596795 s. The control with one step matches the entire
saved endpoint. All six paths meet the target clocks without a retry.
Quarter targets are computed from the initial clock. Rounding the
three-quarter offset shifts the last two durations by opposite units
in the last place. The checker requires the exact offset differences
and both clock words. No tolerance is used for time matching.

| Substeps | Native centre K | RACPPK centre K | Δx(H₂) at centre | GMRES native / RACPPK |
|---:|---:|---:|---:|---:|
| 1 | 2630.15719 | 2629.41643 | −0.00006854 | 138 / 148 |
| 2 | 2630.14255 | 2629.40181 | −0.00006854 | 294 / 284 |
| 4 | 2630.13886 | 2629.39813 | −0.00006854 | 404 / 442 |

At four substeps the maximum temperature shift is −0.74073 K
at the centre. The largest change between two and four substeps
is below 0.00386 K in either calculation. The absolute step energy
imbalances summed over each trial are below 4.37 × 10⁻⁷ of escaped
line energy. Each ledger uses its own equation of state throughout.

The trial changes the vectors once in an isolated Julia process
before using any cached thermodynamics. Both chemistry and gas
energy see the new levels. HD also shares the H₂ excitation model.
At fixed input temperature and abundances, the central excitation
energy density changes by −299.33 erg cm⁻³ at step 495. The trial
therefore measures the response to different thermodynamics at
identical primitive inputs. It cannot estimate an accumulated bias
since redshift 19. The substeps are much longer than neutral relaxation.
No claim is made about the fast initial adjustment.

The [managed spectrum test](managed.md) now verifies both choices
against these trials with explicit checkpoint configuration.
Use the full spectrum for a future comparison from initialization,
with explicit input identity, restart checks and no mid-run changes.
These trial checkpoints depend on the process-local level choice
which is absent from the solver configuration. Never use them for
continuation.

## Reproduce

Use Python 3.11+, HDF5 command line tools and the verification checkout.
Set LIT to the original line and CIA directory. The [level manifest](../../../../../../../../../h2/tables.toml)
pins the external spectrum.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/z19-wide/three-body/hd-cycle/join/intersection/results/start/continuous/dissociation
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
(cd "$p/.." && grep ' r96.tar.xz$' inputs.sha256 | shasum -a 256 -c -)
mkdir "$w/prior"
tar -xJf "$p/../r96.tar.xz" -C "$w/prior"
tar -xJf "$p/cases.tar.xz" -C "$w"
old=docs/verification/continuum/gain/coupled/long/chemistry/dissociation
python3 -B test/check_h2_levels.py "$w" "$w/prior/r96" "$LIT" "$p/janaf.csv" "$old/dunham.csv" "$w/check"
for f in work thermal core profiles response; do cmp "$w/check/$f.csv" "$p/$f.csv"; done
python3 -B -m unittest test_h2_levels
```

To regenerate with Julia 1.12.6, set X to precompiled solver
`6607545c565d626c57a2536a90d3b4e5048c1388`. For original extraction
use `python3 -B scripts/cloud_slice.py "$RUN96" 439 496 "$w/original"`
and compare the result with `$w/r96`. Timing fields may vary on replay.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
cmd=(julia --startup-file=no -t1 --compiled-modules=existing --project="$X")
mkdir "$w/new"
cp -R "$w/r96" "$w/new/r96"
root="$w/new/r96"
"${cmd[@]}" -O1 scripts/h2_partition.jl "$LIT" "$w/levels"
cmp "$w/levels/dunham.csv" "$old/dunham.csv"
"${cmd[@]}" -O1 scripts/cloud_hd_cycle.jl "$LIT" "$root" "$root/pin/prefix.sha256" "$w/new/cycle96" 439 496 --rounding
for mode in native racppk; do
    "${cmd[@]}" test/h2_level_response.jl "$LIT" "$root" "$w/new/$mode" "$mode"
done
python3 -B test/check_h2_levels.py "$w/new" "$w/prior/r96" "$LIT" "$p/janaf.csv" "$w/levels/dunham.csv" "$w/result"
for f in work thermal core profiles; do cmp "$p/$f.csv" "$w/result/$f.csv"; done
```
