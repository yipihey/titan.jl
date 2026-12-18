# Where the energy drift in Run 99 comes from

The primary suspect is arithmetic in the small changes of composition
and gas energy in the massive envelope. Changing the incident CMB or
relaxing the LW tolerance would leave that arithmetic in place.

[Totals](summary.csv) · [Signed contributions](steps.csv) ·
[Local radiation checks](radiation.csv) · [Profile differences](profiles.csv) ·
[Offline replays](storage.tar.xz) · [Managed history through 1131](run99/README.md)

## What the archived states show

Start with the [time refinement study](../retry/span/branch/README.md)
at Run 99 checkpoint 1059. Follow each of its three trajectories over
the same 2,531.170916 s. The step counts include any extra advances
needed to land exactly at a requested time. The first row reproduces
the managed history. The other rows are offline comparisons.

| Accepted steps | Reported signed error | With wider gas storage | Isotope sensitivity | Of which outer ten shells | After subtracting sensitivity |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | +9.42e34 | +1.62e35 | +1.40e35 | +1.32e35 | +2.17e34 |
| 29 | +7.19e35 | +8.02e35 | +7.43e35 | +6.66e35 | +5.92e34 |
| 66 | +1.32e36 | +1.38e36 | +1.45e36 | +1.29e36 | −7.46e34 |

All energies are in erg. The isotope sensitivity holds all other
inputs to the gas energy calculation fixed, including atomic excitation.
It compares current abundances to the starting nuclear abundances in
the same Eulerian shell. The subtraction in the last column is a
diagnostic. It would also remove real physical changes due to burning
or advection. No state is reset in these replays.

At 66 steps, the largest isotope change in any shell is just 5.55e−15
mol/g. The isotope contribution from shells 92–101 alone accounts for
89% of the integrated sensitivity. The signed imbalance summed over
the run is sensitive to that change, while cancellation can hide
large individual errors. Even after subtracting this contribution
the sum of absolute step discrepancies is 1.73e36 erg.

## What changes in a coupled solve?

The [factorial experiment](../../../../../../../../test/precision_isotopes.jl)
compares the first eight quarter steps from the same input. Each
trajectory evolves for 518.007071 s without intermediate resets. Each
control step uses the same two-word clock and timestep as its
counterpart. The first four rows separate two numerical effects.

* **Factored** writes the isotope equation in differences relative to
  its old abundance and adds back that abundance times the mass
  residual. The BDF2 history and boundary inflow use the same algebra.
  In exact arithmetic the conserved equation is unchanged. In an
  unchanged uniform tracer field the residual now inherits the local
  mass residual without differencing two large isotope inventories.
  This is distinct from the bounded face reconstruction in the
  [burning tests](../../../../../../late/deuterium/transport/solver/README.md).
* **Shifted** subtracts one constant specific energy
  C = −χ_H X_primordial / m_H from the Newtonian gas energy. Evaluating
  the thermal terms before restoring the composition-dependent binding
  terms preserves more digits in the cold gas. The comparison adds
  C times the mass discrepancy back to the reported imbalance.
* **Paired** uses both changes. **Restored** also puts the constant
  back for the radiation weights of the timestep estimator. This is
  important because the [later burning fixture](../../../../../../late/deuterium/README.md)
  showed that a different energy zero could otherwise affect the controller.
* **Corrected** starts from the restored formulation and requests
  [one extra local radiation correction](../../polish.md) before each
  H₂ refresh. The proposal uses the absorption and storage derivatives.
  The existing gas, radiation, convection, and nonlinear checks must
  all pass. It never changes a saved state.

| Trial | Reported absolute | Wider absolute | Wider signed | Absolute continuum residual | GMRES |
| --- | ---: | ---: | ---: | ---: | ---: |
| Control | 1.74e35 | 2.74e35 | +1.21e35 | 2.51e38 | 241 |
| Factored | 1.95e35 | 1.99e35 | −1.95e33 | 1.87e38 | 216 |
| Shifted | 1.37e35 | 1.38e35 | +1.38e35 | 2.15e38 | 233 |
| Paired | 2.78e33 | 4.77e33 | −1.73e33 | 2.40e38 | 216 |
| Restored | 2.78e33 | 4.77e33 | −1.73e33 | 2.40e38 | 216 |
| Corrected | 2.77e33 | 4.77e33 | −1.73e33 | 7.73e35 | 225 |

The energy columns are in erg. The first two sum absolute step
imbalances. The third permits cancellation. The fourth sums the
magnitudes of the integrated continuum rows over groups, shells and
stages before cancellation. The matter equation includes the opposite
exchange. A small global imbalance alone can hide poor local closure.

The paired calculation reduces the reported gross discrepancy by
62.8 times and the wider discrepancy by 57.4 times. All 19 isotope
abundances are identical to their initial values at all eight endpoints
when the factored equation is used. The reaction and mixing terms
remain in the system. None of these eight steps tests substantial
burning. Compared with control, the paired temperatures differ by at
most 1.45e−10 K across all endpoints, and the H₂ fraction by 1.50e−14.
The largest change in the normalized timestep error is 1.48e−12.

Restoring the controller reference reproduces all eight paired
checkpoints and the complete step table. All 32 additional local
corrections passed. The corrected gross continuum residual is lower
by a factor of 325 relative to control. The largest shell ratio of
integrated absolute residual to endpoint radiation energy falls from
116.8 to 0.0516. This ratio can be large in a stiff group with fast
exchange. It does not directly measure a fractional error in the
radiation field. The corrected case uses 225 GMRES iterations compared
with 241 in control. Each uses 41 H₂ transfers and seven cached results.
These counts do not establish a wall time gain. First-step compilation
and simultaneous jobs affect the measured times.

**Decision.** Keep these as offline experiments. Correcting the
continuum in addition to improving the gas arithmetic is worth testing
over a longer interval. The stationary isotope inventory cannot test
deuterium consumption or nuclear heating. The changed reference
also needs checks alongside the bounded transport and projection
options before it could become a default. No solver tolerance or
production configuration changed.

## Meaning and checks

The [energy probe](../../../../../../../../test/precision_storage.jl)
reuses the [earlier precision analysis](../density/inventory/README.md).
At each saved time it repeats the binary64 atom and metal solves and
checks the reproduced binary64 energy. It evaluates the gas composition
and thermodynamic energy again at 128 and 192 bits. For each shell
D = M (e_wide − e_solver) includes both density words and the same
binary64 shell volume as the solver. For a shifted trajectory both
energies use the shifted reference when computing D. The wide step
imbalance equals the reported imbalance, plus any reference adjustment
for the mass gap, plus the sum of final minus initial D over the shells.
The wider check retains the original state, atomic populations,
radiation energy, transport, gravity and time integration. It cannot
establish accuracy of those inputs.

The [independent analysis](../../../../../../../../test/check_precision_storage.py)
checks input hashes, replay clocks and solver counters, both gas profiles,
all nuclear changes and the volume and radiation denominator of the peak
shell residual. In the tables, `residual` means wide minus isotope
sensitivity. `baryon_g` sums M times the local change in Σ AᵢYᵢ since
the start. It is a mass-weighted normalization diagnostic and does not measure
a direct boundary flux balance. `precision` and `iso_precision` sum
absolute 128 versus 192 bit differences after rounding each shell
increment to binary64. All indices are one-based.

## Reproduce

From the root of the verification checkout containing this report,
use Bash, Python 3.12, h5dump and h5diff. The control data are in
the previous archive. Extract both into different directories.
Working space is allocated under a new temporary directory.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
a=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage
b="$a/../retry/span/branch"
w=$(mktemp -d)
mkdir "$w/original" "$w/tests"
(cd "$a" && shasum -a 256 -c inputs.sha256)
(cd "$b" && shasum -a 256 -c inputs.sha256)
tar -xJf "$b/branch.tar.xz" -C "$w/original"
tar -xJf "$a/storage.tar.xz" -C "$w/tests"
python3 -B test/check_precision_storage.py "$w/original" "$w/tests" "$w/verified"
for file in "$w/verified/"*; do cmp "$file" "$a/${file##*/}"; done
```

For new solves use a precompiled Julia 1.12.6 solver checkout T at
`d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb` and the same verified
v1 line and CIA inputs LIT as in the [parent run](../retry/span/README.md#reproduction).
Each trial makes process-local arithmetic changes that its checkpoint
configuration alone cannot describe. Never resume these HDF5 files as
a managed run. Keep the directory names below to identify the energy
reference. Timing fields vary across replays.

```bash
export JULIA_NUM_THREADS=1 JULIA_CPU_THREADS=1 JULIA_NUM_GC_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
jl=(julia --project="$T" --startup-file=no --compiled-modules=existing -t1)
r="$w/original/branch"
u="$w/solves"
mkdir "$u"
"${jl[@]}" test/test_factored_isotope.jl
for mode in factored shifted paired restored corrected; do
    "${jl[@]}" test/precision_isotopes.jl "$LIT" "$r" "$u/$mode"
done
"${jl[@]}" test/precision_storage.jl "$LIT" "$r" "$u/probes" "$w/original"/grid{1,2,4}
"${jl[@]}" test/precision_storage.jl "$LIT" "$r" "$u/trials" "$u"/{factored,shifted,paired,restored,corrected}
python3 -B test/check_precision_storage.py "$w/original" "$u" "$w/analysis"
for name in steps profiles radiation; do cmp "$u/analysis/$name.csv" "$a/$name.csv"; done
```
