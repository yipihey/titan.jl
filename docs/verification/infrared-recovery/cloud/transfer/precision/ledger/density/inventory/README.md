# Isotope transport and specific energy at early protostar formation

[Integrated balances](totals.csv) · [Accepted steps](steps.csv) ·
[Stage contributions](stages.csv) · [Solver work](work.csv) ·
[Matched profiles](profiles.csv) · [Trial data](trials.tar.xz) ·
[Per-shell precision data](probe.tar.xz)

## What caused the growth?

In the 16-step replay from Run 98 checkpoint 855, changes of at most
2.45e−15 mol/g in nuclear abundances contribute +3.784e35 erg to a
signed imbalance of +4.056e35 erg when gas storage is recomputed at
higher precision. The outer ten shells alone contribute +3.399e35 erg
to that isotope sensitivity. This explains much of the signed drift.
A separate problem remains even after the drift disappears. The result
is sensitive to rounding of the specific energies in the massive
envelope.

The table reports gross energy imbalances in erg. The wide columns
recompute only gas storage as described below. All three branches have
compensated radiation and density storage and the extra radiation
correction. Each starts from the same state at 855.

| Steps | Baseline, reported | Baseline, wide | Factored isotopes, wide | Factored plus shifted, reported | Factored plus shifted, wide |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 7.424e33 | 2.205e34 | 6.067e34 | 2.897e32 | 4.626e32 |
| 4 | 8.230e34 | 6.590e34 | 6.292e34 | 1.700e33 | 1.232e33 |
| 16 | 4.727e35 | 5.704e35 | 3.030e35 | 5.147e33 | 6.145e33 |

The factored form by itself makes the single-step result worse. At
16 steps it gives a much smaller signed error of −3.539e34 erg while
retaining a large gross error. In both factored branches all 19
nuclear abundances stay identical to their starting values in each
shell at all sampled endpoints. We checked this against the HDF5 fields.
The code still solves the reaction and mixing equations. A test
with appreciable nuclear burning is essential before general adoption.

The paired calculation at 16 steps reduces the wide gross discrepancy
by a factor of 92.8 and takes 333 GMRES iterations compared to 376 in
the baseline. All nine 855 trials accept the prescribed steps without
retries. All 252 extra correction attempts succeed. Across all paired
endpoints at the same step sizes the maximum changes relative to the
baseline are 2.66e−10 K in T, 1.00e−14 in the H₂ fraction and
1.03e−5 erg cm⁻² s⁻¹ in comoving IR flux. Those differences are much
smaller than the [time resolution effect](../retries.md#resolving-the-initial-flux-change).

**Limitations.** The paired gross discrepancy still grows about
13-fold from one to sixteen steps. At 16 steps it is 8.14e−6 of the
escaped H₂ line energy. The peak ratio of integrated absolute group
residual to shell radiation energy increases from 0.01196 to 0.03620
relative to the baseline at this resolution. Neither a better global
budget nor very similar temperatures guarantee better local radiation
closure. These are diagnostic replays only.

## Earlier checkpoint and stage check

At 706, for four steps over 368.5964 s, the wide gross imbalance
falls from 9.571e34 to 1.301e33 erg with the same paired changes.
These trials have no extra radiation correction. Both stages
contribute to the outer ten shells' gas imbalance.

| Weighted stage | Baseline, reported | Baseline, wide | Paired, reported | Paired, wide |
| --- | ---: | ---: | ---: | ---: |
| TR | 1.763e35 | 2.417e35 | 1.714e33 | 2.906e33 |
| BDF | 1.557e35 | 2.589e35 | 1.542e33 | 2.515e33 |

Values are sums of absolute shell residuals in erg. The original and
shifted conventions evaluated on the same paired states agree to
within 3.01e22 erg per step after correcting gas storage and accounting
for the reference times the measured mass gap. The uncorrected
comparison showed differences above 1e34 erg. The two precision probes
give identical rounded storage corrections in all 8,787 endpoint shell
comparisons. The maximum sum of absolute precision differences in the
isotope sensitivity over an interval is below 3.51e12 erg.

In the tables `late` and `both` are the baseline and paired runs at
706. At 855, `fine` denotes the baseline, `factored` changes isotope
arithmetic only, and `paired` also changes the gas energy reference.
All five variants enable both compensated storage options.

## A separate composition inconsistency

The [706](706.csv) and [855](855.csv) tables use Titan's actual H₂
line collider routine. In each of 202 shell samples, the sum of the
atomic and molecular species matches the kinetic totals, counting HD
once for each isotope. The elemental totals disagree with the molar
abundances used in nuclear burning. The ratios of kinetic to nuclear
counts are 0.99227125 for H and D and 0.99934992 for He. The D/H
ratio is preserved to within 5e−16 relative. These ratios are nearly
uniform across the initial states. They cannot explain a sudden
increase in solver work.

The nuclear convention is Yᵢ = Xᵢ / Aᵢ in mol/g, so nᵢ = ρ N_A Yᵢ.
The chemical path instead uses n_H = ρ (Y_p + 2Y_d) / m_H and adds
deuterium using its number ratio to H. The nominal H and D mass
reconstructed with the code's atomic masses is then 1.00005050 times
the allocated hydrogen mass, even though Σ Aᵢ Yᵢ agrees with unity
to 6e−14. The difference between m_H and 1/N_A accounts for most of
the count discrepancy. For helium the chemical path uses the total
helium mass fraction divided by a single neutral helium mass.

A consistent conversion needs checks of initial abundances, EOS,
kinetics, shielding columns, line colliders, diagnostics and nuclear
energy release, including conversion of D to ³He. This finding does
not establish a 0.77% change in cooling or imply that the density
axis ρ/m_H measures H nuclei. None of the trials changes these counts.

Each new trial used one CPU thread with other jobs running. The
first step included 121–130 s of compilation. The peak recorded RSS
was 3.98 GB for the paired process and 3.48 GB for the isotope-only
process. All 21 isotope arithmetic and derivative tests and 36
Python regression tests passed. We also regenerated the probes
from the archived checkpoints at both precisions. An initial attempt
to use BigFloat directly in the atom solver failed on the unsupported
workspace. A check that assumed no metal ionization also failed. The
probe below preserves the atomic populations and metal moments from
the original binary64 routines and checks the reconstructed energy.
These tests do not cover the full solver regression suite.

## What is being measured?

The [earlier Run 98 analysis](../README.md) found that subtracting a
constant gas energy per gram changed the apparent conservation error.
A small amount of mass error multiplied by the reference energy explains
one part. Rounding the specific gas energy before multiplying by a huge
envelope mass can contribute even more. We now check each saved gas
state using the same specific energy convention as its solver.

For a shell at time t, let D(t) = M(t) [e_wide(t) − e_solver(t)] in erg.
M includes both density words and the same binary64 volume as the solver.
For the shifted trials the evaluation subtracts the same constant from
the wide energy before forming D. The weighted trapezoidal stage
contribution is (1 + B) [D(γ) − D(0)], where B is the TR-BDF2 history
coefficient. The weighted second contribution is D(1) − D(0) minus
the first. Their sum telescopes over the entire replay. We check the
individual stages for the 706 trials where both stage states were saved.
The 855 archive contains accepted endpoints only.

We add the sum over shells of D(1) − D(0) to the recorded step imbalance.
Positive imbalance means an excess after accounting for boundary work
and sources. Signed totals allow cancellation between steps. Gross
totals sum absolute whole-step imbalances. The stage table takes absolute
values before summing across shells. The latter can be much larger.

### Limits of the precision check

The atomic population solver has no BigFloat workspace. The offline
probe repeats the original binary64 population solve and metal ionization,
then recomputes species densities and the thermodynamic energy using
128 and 192 bits, retaining the same table data and constants. It
requires the binary64 version of that calculation to reproduce every
specific energy exactly in the original convention. The shifted version
uses the [same code](../../../../../../../../../test/fixed_reference.jl)
as the replay. The EOS uses the high density and group energy words
just as the solver does. Mass in the ledger includes the low word.

The two precisions test numerical repeatability of this calculation.
They cannot detect shared approximations in the EOS or atomic model.
The wider evaluation only changes the measured storage term. It leaves
advection, incoming gas energy, work, gravity, losses, sources and all
saved state variables as calculated. It cannot validate those terms or
restore missing state increments.

For the isotope sensitivity we recompute the wide energy with each
shell's starting nuclear abundances, keeping the actual temperature,
chemical fractions, density, atomic excitation and metal moments.
The reported isotope term is the change in the product M (e_actual − e_frozen)
between successive endpoints. This is a diagnostic of sensitivity to the input
abundances. It includes any physical isotope evolution. No simulation
uses a frozen isotope profile.

### The two solver experiments

The first repeats the [factored isotope equations](../../README.md#arithmetic-trials).
For an old abundance Y₀, subtract Y₀ from each transported abundance and
add Y₀ times the mass equation. A spatially uniform, unchanged tracer
then inherits exactly the local mass residual. The BDF history and the
incoming composition use the same difference form. Nuclear reactions,
mixing and the full mass residual stay in the equations.

The paired experiment also subtracts the constant C = −χ_H X_primordial / m_H
from the specific gas energy throughout the Newtonian calculation.
This preserves differences due to changing composition. The two energy
conventions differ by C times the mass imbalance plus rounding. The
706 check compares their storage corrections against the independently
saved difference of the two EOS evaluations. Gravity, mass, the energy
zero and nuclear binding conventions must be reconsidered before applying
such a change to a relativistic model.

All 855 comparisons use the same initial checkpoint, density and radiation
remainders, and extra radiation correction before H₂ refresh. They fit
1, 4 or 16 steps to the same 382.62463594143827 s. A check of all
accepted times, correction outcomes, counters and angular histories
accompanies the comparison. No experimental checkpoint should be resumed
as a managed simulation. Its configuration alone omits the process-local
changes to the solver.

## Reproduction

From the verification checkout at `dac7c765`, use Bash, Python 3.12.7
and HDF5 command line tools. Check the earlier
[706 controls](../README.md#reproduce-the-analysis) and
[855 control and refinement](../retries.md#reproduction) for the input
archives. To reproduce the summaries directly from the archived data,
run the following.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
l=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/density
a="$l/inventory"
u=$(mktemp -d)
(cd "$l" && shasum -a 256 -c inputs.sha256)
(cd "$a" && shasum -a 256 -c inputs.sha256)
for f in replays retries corrections fine; do tar -xJf "$l/$f.tar.xz" -C "$u"; done
tar -xJf "$a/trials.tar.xz" -C "$u"
tar -xJf "$a/probe.tar.xz" -C "$u"
python3 -B test/check_hot_inventory.py "$u" "$u/check"
for name in totals steps stages work profiles; do cmp "$a/$name.csv" "$u/check/$name.csv"; done
```

For a numerical replay continue in the same shell using Julia 1.12.6,
D set to the solver checkout at `dba3c264a4d4c0e5c55654fb2b81c0bcdd3013af`,
and LIT set to the verified line and CIA tables as in the earlier reports.
These experiments run in separate processes and check pinned solver
sources. Neither wall time nor allocation measurements are compared.
The probe files use `missing` for unavailable stage measurements.

```bash
export JULIA_NUM_THREADS=1 JULIA_CPU_THREADS=1 JULIA_NUM_GC_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
julia --project="$D" --startup-file=no -t1 -e 'using Titan'
jl=(julia --project="$D" --startup-file=no --compiled-modules=existing -t1)
"${jl[@]}" test/test_factored_isotope.jl
"${jl[@]}" test/check_hot_counts.jl "$u/late/initial.h5" "$u/706.csv"
"${jl[@]}" test/check_hot_counts.jl "$u/retries/855/storage/initial.h5" "$u/855.csv"
for n in 706 855; do cmp "$a/$n.csv" "$u/$n.csv"; done
v=$(mktemp -d)
for f in replays retries corrections fine; do tar -xJf "$l/$f.tar.xz" -C "$v"; done
for mode in factored paired; do
    "${jl[@]}" test/trial_hot_inventory.jl "$mode" "$LIT" "$v/retry-input" "$v/retries/855/storage" "$v/$mode"
done
mkdir "$v/probe"
for mode in late both fine factored paired; do
    for bits in 128 192; do
        file="probe/$mode-$bits.csv"
        "${jl[@]}" test/check_hot_thermo.jl "$mode" "$LIT" "$v" "$v/$file" "$bits"
        cmp "$u/$file" "$v/$file"
    done
done
python3 -B test/check_hot_inventory.py "$v" "$v/check"
for name in totals steps stages work profiles; do cmp "$a/$name.csv" "$v/check/$name.csv"; done
```
